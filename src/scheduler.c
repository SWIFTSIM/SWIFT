/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2016 Peter W. Draper (p.w.draper@durham.ac.uk)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 ******************************************************************************/

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

/* MPI headers. */
#ifdef WITH_MPI
#include <mpi.h>
#endif

/* This object's header. */
#include "scheduler.h"

/* Local headers. */
#include "atomic.h"
#include "chemistry.h"
#include "cycle.h"
#include "engine.h"
#include "error.h"
#include "kernel_hydro.h"
#include "memuse.h"
#include "mpiuse.h"
#include "queue.h"
#include "sink.h"
#include "sort_part.h"
#include "space.h"
#include "space_getsid.h"
#include "swift_intrinsics.h"
#include "task.h"
#include "threadpool.h"
#include "timers.h"
#include "version.h"

/**
 * @brief Re-set the list of active tasks.
 *
 * @param s The #scheduler.
 */
void scheduler_clear_active(struct scheduler *s) { s->active_count = 0; }

/**
 * @brief Increase the space available for unlocks. Only call when
 *        current index == s->size_unlock;
 */
static void scheduler_extend_unlocks(struct scheduler *s) {
  /* Allocate the new buffer. */
  const int size_unlocks_new = s->size_unlocks * 2;
  struct task **unlocks_new = (struct task **)swift_malloc(
      "unlocks", sizeof(struct task *) * size_unlocks_new);
  int *unlock_ind_new =
      (int *)swift_malloc("unlock_ind", sizeof(int) * size_unlocks_new);
  if (unlocks_new == NULL || unlock_ind_new == NULL)
    error("Failed to re-allocate unlocks.");

  /* Wait for all writes to the old buffer to complete. */
  while (s->completed_unlock_writes < s->size_unlocks) {
    cpu_relax();
  }

  /* Copy the buffers. */
  memcpy(unlocks_new, s->unlocks, sizeof(struct task *) * s->size_unlocks);
  memcpy(unlock_ind_new, s->unlock_ind, sizeof(int) * s->size_unlocks);
  swift_free("unlocks", s->unlocks);
  swift_free("unlock_ind", s->unlock_ind);
  s->unlocks = unlocks_new;
  s->unlock_ind = unlock_ind_new;

  /* Publish the new buffer size. */
  s->size_unlocks = size_unlocks_new;
}

/**
 * @brief Add an unlock_task to the given task.
 *
 * @param s The #scheduler.
 * @param ta The unlocking #task.
 * @param tb The #task that will be unlocked.

 */
void scheduler_addunlock(struct scheduler *s, struct task *ta,
                         struct task *tb) {
#ifdef SWIFT_DEBUG_CHECKS
  if (ta == NULL) error("Unlocking task is NULL.");
  if (tb == NULL) error("Unlocked task is NULL.");
#endif

  /* Get an index at which to store this unlock. */
  const int ind = atomic_inc(&s->nr_unlocks);

  /* Does the buffer need to be grown? */
  if (ind == s->size_unlocks) scheduler_extend_unlocks(s);

#ifdef SWIFT_DEBUG_CHECKS
  if (ind > s->size_unlocks * 2)
    message("unlocks guard enabled: %d / %d", ind, s->size_unlocks);
#endif

  /* Wait for there to actually be space at my index. */
  while (ind > s->size_unlocks) {
    cpu_relax();
  }

  /* Guard against case when more than (old) s->size_unlocks unlocks
   * are now pending. */
  if (ind == s->size_unlocks) scheduler_extend_unlocks(s);

  /* Write the unlock to the scheduler. */
  s->unlocks[ind] = tb;
  s->unlock_ind[ind] = ta - s->tasks;
  atomic_inc(&s->completed_unlock_writes);
}

/**
 * @brief Describe the level at which the task are done.
 * WARNING: the order is supposed to be sorted from the root
 * to the leaf.
 */
enum task_dependency_level {
  task_dependency_level_top = 0,
  task_dependency_level_super,
  task_dependency_level_super_hydro,
  task_dependency_level_super_grav,
  task_dependency_level_none,
};

/**
 * @brief Add a #task to the #scheduler.
 *
 * @param s The #scheduler we are working in.
 * @param type The type of the task.
 * @param subtype The sub-type of the task.
 * @param flags The flags of the task.
 * @param implicit If true, only use this task to unlock dependencies, i.e.
 *        this task is never enqueued.
 * @param ci The first cell to interact.
 * @param cj The second cell to interact.
 */
struct task *scheduler_addtask(struct scheduler *s, enum task_types type,
                               enum task_subtypes subtype, long long flags,
                               int implicit, struct cell *ci, struct cell *cj) {
  /* Get the next free task. */
  const int ind = atomic_inc(&s->tasks_next);

  /* Overflow? */
  if (ind >= s->size)
    error(
        "Task list overflow (%d). Need to increase "
        "Scheduler:tasks_per_cell.",
        ind);

  /* Get a pointer to the new task. */
  struct task *t = &s->tasks[ind];

  /* Copy the data. */
  t->type = type;
  t->subtype = subtype;
  t->flags = flags;
  t->wait = 0;
  t->ci = ci;
  t->cj = cj;
  t->skip = 1; /* Mark tasks as skip by default. */
  t->implicit = implicit;
  t->weight = 0;
  t->rank = 0;
  t->nr_unlock_tasks = 0;
#ifdef SWIFT_DEBUG_TASKS
  t->rid = -1;
#endif
  t->tic = 0;
  t->toc = 0;
  t->total_ticks = 0;

  if (ci != NULL) cell_set_flag(ci, cell_flag_has_tasks);
  if (cj != NULL) cell_set_flag(cj, cell_flag_has_tasks);

  /* Add an index for it. */
  // lock_lock( &s->lock );
  s->tasks_ind[atomic_inc(&s->nr_tasks)] = ind;
  // lock_unlock_blind( &s->lock );

  /* Return a pointer to the new task. */
  return t;
}

struct unlock_extra_data {
  struct scheduler *s;
  int *counts;
  int *offsets;
  struct task **unlocks;
  struct task **scheduler_unlocks;
};

/**
 * @brief Count the number of tasks unlocking each task
 *
 * @param map_data the index of unlocks in this pool thread.
 * @param num_elements the number of indexes in this pool thread
 * @param extra_data The scheduler and the count array.
 */
void scheduler_set_unlock_counts_mapper(void *map_data, int num_elements,
                                        void *extra_data) {

  struct unlock_extra_data *data = (struct unlock_extra_data *)extra_data;
  int *counts = (int *)data->counts;
  struct scheduler *s = data->s;
  int *volatile unlock_ind = (int *)map_data;

  for (int k = 0; k < num_elements; k++) {
    atomic_inc(&counts[unlock_ind[k]]);

    /* Check that we are not overflowing */
    if (counts[unlock_ind[k]] < 0)
      error(
          "Task (type=%s/%s) unlocking more than %lld other tasks!\n"
          "This likely a result of having tasks at vastly different levels"
          "in the tree.\nYou may want to play with the 'Scheduler' "
          "parameters to modify the task splitting strategy and reduce"
          "the difference in task depths.",
          taskID_names[s->tasks[unlock_ind[k]].type],
          subtaskID_names[s->tasks[unlock_ind[k]].subtype],
          (1LL << (8 * sizeof(int) - 1)) - 1);
  }
}

/**
 * @brief Count the number of tasks unlocking each task
 *
 * @param map_data the index of unlocks in this pool thread.
 * @param num_elements the number of indexes in this pool thread
 * @param extra_data The scheduler and the list of offsets
 */
void scheduler_set_unlock_sorts_mapper(void *map_data, int num_elements,
                                       void *extra_data) {

  struct unlock_extra_data *data = (struct unlock_extra_data *)extra_data;
  const struct scheduler *s = data->s;
  struct task **unlocks = data->unlocks;
  int *volatile offsets = data->offsets;
  int *unlock_ind = (int *)map_data;
  const size_t delta = unlock_ind - s->unlock_ind;

  for (int k = 0; k < num_elements; k++) {
    const int ind = unlock_ind[k];
    unlocks[atomic_inc(&offsets[ind])] = s->unlocks[k + delta];
  }
}

/**
 * @brief Set the unlock pointers in each task.
 *
 * @param s The #scheduler.
 * @param tp the #threadpool.
 */
void scheduler_set_unlocks(struct scheduler *s, struct threadpool *tp) {

  /* Temporary extra data for the threadpool */
  struct unlock_extra_data extra_data;

  /* Store the counts for each task. */
  int *counts;
  if ((counts = (int *)swift_malloc("counts", sizeof(int) * s->nr_tasks)) ==
      NULL)
    error("Failed to allocate temporary counts array.");
  bzero(counts, sizeof(int) * s->nr_tasks);

  extra_data.s = s;
  extra_data.counts = counts;
  threadpool_map(tp, scheduler_set_unlock_counts_mapper, s->unlock_ind,
                 s->nr_unlocks, sizeof(int), threadpool_auto_chunk_size,
                 &extra_data);

  /* Compute the offset for each unlock block. */
  int *offsets;
  if ((offsets = (int *)swift_malloc("offsets",
                                     sizeof(int) * (s->nr_tasks + 1))) == NULL)
    error("Failed to allocate temporary offsets array.");
  offsets[0] = 0;
  for (int k = 0; k < s->nr_tasks; k++) {
    offsets[k + 1] = offsets[k] + counts[k];

#ifdef SWIFT_DEBUG_CHECKS
    /* Check that we are not overflowing */
    if (offsets[k + 1] < 0) error("Task unlock offset array overflowing");
#endif
  }

  /* Create and fill a temporary array with the sorted unlocks. */
  struct task **unlocks;
  if ((unlocks = (struct task **)swift_malloc(
           "unlocks", sizeof(struct task *) * s->size_unlocks)) == NULL)
    error("Failed to allocate temporary unlocks array.");

  extra_data.offsets = offsets;
  extra_data.unlocks = unlocks;
  threadpool_map(tp, scheduler_set_unlock_sorts_mapper, s->unlock_ind,
                 s->nr_unlocks, sizeof(int), threadpool_auto_chunk_size,
                 &extra_data);

  /* Swap the unlocks. */
  swift_free("unlocks", s->unlocks);
  s->unlocks = unlocks;

  /* Re-set the offsets. */
  offsets[0] = 0;
  for (int k = 1; k < s->nr_tasks; k++)
    offsets[k] = offsets[k - 1] + counts[k - 1];

  /* Set the unlocks in the tasks. */
  for (int k = 0; k < s->nr_tasks; k++) {
    struct task *t = &s->tasks[k];
    t->nr_unlock_tasks = counts[k];
    t->unlock_tasks = &s->unlocks[offsets[k]];
  }

#ifdef SWIFT_DEBUG_CHECKS
  /* Verify that there are no duplicate unlocks. */
  for (int k = 0; k < s->nr_tasks; k++) {
    struct task *t = &s->tasks[k];
    for (int i = 0; i < t->nr_unlock_tasks; i++) {
      for (int j = i + 1; j < t->nr_unlock_tasks; j++) {
        if (t->unlock_tasks[i] == t->unlock_tasks[j])
          error("duplicate unlock! t->type=%s/%s unlocking type=%s/%s",
                taskID_names[t->type], subtaskID_names[t->subtype],
                taskID_names[t->unlock_tasks[i]->type],
                subtaskID_names[t->unlock_tasks[i]->subtype]);
      }
    }
  }
#endif

  /* Clean up. */
  swift_free("counts", counts);
  swift_free("offsets", offsets);
}

/**
 * @brief Sort the tasks in topological order over all queues.
 *
 * @param s The #scheduler.
 */
void scheduler_ranktasks(struct scheduler *s) {
  struct task *tasks = s->tasks;
  int *tid = s->tasks_ind;
  const int nr_tasks = s->nr_tasks;

  /* Run through the tasks and get all the waits right. */
  for (int i = 0; i < nr_tasks; i++) {
    struct task *t = &tasks[i];

    // Increment the waits of the dependances
    for (int k = 0; k < t->nr_unlock_tasks; k++) {
      t->unlock_tasks[k]->wait++;
    }
  }

  /* Load the tids of tasks with no waits. */
  int left = 0;
  for (int k = 0; k < nr_tasks; k++)
    if (tasks[k].wait == 0) {
      tid[left] = k;
      left += 1;
    }

  /* Main loop. */
  for (int j = 0, rank = 0; j < nr_tasks; rank++) {
    /* Did we get anything? */
    if (j == left) {
#ifdef SWIFT_DEBUG_CHECKS
      /* Dump the tasks still waiting on an unlock to help identify the
       * cycle. */
      int printed = 0;
      for (int k = 0; k < nr_tasks && printed < 60; k++) {
        struct task *t = &tasks[k];
        if (t->wait == 0) continue;
        printed++;
        const long long ci_id = t->ci ? t->ci->cellID : -1;
        const long long cj_id = t->cj ? t->cj->cellID : -1;
        message("STUCK TASK: idx=%d type=%s subtype=%s wait=%d ci=%lld cj=%lld",
                k, taskID_names[t->type], subtaskID_names[t->subtype], t->wait,
                ci_id, cj_id);
      }
#endif
      error("Unsatisfiable task dependencies detected.");
    }

    /* Unlock the next layer of tasks. */
    const int left_old = left;
    for (; j < left_old; j++) {
      struct task *t = &tasks[tid[j]];
      t->rank = rank;
      /* message( "task %i of type %s has rank %i." , i ,
          (t->type == task_type_self) ? "self" : (t->type == task_type_pair) ?
         "pair" : "sort" , rank ); */
      for (int k = 0; k < t->nr_unlock_tasks; k++) {
        struct task *u = t->unlock_tasks[k];
        if (--u->wait == 0) {
          tid[left] = u - tasks;
          left += 1;
        }
      }
    }

    /* Move back to the old left (like Sanders!). */
    j = left_old;
  }

#ifdef SWIFT_DEBUG_CHECKS
  /* Verify that the tasks were ranked correctly. */
  for (int k = 1; k < s->nr_tasks; k++)
    if (tasks[tid[k - 1]].rank > tasks[tid[k]].rank)
      error("Task ranking failed.");
#endif
}

/**
 * @brief (Re)allocate the task arrays.
 *
 * @param s The #scheduler.
 * @param size The maximum number of tasks in the #scheduler.
 */
void scheduler_reset(struct scheduler *s, int size) {

  /* Do we need to re-allocate? */
  if (size > s->size) {
    /* Free existing task lists if necessary. */
    scheduler_free_tasks(s);

    /* Allocate the new lists. */
    if (swift_memalign("tasks", (void **)&s->tasks, task_align,
                       size * sizeof(struct task)) != 0)
      error("Failed to allocate task array.");

    if ((s->tasks_ind = (int *)swift_malloc("tasks_ind", sizeof(int) * size)) ==
        NULL)
      error("Failed to allocate task lists.");

    if ((s->tid_active =
             (int *)swift_malloc("tid_active", sizeof(int) * size)) == NULL)
      error("Failed to allocate aactive task lists.");
  }

  /* Reset the counters. */
  s->size = size;
  s->nr_tasks = 0;
  s->tasks_next = 0;
  s->waiting = 0;
  s->nr_unlocks = 0;
  s->completed_unlock_writes = 0;
  s->active_count = 0;
  s->total_ticks = 0;

  /* Set the task pointers in the queues. */
  for (int k = 0; k < s->nr_queues; k++) s->queues[k].tasks = s->tasks;
}

/**
 * @brief Compute the task weights
 *
 * @param s The #scheduler.
 * @param verbose Are we talkative?
 */
void scheduler_reweight(struct scheduler *s, int verbose) {
  const int nr_tasks = s->nr_tasks;
  int *tid = s->tasks_ind;
  struct task *tasks = s->tasks;
  const int nodeID = s->nodeID;
  const float wscale = 0.001f;
  const ticks tic = getticks();

  /* Run through the tasks backwards and set their weights. */
  for (int k = nr_tasks - 1; k >= 0; k--) {
    struct task *t = &tasks[tid[k]];
    float cost = 0.f;
    t->weight = 0.f;

    for (int j = 0; j < t->nr_unlock_tasks; j++)
      t->weight += t->unlock_tasks[j]->weight;

    const float count_i = (t->ci != NULL) ? t->ci->hydro.count : 0.f;
    const float count_j = (t->cj != NULL) ? t->cj->hydro.count : 0.f;
    const float gcount_i = (t->ci != NULL) ? t->ci->grav.count : 0.f;
    const float gcount_j = (t->cj != NULL) ? t->cj->grav.count : 0.f;
    const float scount_i = (t->ci != NULL) ? t->ci->stars.count : 0.f;
    const float scount_j = (t->cj != NULL) ? t->cj->stars.count : 0.f;
    const float sink_count_i = (t->ci != NULL) ? t->ci->sinks.count : 0.f;
    const float sink_count_j = (t->cj != NULL) ? t->cj->sinks.count : 0.f;
    const float bcount_i = (t->ci != NULL) ? t->ci->black_holes.count : 0.f;
    const float bcount_j = (t->cj != NULL) ? t->cj->black_holes.count : 0.f;

    switch (t->type) {
      case task_type_sort:
      case task_type_rt_sort:
        cost = wscale * intrinsics_popcount(t->flags) * count_i *
               (sizeof(int) * 8 - (count_i ? intrinsics_clz(count_i) : 0));
        break;

      case task_type_stars_sort:
        cost = wscale * intrinsics_popcount(t->flags) * scount_i *
               (sizeof(int) * 8 - (scount_i ? intrinsics_clz(scount_i) : 0));
        break;

      case task_type_stars_resort:
        cost = wscale * intrinsics_popcount(t->flags) * scount_i *
               (sizeof(int) * 8 - (scount_i ? intrinsics_clz(scount_i) : 0));
        break;

      case task_type_self:
        if (t->subtype == task_subtype_grav) {
          cost = 1.f * (wscale * gcount_i) * gcount_i;
        } else if (t->subtype == task_subtype_external_grav) {
          cost = 1.f * wscale * gcount_i;
        } else if (t->subtype == task_subtype_stars_density ||
                   t->subtype == task_subtype_stars_prep1 ||
                   t->subtype == task_subtype_stars_prep2 ||
                   t->subtype == task_subtype_stars_prep3 ||
                   t->subtype == task_subtype_stars_prep4 ||
                   t->subtype == task_subtype_stars_feedback) {
          cost = 1.f * (wscale * scount_i) * count_i;
        } else if (t->subtype == task_subtype_sink_density ||
                   t->subtype == task_subtype_sink_swallow ||
                   t->subtype == task_subtype_sink_do_gas_swallow) {
          cost = 1.f * (wscale * sink_count_i) * count_i;
        } else if (t->subtype == task_subtype_sink_do_sink_swallow) {
          cost = 1.f * (wscale * sink_count_i) * sink_count_i;
        } else if (t->subtype == task_subtype_sink_formation_gas) {
          cost = 1.f * (wscale * count_i) * count_i;
        } else if (t->subtype == task_subtype_sink_formation_sink) {
          cost = 1.f * (wscale * count_i) * sink_count_i;
        } else if (t->subtype == task_subtype_bh_density ||
                   t->subtype == task_subtype_bh_swallow ||
                   t->subtype == task_subtype_bh_feedback) {
          cost = 1.f * (wscale * bcount_i) * count_i;
        } else if (t->subtype == task_subtype_do_gas_swallow) {
          cost = 1.f * wscale * count_i;
        } else if (t->subtype == task_subtype_do_bh_swallow) {
          cost = 1.f * wscale * bcount_i;
        } else if (t->subtype == task_subtype_density ||
                   t->subtype == task_subtype_gradient ||
                   t->subtype == task_subtype_force ||
                   t->subtype == task_subtype_limiter ||
                   t->subtype == task_subtype_chemistry_flux_prep) {
          cost = 1.f * (wscale * count_i) * count_i;
        } else if (t->subtype == task_subtype_rt_gradient) {
          cost = 1.f * wscale * scount_i * count_i;
        } else if (t->subtype == task_subtype_rt_transport) {
          cost = 1.f * wscale * scount_i * count_i;
        } else if (t->subtype == task_subtype_stars_radiation_in ||
                   t->subtype == task_subtype_stars_radiation_out) {
          cost = 0.f;
        } else {
          error("Untreated sub-type for selfs: %s",
                subtaskID_names[t->subtype]);
        }
        break;

      case task_type_pair:
#ifdef SWIFT_DEBUG_CHECKS
        if (t->flags < 0) error("Negative flag value!");
#endif
        if (t->subtype == task_subtype_grav) {
          if (t->ci->nodeID != nodeID || t->cj->nodeID != nodeID)
            cost = 3.f * (wscale * gcount_i) * gcount_j;
          else
            cost = 2.f * (wscale * gcount_i) * gcount_j;
        } else if (t->subtype == task_subtype_stars_density ||
                   t->subtype == task_subtype_stars_prep1 ||
                   t->subtype == task_subtype_stars_prep2 ||
                   t->subtype == task_subtype_stars_prep3 ||
                   t->subtype == task_subtype_stars_prep4 ||
                   t->subtype == task_subtype_stars_feedback) {
          if (t->ci->nodeID != nodeID) {
            cost = 3.f * (wscale * count_i) * scount_j * sid_scale[t->flags];
          } else if (t->cj->nodeID != nodeID) {
            cost = 3.f * (wscale * scount_i) * count_j * sid_scale[t->flags];
          } else {
            cost = 2.f * wscale * (scount_i * count_j + scount_j * count_i) *
                   sid_scale[t->flags];
          }

        } else if (t->subtype == task_subtype_sink_density ||
                   t->subtype == task_subtype_sink_swallow ||
                   t->subtype == task_subtype_sink_do_gas_swallow) {
          if (t->ci->nodeID != nodeID) {
            cost =
                3.f * (wscale * count_i) * sink_count_j * sid_scale[t->flags];
          } else if (t->cj->nodeID != nodeID) {
            cost =
                3.f * (wscale * sink_count_i) * count_j * sid_scale[t->flags];
          } else {
            cost = 2.f * wscale *
                   (sink_count_i * count_j + sink_count_j * count_i) *
                   sid_scale[t->flags];
          }

        } else if (t->subtype == task_subtype_sink_do_sink_swallow) {
          if (t->ci->nodeID != nodeID) {
            cost = 3.f * (wscale * sink_count_i) * sink_count_j *
                   sid_scale[t->flags];
          } else if (t->cj->nodeID != nodeID) {
            cost = 3.f * (wscale * sink_count_i) * sink_count_j *
                   sid_scale[t->flags];
          } else {
            cost = 2.f * wscale *
                   (sink_count_i * sink_count_j + sink_count_j * sink_count_i) *
                   sid_scale[t->flags];
          }
        } else if (t->subtype == task_subtype_sink_formation_gas) {
          if (t->ci->nodeID != nodeID || t->cj->nodeID != nodeID) {
            cost = 3.f * (wscale * count_i) * count_j * sid_scale[t->flags];
          } else {
            cost = 2.f * (wscale * count_i) * count_j * sid_scale[t->flags];
          }
        } else if (t->subtype == task_subtype_sink_formation_sink) {
          if (t->ci->nodeID != nodeID) {
            cost =
                3.f * (wscale * count_i) * sink_count_j * sid_scale[t->flags];
          } else if (t->cj->nodeID != nodeID) {
            cost =
                3.f * (wscale * sink_count_i) * count_j * sid_scale[t->flags];
          } else {
            cost = 2.f * wscale *
                   (count_i * sink_count_j + sink_count_i * count_j) *
                   sid_scale[t->flags];
          }
        } else if (t->subtype == task_subtype_bh_density ||
                   t->subtype == task_subtype_bh_swallow ||
                   t->subtype == task_subtype_bh_feedback) {
          if (t->ci->nodeID != nodeID) {
            cost = 3.f * (wscale * count_i) * bcount_j * sid_scale[t->flags];
          } else if (t->cj->nodeID != nodeID) {
            cost = 3.f * (wscale * bcount_i) * count_j * sid_scale[t->flags];
          } else {
            cost = 2.f * wscale * (bcount_i * count_j + bcount_j * count_i) *
                   sid_scale[t->flags];
          }

        } else if (t->subtype == task_subtype_do_gas_swallow) {
          cost = 1.f * wscale * (count_i + count_j);

        } else if (t->subtype == task_subtype_do_bh_swallow) {
          cost = 1.f * wscale * (bcount_i + bcount_j);

        } else if (t->subtype == task_subtype_density ||
                   t->subtype == task_subtype_gradient ||
                   t->subtype == task_subtype_force ||
                   t->subtype == task_subtype_limiter ||
                   t->subtype == task_subtype_chemistry_flux_prep) {
          if (t->ci->nodeID != nodeID || t->cj->nodeID != nodeID) {
            cost = 3.f * (wscale * count_i) * count_j * sid_scale[t->flags];
          } else {
            cost = 2.f * (wscale * count_i) * count_j * sid_scale[t->flags];
          }
        } else if (t->subtype == task_subtype_rt_gradient) {
          cost = 1.f * wscale * count_i * count_j;
        } else if (t->subtype == task_subtype_rt_transport) {
          cost = 1.f * wscale * count_i * count_j;
        } else if (t->subtype == task_subtype_stars_radiation_in ||
                   t->subtype == task_subtype_stars_radiation_out) {
          cost = 0.f;
        } else {
          error("Untreated sub-type for pairs: %s",
                subtaskID_names[t->subtype]);
        }
        break;

      case task_type_ghost:
        if (t->ci == t->ci->hydro.super) cost = wscale * count_i;
        break;
      case task_type_extra_ghost:
        if (t->ci == t->ci->hydro.super) cost = wscale * count_i;
        break;
      case task_type_chemistry_flux_ghost:
        if (t->ci == t->ci->hydro.super) cost = wscale * count_i;
        break;
      case task_type_stars_ghost:
        if (t->ci == t->ci->hydro.super) cost = wscale * scount_i;
        break;
      case task_type_bh_density_ghost:
        if (t->ci == t->ci->hydro.super) cost = wscale * bcount_i;
        break;
      case task_type_bh_swallow_ghost2:
        if (t->ci == t->ci->hydro.super) cost = wscale * bcount_i;
        break;
      case task_type_sink_density_ghost:
        if (t->ci == t->ci->hydro.super) cost = wscale * sink_count_i;
        break;
      case task_type_drift_part:
        cost = wscale * count_i;
        break;
      case task_type_drift_gpart:
        cost = wscale * gcount_i;
        break;
      case task_type_drift_spart:
        cost = wscale * scount_i;
        break;
      case task_type_drift_sink:
        cost = wscale * sink_count_i;
        break;
      case task_type_drift_bpart:
        cost = wscale * bcount_i;
        break;
      case task_type_init_grav:
        cost = wscale * gcount_i;
        break;
      case task_type_grav_down:
        cost = wscale * gcount_i;
        break;
      case task_type_grav_long_range:
        cost = wscale * gcount_i;
        break;
      case task_type_grav_mm:
        cost = wscale * (gcount_i + gcount_j);
        break;
      case task_type_end_hydro_force:
        cost = wscale * count_i;
        break;
      case task_type_end_grav_force:
        cost = wscale * gcount_i;
        break;
      case task_type_cooling:
        cost = wscale * count_i;
        break;
      case task_type_star_formation:
        cost = wscale * (count_i + scount_i);
        break;
      case task_type_star_formation_sink:
        cost = wscale * (sink_count_i + scount_i);
        break;
      case task_type_sink_formation:
        cost = wscale * (count_i + sink_count_i);
        break;
      case task_type_stars_hii_ionization_feedback: {
        /* Charged over the gas this task actually visits, not just its own
           cell: every active star walks its whole radiation_in link set
           (runner_dosub_stars_hii_ionization_feedback), so pricing it on
           ci alone under-weights it by the number of linked regions and
           biases both queue ordering and the MPI repartition. */
        float count_reachable = count_i;
        if (t->ci != NULL && t->ci->stars.radiation_level != NULL) {
          for (const struct link *l =
                   t->ci->stars.radiation_level->stars.radiation_in;
               l != NULL; l = l->next) {
            const struct cell *cj = (l->t->cj == t->ci->stars.radiation_level)
                                        ? l->t->ci
                                        : l->t->cj;
            if (cj != NULL) count_reachable += cj->hydro.count;
          }
        }
        cost = wscale * scount_i * count_reachable;
        break;
      }
      case task_type_rt_ghost1:
        cost = wscale * count_i;
        break;
      case task_type_rt_ghost2:
        cost = wscale * count_i;
        break;
      case task_type_rt_tchem:
        cost = wscale * count_i;
        break;
      case task_type_rt_advance_cell_time:
      case task_type_rt_collect_times:
        cost = wscale;
        break;
      case task_type_csds:
        cost =
            wscale * (count_i + gcount_i + scount_i + sink_count_i + bcount_i);
        break;
      case task_type_kick1:
        cost =
            wscale * (count_i + gcount_i + scount_i + sink_count_i + bcount_i);
        break;
      case task_type_kick2:
        cost =
            wscale * (count_i + gcount_i + scount_i + sink_count_i + bcount_i);
        break;
      case task_type_timestep:
        cost =
            wscale * (count_i + gcount_i + scount_i + sink_count_i + bcount_i);
        break;
      case task_type_timestep_limiter:
        cost = wscale * count_i;
        break;
      case task_type_timestep_sync:
        cost = wscale * count_i;
        break;
      case task_type_pack:
      case task_type_unpack:
        if (t->subtype == task_subtype_limiter ||
            t->subtype == task_subtype_chemistry_flux_prep ||
            t->subtype == task_subtype_part_sink_formation)
          cost = wscale * count_i;
        else if (t->subtype == task_subtype_gpart)
          cost = wscale * gcount_i;
        break;
      case task_type_send:
        if (count_i < 1e5)
          cost = 10.f * (wscale * count_i) * count_i;
        else
          cost = 2e9;
        break;
      case task_type_recv:
        if (count_i < 1e5)
          cost = 5.f * (wscale * count_i) * count_i;
        else
          cost = 1e9;
        break;
      default:
        cost = 0;
        break;
    }
    t->weight += cost;
  }

  if (verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());

  /* int min = tasks[0].weight, max = tasks[0].weight;
  for ( int k = 1 ; k < nr_tasks ; k++ )
      if ( tasks[k].weight < min )
          min = tasks[k].weight;
      else if ( tasks[k].weight > max )
          max = tasks[k].weight;
  message( "task weights are in [ %i , %i ]." , min , max ); */
}

/**
 * @brief #threadpool_map function which runs through the task
 *        graph and re-computes the task wait counters.
 *
 * @param map_data the index of tasks in this pool thread.
 * @param num_elements the number of indexes in this pool thread
 * @param extra_data The scheduler.
 */
void scheduler_rewait_mapper(void *map_data, int num_elements,
                             void *extra_data) {
  struct scheduler *s = (struct scheduler *)extra_data;
  const int *tid = (int *)map_data;

  for (int ind = 0; ind < num_elements; ind++) {
    struct task *t = &s->tasks[tid[ind]];

    /* Ignore skipped tasks. */
    if (t->skip) continue;

    /* Increment the task's own wait counter for the enqueueing. */
    atomic_inc(&t->wait);

#ifdef SWIFT_DEBUG_CHECKS
    /* Check that we don't have more waits that what can be stored. */
    if (t->wait < 0)
      error("Task (type=%s/%s) unlocked by more than %lld tasks!",
            taskID_names[t->type], subtaskID_names[t->subtype],
            (1LL << (8 * sizeof(t->wait) - 1)) - 1);
#endif

    /* Sets the waits of the dependencies */
    for (int k = 0; k < t->nr_unlock_tasks; k++) {
      struct task *u = t->unlock_tasks[k];
      atomic_inc(&u->wait);
    }
  }
}

/**
 * @brief #threadpool_map function which runs through the task graph and
 *        enqueues the ready tasks.
 *
 * @param map_data the index of tasks in this pool thread.
 * @param num_elements the number of indexes in this pool thread
 * @param extra_data The scheduler.
 */
void scheduler_enqueue_mapper(void *map_data, int num_elements,
                              void *extra_data) {
  struct scheduler *s = (struct scheduler *)extra_data;
  const int *tid = (int *)map_data;
  struct task *tasks = s->tasks;
  for (int ind = 0; ind < num_elements; ind++) {
    struct task *t = &tasks[tid[ind]];
    if (atomic_dec(&t->wait) == 1 && !t->skip) {
      scheduler_enqueue(s, t);
    }
  }
  pthread_cond_broadcast(&s->sleep_cond);
}

#if defined(WITH_MPI) && defined(SWIFT_DEBUG_CHECKS)

/**
 * @brief Per-peer, per-subtype digest of the MPI tasks a rank has activated.
 *
 * Exchanged wholesale between all ranks so that each rank can confront its
 * own activation set with its peers'.
 */
struct scheduler_mpi_digest {

  /*! Number of activated send tasks of this subtype towards the peer. */
  int send_count;

  /*! Number of activated recv tasks of this subtype from the peer. */
  int recv_count;

  /*! XOR over the cell MPI tags carried by those sends. */
  long long send_tag_xor;

  /*! XOR over the cell MPI tags carried by those recvs. */
  long long recv_tag_xor;
};

/**
 * @brief Peer rank an activated communication task talks to.
 *
 * Derived exactly as scheduler_enqueue() derives it for the MPI_Isend() and
 * MPI_Irecv() themselves.
 *
 * @param t The communication #task.
 */
static int scheduler_mpi_task_peer(const struct task *t) {

  if (t->type == task_type_send) {
    if (t->cj == NULL) error("Send task with no destination cell.");
    return t->cj->nodeID;
  }

  /* The inverted part_hii_tag recv carries its source in cj, every other
   * recv in ci (see the source-rank note in scheduler_enqueue). */
  const struct cell *source =
      (t->subtype == task_subtype_part_hii_tag) ? t->cj : t->ci;
  if (source == NULL) error("Recv task with no source cell.");
  return source->nodeID;
}

/**
 * @brief List this rank's activated communications with one peer for one
 * subtype, so that a mismatch can be diffed against the peer's own listing.
 *
 * @param s The #scheduler.
 * @param peer The peer rank of interest.
 * @param subtype The task subtype of interest.
 */
static void scheduler_report_mpi_activations(const struct scheduler *s,
                                             const int peer,
                                             const int subtype) {
  for (int k = 0; k < s->active_count; k++) {

    const struct task *t = &s->tasks[s->tid_active[k]];
    if (t->type != task_type_send && t->type != task_type_recv) continue;
    if (t->subtype != subtype) continue;
    if (scheduler_mpi_task_peer(t) != peer) continue;

    message("activated %s/%s tag=%lld peer=%d cell=%lld depth=%d count=%d",
            taskID_names[t->type], subtaskID_names[t->subtype], t->flags, peer,
            t->ci->cellID, t->ci->depth, t->ci->hydro.count);
  }
}

/**
 * @brief Verify that every activated MPI task has its counterpart activated
 * on the peer rank.
 *
 * An MPI send whose matching recv was never unskipped on the peer (or the
 * reverse) does not raise any error: the step simply never completes, one
 * rank spinning in task_lock() on a request nobody will ever satisfy while
 * the others wait in the next collective. That silence is what makes
 * activation asymmetries so expensive to diagnose, so this check gives them
 * a voice.
 *
 * Each rank reduces its activated send/recv set to a digest indexed by
 * (peer, subtype), holding a count and the XOR of the cell MPI tags. One
 * MPI_Alltoall then lets every rank compare its sends towards a peer against
 * that peer's recvs from it, and vice versa. The work is O(activated tasks)
 * plus O(nr_nodes * task_subtype_count) for the digest itself.
 *
 * When the counts differ by exactly one, the XOR of the two tag digests is
 * the tag of the single unmatched cell, since every matched pair cancels.
 *
 * Must be called by every rank at the same point of the step, before the
 * runners are let loose on the queues.
 *
 * @param s The #scheduler.
 */
void scheduler_check_mpi_activation_symmetry(struct scheduler *s) {

  int nr_nodes = 1, nodeID = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);
  MPI_Comm_rank(MPI_COMM_WORLD, &nodeID);
  if (nr_nodes <= 1) return;

  const size_t nr_entries = (size_t)nr_nodes * task_subtype_count;
  struct scheduler_mpi_digest *mine =
      (struct scheduler_mpi_digest *)calloc(nr_entries, sizeof(*mine));
  struct scheduler_mpi_digest *theirs =
      (struct scheduler_mpi_digest *)calloc(nr_entries, sizeof(*theirs));
  if (mine == NULL || theirs == NULL)
    error("Failed to allocate the MPI activation digests.");

  /* Reduce this rank's activated communications to the digest. */
  for (int k = 0; k < s->active_count; k++) {

    const struct task *t = &s->tasks[s->tid_active[k]];
    if (t->type != task_type_send && t->type != task_type_recv) continue;

    const int peer = scheduler_mpi_task_peer(t);
    if (peer < 0 || peer >= nr_nodes)
      error("Communication task with an out-of-range peer rank %d.", peer);

    struct scheduler_mpi_digest *d =
        &mine[(size_t)peer * task_subtype_count + t->subtype];
    if (t->type == task_type_send) {
      d->send_count++;
      d->send_tag_xor ^= t->flags;
    } else {
      d->recv_count++;
      d->recv_tag_xor ^= t->flags;
    }
  }

  /* Every rank hands each peer the slice of the digest that concerns it. */
  const int slice = task_subtype_count * sizeof(struct scheduler_mpi_digest);
  if (MPI_Alltoall(mine, slice, MPI_BYTE, theirs, slice, MPI_BYTE,
                   MPI_COMM_WORLD) != MPI_SUCCESS)
    error("Failed to exchange the MPI activation digests.");

  for (int peer = 0; peer < nr_nodes; peer++) {
    if (peer == nodeID) continue;

    for (int st = 0; st < task_subtype_count; st++) {

      const struct scheduler_mpi_digest *m =
          &mine[(size_t)peer * task_subtype_count + st];
      const struct scheduler_mpi_digest *o =
          &theirs[(size_t)peer * task_subtype_count + st];

      if (m->send_count != o->recv_count ||
          m->send_tag_xor != o->recv_tag_xor ||
          m->recv_count != o->send_count || m->recv_tag_xor != o->send_tag_xor)
        scheduler_report_mpi_activations(s, peer, st);

      /* My sends towards the peer are the peer's recvs from me. */
      if (m->send_count != o->recv_count || m->send_tag_xor != o->recv_tag_xor)
        error(
            "MPI activation asymmetry: rank %d activated %d send(s) of "
            "subtype %s towards rank %d, which activated %d matching "
            "recv(s). Unmatched cell tag (exact when the counts differ by "
            "one): %lld.",
            nodeID, m->send_count, subtaskID_names[st], peer, o->recv_count,
            m->send_tag_xor ^ o->recv_tag_xor);

      /* My recvs from the peer are the peer's sends towards me. */
      if (m->recv_count != o->send_count || m->recv_tag_xor != o->send_tag_xor)
        error(
            "MPI activation asymmetry: rank %d activated %d recv(s) of "
            "subtype %s from rank %d, which activated %d matching send(s). "
            "Unmatched cell tag (exact when the counts differ by one): %lld.",
            nodeID, m->recv_count, subtaskID_names[st], peer, o->send_count,
            m->recv_tag_xor ^ o->send_tag_xor);
    }
  }

  free(mine);
  free(theirs);
}
#endif /* WITH_MPI && SWIFT_DEBUG_CHECKS */

/**
 * @brief Start the scheduler, i.e. fill the queues with ready tasks.
 *
 * @param s The #scheduler.
 */
void scheduler_start(struct scheduler *s) {

  /* Re-wait the tasks. */
  if (s->active_count > 1000) {
    threadpool_map(s->threadpool, scheduler_rewait_mapper, s->tid_active,
                   s->active_count, sizeof(int), threadpool_auto_chunk_size, s);
  } else {
    scheduler_rewait_mapper(s->tid_active, s->active_count, s);
  }

  /* Loop over the tasks and enqueue whoever is ready. */
  if (s->active_count > 1000) {
    threadpool_map(s->threadpool, scheduler_enqueue_mapper, s->tid_active,
                   s->active_count, sizeof(int), threadpool_auto_chunk_size, s);
  } else {
    scheduler_enqueue_mapper(s->tid_active, s->active_count, s);
  }

  /* Clear the list of active tasks. */
  s->active_count = 0;

  /* To be safe, fire of one last sleep_cond in a safe way. */
  pthread_mutex_lock(&s->sleep_mutex);
  pthread_cond_broadcast(&s->sleep_cond);
  pthread_mutex_unlock(&s->sleep_mutex);
}

#ifdef WITH_MPI
/**
 * @brief Size in bytes of the data of one gas particle in a packed message.
 *
 * @param t The send or recv #task of a packed message.
 */
static size_t scheduler_packed_part_size(const struct task *t) {
  if (t->subtype == task_subtype_limiter) return sizeof(timebin_t);
  if (t->subtype == task_subtype_part_sink_formation)
    return sink_formation_gas_data_size();
  return chemistry_flux_theta_size();
}
#endif

/**
 * @brief Put a task on one of the queues.
 *
 * @param s The #scheduler.
 * @param t The #task.
 */
void scheduler_enqueue(struct scheduler *s, struct task *t) {

  /* Ignore skipped tasks */
  if (t->skip) return;

  /* If this is an implicit task, just pretend it's done. */
  if (t->implicit) {
#ifdef SWIFT_DEBUG_CHECKS
    t->ti_run = s->space->e->ti_current;

    /* Mark that we have run this task on these cells */
    if (t->ci != NULL) {
      t->ci->tasks_executed[t->type]++;
      t->ci->subtasks_executed[t->subtype]++;
    }
    if (t->cj != NULL) {
      t->cj->tasks_executed[t->type]++;
      t->cj->subtasks_executed[t->subtype]++;
    }
#endif
    t->skip = 1;
    for (int j = 0; j < t->nr_unlock_tasks; j++) {
      struct task *t2 = t->unlock_tasks[j];
      if (atomic_dec(&t2->wait) == 1) scheduler_enqueue(s, t2);
    }
  }

  /* Otherwise, look for a suitable queue. */
  else {
#ifdef WITH_MPI
    int err = MPI_SUCCESS;
#endif

    /* Find the previous owner for each task type, and do
     * any pre-processing needed. */
    short int qid = -1;
    short int *owner = NULL;
    switch (t->type) {
      case task_type_self:
        if (t->subtype == task_subtype_grav ||
            t->subtype == task_subtype_external_grav) {
          qid = t->ci->grav.super->owner;
          owner = &t->ci->grav.super->owner;
        } else if (t->subtype == task_subtype_stars_radiation_in ||
                   t->subtype == task_subtype_stars_radiation_out) {
          qid = -1;
        } else {
          qid = t->ci->hydro.super->owner;
          owner = &t->ci->hydro.super->owner;
        }
        break;
      case task_type_sort:
      case task_type_ghost:
      case task_type_drift_part:
        qid = t->ci->hydro.super->owner;
        owner = &t->ci->hydro.super->owner;
        break;
      case task_type_drift_gpart:
        qid = t->ci->grav.super->owner;
        owner = &t->ci->grav.super->owner;
        break;
      case task_type_kick1:
      case task_type_kick2:
      case task_type_stars_ghost:
      case task_type_csds:
      case task_type_stars_sort:
      case task_type_timestep:
        qid = t->ci->super->owner;
        owner = &t->ci->super->owner;
        break;
      case task_type_stars_hii_ionization_feedback:
        qid = t->ci->stars.radiation_level->owner;
        owner = &t->ci->stars.radiation_level->owner;
        break;
      case task_type_pair:
        qid = t->ci->super->owner;
        owner = &t->ci->super->owner;
        if ((qid < 0) ||
            ((t->cj->super->owner > -1) &&
             (s->queues[qid].count > s->queues[t->cj->super->owner].count))) {
          qid = t->cj->super->owner;
          owner = &t->cj->super->owner;
        }
        break;
      case task_type_recv:
#ifdef WITH_MPI
      {
        size_t size = 0;              /* Size in bytes. */
        size_t count = 0;             /* Number of elements to receive */
        MPI_Datatype type = MPI_BYTE; /* Type of the elements */
        void *buff = NULL;            /* Buffer to accept elements */

        if (t->subtype == task_subtype_tend) {

          count = size = t->ci->mpi.pcell_size * sizeof(struct pcell_step);
          buff = t->buff = malloc(count);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");

        } else if (t->subtype == task_subtype_part_swallow) {

          count = size =
              t->ci->hydro.count * sizeof(struct black_holes_part_data);
          buff = t->buff = malloc(count);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");

        } else if (t->subtype == task_subtype_bpart_merger) {
          count = size =
              sizeof(struct black_holes_bpart_data) * t->ci->black_holes.count;
          buff = t->buff = malloc(count);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");

        } else if (t->subtype == task_subtype_part_hii_tag) {

          /* Activated by cell_unskip.c's boundary radiation-pair
           * handling (scheduler_activate_recv_by_node on the foreign gas
           * side's owner, gated on that side's own local pass being
           * active this step). */
          count = size = t->ci->hydro.count * sizeof(struct hii_tag_report);
          buff = t->buff = malloc(size);

        } else if (t->subtype == task_subtype_part_hii_state) {

          /* Activated unconditionally for any active boundary radiation
           * pair (cell_unskip.c), same mechanism as part_hii_tag above. */
          count = size = t->ci->hydro.count * sizeof(struct hii_state_update);
          buff = t->buff = malloc(size);

        } else if (t->subtype == task_subtype_sink_gas_swallow) {
          count = size = t->ci->hydro.count * sizeof(struct sink_part_data);
          buff = t->buff = malloc(count);

        } else if (t->subtype == task_subtype_sink_merger) {
          count = size = sizeof(struct sink_sink_data) * t->ci->sinks.count;
          buff = t->buff = malloc(count);
        } else if (t->subtype == task_subtype_xv ||
                   t->subtype == task_subtype_rho ||
                   t->subtype == task_subtype_gradient ||
                   t->subtype == task_subtype_rt_gradient ||
                   t->subtype == task_subtype_rt_transport ||
                   t->subtype == task_subtype_part_prep1) {

          count = t->ci->hydro.count;
          size = count * sizeof(struct part);
          type = part_mpi_type;
          buff = t->ci->hydro.parts;

        } else if (t->subtype == task_subtype_limiter ||
                   t->subtype == task_subtype_chemistry_flux_prep ||
                   t->subtype == task_subtype_part_sink_formation) {

          size = count = t->ci->hydro.count * scheduler_packed_part_size(t);
          if (posix_memalign((void **)&buff, SWIFT_CACHE_ALIGNMENT, count) != 0)
            error("Error allocating %s recv buffer",
                  subtaskID_names[t->subtype]);
          type = MPI_BYTE;
          t->buff = buff;
          task_get_unique_dependent(t)->buff = buff;

        } else if (t->subtype == task_subtype_gpart) {

          count = t->ci->grav.count;
#ifdef SWIFT_DEBUG_CHECKS
          /* Mirror of the send-side check: bound against the top-level
           * cell's real allocation via pointer arithmetic. */
          {
            const ptrdiff_t rel_end = (t->ci->grav.parts_foreign + count) -
                                      t->ci->top->grav.parts_foreign;
            if (rel_end > t->ci->top->grav.count_total)
              error(
                  "Posting a gpart recv beyond the top-level cell's "
                  "capacity: rel_end=%td top->grav.count_total=%d "
                  "t->ci->cellID=%lld t->ci->depth=%d "
                  "t->ci->top->cellID=%lld t->ci->top->grav.count=%d",
                  rel_end, t->ci->top->grav.count_total, t->ci->cellID,
                  t->ci->depth, t->ci->top->cellID, t->ci->top->grav.count);
          }
#endif
          size = count * sizeof(struct gpart_foreign);
          type = gpart_foreign_mpi_type;
          buff = t->ci->grav.parts_foreign;

        } else if (t->subtype == task_subtype_fof) {

          count = t->ci->grav.count;
          size = count * sizeof(struct gpart_fof_foreign);
          type = gpart_fof_foreign_mpi_type;
          buff = t->ci->grav.parts_fof_foreign;

        } else if (t->subtype == task_subtype_spart_density ||
                   t->subtype == task_subtype_spart_prep2 ||
                   t->subtype == task_subtype_spart_prep3 ||
                   t->subtype == task_subtype_spart_prep4) {

          count = t->ci->stars.count;
          size = count * sizeof(struct spart);
          type = spart_mpi_type;
          buff = t->ci->stars.parts;

        } else if (t->subtype == task_subtype_bpart_rho ||
                   t->subtype == task_subtype_bpart_feedback) {

          count = t->ci->black_holes.count;
          size = count * sizeof(struct bpart);
          type = bpart_mpi_type;
          buff = t->ci->black_holes.parts;

        } else if (t->subtype == task_subtype_sink_rho ||
                   t->subtype == task_subtype_sink_xv) {

          count = t->ci->sinks.count;
          size = count * sizeof(struct sink);
          type = sink_mpi_type;
          buff = t->ci->sinks.parts;

          /* TODO: sf_sinks and sf will use the same function and
             structs. Hence, add  || (t->subtype ==
             task_subtype_sf_sinks_counts) */
        } else if (t->subtype == task_subtype_sf_counts) {

          count = size = t->ci->mpi.pcell_size * sizeof(struct pcell_sf_stars);
          buff = t->buff = malloc(count);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");

        } else if (t->subtype == task_subtype_grav_counts) {
          /* Note: This is used for star and sink formation */
          count = size = t->ci->mpi.pcell_size * sizeof(struct pcell_sf_grav);
          buff = t->buff = malloc(count);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");

        } else if (t->subtype == task_subtype_sink_formation_counts) {

          count = size =
              t->ci->mpi.pcell_size * sizeof(struct pcell_sink_formation_sinks);
          buff = t->buff = malloc(count);

        } else {
          error("Unknown communication sub-type");
        }

        /* Source-rank derivation. Every other recv
         * subtype's t->ci is the FOREIGN cell, so t->ci->nodeID is the
         * source. The inverted part_hii_tag recv is the one exception:
         * t->ci is the OWNER's own local cell (needed for its hydro.count
         * and tag), so the source instead comes from t->cj, which
         * engine_addtasks_send_hydro set to carry the computing rank's
         * identity (existing recvs never use cj, leaving the field free). */
        const int source = (t->subtype == task_subtype_part_hii_tag)
                               ? t->cj->nodeID
                               : t->ci->nodeID;

        err = MPI_Irecv(buff, count, type, source, t->flags,
                        subtaskMPI_comms[t->subtype], &t->req);

        if (err != MPI_SUCCESS) {
          mpi_error(err, "Failed to emit irecv for particle data.");
        }

        /* And log, if logging enabled. */
        mpiuse_log_allocation(t->type, t->subtype, &t->req, 1, size, source,
                              t->flags);

        qid = 1 % s->nr_queues;
      }
#else
        error("SWIFT was not compiled with MPI support.");
#endif
      break;
      case task_type_send:
#ifdef WITH_MPI
      {
        size_t size = 0;              /* Size in bytes. */
        size_t count = 0;             /* Number of elements to send */
        MPI_Datatype type = MPI_BYTE; /* Type of the elements */
        void *buff = NULL;            /* Buffer to send */

        if (t->subtype == task_subtype_tend) {

          size = count = t->ci->mpi.pcell_size * sizeof(struct pcell_step);
          buff = t->buff = malloc(size);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");
          cell_pack_end_step(t->ci, (struct pcell_step *)buff);

        } else if (t->subtype == task_subtype_part_swallow) {

          size = count =
              t->ci->hydro.count * sizeof(struct black_holes_part_data);
          buff = t->buff = malloc(size);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");
          cell_pack_part_swallow(t->ci, (struct black_holes_part_data *)buff);

        } else if (t->subtype == task_subtype_bpart_merger) {

          size = count =
              sizeof(struct black_holes_bpart_data) * t->ci->black_holes.count;
          buff = t->buff = malloc(size);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");
          cell_pack_bpart_swallow(t->ci,
                                  (struct black_holes_bpart_data *)t->buff);

        } else if (t->subtype == task_subtype_part_hii_tag) {

          /* Activated by cell_unskip.c's boundary radiation-pair
           * handling, gated on the local (reporting) side's own pass
           * being active this step. Inverted
           * direction: t->ci is the (possibly foreign) cell being reported
           * on, per engine_addtasks_recv_hydro. */
          size = count = t->ci->hydro.count * sizeof(struct hii_tag_report);
          buff = t->buff = malloc(size);
          cell_pack_part_hii_tag(t->ci, (struct hii_tag_report *)t->buff);

        } else if (t->subtype == task_subtype_part_hii_state) {

          /* Activated unconditionally for any active boundary radiation
           * pair, same mechanism as part_hii_tag above. */
          size = count = t->ci->hydro.count * sizeof(struct hii_state_update);
          buff = t->buff = malloc(size);
          cell_pack_part_hii_state(t->ci, (struct hii_state_update *)t->buff);

        } else if (t->subtype == task_subtype_sink_gas_swallow) {

          size = count = t->ci->hydro.count * sizeof(struct sink_part_data);
          buff = t->buff = malloc(size);
          cell_pack_sink_gas_swallow(t->ci, (struct sink_part_data *)buff);

        } else if (t->subtype == task_subtype_sink_merger) {

          size = count = sizeof(struct sink_sink_data) * t->ci->sinks.count;
          buff = t->buff = malloc(size);
          cell_pack_sink_swallow(t->ci, (struct sink_sink_data *)t->buff);

        } else if (t->subtype == task_subtype_xv ||
                   t->subtype == task_subtype_rho ||
                   t->subtype == task_subtype_gradient ||
                   t->subtype == task_subtype_rt_gradient ||
                   t->subtype == task_subtype_rt_transport ||
                   t->subtype == task_subtype_part_prep1) {

          count = t->ci->hydro.count;
          size = count * sizeof(struct part);
          type = part_mpi_type;
          buff = t->ci->hydro.parts;

        } else if (t->subtype == task_subtype_limiter ||
                   t->subtype == task_subtype_chemistry_flux_prep ||
                   t->subtype == task_subtype_part_sink_formation) {

          size = count = t->ci->hydro.count * scheduler_packed_part_size(t);
          type = MPI_BYTE;
          buff = t->buff;

        } else if (t->subtype == task_subtype_gpart) {

          count = t->ci->grav.count;
#ifdef SWIFT_DEBUG_CHECKS
          /* A sub-cell's own count_total is a zero-headroom split-time
           * snapshot (cell_split.c), not a live capacity ceiling. Only
           * the top-level cell owns real, headroom-bearing storage. Bound
           * against the top's allocation via pointer arithmetic instead. */
          {
            const ptrdiff_t rel_end =
                (t->ci->grav.parts + count) - t->ci->top->grav.parts;
            if (rel_end > t->ci->top->grav.count_total)
              error(
                  "Sending a gpart buffer beyond the top-level cell's "
                  "capacity: rel_end=%td top->grav.count_total=%d "
                  "t->ci->cellID=%lld t->ci->depth=%d "
                  "t->ci->top->cellID=%lld t->ci->top->grav.count=%d",
                  rel_end, t->ci->top->grav.count_total, t->ci->cellID,
                  t->ci->depth, t->ci->top->cellID, t->ci->top->grav.count);
          }
#endif
          size = count * sizeof(struct gpart_foreign);
          type = gpart_foreign_mpi_type;
          buff = t->buff;

        } else if (t->subtype == task_subtype_fof) {

          count = t->ci->grav.count;
          size = count * sizeof(struct gpart_fof_foreign);
          type = gpart_fof_foreign_mpi_type;
          buff = t->buff;

        } else if (t->subtype == task_subtype_spart_density ||
                   t->subtype == task_subtype_spart_prep2 ||
                   t->subtype == task_subtype_spart_prep3 ||
                   t->subtype == task_subtype_spart_prep4) {

          count = t->ci->stars.count;
          size = count * sizeof(struct spart);
          type = spart_mpi_type;
          buff = t->ci->stars.parts;

        } else if (t->subtype == task_subtype_bpart_rho ||
                   t->subtype == task_subtype_bpart_feedback) {

          count = t->ci->black_holes.count;
          size = count * sizeof(struct bpart);
          type = bpart_mpi_type;
          buff = t->ci->black_holes.parts;

        } else if (t->subtype == task_subtype_sink_rho ||
                   t->subtype == task_subtype_sink_xv) {

          count = t->ci->sinks.count;
          size = count * sizeof(struct sink);
          type = sink_mpi_type;
          buff = t->ci->sinks.parts;

          /* TODO: sf_sinks and sf will use the same function and
             structs. Hence, add  || (t->subtype ==
             task_subtype_sf_sinks_counts) */
        } else if (t->subtype == task_subtype_sf_counts) {

          size = count = t->ci->mpi.pcell_size * sizeof(struct pcell_sf_stars);
          buff = t->buff = malloc(size);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");
          cell_pack_sf_counts(t->ci, (struct pcell_sf_stars *)t->buff);

        } else if (t->subtype == task_subtype_grav_counts) {
          /* Note: This is used for star and sink formation */
          size = count = t->ci->mpi.pcell_size * sizeof(struct pcell_sf_grav);
          buff = t->buff = malloc(size);
          if (buff == NULL)
            error("Failed to allocate an MPI communication buffer.");
          cell_pack_grav_counts(t->ci, (struct pcell_sf_grav *)t->buff);

        } else if (t->subtype == task_subtype_sink_formation_counts) {

          size = count =
              t->ci->mpi.pcell_size * sizeof(struct pcell_sink_formation_sinks);
          buff = t->buff = malloc(size);
          cell_pack_sink_formation_counts(
              t->ci, (struct pcell_sink_formation_sinks *)t->buff);

        } else {
          error("Unknown communication sub-type");
        }

        if (size > s->mpi_message_limit) {
          err = MPI_Isend(buff, count, type, t->cj->nodeID, t->flags,
                          subtaskMPI_comms[t->subtype], &t->req);
        } else {
          err = MPI_Issend(buff, count, type, t->cj->nodeID, t->flags,
                           subtaskMPI_comms[t->subtype], &t->req);
        }

        if (err != MPI_SUCCESS) {
          mpi_error(err, "Failed to emit isend for particle data.");
        }

        /* And log, if logging enabled. */
        mpiuse_log_allocation(t->type, t->subtype, &t->req, 1, size,
                              t->cj->nodeID, t->flags);

        qid = 0;
      }
#else
        error("SWIFT was not compiled with MPI support.");
#endif
      break;
      default:
        qid = -1;
    }

    if (qid >= s->nr_queues) error("Bad computed qid.");

    /* If no qid, pick a random queue. */
    if (qid < 0) qid = rand() % s->nr_queues;

    /* Save qid as owner for next time a task accesses this cell. */
    if (owner != NULL) *owner = qid;

    /* Increase the waiting counter. */
    atomic_inc(&s->waiting);

    /* Insert the task into that queue. */
    queue_insert(&s->queues[qid], t);
  }
}

/**
 * @brief Take care of a tasks dependencies.
 *
 * @param s The #scheduler.
 * @param t The finished #task.
 *
 * @return A pointer to the next task, if a suitable one has
 *         been identified.
 */
struct task *scheduler_done(struct scheduler *s, struct task *t) {
  /* Release whatever locks this task held. */
  if (!t->implicit) task_unlock(t);

  /* Loop through the dependencies and add them to a queue if
     they are ready. */
  for (int k = 0; k < t->nr_unlock_tasks; k++) {
    struct task *t2 = t->unlock_tasks[k];
    if (t2->skip) continue;

    const int res = atomic_dec(&t2->wait);
    if (res < 1) {
      error("Negative wait!");
    } else if (res == 1) {
      scheduler_enqueue(s, t2);
    }
  }

  /* Task definitely done, signal any sleeping runners. */
  if (!t->implicit) {
    t->toc = getticks();
    t->total_ticks += t->toc - t->tic;
    pthread_mutex_lock(&s->sleep_mutex);
    atomic_dec(&s->waiting);
    pthread_cond_broadcast(&s->sleep_cond);
    pthread_mutex_unlock(&s->sleep_mutex);
  }

  /* Mark the task as skip. */
  t->skip = 1;

  /* Return the next best task. Note that we currently do not
     implement anything that does this, as getting it to respect
     priorities is too tricky and currently unnecessary. */
  return NULL;
}

/**
 * @brief Resolve a single dependency by hand.
 *
 * @param s The #scheduler.
 * @param t The dependent #task.
 *
 * @return A pointer to the next task, if a suitable one has
 *         been identified.
 */
struct task *scheduler_unlock(struct scheduler *s, struct task *t) {
  /* Loop through the dependencies and add them to a queue if
     they are ready. */
  for (int k = 0; k < t->nr_unlock_tasks; k++) {
    struct task *t2 = t->unlock_tasks[k];
    const int res = atomic_dec(&t2->wait);
    if (res < 1) {
      error("Negative wait!");
    } else if (res == 1) {
      scheduler_enqueue(s, t2);
    }
  }

  /* Task definitely done. */
  if (!t->implicit) {
    t->toc = getticks();
    t->total_ticks += t->toc - t->tic;
    pthread_mutex_lock(&s->sleep_mutex);
    atomic_dec(&s->waiting);
    pthread_cond_broadcast(&s->sleep_cond);
    pthread_mutex_unlock(&s->sleep_mutex);
  }

  /* Return the next best task. Note that we currently do not
     implement anything that does this, as getting it to respect
     priorities is too tricky and currently unnecessary. */
  return NULL;
}

/**
 * Take note of the time at which a task was successfully fetched from the
 * queue.
 *
 * @param s The #scheduler.
 */
void scheduler_mark_last_fetch(struct scheduler *s) {

#if defined(SWIFT_DEBUG_CHECKS)
  if (s->deadlock_waiting_time_ms <= 0.f) return;

  ticks now = getticks();
  ticks last = s->last_successful_task_fetch;
  while (atomic_cas(&s->last_successful_task_fetch, last, now) != last) {
    now = getticks();
    last = s->last_successful_task_fetch;
  }
#endif
}

/**
 * Abort the run if you're stuck doing nothing for too long.
 * This function is intended to abort the mission if you're
 * deadlocked somewhere and somehow. You might get core dumps
 * this way. Alternatively, you might manually set a breakpoint
 * with gdb when this function is called.
 *
 * @param s The #scheduler.
 */
void scheduler_check_deadlock(struct scheduler *s) {

#if defined(SWIFT_DEBUG_CHECKS)
  if (s->deadlock_waiting_time_ms <= 0.f) return;

  /* lock_lock(&s->last_task_fetch_lock); */
  ticks now = getticks();
  ticks last = s->last_successful_task_fetch;

  if (last == 0LL) {
    /* Ensure that the first check each engine_launch doesn't fail. There is no
     * guarantee how long it will take from the point where
     * last_successful_task_fetch was reset to get to this point. A poorly
     * chosen scheduler->deadlock_waiting_time_ms may abort a big run in places
     * where there is no deadlock. Better safe than sorry, so at start-up, the
     * last successful task fetch time is marked as 0. So we just exit without
     * checking the time. */
    while (atomic_cas(&s->last_successful_task_fetch, last, now) != last) {
      now = getticks();
      last = s->last_successful_task_fetch;
    }
    return;
  }

  /* ticks on different CPUs may disagree a bit. So we may end up
   * with last > now, and consequently negative idle time, which
   * then overflows unsigned long longs and gives false positives. */
  const ticks big = max(now, last);
  const ticks small = min(now, last);
  const double idle_time = clocks_diff_ticks(big, small);

  if (idle_time > s->deadlock_waiting_time_ms) {
    message(
        "Detected what looks like a deadlock after %g ms of no new task being "
        "fetched from queues. Dumping diagnostic data.",
        idle_time);
    engine_dump_diagnostic_data(s->e);
    error("Aborting now.");
  }
#endif
}

/**
 * @brief Get a task, preferably from the given queue.
 *
 * @param s The #scheduler.
 * @param qid The ID of the preferred #queue.
 * @param prev the previous task that was run.
 *
 * @return A pointer to a #task or @c NULL if there are no available tasks.
 */
struct task *scheduler_gettask(struct scheduler *s, int qid,
                               const struct task *prev) {
  struct task *res = NULL;
  const int nr_queues = s->nr_queues;
  unsigned int seed = qid;

  /* Check qid. */
  if (qid >= nr_queues || qid < 0) error("Bad queue ID.");

  /* Loop as long as there are tasks... */
  while (s->waiting > 0 && res == NULL) {
    /* Try more than once before sleeping. */
    for (int tries = 0; res == NULL && s->waiting && tries < scheduler_maxtries;
         tries++) {
      /* Try to get a task from the suggested queue. */
      if (s->queues[qid].count > 0 || s->queues[qid].count_incoming > 0) {
        TIMER_TIC
        res = queue_gettask(&s->queues[qid], prev, 0);
        TIMER_TOC(timer_qget);
        if (res != NULL) break;
      }

      /* If unsuccessful, try stealing from the other queues. */
      if (s->flags & scheduler_flag_steal) {
        int count = 0, qids[nr_queues];
        for (int k = 0; k < nr_queues; k++)
          if (s->queues[k].count > 0 || s->queues[k].count_incoming > 0) {
            qids[count++] = k;
          }
        for (int k = 0; k < scheduler_maxsteal && count > 0; k++) {
          const int ind = rand_r(&seed) % count;
          TIMER_TIC
          res = queue_gettask(&s->queues[qids[ind]], prev, 0);
          TIMER_TOC(timer_qsteal);
          if (res != NULL) {
            break;
          } else {
            qids[ind] = qids[--count];
          }
        }
        if (res != NULL) break;
      }
    }

/* If we failed, take a short nap. */
#ifdef WITH_MPI
    if (res == NULL && qid > 1)
#else
    if (res == NULL)
#endif
    {
      pthread_mutex_lock(&s->sleep_mutex);
      res = queue_gettask(&s->queues[qid], prev, 1);
      if (res == NULL && s->waiting > 0) {
        struct timespec ts;
        clock_gettime(scheduler_sleep_clock, &ts);
        ts.tv_nsec += scheduler_sleep_timeout_ms * 1000000L;
        ts.tv_sec += ts.tv_nsec / 1000000000L;
        ts.tv_nsec %= 1000000000L;
        /* Return value deliberately ignored: a timeout, a spurious wake and
         * a real broadcast all fall through to the enclosing
         * while (s->waiting > 0 && res == NULL) loop, which already retries
         * unconditionally regardless of why the wait returned. Do not add a
         * branch on ETIMEDOUT. */
        (void)pthread_cond_timedwait(&s->sleep_cond, &s->sleep_mutex, &ts);
      }
      pthread_mutex_unlock(&s->sleep_mutex);
    }

    scheduler_check_deadlock(s);
  }

  if (res != NULL) {
    scheduler_mark_last_fetch(s);
    /* Start the timer on this task, if we got one. */
    res->tic = getticks();
#ifdef SWIFT_DEBUG_TASKS
    res->rid = qid;
#endif
  }

  /* No milk today. */
  return res;
}

/**
 * @brief Initialize the #scheduler.
 *
 * @param s The #scheduler.
 * @param space The #space we are working with
 * @param nr_tasks The number of tasks to allocate initially.
 * @param nr_queues The number of queues in this scheduler.
 * @param flags The #scheduler flags.
 * @param nodeID The MPI rank
 * @param tp Parallel processing threadpool.
 */
void scheduler_init(struct scheduler *s, struct space *space, int nr_tasks,
                    int nr_queues, unsigned int flags, int nodeID,
                    struct threadpool *tp) {
  /* Init the lock. */
  lock_init(&s->lock);

  /* Allocate the queues. */
  if (swift_memalign("queues", (void **)&s->queues, queue_struct_align,
                     sizeof(struct queue) * nr_queues) != 0)
    error("Failed to allocate queues.");

  /* Initialize each queue. */
  for (int k = 0; k < nr_queues; k++) queue_init(&s->queues[k], NULL);

  /* Init the sleep mutex and cond, on scheduler_sleep_clock so the
   * pthread_cond_timedwait() deadlines in scheduler_gettask() are immune to
   * CLOCK_REALTIME steps (e.g. NTP). */
#ifndef __APPLE__
  pthread_condattr_t sleep_cond_attr;
  if (pthread_condattr_init(&sleep_cond_attr) != 0 ||
      pthread_condattr_setclock(&sleep_cond_attr, scheduler_sleep_clock) != 0 ||
      pthread_cond_init(&s->sleep_cond, &sleep_cond_attr) != 0 ||
      pthread_condattr_destroy(&sleep_cond_attr) != 0)
    error("Failed to initialize sleep barrier.");
#else
  if (pthread_cond_init(&s->sleep_cond, NULL) != 0)
    error("Failed to initialize sleep barrier.");
#endif
  if (pthread_mutex_init(&s->sleep_mutex, NULL) != 0)
    error("Failed to initialize sleep barrier.");

  /* Init the unlocks. */
  if ((s->unlocks = (struct task **)swift_malloc(
           "unlocks", sizeof(struct task *) * scheduler_init_nr_unlocks)) ==
          NULL ||
      (s->unlock_ind = (int *)swift_malloc(
           "unlock_ind", sizeof(int) * scheduler_init_nr_unlocks)) == NULL)
    error("Failed to allocate unlocks.");
  s->nr_unlocks = 0;
  s->size_unlocks = scheduler_init_nr_unlocks;

  /* Set the scheduler variables. */
  s->nr_queues = nr_queues;
  s->flags = flags;
  s->space = space;
  s->nodeID = nodeID;
  s->threadpool = tp;

  /* Init the tasks array. */
  s->size = 0;
  s->tasks = NULL;
  s->tasks_ind = NULL;
  scheduler_reset(s, nr_tasks);

#if defined(SWIFT_DEBUG_CHECKS)
  s->e = space->e;
  s->last_successful_task_fetch = 0LL;
#endif
}

/**
 * @brief Prints the list of tasks to a file
 *
 * @param s The #scheduler
 * @param fileName Name of the file to write to
 */
void scheduler_print_tasks(const struct scheduler *s, const char *fileName) {
  const int nr_tasks = s->nr_tasks, *tid = s->tasks_ind;
  struct task *t, *tasks = s->tasks;

  FILE *file = fopen(fileName, "w");
  if (file == NULL) error("Could not create file '%s'.", fileName);

  fprintf(file, "# Rank  Name  Subname  unlocks  waits\n");

  for (int k = nr_tasks - 1; k >= 0; k--) {
    t = &tasks[tid[k]];
    if (t->skip) continue;
    fprintf(file, "%d %s %s %d %d\n", k, taskID_names[t->type],
            subtaskID_names[t->subtype], t->nr_unlock_tasks, t->wait);
  }

  fclose(file);
}

/**
 * @brief Frees up the memory allocated for this #scheduler
 *
 * @param s The #scheduler
 */
void scheduler_clean(struct scheduler *s) {
  scheduler_free_tasks(s);
  swift_free("unlocks", s->unlocks);
  swift_free("unlock_ind", s->unlock_ind);
  for (int i = 0; i < s->nr_queues; ++i) queue_clean(&s->queues[i]);
  swift_free("queues", s->queues);
}

/**
 * @brief Free the task arrays allocated by this #scheduler.
 *
 * @param s The #scheduler
 */
void scheduler_free_tasks(struct scheduler *s) {
  if (s->tasks != NULL) {
    swift_free("tasks", s->tasks);
    s->tasks = NULL;
  }
  if (s->tasks_ind != NULL) {
    swift_free("tasks_ind", s->tasks_ind);
    s->tasks_ind = NULL;
  }
  if (s->tid_active != NULL) {
    swift_free("tid_active", s->tid_active);
    s->tid_active = NULL;
  }
  s->size = 0;
  s->nr_tasks = 0;
}

/**
 * @brief #threadpool_map function which runs through the task graph and
 *        gathers the time spent in the different task categories.
 *
 * @param map_data the index of tasks in this pool thread.
 * @param num_elements the number of indexes in this pool thread
 * @param extra_data The array to store the times in.
 */
void scheduler_report_task_times_mapper(void *map_data, int num_elements,
                                        void *extra_data) {

  struct task *tasks = (struct task *)map_data;
  float time_local[task_category_count] = {0};
  float *time_global = (float *)extra_data;

  /* Gather the times spent in the different task categories */
  for (int i = 0; i < num_elements; ++i) {

    const struct task *t = &tasks[i];
    const float total_time = clocks_from_ticks(t->total_ticks);
    const enum task_categories cat = task_get_category(t);
    time_local[cat] += total_time;
  }

  /* Update the global counters */
  for (int i = 0; i < task_category_count; ++i) {
    atomic_add_f(&time_global[i], time_local[i]);
  }
}

/**
 * @brief Display the time spent in the different task categories.
 *
 * @param s The #scheduler.
 * @param nr_threads The number of threads used in the engine.
 */
void scheduler_report_task_times(const struct scheduler *s,
                                 const int nr_threads) {

  const ticks tic = getticks();

  /* Total CPU time spent in engine_launch() */
  const float total_tasks_time = clocks_from_ticks(s->total_ticks) * nr_threads;

  if (total_tasks_time > 0.) {

    /* Initialise counters */
    float time[task_category_count] = {0};
    threadpool_map(s->threadpool, scheduler_report_task_times_mapper, s->tasks,
                   s->nr_tasks, sizeof(struct task), threadpool_auto_chunk_size,
                   time);

    /* Compute the dead time */
    float total_time = 0.;
    for (int i = 0; i < task_category_count; ++i) {
      total_time += time[i];
    }
    const float dead_time = total_tasks_time - total_time;

    message("*** CPU time spent in different task categories:");
    for (int i = 0; i < task_category_count; ++i) {
      message("*** %20s: %12.2f %s (%.2f %%)", task_category_names[i], time[i],
              clocks_getunit(), time[i] / total_tasks_time * 100.);
    }
    message("*** %20s: %12.2f %s (%.2f %%)", "dead time", dead_time,
            clocks_getunit(), dead_time / total_tasks_time * 100.);
    message("*** %20s: %12.2f %s (%.2f %%)", "total", total_tasks_time,
            clocks_getunit(), total_tasks_time / total_tasks_time * 100.);
  }

  /* Done. Report the time spent doing this analysis */
  message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
          clocks_getunit());
}
