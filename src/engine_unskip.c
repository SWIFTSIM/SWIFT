/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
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

/* This object's header. */
#include "engine.h"

/* Local headers. */
#include "active.h"
#include "cell.h"
#include "memswap.h"

/* Load the profiler header, if needed. */
#ifdef WITH_PROFILER
#include <gperftools/profiler.h>
#endif

/**
 * @brief Broad categories of tasks.
 *
 * Each category is unskipped independently
 * of the others.
 */
enum task_broad_types {
  task_broad_types_hydro = 1,
  task_broad_types_gravity,
  task_broad_types_stars,
  task_broad_types_sinks,
  task_broad_types_black_holes,
  task_broad_types_rt,
  task_broad_types_count,
};

/**
 * @brief Meta-data for the unskipping
 */
struct unskip_data {

  /*! The #engine */
  struct engine *e;

  /*! Pointer to the start of the list of cells to unskip */
  int *list_base;

  /*! Number of times the list has been duplicated */
  int multiplier;

  /*! The number of active cells (without dulication) */
  int num_active_cells;

  /*! The #task_broad_types corresponding to each copy of the list */
  enum task_broad_types task_types[task_broad_types_count];

  /*! Sorted indices of the top-level cells whose gravity unskip is split
   * over the threads (and must hence be skipped by the regular mapper) */
  const int *grav_split_cells;

  /*! Number of entries in grav_split_cells */
  int nr_grav_split_cells;
};

/*! Smallest number of #gpart in a top-level cell for its gravity unskip to be
 * split over the threads */
#define engine_unskip_grav_split_min_count 1000

/**
 * @brief A unit of work of the split gravity unskip.
 */
struct engine_unskip_grav_item {

  /*! The cell to work on */
  struct cell *c;

  /*! The task to unskip (only for engine_unskip_grav_item_task) */
  struct task *t;

  /*! The second cell of a mesh check piece (NULL for a self-interaction) */
  struct cell *cj;

  /*! What to do with the cell (#engine_unskip_grav_item_type) */
  int type;
};

/*! The different kinds of #engine_unskip_grav_item */
enum engine_unskip_grav_item_type {

  /*! Unskip the whole hierarchy below the cell */
  engine_unskip_grav_item_hierarchy,

  /*! Unskip one of the c->grav.grav tasks of the cell */
  engine_unskip_grav_item_task,

  /*! Unskip the other tasks of the cell */
  engine_unskip_grav_item_others,

  /*! Check recursively whether the mesh can still be used in a (pair of)
   * cell(s) of the mesh check of a top-level cell */
  engine_unskip_grav_item_mesh_subtree,

  /*! Check whether the progeny pairs of a (pair of) cell(s) of the mesh
   * check that use the mesh can still do so */
  engine_unskip_grav_item_mesh_leaf,
};

/**
 * @brief A growing list of #engine_unskip_grav_item.
 */
struct engine_unskip_grav_items {
  struct engine_unskip_grav_item *items;
  int count;
  int size;
};

/**
 * @brief Unskip any hydro tasks associated with active cells.
 *
 * @param c The cell.
 * @param e The engine.
 */
static void engine_do_unskip_hydro(struct cell *c, struct engine *e) {

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Ignore empty cells. */
  if (c->hydro.count == 0) return;

#ifndef MPI_SYMMETRIC_FORCE_INTERACTION
  /* Skip inactive cells. */
  if (!cell_is_active_hydro(c, e)) return;
#endif

  /* Recurse */
  if (c->split) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        struct cell *cp = c->progeny[k];
        engine_do_unskip_hydro(cp, e);
      }
    }
  }

  /* Unskip any active tasks. */
  const int forcerebuild = cell_unskip_hydro_tasks(c, &e->sched);
  if (forcerebuild) atomic_inc(&e->forcerebuild);
}

/**
 * @brief Unskip any stars tasks associated with active cells.
 *
 * @param c The cell.
 * @param e The engine.
 * @param with_star_formation Are we running with star formation switched on?
 */
static void engine_do_unskip_stars(struct cell *c, struct engine *e,
                                   const int with_star_formation,
                                   const int with_star_formation_sink) {

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  const int non_empty =
      c->stars.count > 0 || (with_star_formation && c->hydro.count > 0) ||
      (with_star_formation_sink && (c->hydro.count > 0 || c->sinks.count > 0));

  /* Ignore empty cells. */
  if (!non_empty) return;

  const int ci_active = cell_need_activating_stars(c, e, with_star_formation,
                                                   with_star_formation_sink);

  /* Skip inactive cells. */
  if (!ci_active) return;

  /* Recurse */
  if (c->split) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        struct cell *cp = c->progeny[k];
        engine_do_unskip_stars(cp, e, with_star_formation,
                               with_star_formation_sink);
      }
    }
  }

  /* Unskip any active tasks. */
  const int forcerebuild = cell_unskip_stars_tasks(
      c, &e->sched, with_star_formation, with_star_formation_sink);
  if (forcerebuild) atomic_inc(&e->forcerebuild);
}

/**
 * @brief Unskip any black hole tasks associated with active cells.
 *
 * @param c The cell.
 * @param e The engine.
 */
static void engine_do_unskip_black_holes(struct cell *c, struct engine *e) {

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Ignore empty cells. */
  if (c->black_holes.count == 0) return;

  /* Skip inactive cells. */
  if (!cell_is_active_black_holes(c, e)) return;

  /* Recurse */
  if (c->split) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        struct cell *cp = c->progeny[k];
        engine_do_unskip_black_holes(cp, e);
      }
    }
  }

  /* Unskip any active tasks. */
  const int forcerebuild = cell_unskip_black_holes_tasks(c, &e->sched);
  if (forcerebuild) atomic_inc(&e->forcerebuild);
}

/**
 * @brief Unskip any sink tasks associated with active cells.
 *
 * @param c The cell.
 * @param e The engine.
 */
static void engine_do_unskip_sinks(struct cell *c, struct engine *e) {

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Ignore empty cells. */
  if (c->sinks.count == 0 && c->hydro.count == 0) return;

  /* Skip inactive cells. */
  if (!cell_is_active_sinks(c, e) && !cell_is_active_hydro(c, e)) return;

  /* Recurse */
  if (c->split) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        struct cell *cp = c->progeny[k];
        engine_do_unskip_sinks(cp, e);
      }
    }
  }

  /* Unskip any active tasks. */
  const int forcerebuild = cell_unskip_sinks_tasks(c, &e->sched);
  if (forcerebuild) atomic_inc(&e->forcerebuild);
}

/**
 * @brief Unskip any gravity tasks associated with active cells.
 *
 * @param c The cell.
 * @param e The engine.
 */
static void engine_do_unskip_gravity(struct cell *c, struct engine *e) {

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Ignore empty cells. */
  if (c->grav.count == 0) return;

  /* Skip inactive cells. */
  if (!cell_is_active_gravity(c, e)) return;

  /* At the top level we need to recursively check particles haven't moved
   * too far for the mesh gravity (if using the mesh). */
  if (c->depth == 0 && e->s->periodic) {
    cell_check_grav_mesh_pairs(c, e);
  }

  /* Recurse */
  if (c->split && ((c->maxdepth - c->depth) >= space_subdepth_diff_grav)) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        struct cell *cp = c->progeny[k];
        engine_do_unskip_gravity(cp, e);
      }
    }
  }

  /* Unskip any active tasks. */
  cell_unskip_gravity_tasks(c, &e->sched);
}

/**
 * @brief Append an item to a list of split gravity unskip work.
 */
static void engine_unskip_grav_items_add(struct engine_unskip_grav_items *list,
                                         struct cell *c, struct task *t,
                                         const int type) {

  if (list->count == list->size) {
    list->size = list->size > 0 ? 2 * list->size : 256;
    list->items = (struct engine_unskip_grav_item *)realloc(
        list->items, list->size * sizeof(struct engine_unskip_grav_item));
    if (list->items == NULL)
      error("Failed to allocate the list of split gravity unskip items.");
  }
  list->items[list->count].c = c;
  list->items[list->count].t = t;
  list->items[list->count].cj = NULL;
  list->items[list->count].type = type;
  list->count++;
}

/**
 * @brief Append a piece of the mesh check of a top-level cell to a list of
 * split gravity unskip work (#cell_check_grav_mesh_pairs_add_fn).
 */
static void engine_unskip_grav_items_add_mesh(void *data, struct cell *ci,
                                              struct cell *cj,
                                              const int leaf) {
  struct engine_unskip_grav_items *list =
      (struct engine_unskip_grav_items *)data;
  engine_unskip_grav_items_add(list, ci, NULL,
                               leaf ? engine_unskip_grav_item_mesh_leaf
                                    : engine_unskip_grav_item_mesh_subtree);
  list->items[list->count - 1].cj = cj;
}

/**
 * @brief Cut the gravity unskip of a large cell hierarchy into independent
 * pieces.
 *
 * This walks the hierarchy exactly like engine_do_unskip_gravity() but stops
 * at the progeny holding at most target #gpart. Those are added to the list
 * as items unskipping their whole hierarchy. The cells above that cut get
 * one item per task in their c->grav.grav list and one item for the rest
 * of their tasks. The check of the mesh pairs of the top-level cell is
 * also cut into pieces (cell_check_grav_mesh_pairs_split()) that are added
 * to the list.
 *
 * @param c The cell.
 * @param e The engine.
 * @param target The largest number of #gpart of a cell handed out whole.
 * @param own The list of cells for which to unskip only their own tasks.
 * @param whole The list of cells for which to unskip their whole hierarchy.
 * @param mesh The list of pieces of the mesh check.
 */
static void engine_unskip_gravity_split(struct cell *c, struct engine *e,
                                        const long long target,
                                        struct engine_unskip_grav_items *own,
                                        struct engine_unskip_grav_items *whole,
                                        struct engine_unskip_grav_items *mesh) {

  /* Same early aborts as in engine_do_unskip_gravity() */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;
  if (c->grav.count == 0) return;
  if (!cell_is_active_gravity(c, e)) return;

  /* The mesh check of the top-level cell (same condition as in
   * engine_do_unskip_gravity()) */
  if (c->depth == 0 && e->s->periodic) {
    cell_check_grav_mesh_pairs_split(c, e, target,
                                     engine_unskip_grav_items_add_mesh, mesh);
  }

  /* The tasks of this cell */
  engine_unskip_grav_items_add(own, c, NULL, engine_unskip_grav_item_others);
  for (struct link *l = c->grav.grav; l != NULL; l = l->next)
    engine_unskip_grav_items_add(own, c, l->t, engine_unskip_grav_item_task);

  /* Same recursion criterion as in engine_do_unskip_gravity() */
  if (c->split && ((c->maxdepth - c->depth) >= space_subdepth_diff_grav)) {
    for (int k = 0; k < 8; k++) {
      struct cell *cp = c->progeny[k];
      if (cp == NULL) continue;

      if (cp->grav.count > target)
        engine_unskip_gravity_split(cp, e, target, own, whole, mesh);
      else
        engine_unskip_grav_items_add(whole, cp, NULL,
                                     engine_unskip_grav_item_hierarchy);
    }
  }
}

/**
 * @brief Mapper function for the split gravity unskip.
 *
 * @param map_data An array of #engine_unskip_grav_item.
 * @param num_elements Chunk size.
 * @param extra_data Pointer to the #engine.
 */
static void engine_do_unskip_gravity_split_mapper(void *map_data,
                                                  int num_elements,
                                                  void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  const struct engine_unskip_grav_item *items =
      (const struct engine_unskip_grav_item *)map_data;

  for (int ind = 0; ind < num_elements; ind++) {
    struct cell *c = items[ind].c;

    switch (items[ind].type) {

      case engine_unskip_grav_item_hierarchy:
        /* A whole hierarchy below the cut */
        engine_do_unskip_gravity(c, e);
        break;

      case engine_unskip_grav_item_task:
        /* One task of a cell above the cut */
        cell_unskip_gravity_task(items[ind].t, &e->sched);
        break;

      case engine_unskip_grav_item_others:
        /* The rest of engine_do_unskip_gravity() for a cell above the cut
         * (the early aborts have been applied by the split and the mesh
         * check is done by the mesh items). */
        cell_unskip_gravity_tasks_others(c, &e->sched);
        break;

      case engine_unskip_grav_item_mesh_subtree:
        /* A piece of the mesh check of a top-level cell */
        cell_check_grav_mesh_pairs_piece(c, items[ind].cj, /*leaf=*/0, e);
        break;

      case engine_unskip_grav_item_mesh_leaf:
        /* The pairs using the mesh below a (pair of) cell(s) of the mesh
         * check of a top-level cell */
        cell_check_grav_mesh_pairs_piece(c, items[ind].cj, /*leaf=*/1, e);
        break;
    }
  }
}

/**
 * @brief Is a top-level cell in a sorted list of cell indices?
 */
static int engine_unskip_is_in_list(const int *list, const int count,
                                    const int cid) {
  int lo = 0, hi = count - 1;
  while (lo <= hi) {
    const int mid = (lo + hi) / 2;
    if (list[mid] == cid) return 1;
    if (list[mid] < cid)
      lo = mid + 1;
    else
      hi = mid - 1;
  }
  return 0;
}

static int engine_unskip_cmp_int(const void *a, const void *b) {
  const int ia = *(const int *)a, ib = *(const int *)b;
  return (ia > ib) - (ia < ib);
}

/**
 * @brief Unskip any radiative transfer tasks associated with active cells.
 *
 * @param c The cell.
 * @param e The engine.
 * @param sub_cycle 1 if this is a call for a sub cycle, 0 otherwise
 */
static void engine_do_unskip_rt(struct cell *c, struct engine *e,
                                const int sub_cycle) {

  /* Note: we only get this far if engine_policy_rt is flagged. */
#ifdef SWIFT_DEBUG_CHECKS
  if (!(e->policy & engine_policy_rt))
    error("Unksipping RT stuff without the policy being on");
#endif

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Do we have work to do? */
  if (c->hydro.count == 0) return;
  if (!cell_is_rt_active(c, e)) return;

  /* Recurse */
  if (c->split) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        engine_do_unskip_rt(c->progeny[k], e, sub_cycle);
      }
    }
  }

  /* Unskip any active tasks. */
  const int forcerebuild = cell_unskip_rt_tasks(c, &e->sched, sub_cycle);
  if (forcerebuild) atomic_inc(&e->forcerebuild);
}

/**
 * @brief Mapper function to unskip active tasks.
 *
 * @param map_data An array of #cell%s.
 * @param num_elements Chunk size.
 * @param extra_data Pointer to an unskip_data structure.
 */
void engine_do_unskip_mapper(void *map_data, int num_elements,
                             void *extra_data) {

  /* Unpack the meta data */
  struct unskip_data *data = (struct unskip_data *)extra_data;
  const int num_active_cells = data->num_active_cells;
  const enum task_broad_types *const task_types = data->task_types;
  const int *const list_base = data->list_base;
  struct engine *e = data->e;
  struct cell *const cells_top = e->s->cells_top;

  /* What policies are we running? */
  const int with_sinks = e->policy & engine_policy_sinks;
  const int with_stars = e->policy & engine_policy_stars;
  const int with_star_formation = e->policy & engine_policy_star_formation;
  const int with_star_formation_sink = with_sinks && with_stars;

  /* The current chunk of active cells */
  const int *const local_cells = (int *)map_data;

  /* Loop over this thread's chunk of cells to unskip */
  for (int ind = 0; ind < num_elements; ind++) {

    /* Handle on the cell */
    struct cell *const c = &cells_top[local_cells[ind]];

    /* In what copy of the global list are we?
     * This gives us the broad type of task we are working on. */
    const ptrdiff_t delta = &local_cells[ind] - list_base;
    const int type = delta / num_active_cells;

#ifdef SWIFT_DEBUG_CHECKS
    if (type >= data->multiplier) error("Invalid broad task type!");
    if (c == NULL) error("Got an invalid cell index!");
#endif

    /* What broad type of tasks are we unskipping? */
    switch (task_types[type]) {
      case task_broad_types_hydro:
#ifdef SWIFT_DEBUG_CHECKS
        if (!(e->policy & engine_policy_hydro))
          error("Trying to unskip hydro tasks in a non-hydro run!");
#endif
        engine_do_unskip_hydro(c, e);
        break;
      case task_broad_types_gravity:
#ifdef SWIFT_DEBUG_CHECKS
        if (!(e->policy & engine_policy_self_gravity) &&
            !(e->policy & engine_policy_external_gravity))
          error("Trying to unskip gravity tasks in a non-gravity run!");
#endif
        /* Large cells are dealt with by the split gravity unskip */
        if (data->nr_grav_split_cells > 0 &&
            engine_unskip_is_in_list(data->grav_split_cells,
                                     data->nr_grav_split_cells,
                                     local_cells[ind]))
          break;
        engine_do_unskip_gravity(c, e);
        break;
      case task_broad_types_stars:
#ifdef SWIFT_DEBUG_CHECKS
        if (!(e->policy & engine_policy_stars))
          error("Trying to unskip star tasks in a non-stars run!");
#endif
        engine_do_unskip_stars(c, e, with_star_formation,
                               with_star_formation_sink);
        break;
      case task_broad_types_sinks:
#ifdef SWIFT_DEBUG_CHECKS
        if (!(e->policy & engine_policy_sinks))
          error("Trying to unskip sink tasks in a non-sinks run!");
#endif
        engine_do_unskip_sinks(c, e);
        break;
      case task_broad_types_black_holes:
#ifdef SWIFT_DEBUG_CHECKS
        if (!(e->policy & engine_policy_black_holes))
          error("Trying to unskip black holes tasks in a non-BH run!");
#endif
        engine_do_unskip_black_holes(c, e);
        break;
      case task_broad_types_rt:
#ifdef SWIFT_DEBUG_CHECKS
        if (!(e->policy & engine_policy_rt))
          error("Trying to unskip radiative transfer tasks in a non-rt run!");
#endif
        engine_do_unskip_rt(c, e, /*sub_cycle=*/0);
        break;
      default:
#ifdef SWIFT_DEBUG_CHECKS
        error("Invalid broad task type!");
#endif
        continue;
    }
  }
}

/**
 * @brief Unskip all the tasks that act on active cells at this time.
 *
 * @param e The #engine.
 */
void engine_unskip(struct engine *e) {

  const ticks tic = getticks();
  struct space *s = e->s;
  const int nodeID = e->nodeID;

  const int with_hydro = e->policy & engine_policy_hydro;
  const int with_self_grav = e->policy & engine_policy_self_gravity;
  const int with_ext_grav = e->policy & engine_policy_external_gravity;
  const int with_stars = e->policy & engine_policy_stars;
  const int with_sinks = e->policy & engine_policy_sinks;
  const int with_feedback = e->policy & engine_policy_feedback;
  const int with_black_holes = e->policy & engine_policy_black_holes;
  const int with_rt = e->policy & engine_policy_rt;

#ifdef WITH_PROFILER
  static int count = 0;
  char filename[100];
  sprintf(filename, "/tmp/swift_engine_do_usnkip_mapper_%06i.prof", count++);
  ProfilerStart(filename);
#endif  // WITH_PROFILER

  /* Make room for all the cells in the list of cells whose gravity unskip
   * flags are cleared at the end */
  if (with_self_grav || with_ext_grav) cell_grav_unskip_list_reserve(s);

  /* Move the active local cells to the top of the list. */
  int *local_cells = e->s->local_cells_with_tasks_top;
  int num_active_cells = 0;
  for (int k = 0; k < s->nr_local_cells_with_tasks; k++) {
    struct cell *c = &s->cells_top[local_cells[k]];

    if (cell_is_empty(c)) continue;

    if ((with_hydro && cell_is_active_hydro(c, e)) ||
        (with_self_grav && cell_is_active_gravity(c, e)) ||
        (with_ext_grav && c->nodeID == nodeID &&
         cell_is_active_gravity(c, e)) ||
        (with_feedback && cell_is_active_stars(c, e)) ||
        (with_stars && c->nodeID == nodeID && cell_is_active_stars(c, e)) ||
        (with_sinks && cell_is_active_sinks(c, e)) ||
        (with_black_holes && cell_is_active_black_holes(c, e)) ||
        (with_rt && cell_is_rt_active(c, e))) {

      if (num_active_cells != k)
        memswap(&local_cells[k], &local_cells[num_active_cells], sizeof(int));
      num_active_cells += 1;
    }
  }

  /* What kind of tasks do we have? */
  struct unskip_data data;
  bzero(&data, sizeof(struct unskip_data));
  int multiplier = 0;
  if (with_hydro) {
    data.task_types[multiplier] = task_broad_types_hydro;
    multiplier++;
  }
  if (with_self_grav || with_ext_grav) {
    data.task_types[multiplier] = task_broad_types_gravity;
    multiplier++;
  }
  if (with_feedback || with_stars) {
    data.task_types[multiplier] = task_broad_types_stars;
    multiplier++;
  }
  if (with_sinks) {
    data.task_types[multiplier] = task_broad_types_sinks;
    multiplier++;
  }
  if (with_black_holes) {
    data.task_types[multiplier] = task_broad_types_black_holes;
    multiplier++;
  }
  if (with_rt) {
    data.task_types[multiplier] = task_broad_types_rt;
    multiplier++;
  }

  /* Should we duplicate the list of active cells to better parallelise the
     unskip over the threads ? */
  int *local_active_cells;
  if (multiplier > 1) {

    /* Make space for copies of the list */
    local_active_cells =
        (int *)malloc(multiplier * num_active_cells * sizeof(int));
    if (local_active_cells == NULL)
      error(
          "Couldn't allocate memory for duplicated list of local active "
          "cells.");

    /* Make blind copies of the list */
    for (int m = 0; m < multiplier; m++) {
      memcpy(local_active_cells + m * num_active_cells, local_cells,
             num_active_cells * sizeof(int));
    }
  } else {
    local_active_cells = local_cells;
  }

  /* We now have a list of local active cells duplicated as many times as
   * we have broad task types. We can now release all the threads on the list */

  data.e = e;
  data.list_base = local_active_cells;
  data.num_active_cells = num_active_cells;
  data.multiplier = multiplier;

  /* The gravity unskip of a top-level cell is done by a single thread. To
   * avoid having all the other threads wait for the largest cells, we cut
   * these into pieces that are distributed over the threads separately. */
  int *grav_split_cells = NULL;
  int nr_grav_split_cells = 0;
  struct engine_unskip_grav_items grav_own = {NULL, 0, 0};
  struct engine_unskip_grav_items grav_whole = {NULL, 0, 0};
  struct engine_unskip_grav_items grav_mesh = {NULL, 0, 0};
  if ((with_self_grav || with_ext_grav) && e->nr_threads > 1 &&
      num_active_cells > 0) {

    long long total_count = 0;
    for (int k = 0; k < num_active_cells; k++)
      total_count += s->cells_top[local_cells[k]].grav.count;
    const long long target = max(total_count / (8LL * e->nr_threads),
                                 (long long)engine_unskip_grav_split_min_count);

    for (int k = 0; k < num_active_cells; k++) {
      struct cell *c = &s->cells_top[local_cells[k]];
      if (c->grav.count > target && c->split) nr_grav_split_cells++;
    }

    if (nr_grav_split_cells > 0) {
      grav_split_cells = (int *)malloc(nr_grav_split_cells * sizeof(int));
      if (grav_split_cells == NULL)
        error("Failed to allocate the list of split gravity cells.");
      nr_grav_split_cells = 0;
      for (int k = 0; k < num_active_cells; k++) {
        struct cell *c = &s->cells_top[local_cells[k]];
        if (c->grav.count > target && c->split) {
          grav_split_cells[nr_grav_split_cells++] = local_cells[k];
          engine_unskip_gravity_split(c, e, target, &grav_own, &grav_whole,
                                      &grav_mesh);
        }
      }
      qsort(grav_split_cells, nr_grav_split_cells, sizeof(int),
            engine_unskip_cmp_int);

      /* The tasks of the cells above the cut first (they include the
       * large pair tasks), then the pieces of the mesh check, then the
       * hierarchies below the cut. */
      for (int k = 0; k < grav_mesh.count; k++) {
        engine_unskip_grav_items_add(&grav_own, grav_mesh.items[k].c, NULL,
                                     grav_mesh.items[k].type);
        grav_own.items[grav_own.count - 1].cj = grav_mesh.items[k].cj;
      }
      for (int k = 0; k < grav_whole.count; k++)
        engine_unskip_grav_items_add(&grav_own, grav_whole.items[k].c, NULL,
                                     engine_unskip_grav_item_hierarchy);
    }
  }
  data.grav_split_cells = grav_split_cells;
  data.nr_grav_split_cells = nr_grav_split_cells;

  /* Activate all the regular tasks */
  threadpool_map(&e->threadpool, engine_do_unskip_mapper, local_active_cells,
                 num_active_cells * multiplier, sizeof(int), /*chunk=*/1,
                 &data);

  /* Activate the gravity tasks of the large cells */
  if (grav_own.count > 0) {
    threadpool_map(&e->threadpool, engine_do_unskip_gravity_split_mapper,
                   grav_own.items, grav_own.count,
                   sizeof(struct engine_unskip_grav_item), /*chunk=*/1, e);
  }

  free(grav_split_cells);
  free(grav_own.items);
  free(grav_whole.items);
  free(grav_mesh.items);

  /* Clear the flags used to avoid treating cells twice in the activation
   * of the gravity tasks */
  cell_clear_grav_unskip_flags(e->s, &e->threadpool);

#ifdef WITH_PROFILER
  ProfilerStop();
#endif  // WITH_PROFILER

  /* Free stuff? */
  if (multiplier > 1) {
    free(local_active_cells);
  }

  if (e->verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}

void engine_do_unskip_sub_cycle_mapper(void *map_data, int num_elements,
                                       void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  struct cell *const cells_top = e->s->cells_top;

  /* The current chunk of active cells */
  const int *const local_cells = (int *)map_data;

  /* Loop over this thread's chunk of cells to unskip */
  for (int ind = 0; ind < num_elements; ind++) {

    /* Handle on the cell */
    struct cell *const c = &cells_top[local_cells[ind]];

    engine_do_unskip_rt(c, e, /*sub_cycle=*/1);
  }
}

/**
 * @brief Unskip all the RT tasks that are active during this sub-cycle.
 *
 * @param e The #engine.
 */
void engine_unskip_rt_sub_cycle(struct engine *e) {

  const ticks tic = getticks();
  struct space *s = e->s;
  const int with_rt = e->policy & engine_policy_rt;

  if (!with_rt) error("Unskipping sub-cycles when running without RT!");

  int *local_cells = e->s->local_cells_with_tasks_top;
  int num_active_cells = 0;
  for (int k = 0; k < s->nr_local_cells_with_tasks; k++) {
    struct cell *c = &s->cells_top[local_cells[k]];

    if (c->hydro.count == 0) continue;

    if (cell_is_rt_active(c, e)) {

      if (num_active_cells != k)
        memswap(&local_cells[k], &local_cells[num_active_cells], sizeof(int));
      num_active_cells += 1;
    }
  }

  /* Activate all the regular tasks */
  threadpool_map(&e->threadpool, engine_do_unskip_sub_cycle_mapper, local_cells,
                 num_active_cells, sizeof(int), /*chunk=*/1, e);

  if (e->verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}
