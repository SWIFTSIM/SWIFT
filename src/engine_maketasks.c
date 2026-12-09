/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2015 Peter W. Draper (p.w.draper@durham.ac.uk)
 *                    Angus Lepper (angus.lepper@ed.ac.uk)
 *               2016 John A. Regan (john.a.regan@durham.ac.uk)
 *                    Tom Theuns (tom.theuns@durham.ac.uk)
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
#include "scheduler.h"
#include "task.h"

#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <unistd.h>

/* MPI headers. */
#ifdef WITH_MPI
#include <mpi.h>
#endif

/* Load the profiler header, if needed. */
#ifdef WITH_PROFILER
#include <gperftools/profiler.h>
#endif

/* This object's header. */
#include "engine.h"

/* Local headers. */
#include "adaptive_softening.h"
#include "atomic.h"
#include "cell.h"
#include "clocks.h"
#include "cycle.h"
#include "debug.h"
#include "error.h"
#include "feedback.h"
#include "neutrino_properties.h"
#include "proxy.h"
#include "rt_properties.h"
#include "runner_radiation_feedback.h"
#include "sink_properties.h"
#include "timers.h"
#include "zoom_region/zoom.h"

extern int engine_max_parts_per_ghost;
extern int engine_max_sparts_per_ghost;
extern int engine_star_resort_task_depth;
extern int engine_max_parts_per_cooling;

/**
 * @brief Add send tasks for the gravity pairs to a hierarchy of cells.
 *
 * @param e The #engine.
 * @param ci The sending #cell.
 * @param cj Dummy cell containing the nodeID of the receiving node.
 * @param t_grav_counts The send_grav_counts #task, if it has already been
 * created.
 * @param t_grav The send_grav #task, if it has already been created.
 * @param t_pack_grav The grav packing #task, if it has already been created.
 * @param t_fof The send_fof #task, if it has already been created.
 * @param t_pack_fof The fof packing #task, if it has already been created.
 * @param with_fof Are we running with FOF?
 * @param with_sinks Are we running with sink particles?
 * @param with_star_formation Are we running with star formation?
 * @param with_star_formation_sink Are we running with star formation sink?
 */
void engine_addtasks_send_gravity(struct engine *e, struct cell *ci,
                                  struct cell *cj, struct task *t_grav_counts,
                                  struct task *t_grav, struct task *t_pack_grav,
                                  struct task *t_fof, struct task *t_pack_fof,
                                  const int with_fof, const int with_sinks,
                                  const int with_star_formation,
                                  const int with_star_formation_sink) {

#ifdef WITH_MPI
  struct link *l = NULL;
  struct scheduler *s = &e->sched;
  const int nodeID = cj->nodeID;
  const int are_particles_forming =
      (with_star_formation && ci->hydro.count > 0) ||
      (with_star_formation_sink &&
       (ci->hydro.count > 0 || ci->sinks.count > 0));

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(ci, cell_flag_has_tasks)) return;

  if (t_grav_counts == NULL && are_particles_forming) {
#ifdef SWIFT_DEBUG_CHECKS
    if (ci->depth != 0)
      error(
          "Attaching a grav_count task at a non-top level c->depth=%d "
          "c->hydro.count=%d, c->sinks.count=%d",
          ci->depth, ci->hydro.count, ci->sinks.count);
#endif
    /* Create the task. Packed pre-SF, same snapshot as the gpart data pack
     * (see the t_grav_counts -> t_pack_grav unlock below) so the count this
     * message reports always matches what the data pack actually sends. */
    t_grav_counts = scheduler_addtask(
        s, task_type_send, task_subtype_grav_counts, ci->mpi.tag, 0, ci, cj);
  } /* t_grav_counts == NULL */

  /* Check if any of the gravity tasks are for the target node. */
  for (l = ci->grav.grav; l != NULL; l = l->next)
    if (l->t->ci->nodeID == nodeID ||
        (l->t->cj != NULL && l->t->cj->nodeID == nodeID))
      break;

  /* If so, attach send tasks. */
  if (l != NULL) {

    /* Create the tasks and their dependencies? */
    if (t_grav == NULL) {

      /* Make sure this cell is tagged. */
      cell_ensure_tagged(ci);

      t_grav = scheduler_addtask(s, task_type_send, task_subtype_gpart,
                                 ci->mpi.tag, 0, ci, cj);

      t_pack_grav = scheduler_addtask(s, task_type_pack, task_subtype_gpart, 0,
                                      0, ci, cj);

      /* Pack before you send */
      scheduler_addunlock(s, t_pack_grav, t_grav);

      if (with_fof) {
        t_fof = scheduler_addtask(s, task_type_send, task_subtype_fof,
                                  ci->mpi.tag, 0, ci, cj);

        t_pack_fof = scheduler_addtask(s, task_type_pack, task_subtype_fof, 0,
                                       0, ci, cj);

        /* Pack before you send */
        scheduler_addunlock(s, t_pack_fof, t_fof);
      }

      /* The sends should unlock the down pass. */
      scheduler_addunlock(s, t_grav, ci->grav.super->grav.down);

      /* Star formation */
      if (with_star_formation && ci->top->hydro.count > 0)
        scheduler_addunlock(s, t_grav, ci->top->hydro.star_formation);

      /* Sink formation */
      if (with_sinks && ci->top->hydro.count > 0)
        scheduler_addunlock(s, t_grav, ci->top->sinks.sink_formation);

      /* Star formation from sinks */
      if (with_star_formation_sink &&
          (ci->top->hydro.count > 0 || ci->top->sinks.count > 0))
        scheduler_addunlock(s, t_grav, ci->top->sinks.star_formation_sink);

      /* Drift before you pack + send */
      scheduler_addunlock(s, ci->grav.super->grav.drift, t_pack_grav);

      if (gravity_after_hydro_density)
        scheduler_addunlock(s, ci->grav.super->grav.init_out, t_pack_grav);

      /* Counts pack before the gpart data pack: same pre-SF snapshot. */
      if (t_grav_counts != NULL)
        scheduler_addunlock(s, t_grav_counts, t_pack_grav);
    }

    /* Add them to the local cell. */
    engine_addlink(e, &ci->mpi.send, t_grav);
    engine_addlink(e, &ci->mpi.pack, t_pack_grav);
    if (with_fof) {
      engine_addlink(e, &ci->mpi.send, t_fof);
      engine_addlink(e, &ci->mpi.pack, t_pack_fof);
    }
    /* t_grav_counts, once created, covers this whole subtree, not just
     * cells with a local count, so gate on its existence, not the count. */
    if (t_grav_counts != NULL) {
      engine_addlink(e, &ci->mpi.send, t_grav_counts);
    }
  }

  /* Recurse? */
  if (ci->split)
    for (int k = 0; k < 8; k++)
      if (ci->progeny[k] != NULL)
        engine_addtasks_send_gravity(e, ci->progeny[k], cj, t_grav_counts,
                                     t_grav, t_pack_grav, t_fof, t_pack_fof,
                                     with_fof, with_sinks, with_star_formation,
                                     with_star_formation_sink);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

#ifdef WITH_MPI
/**
 * @brief Wire the drift/ghost/sorts dependencies of a hydro send to one
 * hydro.super cell.
 *
 * @param s The #scheduler.
 * @param super The hydro.super cell.
 * @param t_xv The send_xv task.
 * @param t_rho The send_rho task.
 * @param t_gradient The send_gradient task (EXTRA_HYDRO_LOOP only).
 * @param t_prep1 The send_prep1 task (EXTRA_STAR_LOOPS_1 only).
 * @param t_pack_chem_flux_prep The pack task of the chemistry flux prep data
 * (EXTRA_HYDRO_LOOP only), or NULL if that message is not sent.
 * @param t_rt_gradient The send_rt_gradient task, if with_rt.
 * @param t_rt_transport The send_rt_transport task, if with_rt.
 * @param with_feedback Are we running with stellar feedback?
 * @param with_rt Are we running with radiative transfer?
 */
static void engine_wire_send_hydro_deps_to_super(
    struct scheduler *s, struct cell *super, struct task *t_xv,
    struct task *t_rho, struct task *t_gradient, struct task *t_prep1,
    struct task *t_pack_chem_flux_prep, struct task *t_rt_gradient,
    struct task *t_rt_transport, const int with_feedback, const int with_rt) {

#ifdef EXTRA_HYDRO_LOOP
  scheduler_addunlock(s, t_gradient, super->hydro.end_force);
  scheduler_addunlock(s, super->hydro.extra_ghost, t_gradient);

  /* The send_rho task should unlock the super_hydro-cell's extra_ghost
   * task. */
  scheduler_addunlock(s, t_rho, super->hydro.extra_ghost);

  /* The send_rho task depends on the cell's ghost task. */
  scheduler_addunlock(s, super->hydro.ghost_out, t_rho);

  /* The send_xv task should unlock the super_hydro-cell's ghost task. */
  scheduler_addunlock(s, t_xv, super->hydro.ghost_in);

  /* The whole-part messages can leave before the chemistry flux ghost;
     the flux prep data are final only after it. */
  if (t_pack_chem_flux_prep != NULL)
    scheduler_addunlock(s, super->hydro.chemistry_flux_ghost,
                        t_pack_chem_flux_prep);

#else
  /* The send_rho task should unlock the super_hydro-cell's kick task. */
  scheduler_addunlock(s, t_rho, super->hydro.end_force);

  /* The send_rho task depends on the cell's ghost task. */
  scheduler_addunlock(s, super->hydro.ghost_out, t_rho);

  /* The send_xv task should unlock the super_hydro-cell's ghost task. */
  scheduler_addunlock(s, t_xv, super->hydro.ghost_in);

#endif

  scheduler_addunlock(s, super->hydro.drift, t_rho);

  /* Drift before you send */
  scheduler_addunlock(s, super->hydro.drift, t_xv);

#ifdef EXTRA_STAR_LOOPS_1
  /* In stellar feedback, send gas parts only after they have finished
   * their hydro ghosts */
  if (with_feedback) {
    scheduler_addunlock(s, super->hydro.prep1_ghost, t_prep1);
#ifdef EXTRA_STAR_LOOPS_2
    scheduler_addunlock(s, t_prep1, super->stars.prep2_ghost);
#endif
  }
#endif /* EXTRA_STAR_LOOPS_1 */

  if (with_rt) {
    /* The send_gradient task depends on the cell's ghost1 task. */
    scheduler_addunlock(s, super->rt.rt_ghost1, t_rt_gradient);

    /* The send_transport task depends on the cell's ghost2 task. */
    scheduler_addunlock(s, super->rt.rt_ghost2, t_rt_transport);

    /* Safety measure: collect dependencies and make sure data is sent
     * before modifying it */
    scheduler_addunlock(s, t_rt_gradient, super->rt.rt_ghost2);

    /* Safety measure: collect dependencies and make sure data is sent
     * before modifying it */
    scheduler_addunlock(s, t_rt_transport, super->rt.rt_transport_out);

    /* Drift before you send. Especially intended to cover inactive cells
     * being sent. */
    scheduler_addunlock(s, super->hydro.drift, t_rt_gradient);
    scheduler_addunlock(s, super->hydro.drift, t_rt_transport);
  }
}

/**
 * @brief The tasks of a hydro send, for #cell_map_hydro_supers.
 */
struct engine_send_hydro_deps {
  struct scheduler *s;
  struct task *t_xv, *t_rho, *t_gradient, *t_prep1, *t_pack_chem_flux_prep;
  struct task *t_rt_gradient, *t_rt_transport;
  int with_feedback, with_rt;
};

/**
 * @brief #cell_map_hydro_supers function of
 * #engine_wire_send_hydro_super_deps.
 *
 * @param super The hydro.super cell.
 * @param data The #engine_send_hydro_deps.
 */
static void engine_wire_send_hydro_deps_mapper(struct cell *super, void *data) {
  const struct engine_send_hydro_deps *d =
      (const struct engine_send_hydro_deps *)data;
  engine_wire_send_hydro_deps_to_super(
      d->s, super, d->t_xv, d->t_rho, d->t_gradient, d->t_prep1,
      d->t_pack_chem_flux_prep, d->t_rt_gradient, d->t_rt_transport,
      d->with_feedback, d->with_rt);
}

/**
 * @brief Wire the drift/ghost/sorts dependencies of a hydro send to EVERY
 * hydro.super cell beneath @p c.
 *
 * A radiation-only send (created because a radiation_in link reaches the
 * target node, with no matching hydro.density link) can fire at a
 * @p c that sits ABOVE hydro.super: radiation_level coarsens
 * independently of hydro.super, so c->hydro.super == NULL there by
 * construction. The comm tasks are created once per (ci, cj), but their
 * per-super dependencies are not, so they are wired to every hydro.super
 * covering @p c, mirroring #engine_radiation_wire_super_deps.
 *
 * @param s The #scheduler.
 * @param c The cell whose covered hydro.supers to wire (ci of the send).
 * @param t_xv The send_xv task.
 * @param t_rho The send_rho task.
 * @param t_gradient The send_gradient task (EXTRA_HYDRO_LOOP only).
 * @param t_prep1 The send_prep1 task (EXTRA_STAR_LOOPS_1 only).
 * @param t_pack_chem_flux_prep The pack task of the chemistry flux prep data
 * (EXTRA_HYDRO_LOOP only), or NULL if that message is not sent.
 * @param t_rt_gradient The send_rt_gradient task, if with_rt.
 * @param t_rt_transport The send_rt_transport task, if with_rt.
 * @param with_feedback Are we running with stellar feedback?
 * @param with_rt Are we running with radiative transfer?
 */
static void engine_wire_send_hydro_super_deps(
    struct scheduler *s, struct cell *c, struct task *t_xv, struct task *t_rho,
    struct task *t_gradient, struct task *t_prep1,
    struct task *t_pack_chem_flux_prep, struct task *t_rt_gradient,
    struct task *t_rt_transport, const int with_feedback, const int with_rt) {

  struct engine_send_hydro_deps d = {
      .s = s,
      .t_xv = t_xv,
      .t_rho = t_rho,
      .t_gradient = t_gradient,
      .t_prep1 = t_prep1,
      .t_pack_chem_flux_prep = t_pack_chem_flux_prep,
      .t_rt_gradient = t_rt_gradient,
      .t_rt_transport = t_rt_transport,
      .with_feedback = with_feedback,
      .with_rt = with_rt};
  cell_map_hydro_supers(c, engine_wire_send_hydro_deps_mapper, &d);
}
#endif /* WITH_MPI */

#ifdef WITH_MPI
/**
 * @brief Growable, dedup-on-insert set of #task pointers, used to collect
 * distinct hii_ionization_feedback tasks over a cell subtree.
 */
struct hii_dedup_set {
  struct task **tasks;
  int n;
  int cap;
};

/**
 * @brief Add @p hii to @p set if not already present.
 */
static void engine_radiation_hii_dedup_add(struct hii_dedup_set *set,
                                           struct task *hii) {
  for (int i = 0; i < set->n; i++)
    if (set->tasks[i] == hii) return;

  if (set->n == set->cap) {
    set->cap *= 2;
    if ((set->tasks = (struct task **)realloc(
             set->tasks, sizeof(struct task *) * set->cap)) == NULL)
      error("Failed to grow temporary hii dedup set.");
  }
  set->tasks[set->n++] = hii;
}

/**
 * @brief Recurse @p c's subtree and collect every distinct local
 * hii_ionization_feedback task reachable via any cell's own
 * stars.radiation_in links.
 *
 * A radiation_in link's local side is @p c itself for a self task (self
 * radiation_in tasks are only ever created for a local cell), or
 * whichever of ci/cj is local for a pair task, checked independently,
 * since a fully-local pair has TWO local radiation_level regions and both
 * must be collected, not just one (mirrors
 * engine_make_extra_radiationloop_tasks_mapper's own independent ci/cj
 * handling, :3915-3965). A cell holding a radiation_in link may not have
 * any descendant that also holds one (cell_set_super_radiation_subgrid
 * errors on that under SWIFT_DEBUG_CHECKS, src/cell.c ~:1411-1417), so the
 * recursion below never contributes an extra task in a build with that
 * check compiled in; it is defence in depth against a splitting bug for
 * builds without it, at the cost of a subtree descent per creation cell
 * per rebuild.
 *
 * @param c The #cell to visit (and recurse below).
 * @param nodeID This rank's node id.
 * @param set The dedup set to collect into.
 */
static void engine_radiation_collect_local_hii(struct cell *c, const int nodeID,
                                               struct hii_dedup_set *set) {
  for (struct link *l = c->stars.radiation_in; l != NULL; l = l->next) {
    struct task *t = l->t;

    if (t->type == task_type_self) {
      engine_radiation_hii_dedup_add(
          set, t->ci->stars.radiation_level->stars.hii_ionization_feedback);
    } else {
#ifdef SWIFT_DEBUG_CHECKS
      if (t->ci->nodeID != nodeID && t->cj->nodeID != nodeID)
        error(
            "radiation_in pair task with neither side local to this rank "
            "(both-foreign pairs must never get a radiation_in link, see "
            "engine_make_radiationloop_tasks_mapper).");
#endif
      /* A fully-local pair has two local radiation_level regions, both of
       * which write this subtree's gas; check ci and cj independently. */
      if (t->ci->nodeID == nodeID)
        engine_radiation_hii_dedup_add(
            set, t->ci->stars.radiation_level->stars.hii_ionization_feedback);
      if (t->cj->nodeID == nodeID)
        engine_radiation_hii_dedup_add(
            set, t->cj->stars.radiation_level->stars.hii_ionization_feedback);
    }
  }

  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_radiation_collect_local_hii(c->progeny[k], nodeID, set);
}

/**
 * @brief Wire every distinct local hii_ionization_feedback task reachable
 * from @p from_cell's subtree against up to two MPI comm tasks.
 *
 * Two distinct links (anywhere in the subtree) can resolve to the same
 * hii_ionization_feedback task (a boundary cell reachable from several
 * local regions, a self link and a pair link sharing an ancestor
 * radiation_level, or the same pair task reached via both its ci and cj
 * list membership); each such task is (un)locked at most once, since
 * scheduler_set_unlocks() aborts on a duplicate unlock under
 * SWIFT_DEBUG_CHECKS.
 *
 * @param s The #scheduler.
 * @param from_cell The cell whose subtree's stars.radiation_in links to
 * walk (the comm tasks' own creation cell; they cover this cell's whole
 * subtree).
 * @param nodeID This rank's node id (locality test for pair tasks).
 * @param unlocked_by_hii If not NULL, add hii_ionization_feedback ->
 * @p unlocked_by_hii once per distinct hii task found.
 * @param unlocks_hii If not NULL, add @p unlocks_hii ->
 * hii_ionization_feedback once per distinct hii task found.
 */
static void engine_radiation_wire_local_hii_deps(struct scheduler *s,
                                                 struct cell *from_cell,
                                                 const int nodeID,
                                                 struct task *unlocked_by_hii,
                                                 struct task *unlocks_hii) {
  struct hii_dedup_set set = {NULL, 0, 8};
  set.tasks = (struct task **)malloc(sizeof(struct task *) * set.cap);
  if (set.tasks == NULL) error("Failed to allocate temporary hii dedup set.");

  engine_radiation_collect_local_hii(from_cell, nodeID, &set);

  for (int i = 0; i < set.n; i++) {
    if (unlocked_by_hii != NULL)
      scheduler_addunlock(s, set.tasks[i], unlocked_by_hii);
    if (unlocks_hii != NULL) scheduler_addunlock(s, unlocks_hii, set.tasks[i]);
  }

  free(set.tasks);
}

/**
 * @brief Wire cooling_out -> @p t_hii_state_send for every hydro.super
 * cell beneath @p c.
 *
 * send_part_hii_state's ci can sit ABOVE hydro.super for the same reason
 * #engine_wire_send_hydro_super_deps does (radiation_reaches_node fires
 * independently of the hydro density window), so this mirrors that
 * recursion shape. Only called when the cooling policy is active:
 * hydro.super->hydro.cooling_out is NULL otherwise
 * (engine_maketasks.c:2053-2062).
 *
 * Limitation, not a bug, in two failure modes. (1) This only orders the
 * send behind cooling for hydro.super cells where cooling_out is activated
 * this step. When gas is hydro-inactive but a star covering it is active,
 * cooling_out is skipped (no wait added) and the send ships the last
 * cooling call's state, physically correct (no cooling ran to be fresher
 * than), but not a same-step-fresh guarantee in that regime. (2) A subtree
 * with no hydro.super at all (no gas) recurses to no-op silently: nothing
 * is wired, but there is also nothing to wire, matching the same
 * silent-no-op shape documented on
 * #engine_radiation_wire_super_sorts_only.
 *
 * @param s The #scheduler.
 * @param c The cell whose covered hydro.supers to wire (ci of the send).
 * @param t_hii_state_send The send_part_hii_state #task.
 */
static void engine_wire_send_hii_state_cooling_dep(
    struct scheduler *s, struct cell *c, struct task *t_hii_state_send) {
  if (c->hydro.super != NULL) {
    scheduler_addunlock(s, c->hydro.super->hydro.cooling_out, t_hii_state_send);
    return;
  }
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      engine_wire_send_hii_state_cooling_dep(s, c->progeny[k],
                                             t_hii_state_send);
}
#endif /* WITH_MPI */

/**
 * @brief Add send tasks for the hydro pairs to a hierarchy of cells.
 *
 * @param e The #engine.
 * @param ci The sending #cell.
 * @param cj Dummy cell containing the nodeID of the receiving node.
 * @param t_xv The send_xv #task, if it has already been created.
 * @param t_rho The send_rho #task, if it has already been created.
 * @param t_gradient The send_gradient #task, if already created.
 * @param t_prep1 The send_prep1 #task, if it has already been created.
 * @param t_limiter The send_limiter #task, if it has already been created.
 * @param t_pack_limiter The pack_limiter #task, if it has already been
 * created.
 * @param t_chem_flux_prep The send #task of the chemistry flux prep data, if
 * it has already been created.
 * @param t_pack_chem_flux_prep The pack #task of the chemistry flux prep
 * data, if it has already been created.
 * @param t_rt_gradient The send_rt_gradient #task, if it has already been
 * created.
 * @param t_rt_transport The send_rt_transport #task, if it has already been
 * created.
 * @param t_hii_tag_recv The recv_part_hii_tag #task (inverted direction:
 * created here since this is pre-exchange over this rank's own local
 * cells), if it has already been created.
 * @param t_hii_state_send The send_part_hii_state #task, if it has already
 * been created.
 * @param t_sink_formation The send #task of the gas data of the
 * fixed-aperture sink formation loop, if it has already been created.
 * @param t_pack_sink_formation The pack #task of the same data, if it has
 * already been created.
 * @param with_feedback Are we running with stellar feedback?
 * @param with_limiter Are we running with the time-step limiter?
 * @param with_sync Are we running with time-step synchronization?
 * @param with_rt Are we running with radiative transfer?
 */
void engine_addtasks_send_hydro(
    struct engine *e, struct cell *ci, struct cell *cj, struct task *t_xv,
    struct task *t_rho, struct task *t_gradient, struct task *t_prep1,
    struct task *t_limiter, struct task *t_pack_limiter,
    struct task *t_chem_flux_prep, struct task *t_pack_chem_flux_prep,
    struct task *t_rt_gradient, struct task *t_rt_transport,
    struct task *t_hii_tag_recv, struct task *t_hii_state_send,
    struct task *t_sink_formation, struct task *t_pack_sink_formation,
    const int with_feedback, const int with_limiter, const int with_sync,
    const int with_rt) {

#ifdef WITH_MPI
  struct link *l = NULL;
  struct scheduler *s = &e->sched;
  const int nodeID = cj->nodeID;
#ifdef EXTRA_HYDRO_LOOP
  const int with_chem_flux_prep_comm =
      chemistry_need_flux_prep_loop(e->chemistry);
#endif
  const int with_sink_formation_gas =
      sink_formation_gas_loop_is_active(e->sink_properties);

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(ci, cell_flag_has_tasks)) return;

  /* Check if any of the density tasks are for the target node. */
  for (l = ci->hydro.density; l != NULL; l = l->next)
    if (l->t->ci->nodeID == nodeID ||
        (l->t->cj != NULL && l->t->cj->nodeID == nodeID))
      break;

  /* The HII gather reaches the whole radiation-pair foreign subtree,
   * not just the hydro density-linked boundary strip, so a radiation_in
   * link to the target node also requires the xv/rho channel. Computed
   * unconditionally (not only when l == NULL): the HII tag and state
   * channel gate below needs this to reflect radiation reach on its own, since
   * a cell can be both hydro.super (l != NULL) and radiation_level at once
   * (radiation_level == hydro.super is the common case). Gating this on
   * l == NULL would silently drop the channel there, since it would never
   * fire when hydro.density already satisfied the xv/rho predicate. */
  int radiation_reaches_node = 0;
  for (struct link *rl = ci->stars.radiation_in; rl != NULL; rl = rl->next)
    if (rl->t->ci->nodeID == nodeID ||
        (rl->t->cj != NULL && rl->t->cj->nodeID == nodeID)) {
      radiation_reaches_node = 1;
      break;
    }

  /* If so, attach send tasks. */
  if (l != NULL || radiation_reaches_node) {

    /* Create the tasks and their dependencies? */
    if (t_xv == NULL) {

      /* Make sure this cell is tagged. */
      cell_ensure_tagged(ci);

      t_xv = scheduler_addtask(s, task_type_send, task_subtype_xv, ci->mpi.tag,
                               0, ci, cj);
      t_rho = scheduler_addtask(s, task_type_send, task_subtype_rho,
                                ci->mpi.tag, 0, ci, cj);
      scheduler_addunlock(s, t_xv, t_rho);

#ifdef EXTRA_HYDRO_LOOP
      t_gradient = scheduler_addtask(s, task_type_send, task_subtype_gradient,
                                     ci->mpi.tag, 0, ci, cj);
      scheduler_addunlock(s, t_rho, t_gradient);

      if (with_chem_flux_prep_comm) {
        t_chem_flux_prep = scheduler_addtask(s, task_type_send,
                                             task_subtype_chemistry_flux_prep,
                                             ci->mpi.tag, 0, ci, cj);
        t_pack_chem_flux_prep = scheduler_addtask(
            s, task_type_pack, task_subtype_chemistry_flux_prep, 0, 0, ci, cj);

        scheduler_addunlock(s, t_pack_chem_flux_prep, t_chem_flux_prep);
      }
#endif

      if (with_limiter) {
        t_limiter = scheduler_addtask(s, task_type_send, task_subtype_limiter,
                                      ci->mpi.tag, 0, ci, cj);
        t_pack_limiter = scheduler_addtask(s, task_type_pack,
                                           task_subtype_limiter, 0, 0, ci, cj);

        scheduler_addunlock(s, t_pack_limiter, t_limiter);
      }

#ifdef EXTRA_STAR_LOOPS_1
      if (with_feedback) {
        t_prep1 = scheduler_addtask(s, task_type_send, task_subtype_part_prep1,
                                    ci->mpi.tag, 0, ci, cj);
      }
#endif

      if (with_rt) {
        /* Add the RT sends */
        t_rt_gradient =
            scheduler_addtask(s, task_type_send, task_subtype_rt_gradient,
                              ci->mpi.tag, 0, ci, cj);

        t_rt_transport =
            scheduler_addtask(s, task_type_send, task_subtype_rt_transport,
                              ci->mpi.tag, 0, ci, cj);
      }

      /* ci may sit above hydro.super (radiation-only reach, no
       * hydro.density link), so the per-super drift/ghost/sorts deps below
       * cannot dereference ci->hydro.super directly; fan them out to
       * every hydro.super beneath ci instead. */
      engine_wire_send_hydro_super_deps(s, ci, t_xv, t_rho, t_gradient, t_prep1,
                                        t_pack_chem_flux_prep, t_rt_gradient,
                                        t_rt_transport, with_feedback, with_rt);

      if (with_limiter) {
        scheduler_addunlock(s, ci->super->timestep, t_pack_limiter);

        /* The sync task gives particles a temporary negative time-bin, which
         * the pack would copy into the buffer. Wait for the send, and so for
         * the pack, to complete before syncing. The edge starts at the send,
         * not at the pack, because the pack must keep the send as its only
         * dependent (task_get_unique_dependent). */
        if (with_sync)
          scheduler_addunlock(s, t_limiter, ci->super->timestep_sync);
      }

      if (with_rt) {
        /* Don't send the transport stuff before the gradient stuff */
        scheduler_addunlock(s, t_rt_gradient, t_rt_transport);

        /* Make sure the gradient sends don't run before the xv is finished.
         * This can occur when a cell itself is inactive for both hydro and
         * RT, but needs to be sent over for some other cell's pair task.
         * The rt_gradient - xv dependency is special because when received,
         * these two tasks will/may activate the sorts.*/
        scheduler_addunlock(s, t_xv, t_rt_gradient);
      }
    } /* if t_xv == NULL */

    /* Independent of t_xv's own gate above. The walk can first satisfy
     * l != NULL (density reaches the node) at an ancestor with
     * radiation_reaches_node == 0, which creates t_xv there and passes it
     * down non-NULL to every descendant; a deeper cell where
     * radiation_reaches_node only later becomes true must still get its
     * hii tasks, so this uses its own t_hii_tag_recv == NULL sentinel
     * rather than piggy-backing on t_xv's. */
    if (radiation_reaches_node && t_hii_tag_recv == NULL) {
      /* Make sure this cell is tagged (idempotent: a no-op if the t_xv
       * block above already tagged it). */
      cell_ensure_tagged(ci);

      /* HII report-back tasks, activated by cell_unskip.c for an active
       * boundary radiation pair. The inverted recv only needs this rank's
       * own tag, already minted above via cell_ensure_tagged(ci), so it
       * can be created here, pre-exchange. cj carries the computing
       * rank's identity in t->cj, consumed by scheduler_enqueue's
       * MPI_Irecv (scheduler.c). */
      t_hii_tag_recv = scheduler_addtask(
          s, task_type_recv, task_subtype_part_hii_tag, ci->mpi.tag, 0, ci, cj);

      /* Normal direction: no inversion needed. */
      t_hii_state_send =
          scheduler_addtask(s, task_type_send, task_subtype_part_hii_state,
                            ci->mpi.tag, 0, ci, cj);

      /* Order the send behind this rank's own post-cooling write
       * of the state it ships. */
      if (e->policy & engine_policy_cooling)
        engine_wire_send_hii_state_cooling_dep(s, ci, t_hii_state_send);
    }

    /* The formation loop of the other rank reads the gas after the kick. */
    if (with_sink_formation_gas && l != NULL && t_sink_formation == NULL) {
      cell_ensure_tagged(ci);

      t_sink_formation =
          scheduler_addtask(s, task_type_send, task_subtype_part_sink_formation,
                            ci->mpi.tag, 0, ci, cj);
      t_pack_sink_formation = scheduler_addtask(
          s, task_type_pack, task_subtype_part_sink_formation, 0, 0, ci, cj);

      scheduler_addunlock(s, t_pack_sink_formation, t_sink_formation);
      scheduler_addunlock(s, ci->super->kick2, t_pack_sink_formation);
      scheduler_addunlock(s, t_sink_formation, ci->super->timestep);
    }

    /* Add them to the local cell. */
    engine_addlink(e, &ci->mpi.send, t_xv);
    engine_addlink(e, &ci->mpi.send, t_rho);
#ifdef EXTRA_HYDRO_LOOP
    engine_addlink(e, &ci->mpi.send, t_gradient);
    if (with_chem_flux_prep_comm) {
      engine_addlink(e, &ci->mpi.send, t_chem_flux_prep);
      engine_addlink(e, &ci->mpi.pack, t_pack_chem_flux_prep);
    }
#endif
    if (t_hii_tag_recv != NULL) {
      engine_addlink(e, &ci->mpi.recv, t_hii_tag_recv);
      engine_addlink(e, &ci->mpi.send, t_hii_state_send);
    }
    if (t_sink_formation != NULL) {
      engine_addlink(e, &ci->mpi.send, t_sink_formation);
      engine_addlink(e, &ci->mpi.pack, t_pack_sink_formation);
    }
    if (with_limiter) {
      engine_addlink(e, &ci->mpi.send, t_limiter);
      engine_addlink(e, &ci->mpi.pack, t_pack_limiter);
    }
#ifdef EXTRA_STAR_LOOPS_1
    if (with_feedback) engine_addlink(e, &ci->mpi.send, t_prep1);
#endif

    if (with_rt) {
      /* Add them to the local cell. */
      engine_addlink(e, &ci->mpi.send, t_rt_gradient);
      engine_addlink(e, &ci->mpi.send, t_rt_transport);
    }
  }

  /* Recurse? */
  if (ci->split)
    for (int k = 0; k < 8; k++)
      if (ci->progeny[k] != NULL)
        engine_addtasks_send_hydro(
            e, ci->progeny[k], cj, t_xv, t_rho, t_gradient, t_prep1, t_limiter,
            t_pack_limiter, t_chem_flux_prep, t_pack_chem_flux_prep,
            t_rt_gradient, t_rt_transport, t_hii_tag_recv, t_hii_state_send,
            t_sink_formation, t_pack_sink_formation, with_feedback,
            with_limiter, with_sync, with_rt);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add send tasks for the stars pairs to a hierarchy of cells.
 *
 * @TODO: Add t_sf_sink_counts
 *
 * @param e The #engine.
 * @param ci The sending #cell.
 * @param cj Dummy cell containing the nodeID of the receiving node.
 * @param t_density The send_density #task, if it has already been created.
 * @param t_prep2 The send_prep2 #task, if it has already been created.
 * @param t_prep3 The send_prep3 #task, if it has already been created.
 * @param t_prep4 The send_prep4 #task, if it has already been created.
 * @param t_sf_counts The send_sf_counts, if it has been created.
 * @param with_star_formation Are we running with star formation on?
 * @param with_star_formation_sink Are we running with star formation sink?
 */
void engine_addtasks_send_stars(struct engine *e, struct cell *ci,
                                struct cell *cj, struct task *t_density,
                                struct task *t_prep2, struct task *t_prep3,
                                struct task *t_prep4, struct task *t_sf_counts,
                                const int with_star_formation,
                                const int with_star_formation_sink) {
#ifdef WITH_MPI
  struct link *l = NULL;
  struct scheduler *s = &e->sched;
  const int nodeID = cj->nodeID;

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(ci, cell_flag_has_tasks)) return;

  /* TODO: Here we'll need to do the same trick as engine_addtasks_send_gravity
     to add the dependencies with both SF and SF_sinks */
  if (t_sf_counts == NULL && with_star_formation && ci->hydro.count > 0) {
#ifdef SWIFT_DEBUG_CHECKS
    if (ci->depth != 0)
      error(
          "Attaching a sf_count task at a non-top level c->depth=%d "
          "c->count=%d",
          ci->depth, ci->hydro.count);
#endif
    t_sf_counts = scheduler_addtask(s, task_type_send, task_subtype_sf_counts,
                                    ci->mpi.tag, 0, ci, cj);
    scheduler_addunlock(s, ci->hydro.star_formation, t_sf_counts);
  }
  if (t_sf_counts == NULL && with_star_formation_sink &&
      (ci->hydro.count > 0 || ci->sinks.count > 0)) {
#ifdef SWIFT_DEBUG_CHECKS
    if (ci->depth != 0)
      error(
          "Attaching a sf_sink_count task at a non-top level c->depth=%d "
          "c->hydro.count=%d c->sinks.count=%d",
          ci->depth, ci->hydro.count, ci->sinks.count);
#endif
    t_sf_counts = scheduler_addtask(s, task_type_send, task_subtype_sf_counts,
                                    ci->mpi.tag, 0, ci, cj);

    /* Don't send before we formed sinks. */
    scheduler_addunlock(s, ci->sinks.star_formation_sink, t_sf_counts);
  }

  /* Check if any of the density tasks are for the target node. */
  for (l = ci->stars.density; l != NULL; l = l->next)
    if (l->t->ci->nodeID == nodeID ||
        (l->t->cj != NULL && l->t->cj->nodeID == nodeID))
      break;

  /* If so, attach send tasks. */
  if (l != NULL) {

    if (t_density == NULL) {

      /* Make sure this cell is tagged. */
      cell_ensure_tagged(ci);

      /* Create the tasks and their dependencies? */
      t_density =
          scheduler_addtask(s, task_type_send, task_subtype_spart_density,
                            ci->mpi.tag, 0, ci, cj);

#ifdef EXTRA_STAR_LOOPS_2
      t_prep2 = scheduler_addtask(s, task_type_send, task_subtype_spart_prep2,
                                  ci->mpi.tag, 0, ci, cj);
#endif
#ifdef EXTRA_STAR_LOOPS_3
      t_prep3 = scheduler_addtask(s, task_type_send, task_subtype_spart_prep3,
                                  ci->mpi.tag, 0, ci, cj);
#endif
#ifdef EXTRA_STAR_LOOPS_4
      t_prep4 = scheduler_addtask(s, task_type_send, task_subtype_spart_prep4,
                                  ci->mpi.tag, 0, ci, cj);
#endif

      /* Density ghost before first send */
      scheduler_addunlock(s, ci->hydro.super->stars.ghost_out, t_density);

      /* Drift before first send */
      scheduler_addunlock(s, ci->hydro.super->stars.drift, t_density);

      /* Track the tail of the send-chain to eventually unlock stars_out */
      struct task *last_send = t_density;

#ifdef EXTRA_STAR_LOOPS_1
      /* The first send_stars task should unlock prep1 ghost */
      scheduler_addunlock(s, t_density, ci->hydro.super->stars.prep1_ghost);
#endif
#ifdef EXTRA_STAR_LOOPS_2
      /* Ensure physical MPI ordering: Loop 2 send must follow Loop 1 send */
      scheduler_addunlock(s, t_density, t_prep2);

      /* Local ghost must finish before we send its results */
      scheduler_addunlock(s, ci->hydro.super->stars.prep2_ghost, t_prep2);
      last_send = t_prep2;
#endif

#ifdef EXTRA_STAR_LOOPS_3
      /* Previous send unlocks the next ghost */
      scheduler_addunlock(s, last_send, ci->hydro.super->stars.prep3_ghost);

      /* Local ghost must finish before we send its results */
      scheduler_addunlock(s, ci->hydro.super->stars.prep3_ghost, t_prep3);

      /* Ensure physical MPI ordering */
      scheduler_addunlock(s, last_send, t_prep3);
      last_send = t_prep3;
#endif

#ifdef EXTRA_STAR_LOOPS_4
      /* Previous send unlocks the next ghost */
      scheduler_addunlock(s, last_send, ci->hydro.super->stars.prep4_ghost);

      /* Local ghost must finish before we send its results */
      scheduler_addunlock(s, ci->hydro.super->stars.prep4_ghost, t_prep4);

      /* Ensure physical MPI ordering */
      scheduler_addunlock(s, last_send, t_prep4);
      last_send = t_prep4;
#endif
      /* The last active send unlocks the end of the star block */
      scheduler_addunlock(s, last_send, ci->hydro.super->stars.stars_out);

      /* t_sf_counts covers the whole subtree, so gate on its existence. */
      if (t_sf_counts != NULL) {
        scheduler_addunlock(s, t_sf_counts, t_density);
#ifdef EXTRA_STAR_LOOPS_2
        scheduler_addunlock(s, t_sf_counts, t_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
        scheduler_addunlock(s, t_sf_counts, t_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
        scheduler_addunlock(s, t_sf_counts, t_prep4);
#endif
      }
    }

    engine_addlink(e, &ci->mpi.send, t_density);
#ifdef EXTRA_STAR_LOOPS_2
    engine_addlink(e, &ci->mpi.send, t_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
    engine_addlink(e, &ci->mpi.send, t_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
    engine_addlink(e, &ci->mpi.send, t_prep4);
#endif
    if (t_sf_counts != NULL) {
      engine_addlink(e, &ci->mpi.send, t_sf_counts);
    }
  }

  /* Recurse? */
  if (ci->split)
    for (int k = 0; k < 8; k++)
      if (ci->progeny[k] != NULL)
        engine_addtasks_send_stars(
            e, ci->progeny[k], cj, t_density, t_prep2, t_prep3, t_prep4,
            t_sf_counts, with_star_formation, with_star_formation_sink);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add send tasks for the black holes pairs to a hierarchy of cells.
 *
 * @param e The #engine.
 * @param ci The sending #cell.
 * @param cj Dummy cell containing the nodeID of the receiving node.
 * @param t_rho The density comm. task, if it has already been created.
 * @param t_bh_merger The BH swallow comm. task, if it has already been created.
 * @param t_gas_swallow The gas swallow comm. task, if it has already been
 * created.
 * @param t_feedback The send_feed #task, if it has already been created.
 */
void engine_addtasks_send_black_holes(struct engine *e, struct cell *ci,
                                      struct cell *cj, struct task *t_rho,
                                      struct task *t_bh_merger,
                                      struct task *t_gas_swallow,
                                      struct task *t_feedback) {

#ifdef WITH_MPI

  struct link *l = NULL;
  struct scheduler *s = &e->sched;
  const int nodeID = cj->nodeID;

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(ci, cell_flag_has_tasks)) return;

  /* Check if any of the density tasks are for the target node. */
  for (l = ci->black_holes.density; l != NULL; l = l->next)
    if (l->t->ci->nodeID == nodeID ||
        (l->t->cj != NULL && l->t->cj->nodeID == nodeID))
      break;

  /* If so, attach send tasks. */
  if (l != NULL) {

    if (t_rho == NULL) {

      /* Make sure this cell is tagged. */
      cell_ensure_tagged(ci);

      /* Create the tasks and their dependencies? */
      t_rho = scheduler_addtask(s, task_type_send, task_subtype_bpart_rho,
                                ci->mpi.tag, 0, ci, cj);

      t_bh_merger = scheduler_addtask(
          s, task_type_send, task_subtype_bpart_merger, ci->mpi.tag, 0, ci, cj);

      t_gas_swallow = scheduler_addtask(
          s, task_type_send, task_subtype_part_swallow, ci->mpi.tag, 0, ci, cj);

      t_feedback =
          scheduler_addtask(s, task_type_send, task_subtype_bpart_feedback,
                            ci->mpi.tag, 0, ci, cj);

      /* The send_black_holes task should unlock the super_cell's BH exit point
       * task. */
      scheduler_addunlock(s, t_feedback,
                          ci->hydro.super->black_holes.black_holes_out);

      scheduler_addunlock(s, ci->hydro.super->black_holes.swallow_ghost_3,
                          t_feedback);

      /* Ghost before you send */
      scheduler_addunlock(s, ci->hydro.super->black_holes.drift, t_rho);
      scheduler_addunlock(s, ci->hydro.super->black_holes.density_ghost, t_rho);
      scheduler_addunlock(s, t_rho,
                          ci->hydro.super->black_holes.swallow_ghost_1);

      scheduler_addunlock(s, ci->hydro.super->black_holes.swallow_ghost_1,
                          t_bh_merger);
      scheduler_addunlock(s, t_bh_merger,
                          ci->hydro.super->black_holes.swallow_ghost_3);

      scheduler_addunlock(s, ci->hydro.super->black_holes.swallow_ghost_1,
                          t_gas_swallow);
      scheduler_addunlock(s, t_gas_swallow,
                          ci->hydro.super->black_holes.swallow_ghost_2);
    }

    engine_addlink(e, &ci->mpi.send, t_rho);
    engine_addlink(e, &ci->mpi.send, t_bh_merger);
    engine_addlink(e, &ci->mpi.send, t_gas_swallow);
    engine_addlink(e, &ci->mpi.send, t_feedback);
  }

  /* Recurse? */
  if (ci->split)
    for (int k = 0; k < 8; k++)
      if (ci->progeny[k] != NULL)
        engine_addtasks_send_black_holes(e, ci->progeny[k], cj, t_rho,
                                         t_bh_merger, t_gas_swallow,
                                         t_feedback);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add send tasks for the sinks pairs to a hierarchy of cells.
 *
 * @param e The #engine.
 * @param ci The sending #cell.
 * @param cj Dummy cell containing the nodeID of the receiving node.
 * @param t_rho The density comm. task, if it has already been created.
 * @param t_sink_merge The sink swallow comm. task, if it has already been
 * created.
 * @param t_sink_gas_swallow The sink gas swallow comm. task, if it has already
 * been created.
 * @param t_sink_formation_counts The send_sink_formation_counts, if it has
 * been created.
 * @param t_sink_xv The send #task of the sinks before the fixed-aperture
 * sink formation loop, if it has been created.
 */
void engine_addtasks_send_sinks(struct engine *e, struct cell *ci,
                                struct cell *cj, struct task *t_rho,
                                struct task *t_sink_merger,
                                struct task *t_sink_gas_swallow,
                                struct task *t_sink_formation_counts,
                                struct task *t_sink_xv) {

#ifdef WITH_MPI
  struct link *l = NULL;
  struct scheduler *s = &e->sched;
  const int nodeID = cj->nodeID;

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(ci, cell_flag_has_tasks)) return;

  /* Send the new sink counts after sink formation */
  if (t_sink_formation_counts == NULL && (ci->hydro.count > 0)) {
#ifdef SWIFT_DEBUG_CHECKS
    if (ci->depth != 0)
      error(
          "Attaching a sink_formation_count task at a non-top level "
          "c->depth=%d "
          "c->sinks.count=%d",
          ci->depth, ci->sinks.count);
#endif
    t_sink_formation_counts =
        scheduler_addtask(s, task_type_send, task_subtype_sink_formation_counts,
                          ci->mpi.tag, 0, ci, cj);
    scheduler_addunlock(s, ci->sinks.sink_formation, t_sink_formation_counts);
  }

  /* Check if any of the density tasks are for the target node. */
  for (l = ci->sinks.density; l != NULL; l = l->next)
    if (l->t->ci->nodeID == nodeID ||
        (l->t->cj != NULL && l->t->cj->nodeID == nodeID))
      break;

  /* If so, attach send tasks. */
  if (l != NULL) {
    if (t_rho == NULL) {

      /* Make sure this cell is tagged. */
      cell_ensure_tagged(ci);

      /* Create the tasks and their dependencies? */
      t_rho = scheduler_addtask(s, task_type_send, task_subtype_sink_rho,
                                ci->mpi.tag, 0, ci, cj);

      t_sink_gas_swallow =
          scheduler_addtask(s, task_type_send, task_subtype_sink_gas_swallow,
                            ci->mpi.tag, 0, ci, cj);

      t_sink_merger = scheduler_addtask(
          s, task_type_send, task_subtype_sink_merger, ci->mpi.tag, 0, ci, cj);

      /* The formation loop of the other rank reads the drifted sinks. */
      if (sink_formation_gas_loop_is_active(e->sink_properties)) {
        t_sink_xv = scheduler_addtask(s, task_type_send, task_subtype_sink_xv,
                                      ci->mpi.tag, 0, ci, cj);
        scheduler_addunlock(s, ci->hydro.super->sinks.drift, t_sink_xv);
        scheduler_addunlock(s, t_sink_xv, ci->top->sinks.sink_formation);
      }

      /* Drift before you send density */
      scheduler_addunlock(s, ci->hydro.super->sinks.drift, t_rho);

      /* Ghost before you send density: i.e. first compute smoothing lengths */
      scheduler_addunlock(s, ci->hydro.super->sinks.density_ghost, t_rho);
      scheduler_addunlock(s, t_rho, ci->hydro.super->sinks.sink_ghost1);

      if (ci->hydro.count > 0) {
        /* Add dependencies send_sink_counts --> send rho, gas swallow, sink
           merger. This ensures the new counts are sent before any other
           information */
        scheduler_addunlock(s, t_sink_formation_counts, t_rho);
        scheduler_addunlock(s, t_sink_formation_counts, t_sink_gas_swallow);
        scheduler_addunlock(s, t_sink_formation_counts, t_sink_merger);
      }

      /* Note that agter sink_swallow, we know who the sinks will
         swallow. Hence we can send both merger data at the same time */
      /* Ghost1 before you send the sink gas swallow */
      scheduler_addunlock(s, ci->hydro.super->sinks.sink_ghost1,
                          t_sink_gas_swallow);

      /* Unlock sink_ghost2 after sending */
      scheduler_addunlock(s, t_sink_gas_swallow,
                          ci->hydro.super->sinks.sink_ghost2);

      /* Ghost1 before you send the sink merger. */
      scheduler_addunlock(s, ci->hydro.super->sinks.sink_ghost1, t_sink_merger);

      /* Unlock the sink exit point after sending */
      scheduler_addunlock(s, t_sink_merger, ci->hydro.super->sinks.sink_out);
    }

    engine_addlink(e, &ci->mpi.send, t_rho);
    engine_addlink(e, &ci->mpi.send, t_sink_merger);
    engine_addlink(e, &ci->mpi.send, t_sink_gas_swallow);
    if (t_sink_xv != NULL) engine_addlink(e, &ci->mpi.send, t_sink_xv);

    if (ci->hydro.count > 0) {
      engine_addlink(e, &ci->mpi.send, t_sink_formation_counts);
    }
  }

  /* Recurse? */
  if (ci->split)
    for (int k = 0; k < 8; k++)
      if (ci->progeny[k] != NULL)
        engine_addtasks_send_sinks(e, ci->progeny[k], cj, t_rho, t_sink_merger,
                                   t_sink_gas_swallow, t_sink_formation_counts,
                                   t_sink_xv);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add recv tasks for hydro pairs to a hierarchy of cells.
 *
 * @param e The #engine.
 * @param c The foreign #cell.
 * @param t_xv The recv_xv #task, if it has already been created.
 * @param t_rho The recv_rho #task, if it has already been created.
 * @param t_gradient The recv_gradient #task, if it has already been created.
 * @param t_prep1 The recv_prep1 #task, if it has already been created.
 * @param t_limiter The recv_limiter #task, if it has already been created.
 * @param t_unpack_limiter The unpack_limiter #task, if it has already been
 * created.
 * @param t_chem_flux_prep The recv #task of the chemistry flux prep data, if
 * it has already been created.
 * @param t_unpack_chem_flux_prep The unpack #task of the chemistry flux prep
 * data, if it has already been created.
 * @param t_rt_gradient The recv_rt_gradient #task, if it has already been
 * created.
 * @param t_rt_transport The recv_rt_transport #task, if it has already been
 * created.
 * @param t_rt_sorts The rt_sort #task, if it has already been created.
 * @param tend The top-level time-step communication #task.
 * @param with_feedback Are we running with stellar feedback?
 * @param with_black_holes Are we running with black holes?
 * @param with_sinks Are we running with sinks?
 * @param with_limiter Are we running with the time-step limiter?
 * @param with_sync Are we running with time-step synchronization?
 * @param with_rt Are we running with radiative transfer?
 * @param cj_hii_tag Dummy cell carrying the destination nodeID for the
 * inverted send_part_hii_tag (this rank is the computing rank here, and the
 * destination is @p c's owner). Only cj's nodeID is read by the send
 * (task_type_send never dereferences cj's other fields); it can be the same
 * #cell object as @p c itself (this happens for a proxy's first cell, k == 0,
 * in the caller's construction loop), which is harmless since only the nodeID
 * is ever consulted.
 * @param t_hii_tag_send The send_part_hii_tag #task (inverted direction:
 * created here since this is post-exchange over this rank's foreign cells and
 * needs @p c's tag), if already created.
 * @param t_hii_state_recv The recv_part_hii_state #task, if already
 * created.
 * @param t_sink_formation The recv #task of the gas data of the
 * fixed-aperture sink formation loop, if it has already been created.
 * @param t_unpack_sink_formation The unpack #task of the same data, if it
 * has already been created.
 */
void engine_addtasks_recv_hydro(
    struct engine *e, struct cell *c, struct task *t_xv, struct task *t_rho,
    struct task *t_gradient, struct task *t_prep1, struct task *t_limiter,
    struct task *t_unpack_limiter, struct task *t_chem_flux_prep,
    struct task *t_unpack_chem_flux_prep, struct task *t_rt_gradient,
    struct task *t_rt_transport, struct task *t_rt_sorts,
    struct task *const tend, const int with_feedback,
    const int with_black_holes, const int with_sinks, const int with_limiter,
    const int with_sync, const int with_rt, struct cell *cj_hii_tag,
    struct task *t_hii_tag_send, struct task *t_hii_state_recv,
    struct task *t_sink_formation, struct task *t_unpack_sink_formation) {

#ifdef WITH_MPI
  struct scheduler *s = &e->sched;
  const int with_sink_formation_gas =
      with_sinks && sink_formation_gas_loop_is_active(e->sink_properties);
#ifdef EXTRA_HYDRO_LOOP
  const int with_chem_flux_prep_comm =
      chemistry_need_flux_prep_loop(e->chemistry);
#endif

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Have we reached a level where there are any hydro tasks, or does this
   * cell carry a radiation_in link (the HII gather's foreign reach
   * exceeds the hydro density window, see engine_addtasks_send_hydro)? */
  if (t_xv == NULL &&
      (c->hydro.density != NULL || c->stars.radiation_in != NULL)) {

    /* Unconditional check: the radiation_in arm of the predicate above can
     * disagree across ranks if boundary-pair splitting is not symmetric,
     * and a tag of -1 passed to MPI_Irecv is MPI_ANY_TAG,
     * i.e. a silent wildcard recv on the live hydro channel. Fail at
     * creation time instead. */
    if (c->mpi.tag < 0) error("Trying to receive from untagged cell.");

    /* Create the tasks. */
    t_xv = scheduler_addtask(s, task_type_recv, task_subtype_xv, c->mpi.tag, 0,
                             c, NULL);
    t_rho = scheduler_addtask(s, task_type_recv, task_subtype_rho, c->mpi.tag,
                              0, c, NULL);

    scheduler_addunlock(s, t_xv, t_rho);

#ifdef EXTRA_HYDRO_LOOP
    t_gradient = scheduler_addtask(s, task_type_recv, task_subtype_gradient,
                                   c->mpi.tag, 0, c, NULL);
    scheduler_addunlock(s, t_xv, t_gradient);
    scheduler_addunlock(s, t_rho, t_gradient);

    if (with_chem_flux_prep_comm) {
      t_chem_flux_prep =
          scheduler_addtask(s, task_type_recv, task_subtype_chemistry_flux_prep,
                            c->mpi.tag, 0, c, NULL);
      t_unpack_chem_flux_prep = scheduler_addtask(
          s, task_type_unpack, task_subtype_chemistry_flux_prep, 0, 0, c, NULL);

      scheduler_addunlock(s, t_chem_flux_prep, t_unpack_chem_flux_prep);

      /* The whole-part messages also carry the flux prep data, which must
         not overwrite the received ones. The stars activate rho without the
         gradient. */
      scheduler_addunlock(s, t_xv, t_unpack_chem_flux_prep);
      scheduler_addunlock(s, t_rho, t_unpack_chem_flux_prep);
      scheduler_addunlock(s, t_gradient, t_unpack_chem_flux_prep);
    }
#endif

    if (with_limiter) {
      t_limiter = scheduler_addtask(s, task_type_recv, task_subtype_limiter,
                                    c->mpi.tag, 0, c, NULL);
      t_unpack_limiter = scheduler_addtask(s, task_type_unpack,
                                           task_subtype_limiter, 0, 0, c, NULL);

      scheduler_addunlock(s, t_limiter, t_unpack_limiter);
    }

#ifdef EXTRA_STAR_LOOPS_1
    if (with_feedback) {
      t_prep1 = scheduler_addtask(s, task_type_recv, task_subtype_part_prep1,
                                  c->mpi.tag, 0, c, NULL);
    }
#endif

    if (with_rt) {
      /* Create the tasks. */
      t_rt_gradient = scheduler_addtask(
          s, task_type_recv, task_subtype_rt_gradient, c->mpi.tag, 0, c, NULL);
      t_rt_transport = scheduler_addtask(
          s, task_type_recv, task_subtype_rt_transport, c->mpi.tag, 0, c, NULL);
      /* Also create the rt_advance_cell_time tasks for the foreign cells
       * for the sub-cycling. */

#ifdef SWIFT_RT_DEBUG_CHECKS
      if (c->super == NULL)
        error("trying to add rt_advance_cell_time above super level...");
      if (c->top->rt.rt_collect_times == NULL) {
        error("rt_collect_times should exist already");
      }
      if (c->super->rt.rt_advance_cell_time == NULL) {
        error("rt_advance_cell_times should exist already");
      }
#endif

      /* Make sure we sort after receiving RT data. The hydro sorts may or may
       * not be active. Blocking them with dependencies deadlocks with MPI. So
       * add a new sort task instead, which will just do nothing if the cell is
       * already sorted. */
      t_rt_sorts = scheduler_addtask(s, task_type_rt_sort, task_subtype_none, 0,
                                     0, c, NULL);
      c->rt.rt_sorts = t_rt_sorts;
      if (c->hydro.sorts != NULL) {
        /* Copy task flags. While these should always be empty for sorts, better
         * be safe than spend hours looking for this. */
        t_rt_sorts->flags = c->hydro.sorts->flags;
        /* Make sure the normal hydro sorts run before the RT sorts run. */
        scheduler_addunlock(s, c->hydro.sorts, t_rt_sorts);
        /* Don't run gradients on unsorted cells. */
        scheduler_addunlock(s, c->hydro.sorts, t_rt_gradient);
      }

      /* Make sure the second receive doesn't get enqueued before the first one
       * is done */
      scheduler_addunlock(s, t_rt_gradient, t_rt_sorts);
      scheduler_addunlock(s, t_rt_gradient, t_rt_transport);
      /* Avoid situation where we receive while the sort hasn't finished yet. */
      scheduler_addunlock(s, t_rt_sorts, t_rt_transport);
      /* If one or both recv tasks are active, make sure the
       * rt_advance_cell_time tasks doesn't run before them */
      scheduler_addunlock(s, t_rt_gradient, c->super->rt.rt_advance_cell_time);
      scheduler_addunlock(s, t_rt_transport, c->super->rt.rt_advance_cell_time);
      /* Make sure the gradient recv don't run before the xv is finished.
       * This can occur when a cell itself is inactive for both hydro and
       * RT, but needs to be sent over for some other cell's pair task.
       * For active cells, you must make sure that t_rho and t_gradient have
       * been received first. As there is no guarantee which message will
       * arrive first, you might overwrite data otherwise. */

      scheduler_addunlock(s, t_xv, t_rt_gradient);
      scheduler_addunlock(s, t_rho, t_rt_gradient);
#ifdef EXTRA_HYDRO_LOOP
      scheduler_addunlock(s, t_gradient, t_rt_gradient);
#endif
    }
  }

  /* Independent of t_xv's own gate above. The walk can first satisfy
   * the outer condition via c->hydro.density at an ancestor with
   * c->stars.radiation_in == NULL, which creates t_xv there and passes it
   * down non-NULL to every descendant; a deeper cell that carries its own
   * radiation_in link must still get its hii tasks, so this uses its own
   * t_hii_tag_send == NULL sentinel rather than piggy-backing on t_xv's. */
  if (c->stars.radiation_in != NULL && t_hii_tag_send == NULL) {
    /* HII report-back tasks, activated by cell_unskip.c for an active
     * boundary radiation pair. The inverted send needs @p c's own tag,
     * only known post-exchange, so it is created here rather than in the
     * send-phase function. */
#ifdef SWIFT_DEBUG_CHECKS
    if (c->mpi.tag < 0) error("Trying to send from untagged cell.");
#endif

    /* Inverted direction: ci = c, the foreign cell being reported
     * on; cj carries the destination (c's owner) so ci != cj. */
    t_hii_tag_send =
        scheduler_addtask(s, task_type_send, task_subtype_part_hii_tag,
                          c->mpi.tag, 0, c, cj_hii_tag);

    /* Normal direction: no inversion needed. */
    t_hii_state_recv = scheduler_addtask(
        s, task_type_recv, task_subtype_part_hii_state, c->mpi.tag, 0, c, NULL);

    /* recv_xv/recv_rho/recv_gradient -> recv_part_hii_state: part_mpi_type
     * ships the WHOLE struct part for all three channels, so any of them
     * landing after the state message would clobber the freshly delivered
     * T_eligibility/mu_eligibility/neutral_H_frac with the owner's
     * pre-cooling snapshot.
     * Safe to fire unconditionally here (not in the if (t_xv != NULL) block
     * below): this creation guard only runs once per cell, whereas
     * t_xv/t_rho/t_gradient are inherited unchanged through the recursion
     * and would otherwise be paired with the same t_hii_state_recv at every
     * descendant level. */
    scheduler_addunlock(s, t_xv, t_hii_state_recv);
    scheduler_addunlock(s, t_rho, t_hii_state_recv);
#ifdef EXTRA_HYDRO_LOOP
    scheduler_addunlock(s, t_gradient, t_hii_state_recv);
#endif

    /* This rank's local hii_ionization_feedback pass(es) over the
     * foreign copy of c must finish (and drain their claim stamps, see
     * feedback_pack_hii_tag_report) before the report-back send packs
     * them. The freshly received owner state must land before the
     * local pass reads it. Unlocks from/to EVERY local
     * hii_ionization_feedback reachable via c's radiation_in links, not
     * just one: the pack mutates the parts it reads
     * (claimed_this_pass = 0), so a partial edge set would silently lose
     * claims from the omitted region. */
    engine_radiation_wire_local_hii_deps(s, c, e->nodeID, t_hii_tag_send,
                                         t_hii_state_recv);
  }

  /* The formation loop reads active foreign gas after its kick. */
  if (with_sink_formation_gas && c->hydro.density != NULL &&
      t_sink_formation == NULL) {
    if (c->mpi.tag < 0)
      error("Trying to receive part_sink_formation from untagged cell.");

    t_sink_formation =
        scheduler_addtask(s, task_type_recv, task_subtype_part_sink_formation,
                          c->mpi.tag, 0, c, NULL);
    t_unpack_sink_formation = scheduler_addtask(
        s, task_type_unpack, task_subtype_part_sink_formation, 0, 0, c, NULL);

    scheduler_addunlock(s, t_sink_formation, t_unpack_sink_formation);
    scheduler_addunlock(s, t_xv, t_unpack_sink_formation);
    scheduler_addunlock(s, t_rho, t_unpack_sink_formation);
#ifdef EXTRA_HYDRO_LOOP
    scheduler_addunlock(s, t_gradient, t_unpack_sink_formation);
#endif
  }

  /* Outside the t_xv != NULL gate below, since a radiation-only branch
   * (no c->hydro.density anywhere in it) never sets t_xv at all. */
  if (t_hii_tag_send != NULL) {
    engine_addlink(e, &c->mpi.send, t_hii_tag_send);
    engine_addlink(e, &c->mpi.recv, t_hii_state_recv);
  }

  if (t_xv != NULL) {
    engine_addlink(e, &c->mpi.recv, t_xv);
    engine_addlink(e, &c->mpi.recv, t_rho);
#ifdef EXTRA_HYDRO_LOOP
    engine_addlink(e, &c->mpi.recv, t_gradient);
    if (with_chem_flux_prep_comm) {
      engine_addlink(e, &c->mpi.recv, t_chem_flux_prep);
      engine_addlink(e, &c->mpi.unpack, t_unpack_chem_flux_prep);
    }
#endif
    if (with_limiter) {
      engine_addlink(e, &c->mpi.recv, t_limiter);
      engine_addlink(e, &c->mpi.unpack, t_unpack_limiter);
    }
#ifdef EXTRA_STAR_LOOPS_1
    if (with_feedback) engine_addlink(e, &c->mpi.recv, t_prep1);
#endif

    /* Add dependencies. */
    if (c->hydro.sorts != NULL) {
      scheduler_addunlock(s, t_xv, c->hydro.sorts);
      scheduler_addunlock(s, c->hydro.sorts, t_rho);
#if defined(MPI_SYMMETRIC_FORCE_INTERACTION) && defined(EXTRA_HYDRO_LOOP)
      scheduler_addunlock(s, c->hydro.sorts, t_gradient);
#endif
    }

    for (struct link *l = c->hydro.density; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_xv, l->t);
      scheduler_addunlock(s, l->t, t_rho);
    }
#ifdef EXTRA_HYDRO_LOOP
    for (struct link *l = c->hydro.gradient; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_rho, l->t);
      scheduler_addunlock(s, l->t, t_gradient);
    }
    for (struct link *l = c->hydro.force; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_gradient, l->t);
      scheduler_addunlock(s, l->t, tend);
      if (with_chem_flux_prep_comm)
        scheduler_addunlock(s, t_unpack_chem_flux_prep, l->t);
    }
    /* The prep pass must read the same foreign particles as the force loop.
       Only xv is received for an inactive foreign cell. */
    for (struct link *l = c->hydro.chemistry_flux_prep; l != NULL;
         l = l->next) {
      scheduler_addunlock(s, t_xv, l->t);
      scheduler_addunlock(s, t_gradient, l->t);
      scheduler_addunlock(s, l->t, tend);
    }
#else
    for (struct link *l = c->hydro.force; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_rho, l->t);
      scheduler_addunlock(s, l->t, tend);
    }
#endif

    if (with_limiter) {
      for (struct link *l = c->hydro.limiter; l != NULL; l = l->next) {
        scheduler_addunlock(s, t_unpack_limiter, l->t);
      }
    }

    /* Make sure the gas density has been computed before the
     * stars compute theirs. */
    if (with_feedback) {
      for (struct link *l = c->stars.density; l != NULL; l = l->next) {
        scheduler_addunlock(s, t_rho, l->t);
      }

#ifdef EXTRA_STAR_LOOPS_1
      /* Receive gas parts after everything is finished in prep1 loop */
      for (struct link *l = c->stars.prepare1; l != NULL; l = l->next) {
        scheduler_addunlock(s, l->t, t_prep1);
      }

      /* Start updating stars in prep2 only after the updated gas parts have
       * been received */
#ifdef EXTRA_STAR_LOOPS_2
      for (struct link *l = c->stars.prepare2; l != NULL; l = l->next) {
        scheduler_addunlock(s, t_prep1, l->t);
      }
#endif
#endif /* EXTRA_STAR_LOOPS_1 */
    }

    /* Make sure the part have been received before the BHs compute their
     * accretion rates (depends on particles' rho). */
    if (with_black_holes) {
      for (struct link *l = c->black_holes.density; l != NULL; l = l->next) {
        /* t_rho is not activated for cells with no active hydro, so we need
           to add an additional dependency on t_xv for these cells */
        scheduler_addunlock(s, t_xv, l->t);
        scheduler_addunlock(s, t_rho, l->t);
      }
    }

    /* Make sure the foreign gas has been received before the local
     * radiation_in pass(es) over it run. t_rho alone is not sufficient,
     * same reasoning as the black_holes.density loop above: it is not
     * activated for cells with no active hydro. t_gradient carries the
     * same whole-struct part_mpi_type payload and lands last of the three,
     * so it must also be wired or a claim written mid-pass can be wiped by
     * an in-flight recv_gradient. */
    for (struct link *l = c->stars.radiation_in; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_xv, l->t);
      scheduler_addunlock(s, t_rho, l->t);
#ifdef EXTRA_HYDRO_LOOP
      scheduler_addunlock(s, t_gradient, l->t);
#endif
    }

    /* Make sure the part have been received before the sinks compute their
     * properties (depends on particles' rho). */
    if (with_sinks) {
      for (struct link *l = c->sinks.density; l != NULL; l = l->next) {
        /* t_rho is not activated for cells with no active hydro, so we need
           to add an additional dependency on t_xv for these cells */
        scheduler_addunlock(s, t_xv, l->t);
        scheduler_addunlock(s, t_rho, l->t);
      }

      /* The fixed-aperture formation loops. The end-of-step recv must not
         change the foreign cell while they run. */
      for (struct link *l = c->sinks.formation_gas; l != NULL; l = l->next) {
        scheduler_addunlock(s, t_xv, l->t);
        scheduler_addunlock(s, l->t, tend);
      }
      for (struct link *l = c->sinks.formation_sink; l != NULL; l = l->next) {
        scheduler_addunlock(s, t_xv, l->t);
        scheduler_addunlock(s, l->t, tend);
      }
    }

    /* The force loops read the foreign gas before its kick, the later loops
       after it. */
    if (t_sink_formation != NULL) {
      engine_addlink(e, &c->mpi.recv, t_sink_formation);
      engine_addlink(e, &c->mpi.unpack, t_unpack_sink_formation);

      for (struct link *l = c->hydro.force; l != NULL; l = l->next)
        scheduler_addunlock(s, l->t, t_unpack_sink_formation);
      for (struct link *l = c->sinks.formation_gas; l != NULL; l = l->next)
        scheduler_addunlock(s, t_unpack_sink_formation, l->t);
      for (struct link *l = c->sinks.density; l != NULL; l = l->next)
        scheduler_addunlock(s, t_unpack_sink_formation, l->t);
      for (struct link *l = c->stars.density; l != NULL; l = l->next)
        scheduler_addunlock(s, t_unpack_sink_formation, l->t);
    }

    if (with_rt) {
      engine_addlink(e, &c->mpi.recv, t_rt_gradient);
      engine_addlink(e, &c->mpi.recv, t_rt_transport);

      /* RT recvs mustn't run before hydro force has completed. */
      for (struct link *l = c->hydro.force; l != NULL; l = l->next) {
        scheduler_addunlock(s, l->t, t_rt_gradient);
      }

      for (struct link *l = c->rt.rt_gradient; l != NULL; l = l->next) {
        /* RT gradient tasks mustn't run before we receive necessary data */
        scheduler_addunlock(s, t_rt_gradient, l->t);
        /* Don't run gradient tasks without sorting */
        scheduler_addunlock(s, t_rt_sorts, l->t);
        /* Don't update local particles before gradient tasks are finished */
        scheduler_addunlock(s, l->t, t_rt_transport);
      }

      for (struct link *l = c->rt.rt_transport; l != NULL; l = l->next) {
        /* RT transport tasks (iact, not comm tasks!!) mustn't run before we
         * receive necessary data */
        scheduler_addunlock(s, t_rt_transport, l->t);
        /* add dependency for the timestep communication tasks. In cases where
         * RT is inactive, rt_advance_cell_time won't run, so we need to make
         * sure we don't receive data before we're done with all the work. */
        scheduler_addunlock(s, l->t, tend);
        /* advance cell time mustn't run before transport is done */
        scheduler_addunlock(s, l->t, c->super->rt.rt_advance_cell_time);
      }
    }
  }

  /* Recurse? */
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_addtasks_recv_hydro(
            e, c->progeny[k], t_xv, t_rho, t_gradient, t_prep1, t_limiter,
            t_unpack_limiter, t_chem_flux_prep, t_unpack_chem_flux_prep,
            t_rt_gradient, t_rt_transport, t_rt_sorts, tend, with_feedback,
            with_black_holes, with_sinks, with_limiter, with_sync, with_rt,
            cj_hii_tag, t_hii_tag_send, t_hii_state_recv, t_sink_formation,
            t_unpack_sink_formation);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add time rt_advance_cell_time tasks to super levels of
 * foreign cells. This function recurses down to the super level
 * and creates the required tasks, and adds a dependency between
 * rt_advance_cell_time, rt_collect_times, and tend tasks.
 *
 * In normal steps, tend mustn't run before rt_advance_cell_time or the
 * cell's ti_rt_end_min will be updated wrongly. In sub-cycles, we don't
 * have the tend tasks, so there's no worry about that. (Them missing is
 * the reason we need the rt_advanced_cell_time to complete the
 * sub-cycles in the first place)
 *
 * @param e The #engine.
 * @param c The foreign #cell.
 * @param tend The top-level time-step communication #task.
 */

void engine_addtasks_recv_rt_advance_cell_time(struct engine *e, struct cell *c,
                                               struct task *const tend) {

#ifdef WITH_MPI
  struct scheduler *s = &e->sched;

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Have we reached the super level? */
  if (c->super == c) {

#ifdef SWIFT_RT_DEBUG_CHECKS
    if (c->super == NULL)
      error("trying to add rt_advance_cell_time above super level...");
    if (c->top->rt.rt_collect_times == NULL)
      error("rt_collect_times should have been created already????");
#endif

    /* Create the rt advance times task at the super level, if it hasn't
     * already. also set all the dependencies */
    if (c->rt.rt_advance_cell_time == NULL) {

      c->rt.rt_advance_cell_time = scheduler_addtask(
          s, task_type_rt_advance_cell_time, task_subtype_none, 0, 0, c, NULL);

      /* don't run collect times before you run advance cell time */
      scheduler_addunlock(s, c->rt.rt_advance_cell_time,
                          c->top->rt.rt_collect_times);

      /* Add the dependency */
      scheduler_addunlock(s, c->super->rt.rt_advance_cell_time, tend);
    }

    /* we're done. */
    return;
  }

  /* Recurse? */
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_addtasks_recv_rt_advance_cell_time(e, c->progeny[k], tend);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add recv tasks for stars pairs to a hierarchy of cells.
 *
 * @TODO: Add t_sf_sink_counts
 *
 * @param e The #engine.
 * @param c The foreign #cell.
 * @param t_density The recv_density #task, if it has already been created.
 * @param t_prep2 The recv_prep2 #task, if it has already been created.
 * @param t_prep3 The send_prep3 #task, if it has already been created.
 * @param t_prep4 The send_prep4 #task, if it has already been created.
 * @param t_sf_counts The recv_sf_counts, if it has been created.
 * @param tend The top-level time-step communication #task.
 * @param with_star_formation Are we running with star formation on?
 * @param with_star_formation Are we running with star formation sink on?
 */
void engine_addtasks_recv_stars(struct engine *e, struct cell *c,
                                struct task *t_density, struct task *t_prep2,
                                struct task *t_prep3, struct task *t_prep4,
                                struct task *t_sf_counts,
                                /* struct task *t_sf_sink_counts, */
                                struct task *const tend,
                                const int with_star_formation,
                                const int with_star_formation_sink) {
#ifdef WITH_MPI
  struct scheduler *s = &e->sched;

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  if (t_sf_counts == NULL && with_star_formation && c->hydro.count > 0) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->depth != 0)
      error(
          "Attaching a sf_count task at a non-top level c->depth=%d "
          "c->count=%d",
          c->depth, c->hydro.count);
#endif
    t_sf_counts = scheduler_addtask(s, task_type_recv, task_subtype_sf_counts,
                                    c->mpi.tag, 0, c, NULL);
  }
  if (t_sf_counts == NULL && with_star_formation_sink &&
      (c->hydro.count > 0 || c->sinks.count > 0)) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->depth != 0)
      error(
          "Attaching a sf_count_sink task at a non-top level c->depth=%d "
          "c->hydro.count=%d c->sink.count=%d",
          c->depth, c->hydro.count, c->sinks.count);
#endif
    t_sf_counts = scheduler_addtask(s, task_type_recv, task_subtype_sf_counts,
                                    c->mpi.tag, 0, c, NULL);
  }

  /* Have we reached a level where there are any stars tasks ? */
  if (t_density == NULL && c->stars.density != NULL) {

#ifdef SWIFT_DEBUG_CHECKS
    /* Make sure this cell has a valid tag. */
    if (c->mpi.tag < 0) error("Trying to receive from untagged cell.");
#endif  // SWIFT_DEBUG_CHECKS

    /* Create the tasks. */
    t_density = scheduler_addtask(s, task_type_recv, task_subtype_spart_density,
                                  c->mpi.tag, 0, c, NULL);

#ifdef EXTRA_STAR_LOOPS_2
    t_prep2 = scheduler_addtask(s, task_type_recv, task_subtype_spart_prep2,
                                c->mpi.tag, 0, c, NULL);
#endif
#ifdef EXTRA_STAR_LOOPS_3
    t_prep3 = scheduler_addtask(s, task_type_recv, task_subtype_spart_prep3,
                                c->mpi.tag, 0, c, NULL);
#endif
#ifdef EXTRA_STAR_LOOPS_4
    t_prep4 = scheduler_addtask(s, task_type_recv, task_subtype_spart_prep4,
                                c->mpi.tag, 0, c, NULL);
#endif
    /* t_sf_counts covers the whole subtree, so gate on its existence. */
    if (t_sf_counts != NULL) {

      /* Receive the stars only once the counts have been received */
      scheduler_addunlock(s, t_sf_counts, c->stars.sorts);
      scheduler_addunlock(s, t_sf_counts, t_density);
#ifdef EXTRA_STAR_LOOPS_2
      scheduler_addunlock(s, t_sf_counts, t_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
      scheduler_addunlock(s, t_sf_counts, t_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
      scheduler_addunlock(s, t_sf_counts, t_prep4);
#endif
    }
  }

  if (t_density != NULL) {
    engine_addlink(e, &c->mpi.recv, t_density);
#ifdef EXTRA_STAR_LOOPS_2
    engine_addlink(e, &c->mpi.recv, t_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
    engine_addlink(e, &c->mpi.recv, t_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
    engine_addlink(e, &c->mpi.recv, t_prep4);
#endif
    if (t_sf_counts != NULL) {
      engine_addlink(e, &c->mpi.recv, t_sf_counts);
    }

#ifdef SWIFT_DEBUG_CHECKS
    if (c->nodeID == e->nodeID) error("Local cell!");
#endif
    if (c->stars.sorts != NULL) {
      scheduler_addunlock(s, t_density, c->stars.sorts);
#ifdef EXTRA_STAR_LOOPS_2
      scheduler_addunlock(s, c->stars.sorts, t_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
      scheduler_addunlock(s, c->stars.sorts, t_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
      scheduler_addunlock(s, c->stars.sorts, t_prep4);
#endif
    }

    /* Receive stars after the density loop */
    for (struct link *l = c->stars.density; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_density);
    }

    /* Track the current receive task to anchor the next interaction loop */
    struct task *last_recv = t_density;

#ifdef EXTRA_STAR_LOOPS_1
    /* Local Prepare1 interacts using data from t_density */
    for (struct link *l = c->stars.prepare1; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_density, l->t);
#ifdef EXTRA_STAR_LOOPS_2
      scheduler_addunlock(s, l->t, t_prep2);
#endif
    }
#endif

#ifdef EXTRA_STAR_LOOPS_2
    /* Local Prepare2 interacts using data from t_prep2 */
    for (struct link *l = c->stars.prepare2; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_prep2);
      scheduler_addunlock(s, last_recv, l->t);
    }
    last_recv = t_prep2;
#endif

#ifdef EXTRA_STAR_LOOPS_3
    /* Local Prepare3 interacts using data from t_prep3 */
    for (struct link *l = c->stars.prepare3; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_prep3);
      scheduler_addunlock(s, last_recv, l->t);
    }
    last_recv = t_prep3;
#endif

#ifdef EXTRA_STAR_LOOPS_4
    /* prepare4 starts ONLY after t_prep3 is received */
    for (struct link *l = c->stars.prepare4; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_prep4);
      scheduler_addunlock(s, last_recv, l->t);
    }
    last_recv = t_prep4;
#endif

    /* Feedback loop starts only after the very last MPI receive is in */
    for (struct link *l = c->stars.feedback; l != NULL; l = l->next) {
      scheduler_addunlock(s, last_recv, l->t);
      scheduler_addunlock(s, l->t, tend);
    }
  }

  /* Recurse? */
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_addtasks_recv_stars(
            e, c->progeny[k], t_density, t_prep2, t_prep3, t_prep4, t_sf_counts,
            tend, with_star_formation, with_star_formation_sink);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add recv tasks for black_holes pairs to a hierarchy of cells.
 *
 * @param e The #engine.
 * @param c The foreign #cell.
 * @param t_rho The density comm. task, if it has already been created.
 * @param t_bh_merger The BH swallow comm. task, if it has already been created.
 * @param t_gas_swallow The gas swallow comm. task, if it has already been
 * created.
 * @param t_feedback The recv_feed #task, if it has already been created.
 * @param tend The top-level time-step communication #task.
 */
void engine_addtasks_recv_black_holes(struct engine *e, struct cell *c,
                                      struct task *t_rho,
                                      struct task *t_bh_merger,
                                      struct task *t_gas_swallow,
                                      struct task *t_feedback,
                                      struct task *const tend) {

#ifdef WITH_MPI
  struct scheduler *s = &e->sched;

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  /* Have we reached a level where there are any black_holes tasks ? */
  if (t_rho == NULL && c->black_holes.density != NULL) {

#ifdef SWIFT_DEBUG_CHECKS
    /* Make sure this cell has a valid tag. */
    if (c->mpi.tag < 0) error("Trying to receive from untagged cell.");
#endif  // SWIFT_DEBUG_CHECKS

    /* Create the tasks. */
    t_rho = scheduler_addtask(s, task_type_recv, task_subtype_bpart_rho,
                              c->mpi.tag, 0, c, NULL);

    t_bh_merger = scheduler_addtask(
        s, task_type_recv, task_subtype_bpart_merger, c->mpi.tag, 0, c, NULL);

    t_gas_swallow = scheduler_addtask(
        s, task_type_recv, task_subtype_part_swallow, c->mpi.tag, 0, c, NULL);

    t_feedback = scheduler_addtask(
        s, task_type_recv, task_subtype_bpart_feedback, c->mpi.tag, 0, c, NULL);
  }

  if (t_rho != NULL) {
    engine_addlink(e, &c->mpi.recv, t_rho);
    engine_addlink(e, &c->mpi.recv, t_bh_merger);
    engine_addlink(e, &c->mpi.recv, t_gas_swallow);
    engine_addlink(e, &c->mpi.recv, t_feedback);

#ifdef SWIFT_DEBUG_CHECKS
    if (c->nodeID == e->nodeID) error("Local cell!");
#endif

    for (struct link *l = c->black_holes.density; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_rho);
    }

    for (struct link *l = c->hydro.force; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_gas_swallow);
    }

    for (struct link *l = c->black_holes.swallow; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_rho, l->t);
      scheduler_addunlock(s, l->t, t_gas_swallow);
      scheduler_addunlock(s, l->t, t_bh_merger);
    }
    for (struct link *l = c->black_holes.do_gas_swallow; l != NULL;
         l = l->next) {
      scheduler_addunlock(s, t_gas_swallow, l->t);
    }
    for (struct link *l = c->black_holes.do_bh_swallow; l != NULL;
         l = l->next) {
      scheduler_addunlock(s, t_bh_merger, l->t);
      scheduler_addunlock(s, l->t, t_feedback);
    }
    for (struct link *l = c->black_holes.feedback; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_feedback, l->t);
      scheduler_addunlock(s, l->t, tend);
    }
  }

  /* Recurse? */
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_addtasks_recv_black_holes(e, c->progeny[k], t_rho, t_bh_merger,
                                         t_gas_swallow, t_feedback, tend);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add recv tasks for black_holes pairs to a hierarchy of cells.
 *
 * @TODO: Update function doc
 *
 * @param e The #engine.
 * @param c The foreign #cell.
 * @param t_rho The density comm. task, if it has already been created.
 * @param t_sink_merge The sink swallow comm. task, if it has already been
 * created.
 * @param t_sink_gas_swallow The sink gas swallow comm. task, if it has already
 * been created.
 * @param t_sink_formation_counts The send_sink_formation_counts, if it has
 * been created.
 * @param tend The top-level time-step communication #task.
 * @param t_sink_xv The recv #task of the sinks before the fixed-aperture sink
 * formation loop, if it has been created.
 */
void engine_addtasks_recv_sinks(struct engine *e, struct cell *c,
                                struct task *t_rho, struct task *t_sink_merger,
                                struct task *t_sink_gas_swallow,
                                struct task *t_sink_formation_counts,
                                struct task *const tend,
                                struct task *t_sink_xv) {

#ifdef WITH_MPI
  struct scheduler *s = &e->sched;

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  if (t_sink_formation_counts == NULL && (c->hydro.count > 0)) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->depth != 0)
      error(
          "Attaching a sink_formation_count task at a non-top level "
          "c->depth=%d "
          "c->sinks.count=%d",
          c->depth, c->sinks.count);
#endif
    t_sink_formation_counts =
        scheduler_addtask(s, task_type_recv, task_subtype_sink_formation_counts,
                          c->mpi.tag, 0, c, NULL);
  }

  /* Have we reached a level where there are any sink tasks ? */
  if (t_rho == NULL && c->sinks.density != NULL) {

#ifdef SWIFT_DEBUG_CHECKS
    /* Make sure this cell has a valid tag. */
    if (c->mpi.tag < 0) error("Trying to receive from untagged cell.");
#endif  // SWIFT_DEBUG_CHECKS

    /* Create the tasks. */
    t_rho = scheduler_addtask(s, task_type_recv, task_subtype_sink_rho,
                              c->mpi.tag, 0, c, NULL);

    t_sink_merger = scheduler_addtask(
        s, task_type_recv, task_subtype_sink_merger, c->mpi.tag, 0, c, NULL);

    t_sink_gas_swallow =
        scheduler_addtask(s, task_type_recv, task_subtype_sink_gas_swallow,
                          c->mpi.tag, 0, c, NULL);

    /* The fixed-aperture sink formation loop reads these sinks. Their count
       and the later whole-sink message must not change them before. */
    if (sink_formation_gas_loop_is_active(e->sink_properties)) {
      t_sink_xv = scheduler_addtask(s, task_type_recv, task_subtype_sink_xv,
                                    c->mpi.tag, 0, c, NULL);
      scheduler_addunlock(s, t_sink_xv, t_rho);
      if (t_sink_formation_counts != NULL)
        scheduler_addunlock(s, t_sink_xv, t_sink_formation_counts);
    }

    /* Only unlock the merger after the having swallowed gas. This ensures we
       are not working concurrently on sinks that swallow and are swallowed */
    scheduler_addunlock(s, t_sink_gas_swallow, t_sink_merger);

    if (c->hydro.count > 0) {
      /* Add dependencies recv_sink_counts --> recv rho, gas swallow, sink
         merger. This ensures the new counts are received before any other
         information. */
      scheduler_addunlock(s, t_sink_formation_counts, t_rho);
      scheduler_addunlock(s, t_sink_formation_counts, t_sink_gas_swallow);
      scheduler_addunlock(s, t_sink_formation_counts, t_sink_merger);
    }
  }

  if (t_rho != NULL) {
    engine_addlink(e, &c->mpi.recv, t_rho);
    engine_addlink(e, &c->mpi.recv, t_sink_merger);
    engine_addlink(e, &c->mpi.recv, t_sink_gas_swallow);
    if (t_sink_xv != NULL) engine_addlink(e, &c->mpi.recv, t_sink_xv);

    if (c->hydro.count > 0) {
      engine_addlink(e, &c->mpi.recv, t_sink_formation_counts);
    }

#ifdef SWIFT_DEBUG_CHECKS
    if (c->nodeID == e->nodeID) error("Local cell!");
#endif

    /* Receive the sinks after the density loop */
    for (struct link *l = c->sinks.density; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_rho);
    }

    /* Only swallow after the gas did the force computations */
    for (struct link *l = c->hydro.force; l != NULL; l = l->next) {
      scheduler_addunlock(s, l->t, t_sink_gas_swallow);
    }

    /* Receive the sinks after the swallow loop */
    for (struct link *l = c->sinks.swallow; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_rho, l->t);
      scheduler_addunlock(s, l->t, t_sink_gas_swallow);
      scheduler_addunlock(s, l->t, t_sink_merger);
    }

    for (struct link *l = c->sinks.do_gas_swallow; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_sink_gas_swallow, l->t);
    }

    for (struct link *l = c->sinks.do_sink_swallow; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_sink_merger, l->t);
      scheduler_addunlock(s, l->t, tend);
    }

    for (struct link *l = c->sinks.formation_sink; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_sink_xv, l->t);
      scheduler_addunlock(s, l->t, t_rho);
      if (t_sink_formation_counts != NULL)
        scheduler_addunlock(s, l->t, t_sink_formation_counts);
    }
  }

  /* Recurse? */
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_addtasks_recv_sinks(e, c->progeny[k], t_rho, t_sink_merger,
                                   t_sink_gas_swallow, t_sink_formation_counts,
                                   tend, t_sink_xv);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Add recv tasks for gravity pairs to a hierarchy of cells.
 *
 * @TODO: Add sink formation and star_formation_sink
 *
 * @param e The #engine.
 * @param c The foreign #cell.
 * @param t_grav_counts The recvh_grav_counts #task, if it has already been
 * created.
 * @param t_grav The recv_gpart #task, if it has already been created.
 * @param t_fof The recv_fof #task, if it has already been created.
 * @param tend The top-level time-step communication #task.
 * @param with_fof Are we running with FOF?
 * @param with_sinks Are we running with sink particles?
 * @param with_star_formation Are we running with star formation?
 * @param with_star_formation_sink Are we running with star formation sink?
 */
void engine_addtasks_recv_gravity(struct engine *e, struct cell *c,
                                  struct task *t_grav_counts,
                                  struct task *t_grav, struct task *t_fof,
                                  struct task *const tend, const int with_fof,
                                  const int with_sinks,
                                  const int with_star_formation,
                                  const int with_star_formation_sink) {

#ifdef WITH_MPI
  struct scheduler *s = &e->sched;
  const int are_particles_forming =
      (with_star_formation && c->hydro.count > 0) ||
      (with_star_formation_sink && (c->hydro.count > 0 || c->sinks.count > 0));
  /* Note: Sink formation does not change the number of gparts. Hence, we do
     not need to create a t_grav_counts task */

  /* Early abort (are we below the level where tasks are)? */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;

  if (t_grav_counts == NULL && are_particles_forming) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->depth != 0)
      error(
          "Attaching a grav_count task at a non-top level c->depth=%d "
          "c->hydro.count=%d, c->sinks.count=%d",
          c->depth, c->hydro.count, c->sinks.count);
#endif
    t_grav_counts = scheduler_addtask(
        s, task_type_recv, task_subtype_grav_counts, c->mpi.tag, 0, c, NULL);
  }

  /* Have we reached a level where there are any gravity tasks ? */
  if (t_grav == NULL && c->grav.grav != NULL) {

#ifdef SWIFT_DEBUG_CHECKS
    /* Make sure this cell has a valid tag. */
    if (c->mpi.tag < 0)
      error("Trying to receive from untagged cell. (c: %s/%s)",
            cellID_names[c->type], subcellID_names[c->subtype]);

#endif  // SWIFT_DEBUG_CHECKS

    /* Create the tasks. */
    t_grav = scheduler_addtask(s, task_type_recv, task_subtype_gpart,
                               c->mpi.tag, 0, c, NULL);

    /* Counts arrive and get unpacked before the data: the data recv is
     * posted using the count this delivers, from the same pre-SF snapshot
     * the sender packed the data from. */
    if (t_grav_counts != NULL) scheduler_addunlock(s, t_grav_counts, t_grav);

    if (with_fof)
      t_fof = scheduler_addtask(s, task_type_recv, task_subtype_fof, c->mpi.tag,
                                0, c, NULL);
  }

  /* If we have tasks, link them. */
  if (t_grav != NULL) {
    engine_addlink(e, &c->mpi.recv, t_grav);
    if (with_fof) engine_addlink(e, &c->mpi.recv, t_fof);

    /* t_grav_counts, once created, covers this whole subtree, not just
     * cells with a local count, so gate on its existence, not the count. */
    if (t_grav_counts != NULL) {
      engine_addlink(e, &c->mpi.recv, t_grav_counts);
    }

    for (struct link *l = c->grav.grav; l != NULL; l = l->next) {
      scheduler_addunlock(s, t_grav, l->t);
      scheduler_addunlock(s, l->t, tend);
    }
  }

  /* Recurse? */
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_addtasks_recv_gravity(
            e, c->progeny[k], t_grav_counts, t_grav, t_fof, tend, with_fof,
            with_sinks, with_star_formation, with_star_formation_sink);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Generate the hydro hierarchical tasks for a hierarchy of cells -
 * i.e. all the O(Npart) tasks -- timestep version
 *
 * Tasks are only created here. The dependencies will be added later on.
 *
 * Note that there is no need to recurse below the super-cell. Note also
 * that we only add tasks if the relevant particles are present in the cell.
 *
 * @param e The #engine.
 * @param c The #cell.
 */
void engine_make_hierarchical_tasks_common(struct engine *e, struct cell *c) {

  struct scheduler *s = &e->sched;
  const int with_sinks = (e->policy & engine_policy_sinks);
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_star_formation = (e->policy & engine_policy_star_formation);
  const int with_star_formation_sink = with_sinks && with_stars;
  const int with_timestep_limiter =
      (e->policy & engine_policy_timestep_limiter);
  const int with_timestep_sync = (e->policy & engine_policy_timestep_sync);
  const int with_rt = (e->policy & engine_policy_rt);
  /* Is the fixed-aperture gas-gas sink-formation preparation loop active?
     When it is, sink_formation is unlocked via prep_ghost_out instead (see
     engine_make_hierarchical_tasks_hydro), not directly from kick2. */
  const int with_sink_formation_gas =
      with_sinks && sink_formation_gas_loop_is_active(e->sink_properties);
#ifdef WITH_CSDS
  const int with_csds = e->policy & engine_policy_csds;
#endif

  /* Are we at the top-level? */
  if (c->top == c && c->nodeID == e->nodeID) {

    if (c->hydro.count > 0 || c->grav.count > 0 || c->stars.count > 0 ||
        c->black_holes.count > 0 || c->sinks.count > 0) {
      c->timestep_collect = scheduler_addtask(s, task_type_collect,
                                              task_subtype_none, 0, 0, c, NULL);
    }

    if (with_star_formation && c->hydro.count > 0) {
      c->hydro.star_formation = scheduler_addtask(
          s, task_type_star_formation, task_subtype_none, 0, 0, c, NULL);
    }

    if (with_star_formation_sink &&
        (c->hydro.count > 0 || c->sinks.count > 0)) {
      c->sinks.star_formation_sink = scheduler_addtask(
          s, task_type_star_formation_sink, task_subtype_none, 0, 0, c, NULL);
    }

    if (with_sinks) {
      /* sinks.sink_formation plays the role of a ghost => always created when
       * playing with sinks*/
      c->sinks.sink_formation = scheduler_addtask(
          s, task_type_sink_formation, task_subtype_none, 0, 0, c, NULL);
    }

    if (with_rt) {
      c->rt.rt_collect_times = scheduler_addtask(
          s, task_type_rt_collect_times, task_subtype_none, 0, 0, c, NULL);
    }
  }

  /* Are we in a super-cell ? */
  if (c->super == c) {

    /* Local tasks only... */
    if (c->nodeID == e->nodeID) {

      /* Add the two half kicks */
      c->kick1 = scheduler_addtask(s, task_type_kick1, task_subtype_none, 0, 0,
                                   c, NULL);

      c->kick2 = scheduler_addtask(s, task_type_kick2, task_subtype_none, 0, 0,
                                   c, NULL);

      /* Weighting task for neutrinos after the last kick */
      if (e->neutrino_properties->use_delta_f) {
        c->grav.neutrino_weight = scheduler_addtask(
            s, task_type_neutrino_weight, task_subtype_none, 0, 0, c, NULL);
        scheduler_addunlock(s, c->kick1, c->grav.neutrino_weight);
      }

#if defined(WITH_CSDS)
      struct task *kick2_or_csds;
      if (with_csds) {
        /* Add the hydro csds task. */
        c->csds = scheduler_addtask(s, task_type_csds, task_subtype_none, 0, 0,
                                    c, NULL);

        /* Add the kick2 dependency */
        scheduler_addunlock(s, c->kick2, c->csds);

        /* Create a variable in order to avoid to many ifdef */
        kick2_or_csds = c->csds;
      } else {
        kick2_or_csds = c->kick2;
      }
#else
      struct task *kick2_or_csds = c->kick2;
#endif

      /* Add the time-step calculation task and its dependency */
      c->timestep = scheduler_addtask(s, task_type_timestep, task_subtype_none,
                                      0, 0, c, NULL);

      scheduler_addunlock(s, kick2_or_csds, c->timestep);
      scheduler_addunlock(s, c->timestep, c->kick1);
      scheduler_addunlock(s, c->timestep, c->top->timestep_collect);

      /* Subgrid tasks: star formation */
      if (with_star_formation && c->hydro.count > 0) {
        scheduler_addunlock(s, kick2_or_csds, c->top->hydro.star_formation);
        scheduler_addunlock(s, c->top->hydro.star_formation, c->timestep);
      }

      /* Subgrid tasks: star formation from sinks */
      if (with_star_formation_sink &&
          (c->hydro.count > 0 || c->sinks.count > 0)) {
        scheduler_addunlock(s, kick2_or_csds,
                            c->top->sinks.star_formation_sink);
        scheduler_addunlock(s, c->top->sinks.star_formation_sink, c->timestep);
      }

      /* Subgrid tasks: sinks formation. When the fixed-aperture gas-gas
         preparation loop is active, sink_formation is unlocked via
         prep_ghost_out instead (see engine_make_hierarchical_tasks_hydro). */
      if (with_sinks && !with_sink_formation_gas) {
        scheduler_addunlock(s, c->kick2, c->top->sinks.sink_formation);
      }

      /* Time-step limiter */
      if (with_timestep_limiter) {

        c->timestep_limiter = scheduler_addtask(
            s, task_type_timestep_limiter, task_subtype_none, 0, 0, c, NULL);

        scheduler_addunlock(s, c->timestep, c->timestep_limiter);
        scheduler_addunlock(s, c->timestep_limiter, c->kick1);
        scheduler_addunlock(s, c->timestep_limiter, c->top->timestep_collect);
      }

      /* Time-step synchronization */
      if (with_timestep_sync) {

        c->timestep_sync = scheduler_addtask(s, task_type_timestep_sync,
                                             task_subtype_none, 0, 0, c, NULL);

        scheduler_addunlock(s, c->timestep, c->timestep_sync);
        scheduler_addunlock(s, c->timestep_sync, c->kick1);
        scheduler_addunlock(s, c->timestep_sync, c->top->timestep_collect);
      }

      if (with_timestep_limiter && with_timestep_sync) {
        scheduler_addunlock(s, c->timestep_limiter, c->timestep_sync);
      }
    }
  } else { /* We are above the super-cell so need to go deeper */

    /* Recurse. */
    if (c->split)
      for (int k = 0; k < 8; k++)
        if (c->progeny[k] != NULL)
          engine_make_hierarchical_tasks_common(e, c->progeny[k]);
  }
}

/**
 * @brief Generate the hydro hierarchical tasks for a hierarchy of cells -
 * i.e. all the O(Npart) tasks -- gravity version
 *
 * Tasks are only created here. The dependencies will be added later on.
 *
 * Note that there is no need to recurse below the super-cell. Note also
 * that we only add tasks if the relevant particles are present in the cell.
 *
 * @param e The #engine.
 * @param c The #cell.
 */
void engine_make_hierarchical_tasks_gravity(struct engine *e, struct cell *c) {

  struct scheduler *s = &e->sched;
  const int is_self_gravity = (e->policy & engine_policy_self_gravity);
  const int stars_only_gravity =
      (e->policy & engine_policy_stars) && !(e->policy & engine_policy_hydro);
  const int above_grav_depth =
      cell_is_above_diff_grav_depth(c) || c->grav.tasks_below_diff_grav_depth;

  /* Are we in a super-cell ? */
  if (c->grav.super == c) {

    /* Local tasks only... */
    if (c->nodeID == e->nodeID) {

      if (stars_only_gravity) {

        /* In the special case where we have stars that just act under gravity
         * we must create their drift task here and not just copy over the hydro
         * behaviour. */
        c->stars.drift = scheduler_addtask(s, task_type_drift_spart,
                                           task_subtype_none, 0, 0, c, NULL);

        scheduler_addunlock(s, c->stars.drift, c->super->kick2);
      }

      c->grav.drift = scheduler_addtask(s, task_type_drift_gpart,
                                        task_subtype_none, 0, 0, c, NULL);

      c->grav.end_force = scheduler_addtask(s, task_type_end_grav_force,
                                            task_subtype_none, 0, 0, c, NULL);

      scheduler_addunlock(s, c->grav.end_force, c->super->kick2);

      if (is_self_gravity) {

        /* Initialisation of the multipoles */
        c->grav.init = scheduler_addtask(s, task_type_init_grav,
                                         task_subtype_none, 0, 0, c, NULL);

        /* Gravity non-neighbouring pm calculations */
        c->grav.long_range = scheduler_addtask(
            s, task_type_grav_long_range, task_subtype_none, 0, 0, c, NULL);

        /* Gravity recursive down-pass */
        c->grav.down = scheduler_addtask(s, task_type_grav_down,
                                         task_subtype_none, 0, 0, c, NULL);

        /* Implicit tasks for the up and down passes */
        c->grav.drift_out = scheduler_addtask(s, task_type_drift_gpart_out,
                                              task_subtype_none, 0, 1, c, NULL);
        c->grav.init_out = scheduler_addtask(s, task_type_init_grav_out,
                                             task_subtype_none, 0, 1, c, NULL);
        c->grav.down_in = scheduler_addtask(s, task_type_grav_down_in,
                                            task_subtype_none, 0, 1, c, NULL);

        /* Long-range gravity forces (not the mesh ones!) */
        scheduler_addunlock(s, c->grav.init, c->grav.long_range);
        scheduler_addunlock(s, c->grav.long_range, c->grav.down);
        scheduler_addunlock(s, c->grav.down, c->grav.super->grav.end_force);

        /* With adaptive softening, force the hydro density to complete first */
        if (gravity_after_hydro_density && c->hydro.super == c) {
          scheduler_addunlock(s, c->hydro.ghost_out, c->grav.init_out);
        }

        /* Link in the implicit tasks */
        scheduler_addunlock(s, c->grav.init, c->grav.init_out);
        scheduler_addunlock(s, c->grav.drift, c->grav.drift_out);
        scheduler_addunlock(s, c->grav.down_in, c->grav.down);

        /* In zoom land we need to link the void super down task to the zoom
         * level down_in to ensure the void down pass happens first. */
        if (c->void_super != NULL) {

          /* zoom.init_out -> void.init_out */
          /* Avoids void level MM tasks interacting zoom top level multipoles
           * which have not yet been initialised. Note that only top level
           * zoom cells have a void_parent, so go via the top level cell in
           * case the super level is below it. */
          scheduler_addunlock(s, c->grav.init_out,
                              c->top->void_parent->grav.init_out);

          /* void.down -> zoom.down_in */
          scheduler_addunlock(s, c->void_super->grav.down, c->grav.down_in);
        }
      }
    }
  }

  /* We are below the super-cell but not below the maximal splitting depth */
  else if ((c->grav.super != NULL) && above_grav_depth) {

    /* Local tasks only... */
    if (c->nodeID == e->nodeID) {

      if (is_self_gravity) {

        c->grav.drift_out = scheduler_addtask(s, task_type_drift_gpart_out,
                                              task_subtype_none, 0, 1, c, NULL);

        c->grav.init_out = scheduler_addtask(s, task_type_init_grav_out,
                                             task_subtype_none, 0, 1, c, NULL);

        c->grav.down_in = scheduler_addtask(s, task_type_grav_down_in,
                                            task_subtype_none, 0, 1, c, NULL);

        scheduler_addunlock(s, c->parent->grav.init_out, c->grav.init_out);
        scheduler_addunlock(s, c->parent->grav.drift_out, c->grav.drift_out);
        scheduler_addunlock(s, c->grav.down_in, c->parent->grav.down_in);
      }
    }
  }

  /* Recurse but not below the maximal splitting depth */
  if (c->split && above_grav_depth) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        engine_make_hierarchical_tasks_gravity(e, c->progeny[k]);
      }
    }
  }
}

/**
 * @brief Recursively add non-implicit ghost tasks to a cell hierarchy.
 */
void engine_add_ghosts(struct engine *e, struct cell *c, struct task *ghost_in,
                       struct task *ghost_out) {

  /* Abort as there are no hydro particles here? */
  if (c->hydro.count_total == 0) return;

  /* If we have reached the leaf OR have to few particles to play with*/
  if (!c->split || c->hydro.count_total < engine_max_parts_per_ghost) {

    /* Add the ghost task and its dependencies */
    struct scheduler *s = &e->sched;
    for (int i = 0; i < HYDRO_GHOST_NTASK; i++) {

      c->hydro.ghost[i] = scheduler_addtask(
          s, task_type_ghost, task_subtype_none, /*flags=*/i, 0, c, NULL);
      scheduler_addunlock(s, ghost_in, c->hydro.ghost[i]);
      scheduler_addunlock(s, c->hydro.ghost[i], ghost_out);
    }

  } else {
    /* Keep recursing */
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_add_ghosts(e, c->progeny[k], ghost_in, ghost_out);
  }
}

/**
 * @brief Recursively add non-implicit star ghost tasks to a cell hierarchy.
 */
void engine_add_star_ghosts(struct engine *e, struct cell *c,
                            struct task *ghost_in, struct task *ghost_out) {

  const int with_star_formation_sink =
      (e->policy & engine_policy_sinks) && (e->policy & engine_policy_stars);

  /* Abort unless there are hydro/star particles, or sinks that may spawn stars
   * later. */
  if (c->stars.count_total + c->hydro.count_total == 0 &&
      !(with_star_formation_sink && c->sinks.count > 0))
    return;

  /* If we have reached the leaf OR have to few particles to play with*/
  if (!c->split || c->stars.count_total < engine_max_sparts_per_ghost) {

    /* Add the ghost task and its dependencies */
    struct scheduler *s = &e->sched;
    for (int i = 0; i < STARS_GHOST_NTASK; i++) {

      c->stars.density_ghost[i] = scheduler_addtask(
          s, task_type_stars_ghost, task_subtype_none, /*flags=*/i, 0, c, NULL);
      scheduler_addunlock(s, ghost_in, c->stars.density_ghost[i]);
      scheduler_addunlock(s, c->stars.density_ghost[i], ghost_out);
    }

  } else {
    /* Keep recursing */
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_add_star_ghosts(e, c->progeny[k], ghost_in, ghost_out);
  }
}

/**
 * @brief Recursively add non-implicit cooling tasks to a cell hierarchy.
 */
void engine_add_cooling(struct engine *e, struct cell *c,
                        struct task *cooling_in, struct task *cooling_out) {

  /* Abort as there are no hydro particles here? */
  if (c->hydro.count_total == 0) return;

  /* If we have reached the leaf OR have to few particles to play with*/
  if (!c->split || c->hydro.count_total < engine_max_parts_per_cooling) {

    /* Add the cooling task and its dependencies */
    struct scheduler *s = &e->sched;
    for (int i = 0; i < HYDRO_COOLING_NTASK; i++) {
      c->hydro.cooling[i] = scheduler_addtask(s, task_type_cooling,
                                              task_subtype_none, i, 0, c, NULL);
      scheduler_addunlock(s, cooling_in, c->hydro.cooling[i]);
      scheduler_addunlock(s, c->hydro.cooling[i], cooling_out);
    }

  } else {
    /* Keep recursing */
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_add_cooling(e, c->progeny[k], cooling_in, cooling_out);
  }
}

/**
 * @brief Generate the hydro hierarchical tasks for a hierarchy of cells -
 * i.e. all the O(Npart) tasks -- hydro version
 *
 * Tasks are only created here. The dependencies will be added later on.
 *
 * Note that there is no need to recurse below the super-cell. Note also
 * that we only add tasks if the relevant particles are present in the cell.
 *
 * @param e The #engine.
 * @param c The #cell.
 * @param star_resort_cell Pointer to the cell where the star_resort task has
 * been created. NULL above that level or if not running with star formation.
 */
void engine_make_hierarchical_tasks_hydro(struct engine *e, struct cell *c,
                                          struct cell *star_resort_cell) {

  struct scheduler *s = &e->sched;
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_sinks = (e->policy & engine_policy_sinks);
  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_cooling = (e->policy & engine_policy_cooling);
  const int with_star_formation = (e->policy & engine_policy_star_formation);
  const int with_star_formation_sink = (with_sinks && with_stars);
  /* Is the fixed-aperture gas-gas sink-formation preparation loop active? */
  const int with_sink_formation_gas =
      with_sinks && sink_formation_gas_loop_is_active(e->sink_properties);
  const int with_black_holes = (e->policy & engine_policy_black_holes);
  const int with_rt = (e->policy & engine_policy_rt);
#ifdef WITH_CSDS
  const int with_csds = (e->policy & engine_policy_csds);
#endif

  /* Are we are the level where we create the stars' resort tasks?
   * If the tree is shallow, we need to do this at the super-level if the
   * super-level is above the level we want */
  if ((c->nodeID == e->nodeID) && (star_resort_cell == NULL) &&
      (c->depth == engine_star_resort_task_depth || c->hydro.super == c)) {

    /* If star formation from gas or sinks has happened, we need to resort */
    if (with_feedback && ((c->hydro.count > 0 && with_star_formation) ||
                          ((c->hydro.count > 0 || c->sinks.count > 0) &&
                           with_star_formation_sink))) {

      /* Record this is the level where we re-sort */
      star_resort_cell = c;

      c->hydro.stars_resort = scheduler_addtask(
          s, task_type_stars_resort, task_subtype_none, 0, 0, c, NULL);

      /* Now add the relevant unlocks */
      /* If we can make stars, we should wait until SF is done before resorting
       */
      if (with_star_formation && c->hydro.count > 0) {
        scheduler_addunlock(s, c->top->hydro.star_formation,
                            c->hydro.stars_resort);
      }
      /* If we can make sinks or spawn from existing ones, we should wait until
      SF is done before resorting */
      if (with_star_formation_sink &&
          (c->hydro.count > 0 || c->sinks.count > 0)) {
        scheduler_addunlock(s, c->top->sinks.star_formation_sink,
                            c->hydro.stars_resort);
      }
    }
  }

  /* Are we in a super-cell ? */
  if (c->hydro.super == c) {

    /* Add the sort task. */
    c->hydro.sorts =
        scheduler_addtask(s, task_type_sort, task_subtype_none, 0, 0, c, NULL);

    if (with_feedback) {
      c->stars.sorts = scheduler_addtask(s, task_type_stars_sort,
                                         task_subtype_none, 0, 0, c, NULL);
    }

    if (with_sinks) {
      c->sinks.sink_ghost1 =
          scheduler_addtask(s, task_type_sink_ghost1, task_subtype_none, 0,
                            /* implicit =*/1, c, NULL);
    }

    if (with_black_holes) {
      c->black_holes.swallow_ghost_1 =
          scheduler_addtask(s, task_type_bh_swallow_ghost1, task_subtype_none,
                            0, /* implicit =*/1, c, NULL);
    }

    /* Local tasks only... */
    if (c->nodeID == e->nodeID) {

      /* Add the drift task. */
      c->hydro.drift = scheduler_addtask(s, task_type_drift_part,
                                         task_subtype_none, 0, 0, c, NULL);

      /* Add the task finishing the force calculation */
      c->hydro.end_force = scheduler_addtask(s, task_type_end_hydro_force,
                                             task_subtype_none, 0, 0, c, NULL);

      /* Generate the ghost tasks. */
      c->hydro.ghost_in =
          scheduler_addtask(s, task_type_ghost_in, task_subtype_none, 0,
                            /* implicit = */ 1, c, NULL);
      c->hydro.ghost_out =
          scheduler_addtask(s, task_type_ghost_out, task_subtype_none, 0,
                            /* implicit = */ 1, c, NULL);
      engine_add_ghosts(e, c, c->hydro.ghost_in, c->hydro.ghost_out);

      /* Generate the extra ghost task. */
#ifdef EXTRA_HYDRO_LOOP
      c->hydro.extra_ghost = scheduler_addtask(
          s, task_type_extra_ghost, task_subtype_none, 0, 0, c, NULL);

      /* The chemistry flux ghost finalises the per-particle state of the
         prep loop before the force loop. */
      if (chemistry_need_flux_prep_loop(e->chemistry))
        c->hydro.chemistry_flux_ghost =
            scheduler_addtask(s, task_type_chemistry_flux_ghost,
                              task_subtype_none, 0, 0, c, NULL);
#endif

      /* Stars */
      if (with_stars) {
        c->stars.drift = scheduler_addtask(s, task_type_drift_spart,
                                           task_subtype_none, 0, 0, c, NULL);
        scheduler_addunlock(s, c->stars.drift, c->super->kick2);

        if (with_star_formation && c->top->hydro.count > 0)
          scheduler_addunlock(s, c->stars.drift, c->top->hydro.star_formation);
      }

      /* Sinks */
      if (with_sinks) {
        c->sinks.drift = scheduler_addtask(s, task_type_drift_sink,
                                           task_subtype_none, 0, 0, c, NULL);
        scheduler_addunlock(s, c->sinks.drift, c->super->kick2);

        c->sinks.sink_in =
            scheduler_addtask(s, task_type_sink_in, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        c->sinks.density_ghost = scheduler_addtask(
            s, task_type_sink_density_ghost, task_subtype_none, 0, 0, c, NULL);

        c->sinks.sink_ghost1 =
            scheduler_addtask(s, task_type_sink_ghost1, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        c->sinks.sink_ghost2 =
            scheduler_addtask(s, task_type_sink_ghost2, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        c->sinks.sink_out =
            scheduler_addtask(s, task_type_sink_out, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        if (with_sink_formation_gas) {
          c->sinks.prep_ghost_in = scheduler_addtask(
              s, task_type_sink_prep_ghost_in, task_subtype_none, 0,
              /* implicit = */ 1, c, NULL);
          c->sinks.prep_ghost_out = scheduler_addtask(
              s, task_type_sink_prep_ghost_out, task_subtype_none, 0,
              /* implicit = */ 1, c, NULL);

          /* The gas-vs-existing-sink overlap loop gets its own dedicated
             barrier pair rather than sharing prep_ghost_in/out: it is a
             structurally different (mixed-type) search, so its window is
             bracketed independently instead of relying on it being safe to
             interleave with the gas-gas loop's tasks. */
          c->sinks.prep_ghost_in_sink = scheduler_addtask(
              s, task_type_sink_prep_ghost_in_sink, task_subtype_none, 0,
              /* implicit = */ 1, c, NULL);
          c->sinks.prep_ghost_out_sink = scheduler_addtask(
              s, task_type_sink_prep_ghost_out_sink, task_subtype_none, 0,
              /* implicit = */ 1, c, NULL);
        }

        /* Link to the main tasks. When the fixed-aperture gas-gas loop is
           active, kick2 unlocks prep_ghost_in and prep_ghost_in_sink. The two
           loops run in separate windows. sink_formation waits for both
           prep_ghost_out and prep_ghost_out_sink. Otherwise, we keep the
           direct kick2 -> sink_in edge.
           Note: there is no edge from prep_ghost_in_sink to
           prep_ghost_out_sink. If a super cell has no active gas-sink task,
           prep_ghost_out_sink can run early. Then only prep_ghost_out keeps
           sink_formation after kick2. */
        if (with_sink_formation_gas) {
          scheduler_addunlock(s, c->super->kick2, c->sinks.prep_ghost_in);
          scheduler_addunlock(s, c->super->kick2, c->sinks.prep_ghost_in_sink);
          scheduler_addunlock(s, c->sinks.prep_ghost_out,
                              c->top->sinks.sink_formation);
          scheduler_addunlock(s, c->sinks.prep_ghost_out_sink,
                              c->top->sinks.sink_formation);
        } else {
          scheduler_addunlock(s, c->super->kick2, c->sinks.sink_in);
        }
        scheduler_addunlock(s, c->sinks.sink_out, c->super->timestep);
        scheduler_addunlock(s, c->top->sinks.sink_formation, c->sinks.sink_in);

        if (with_stars &&
            (c->top->hydro.count > 0 || c->top->sinks.count > 0)) {
          scheduler_addunlock(s, c->hydro.super->sinks.sink_out,
                              c->top->sinks.star_formation_sink);
        }
      }

      /* Black holes */
      if (with_black_holes) {
        c->black_holes.drift = scheduler_addtask(
            s, task_type_drift_bpart, task_subtype_none, 0, 0, c, NULL);
        scheduler_addunlock(s, c->black_holes.drift, c->super->kick2);
      }

      /* Subgrid tasks: cooling */
      if (with_cooling) {

        c->hydro.cooling_in =
            scheduler_addtask(s, task_type_cooling_in, task_subtype_none, 0,
                              /*implicit=*/1, c, NULL);
        c->hydro.cooling_out =
            scheduler_addtask(s, task_type_cooling_out, task_subtype_none, 0,
                              /*implicit=*/1, c, NULL);

        engine_add_cooling(e, c, c->hydro.cooling_in, c->hydro.cooling_out);

        scheduler_addunlock(s, c->hydro.end_force, c->hydro.cooling_in);
        scheduler_addunlock(s, c->hydro.cooling_out, c->super->kick2);

      } else {
        scheduler_addunlock(s, c->hydro.end_force, c->super->kick2);
      }

      /* Subgrid tasks: feedback */
      if (with_feedback) {

        c->stars.stars_in =
            scheduler_addtask(s, task_type_stars_in, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        c->stars.stars_out =
            scheduler_addtask(s, task_type_stars_out, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        /* Generate the ghost tasks. */
        c->stars.ghost_in =
            scheduler_addtask(s, task_type_stars_ghost_in, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);
        c->stars.ghost_out = scheduler_addtask(s, task_type_stars_ghost_out,
                                               task_subtype_none, 0,
                                               /* implicit = */ 1, c, NULL);
        engine_add_star_ghosts(e, c, c->stars.ghost_in, c->stars.ghost_out);

#ifdef EXTRA_STAR_LOOPS_1
        c->stars.prep1_ghost =
            scheduler_addtask(s, task_type_stars_prep_ghost1, task_subtype_none,
                              0, /* implicit = */ 1, c, NULL);

        c->hydro.prep1_ghost =
            scheduler_addtask(s, task_type_hydro_prep_ghost1, task_subtype_none,
                              0, /* implicit = */ 1, c, NULL);

#endif
#ifdef EXTRA_STAR_LOOPS_2
        c->stars.prep2_ghost =
            scheduler_addtask(s, task_type_stars_prep_ghost2, task_subtype_none,
                              0, /* implicit = */ 1, c, NULL);
#endif
#ifdef EXTRA_STAR_LOOPS_3
        c->stars.prep3_ghost =
            scheduler_addtask(s, task_type_stars_prep_ghost3, task_subtype_none,
                              0, /* implicit = */ 1, c, NULL);
#endif
#ifdef EXTRA_STAR_LOOPS_4
        c->stars.prep4_ghost =
            scheduler_addtask(s, task_type_stars_prep_ghost4, task_subtype_none,
                              0, /* implicit = */ 1, c, NULL);
#endif

        c->stars.feedback_ghost = scheduler_addtask(
            s, task_type_stars_feedback_ghost, task_subtype_none, 0,
            /* implicit = */ 1, c, NULL);

        scheduler_addunlock(s, c->stars.feedback_ghost, c->stars.stars_out);

#ifdef WITH_CSDS
        if (with_csds) {
          scheduler_addunlock(s, c->super->csds, c->stars.stars_in);
        } else {
          scheduler_addunlock(s, c->super->kick2, c->stars.stars_in);
        }
#else
        scheduler_addunlock(s, c->super->kick2, c->stars.stars_in);
#endif
        scheduler_addunlock(s, c->stars.stars_out, c->super->timestep);

        /* Star formation*/
        if (with_feedback && ((c->hydro.count > 0 && with_star_formation) ||
                              ((c->hydro.count > 0 || c->sinks.count > 0) &&
                               with_star_formation_sink))) {
          scheduler_addunlock(s, star_resort_cell->hydro.stars_resort,
                              c->stars.stars_in);
        }

        /* This cell has no local gas/sinks, so it was skipped by the resort
         * gate above. cell_add_spart/cell_add_gpart still shift the whole
         * top-level array when a sibling cell spawns a particle, so this
         * cell's stars pipeline needs a direct dependency on star formation
         * to avoid running concurrently with that shift. Gated on the
         * top-level tasks rather than the resort task to avoid a cycle. */
        else if (with_feedback) {
#ifdef SWIFT_DEBUG_CHECKS
          /* Report cells matching the condition above that also carry
           * stars, to check whether this path is ever exercised. */
          if (c->stars.count > 0) {
            message(
                "VULNERABLE CELL: id=%lld top_id=%lld depth=%d "
                "hydro.count=%d sinks.count=%d stars.count=%d "
                "top->hydro.count=%d top->sinks.count=%d",
                c->cellID, c->top->cellID, c->depth, c->hydro.count,
                c->sinks.count, c->stars.count, c->top->hydro.count,
                c->top->sinks.count);
          }
#endif
          /* Disabled: not yet observed to fire; needs validating at scale
           * before it can unlock unconditionally. */
          if (0 && with_star_formation && c->top->hydro.count > 0) {
            scheduler_addunlock(s, c->top->hydro.star_formation,
                                c->stars.stars_in);
          }
          if (0 && with_star_formation_sink &&
              (c->top->hydro.count > 0 || c->top->sinks.count > 0)) {
            scheduler_addunlock(s, c->top->sinks.star_formation_sink,
                                c->stars.stars_in);
          }
        }
      }

      /* Radiative Transfer */
      if (with_rt) {
        /* RT ghost in task */
        c->rt.rt_in =
            scheduler_addtask(s, task_type_rt_in, task_subtype_none, 0,
                              /* implicit= */ 1, c, NULL);
        scheduler_addunlock(s, c->super->kick2, c->rt.rt_in);
        /* Star formation */
        if (c->top->hydro.count > 0 && with_star_formation)
          scheduler_addunlock(s, c->top->hydro.star_formation, c->rt.rt_in);
        /* Star formation from sinks */
        if (with_star_formation_sink &&
            (c->top->hydro.count > 0 || c->top->sinks.count > 0))
          scheduler_addunlock(s, c->top->sinks.star_formation_sink,
                              c->rt.rt_in);
        if (with_feedback)
          scheduler_addunlock(s, c->stars.stars_out, c->rt.rt_in);
        /* TODO: check/add dependencies from Loic's new sink SF tasks */

        /* RT ghost out task */
        c->rt.rt_out =
            scheduler_addtask(s, task_type_rt_out, task_subtype_none, 0,
                              /* implicit= */ 1, c, NULL);
        scheduler_addunlock(s, c->rt.rt_out, c->super->timestep);

        /* In cases where nothing but RT is active, don't allow the timestep
         * collect to run before we've finished */
        scheduler_addunlock(s, c->rt.rt_out, c->top->timestep_collect);

        /* non-implicit ghost 1 */
        c->rt.rt_ghost1 = scheduler_addtask(s, task_type_rt_ghost1,
                                            task_subtype_none, 0, 0, c, NULL);
        scheduler_addunlock(s, c->rt.rt_in, c->rt.rt_ghost1);

        /* non-implicit ghost 2 */
        c->rt.rt_ghost2 = scheduler_addtask(s, task_type_rt_ghost2,
                                            task_subtype_none, 0, 0, c, NULL);

        /* implicit transport out */
        c->rt.rt_transport_out =
            scheduler_addtask(s, task_type_rt_transport_out, task_subtype_none,
                              0, /*implicit= */ 1, c, NULL);

        /* thermochemistry */
        c->rt.rt_tchem = scheduler_addtask(s, task_type_rt_tchem,
                                           task_subtype_none, 0, 0, c, NULL);

        /* Advance cell time for subcycling */
        /* We need to make sure that rt_advance_cell_time is at the same level
         * as the timestep task, not below. Otherwise, the updated cell times
         * won't propagate up the hierarchy enough, and the cell_is_rt_active
         * will return bogus results. Note that c->super is not necessarily
         * c->hydro.super in general. */
        /* Create the task only once ! */
        if (c->super->rt.rt_advance_cell_time == NULL) {
          c->super->rt.rt_advance_cell_time =
              scheduler_addtask(s, task_type_rt_advance_cell_time,
                                task_subtype_none, 0, 0, c->super, NULL);
          /* Don't run the rt_collect_times before the rt_advance_cell_time */
          scheduler_addunlock(s, c->super->rt.rt_advance_cell_time,
                              c->top->rt.rt_collect_times);
        }

        scheduler_addunlock(s, c->rt.rt_transport_out, c->rt.rt_tchem);
        scheduler_addunlock(s, c->rt.rt_tchem,
                            c->super->rt.rt_advance_cell_time);
        scheduler_addunlock(s, c->super->rt.rt_advance_cell_time, c->rt.rt_out);
      }

      /* Subgrid tasks: black hole feedback */
      if (with_black_holes) {

        c->black_holes.black_holes_in =
            scheduler_addtask(s, task_type_bh_in, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        c->black_holes.black_holes_out =
            scheduler_addtask(s, task_type_bh_out, task_subtype_none, 0,
                              /* implicit = */ 1, c, NULL);

        c->black_holes.density_ghost = scheduler_addtask(
            s, task_type_bh_density_ghost, task_subtype_none, 0, 0, c, NULL);

        c->black_holes.swallow_ghost_2 =
            scheduler_addtask(s, task_type_bh_swallow_ghost2, task_subtype_none,
                              0, /* implicit =*/1, c, NULL);

        c->black_holes.swallow_ghost_3 = scheduler_addtask(
            s, task_type_bh_swallow_ghost3, task_subtype_none, 0, 0, c, NULL);

#ifdef WITH_CSDS
        if (with_csds) {
          scheduler_addunlock(s, c->super->csds, c->black_holes.black_holes_in);
        } else {
          scheduler_addunlock(s, c->super->kick2,
                              c->black_holes.black_holes_in);
        }
#else
        scheduler_addunlock(s, c->super->kick2, c->black_holes.black_holes_in);
#endif
        scheduler_addunlock(s, c->black_holes.black_holes_out,
                            c->super->timestep);
      }

      if (with_black_holes && with_feedback) {

        /* Make sure we don't start swallowing gas particles before the stars
           have converged on their smoothing lengths. */
        scheduler_addunlock(s, c->stars.ghost_out,
                            c->black_holes.swallow_ghost_1);
      }
    }
  } else { /* We are above the super-cell so need to go deeper */

    /* Recurse. */
    if (c->split)
      for (int k = 0; k < 8; k++)
        if (c->progeny[k] != NULL)
          engine_make_hierarchical_tasks_hydro(e, c->progeny[k],
                                               star_resort_cell);
  }
}

/**
 * @brief Generate the subgrid radiation hierarchical tasks for a hierarchy of
 * cells - i.e. all the O(Npart) tasks -- subgrid radiation version
 *
 * Tasks are only created here. The dependencies will be added later on.
 *
 * Note that there is no need to recurse below the super-cell. Note also
 * that we only add tasks if the relevant particles are present in the cell.
 *
 * @param e The #engine.
 * @param c The #cell.
 */
void engine_make_hierarchical_tasks_radiation_subgrid(struct engine *e,
                                                      struct cell *c) {
#ifdef IONIZATION_FEEDBACK_LOOP
  struct scheduler *s = &e->sched;

  /* Are we in a radiation level cell ? */
  if (c->stars.radiation_level == c) {

    /* Subgrid tasks: HII ionization feedback. Only the owning rank
     * mints the real work task: a foreign radiation_level cell must never
     * run its own copy of the whole HII pass (replicated execution). Every
     * dereference of stars.hii_ionization_feedback elsewhere
     * (engine_make_extra_radiationloop_tasks_mapper) is already gated on
     * ci/cj->nodeID == nodeID, so leaving it NULL on a foreign cell is
     * safe. */
    if (c->nodeID == e->nodeID) {
      c->stars.hii_ionization_feedback =
          scheduler_addtask(s, task_type_stars_hii_ionization_feedback,
                            task_subtype_none, 0, 0, c, NULL);
    }

    /* scheduler_addtask() above only flags its own ci (this cell) as
     * cell_flag_has_tasks, and only when the task above was actually
     * minted. Set it explicitly so a foreign radiation_level cell is
     * flagged too: the MPI xv/rho send/recv creation walk
     * (engine_addtasks_send_hydro/engine_addtasks_recv_hydro) starts from
     * the space's top-level cells and early-aborts down the hierarchy the
     * moment it meets an unflagged cell, so it never reaches a
     * radiation_level cell that sits several levels below top unless every
     * ancestor in between also carries the flag. */
    cell_set_flag(c, cell_flag_has_tasks);

#ifdef WITH_MPI
    /* Hydro's own hierarchical walk does not flag those intermediate
     * levels (it only creates tasks at c->top and c->hydro.super);
     * self-gravity's tree tasks usually do, but radiation must not depend
     * on gravity being enabled. Propagate the flag explicitly so the
     * foreign-coverage predicate extension is reachable regardless of the
     * run's other physics. */
    for (struct cell *ancestor = c->parent; ancestor != NULL;
         ancestor = ancestor->parent) {
      cell_set_flag(ancestor, cell_flag_has_tasks);
    }
#endif

  } else { /* We are above the super-cell so need to go deeper */

    /* Recurse. */
    if (c->split)
      for (int k = 0; k < 8; k++)
        if (c->progeny[k] != NULL)
          engine_make_hierarchical_tasks_radiation_subgrid(e, c->progeny[k]);
  }
#endif
}

void engine_make_hierarchical_tasks_mapper(void *map_data, int num_elements,
                                           void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  const int with_hydro = (e->policy & engine_policy_hydro);
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
  const int with_ext_gravity = (e->policy & engine_policy_external_gravity);
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_HII_ionization_feedback = feedback_radiation_subgrid_needed(
      with_stars, with_feedback, e->feedback_props);

  for (int ind = 0; ind < num_elements; ind++) {
    struct cell *c = &((struct cell *)map_data)[ind];

    /* In zoom land we need to handle void cells separately after all other
     * cells. This is done before this mapper call in engine_maketasks. */
    if (c->subtype == cell_subtype_void) {
      continue;
    }

    /* Make the common tasks (time integration) */
    engine_make_hierarchical_tasks_common(e, c);
    /* Add the hydro stuff */
    if (with_hydro)
      engine_make_hierarchical_tasks_hydro(e, c, /*star_resort_cell=*/NULL);
    /* And the gravity stuff */
    if (with_self_gravity || with_ext_gravity)
      engine_make_hierarchical_tasks_gravity(e, c);

    /* Add the subgrid radiation stuff? */
    if (with_HII_ionization_feedback) {
      engine_make_hierarchical_tasks_radiation_subgrid(e, c);
    }
  }
}

/**
 * @brief Test whether two cells need a pair gravity task.
 *
 * This function will test if the two cells are far enough apart to let
 * the mesh handle the interaction or if the cells are too close for a
 * multipole-multipole (long range) interaction. If neither of these are
 * true then we need a pair task.
 *
 * @param e The #engine.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param periodic Whether the domain is periodic.
 * @param dim The dimensions of the domain.
 * @param max_distance2 The square of the maximal distance for a direct
 *                      interaction.
 * @param nodeID The nodeID of the current node.
 *
 * @return 1 if a pair gravity task is needed, 0 otherwise.
 */
int engine_gravity_need_cell_pair_task(struct engine *e, struct cell *ci,
                                       struct cell *cj, const int periodic,
                                       const int use_mesh) {

#ifdef WITH_MPI
  const int nodeID = e->nodeID;

  /* Recover the multipole information */
  const struct gravity_tensors *multi_i = ci->grav.multipole;
  const struct gravity_tensors *multi_j = cj->grav.multipole;

  if (multi_i == NULL && ci->nodeID != nodeID)
    error("Multipole of ci was not exchanged properly via the proxies");
  if (multi_j == NULL && cj->nodeID != nodeID)
    error("Multipole of cj was not exchanged properly via the proxies");
#endif

  /* Can we use the mesh for the interaction ? */
  if (cell_can_use_mesh(e, ci, cj)) {
    return 0;
  }

  /* Are the cells too close for a MM interaction ? */
  return !cell_can_use_pair_mm(ci, cj, e, e->s, /*use_rebuild_data=*/1,
                               /*is_tree_walk=*/0, periodic, use_mesh);
}

/**
 * @brief Constructs a top-level pair gravity task between two cells.
 *
 * This will also check and ensure we have the proxy for the foreign cell.
 *
 * @param e The #engine.
 * @param sched The #scheduler.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param nodeID The nodeID of the current node.
 */
void engine_make_pair_gravity_task(struct engine *e, struct scheduler *sched,
                                   struct cell *ci, struct cell *cj,
                                   const int nodeID, const int cid,
                                   const int cjd) {
  /* Add a pair task. */
  scheduler_addtask(sched, task_type_pair, task_subtype_grav, 0, 0, ci, cj);

#ifdef SWIFT_DEBUG_CHECKS
#ifdef WITH_MPI
  /* Ensure we have the proxy for the foreign cell */
  engine_check_proxy_exists(e, ci, cj, nodeID);
#endif /* WITH_MPI */
#endif /* SWIFT_DEBUG_CHECKS */
}

/**
 * @brief Construct a self-gravity task for a cell and loop over all
 * pairs of cells within the mesh interaction range creating pair tasks.
 *
 * - All top-cells get a self-interaction.
 * - All pairs within range according to the multipole acceptance
 *   criterion get a pair task.
 *
 *   @param e The #engine.
 *   @param cid The cell index.
 *   @param offset The offset into cells_top for the current cell type.
 *   @param cdim The dimensions of the cell grid.
 *   @param cells The array of cells.
 *   @param periodic Whether the domain is periodic.
 *   @param use_mesh Whether to use the mesh for the interaction.
 *   @param delta_m The lower delta for the interaction range.
 *   @param delta_p The upper delta for the interaction range.
 */
void engine_gravity_make_task_loop(struct engine *e, int cid, const int cdim[3],
                                   struct cell *cells, const int periodic,
                                   const int use_mesh, const int delta_m,
                                   const int delta_p) {

  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;

  /* Integer indices of the cell in the top-level grid */
  const int i = cid / (cdim[1] * cdim[2]);
  const int j = (cid / cdim[2]) % cdim[1];
  const int k = cid % cdim[2];

  /* Get the first cell */
  struct cell *ci = &cells[cid];

  /* Skip empty cells. For normal cells this is a particle-count test, but
   * void cells need their multipoles to decide whether they matter. */
  if ((ci->subtype == cell_subtype_void && cell_is_empty_mpole(ci)) ||
      (ci->subtype != cell_subtype_void && cell_is_empty_counts(ci)))
    return;

  /* If the cell is local build a self-interaction */
  if (ci->nodeID == nodeID) {
    scheduler_addtask(sched, task_type_self, task_subtype_grav, 0, 0, ci, NULL);
  }

  /* Loop over every other cell within (Manhattan) range delta */
  for (int ii = i - delta_m; ii <= i + delta_p; ii++) {

    /* Escape if non-periodic and beyond range */
    if (!periodic && (ii < 0 || ii >= cdim[0])) continue;

    for (int jj = j - delta_m; jj <= j + delta_p; jj++) {

      /* Escape if non-periodic and beyond range */
      if (!periodic && (jj < 0 || jj >= cdim[1])) continue;

      for (int kk = k - delta_m; kk <= k + delta_p; kk++) {

        /* Escape if non-periodic and beyond range */
        if (!periodic && (kk < 0 || kk >= cdim[2])) continue;

        /* Apply periodic BC (not harmful if not using periodic BC) */
        const int iii = (ii + cdim[0]) % cdim[0];
        const int jjj = (jj + cdim[1]) % cdim[1];
        const int kkk = (kk + cdim[2]) % cdim[2];

        /* Get the second cell */
        const int cjd = cell_getid(cdim, iii, jjj, kkk);
        struct cell *cj = &cells[cjd];

#ifdef SWIFT_DEBUG_CHECKS
        /* Ensure both cells are the same type of cells */
        if (ci->type != cj->type) {
          error(
              "Cell %d and cell %d are not the same cell type! "
              "(ci->type=%s, cj->type=%s)",
              cid, cjd, cellID_names[ci->type], cellID_names[cj->type]);
        }
#endif

        /* Avoid duplicates. */
        if (cid >= cjd) continue;

        /* Avoid empty cells. For normal cells this is a particle-count test,
         * but void cells need their multipoles to decide whether they matter.
         */
        if ((cj->subtype == cell_subtype_void && cell_is_empty_mpole(cj)) ||
            (cj->subtype != cell_subtype_void && cell_is_empty_counts(cj)))
          continue;

        /* Completely foreign pairs also get the Nigel treatment (AKA are
         * kicked out of the union/we skip them). */
        if (ci->nodeID != nodeID && cj->nodeID != nodeID) continue;

        /* Do we need a pair interaction for these cells? */
        if (engine_gravity_need_cell_pair_task(e, ci, cj, periodic, use_mesh)) {
          /* Ok, we need to add a direct pair calculation */
          engine_make_pair_gravity_task(e, sched, ci, cj, nodeID, cid, cjd);

#ifdef SWIFT_DEBUG_CHECKS
#ifdef WITH_MPI

          engine_check_proxy_exists(e, ci, cj, nodeID);
#endif /* WITH_MPI */
#endif /* SWIFT_DEBUG_CHECKS */
        }
      }
    }
  }
}

/**
 * @brief Compute the search range for gravity pair task loops.
 *
 * Gravity task creation and mesh checks run during engine unskip both search a
 * number of cell shells around each cell. The latter of these is done per cell
 * in the cell tree and thus can be computed many times.
 *
 * This search is bounded by the transition from long range to short range
 * gravity. This can either be the multipole acceptance criterion (given by
 * gravity_M2L_min_accept_distance) or the mesh cut-off radius.
 *
 * The search range is computed in units of cell widths and stored in the space
 * structure for later use.
 *
 * @param e The #engine.
 */
static void engine_gravity_get_P2P_search_delta(struct engine *e) {

  struct space *s = e->s;
  const int cdim[3] = {s->cdim[0], s->cdim[1], s->cdim[2]};

  /* Compute the maximal distance where a direct interaction may be needed. */
  float distance = gravity_M2L_min_accept_distance(
      e->gravity_properties, sqrtf(3) * s->width[0], s->max_softening,
      s->min_a_grav, s->max_mpole_power, s->periodic);

  /* Beyond the mesh cut-off the truncated forces are zero. */
  if (s->periodic) {
    distance = min(distance, (float)e->mesh->r_cut_max);
  }

  /* Convert the distance to a number of cells. We add 1 to ensure that we
   * always search at least one cell beyond the cut-off, and use a minimum of 2
   * to ensure that we always search at least one cell in each direction. */
  const int delta = max((int)(sqrt(3) * distance / s->width[0]) + 1, 2);
  int delta_m = delta;
  int delta_p = delta;

  /* Clamp periodic searches so that each cell is visited exactly once. */
  if (s->periodic) {
    if (delta >= cdim[0] / 2) {
      if (cdim[0] % 2 == 0) {
        delta_m = cdim[0] / 2;
        delta_p = cdim[0] / 2 - 1;
      } else {
        delta_m = cdim[0] / 2;
        delta_p = cdim[0] / 2;
      }
    }
  } else if (delta > cdim[0]) {
    delta_m = cdim[0];
    delta_p = cdim[0];
  }

  /* Store the search range in the space structure for later use. */
  s->grav_P2P_search_delta_m = delta_m;
  s->grav_P2P_search_delta_p = delta_p;

  if (e->verbose) {
    message("P2P search range: distance=%.2e delta_m=%d delta_p=%d", distance,
            delta_m, delta_p);
  }
}

/**
 * @brief Constructs the top-level tasks for the short-range gravity
 * and long-range gravity interactions.
 *
 * - All top-cells get a self task.
 * - All pairs within range according to the multipole acceptance
 *   criterion get a pair task.
 */
void engine_make_self_gravity_tasks_mapper(void *map_data, int num_elements,
                                           void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  struct space *s = e->s;
  const int periodic = s->periodic;
  const int cdim[3] = {s->cdim[0], s->cdim[1], s->cdim[2]};
  struct cell *cells = s->cells_top;

  /* We always use the mesh if the volume is periodic. */
  const int use_mesh = s->periodic;

  /* The P2P search range computed once per rebuild. */
  const int delta_m = s->grav_P2P_search_delta_m;
  const int delta_p = s->grav_P2P_search_delta_p;

#ifdef SWIFT_DEBUG_CHECKS
  /* Ensure the deltas are non-zero */
  if (delta_m <= 0 || delta_p <= 0) {
    error("Invalid P2P search range: delta_m=%d delta_p=%d", delta_m, delta_p);
  }
#endif

  /* Loop through the elements, which are just byte offsets from NULL. */
  for (int ind = 0; ind < num_elements; ind++) {

    /* Create a self task, and loop over neighbouring cells making pair tasks
     * where appropriate. */
    engine_gravity_make_task_loop(e, (size_t)(map_data) + ind, cdim, cells,
                                  periodic, use_mesh, delta_m, delta_p);
  }
}

/**
 * @brief Constructs the top-level tasks for the external gravity.
 *
 * @param e The #engine.
 */
void engine_make_external_gravity_tasks(struct engine *e) {

  struct space *s = e->s;
  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;
  struct cell *cells = s->cells_top;
  const int nr_cells = s->nr_cells;

  for (int cid = 0; cid < nr_cells; ++cid) {

    struct cell *ci = &cells[cid];

    /* Skip cells without gravity particles */
    if (ci->grav.count == 0) continue;

    /* Is that neighbour local ? */
    if (ci->nodeID != nodeID) continue;

    /* If the cell is local, build a self-interaction */
    scheduler_addtask(sched, task_type_self, task_subtype_external_grav, 0, 0,
                      ci, NULL);
  }
}

/**
 * @brief Counts the tasks associated with one cell and constructs the links
 *
 * For each hydrodynamic, radiation and gravity task, construct the links with
 * the corresponding cell. Similarly, construct the dependencies for
 * all the sorting tasks.
 */
void engine_count_and_link_tasks_mapper(void *map_data, int num_elements,
                                        void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  struct scheduler *const sched = &e->sched;

  for (int ind = 0; ind < num_elements; ind++) {
    struct task *t = &((struct task *)map_data)[ind];

    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const enum task_types t_type = t->type;
    const enum task_subtypes t_subtype = t->subtype;

    /* It's possible in zoom land that we have spawned a gravity pair task
     * during splitting where one of the cells is a top level zoom cell with
     * 0 particles. This is rare but just in case lets check and kill it
     * off if needed. */
    if (t_type == task_type_pair && t_subtype == task_subtype_grav &&
        (ci->grav.count == 0 || cj->grav.count == 0)) {
      t->type = task_type_none;
      t->subtype = task_subtype_none;
      t->ci = NULL;
      t->cj = NULL;
      t->skip = 1;
      continue;
    }

    /* Link sort tasks to all the higher sort task. */
    if (t_type == task_type_sort) {
      for (struct cell *finger = t->ci->parent; finger != NULL;
           finger = finger->parent) {
        if (finger->hydro.sorts != NULL)
          scheduler_addunlock(sched, t, finger->hydro.sorts);
      }

      /* Link stars sort tasks to all the higher sort task. */
    } else if (t_type == task_type_stars_sort) {
      for (struct cell *finger = t->ci->parent; finger != NULL;
           finger = finger->parent) {
        if (finger->stars.sorts != NULL)
          scheduler_addunlock(sched, t, finger->stars.sorts);
      }

      /* Link self tasks to cells. */
    } else if (t_type == task_type_self) {
#ifdef SWIFT_DEBUG_CHECKS
      atomic_inc(&ci->nr_tasks);
#endif
      if (t_subtype == task_subtype_density) {
        engine_addlink(e, &ci->hydro.density, t);
      } else if (t_subtype == task_subtype_stars_radiation_in) {
        engine_addlink(e, &ci->stars.radiation_in, t);
      } else if (t_subtype == task_subtype_grav) {
        engine_addlink(e, &ci->grav.grav, t);
      } else if (t_subtype == task_subtype_external_grav) {
        engine_addlink(e, &ci->grav.grav, t);
      }

      /* Link pair tasks to cells. */
    } else if (t_type == task_type_pair) {
#ifdef SWIFT_DEBUG_CHECKS
      atomic_inc(&ci->nr_tasks);
      atomic_inc(&cj->nr_tasks);
#endif

      if (t_subtype == task_subtype_density) {
        engine_addlink(e, &ci->hydro.density, t);
        engine_addlink(e, &cj->hydro.density, t);
      } else if (t_subtype == task_subtype_stars_radiation_in) {
        engine_addlink(e, &ci->stars.radiation_in, t);
        engine_addlink(e, &cj->stars.radiation_in, t);
      } else if (t_subtype == task_subtype_grav) {
        engine_addlink(e, &ci->grav.grav, t);
        engine_addlink(e, &cj->grav.grav, t);
      }
#ifdef SWIFT_DEBUG_CHECKS
      else if (t_subtype == task_subtype_external_grav) {
        error("Found a sub-pair/external-gravity task...");
      }
#endif

      /* Multipole-multipole interaction of progenies */
    } else if (t_type == task_type_grav_mm) {

      atomic_inc(&ci->grav.nr_mm_tasks);
      atomic_inc(&cj->grav.nr_mm_tasks);
      engine_addlink(e, &ci->grav.mm, t);
      engine_addlink(e, &cj->grav.mm, t);
    }
  }
}

/**
 * @brief Creates all the task dependencies for the gravity
 *
 * @param map_data The task array passed to this pool thread.
 * @param num_elements The number of tasks in this pool thread.
 * @param extra_data Pointer to the #engine.
 */
void engine_link_gravity_tasks_mapper(void *map_data, int num_elements,
                                      void *extra_data) {

  struct task *tasks = (struct task *)map_data;
  struct engine *e = (struct engine *)extra_data;
  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;

  for (int k = 0; k < num_elements; k++) {

    /* Get a pointer to the task. */
    struct task *t = &tasks[k];

    if (t->type == task_type_none) continue;

    /* Get the cells we act on */
    struct cell *restrict ci = t->ci;
    struct cell *restrict cj = t->cj;
    const enum task_types t_type = t->type;
    const enum task_subtypes t_subtype = t->subtype;

    /* Pointers to the parent cells for tasks going up and down the tree
     * In the case where we are at the super-level we don't
     * want the parent as no tasks are defined above that level. */
    struct cell *ci_parent, *cj_parent;
    if (ci->parent != NULL && ci->grav.super != ci)
      ci_parent = ci->parent;
    else
      ci_parent = ci;

    if (cj != NULL && cj->parent != NULL && cj->grav.super != cj)
      cj_parent = cj->parent;
    else
      cj_parent = cj;

/* Node ID (if running with MPI) */
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Self-interaction for self-gravity? */
    if (t_type == task_type_self && t_subtype == task_subtype_grav) {

#ifdef SWIFT_DEBUG_CHECKS
      if (ci_nodeID != nodeID) error("Non-local self task");
#endif

      /* drift ---+-> gravity --> grav_down */
      /* init  --/    */
      scheduler_addunlock(sched, ci_parent->grav.drift_out, t);
      scheduler_addunlock(sched, ci_parent->grav.init_out, t);
      scheduler_addunlock(sched, t, ci_parent->grav.down_in);
    }

    /* Self-interaction for external gravity ? */
    else if (t_type == task_type_self &&
             t_subtype == task_subtype_external_grav) {

#ifdef SWIFT_DEBUG_CHECKS
      if (ci_nodeID != nodeID) error("Non-local self task");
#endif

      /* drift -----> gravity --> end_gravity_force */
      scheduler_addunlock(sched, ci->grav.super->grav.drift, t);
      scheduler_addunlock(sched, t, ci->grav.super->grav.end_force);
    }

    /* Otherwise, pair interaction? */
    else if (t_type == task_type_pair && t_subtype == task_subtype_grav) {

      if (ci_nodeID == nodeID) {

        /* drift ---+-> gravity --> grav_down */
        /* init  --/    */
        scheduler_addunlock(sched, ci_parent->grav.drift_out, t);
        scheduler_addunlock(sched, ci_parent->grav.init_out, t);
        scheduler_addunlock(sched, t, ci_parent->grav.down_in);
      }
      if (cj_nodeID == nodeID) {

        /* drift ---+-> gravity --> grav_down */
        /* init  --/    */
        if (ci_parent != cj_parent) { /* Avoid double unlock */
          scheduler_addunlock(sched, cj_parent->grav.drift_out, t);
          scheduler_addunlock(sched, cj_parent->grav.init_out, t);
          scheduler_addunlock(sched, t, cj_parent->grav.down_in);
        }
      }
    }

    /* Otherwise, sub-self interaction? */
    else if (t_type == task_type_self && t_subtype == task_subtype_grav) {

#ifdef SWIFT_DEBUG_CHECKS
      if (ci_nodeID != nodeID) error("Non-local sub-self task");
#endif
      /* drift ---+-> gravity --> grav_down */
      /* init  --/    */
      scheduler_addunlock(sched, ci_parent->grav.drift_out, t);
      scheduler_addunlock(sched, ci_parent->grav.init_out, t);
      scheduler_addunlock(sched, t, ci_parent->grav.down_in);
    }

    /* Sub-self-interaction for external gravity ? */
    else if (t_type == task_type_self &&
             t_subtype == task_subtype_external_grav) {

#ifdef SWIFT_DEBUG_CHECKS
      if (ci_nodeID != nodeID) error("Non-local sub-self task");
#endif

      /* drift -----> gravity --> end_force */
      scheduler_addunlock(sched, ci->grav.super->grav.drift, t);
      scheduler_addunlock(sched, t, ci->grav.super->grav.end_force);
    }

    /* Otherwise, sub-pair interaction? */
    else if (t_type == task_type_pair && t_subtype == task_subtype_grav) {

      if (ci_nodeID == nodeID) {

        /* drift ---+-> gravity --> grav_down */
        /* init  --/    */
        scheduler_addunlock(sched, ci_parent->grav.drift_out, t);
        scheduler_addunlock(sched, ci_parent->grav.init_out, t);
        scheduler_addunlock(sched, t, ci_parent->grav.down_in);
      }
      if (cj_nodeID == nodeID) {

        /* drift ---+-> gravity --> grav_down */
        /* init  --/    */
        if (ci_parent != cj_parent) { /* Avoid double unlock */
          scheduler_addunlock(sched, cj_parent->grav.drift_out, t);
          scheduler_addunlock(sched, cj_parent->grav.init_out, t);
          scheduler_addunlock(sched, t, cj_parent->grav.down_in);
        }
      }

    }

    /* Otherwise M-M interaction? */
    else if (t_type == task_type_grav_mm) {

      if (ci_nodeID == nodeID) {

        /* init -----> gravity --> grav_down */
        scheduler_addunlock(sched, ci_parent->grav.init_out, t);
        scheduler_addunlock(sched, t, ci_parent->grav.down_in);
      }
      if (cj_nodeID == nodeID) {

        /* init -----> gravity --> grav_down */
        if (ci_parent != cj_parent) { /* Avoid double unlock */
          scheduler_addunlock(sched, cj_parent->grav.init_out, t);
          scheduler_addunlock(sched, t, cj_parent->grav.down_in);
        }
      }
    }
  }
}

#ifdef EXTRA_HYDRO_LOOP

/**
 * @brief Creates the dependency network for the hydro tasks of a given cell.
 *
 * @param sched The #scheduler.
 * @param density The density task to link.
 * @param gradient The gradient task to link.
 * @param force The force task to link.
 * @param limiter The limiter task to link.
 * @param c The cell.
 * @param with_cooling Do we have a cooling task ?
 * @param with_limiter Do we have a time-step limiter ?
 */
static inline void engine_make_hydro_loops_dependencies(
    struct scheduler *sched, struct task *density, struct task *gradient,
    struct task *force, struct task *limiter, struct cell *c, int with_cooling,
    int with_limiter) {

  /* density loop --> ghost --> gradient loop --> extra_ghost */
  /* extra_ghost --> force loop  */
  scheduler_addunlock(sched, density, c->hydro.super->hydro.ghost_in);
  scheduler_addunlock(sched, c->hydro.super->hydro.ghost_out, gradient);
  scheduler_addunlock(sched, gradient, c->hydro.super->hydro.extra_ghost);
  scheduler_addunlock(sched, c->hydro.super->hydro.extra_ghost, force);
}

/**
 * @brief Creates the dependencies of a chemistry flux prep task for a given
 * cell: extra_ghost --> flux prep --> chemistry ghost --> force loop.
 *
 * @param sched The #scheduler.
 * @param prep The chemistry flux prep task.
 * @param force The force task.
 * @param c The cell.
 */
static inline void engine_make_chemistry_flux_prep_dependencies(
    struct scheduler *sched, struct task *prep, struct task *force,
    struct cell *c) {

  scheduler_addunlock(sched, c->hydro.super->hydro.extra_ghost, prep);
  scheduler_addunlock(sched, prep, c->hydro.super->hydro.chemistry_flux_ghost);
  scheduler_addunlock(sched, c->hydro.super->hydro.chemistry_flux_ghost, force);
}

/**
 * @brief Creates the chemistry flux prep task of a self (cj NULL) or pair
 * force task, links it to the cells and builds its dependencies.
 *
 * The pair task feeds the chemistry ghosts of both supers, and the force
 * pair waits for both, so the prep-loop state of an inactive neighbour is
 * final when the force loop reads it.
 *
 * @param e The #engine.
 * @param ci The first cell.
 * @param cj The second cell, or NULL for a self task.
 * @param flags The flags of the force task.
 * @param force The force task.
 */
static inline void engine_make_chemistry_flux_prep_task(struct engine *e,
                                                        struct cell *ci,
                                                        struct cell *cj,
                                                        const long long flags,
                                                        struct task *force) {

  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;

  if (cj == NULL) {
    struct task *prep =
        scheduler_addtask(sched, task_type_self,
                          task_subtype_chemistry_flux_prep, flags, 0, ci, NULL);
    engine_addlink(e, &ci->hydro.chemistry_flux_prep, prep);
    engine_make_chemistry_flux_prep_dependencies(sched, prep, force, ci);
    return;
  }

  struct task *prep =
      scheduler_addtask(sched, task_type_pair, task_subtype_chemistry_flux_prep,
                        flags, 0, ci, cj);
  engine_addlink(e, &ci->hydro.chemistry_flux_prep, prep);
  engine_addlink(e, &cj->hydro.chemistry_flux_prep, prep);
  if (ci->nodeID == nodeID)
    engine_make_chemistry_flux_prep_dependencies(sched, prep, force, ci);
  if ((cj->nodeID == nodeID) && (ci->hydro.super != cj->hydro.super))
    engine_make_chemistry_flux_prep_dependencies(sched, prep, force, cj);

#ifdef MPI_SYMMETRIC_FORCE_INTERACTION
  /* As for the force pair: an inactive local cell next to an active foreign
     cell has no density or gradient pair that waits for its sort. */
  scheduler_addunlock(sched, ci->hydro.super->hydro.sorts, prep);
  if (ci->hydro.super != cj->hydro.super)
    scheduler_addunlock(sched, cj->hydro.super->hydro.sorts, prep);
#endif
}

#else

/**
 * @brief Creates the dependency network for the hydro tasks of a given cell.
 *
 * @param sched The #scheduler.
 * @param density The density task to link.
 * @param force The force task to link.
 * @param limiter The limiter task to link.
 * @param c The cell.
 * @param with_cooling Are we running with cooling switched on?
 * @param with_limiter Are we running with limiter switched on?
 */
static inline void engine_make_hydro_loops_dependencies(
    struct scheduler *sched, struct task *density, struct task *force,
    struct task *limiter, struct cell *c, int with_cooling, int with_limiter) {

  /* density loop --> ghost --> force loop */
  scheduler_addunlock(sched, density, c->hydro.super->hydro.ghost_in);
  scheduler_addunlock(sched, c->hydro.super->hydro.ghost_out, force);
}

#endif

/**
 * @brief Helper to create the dependency chain for stellar feedback loops.
 */
static INLINE void engine_make_feedback_loops_dependencies(
    struct scheduler *sched, struct cell *ci,
#ifdef EXTRA_STAR_LOOPS_1
    struct task *t_star_prep1,
#endif
#ifdef EXTRA_STAR_LOOPS_2
    struct task *t_star_prep2,
#endif
#ifdef EXTRA_STAR_LOOPS_3
    struct task *t_star_prep3,
#endif
#ifdef EXTRA_STAR_LOOPS_4
    struct task *t_star_prep4,
#endif
    struct task *t_star_feedback) {

  /* The entry point is always the stars ghost_out */
  struct task *last_task = ci->hydro.super->stars.ghost_out;

#ifdef EXTRA_STAR_LOOPS_1
  /* ----------------- Loop 1 (EAGLE Kinetic) ----------------- */
  /* Connect entry to Prep1 */
  scheduler_addunlock(sched, last_task, t_star_prep1);

  /* Prep1 provides the necessary hydro/star synchronization */
  scheduler_addunlock(sched, t_star_prep1, ci->hydro.super->stars.prep1_ghost);
  scheduler_addunlock(sched, t_star_prep1, ci->hydro.super->hydro.prep1_ghost);

  /* Update the chain tail to the star ghost */
  last_task = ci->hydro.super->stars.prep1_ghost;
#endif

#ifdef EXTRA_STAR_LOOPS_2
  /* Loop 2 (GEAR/EAGLE) */
  /* If this is the first extra loop (GEAR-mechanical), connect directly to
   * entry */
  scheduler_addunlock(sched, last_task, t_star_prep2);

#ifdef EXTRA_STAR_LOOPS_1
  /* If Prep1 was also active, we need the hydro ghost as well */
  scheduler_addunlock(sched, ci->hydro.super->hydro.prep1_ghost, t_star_prep2);
#endif

  scheduler_addunlock(sched, t_star_prep2, ci->hydro.super->stars.prep2_ghost);
  last_task = ci->hydro.super->stars.prep2_ghost;
#endif

#ifdef EXTRA_STAR_LOOPS_3
  scheduler_addunlock(sched, last_task, t_star_prep3);
  scheduler_addunlock(sched, t_star_prep3, ci->hydro.super->stars.prep3_ghost);
  last_task = ci->hydro.super->stars.prep3_ghost;
#endif

#ifdef EXTRA_STAR_LOOPS_4
  scheduler_addunlock(sched, last_task, t_star_prep4);
  scheduler_addunlock(sched, t_star_prep4, ci->hydro.super->stars.prep4_ghost);
  last_task = ci->hydro.super->stars.prep4_ghost;
#endif

  /* Final Feedback Task */
  /* Connect the last active ghost in the chain to feedback */
  scheduler_addunlock(sched, last_task, t_star_feedback);

  /* Close the feedback chain */
  scheduler_addunlock(sched, t_star_feedback,
                      ci->hydro.super->stars.feedback_ghost);
}

/**
 * @brief Duplicates the first hydro loop and construct all the
 * dependencies for the hydro part
 *
 * This is done by looping over all the previously constructed tasks
 * and adding another task involving the same cells but this time
 * corresponding to the second hydro loop over neighbours.
 * With all the relevant tasks for a given cell available, we construct
 * all the dependencies for that cell.
 */
void engine_make_extra_hydroloop_tasks_mapper(void *map_data, int num_elements,
                                              void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;
  const int with_cooling = (e->policy & engine_policy_cooling);
  const int with_timestep_limiter =
      (e->policy & engine_policy_timestep_limiter);
  const int with_timestep_sync = (e->policy & engine_policy_timestep_sync);
  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_black_holes = (e->policy & engine_policy_black_holes);
  const int with_rt = (e->policy & engine_policy_rt);
  const int with_sink = (e->policy & engine_policy_sinks);
  /* Is the fixed-aperture gas-gas sink-formation preparation loop active for
     this run? Gates every formation_gas-related task/dependency below. */
  const int with_sink_formation_gas =
      with_sink && sink_formation_gas_loop_is_active(e->sink_properties);
#ifdef EXTRA_HYDRO_LOOP
  struct task *t_gradient = NULL;
  const int with_chemistry_flux_prep =
      chemistry_need_flux_prep_loop(e->chemistry);
#endif
#ifdef EXTRA_STAR_LOOPS_1
  struct task *t_star_prep1 = NULL;
#endif
#ifdef EXTRA_STAR_LOOPS_2
  struct task *t_star_prep2 = NULL;
#endif
#ifdef EXTRA_STAR_LOOPS_3
  struct task *t_star_prep3 = NULL;
#endif
#ifdef EXTRA_STAR_LOOPS_4
  struct task *t_star_prep4 = NULL;
#endif
  struct task *t_force = NULL;
  struct task *t_limiter = NULL;
  struct task *t_star_self_density[STARS_SELF_NTASK] = {NULL};
  struct task *t_star_pair_density = NULL;
  struct task *t_star_feedback = NULL;
  struct task *t_bh_density = NULL;
  struct task *t_bh_swallow = NULL;
  struct task *t_do_gas_swallow = NULL;
  struct task *t_do_bh_swallow = NULL;
  struct task *t_bh_feedback = NULL;
  struct task *t_sink_density = NULL;
  struct task *t_sink_swallow = NULL;
  struct task *t_sink_formation_gas = NULL;
  struct task *t_sink_formation_sink = NULL;
  struct task *t_rt_gradient = NULL;
  struct task *t_rt_transport = NULL;
  struct task *t_sink_do_sink_swallow = NULL;
  struct task *t_sink_do_gas_swallow = NULL;

  for (int ind = 0; ind < num_elements; ind++) {

    struct task *t = &((struct task *)map_data)[ind];
    const enum task_types t_type = t->type;
    const enum task_subtypes t_subtype = t->subtype;
    const long long flags = t->flags;
    struct cell *const ci = t->ci;
    struct cell *const cj = t->cj;

    /* Escape early */
    if (t->type == task_type_none) continue;
    if (t->type == task_type_stars_resort) continue;
    if (t->type == task_type_star_formation) continue;
    if (t->type == task_type_star_formation_sink) continue;
    if (t->type == task_type_sink_formation) continue;

    /* Sort tasks depend on the drift of the cell (gas version). */
    if (t_type == task_type_sort && ci->nodeID == nodeID) {
      scheduler_addunlock(sched, ci->hydro.super->hydro.drift, t);
    }

    /* Sort tasks depend on the drift of the cell (stars version). */
    else if (t_type == task_type_stars_sort && ci->nodeID == nodeID) {
      scheduler_addunlock(sched, ci->hydro.super->stars.drift, t);
    }

    /* Otherwise, self interaction? */
    else if (t_type == task_type_self && t_subtype == task_subtype_density) {

      const int bcount_i = ci->black_holes.count;

      /* Make all density tasks depend on the drift and sorts. */
      scheduler_addunlock(sched, ci->hydro.super->hydro.drift, t);
      scheduler_addunlock(sched, ci->hydro.super->hydro.sorts, t);

      /* Start by constructing the task for the second hydro loop */
      t_force = scheduler_addtask(sched, task_type_self, task_subtype_force,
                                  flags, 0, ci, NULL);

      /* and the task for the time-step limiter */
      if (with_timestep_limiter) {
        t_limiter = scheduler_addtask(sched, task_type_self,
                                      task_subtype_limiter, flags, 0, ci, NULL);
      }

      /* The stellar feedback tasks */
      if (with_feedback) {

        for (int i = 0; i < STARS_SELF_NTASK; i++) {
          t_star_self_density[i] =
              scheduler_addtask(sched, task_type_self,
                                task_subtype_stars_density, i, 0, ci, NULL);
        }

        t_star_feedback =
            scheduler_addtask(sched, task_type_self,
                              task_subtype_stars_feedback, flags, 0, ci, NULL);

#ifdef EXTRA_STAR_LOOPS_1
        t_star_prep1 =
            scheduler_addtask(sched, task_type_self, task_subtype_stars_prep1,
                              flags, 0, ci, NULL);
#endif
#ifdef EXTRA_STAR_LOOPS_2
        t_star_prep2 =
            scheduler_addtask(sched, task_type_self, task_subtype_stars_prep2,
                              flags, 0, ci, NULL);
#endif
#ifdef EXTRA_STAR_LOOPS_3
        t_star_prep3 =
            scheduler_addtask(sched, task_type_self, task_subtype_stars_prep3,
                              flags, 0, ci, NULL);
#endif
#ifdef EXTRA_STAR_LOOPS_4
        t_star_prep4 =
            scheduler_addtask(sched, task_type_self, task_subtype_stars_prep4,
                              flags, 0, ci, NULL);
#endif
      }

      /* The sink tasks */
      if (with_sink) {
        t_sink_density =
            scheduler_addtask(sched, task_type_self, task_subtype_sink_density,
                              flags, 0, ci, NULL);
        t_sink_swallow =
            scheduler_addtask(sched, task_type_self, task_subtype_sink_swallow,
                              flags, 0, ci, NULL);
        t_sink_do_sink_swallow = scheduler_addtask(
            sched, task_type_self, task_subtype_sink_do_sink_swallow, flags, 0,
            ci, NULL);
        t_sink_do_gas_swallow = scheduler_addtask(
            sched, task_type_self, task_subtype_sink_do_gas_swallow, flags, 0,
            ci, NULL);
        if (with_sink_formation_gas) {
          t_sink_formation_gas = scheduler_addtask(
              sched, task_type_self, task_subtype_sink_formation_gas, flags, 0,
              ci, NULL);
          t_sink_formation_sink = scheduler_addtask(
              sched, task_type_self, task_subtype_sink_formation_sink, flags, 0,
              ci, NULL);
        }
      }

      /* The black hole feedback tasks */
      if (with_black_holes && bcount_i > 0) {
        t_bh_density = scheduler_addtask(
            sched, task_type_self, task_subtype_bh_density, flags, 0, ci, NULL);
        t_bh_swallow = scheduler_addtask(
            sched, task_type_self, task_subtype_bh_swallow, flags, 0, ci, NULL);

        t_do_gas_swallow =
            scheduler_addtask(sched, task_type_self,
                              task_subtype_do_gas_swallow, flags, 0, ci, NULL);

        t_do_bh_swallow =
            scheduler_addtask(sched, task_type_self, task_subtype_do_bh_swallow,
                              flags, 0, ci, NULL);

        t_bh_feedback =
            scheduler_addtask(sched, task_type_self, task_subtype_bh_feedback,
                              flags, 0, ci, NULL);
      }

      if (with_rt) {
        t_rt_gradient =
            scheduler_addtask(sched, task_type_self, task_subtype_rt_gradient,
                              flags, 0, ci, NULL);
        t_rt_transport =
            scheduler_addtask(sched, task_type_self, task_subtype_rt_transport,
                              flags, 0, ci, NULL);
      }

      /* Add the link between the new loop and the cell */
      engine_addlink(e, &ci->hydro.force, t_force);
      if (with_timestep_limiter) {
        engine_addlink(e, &ci->hydro.limiter, t_limiter);
      }
      if (with_feedback) {
        for (int i = 0; i < STARS_SELF_NTASK; i++) {
          engine_addlink(e, &ci->stars.density, t_star_self_density[i]);
        }
        engine_addlink(e, &ci->stars.feedback, t_star_feedback);
#ifdef EXTRA_STAR_LOOPS_1
        engine_addlink(e, &ci->stars.prepare1, t_star_prep1);
#endif
#ifdef EXTRA_STAR_LOOPS_2
        engine_addlink(e, &ci->stars.prepare2, t_star_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
        engine_addlink(e, &ci->stars.prepare3, t_star_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
        engine_addlink(e, &ci->stars.prepare4, t_star_prep4);
#endif
      }
      if (with_sink) {
        engine_addlink(e, &ci->sinks.density, t_sink_density);
        engine_addlink(e, &ci->sinks.swallow, t_sink_swallow);
        engine_addlink(e, &ci->sinks.do_sink_swallow, t_sink_do_sink_swallow);
        engine_addlink(e, &ci->sinks.do_gas_swallow, t_sink_do_gas_swallow);
        if (with_sink_formation_gas) {
          engine_addlink(e, &ci->sinks.formation_gas, t_sink_formation_gas);
          engine_addlink(e, &ci->sinks.formation_sink, t_sink_formation_sink);
        }
      }
      if (with_black_holes && bcount_i > 0) {
        engine_addlink(e, &ci->black_holes.density, t_bh_density);
        engine_addlink(e, &ci->black_holes.swallow, t_bh_swallow);
        engine_addlink(e, &ci->black_holes.do_gas_swallow, t_do_gas_swallow);
        engine_addlink(e, &ci->black_holes.do_bh_swallow, t_do_bh_swallow);
        engine_addlink(e, &ci->black_holes.feedback, t_bh_feedback);
      }
      if (with_rt) {
        engine_addlink(e, &ci->rt.rt_gradient, t_rt_gradient);
        engine_addlink(e, &ci->rt.rt_transport, t_rt_transport);
      }

#ifdef EXTRA_HYDRO_LOOP

      /* Start by constructing the task for the second and third hydro loop */
      t_gradient = scheduler_addtask(sched, task_type_self,
                                     task_subtype_gradient, flags, 0, ci, NULL);

      /* Add the link between the new loop and the cell */
      engine_addlink(e, &ci->hydro.gradient, t_gradient);

      /* Now, build all the dependencies for the hydro for the cells */
      /* that are local and are not descendant of the same super_hydro-cells
       */
      engine_make_hydro_loops_dependencies(sched, t, t_gradient, t_force,
                                           t_limiter, ci, with_cooling,
                                           with_timestep_limiter);

      if (with_chemistry_flux_prep)
        engine_make_chemistry_flux_prep_task(e, ci, NULL, flags, t_force);
#else

      /* Now, build all the dependencies for the hydro for the cells */
      /* that are local and are not descendant of the same super_hydro-cells
       */
      engine_make_hydro_loops_dependencies(sched, t, t_force, t_limiter, ci,
                                           with_cooling, with_timestep_limiter);
#endif

      /* Create the task dependencies */
      scheduler_addunlock(sched, t_force, ci->hydro.super->hydro.end_force);

      if (with_feedback) {

        for (int iself = 0; iself < STARS_SELF_NTASK; iself++) {

          if (with_cooling) {
            scheduler_addunlock(sched, ci->hydro.super->hydro.cooling_out,
                                t_star_self_density[iself]);
          }

          scheduler_addunlock(sched, ci->hydro.super->stars.drift,
                              t_star_self_density[iself]);
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                              t_star_self_density[iself]);
          scheduler_addunlock(sched, ci->hydro.super->stars.stars_in,
                              t_star_self_density[iself]);
          scheduler_addunlock(sched, ci->hydro.super->stars.sorts,
                              t_star_self_density[iself]);
          scheduler_addunlock(sched, ci->hydro.super->hydro.sorts,
                              t_star_self_density[iself]);
          scheduler_addunlock(sched, t_star_self_density[iself],
                              ci->hydro.super->stars.ghost_in);
        }

        engine_make_feedback_loops_dependencies(sched, ci,
#ifdef EXTRA_STAR_LOOPS_1
                                                t_star_prep1,
#endif
#ifdef EXTRA_STAR_LOOPS_2
                                                t_star_prep2,
#endif
#ifdef EXTRA_STAR_LOOPS_3
                                                t_star_prep3,
#endif
#ifdef EXTRA_STAR_LOOPS_4
                                                t_star_prep4,
#endif
                                                t_star_feedback);
      }

      if (with_sink) {

        /* Sink density */
        scheduler_addunlock(sched, ci->hydro.super->sinks.drift,
                            t_sink_density);
        scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                            t_sink_density);
        scheduler_addunlock(sched, ci->hydro.super->sinks.sink_in,
                            t_sink_density);
        scheduler_addunlock(sched, t_sink_density,
                            ci->hydro.super->sinks.density_ghost);

        /* Do the sink_swallow */
        scheduler_addunlock(sched, ci->hydro.super->sinks.density_ghost,
                            t_sink_swallow);
        scheduler_addunlock(sched, t_sink_swallow,
                            ci->hydro.super->sinks.sink_ghost1);

        /* Do the sink_do_gas_swallow */
        scheduler_addunlock(sched, ci->hydro.super->sinks.sink_ghost1,
                            t_sink_do_gas_swallow);
        scheduler_addunlock(sched, t_sink_do_gas_swallow,
                            ci->hydro.super->sinks.sink_ghost2);

        /* Do the sink_do_sink_swallow */
        scheduler_addunlock(sched, ci->hydro.super->sinks.sink_ghost2,
                            t_sink_do_sink_swallow);
        scheduler_addunlock(sched, t_sink_do_sink_swallow,
                            ci->hydro.super->sinks.sink_out);

        /* Sink formation gas preparation (gas-gas loop) */
        if (with_sink_formation_gas) {
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                              t_sink_formation_gas);
          /* Self recursion produces sub-pairs (cross-progeny) that use the
             sorted pair branch, exactly like the density self task. */
          scheduler_addunlock(sched, ci->hydro.super->hydro.sorts,
                              t_sink_formation_gas);
          scheduler_addunlock(sched, ci->hydro.super->sinks.prep_ghost_in,
                              t_sink_formation_gas);
          scheduler_addunlock(sched, t_sink_formation_gas,
                              ci->hydro.super->sinks.prep_ghost_out);

          /* Gas-sink overlap loop for sink formation. It has its own ghost
             tasks (prep_ghost_in_sink and prep_ghost_out_sink), so it does not
             wait for the gas-gas loop. */
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                              t_sink_formation_sink);
          scheduler_addunlock(sched, ci->hydro.super->sinks.drift,
                              t_sink_formation_sink);
          /* This loop does not use the sorted indices yet. We keep the
             dependency for a later version that will. */
          scheduler_addunlock(sched, ci->hydro.super->hydro.sorts,
                              t_sink_formation_sink);
          scheduler_addunlock(sched, ci->hydro.super->sinks.prep_ghost_in_sink,
                              t_sink_formation_sink);
          scheduler_addunlock(sched, t_sink_formation_sink,
                              ci->hydro.super->sinks.prep_ghost_out_sink);
        }
      }

      if (with_black_holes && bcount_i > 0) {

        if (with_cooling)
          scheduler_addunlock(sched, ci->hydro.super->hydro.cooling_out,
                              t_bh_density);

        /* BH smoothing-length convergence and swallow marking must see the
         * gas field after sinks have removed their share, not before. Sink
         * gas removal is committed by sink_ghost2 (no need to wait for the
         * later sink-sink merger step too). */
        if (with_sink)
          scheduler_addunlock(sched, ci->hydro.super->sinks.sink_ghost2,
                              t_bh_density);

        scheduler_addunlock(sched, ci->hydro.super->black_holes.drift,
                            t_bh_density);
        scheduler_addunlock(sched, ci->hydro.super->hydro.drift, t_bh_density);
        scheduler_addunlock(sched, ci->hydro.super->black_holes.black_holes_in,
                            t_bh_density);
        scheduler_addunlock(sched, t_bh_density,
                            ci->hydro.super->black_holes.density_ghost);

        scheduler_addunlock(sched, ci->hydro.super->black_holes.density_ghost,
                            t_bh_swallow);
        scheduler_addunlock(sched, t_bh_swallow,
                            ci->hydro.super->black_holes.swallow_ghost_1);

        scheduler_addunlock(sched, ci->hydro.super->black_holes.swallow_ghost_1,
                            t_do_gas_swallow);
        scheduler_addunlock(sched, t_do_gas_swallow,
                            ci->hydro.super->black_holes.swallow_ghost_2);

        scheduler_addunlock(sched, ci->hydro.super->black_holes.swallow_ghost_2,
                            t_do_bh_swallow);
        scheduler_addunlock(sched, t_do_bh_swallow,
                            ci->hydro.super->black_holes.swallow_ghost_3);

        scheduler_addunlock(sched, ci->hydro.super->black_holes.swallow_ghost_3,
                            t_bh_feedback);
        scheduler_addunlock(sched, t_bh_feedback,
                            ci->hydro.super->black_holes.black_holes_out);
      }

      if (with_timestep_limiter) {
        scheduler_addunlock(sched, ci->hydro.super->hydro.drift, t_limiter);
        scheduler_addunlock(sched, ci->super->timestep, t_limiter);
        scheduler_addunlock(sched, t_limiter, ci->super->kick1);
        scheduler_addunlock(sched, t_limiter, ci->super->timestep_limiter);
      }

      if (with_timestep_sync && with_feedback) {
        scheduler_addunlock(sched, t_star_feedback, ci->super->timestep_sync);
      }
      if (with_timestep_sync && with_black_holes && bcount_i > 0) {
        scheduler_addunlock(sched, t_bh_feedback, ci->super->timestep_sync);
      }

      if (with_rt) {
        scheduler_addunlock(sched, ci->hydro.super->hydro.drift, t_rt_gradient);
        scheduler_addunlock(sched, ci->hydro.super->hydro.sorts, t_rt_gradient);
        scheduler_addunlock(sched, ci->hydro.super->rt.rt_ghost1,
                            t_rt_gradient);
        scheduler_addunlock(sched, t_rt_gradient,
                            ci->hydro.super->rt.rt_ghost2);
        scheduler_addunlock(sched, ci->hydro.super->rt.rt_ghost2,
                            t_rt_transport);
        scheduler_addunlock(sched, t_rt_transport,
                            ci->hydro.super->rt.rt_transport_out);
      }
    }

    /* Otherwise, pair interaction? */
    else if (t_type == task_type_pair && t_subtype == task_subtype_density) {

      const int bcount_i = ci->black_holes.count;
      const int bcount_j = cj->black_holes.count;

      /* Make all density tasks depend on the drift */
      if (ci->nodeID == nodeID) {
        scheduler_addunlock(sched, ci->hydro.super->hydro.drift, t);
      }
      if ((cj->nodeID == nodeID) && (ci->hydro.super != cj->hydro.super)) {
        scheduler_addunlock(sched, cj->hydro.super->hydro.drift, t);
      }

      /* Make all density tasks depend on the sorts */
      scheduler_addunlock(sched, ci->hydro.super->hydro.sorts, t);
      if (ci->hydro.super != cj->hydro.super) {
        scheduler_addunlock(sched, cj->hydro.super->hydro.sorts, t);
      }

      /* New task for the force */
      t_force = scheduler_addtask(sched, task_type_pair, task_subtype_force,
                                  flags, 0, ci, cj);

#ifdef MPI_SYMMETRIC_FORCE_INTERACTION
      /* The order of operations for an inactive local cell interacting
       * with an active foreign cell is not guaranteed because the density
       * (and gradient) iact loops don't exist in that case. So we need
       * an explicit dependency here to have sorted cells. */

      /* Make all force tasks depend on the sorts */
      scheduler_addunlock(sched, ci->hydro.super->hydro.sorts, t_force);
      if (ci->hydro.super != cj->hydro.super) {
        scheduler_addunlock(sched, cj->hydro.super->hydro.sorts, t_force);
      }
#endif

      /* and the task for the time-step limiter */
      if (with_timestep_limiter) {
        t_limiter = scheduler_addtask(sched, task_type_pair,
                                      task_subtype_limiter, flags, 0, ci, cj);
      }

      /* The stellar feedback tasks */
      if (with_feedback) {
        t_star_pair_density =
            scheduler_addtask(sched, task_type_pair, task_subtype_stars_density,
                              flags, 0, ci, cj);
        t_star_feedback =
            scheduler_addtask(sched, task_type_pair,
                              task_subtype_stars_feedback, flags, 0, ci, cj);

#ifdef EXTRA_STAR_LOOPS_1
        t_star_prep1 = scheduler_addtask(
            sched, task_type_pair, task_subtype_stars_prep1, flags, 0, ci, cj);
#endif
#ifdef EXTRA_STAR_LOOPS_2
        t_star_prep2 = scheduler_addtask(
            sched, task_type_pair, task_subtype_stars_prep2, flags, 0, ci, cj);
#endif
#ifdef EXTRA_STAR_LOOPS_3
        t_star_prep3 = scheduler_addtask(
            sched, task_type_pair, task_subtype_stars_prep3, flags, 0, ci, cj);
#endif
#ifdef EXTRA_STAR_LOOPS_4
        t_star_prep4 = scheduler_addtask(
            sched, task_type_pair, task_subtype_stars_prep4, flags, 0, ci, cj);
#endif
      }

      /* The sink tasks */
      if (with_sink) {
        t_sink_density = scheduler_addtask(
            sched, task_type_pair, task_subtype_sink_density, flags, 0, ci, cj);
        t_sink_swallow = scheduler_addtask(
            sched, task_type_pair, task_subtype_sink_swallow, flags, 0, ci, cj);
        t_sink_do_sink_swallow = scheduler_addtask(
            sched, task_type_pair, task_subtype_sink_do_sink_swallow, flags, 0,
            ci, cj);
        t_sink_do_gas_swallow = scheduler_addtask(
            sched, task_type_pair, task_subtype_sink_do_gas_swallow, flags, 0,
            ci, cj);
        if (with_sink_formation_gas) {
          t_sink_formation_gas = scheduler_addtask(
              sched, task_type_pair, task_subtype_sink_formation_gas, flags, 0,
              ci, cj);
          t_sink_formation_sink = scheduler_addtask(
              sched, task_type_pair, task_subtype_sink_formation_sink, flags, 0,
              ci, cj);

          /* Sort both cells, also a foreign one, as for the density. */
          scheduler_addunlock(sched, ci->hydro.super->hydro.sorts,
                              t_sink_formation_gas);
          if (ci->hydro.super != cj->hydro.super)
            scheduler_addunlock(sched, cj->hydro.super->hydro.sorts,
                                t_sink_formation_gas);
        }
      }

      /* The black hole feedback tasks */
      if (with_black_holes && (bcount_i > 0 || bcount_j > 0)) {
        t_bh_density = scheduler_addtask(
            sched, task_type_pair, task_subtype_bh_density, flags, 0, ci, cj);
        t_bh_swallow = scheduler_addtask(
            sched, task_type_pair, task_subtype_bh_swallow, flags, 0, ci, cj);
        t_do_gas_swallow =
            scheduler_addtask(sched, task_type_pair,
                              task_subtype_do_gas_swallow, flags, 0, ci, cj);
        t_do_bh_swallow =
            scheduler_addtask(sched, task_type_pair, task_subtype_do_bh_swallow,
                              flags, 0, ci, cj);
        t_bh_feedback = scheduler_addtask(
            sched, task_type_pair, task_subtype_bh_feedback, flags, 0, ci, cj);
      }

      if (with_rt) {
        t_rt_gradient = scheduler_addtask(
            sched, task_type_pair, task_subtype_rt_gradient, flags, 0, ci, cj);
        t_rt_transport = scheduler_addtask(
            sched, task_type_pair, task_subtype_rt_transport, flags, 0, ci, cj);
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION
        /* The order of operations for an inactive local cell interacting
         * with an active foreign cell is not guaranteed because the gradient
         * iact loops don't exist in that case. So we need an explicit
         * dependency here to have sorted cells. */

        /* Make all force tasks depend on the sorts */
        if (ci->hydro.super->rt.rt_sorts != NULL)
          scheduler_addunlock(sched, ci->hydro.super->rt.rt_sorts,
                              t_rt_transport);
        if (ci->hydro.super != cj->hydro.super) {
          if (cj->hydro.super->rt.rt_sorts != NULL)
            scheduler_addunlock(sched, cj->hydro.super->rt.rt_sorts,
                                t_rt_transport);
        }
        /* We need to ensure that a local inactive cell is sorted before
         * the interaction in the transport loop. Local cells don't have
         * an rt_sort task. */
        if (ci->hydro.super->hydro.sorts != NULL)
          scheduler_addunlock(sched, ci->hydro.super->hydro.sorts,
                              t_rt_transport);
        if ((ci->hydro.super != cj->hydro.super) &&
            (cj->hydro.super->hydro.sorts != NULL))
          scheduler_addunlock(sched, cj->hydro.super->hydro.sorts,
                              t_rt_transport);
#endif
      }

      engine_addlink(e, &ci->hydro.force, t_force);
      engine_addlink(e, &cj->hydro.force, t_force);
      if (with_timestep_limiter) {
        engine_addlink(e, &ci->hydro.limiter, t_limiter);
        engine_addlink(e, &cj->hydro.limiter, t_limiter);
      }
      if (with_feedback) {
        engine_addlink(e, &ci->stars.density, t_star_pair_density);
        engine_addlink(e, &cj->stars.density, t_star_pair_density);
        engine_addlink(e, &ci->stars.feedback, t_star_feedback);
        engine_addlink(e, &cj->stars.feedback, t_star_feedback);
#ifdef EXTRA_STAR_LOOPS_1
        engine_addlink(e, &ci->stars.prepare1, t_star_prep1);
        engine_addlink(e, &cj->stars.prepare1, t_star_prep1);
#endif
#ifdef EXTRA_STAR_LOOPS_2
        engine_addlink(e, &ci->stars.prepare2, t_star_prep2);
        engine_addlink(e, &cj->stars.prepare2, t_star_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
        engine_addlink(e, &ci->stars.prepare3, t_star_prep3);
        engine_addlink(e, &cj->stars.prepare3, t_star_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
        engine_addlink(e, &ci->stars.prepare4, t_star_prep4);
        engine_addlink(e, &cj->stars.prepare4, t_star_prep4);
#endif
      }
      if (with_sink) {
        engine_addlink(e, &ci->sinks.density, t_sink_density);
        engine_addlink(e, &cj->sinks.density, t_sink_density);
        engine_addlink(e, &ci->sinks.swallow, t_sink_swallow);
        engine_addlink(e, &cj->sinks.swallow, t_sink_swallow);
        engine_addlink(e, &ci->sinks.do_sink_swallow, t_sink_do_sink_swallow);
        engine_addlink(e, &cj->sinks.do_sink_swallow, t_sink_do_sink_swallow);
        engine_addlink(e, &ci->sinks.do_gas_swallow, t_sink_do_gas_swallow);
        engine_addlink(e, &cj->sinks.do_gas_swallow, t_sink_do_gas_swallow);
        if (with_sink_formation_gas) {
          engine_addlink(e, &ci->sinks.formation_gas, t_sink_formation_gas);
          engine_addlink(e, &cj->sinks.formation_gas, t_sink_formation_gas);
          engine_addlink(e, &ci->sinks.formation_sink, t_sink_formation_sink);
          engine_addlink(e, &cj->sinks.formation_sink, t_sink_formation_sink);
        }
      }
      if (with_black_holes && (bcount_i > 0 || bcount_j > 0)) {
        engine_addlink(e, &ci->black_holes.density, t_bh_density);
        engine_addlink(e, &cj->black_holes.density, t_bh_density);
        engine_addlink(e, &ci->black_holes.swallow, t_bh_swallow);
        engine_addlink(e, &cj->black_holes.swallow, t_bh_swallow);
        engine_addlink(e, &ci->black_holes.do_gas_swallow, t_do_gas_swallow);
        engine_addlink(e, &cj->black_holes.do_gas_swallow, t_do_gas_swallow);
        engine_addlink(e, &ci->black_holes.do_bh_swallow, t_do_bh_swallow);
        engine_addlink(e, &cj->black_holes.do_bh_swallow, t_do_bh_swallow);
        engine_addlink(e, &ci->black_holes.feedback, t_bh_feedback);
        engine_addlink(e, &cj->black_holes.feedback, t_bh_feedback);
      }
      if (with_rt) {
        engine_addlink(e, &ci->rt.rt_gradient, t_rt_gradient);
        engine_addlink(e, &cj->rt.rt_gradient, t_rt_gradient);
        engine_addlink(e, &ci->rt.rt_transport, t_rt_transport);
        engine_addlink(e, &cj->rt.rt_transport, t_rt_transport);
      }

#ifdef EXTRA_HYDRO_LOOP

      /* Start by constructing the task for the second and third hydro loop */
      t_gradient = scheduler_addtask(sched, task_type_pair,
                                     task_subtype_gradient, flags, 0, ci, cj);

      /* Add the link between the new loop and both cells */
      engine_addlink(e, &ci->hydro.gradient, t_gradient);
      engine_addlink(e, &cj->hydro.gradient, t_gradient);

      /* Now, build all the dependencies for the hydro for the cells */
      /* that are local and are not descendant of the same super_hydro-cells
       */
      if (ci->nodeID == nodeID) {
        engine_make_hydro_loops_dependencies(sched, t, t_gradient, t_force,
                                             t_limiter, ci, with_cooling,
                                             with_timestep_limiter);
      }
      if ((cj->nodeID == nodeID) && (ci->hydro.super != cj->hydro.super)) {
        engine_make_hydro_loops_dependencies(sched, t, t_gradient, t_force,
                                             t_limiter, cj, with_cooling,
                                             with_timestep_limiter);
      }

      /* The flux prep data of a foreign particle come with their own
         message, after the chemistry flux ghost of its rank
         (engine_addtasks_send_hydro()). */
      if (with_chemistry_flux_prep)
        engine_make_chemistry_flux_prep_task(e, ci, cj, flags, t_force);
#else

      /* Now, build all the dependencies for the hydro for the cells */
      /* that are local and are not descendant of the same super_hydro-cells
       */
      if (ci->nodeID == nodeID) {
        engine_make_hydro_loops_dependencies(sched, t, t_force, t_limiter, ci,
                                             with_cooling,
                                             with_timestep_limiter);
      }
      if ((cj->nodeID == nodeID) && (ci->hydro.super != cj->hydro.super)) {
        engine_make_hydro_loops_dependencies(sched, t, t_force, t_limiter, cj,
                                             with_cooling,
                                             with_timestep_limiter);
      }
#endif

      if (with_feedback) {
        scheduler_addunlock(sched, ci->hydro.super->hydro.sorts,
                            t_star_pair_density);
        if (ci->hydro.super != cj->hydro.super) {
          scheduler_addunlock(sched, cj->hydro.super->hydro.sorts,
                              t_star_pair_density);
        }
      }

      if (with_rt) {
        scheduler_addunlock(sched, ci->hydro.super->hydro.sorts, t_rt_gradient);
        if (ci->hydro.super != cj->hydro.super) {
          scheduler_addunlock(sched, cj->hydro.super->hydro.sorts,
                              t_rt_gradient);
        }
      }

      if (ci->nodeID == nodeID) {
        scheduler_addunlock(sched, t_force, ci->hydro.super->hydro.end_force);

        if (with_feedback) {

          if (with_cooling)
            scheduler_addunlock(sched, ci->hydro.super->hydro.cooling_out,
                                t_star_pair_density);

          scheduler_addunlock(sched, ci->hydro.super->stars.sorts,
                              t_star_pair_density);
          scheduler_addunlock(sched, ci->hydro.super->stars.drift,
                              t_star_pair_density);
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                              t_star_pair_density);
          scheduler_addunlock(sched, ci->hydro.super->stars.stars_in,
                              t_star_pair_density);
          scheduler_addunlock(sched, t_star_pair_density,
                              ci->hydro.super->stars.ghost_in);

          engine_make_feedback_loops_dependencies(sched, ci,
#ifdef EXTRA_STAR_LOOPS_1
                                                  t_star_prep1,
#endif
#ifdef EXTRA_STAR_LOOPS_2
                                                  t_star_prep2,
#endif
#ifdef EXTRA_STAR_LOOPS_3
                                                  t_star_prep3,
#endif
#ifdef EXTRA_STAR_LOOPS_4
                                                  t_star_prep4,
#endif
                                                  t_star_feedback);
        }

        if (with_sink) {

          /* Sink density */
          scheduler_addunlock(sched, ci->hydro.super->sinks.drift,
                              t_sink_density);
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                              t_sink_density);
          scheduler_addunlock(sched, ci->hydro.super->sinks.sink_in,
                              t_sink_density);
          scheduler_addunlock(sched, t_sink_density,
                              ci->hydro.super->sinks.density_ghost);

          /* Do the sink_swallow */
          scheduler_addunlock(sched, ci->hydro.super->sinks.density_ghost,
                              t_sink_swallow);
          scheduler_addunlock(sched, t_sink_swallow,
                              ci->hydro.super->sinks.sink_ghost1);

          /* Do the sink_do_gas_swallow */
          scheduler_addunlock(sched, ci->hydro.super->sinks.sink_ghost1,
                              t_sink_do_gas_swallow);
          scheduler_addunlock(sched, t_sink_do_gas_swallow,
                              ci->hydro.super->sinks.sink_ghost2);

          /* Do the sink_do_sink_swallow */
          scheduler_addunlock(sched, ci->hydro.super->sinks.sink_ghost2,
                              t_sink_do_sink_swallow);
          scheduler_addunlock(sched, t_sink_do_sink_swallow,
                              ci->hydro.super->sinks.sink_out);

          /* Sink formation gas preparation (gas-gas loop), ci side. */
          if (with_sink_formation_gas) {
            scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                                t_sink_formation_gas);
            scheduler_addunlock(sched, ci->hydro.super->sinks.prep_ghost_in,
                                t_sink_formation_gas);
            scheduler_addunlock(sched, t_sink_formation_gas,
                                ci->hydro.super->sinks.prep_ghost_out);

            /* Gas-sink overlap loop, ci side. Own ghost tasks, see the self
               task above. The sort dependency is not needed by this loop
               for now. */
            scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                                t_sink_formation_sink);
            scheduler_addunlock(sched, ci->hydro.super->sinks.drift,
                                t_sink_formation_sink);
            scheduler_addunlock(sched, ci->hydro.super->hydro.sorts,
                                t_sink_formation_sink);
            scheduler_addunlock(sched,
                                ci->hydro.super->sinks.prep_ghost_in_sink,
                                t_sink_formation_sink);
            scheduler_addunlock(sched, t_sink_formation_sink,
                                ci->hydro.super->sinks.prep_ghost_out_sink);
          }
        }

        if (with_black_holes && (bcount_i > 0 || bcount_j > 0)) {

          if (with_cooling)
            scheduler_addunlock(sched, ci->hydro.super->hydro.cooling_out,
                                t_bh_density);

          /* BH smoothing-length convergence and swallow marking must see
           * the gas field after sinks have removed their share, not before.
           * Sink gas removal is committed by sink_ghost2 (no need to wait
           * for the later sink-sink merger step too). */
          if (with_sink)
            scheduler_addunlock(sched, ci->hydro.super->sinks.sink_ghost2,
                                t_bh_density);

          scheduler_addunlock(sched, ci->hydro.super->black_holes.drift,
                              t_bh_density);
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                              t_bh_density);
          scheduler_addunlock(
              sched, ci->hydro.super->black_holes.black_holes_in, t_bh_density);
          scheduler_addunlock(sched, t_bh_density,
                              ci->hydro.super->black_holes.density_ghost);

          scheduler_addunlock(sched, ci->hydro.super->black_holes.density_ghost,
                              t_bh_swallow);
          scheduler_addunlock(sched, t_bh_swallow,
                              ci->hydro.super->black_holes.swallow_ghost_1);

          scheduler_addunlock(sched,
                              ci->hydro.super->black_holes.swallow_ghost_1,
                              t_do_gas_swallow);
          scheduler_addunlock(sched, t_do_gas_swallow,
                              ci->hydro.super->black_holes.swallow_ghost_2);

          scheduler_addunlock(sched,
                              ci->hydro.super->black_holes.swallow_ghost_2,
                              t_do_bh_swallow);
          scheduler_addunlock(sched, t_do_bh_swallow,
                              ci->hydro.super->black_holes.swallow_ghost_3);

          scheduler_addunlock(sched,
                              ci->hydro.super->black_holes.swallow_ghost_3,
                              t_bh_feedback);
          scheduler_addunlock(sched, t_bh_feedback,
                              ci->hydro.super->black_holes.black_holes_out);
        }

        if (with_timestep_limiter) {
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift, t_limiter);
          scheduler_addunlock(sched, ci->super->timestep, t_limiter);
          scheduler_addunlock(sched, t_limiter, ci->super->kick1);
          scheduler_addunlock(sched, t_limiter, ci->super->timestep_limiter);
        }

        if (with_timestep_sync && with_feedback) {
          scheduler_addunlock(sched, t_star_feedback, ci->super->timestep_sync);
        }
        if (with_timestep_sync && with_black_holes &&
            (bcount_i > 0 || bcount_j > 0)) {
          scheduler_addunlock(sched, t_bh_feedback, ci->super->timestep_sync);
        }

        if (with_rt) {
          scheduler_addunlock(sched, ci->hydro.super->hydro.drift,
                              t_rt_gradient);
          scheduler_addunlock(sched, ci->hydro.super->rt.rt_ghost1,
                              t_rt_gradient);
          scheduler_addunlock(sched, t_rt_gradient,
                              ci->hydro.super->rt.rt_ghost2);
          scheduler_addunlock(sched, ci->hydro.super->rt.rt_ghost2,
                              t_rt_transport);
          scheduler_addunlock(sched, t_rt_transport,
                              ci->hydro.super->rt.rt_transport_out);
        }
      } else /* ci->nodeID != nodeID */ {

        if (with_feedback) {
          /* The feedback task always depends on the sorts. */
          scheduler_addunlock(sched, ci->hydro.super->stars.sorts,
                              t_star_feedback);

          /* If we have extra loops, the sort must also unlock the chain's
             entry point. This ensures the first loop doesn't start before the
             sorting is finished. */
#ifdef EXTRA_STAR_LOOPS_1
          scheduler_addunlock(sched, ci->hydro.super->stars.sorts,
                              t_star_prep1);
#elif defined(EXTRA_STAR_LOOPS_2)
          scheduler_addunlock(sched, ci->hydro.super->stars.sorts,
                              t_star_prep2);
#elif defined(EXTRA_STAR_LOOPS_3)
          scheduler_addunlock(sched, ci->hydro.super->stars.sorts,
                              t_star_prep3);
#elif defined(EXTRA_STAR_LOOPS_4)
          scheduler_addunlock(sched, ci->hydro.super->stars.sorts,
                              t_star_prep4);
#endif
        }
        if (with_sink) {
          scheduler_addunlock(sched, t_sink_swallow,
                              ci->hydro.super->sinks.sink_ghost1);
        }
        if (with_black_holes && (bcount_i > 0 || bcount_j > 0)) {

          scheduler_addunlock(sched, t_bh_swallow,
                              ci->hydro.super->black_holes.swallow_ghost_1);
        }
      }

      if (cj->nodeID == nodeID) {

        if (ci->hydro.super != cj->hydro.super) {

          scheduler_addunlock(sched, t_force, cj->hydro.super->hydro.end_force);

          if (with_feedback) {

            if (with_cooling)
              scheduler_addunlock(sched, cj->hydro.super->hydro.cooling_out,
                                  t_star_pair_density);

            scheduler_addunlock(sched, cj->hydro.super->stars.sorts,
                                t_star_pair_density);
            scheduler_addunlock(sched, cj->hydro.super->stars.drift,
                                t_star_pair_density);
            scheduler_addunlock(sched, cj->hydro.super->hydro.drift,
                                t_star_pair_density);
            scheduler_addunlock(sched, cj->hydro.super->stars.stars_in,
                                t_star_pair_density);
            scheduler_addunlock(sched, t_star_pair_density,
                                cj->hydro.super->stars.ghost_in);

            engine_make_feedback_loops_dependencies(sched, cj,
#ifdef EXTRA_STAR_LOOPS_1
                                                    t_star_prep1,
#endif
#ifdef EXTRA_STAR_LOOPS_2
                                                    t_star_prep2,
#endif
#ifdef EXTRA_STAR_LOOPS_3
                                                    t_star_prep3,
#endif
#ifdef EXTRA_STAR_LOOPS_4
                                                    t_star_prep4,
#endif
                                                    t_star_feedback);
          }

          if (with_sink) {

            /* Sink density */
            scheduler_addunlock(sched, cj->hydro.super->sinks.drift,
                                t_sink_density);
            scheduler_addunlock(sched, cj->hydro.super->hydro.drift,
                                t_sink_density);
            scheduler_addunlock(sched, cj->hydro.super->sinks.sink_in,
                                t_sink_density);
            scheduler_addunlock(sched, t_sink_density,
                                cj->hydro.super->sinks.density_ghost);

            /* Do the sink_swallow */
            scheduler_addunlock(sched, cj->hydro.super->sinks.density_ghost,
                                t_sink_swallow);
            scheduler_addunlock(sched, t_sink_swallow,
                                cj->hydro.super->sinks.sink_ghost1);

            /* Do the sink_do_gas_swallow */
            scheduler_addunlock(sched, cj->hydro.super->sinks.sink_ghost1,
                                t_sink_do_gas_swallow);
            scheduler_addunlock(sched, t_sink_do_gas_swallow,
                                cj->hydro.super->sinks.sink_ghost2);

            /* Do the sink_do_sink_swallow */
            scheduler_addunlock(sched, cj->hydro.super->sinks.sink_ghost2,
                                t_sink_do_sink_swallow);
            scheduler_addunlock(sched, t_sink_do_sink_swallow,
                                cj->hydro.super->sinks.sink_out);

            /* Sink formation gas preparation (gas-gas loop), cj side. */
            if (with_sink_formation_gas) {
              scheduler_addunlock(sched, cj->hydro.super->hydro.drift,
                                  t_sink_formation_gas);
              scheduler_addunlock(sched, cj->hydro.super->sinks.prep_ghost_in,
                                  t_sink_formation_gas);
              scheduler_addunlock(sched, t_sink_formation_gas,
                                  cj->hydro.super->sinks.prep_ghost_out);

              /* Gas-sink overlap loop, cj side. Own ghost tasks, see the self
                 task above. The sort dependency is not needed by this loop
                 for now. */
              scheduler_addunlock(sched, cj->hydro.super->hydro.drift,
                                  t_sink_formation_sink);
              scheduler_addunlock(sched, cj->hydro.super->sinks.drift,
                                  t_sink_formation_sink);
              scheduler_addunlock(sched, cj->hydro.super->hydro.sorts,
                                  t_sink_formation_sink);
              scheduler_addunlock(sched,
                                  cj->hydro.super->sinks.prep_ghost_in_sink,
                                  t_sink_formation_sink);
              scheduler_addunlock(sched, t_sink_formation_sink,
                                  cj->hydro.super->sinks.prep_ghost_out_sink);
            }
          }

          if (with_black_holes && (bcount_i > 0 || bcount_j > 0)) {

            if (with_cooling)
              scheduler_addunlock(sched, cj->hydro.super->hydro.cooling_out,
                                  t_bh_density);

            /* BH smoothing-length convergence and swallow marking must see
             * the gas field after sinks have removed their share, not
             * before. Sink gas removal is committed by sink_ghost2 (no need
             * to wait for the later sink-sink merger step too). */
            if (with_sink)
              scheduler_addunlock(sched, cj->hydro.super->sinks.sink_ghost2,
                                  t_bh_density);

            scheduler_addunlock(sched, cj->hydro.super->black_holes.drift,
                                t_bh_density);
            scheduler_addunlock(sched, cj->hydro.super->hydro.drift,
                                t_bh_density);
            scheduler_addunlock(sched,
                                cj->hydro.super->black_holes.black_holes_in,
                                t_bh_density);
            scheduler_addunlock(sched, t_bh_density,
                                cj->hydro.super->black_holes.density_ghost);

            scheduler_addunlock(sched,
                                cj->hydro.super->black_holes.density_ghost,
                                t_bh_swallow);
            scheduler_addunlock(sched, t_bh_swallow,
                                cj->hydro.super->black_holes.swallow_ghost_1);

            scheduler_addunlock(sched,
                                cj->hydro.super->black_holes.swallow_ghost_1,
                                t_do_gas_swallow);
            scheduler_addunlock(sched, t_do_gas_swallow,
                                cj->hydro.super->black_holes.swallow_ghost_2);

            scheduler_addunlock(sched,
                                cj->hydro.super->black_holes.swallow_ghost_2,
                                t_do_bh_swallow);
            scheduler_addunlock(sched, t_do_bh_swallow,
                                cj->hydro.super->black_holes.swallow_ghost_3);

            scheduler_addunlock(sched,
                                cj->hydro.super->black_holes.swallow_ghost_3,
                                t_bh_feedback);
            scheduler_addunlock(sched, t_bh_feedback,
                                cj->hydro.super->black_holes.black_holes_out);
          }
          if (with_rt) {
            scheduler_addunlock(sched, cj->hydro.super->hydro.drift,
                                t_rt_gradient);
            scheduler_addunlock(sched, cj->hydro.super->rt.rt_ghost1,
                                t_rt_gradient);
            scheduler_addunlock(sched, t_rt_gradient,
                                cj->hydro.super->rt.rt_ghost2);
            scheduler_addunlock(sched, cj->hydro.super->rt.rt_ghost2,
                                t_rt_transport);
            scheduler_addunlock(sched, t_rt_transport,
                                cj->hydro.super->rt.rt_transport_out);
          }

          if (with_timestep_limiter) {
            scheduler_addunlock(sched, cj->hydro.super->hydro.drift, t_limiter);
          }
        }

        if (ci->super != cj->super) {

          if (with_timestep_limiter) {
            scheduler_addunlock(sched, cj->super->timestep, t_limiter);
            scheduler_addunlock(sched, t_limiter, cj->super->kick1);
            scheduler_addunlock(sched, t_limiter, cj->super->timestep_limiter);
          }

          if (with_timestep_sync && with_feedback) {
            scheduler_addunlock(sched, t_star_feedback,
                                cj->super->timestep_sync);
          }
          if (with_timestep_sync && with_black_holes &&
              (bcount_i > 0 || bcount_j > 0)) {
            scheduler_addunlock(sched, t_bh_feedback, cj->super->timestep_sync);
          }
        }
      } else /* cj->nodeID != nodeID */ {
        if (with_feedback) {
          /* The feedback task always depends on the sorts. */
          scheduler_addunlock(sched, cj->hydro.super->stars.sorts,
                              t_star_feedback);

          /* If we have extra loops, the sort must also unlock the chain's
             entry point. This ensures the first loop doesn't start before the
             sorting is finished. */
#ifdef EXTRA_STAR_LOOPS_1
          scheduler_addunlock(sched, cj->hydro.super->stars.sorts,
                              t_star_prep1);
#elif defined(EXTRA_STAR_LOOPS_2)
          scheduler_addunlock(sched, cj->hydro.super->stars.sorts,
                              t_star_prep2);
#elif defined(EXTRA_STAR_LOOPS_3)
          scheduler_addunlock(sched, cj->hydro.super->stars.sorts,
                              t_star_prep3);
#elif defined(EXTRA_STAR_LOOPS_4)
          scheduler_addunlock(sched, cj->hydro.super->stars.sorts,
                              t_star_prep4);
#endif
        }

        if (with_sink) {
          scheduler_addunlock(sched, t_sink_swallow,
                              cj->hydro.super->sinks.sink_ghost1);
        }

        if (with_black_holes && (bcount_i > 0 || bcount_j > 0)) {
          scheduler_addunlock(sched, t_bh_swallow,
                              cj->hydro.super->black_holes.swallow_ghost_1);
        }
      }
    }
  }
}

#ifdef IONIZATION_FEEDBACK_LOOP
/**
 * @brief Wire the drift/sort/cooling/feedback dependencies of a radiation
 * task to EVERY hydro.super cell beneath @p c.
 *
 * A radiation_in/out task lives at radiation_level, which may sit ABOVE
 * hydro.super (radiation coarsens independently of hydro -- see
 * cell_can_split_pair_radiation_subgrid_task). Its single
 * hii_ionization_feedback task reads+writes gas across the whole subtree,
 * so it must depend on the drift/sorts/cooling_out/stars.drift/
 * feedback_ghost of every hydro.super it covers, and its radiation_out
 * must unlock every covered stars_out. This recurses down until it hits a
 * cell that is itself covered by a single hydro.super (c->hydro.super !=
 * NULL, i.e. c is at or below that super -- its whole subtree shares it),
 * or descends further when c is a strict ancestor of several supers
 * (c->hydro.super == NULL). Each super is visited exactly once (disjoint
 * subtrees), so no duplicate unlocks are produced.
 *
 * @param sched The #scheduler.
 * @param c The cell whose covered hydro.supers to wire (ci or cj of the task).
 * @param t_in The radiation_in task (gets unlocked by the super's tasks).
 * @param t_out The radiation_out task (unlocks the super's stars_out).
 * @param with_cooling Whether the cooling policy is active.
 */
static void engine_radiation_wire_super_deps(struct scheduler *sched,
                                             struct cell *c, struct task *t_in,
                                             struct task *t_out,
                                             const int with_cooling) {
  if (c->hydro.super != NULL) {
    /* c is covered by a single hydro.super: wire it and stop. */
    struct cell *super = c->hydro.super;
    scheduler_addunlock(sched, super->hydro.drift, t_in);
    scheduler_addunlock(sched, super->hydro.sorts, t_in);
    if (with_cooling)
      scheduler_addunlock(sched, super->hydro.cooling_out, t_in);
    scheduler_addunlock(sched, super->stars.drift, t_in);
    scheduler_addunlock(sched, super->stars.feedback_ghost, t_in);
    scheduler_addunlock(sched, t_out, super->stars.stars_out);
    return;
  }
  /* c is a strict ancestor of several supers: recurse to each. */
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      engine_radiation_wire_super_deps(sched, c->progeny[k], t_in, t_out,
                                       with_cooling);
}

/**
 * @brief Sorts-only mirror of #engine_radiation_wire_super_deps, for the
 * foreign side of a radiation_in pair (ci or cj not local to this rank).
 *
 * The foreign owner is responsible for its own drift/cooling/feedback_ghost
 * ordering; this rank only needs @p c's sorted gas current before @p t
 * reads it, hence sorts-only rather than the full super-deps set.
 *
 * NULL-safe like #engine_radiation_wire_super_deps: @p c's hydro.super can
 * be NULL when its radiation_level cell sits above its own hydro.super, in
 * which case this recurses into progeny instead of dereferencing NULL.
 *
 * @param sched The #scheduler.
 * @param c The cell whose covered hydro.supers to wire (ci or cj of the
 * task).
 * @param t The radiation_in task (gets unlocked by each super's sorts).
 */
static void engine_radiation_wire_super_sorts_only(struct scheduler *sched,
                                                   struct cell *c,
                                                   struct task *t) {
  if (c->hydro.super != NULL) {
    scheduler_addunlock(sched, c->hydro.super->hydro.sorts, t);
    return;
  }
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      engine_radiation_wire_super_sorts_only(sched, c->progeny[k], t);
}
#endif /* IONIZATION_FEEDBACK_LOOP */

/**
 * @brief Duplicates the first hydro loop and construct all the
 * dependencies for the hydro part
 *
 * This is done by looping over all the previously constructed tasks
 * and adding another task involving the same cells but this time
 * corresponding to the second hydro loop over neighbours.
 * With all the relevant tasks for a given cell available, we construct
 * all the dependencies for that cell.
 */
void engine_make_extra_radiationloop_tasks_mapper(void *map_data,
                                                  int num_elements,
                                                  void *extra_data) {
#ifdef IONIZATION_FEEDBACK_LOOP
  struct engine *e = (struct engine *)extra_data;
  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;
  const int with_cooling = (e->policy & engine_policy_cooling);
  const int with_timestep_sync = (e->policy & engine_policy_timestep_sync);
  const int with_feedback = (e->policy & engine_policy_feedback);

  struct task *t_star_radiation_out = NULL;

  for (int ind = 0; ind < num_elements; ind++) {

    struct task *t = &((struct task *)map_data)[ind];
    const enum task_types t_type = t->type;
    const enum task_subtypes t_subtype = t->subtype;
    const long long flags = t->flags;
    struct cell *const ci = t->ci;
    struct cell *const cj = t->cj;

    /* Escape early */
    if (t->type == task_type_none) continue;
    if (t->type == task_type_stars_resort) continue;
    if (t->type == task_type_star_formation) continue;
    if (t->type == task_type_star_formation_sink) continue;
    if (t->type == task_type_sink_formation) continue;
    if (t->subtype == task_subtype_density) continue;

    /* Self interaction? */
    if (t_type == task_type_self &&
        t_subtype == task_subtype_stars_radiation_in) {

      t_star_radiation_out = scheduler_addtask(sched, task_type_self,
                                               task_subtype_stars_radiation_out,
                                               flags, 1, ci, NULL);

      /* Add the link between the new loop and the cell */
      engine_addlink(e, &ci->stars.radiation_out, t_star_radiation_out);

      /* Wire drift/sorts/cooling_out/stars.drift/feedback_ghost -> t and
       * t_out -> stars_out for EVERY hydro.super beneath ci (ci is the
       * radiation_level cell, which may sit above hydro.super). */
      engine_radiation_wire_super_deps(sched, ci, t, t_star_radiation_out,
                                       with_cooling);

      scheduler_addunlock(
          sched, t, ci->stars.radiation_level->stars.hii_ionization_feedback);

      scheduler_addunlock(
          sched, ci->stars.radiation_level->stars.hii_ionization_feedback,
          t_star_radiation_out);

      /* timestep_sync lives at ci->super (the main super, always an
       * ancestor-or-self of radiation_level -> non-NULL), so it stays
       * wired once here rather than per hydro.super. */
      if (with_timestep_sync) {
        scheduler_addunlock(sched, t_star_radiation_out,
                            ci->super->timestep_sync);
      }
    }

    /* Otherwise, pair interaction? */
    else if (t_type == task_type_pair &&
             t_subtype == task_subtype_stars_radiation_in) {

      t_star_radiation_out =
          scheduler_addtask(sched, task_type_pair,
                            task_subtype_stars_radiation_out, flags, 1, ci, cj);

      /* Add the link between the new loop and the cell */
      engine_addlink(e, &ci->stars.radiation_out, t_star_radiation_out);
      engine_addlink(e, &cj->stars.radiation_out, t_star_radiation_out);

#ifdef SWIFT_DEBUG_CHECKS
      /* Invariant: a radiation_in PAIR must connect two DISTINCT
       * radiation_level regions -- ci and cj may sit at DIFFERENT depths
       * (asymmetric pair, scheduler_splittask_radiation_subgrid()), the
       * check only requires the two cells themselves to differ. If ci and cj
       * share a radiation_level, both sides below wire the SAME
       * hii_ionization_feedback / drift tasks -> duplicate unlocks
       * (otherwise only caught cryptically, and late, in
       * scheduler_set_unlocks). This fires the moment a radiation pair is left
       * below radiation_level -- e.g. an intra-cell sub-pair, or a neighbour
       * pair split past where the self task stopped. */
      if (ci->stars.radiation_level == cj->stars.radiation_level)
        error(
            "radiation_in pair shares radiation_level (depth %d): "
            "ci depth=%d cj depth=%d",
            ci->stars.radiation_level->depth, ci->depth, cj->depth);
#endif

      /* ci and cj are distinct radiation_level cells with disjoint
       * subtrees, so the per-hydro.super wiring for each side never
       * produces duplicate unlocks. Each side is wired only if local. */
      if (ci->nodeID == nodeID) {

        /* drift/sorts/cooling_out/stars.drift/feedback_ghost -> t and
         * t_out -> stars_out, for every hydro.super beneath ci. */
        engine_radiation_wire_super_deps(sched, ci, t, t_star_radiation_out,
                                         with_cooling);

        scheduler_addunlock(
            sched, t, ci->stars.radiation_level->stars.hii_ionization_feedback);

        scheduler_addunlock(
            sched, ci->stars.radiation_level->stars.hii_ionization_feedback,
            t_star_radiation_out);

        if (with_timestep_sync) {
          scheduler_addunlock(sched, t_star_radiation_out,
                              ci->super->timestep_sync);
        }

      } else /* ci->nodeID != nodeID (foreign side under MPI) */ {

        engine_radiation_wire_super_sorts_only(sched, ci, t);
      }

      if (cj->nodeID == nodeID) {

        engine_radiation_wire_super_deps(sched, cj, t, t_star_radiation_out,
                                         with_cooling);

        scheduler_addunlock(
            sched, t, cj->stars.radiation_level->stars.hii_ionization_feedback);

        scheduler_addunlock(
            sched, cj->stars.radiation_level->stars.hii_ionization_feedback,
            t_star_radiation_out);

        if (ci->super != cj->super) {
          if (with_timestep_sync) {
            scheduler_addunlock(sched, t_star_radiation_out,
                                cj->super->timestep_sync);
          }
        }
      } else /* cj->nodeID != nodeID (foreign side under MPI) */ {
        if (with_feedback) {
          engine_radiation_wire_super_sorts_only(sched, cj, t);
        }
      }
    }
  }
#endif
}

/**
 * @brief Constructs the top-level pair tasks for the first hydro loop over
 * neighbours
 *
 * Here we construct all the tasks for all possible neighbouring non-empty
 * local cells in the hierarchy. No dependencies are being added thus far.
 * Additional loop over neighbours can later be added by simply duplicating
 * all the tasks created by this function.
 *
 * In the zoom case we only consider zoom cells and periodicity is ignored
 * since the zoom region is never periodic.
 *
 * @param map_data Offset of first two indices disguised as a pointer.
 * @param num_elements Number of cells to traverse.
 * @param extra_data The #engine.
 */
void engine_make_hydroloop_tasks_mapper(void *map_data, int num_elements,
                                        void *extra_data) {

  /* Extract the engine pointer. */
  struct engine *e = (struct engine *)extra_data;
  const int periodic = !e->s->with_zoom_region ? e->s->periodic : 0;
  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_sinks = (e->policy & engine_policy_sinks);
  const int with_black_holes = (e->policy & engine_policy_black_holes);

  struct space *s = e->s;
  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;
  const int *cdim = !s->with_zoom_region ? s->cdim : s->zoom_props->cdim;
  struct cell *cells = s->cells_top;

  /* Loop through the elements, which are just byte offsets from NULL. */
  for (int ind = 0; ind < num_elements; ind++) {

    /* Get the cell index. */
    const int cid = (size_t)(map_data) + ind;

    /* Integer indices of the cell in the top-level grid */
    const int i = cid / (cdim[1] * cdim[2]);
    const int j = (cid / cdim[2]) % cdim[1];
    const int k = cid % cdim[2];

    /* Get the cell */
    struct cell *ci = &cells[cid];

    /* Skip cells without hydro or star particles */
    if ((ci->hydro.count == 0) && (!with_stars || ci->stars.count == 0) &&
        (!with_sinks || ci->sinks.count == 0) &&
        (!with_black_holes || ci->black_holes.count == 0))
      continue;

    /* If the cell is local build a self-interaction */
    if (ci->nodeID == nodeID) {
      scheduler_addtask(sched, task_type_self, task_subtype_density, 0, 0, ci,
                        NULL);
    }

    /* Now loop over all the neighbours of this cell */
    for (int ii = -1; ii < 2; ii++) {
      int iii = i + ii;
      if (!periodic && (iii < 0 || iii >= cdim[0])) continue;
      iii = (iii + cdim[0]) % cdim[0];
      for (int jj = -1; jj < 2; jj++) {
        int jjj = j + jj;
        if (!periodic && (jjj < 0 || jjj >= cdim[1])) continue;
        jjj = (jjj + cdim[1]) % cdim[1];
        for (int kk = -1; kk < 2; kk++) {
          int kkk = k + kk;
          if (!periodic && (kkk < 0 || kkk >= cdim[2])) continue;
          kkk = (kkk + cdim[2]) % cdim[2];

          /* Get the neighbouring cell */
          const int cjd = cell_getid(cdim, iii, jjj, kkk);
          struct cell *cj = &cells[cjd];

#ifdef SWIFT_DEBUG_CHECKS
          /* Ensure we only have zoom cells in the zoom case. */
          if (s->with_zoom_region &&
              (ci->type != cell_type_zoom || cj->type != cell_type_zoom)) {
            error(
                "Trying to make hydro tasks for non-zoom cells while running a "
                "zoom! (ci->type=%s, cj->type=%s)",
                cellID_names[ci->type], cellID_names[cj->type]);
          }
#endif

          /* Is that neighbour local and does it have gas or star particles ?
           */
          if ((cid >= cjd) ||
              ((cj->hydro.count == 0) &&
               (!with_feedback || cj->stars.count == 0) &&
               (!with_sinks || cj->sinks.count == 0) &&
               (!with_black_holes || cj->black_holes.count == 0)) ||
              (ci->nodeID != nodeID && cj->nodeID != nodeID))
            continue;

          /* Construct the pair task */
          const int sid = sortlistID[(kk + 1) + 3 * ((jj + 1) + 3 * (ii + 1))];
          scheduler_addtask(sched, task_type_pair, task_subtype_density, sid, 0,
                            ci, cj);

#ifdef SWIFT_DEBUG_CHECKS
#ifdef WITH_MPI

          /* Let's cross-check that we had a proxy for that cell */
          if (ci->nodeID == nodeID && cj->nodeID != engine_rank) {

            /* Find the proxy for this node */
            const int proxy_id = e->proxy_ind[cj->nodeID];
            if (proxy_id < 0)
              error("No proxy exists for that foreign node %d!", cj->nodeID);

            const struct proxy *p = &e->proxies[proxy_id];

            /* Check whether the cell exists in the proxy */
            int n = 0;
            for (n = 0; n < p->nr_cells_in; n++)
              if (p->cells_in[n] == cj) break;
            if (n == p->nr_cells_in)
              error(
                  "Cell %d not found in the proxy but trying to construct "
                  "hydro task!",
                  cjd);
          } else if (cj->nodeID == nodeID && ci->nodeID != engine_rank) {

            /* Find the proxy for this node */
            const int proxy_id = e->proxy_ind[ci->nodeID];
            if (proxy_id < 0)
              error("No proxy exists for that foreign node %d!", ci->nodeID);

            const struct proxy *p = &e->proxies[proxy_id];

            /* Check whether the cell exists in the proxy */
            int n = 0;
            for (n = 0; n < p->nr_cells_in; n++)
              if (p->cells_in[n] == ci) break;
            if (n == p->nr_cells_in)
              error(
                  "Cell %d not found in the proxy but trying to construct "
                  "hydro task!",
                  cid);
          }
#endif /* WITH_MPI */
#endif /* SWIFT_DEBUG_CHECKS */
        }
      }
    }
  }
}

/**
 * @brief Stamp cell_flag_hydro_task_attached on every cell a split hydro
 * density self/pair task rests on directly.
 *
 * Runs after the hydro/gravity split (scheduler_splittasks()) but before
 * cell_set_super_hydro() -- hydro.super does not exist yet at this point in
 * engine_maketasks(), so the radiation split gate (cell_can_split_pair/self_
 * radiation_subgrid_task(), cell.h) needs this ground-truth proxy instead:
 * it is stamped from exactly the same population (self/pair density tasks)
 * that cell_set_super_hydro() itself minimizes over.
 *
 * @param map_data The #task's to visit (sched->tasks).
 * @param num_elements The number of tasks.
 * @param extra_data Unused.
 */
static void engine_radiation_stamp_hydro_attach_mapper(void *map_data,
                                                       int num_elements,
                                                       void *extra_data) {
#ifdef IONIZATION_FEEDBACK_LOOP
  struct task *tasks = (struct task *)map_data;

  for (int ind = 0; ind < num_elements; ind++) {
    struct task *t = &tasks[ind];

    if (t->subtype != task_subtype_density) continue;
    if (t->type != task_type_self && t->type != task_type_pair) continue;

    cell_set_flag(t->ci, cell_flag_hydro_task_attached);
    if (t->type == task_type_pair)
      cell_set_flag(t->cj, cell_flag_hydro_task_attached);
  }
#endif
}

/**
 * @brief Recursively propagate cell_flag_at_or_below_hydro_attach down a
 * cell hierarchy: a cell carries it if it, or any ancestor, carries
 * cell_flag_hydro_task_attached.
 *
 * @param c The #cell to visit.
 * @param parent_attached Whether an ancestor of @p c already carries
 * cell_flag_hydro_task_attached (or the propagated flag).
 */
static void engine_radiation_propagate_hydro_attach(struct cell *c,
                                                    const int parent_attached) {
  const int attached =
      parent_attached || cell_get_flag(c, cell_flag_hydro_task_attached);

  if (attached) cell_set_flag(c, cell_flag_at_or_below_hydro_attach);

  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_radiation_propagate_hydro_attach(c->progeny[k], attached);
}

/**
 * @brief Mapper wrapper for engine_radiation_propagate_hydro_attach(), one
 * top-level cell (and its full subtree) per element.
 *
 * @param map_data The top-level #cell's to visit.
 * @param num_elements The number of top-level cells.
 * @param extra_data Unused.
 */
static void engine_radiation_propagate_hydro_attach_mapper(void *map_data,
                                                           int num_elements,
                                                           void *extra_data) {
  struct cell *cells = (struct cell *)map_data;

  for (int ind = 0; ind < num_elements; ind++)
    engine_radiation_propagate_hydro_attach(&cells[ind], /*parent_attached=*/0);
}

#ifdef SWIFT_DEBUG_CHECKS
/**
 * @brief Recursively check that cell_flag_hydro_task_attached's topmost
 * cell in each branch coincides with the real hydro.super computed by
 * cell_set_super_hydro().
 *
 * Stops descending as soon as the flag is found: no descendant of an
 * attach point ever carries the flag itself (hydro splitting stops for
 * self AND pair alike once a cell rests), so nothing further to check
 * below it.
 *
 * @param c The #cell to visit.
 */
static void engine_radiation_check_hydro_attach_matches_super(struct cell *c) {
  if (cell_get_flag(c, cell_flag_hydro_task_attached)) {
    if (c->hydro.super != c)
      error(
          "cell_flag_hydro_task_attached ground-truth mismatch: cell %lld "
          "carries the attach flag but hydro.super=%lld (expected self).",
          c->cellID, c->hydro.super != NULL ? c->hydro.super->cellID : -1);
    return;
  }

  if (c->hydro.super != NULL)
    error(
        "cell_flag_hydro_task_attached ground-truth mismatch: cell %lld has "
        "hydro.super=%lld but no ancestor-or-self carries the attach flag.",
        c->cellID, c->hydro.super->cellID);

  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        engine_radiation_check_hydro_attach_matches_super(c->progeny[k]);
}

/**
 * @brief Mapper wrapper for engine_radiation_check_hydro_attach_matches_
 * super(), one LOCAL top-level cell (and its full subtree) per element.
 *
 * Foreign cells are skipped: proxy_hydro_attach_exchange() merges the owner's
 * stamps into them, and the owner's attach points are where the OWNER's
 * hydro.super lands, which this rank's cell_set_super_hydro() has no reason to
 * reproduce from its own boundary-only task set. Ownership is a top-level
 * property, so one test per top-level cell covers its whole subtree.
 *
 * @param map_data The top-level #cell's to visit.
 * @param num_elements The number of top-level cells.
 * @param extra_data Unused.
 */
static void engine_radiation_check_hydro_attach_matches_super_mapper(
    void *map_data, int num_elements, void *extra_data) {
  struct cell *cells = (struct cell *)map_data;

  for (int ind = 0; ind < num_elements; ind++) {
    if (cells[ind].nodeID != engine_rank) continue;
    engine_radiation_check_hydro_attach_matches_super(&cells[ind]);
  }
}

/**
 * @brief Assert that two geometrically adjacent radiation_level cells share
 * a radiation_in pair link, recursing box-pruned into whichever side has
 * not yet reached its own radiation_level.
 *
 * This is the missing-link tripwire for asymmetric pairs
 * (scheduler_splittask_radiation_subgrid()'s geometric facing-progeny
 * enumeration, scheduler_splittasks.c): a wrong enumeration silently drops a
 * stencil link, which neither cell.c's orphaned-link check nor the
 * shared-radiation_level check in
 * engine_make_extra_radiationloop_tasks_mapper() can see -- both only
 * inspect links that DO exist. Box-pruning (cell_boxes_touch_under_shift())
 * keeps the walk to exactly the cells the split actually produced, rather
 * than an O(n^2) scan over every radiation_level cell in the run.
 *
 * @param a The first #cell.
 * @param b The second #cell.
 * @param shift Vector added to @p b's location to bring it into @p a's
 * periodic image.
 */
static void engine_radiation_check_pair_linked(struct cell *a, struct cell *b,
                                               const double shift[3]) {
  if (!cell_boxes_touch_under_shift(a, b, shift)) return;

#ifdef WITH_MPI
  /* A pair with neither side local to this rank never gets a radiation_in
   * task in the first place (engine_make_radiationloop_tasks_mapper skips
   * both-foreign pairs: this rank has nothing to compute for it and no
   * need to hold a link), yet this check runs over every top-level cell
   * regardless of ownership and would otherwise flag it as a hole. Mirror
   * the same skip here. */
  if (a->nodeID != engine_rank && b->nodeID != engine_rank) return;
#endif

  const int a_is_level = (a->stars.radiation_level == a);
  const int b_is_level = (b->stars.radiation_level == b);

  if (a_is_level && b_is_level) {
    if (a == b) return;

    int found = 0;
    for (struct link *l = a->stars.radiation_in; l != NULL; l = l->next) {
      struct cell *partner = (l->t->type == task_type_self) ? a
                             : (l->t->ci == a)              ? l->t->cj
                                                            : l->t->ci;
      if (partner == b) {
        found = 1;
        break;
      }
    }
    if (!found)
      error(
          "Missing radiation_in link: radiation_level cells %lld and %lld "
          "are geometrically adjacent but share no radiation_in pair link "
          "-- a stencil hole from the facing-progeny enumeration.",
          a->cellID, b->cellID);
    return;
  }

  /* Split whichever side has not yet reached its own radiation_level; if
   * both still need it, pair up their current-depth progeny (mirrors the
   * splitter's own both-can-split descent) rather than fully resolving one
   * side before ever touching the other. */
  if (!a_is_level && !b_is_level) {
    if (a->split && b->split) {
      for (int j = 0; j < 8; j++)
        if (a->progeny[j] != NULL)
          for (int k = 0; k < 8; k++)
            if (b->progeny[k] != NULL)
              engine_radiation_check_pair_linked(a->progeny[j], b->progeny[k],
                                                 shift);
    } else if (a->split) {
      for (int k = 0; k < 8; k++)
        if (a->progeny[k] != NULL)
          engine_radiation_check_pair_linked(a->progeny[k], b, shift);
    } else if (b->split) {
      for (int k = 0; k < 8; k++)
        if (b->progeny[k] != NULL)
          engine_radiation_check_pair_linked(a, b->progeny[k], shift);
    }
    /* Else: both are leaves without a radiation task nearby -- nothing to
     * check (e.g. an empty or gasless/starless branch). */
    return;
  }

  if (!a_is_level) {
    if (a->split)
      for (int k = 0; k < 8; k++)
        if (a->progeny[k] != NULL)
          engine_radiation_check_pair_linked(a->progeny[k], b, shift);
    return;
  }

  /* !b_is_level */
  if (b->split)
    for (int k = 0; k < 8; k++)
      if (b->progeny[k] != NULL)
        engine_radiation_check_pair_linked(a, b->progeny[k], shift);
}

/**
 * @brief Assert every sibling pair within a cell's own subtree is
 * radiation_in-linked, recursing into every branch that has not yet reached
 * its own radiation_level.
 *
 * Mirrors the self-splitting recursion in
 * scheduler_splittask_radiation_subgrid() (self branch): a self task that
 * splits creates both self sub-tasks for its progeny AND intra-parent
 * sibling pair tasks between every combination of non-empty progeny.
 *
 * @param c The #cell to visit.
 */
static void engine_radiation_check_self_linked(struct cell *c) {
  if (c->stars.radiation_level == c) return; /* Atomic: nothing below. */
  if (!c->split) return;                     /* Leaf, no progeny to pair. */

  static const double zero_shift[3] = {0.0, 0.0, 0.0};
  for (int j = 0; j < 8; j++) {
    if (c->progeny[j] == NULL) continue;
    engine_radiation_check_self_linked(c->progeny[j]);
    for (int k = j + 1; k < 8; k++) {
      if (c->progeny[k] == NULL) continue;
      engine_radiation_check_pair_linked(c->progeny[j], c->progeny[k],
                                         zero_shift);
    }
  }
}

/**
 * @brief Mapper wrapper for the missing-link tripwire: one top-level cell
 * and its 26 neighbours per element, mirroring
 * engine_make_radiationloop_tasks_mapper()'s own stencil (on the zoom grid,
 * without wrapping, in a zoom run).
 *
 * @param map_data Offset of the first cell index disguised as a pointer.
 * @param num_elements Number of top-level cells to visit.
 * @param extra_data The #engine.
 */
static void engine_radiation_check_missing_links_mapper(void *map_data,
                                                        int num_elements,
                                                        void *extra_data) {
  struct engine *e = (struct engine *)extra_data;
  const struct space *s = e->s;
  const int periodic = !s->with_zoom_region ? s->periodic : 0;
  const int *cdim = !s->with_zoom_region ? s->cdim : s->zoom_props->cdim;
  struct cell *cells = s->cells_top;
  const int with_stars = (e->policy & engine_policy_stars);

  for (int ind = 0; ind < num_elements; ind++) {
    const int cid = (size_t)(map_data) + ind;

    const int i = cid / (cdim[1] * cdim[2]);
    const int j = (cid / cdim[2]) % cdim[1];
    const int k = cid % cdim[2];

    struct cell *ci = &cells[cid];
    if ((ci->hydro.count == 0) && (!with_stars || ci->stars.count == 0))
      continue;

    /* Tasks exist only where at least one cell is local, as in
     * engine_make_radiationloop_tasks_mapper(). */
    const int ci_local = (ci->nodeID == e->nodeID);

    /* Sibling/self adjacency within ci's own subtree. */
    if (ci_local) engine_radiation_check_self_linked(ci);

    /* Neighbouring top-level cells, cid < cjd to avoid checking every pair
     * twice. */
    for (int ii = -1; ii < 2; ii++) {
      int iii = i + ii;
      if (!periodic && (iii < 0 || iii >= cdim[0])) continue;
      iii = (iii + cdim[0]) % cdim[0];
      for (int jj = -1; jj < 2; jj++) {
        int jjj = j + jj;
        if (!periodic && (jjj < 0 || jjj >= cdim[1])) continue;
        jjj = (jjj + cdim[1]) % cdim[1];
        for (int kk = -1; kk < 2; kk++) {
          int kkk = k + kk;
          if (!periodic && (kkk < 0 || kkk >= cdim[2])) continue;
          kkk = (kkk + cdim[2]) % cdim[2];

          const int cjd = cell_getid(cdim, iii, jjj, kkk);
          if (cid >= cjd) continue;

          struct cell *cj = &cells[cjd];

          if (s->with_zoom_region &&
              (ci->type != cell_type_zoom || cj->type != cell_type_zoom))
            error(
                "Checking radiation links of non-zoom cells while running a "
                "zoom! (ci->type=%s, cj->type=%s)",
                cellID_names[ci->type], cellID_names[cj->type]);

          if ((cj->hydro.count == 0) && (!with_stars || cj->stars.count == 0))
            continue;
          if (!ci_local && cj->nodeID != e->nodeID) continue;

          double shift[3];
          for (int d = 0; d < 3; d++) {
            const double dx = cj->loc[d] - ci->loc[d];
            if (periodic && dx < -s->dim[d] / 2)
              shift[d] = s->dim[d];
            else if (periodic && dx > s->dim[d] / 2)
              shift[d] = -s->dim[d];
            else
              shift[d] = 0.0;
          }

          engine_radiation_check_pair_linked(ci, cj, shift);
        }
      }
    }
  }
}
#endif /* SWIFT_DEBUG_CHECKS */

#ifdef WITH_MPI
/**
 * @brief qsort comparator for task_subtype_part_hii_tag recv tasks: groups
 * by owner cell (t->ci), then orders within a group by sending rank
 * (t->cj->nodeID).
 */
static int engine_radiation_hii_tag_recv_cmp(const void *a, const void *b) {
  const struct task *ta = *(const struct task *const *)a;
  const struct task *tb = *(const struct task *const *)b;
  if (ta->ci != tb->ci) return (ta->ci < tb->ci) ? -1 : 1;
  return ta->cj->nodeID - tb->cj->nodeID;
}

/**
 * @brief Wire @p t_recv -> timestep, timestep_limiter and timestep_sync of
 * the super cell of @p c, or of every super cell beneath @p c if it sits
 * above the super level.
 *
 * A claim received from another rank flags its gas for synchronization, so
 * the owner's timestep_sync must run after the unpack to act on it this
 * step, as it does for a claim made on this rank. The timestep_limiter
 * reads and clears the same flag, so it must also run after the unpack.
 * The claim can also bound the next step of gas that is active this step,
 * which the owner's timestep computes, so that task waits for the unpack too.
 *
 * @param s The #scheduler.
 * @param c The owner cell of the recv_part_hii_tag task.
 * @param t_recv The recv_part_hii_tag #task.
 */
static void engine_radiation_wire_hii_tag_recv_timestep(struct scheduler *s,
                                                        struct cell *c,
                                                        struct task *t_recv) {
  if (c->super != NULL) {
    if (c->super->timestep != NULL)
      scheduler_addunlock(s, t_recv, c->super->timestep);
    if (c->super->timestep_limiter != NULL)
      scheduler_addunlock(s, t_recv, c->super->timestep_limiter);
    if (c->super->timestep_sync != NULL)
      scheduler_addunlock(s, t_recv, c->super->timestep_sync);
    return;
  }
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      engine_radiation_wire_hii_tag_recv_timestep(s, c->progeny[k], t_recv);
}

/**
 * @brief Chain an owner cell's task_subtype_part_hii_tag recv tasks in
 * sending-rank order, and anchor the owner's own hydro sends before the
 * first recv of the chain.
 *
 * An owner cell facing more than one neighbouring rank at once gets one
 * recv_part_hii_tag per computing rank (engine_addtasks_send_hydro, once
 * per outbound proxy); nothing orders them against each other by default,
 * so concurrent unpacks into the same cell's part array could tear it.
 * Chaining does not change the result, since the owner-side merge rule is
 * commutative; it only serialises the writes. The owner's own
 * send_xv/send_rho/send_gradient tasks are in-flight Isend buffers with no
 * separate staging (scheduler.c), so the chain's first recv is anchored
 * behind all of them unconditionally, whether or not any recv exists yet.
 * The first recv is also anchored behind every local hii_ionization_feedback
 * task covering the owner cell, since the unpack is an unlocked
 * read-modify-write of the same parts those tasks write under cell locks.
 * Every recv unlocks the owner's timestep, timestep_limiter and timestep_sync.
 *
 * @param e The #engine.
 */
static void engine_radiation_chain_hii_tag_recvs(struct engine *e) {
  struct scheduler *sched = &e->sched;

  struct task **tags = NULL;
  int n_tags = 0;
  int cap = 16;
  if ((tags = (struct task **)malloc(sizeof(struct task *) * cap)) == NULL)
    error("Failed to allocate temporary hii-tag recv list.");

  for (int i = 0; i < sched->nr_tasks; i++) {
    struct task *t = &sched->tasks[i];
    if (t->type != task_type_recv || t->subtype != task_subtype_part_hii_tag)
      continue;
#ifdef SWIFT_DEBUG_CHECKS
    if (t->cj == NULL)
      error("recv_part_hii_tag task missing the sending-rank carrier cj.");
#endif
    if (n_tags == cap) {
      cap *= 2;
      if ((tags = (struct task **)realloc(tags, sizeof(struct task *) * cap)) ==
          NULL)
        error("Failed to grow temporary hii-tag recv list.");
    }
    tags[n_tags++] = t;
  }

  if (n_tags == 0) {
    free(tags);
    return;
  }

  qsort(tags, n_tags, sizeof(struct task *), engine_radiation_hii_tag_recv_cmp);

  for (int i = 0; i < n_tags; i++) {
    struct task *t = tags[i];
    struct cell *owner = t->ci;

    if (i == 0 || tags[i - 1]->ci != owner) {
      /* First recv for this owner cell in the chain: anchor behind its own
       * hydro sends, unconditionally. */
      for (struct link *l = owner->mpi.send; l != NULL; l = l->next) {
        if (l->t->subtype == task_subtype_xv ||
            l->t->subtype == task_subtype_rho
#ifdef EXTRA_HYDRO_LOOP
            || l->t->subtype == task_subtype_gradient
#endif
        ) {
          scheduler_addunlock(sched, l->t, t);
        }
      }

      /* recv_part_hii_tag does an unlocked read-modify-write
       * of owner's local parts (feedback_unpack_hii_tag_report), racing
       * this rank's own hii_ionization_feedback, which writes the same
       * particles under cell locks (feedback_common.c). Anchor behind
       * every local hii_ionization_feedback that covers owner, once,
       * ahead of the chain's first recv; the chain already orders every
       * later recv in the group after this one. */
      engine_radiation_wire_local_hii_deps(sched, owner, e->nodeID, t, NULL);
    } else {
      /* Chained after the previous sending rank's recv for this owner. */
      scheduler_addunlock(sched, tags[i - 1], t);
    }

    engine_radiation_wire_hii_tag_recv_timestep(sched, owner, t);
  }

  free(tags);
}
#endif /* WITH_MPI */

/**
 * @brief Constructs the top-level pair tasks for the first radiation subgrid
 * loop over neighbours
 *
 * Here we construct all the tasks for all possible neighbouring non-empty
 * local cells in the hierarchy. No dependencies are being added thus far.
 * Additional loop over neighbours can later be added by simply duplicating
 * all the tasks created by this function.
 *
 * As for the hydro loop, in the zoom case we only consider zoom cells (the
 * only cells holding gas and stars) and periodicity is ignored.
 *
 * @param map_data Offset of first two indices disguised as a pointer.
 * @param num_elements Number of cells to traverse.
 * @param extra_data The #engine.
 */
void engine_make_radiationloop_tasks_mapper(void *map_data, int num_elements,
                                            void *extra_data) {

#ifdef IONIZATION_FEEDBACK_LOOP

  /* Extract the engine pointer. */
  struct engine *e = (struct engine *)extra_data;
  const int periodic = !e->s->with_zoom_region ? e->s->periodic : 0;
  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_stars = (e->policy & engine_policy_stars);

  struct space *s = e->s;
  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;
  const int *cdim = !s->with_zoom_region ? s->cdim : s->zoom_props->cdim;
  struct cell *cells = s->cells_top;

  /* Loop through the elements, which are just byte offsets from NULL. */
  for (int ind = 0; ind < num_elements; ind++) {

    /* Get the cell index. */
    const int cid = (size_t)(map_data) + ind;

    /* Integer indices of the cell in the top-level grid */
    const int i = cid / (cdim[1] * cdim[2]);
    const int j = (cid / cdim[2]) % cdim[1];
    const int k = cid % cdim[2];

    /* Get the cell */
    struct cell *ci = &cells[cid];

    /* Skip cells without hydro or star particles */
    if ((ci->hydro.count == 0) && (!with_stars || ci->stars.count == 0))
      continue;

    /* If the cell is local build a self-interaction */
    if (ci->nodeID == nodeID) {
      scheduler_addtask(sched, task_type_self, task_subtype_stars_radiation_in,
                        0, 1, ci, NULL);
    }

    /* Now loop over all the neighbours of this cell */
    for (int ii = -1; ii < 2; ii++) {
      int iii = i + ii;
      if (!periodic && (iii < 0 || iii >= cdim[0])) continue;
      iii = (iii + cdim[0]) % cdim[0];
      for (int jj = -1; jj < 2; jj++) {
        int jjj = j + jj;
        if (!periodic && (jjj < 0 || jjj >= cdim[1])) continue;
        jjj = (jjj + cdim[1]) % cdim[1];
        for (int kk = -1; kk < 2; kk++) {
          int kkk = k + kk;
          if (!periodic && (kkk < 0 || kkk >= cdim[2])) continue;
          kkk = (kkk + cdim[2]) % cdim[2];

          /* Get the neighbouring cell */
          const int cjd = cell_getid(cdim, iii, jjj, kkk);
          struct cell *cj = &cells[cjd];

#ifdef SWIFT_DEBUG_CHECKS
          /* Ensure we only have zoom cells in the zoom case. */
          if (s->with_zoom_region &&
              (ci->type != cell_type_zoom || cj->type != cell_type_zoom)) {
            error(
                "Trying to make radiation tasks for non-zoom cells while "
                "running a zoom! (ci->type=%s, cj->type=%s)",
                cellID_names[ci->type], cellID_names[cj->type]);
          }
#endif

          /* Is that neighbour local and does it have gas or star particles ? */
          if ((cid >= cjd) ||
              ((cj->hydro.count == 0) &&
               (!with_feedback || cj->stars.count == 0)) ||
              (ci->nodeID != nodeID && cj->nodeID != nodeID))
            continue;

          /* Construct the pair task */
          const int sid = sortlistID[(kk + 1) + 3 * ((jj + 1) + 3 * (ii + 1))];
          scheduler_addtask(sched, task_type_pair,
                            task_subtype_stars_radiation_in, sid, 1, ci, cj);

          /* CAUTION: the skip above only drops BOTH-foreign pairs; a
           * boundary pair with one local and one foreign side is created
           * here even when the two ranks' independent
           * cell_can_split_pair_radiation_subgrid_task calls disagree on
           * how far to descend (see engine_radiation_check_pair_linked).
           * Each side of the HII report-back channel and of the xv/rho
           * channel mints its half at the SHALLOWEST cell satisfying its
           * own predicate (send-side radiation_reaches_node is
           * nodeID-filtered, recv-side c->stars.radiation_in != NULL is
           * not), so an asymmetric split can make the two sides converge on
           * different cells of the same subtree. An untagged recv would
           * post MPI_Irecv with tag -1, i.e. MPI_ANY_TAG, which is an
           * unconditional creation-time error in engine_addtasks_recv_hydro.
           * Both channels therefore need symmetric boundary-pair splitting
           * across ranks. */

#ifdef SWIFT_DEBUG_CHECKS
#ifdef WITH_MPI

          /* Let's cross-check that we had a proxy for that cell */
          if (ci->nodeID == nodeID && cj->nodeID != engine_rank) {

            /* Find the proxy for this node */
            const int proxy_id = e->proxy_ind[cj->nodeID];
            if (proxy_id < 0)
              error("No proxy exists for that foreign node %d!", cj->nodeID);

            const struct proxy *p = &e->proxies[proxy_id];

            /* Check whether the cell exists in the proxy */
            int n = 0;
            for (n = 0; n < p->nr_cells_in; n++)
              if (p->cells_in[n] == cj) break;
            if (n == p->nr_cells_in)
              error(
                  "Cell %d not found in the proxy but trying to construct "
                  "hydro task!",
                  cjd);
          } else if (cj->nodeID == nodeID && ci->nodeID != engine_rank) {

            /* Find the proxy for this node */
            const int proxy_id = e->proxy_ind[ci->nodeID];
            if (proxy_id < 0)
              error("No proxy exists for that foreign node %d!", ci->nodeID);

            const struct proxy *p = &e->proxies[proxy_id];

            /* Check whether the cell exists in the proxy */
            int n = 0;
            for (n = 0; n < p->nr_cells_in; n++)
              if (p->cells_in[n] == ci) break;
            if (n == p->nr_cells_in)
              error(
                  "Cell %d not found in the proxy but trying to construct "
                  "hydro task!",
                  cid);
          }
#endif /* WITH_MPI */
#endif /* SWIFT_DEBUG_CHECKS */
        }
      }
    }
  }
#endif /* IONIZATION_FEEDBACK_LOOP */
}

struct cell_type_pair {
  struct cell *ci, *cj;
  int type;
};

/**
 * @brief Recurse down to the super level and add a dependency between
 * rt_advance_cell_time and tend tasks. Note: This function is intended
 * for the sending side, i.e. for local cells.
 *
 * If we're running with RT subcycling, we need to ensure that nothing
 * is sent before the advance cell time task has finished. This may
 * overwrite the correct cell times, particularly so when we're sending
 * over data for non-RT tasks, e.g. for gravity pair tasks. Therefore the
 * send/tend task needs to be unlocked by the rt_advance_cell_time task.
 *
 * The send/tend task is on the top level, while the rt_advance_cell_time
 * task is on the super level. This function simply recurses down to the
 * super level and adds the required dependency.
 *
 * @param c cell to check/recurse into
 * @param tend the send/tend task that needs to be unlocked.
 * @param e the engine
 */
void engine_addunlock_rt_advance_cell_time_tend(struct cell *c,
                                                struct task *tend,
                                                struct engine *e) {

  /* safety measure */
  if (!cell_get_flag(c, cell_flag_has_tasks)) return;
  if (cell_is_empty_counts(c)) return;

  if (c->super == c) {
    /* Found the super level cell. Add dependency from rt_advance_cell_time,
     * if it exists. */
    if (c->super->rt.rt_advance_cell_time != NULL) {
      scheduler_addunlock(&e->sched, c->super->rt.rt_advance_cell_time, tend);
    }
#ifdef SWIFT_RT_DEBUG_CHECKS
    else {
      error("Got local super cell without rt_advance_cell_time task");
    }
#endif

  } else {
    /* descend the tree until you find the super level */
    if (c->split) {
      for (int k = 0; k < 8; k++) {
        if (c->progeny[k] != NULL) {
          engine_addunlock_rt_advance_cell_time_tend(c->progeny[k], tend, e);
        }
      }
    }
  }
}

void engine_addtasks_send_mapper(void *map_data, int num_elements,
                                 void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  const int with_sinks = (e->policy & engine_policy_sinks);
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_star_formation = (e->policy & engine_policy_star_formation);
  const int with_star_formation_sink = with_sinks && with_stars;
  const int with_limiter = (e->policy & engine_policy_timestep_limiter);
  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_sync = (e->policy & engine_policy_timestep_sync);
  const int with_rt = (e->policy & engine_policy_rt);
  const int with_fof = (e->policy & engine_policy_fof);
  struct cell_type_pair *cell_type_pairs = (struct cell_type_pair *)map_data;

  for (int k = 0; k < num_elements; k++) {
    struct cell *ci = cell_type_pairs[k].ci;
    struct cell *cj = cell_type_pairs[k].cj;
    const int type = cell_type_pairs[k].type;

#ifdef WITH_MPI

    if (!cell_is_empty(ci)) {
      /* Add the timestep exchange task */
      struct task *tend = scheduler_addtask(
          &e->sched, task_type_send, task_subtype_tend, ci->mpi.tag, 0, ci, cj);
      scheduler_addunlock(&e->sched, ci->timestep_collect, tend);
      engine_addlink(e, &ci->mpi.send, tend);

      if (with_rt && (type & proxy_cell_type_hydro))
        engine_addunlock_rt_advance_cell_time_tend(ci, tend, e);
    }
#endif

    /* Add the send tasks for the cells in the proxy that have a hydro
     * connection. */
    if ((e->policy & engine_policy_hydro) && (type & proxy_cell_type_hydro))
      engine_addtasks_send_hydro(e, ci, cj, /*t_xv=*/NULL,
                                 /*t_rho=*/NULL, /*t_gradient=*/NULL,
                                 /*t_prep1=*/NULL,
                                 /*t_limiter=*/NULL, /*t_pack_limiter=*/NULL,
                                 /*t_chem_flux_prep=*/NULL,
                                 /*t_pack_chem_flux_prep=*/NULL,
                                 /*t_rt_gradient=*/NULL,
                                 /*t_rt_transport=*/NULL,
                                 /*t_hii_tag_recv=*/NULL,
                                 /*t_hii_state_send=*/NULL,
                                 /*t_sink_formation=*/NULL,
                                 /*t_pack_sink_formation=*/NULL, with_feedback,
                                 with_limiter, with_sync, with_rt);

    /* Add the send tasks for the cells in the proxy that have a stars
     * connection. */
    if ((e->policy & engine_policy_feedback) && (type & proxy_cell_type_hydro))
      engine_addtasks_send_stars(e, ci, cj, /*t_density=*/NULL,
                                 /*t_prep2=*/NULL, /*t_prep3=*/NULL,
                                 /*t_prep4=*/NULL, /*t_sf_counts=*/NULL,
                                 with_star_formation, with_star_formation_sink);

    /* Add the send tasks for the cells in the proxy that have a black holes
     * connection. */
    if ((e->policy & engine_policy_black_holes) &&
        (type & proxy_cell_type_hydro))
      engine_addtasks_send_black_holes(e, ci, cj, /*t_rho=*/NULL,
                                       /*t_swallow=*/NULL,
                                       /*t_gas_swallow=*/NULL,
                                       /*t_feedback=*/NULL);

    /* Add the send tasks for the cells in the proxy that have a sink
     * connection. */
    if ((e->policy & engine_policy_sinks) && (type & proxy_cell_type_hydro))
      engine_addtasks_send_sinks(e, ci, cj, /*t_rho=*/NULL,
                                 /*t_sink_merger=*/NULL,
                                 /*t_sink_gas_swallow=*/NULL,
                                 /*t_sink_formation_count=*/NULL,
                                 /*t_sink_xv=*/NULL);

    /* Add the send tasks for the cells in the proxy that have a gravity
     * connection. */
    if ((e->policy & engine_policy_self_gravity) &&
        (type & proxy_cell_type_gravity))
      engine_addtasks_send_gravity(e, ci, cj, /*t_grav_count=*/NULL,
                                   /*t_grav=*/NULL, /*t_pack_grav=*/NULL,
                                   /*t_fof=*/NULL, /*t_pack_fof=*/NULL,
                                   with_fof, with_sinks, with_star_formation,
                                   with_star_formation_sink);
  }
}

void engine_addtasks_recv_mapper(void *map_data, int num_elements,
                                 void *extra_data) {

  struct engine *e = (struct engine *)extra_data;
  const int with_sinks = (e->policy & engine_policy_sinks);
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_star_formation = (e->policy & engine_policy_star_formation);
  const int with_star_formation_sink = with_sinks && with_stars;
  const int with_limiter = (e->policy & engine_policy_timestep_limiter);
  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_black_holes = (e->policy & engine_policy_black_holes);
  const int with_sync = (e->policy & engine_policy_timestep_sync);
  const int with_fof = (e->policy & engine_policy_fof);
  const int with_rt = (e->policy & engine_policy_rt);
  struct cell_type_pair *cell_type_pairs = (struct cell_type_pair *)map_data;

  for (int k = 0; k < num_elements; k++) {
    struct cell *ci = cell_type_pairs[k].ci;
    /* Dummy cell carrying the destination nodeID for the inverted
     * send_part_hii_tag: any cell of this rank's
     * proxy cells_in set shares the same remote nodeID as ci. */
    struct cell *cj = cell_type_pairs[k].cj;
    const int type = cell_type_pairs[k].type;
    struct task *tend = NULL;

#ifdef WITH_MPI
    /* Add the timestep exchange task */
    if (!cell_is_empty(ci)) {
      tend = scheduler_addtask(&e->sched, task_type_recv, task_subtype_tend,
                               ci->mpi.tag, 0, ci, NULL);
      engine_addlink(e, &ci->mpi.recv, tend);

      /* If we're running with RT, there may be foreign cells that
       * don't receive any actual hydro particles. These cells however
       * still need to have the "advance_cell_time" and "rt_collect_times"
       * tasks in order for their time variables to be correct, especially
       * during syb-cycles, where the cell times aren't communicated at the
       * end of the step. So we create them now. */
      if (with_rt) {
#ifdef SWIFT_RT_DEBUG_CHECKS
        if (ci->top == NULL) error("Working on a cell with top == NULL??");
#endif

        /* Create the RT collect times task at the top level, if it hasn't
         * already. */
        if (ci->top->rt.rt_collect_times == NULL) {
          ci->top->rt.rt_collect_times =
              scheduler_addtask(&e->sched, task_type_rt_collect_times,
                                task_subtype_none, 0, 0, ci->top, NULL);
        }
        /* We don't need rt_collect_times -> tend dependencies. They never
         * run at the same time. rt_collect_times runs in sub-cycles,
         * tend runs on normal steps. */

        /* Make sure the timestep task replacements, i.e.
         * rt_advance_cell_time, exists on the super levels regardless of
         * proxy type. This needs to be done before engine_addtasks_recv_hydro
         * so we can set appropriate unlocks there without re-creating tasks.
         */
        engine_addtasks_recv_rt_advance_cell_time(e, ci, tend);
      }
    }
#endif

    /* Add the recv tasks for the cells in the proxy that have a hydro
     * connection. */
    if ((e->policy & engine_policy_hydro) && (type & proxy_cell_type_hydro)) {
      engine_addtasks_recv_hydro(
          e, ci, /*t_xv=*/NULL, /*t_rho=*/NULL, /*t_gradient=*/NULL,
          /*t_prep1=*/NULL, /*t_limiter=*/NULL, /*t_unpack_limiter=*/NULL,
          /*t_chem_flux_prep=*/NULL, /*t_unpack_chem_flux_prep=*/NULL,
          /*t_rt_gradient=*/NULL, /*t_rt_transport=*/NULL,
          /*t_rt_sorts=*/NULL, tend, with_feedback, with_black_holes,
          with_sinks, with_limiter, with_sync, with_rt, cj,
          /*t_hii_tag_send=*/NULL, /*t_hii_state_recv=*/NULL,
          /*t_sink_formation=*/NULL, /*t_unpack_sink_formation=*/NULL);
    }

    /* Add the recv tasks for the cells in the proxy that have a stars
     * connection. */
    if ((e->policy & engine_policy_feedback) && (type & proxy_cell_type_hydro))
      engine_addtasks_recv_stars(e, ci, /*t_density=*/NULL, /*t_prep2=*/NULL,
                                 /*t_prep3=*/NULL, /*t_prep4=*/NULL,
                                 /*t_sf_counts=*/NULL, tend,
                                 with_star_formation, with_star_formation_sink);

    /* Add the recv tasks for the cells in the proxy that have a black holes
     * connection. */
    if ((e->policy & engine_policy_black_holes) &&
        (type & proxy_cell_type_hydro))
      engine_addtasks_recv_black_holes(e, ci, /*t_rho=*/NULL,
                                       /*t_swallow=*/NULL,
                                       /*t_gas_swallow=*/NULL,
                                       /*t_feedback=*/NULL, tend);

    /* Add the recv tasks for the cells in the proxy that have a sink
     * connection. */
    if ((e->policy & engine_policy_sinks) && (type & proxy_cell_type_hydro))
      engine_addtasks_recv_sinks(e, ci, /*t_rho=*/NULL,
                                 /*t_sink_merger*/ NULL,
                                 /*t_sink_gas_swallow=*/NULL,
                                 /*t_sink_formation_counts=*/NULL, tend,
                                 /*t_sink_xv=*/NULL);

    /* Add the recv tasks for the cells in the proxy that have a gravity
     * connection. */
    if ((e->policy & engine_policy_self_gravity) &&
        (type & proxy_cell_type_gravity))
      engine_addtasks_recv_gravity(e, ci, /*t_grav_count=*/NULL,
                                   /*t_grav=*/NULL, /*t_fof=*/NULL, tend,
                                   with_fof, with_sinks, with_star_formation,
                                   with_star_formation_sink);
  }
}

/**
 * @brief Constructs the top-level self + pair tasks for the FOF loop over
 * neighbours.
 *
 * Here we construct all the tasks for all possible neighbouring non-empty
 * local cells in the hierarchy. No dependencies are being added thus far.
 * Additional loop over neighbours can later be added by simply duplicating
 * all the tasks created by this function.
 *
 * In the zoom case we only consider zoom cells and periodicity is ignored
 * since the zoom region is never periodic.
 *
 * @param map_data Offset of first two indices disguised as a pointer.
 * @param num_elements Number of cells to traverse.
 * @param extra_data The #engine.
 */
void engine_make_fofloop_tasks_mapper(void *map_data, int num_elements,
                                      void *extra_data) {

  /* Extract the engine pointer. */
  struct engine *e = (struct engine *)extra_data;

  struct space *s = e->s;
  const int periodic = !s->with_zoom_region ? s->periodic : 0;
  struct scheduler *sched = &e->sched;
  const int nodeID = e->nodeID;
  const int *cdim = !s->with_zoom_region ? s->cdim : s->zoom_props->cdim;
  struct cell *cells = s->cells_top;

  /* Loop through the elements, which are just byte offsets from NULL. */
  for (int ind = 0; ind < num_elements; ind++) {

    /* Get the cell index. */
    const int cid = (size_t)(map_data) + ind;
    const int i = cid / (cdim[1] * cdim[2]);
    const int j = (cid / cdim[2]) % cdim[1];
    const int k = cid % cdim[2];

    /* Get the cell */
    struct cell *ci = &cells[cid];

    /* Skip cells without gravity particles */
    if (ci->grav.count == 0) continue;

    /* If the cells is local build a self-interaction */
    if (ci->nodeID == nodeID) {
      scheduler_addtask(sched, task_type_fof_self, task_subtype_none, 0, 0, ci,
                        NULL);
      scheduler_addtask(sched, task_type_fof_attach_self, task_subtype_none, 0,
                        0, ci, NULL);
    }

    /* Now loop over all the neighbours of this cell */
    for (int ii = -1; ii < 2; ii++) {
      int iii = i + ii;
      if (!periodic && (iii < 0 || iii >= cdim[0])) continue;
      iii = (iii + cdim[0]) % cdim[0];
      for (int jj = -1; jj < 2; jj++) {
        int jjj = j + jj;
        if (!periodic && (jjj < 0 || jjj >= cdim[1])) continue;
        jjj = (jjj + cdim[1]) % cdim[1];
        for (int kk = -1; kk < 2; kk++) {
          int kkk = k + kk;
          if (!periodic && (kkk < 0 || kkk >= cdim[2])) continue;
          kkk = (kkk + cdim[2]) % cdim[2];

          /* Get the neighbouring cell */
          const int cjd = cell_getid(cdim, iii, jjj, kkk);
          struct cell *cj = &cells[cjd];

#ifdef SWIFT_DEBUG_CHECKS
          /* Ensure we only have zoom cells in the zoom case. */
          if (s->with_zoom_region &&
              (ci->type != cell_type_zoom || cj->type != cell_type_zoom)) {
            error(
                "Trying to make FOF tasks for non-zoom cells while running a "
                "zoom! (ci->type=%s, cj->type=%s)",
                cellID_names[ci->type], cellID_names[cj->type]);
          }
#endif

          /* Does that neighbour have particles ? */
          if (cid >= cjd || cj->grav.count == 0) continue;

          /* Construct the pair search task only for fully local pairs */
          if (ci->nodeID == nodeID && cj->nodeID == nodeID)
            scheduler_addtask(sched, task_type_fof_pair, task_subtype_none, 0,
                              0, ci, cj);

          /* Construct the pair search task for pairs overlapping with the
           * node
           */
          if (ci->nodeID == nodeID || cj->nodeID == nodeID)
            scheduler_addtask(sched, task_type_fof_attach_pair,
                              task_subtype_none, 0, 0, ci, cj);
        }
      }
    }
  }
}

/**
 * @brief Fill the #space's task list with FOF tasks.
 *
 * @param e The #engine we are working with.
 */
void engine_make_fof_tasks(struct engine *e) {

  struct space *s = e->s;
  struct scheduler *sched = &e->sched;
  ticks tic = getticks();

  /* Only re-set the scheduler if there are no tasks at all (e.g. after a
   * restart). Otherwise we would wipe the communication tasks constructed by
   * the last rebuild that FOF needs over MPI. */
  if (sched->tasks == NULL) {
    scheduler_reset(sched, engine_estimate_nr_tasks(e));
  }

  /* Construct a FOF loop over neighbours */
  if (e->policy & engine_policy_fof) {
    if (!s->with_zoom_region) {
      threadpool_map(&e->threadpool, engine_make_fofloop_tasks_mapper, NULL,
                     s->nr_cells, 1, threadpool_auto_chunk_size, e);
    } else {
      /* In the zoom case we only need to loop over the zoom cells which are the
       * first nr_zoom_cells pointers in cells_top.  */
      threadpool_map(&e->threadpool, engine_make_fofloop_tasks_mapper, NULL,
                     s->zoom_props->nr_zoom_cells, 1,
                     threadpool_auto_chunk_size, e);
    }
  }

  if (e->verbose)
    message("Making FOF tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  tic = getticks();

  /* Split the tasks. */
  scheduler_splittasks(sched, /*fof_tasks=*/1, e->verbose);

  if (e->verbose)
    message("Splitting FOF tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

#ifdef SWIFT_DEBUG_CHECKS
  /* Verify that we are not left with invalid tasks */
  for (int i = 0; i < e->sched.nr_tasks; ++i) {
    const struct task *t = &e->sched.tasks[i];
    if (t->ci == NULL && t->cj != NULL && !t->skip) error("Invalid task");
  }
#endif

  /* Report the number of tasks we actually used */
  if (e->verbose)
    message(
        "Nr. of tasks: %d allocated tasks: %d ratio: %f memory use: %zd MB.",
        e->sched.nr_tasks, e->sched.size,
        (float)e->sched.nr_tasks / (float)e->sched.size,
        e->sched.size * sizeof(struct task) / (1024 * 1024));

  if (e->verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}

/**
 * @brief Fill the #space's task list.
 *
 * @param e The #engine we are working with.
 */
void engine_maketasks(struct engine *e) {

  struct space *s = e->s;
  struct scheduler *sched = &e->sched;
  struct cell *cells = s->cells_top;
  const int nr_cells = s->nr_cells;
  const ticks tic = getticks();

  const int with_feedback = (e->policy & engine_policy_feedback);
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_subgrid_radiation_feedback = feedback_radiation_subgrid_needed(
      with_stars, with_feedback, e->feedback_props);
  /* Radiation tasks only need hydro + stars (feedback pulls in the extra
   * radiation_out loop and wiring, handled separately below). */
  const int with_radiation_tasks = feedback_radiation_gather_tasks_needed(
      e->policy & engine_policy_hydro, with_stars, e->feedback_props);

  /* Re-set the scheduler. */
  scheduler_reset(sched, engine_estimate_nr_tasks(e));

  ticks tic2 = getticks();

  /* Construct the first hydro loop over neighbours */
  if (e->policy & engine_policy_hydro) {
    if (!s->with_zoom_region) {
      threadpool_map(&e->threadpool, engine_make_hydroloop_tasks_mapper, NULL,
                     s->nr_cells, 1, threadpool_auto_chunk_size, e);
    } else if (e->policy & engine_policy_hydro && s->with_zoom_region) {
      /* In the zoom case we only need to loop over the zoom cells which are the
       * first nr_zoom_cells pointers in cells_top.  */
      threadpool_map(&e->threadpool, engine_make_hydroloop_tasks_mapper, NULL,
                     s->zoom_props->nr_zoom_cells, 1,
                     threadpool_auto_chunk_size, e);
    }
  }

  if (e->verbose)
    message("Making hydro tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  tic2 = getticks();

  /* When running with self gravity we need to compute the P2P search delta.
   * This will be used to determine the search radius for the P2P until the next
   * rebuild. */
  if (e->policy & engine_policy_self_gravity) {
    engine_gravity_get_P2P_search_delta(e);
  }

  /* Add the self gravity tasks. */
  if (e->policy & engine_policy_self_gravity && !s->with_zoom_region) {
    threadpool_map(&e->threadpool, engine_make_self_gravity_tasks_mapper, NULL,
                   s->nr_cells, 1, threadpool_auto_chunk_size, e);
  } else if (e->policy & engine_policy_self_gravity && s->with_zoom_region) {
    /* Call the zoom region specific wrapper. This handles the pair tasks
     * between each cell grid explicitly. */
    zoom_engine_make_self_gravity_tasks(s, e);
  }

  if (e->verbose)
    message("Making gravity tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  /* Add the external gravity tasks. */
  if (e->policy & engine_policy_external_gravity)
    engine_make_external_gravity_tasks(e);

  if (e->sched.nr_tasks == 0 && (s->nr_gparts > 0 || s->nr_parts > 0))
    error("We have particles but no hydro or gravity tasks were created.");

  tic2 = getticks();

  /* Split the hydro/gravity tasks (radiation tasks do not exist yet, see
   * below). */
  scheduler_splittasks(sched, /*fof_tasks=*/0, e->verbose);

  if (e->verbose)
    message("Splitting tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  if (with_radiation_tasks) {
    tic2 = getticks();

    /* Stamp every cell that a density (hydro) self/pair task rests on
     * directly -- this is the would-be hydro.super, computed from the
     * now-final hydro split, before cell_set_super_hydro() has run. */
    threadpool_map(&e->threadpool, engine_radiation_stamp_hydro_attach_mapper,
                   sched->tasks, sched->nr_tasks, sizeof(struct task),
                   threadpool_auto_chunk_size, e);

#ifdef WITH_MPI
    /* A rank stamps from its own tasks only, and the tasks it holds over a
     * cell it does not own are a subset of the owner's, so its stamp on a
     * foreign cell can sit deeper than the owner's. Merge the owner's stamps
     * in before propagating: the radiation split reads the propagated flag,
     * and a split that differs across ranks puts the two ranks' radiation
     * pairs at different depths, which in turn mints the xv/rho channel at
     * different cells on the two sides. */
    if (e->nr_nodes > 1)
      proxy_hydro_attach_exchange(e->proxies, e->nr_proxies, s);
#endif

    /* Propagate the stamp down: a cell is at-or-below a hydro attach point
     * if it carries the stamp itself or an ancestor does. */
    threadpool_map(
        &e->threadpool, engine_radiation_propagate_hydro_attach_mapper, cells,
        nr_cells, sizeof(struct cell), threadpool_auto_chunk_size, e);

    if (e->verbose)
      message("Stamping hydro-attach flags took %.3f %s.",
              clocks_from_ticks(getticks() - tic2), clocks_getunit());

    tic2 = getticks();

    /* Now that the at-or-below-hydro-attach flag is available, create the
     * subgrid radiation tasks and split them: cell_can_split_pair/self_
     * radiation_subgrid_task() (cell.h) use that flag as their stop
     * condition. */

    /* The split checks also read each top cell's neighbour star reach. */
    space_radiation_set_neighbour_reach(s);

    const int nr_tasks_before_radiation = sched->nr_tasks;
    const int nr_radiation_top_cells =
        !s->with_zoom_region ? s->nr_cells : s->zoom_props->nr_zoom_cells;
    threadpool_map(&e->threadpool, engine_make_radiationloop_tasks_mapper, NULL,
                   nr_radiation_top_cells, 1, threadpool_auto_chunk_size, e);

    if (sched->nr_tasks > nr_tasks_before_radiation)
      scheduler_splittasks_radiation(sched, nr_tasks_before_radiation);

    if (e->verbose)
      message("Making and splitting radiation tasks took %.3f %s.",
              clocks_from_ticks(getticks() - tic2), clocks_getunit());
  }

#ifdef SWIFT_DEBUG_CHECKS
  /* Verify that we are not left with invalid tasks */
  for (int i = 0; i < e->sched.nr_tasks; ++i) {
    const struct task *t = &e->sched.tasks[i];
    if (t->ci == NULL && t->cj != NULL && !t->skip) error("Invalid task");
  }

  /* The hydro, star, sink and radiation stencils are built on the zoom grid
   * only, so no background cell may hold a baryon. */
  if (e->s->with_zoom_region) {
    for (int i = 0; i < e->s->zoom_props->nr_bkg_cells; i++) {
      const struct cell *c = &e->s->zoom_props->bkg_cells_top[i];
      if (c->hydro.count > 0 || c->stars.count > 0 || c->sinks.count > 0 ||
          c->black_holes.count > 0)
        error(
            "Background cell %d holds baryons (hydro=%d, stars=%d, sinks=%d, "
            "black holes=%d) outside the zoom region.",
            i, c->hydro.count, c->stars.count, c->sinks.count,
            c->black_holes.count);
    }
  }

  /* Verify that all local top-level zoom cells were reached during task
   * splitting */
  if (e->s->with_zoom_region) {
    for (int i = 0; i < e->s->zoom_props->nr_local_zoom_cells; i++) {
      struct cell *c =
          &e->s->cells_top[e->s->zoom_props->local_zoom_cells_top[i]];
      if (c->grav.count > 0 && !c->reached_in_task_split) {
        error(
            "Top-level zoom cell (ind=%d, cellID=%lld) with %d particles was "
            "never reached during task splitting! "
            "loc=[%g,%g,%g], width=[%g,%g,%g], type=%s, subtype=%s, split=%d, "
            "void_parent=%p, grav.super=%p, nodeID=%d, depth=%d",
            i, c->cellID, c->grav.count, c->loc[0], c->loc[1], c->loc[2],
            c->width[0], c->width[1], c->width[2], cellID_names[c->type],
            subcellID_names[c->subtype], c->split, (void *)c->void_parent,
            (void *)c->grav.super, c->nodeID, c->depth);
      }
    }
  }
#endif

  /* Free the old list of cell-task links. */
  if (e->links != NULL) swift_free("links", e->links);
  e->size_links = e->sched.nr_tasks * e->links_per_tasks;

#ifdef WITH_MPI
  /* The time-step exchange links one task to each non-empty proxy cell,
   * also on a rank that owns no particles and so has no tasks yet. */
  for (int pid = 0; pid < e->nr_proxies; pid++)
    e->size_links += e->proxies[pid].nr_cells_in + e->proxies[pid].nr_cells_out;
#endif

  /* Make sure that we have space for more links than last time. */
  if (e->size_links < e->nr_links * engine_rebuild_link_alloc_margin)
    e->size_links = e->nr_links * engine_rebuild_link_alloc_margin;

  /* Allocate the new link list */
  if ((e->links = (struct link *)swift_malloc(
           "links", sizeof(struct link) * e->size_links)) == NULL)
    error("Failed to allocate cell-task links.");
  e->nr_links = 0;

  tic2 = getticks();

  /* Count the number of tasks associated with each cell and
     store the density tasks in each cell, and make each sort
     depend on the sorts of its progeny. */
  threadpool_map(&e->threadpool, engine_count_and_link_tasks_mapper,
                 sched->tasks, sched->nr_tasks, sizeof(struct task),
                 threadpool_auto_chunk_size, e);

  if (e->verbose)
    message("Counting and linking tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  tic2 = getticks();

/* Re-set the tag counter. MPI tags are defined for top-level cells in
 * cell_set_super_mapper. */
#ifdef WITH_MPI
  cell_next_tag = 0;
#endif

  /* Now that the self/pair tasks are at the right level, set the super
   * pointers. */
  threadpool_map(&e->threadpool, cell_set_super_mapper, cells, nr_cells,
                 sizeof(struct cell), threadpool_auto_chunk_size, e);

  if (e->verbose)
    message("Setting super-pointers took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

#ifdef SWIFT_DEBUG_CHECKS
  /* Ground-truth check: the topmost cell carrying cell_flag_hydro_task_
   * attached in each branch must be exactly that branch's hydro.super,
   * pinning the split-time proxy to the real thing set above. */
  if (with_radiation_tasks) {
    threadpool_map(&e->threadpool,
                   engine_radiation_check_hydro_attach_matches_super_mapper,
                   cells, nr_cells, sizeof(struct cell),
                   threadpool_auto_chunk_size, e);

    /* Missing-link tripwire: every pair of geometrically
     * adjacent radiation_level cells must share a radiation_in link. Catches
     * the failure mode neither of the two checks above can see -- a link
     * that should exist but does not. */
    threadpool_map(
        &e->threadpool, engine_radiation_check_missing_links_mapper, NULL,
        !s->with_zoom_region ? s->nr_cells : s->zoom_props->nr_zoom_cells, 1,
        threadpool_auto_chunk_size, e);
  }
#endif

  /* In zoom land we need to set the void_super pointers on zoom cells now
   * that the super-pointers are known, then create the hierarchical void
   * tasks before all others. */
  if (e->s->with_zoom_region) {

    /* Set void_super pointers and handle any "superless" zoom top level
     * cells. */
    threadpool_map(&e->threadpool, zoom_cell_set_void_super_mapper,
                   s->zoom_props->zoom_cells_top, s->zoom_props->nr_zoom_cells,
                   sizeof(struct cell), threadpool_auto_chunk_size, e);

#ifdef SWIFT_DEBUG_CHECKS
    /* Check that all zoom cells have their void_super set correctly. */
    for (int i = 0; i < s->zoom_props->nr_zoom_cells; i++) {
      struct cell *c = &s->zoom_props->zoom_cells_top[i];
      if (c->void_super == NULL && c->void_parent != NULL &&
          c->void_parent->super != NULL)
        error(
            "Top level zoom cell has NULL void_super but non-NULL "
            "void_parent->super!");

      if (c->void_super != NULL && c->void_parent != NULL &&
          (c->void_super->type != cell_type_bkg ||
           c->void_super->subtype != cell_subtype_void))
        error(
            "Zoom cell at depth %d has non-void void_super (type=%s, "
            "subtype=%s)",
            c->depth, cellID_names[c->void_super->type],
            subcellID_names[c->void_super->subtype]);
    }
#endif

    /* Make the hierarchical void tasks. */
    zoom_engine_make_hierarchical_void_tasks(e);
  }

  /* Append hierarchical tasks to each cell. */
  threadpool_map(&e->threadpool, engine_make_hierarchical_tasks_mapper, cells,
                 nr_cells, sizeof(struct cell), threadpool_auto_chunk_size, e);

  tic2 = getticks();

  /* Run through the tasks and make force tasks for each density task.
     Each force task depends on the cell ghosts and unlocks the kick task
     of its super-cell. */
  if (e->policy & engine_policy_hydro) {

    /* Note that this does not scale well at all so we do not use the
     * threadpool version here until the reason for this is found.
     * We call the mapper function directly as if there was only 1 thread
     * in the pool. */
    engine_make_extra_hydroloop_tasks_mapper(sched->tasks, sched->nr_tasks, e);
    /* threadpool_map(&e->threadpool,
     * engine_make_extra_hydroloop_tasks_mapper, sched->tasks,
     * sched->nr_tasks, sizeof(struct task), threadpool_auto_chunk_size, e);
     */
  }

  if (e->verbose)
    message("Making extra hydroloop tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  tic2 = getticks();

  /* Run through the tasks and make force tasks for each radiation_in */
  if (with_subgrid_radiation_feedback) {

    /* Note that this does not scale well at all so we do not use the
     * threadpool version here until the reason for this is found.
     * We call the mapper function directly as if there was only 1 thread
     * in the pool. */
    engine_make_extra_radiationloop_tasks_mapper(sched->tasks, sched->nr_tasks,
                                                 e);
    /* threadpool_map(&e->threadpool,
     * engine_make_extra_radiationloop_tasks_mapper, sched->tasks,
     * sched->nr_tasks, sizeof(struct task), threadpool_auto_chunk_size, e); */
  }

  if (e->verbose)
    message("Making extra radiation subgrid tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  tic2 = getticks();

  /* Add the dependencies for the gravity stuff */
  if (e->policy &
      (engine_policy_self_gravity | engine_policy_external_gravity)) {

    threadpool_map(&e->threadpool, engine_link_gravity_tasks_mapper,
                   e->sched.tasks, e->sched.nr_tasks, sizeof(struct task),
                   threadpool_auto_chunk_size, e);
  }

  if (e->verbose)
    message("Linking gravity tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  tic2 = getticks();

#ifdef WITH_MPI
  /* Add the communication tasks if MPI is being used. */
  if (e->policy & engine_policy_mpi) {

    tic2 = getticks();

    /* Loop over the proxies and add the send tasks, which also generates the
     * cell tags for super-cells. */
    int max_num_send_cells = 0;
    for (int pid = 0; pid < e->nr_proxies; pid++)
      max_num_send_cells += e->proxies[pid].nr_cells_out;
    struct cell_type_pair *send_cell_type_pairs = NULL;
    if ((send_cell_type_pairs = (struct cell_type_pair *)malloc(
             sizeof(struct cell_type_pair) * max_num_send_cells)) == NULL)
      error("Failed to allocate temporary cell pointer list.");
    int num_send_cells = 0;

    for (int pid = 0; pid < e->nr_proxies; pid++) {

      /* Get a handle on the proxy. */
      struct proxy *p = &e->proxies[pid];

      for (int k = 0; k < p->nr_cells_out; k++) {
        send_cell_type_pairs[num_send_cells].ci = p->cells_out[k];
        send_cell_type_pairs[num_send_cells].cj = p->cells_in[0];
        send_cell_type_pairs[num_send_cells++].type = p->cells_out_type[k];
      }
    }

    threadpool_map(&e->threadpool, engine_addtasks_send_mapper,
                   send_cell_type_pairs, num_send_cells,
                   sizeof(struct cell_type_pair), threadpool_auto_chunk_size,
                   e);

    free(send_cell_type_pairs);

    if (e->verbose)
      message("Creating send tasks took %.3f %s.",
              clocks_from_ticks(getticks() - tic2), clocks_getunit());

    tic2 = getticks();

    /* Exchange the cell tags. */
    proxy_tags_exchange(e->proxies, e->nr_proxies, s);

    if (e->verbose)
      message("Exchanging cell tags took %.3f %s.",
              clocks_from_ticks(getticks() - tic2), clocks_getunit());

    tic2 = getticks();

    /* Loop over the proxies and add the recv tasks, which relies on having
     * the cell tags. */
    int max_num_recv_cells = 0;
    for (int pid = 0; pid < e->nr_proxies; pid++)
      max_num_recv_cells += e->proxies[pid].nr_cells_in;
    struct cell_type_pair *recv_cell_type_pairs = NULL;
    if ((recv_cell_type_pairs = (struct cell_type_pair *)malloc(
             sizeof(struct cell_type_pair) * max_num_recv_cells)) == NULL)
      error("Failed to allocate temporary cell pointer list.");
    int num_recv_cells = 0;
    for (int pid = 0; pid < e->nr_proxies; pid++) {

      /* Get a handle on the proxy. */
      struct proxy *p = &e->proxies[pid];
      for (int k = 0; k < p->nr_cells_in; k++) {
        recv_cell_type_pairs[num_recv_cells].ci = p->cells_in[k];
        /* Dummy destination-nodeID carrier for the inverted
         * send_part_hii_tag, mirroring the send
         * phase's own cj = p->cells_in[0] a few lines above. */
        recv_cell_type_pairs[num_recv_cells].cj = p->cells_in[0];
        recv_cell_type_pairs[num_recv_cells++].type = p->cells_in_type[k];
      }
    }
    threadpool_map(&e->threadpool, engine_addtasks_recv_mapper,
                   recv_cell_type_pairs, num_recv_cells,
                   sizeof(struct cell_type_pair), threadpool_auto_chunk_size,
                   e);
    free(recv_cell_type_pairs);

    /* Order an owner cell's possibly-multiple recv_part_hii_tag
     * tasks and anchor them behind its own hydro sends. Needs both the
     * send phase (owner's hydro sends, above) and the recv phase (the
     * hii-tag recvs themselves, just created) to have run. */
    if (with_radiation_tasks) engine_radiation_chain_hii_tag_recvs(e);

    if (e->verbose)
      message("Creating recv tasks took %.3f %s.",
              clocks_from_ticks(getticks() - tic2), clocks_getunit());
  }

  /* Allocate memory for foreign particles */
  engine_allocate_foreign_particles(e, /*fof=*/0);

#endif

  /* Report the number of tasks we actually used */
  if (e->verbose)
    message(
        "Nr. of tasks: %d allocated tasks: %d ratio: %f memory use: %zd MB.",
        e->sched.nr_tasks, e->sched.size,
        (float)e->sched.nr_tasks / (float)e->sched.size,
        e->sched.size * sizeof(struct task) / (1024 * 1024));

  /* Report the number of links we actually used */
  if (e->verbose)
    message(
        "Nr. of links: %zd allocated links: %zd ratio: %f memory use: %zd "
        "MB.",
        e->nr_links, e->size_links, (float)e->nr_links / (float)e->size_links,
        e->size_links * sizeof(struct link) / (1024 * 1024));

  /* Report the values that could have been used */
  if (e->verbose)
    message("Actual usage: tasks/cell: %f links/task: %f",
            (float)e->sched.nr_tasks / s->tot_cells,
            (float)e->nr_links / e->sched.nr_tasks);

  tic2 = getticks();

  /* Set the unlocks per task. */
  scheduler_set_unlocks(sched, &e->threadpool);

  if (e->verbose)
    message("Setting unlocks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  tic2 = getticks();

  /* Rank the tasks. */
  scheduler_ranktasks(sched);

  if (e->verbose)
    message("Ranking the tasks took %.3f %s.",
            clocks_from_ticks(getticks() - tic2), clocks_getunit());

  /* Weight the tasks. */
  scheduler_reweight(sched, e->verbose);

  /* Set the tasks age. */
  e->tasks_age = 0;

  if (e->verbose)
    message("took %.3f %s (including reweight).",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
}
