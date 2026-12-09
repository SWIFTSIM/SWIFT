/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2015 Peter W. Draper (p.w.draper@durham.ac.uk)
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

/* MPI headers. */
#ifdef WITH_MPI
#include <mpi.h>
#endif

/* This object's header. */
#include "runner.h"

/* Local headers. */
#include "chemistry.h"
#include "engine.h"
#include "feedback.h"
#include "scheduler.h"
#include "sink_properties.h"
#include "space_getsid.h"
#include "timers.h"

/* Import the gravity loop functions. */
#include "runner_doiact_grav.h"

/* Import radiation feedback loop function. Always included: the header
 * itself supplies a no-op stub for runner_do_stars_hii_ionization_feedback
 * when GEAR ionization feedback is compiled out. */
#include "runner_radiation_feedback.h"

/* Import the density loop functions. */
#define FUNCTION density
#define FUNCTION_TASK_LOOP TASK_LOOP_DENSITY
#include "runner_doiact_hydro.h"
#include "runner_doiact_undef.h"

/* Import the gradient loop functions (if required). */
#ifdef EXTRA_HYDRO_LOOP
#define FUNCTION gradient
#define FUNCTION_TASK_LOOP TASK_LOOP_GRADIENT
#include "runner_doiact_hydro.h"
#include "runner_doiact_undef.h"
#endif

/* Import the force loop functions. */
#define FUNCTION force
#define FUNCTION_TASK_LOOP TASK_LOOP_FORCE
#include "runner_doiact_hydro.h"
#include "runner_doiact_undef.h"

/* Import the chemistry flux prep loop functions. */
#ifdef EXTRA_CHEMISTRY_LOOP
#define FUNCTION chemistry_flux_prep
#define FUNCTION_TASK_LOOP TASK_LOOP_CHEMISTRY_FLUX_PREP
#include "runner_doiact_hydro.h"
#include "runner_doiact_undef.h"
#endif

/* Import the limiter loop functions. */
#define FUNCTION limiter
#define FUNCTION_TASK_LOOP TASK_LOOP_LIMITER
#include "runner_doiact_limiter.h"
#include "runner_doiact_undef.h"

/* Import the stars density loop functions. */
#define FUNCTION density
#define FUNCTION_TASK_LOOP TASK_LOOP_DENSITY
#include "runner_doiact_stars.h"
#include "runner_doiact_undef.h"

#ifdef EXTRA_STAR_LOOPS_1

/* Import the stars prepare1 loop functions. */
#define FUNCTION prep1
#define FUNCTION_TASK_LOOP TASK_LOOP_STARS_PREP1
#include "runner_doiact_stars.h"
#include "runner_doiact_undef.h"

#endif /* EXTRA_STAR_LOOPS_1 */

#ifdef EXTRA_STAR_LOOPS_2

/* Import the stars prepare2 loop functions. */
#define FUNCTION prep2
#define FUNCTION_TASK_LOOP TASK_LOOP_STARS_PREP2
#include "runner_doiact_stars.h"
#include "runner_doiact_undef.h"

#endif /* EXTRA_STAR_LOOPS_2 */

#ifdef EXTRA_STAR_LOOPS_3

/* Check that we have enabled the first two loops */
#if !defined(EXTRA_STAR_LOOPS_1) && !defined(EXTRA_STAR_LOOPS_2)
#error \
    "Third-star neighbour loops require first and second-star neighbour loops. Enable EXTRA_STAR_LOOPS_1, EXTRA_STAR_LOOPS_2  in src/feedback.h."
#endif

/* Import the stars prepare3 loop functions. */
#define FUNCTION prep3
#define FUNCTION_TASK_LOOP TASK_LOOP_STARS_PREP3
#include "runner_doiact_stars.h"
#include "runner_doiact_undef.h"

#endif /* EXTRA_STAR_LOOPS_3 */

#ifdef EXTRA_STAR_LOOPS_4

/* TODO: This and the one below need to be checked again */
/* Check that we have enabled the first three loops */
#if !defined(EXTRA_STAR_LOOPS_1) && !defined(EXTRA_STAR_LOOPS_2) || \
    !defined(EXTRA_STAR_LOOPS_3)
#error \
    "Fourth-star neighbour loops require the first three neighbour loops. Enable EXTRA_STAR_LOOPS_1, EXTRA_STAR_LOOPS_2 and EXTRA_STAR_LOOPS_3 in src/feedback.h."
#endif

/* Import the stars prepare4 loop functions. */
#define FUNCTION prep4
#define FUNCTION_TASK_LOOP TASK_LOOP_STARS_PREP4
#include "runner_doiact_stars.h"
#include "runner_doiact_undef.h"

#endif /* EXTRA_STAR_LOOPS_4 */

/* Import the stars feedback loop functions. */
#define FUNCTION feedback
#define FUNCTION_TASK_LOOP TASK_LOOP_FEEDBACK
#include "runner_doiact_stars.h"
#include "runner_doiact_undef.h"

/* Import the black hole density loop functions. */
#define FUNCTION density
#define FUNCTION_TASK_LOOP TASK_LOOP_DENSITY
#include "runner_doiact_black_holes.h"
#include "runner_doiact_undef.h"

/* Import the black hole feedback loop functions. */
#define FUNCTION swallow
#define FUNCTION_TASK_LOOP TASK_LOOP_SWALLOW
#include "runner_doiact_black_holes.h"
#include "runner_doiact_undef.h"

/* Import the black hole feedback loop functions. */
#define FUNCTION feedback
#define FUNCTION_TASK_LOOP TASK_LOOP_FEEDBACK
#include "runner_doiact_black_holes.h"
#include "runner_doiact_undef.h"

/* Import the sink density loop functions. */
#define FUNCTION density
#define FUNCTION_TASK_LOOP TASK_LOOP_DENSITY
#include "runner_doiact_sinks.h"
#include "runner_doiact_undef.h"

/* Import the sink swallow loop functions. */
#define FUNCTION swallow
#define FUNCTION_TASK_LOOP TASK_LOOP_SWALLOW
#include "runner_doiact_sinks.h"
#include "runner_doiact_undef.h"

/* Import the sink formation gas loop function declarations. */
#define FUNCTION prep_sink_formation
#define FUNCTION_TASK_LOOP TASK_LOOP_PREP_SINK_FORMATION
#include "runner_doiact_hydro_aperture.h"
#include "runner_doiact_undef.h"

/* Import the sink formation sink (overlap) loop function declarations. */
#include "runner_doiact_hydro_sink_aperture.h"

/* Import the RT gradient loop functions */
#define FUNCTION rt_gradient
#define FUNCTION_TASK_LOOP TASK_LOOP_RT_GRADIENT
#include "runner_doiact_hydro.h"
#include "runner_doiact_undef.h"

/* Import the RT transport (force) loop functions. */
#define FUNCTION rt_transport
#define FUNCTION_TASK_LOOP TASK_LOOP_RT_TRANSPORT
#include "runner_doiact_hydro.h"
#include "runner_doiact_undef.h"

/* likwid markers. */
#ifdef WITH_LIKWID
#include "likwid_wrapper.h"
#endif

#ifdef SWIFT_DEBUG_CHECKS

/**
 * @brief Verify that one side of a stars feedback task had its stars ghost
 * chain (`ghost_in`/`ghost_out`) actually run this step, if that side's own
 * stars are active.
 *
 * `cell_unskip.c`'s pair-task activation for the stars density/feedback
 * loops uses the "either side active" pattern (activates on
 * `ci_active || cj_active`), but the `stars.ghost_in`/`stars.ghost_out`
 * chain that sequences density before feedback is only *activated* via the
 * catch-all gated on `cell_need_activating_stars(c, ...)` for the cell
 * itself, never from a neighbour's activity. That is the same structural
 * gap that caused the sink-sink swallow bug fixed by a722fbb14.
 *
 * `engine_maketasks.c` unconditionally wires `scheduler_addunlock(sched,
 * side->hydro.super->stars.ghost_out, t_star_feedback)` for every feedback
 * task, so if the edge is intact, `ghost_out` (and transitively `ghost_in`)
 * must have already run by the time the feedback task using it starts.
 * `task->skip` cannot detect a stale ghost here: it is reset to 1 both when
 * a task is never activated and when it completes normally (see
 * `scheduler_enqueue()`/`scheduler_done()`). `task->ti_run` is the reliable
 * signal: implicit tasks such as the ghosts are stamped with `e->ti_current`
 * in `scheduler_enqueue()` only when they actually run this step.
 *
 * @param e The #engine.
 * @param t The running stars feedback #task.
 * @param c The #cell to check (may be NULL for a self task's `cj`).
 */
static void runner_check_star_feedback_ghost_ran(const struct engine *e,
                                                 const struct task *t,
                                                 const struct cell *c) {

  if (c == NULL || c->nodeID != e->nodeID || c->stars.count == 0) return;
  if (!cell_is_active_stars(c, e)) return;

  const struct cell *sup = c->hydro.super;
  const struct task *gin = sup->stars.ghost_in;
  const struct task *gout = sup->stars.ghost_out;

  if (gin == NULL || gout == NULL) return;

  if (gin->ti_run != e->ti_current || gout->ti_run != e->ti_current)
    error(
        "Stars feedback task is running for an active-stars cell whose "
        "ghost chain did not run this step! sub=%s cellID=%lld depth=%d "
        "supID=%lld supdepth=%d scount=%d ti_current=%lld "
        "ghost_in: skip=%d ti_run=%lld ghost_out: skip=%d ti_run=%lld",
        subtaskID_names[t->subtype], c->cellID, c->depth, sup->cellID,
        sup->depth, c->stars.count, (long long)e->ti_current, gin->skip,
        (long long)gin->ti_run, gout->skip, (long long)gout->ti_run);
}
#endif /* SWIFT_DEBUG_CHECKS */

/**
 * @brief The #runner main thread routine.
 *
 * @param data A pointer to this thread's data.
 */
void *runner_main(void *data) {

  struct runner *r = (struct runner *)data;
  struct engine *e = r->e;
  struct scheduler *sched = &e->sched;

  /* The sink properties are NULL in the stand-alone FoF tool. */
  const struct sink_props *sink_properties = e->sink_properties;
  const float sink_cut_off_radius =
      sink_formation_gas_loop_is_active(sink_properties)
          ? sink_formation_gas_loop_r_cut(sink_properties)
          : -1.f;

#ifdef WITH_LIKWID
  swift_likwid_marker_start_region("runner_main");
#endif
  /* Main loop. */
  while (1) {

    /* Wait at the barrier. */
    engine_barrier(e);

    /* Can we go home yet? */
    if (e->step_props & engine_step_prop_done) break;

    /* Re-set the pointer to the previous task, as there is none. */
    struct task *t = NULL;
    struct task *prev = NULL;

    /* Loop while there are tasks... */
    while (1) {

      /* If there's no old task, try to get a new one. */
      if (t == NULL) {

        /* Get the task. */
        TIMER_TIC
        t = scheduler_gettask(sched, r->qid, prev);
        TIMER_TOC(timer_gettask);

        /* Did I get anything? */
        if (t == NULL) break;
      }

      /* Get the cells. */
      struct cell *ci = t->ci;
      struct cell *cj = t->cj;

#ifdef SWIFT_DEBUG_TASKS
      /* Mark the thread we run on */
      t->rid = r->cpuid;

      /* And recover the pair direction */
      if (t->type == task_type_pair) {
        struct cell *ci_temp = ci;
        struct cell *cj_temp = cj;
        double shift[3];
        t->sid = space_getsid_and_swap_cells(e->s, &ci_temp, &cj_temp, shift);
      } else {
        t->sid = -1;
      }
#endif

#ifdef SWIFT_DEBUG_CHECKS
      /* Check that we haven't scheduled an inactive task */
      t->ti_run = e->ti_current;
      /* Store the task that will be running (for debugging only) */
      r->t = t;

      /* Ensure void cells only have one of their allowed tasks. */
      if (ci->subtype == cell_subtype_void &&
          !(t->type == task_type_grav_down || t->type == task_type_grav_mm ||
            t->type == task_type_grav_long_range ||
            t->type == task_type_init_grav)) {
        error("Void cell with task (%s/%s).", taskID_names[t->type],
              subtaskID_names[t->subtype]);
      }

      if (t->subtype == task_subtype_stars_feedback &&
          (t->type == task_type_self || t->type == task_type_pair)) {
        runner_check_star_feedback_ghost_ran(e, t, ci);
        runner_check_star_feedback_ghost_ran(e, t, cj);
      }
#endif

      const ticks task_beg = getticks();
      /* Different types of tasks... */
      switch (t->type) {

        case task_type_self:
          if (t->subtype == task_subtype_grav)
            runner_doself_recursive_grav(r, ci, 1);
          else if (t->subtype == task_subtype_external_grav)
            runner_do_grav_external(r, ci, 1);
          else if (t->subtype == task_subtype_density) {
            runner_dosub_self1_density(r, ci, /*h_hi=*/FLT_MAX, 1);
          }
#ifdef EXTRA_HYDRO_LOOP
          else if (t->subtype == task_subtype_gradient)
#ifdef EXTRA_HYDRO_LOOP_TYPE2
            runner_dosub_self2_gradient(r, ci, /*h_hi=*/FLT_MAX, 1);
#else
            runner_dosub_self1_gradient(r, ci, /*h_hi=*/FLT_MAX, 1);
#endif
#endif
          else if (t->subtype == task_subtype_force)
            runner_dosub_self2_force(r, ci, /*h_hi=*/FLT_MAX, 1);
#ifdef EXTRA_CHEMISTRY_LOOP
          else if (t->subtype == task_subtype_chemistry_flux_prep)
            runner_dosub_self2_chemistry_flux_prep(r, ci, /*h_hi=*/FLT_MAX, 1);
#endif
          else if (t->subtype == task_subtype_limiter)
            runner_dosub_self1_limiter(r, ci, /*h_hi=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_stars_density)
            runner_dosub_self_stars_density(r, ci, /*offset=*/t->flags,
                                            /*ntasks=*/STARS_SELF_NTASK,
                                            /*h_hi=*/FLT_MAX, 1);
#ifdef EXTRA_STAR_LOOPS_1
          else if (t->subtype == task_subtype_stars_prep1)
            runner_dosub_self_stars_prep1(r, ci, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi=*/FLT_MAX, 1);
#endif
#ifdef EXTRA_STAR_LOOPS_2
          else if (t->subtype == task_subtype_stars_prep2)
            runner_dosub_self_stars_prep2(r, ci, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi=*/FLT_MAX, 1);
#endif
#ifdef EXTRA_STAR_LOOPS_3
          else if (t->subtype == task_subtype_stars_prep3)
            runner_dosub_self_stars_prep3(r, ci, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi=*/FLT_MAX, 1);
#endif
#ifdef EXTRA_STAR_LOOPS_4
          else if (t->subtype == task_subtype_stars_prep4)
            runner_dosub_self_stars_prep4(r, ci, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi=*/FLT_MAX, 1);
#endif
          else if (t->subtype == task_subtype_stars_feedback)
            runner_dosub_self_stars_feedback(r, ci, /*offset=*/0, /*ntasks=*/1,
                                             /*h_hi=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_bh_density)
            runner_dosub_self_bh_density(r, ci, 1);
          else if (t->subtype == task_subtype_bh_swallow)
            runner_dosub_self_bh_swallow(r, ci, 1);
          else if (t->subtype == task_subtype_do_gas_swallow)
            runner_do_gas_swallow_self(r, ci, 1);
          else if (t->subtype == task_subtype_do_bh_swallow)
            runner_do_bh_swallow_self(r, ci, 1);
          else if (t->subtype == task_subtype_bh_feedback)
            runner_dosub_self_bh_feedback(r, ci, 1);
          else if (t->subtype == task_subtype_rt_gradient)
            runner_dosub_self1_rt_gradient(r, ci, /*h_hi=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_rt_transport)
            runner_dosub_self2_rt_transport(r, ci, /*h_hi=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_sink_density)
            runner_dosub_self_sinks_density(r, ci, 1);
          else if (t->subtype == task_subtype_sink_swallow)
            runner_dosub_self_sinks_swallow(r, ci, 1);
          else if (t->subtype == task_subtype_sink_do_gas_swallow)
            runner_do_sinks_gas_swallow_self(r, ci, 1);
          else if (t->subtype == task_subtype_sink_do_sink_swallow)
            runner_do_sinks_sink_swallow_self(r, ci, 1);
          else if (t->subtype == task_subtype_sink_formation_gas)
            runner_dosub_self1_hydro_aperture_prep_sink_formation(
                r, ci, sink_cut_off_radius, /*gettimer=*/1);
          else if (t->subtype == task_subtype_sink_formation_sink)
            runner_dosub_self1_hydro_sink_aperture_prep_sink_formation_sink(
                r, ci, sink_cut_off_radius, /*gettimer=*/1);
          else
            error("Unknown/invalid task subtype (%s/%s).",
                  taskID_names[t->type], subtaskID_names[t->subtype]);
          break;

        case task_type_pair:
          if (t->subtype == task_subtype_grav)
            runner_dopair_recursive_grav(r, ci, cj, 1);
          else if (t->subtype == task_subtype_density) {
            runner_dosub_pair1_density(r, ci, cj, /*h_hi=*/FLT_MAX, 1);
          }
#ifdef EXTRA_HYDRO_LOOP
          else if (t->subtype == task_subtype_gradient)
#ifdef EXTRA_HYDRO_LOOP_TYPE2
            runner_dosub_pair2_gradient(r, ci, cj, /*h_hi=*/FLT_MAX, 1);
#else
            runner_dosub_pair1_gradient(r, ci, cj, /*h_hi=*/FLT_MAX, 1);
#endif
#endif
          else if (t->subtype == task_subtype_force)
            runner_dosub_pair2_force(r, ci, cj, /*h_hi=*/FLT_MAX, 1);
#ifdef EXTRA_CHEMISTRY_LOOP
          else if (t->subtype == task_subtype_chemistry_flux_prep)
            runner_dosub_pair2_chemistry_flux_prep(r, ci, cj,
                                                   /*h_hi=*/FLT_MAX, 1);
#endif
          else if (t->subtype == task_subtype_limiter)
            runner_dosub_pair1_limiter(r, ci, cj, /*h_hi=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_stars_density)
            runner_dosub_pair_stars_density(r, ci, cj, /*offset=*/0,
                                            /*ntasks=*/1, /*h_hi_i=*/FLT_MAX,
                                            /*h_hi_j=*/FLT_MAX, 1);
#ifdef EXTRA_STAR_LOOPS_1
          else if (t->subtype == task_subtype_stars_prep1)
            runner_dosub_pair_stars_prep1(r, ci, cj, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi_i=*/FLT_MAX,
                                          /*h_hi_j=*/FLT_MAX, 1);
#endif
#ifdef EXTRA_STAR_LOOPS_2
          else if (t->subtype == task_subtype_stars_prep2)
            runner_dosub_pair_stars_prep2(r, ci, cj, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi_i=*/FLT_MAX,
                                          /*h_hi_j=*/FLT_MAX, 1);
#endif
#ifdef EXTRA_STAR_LOOPS_3
          else if (t->subtype == task_subtype_stars_prep3)
            runner_dosub_pair_stars_prep3(r, ci, cj, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi_i=*/FLT_MAX,
                                          /*h_hi_j=*/FLT_MAX, 1);
#endif
#ifdef EXTRA_STAR_LOOPS_4
          else if (t->subtype == task_subtype_stars_prep4)
            runner_dosub_pair_stars_prep4(r, ci, cj, /*offset=*/0, /*ntasks=*/1,
                                          /*h_hi_i=*/FLT_MAX,
                                          /*h_hi_j=*/FLT_MAX, 1);
#endif
          else if (t->subtype == task_subtype_stars_feedback)
            runner_dosub_pair_stars_feedback(r, ci, cj, /*offset=*/0,
                                             /*ntasks=*/1, /*h_hi_i=*/FLT_MAX,
                                             /*h_hi_j=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_bh_density)
            runner_dosub_pair_bh_density(r, ci, cj, 1);
          else if (t->subtype == task_subtype_bh_swallow)
            runner_dosub_pair_bh_swallow(r, ci, cj, 1);
          else if (t->subtype == task_subtype_do_gas_swallow)
            runner_do_gas_swallow_pair(r, ci, cj, 1);
          else if (t->subtype == task_subtype_do_bh_swallow)
            runner_do_bh_swallow_pair(r, ci, cj, 1);
          else if (t->subtype == task_subtype_bh_feedback)
            runner_dosub_pair_bh_feedback(r, ci, cj, 1);
          else if (t->subtype == task_subtype_rt_gradient)
            runner_dosub_pair1_rt_gradient(r, ci, cj, /*h_hi=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_rt_transport)
            runner_dosub_pair2_rt_transport(r, ci, cj, /*h_hi=*/FLT_MAX, 1);
          else if (t->subtype == task_subtype_sink_density)
            runner_dosub_pair_sinks_density(r, ci, cj, 1);
          else if (t->subtype == task_subtype_sink_swallow)
            runner_dosub_pair_sinks_swallow(r, ci, cj, 1);
          else if (t->subtype == task_subtype_sink_do_gas_swallow)
            runner_do_sinks_gas_swallow_pair(r, ci, cj, 1);
          else if (t->subtype == task_subtype_sink_do_sink_swallow)
            runner_do_sinks_sink_swallow_pair(r, ci, cj, 1);
          else if (t->subtype == task_subtype_sink_formation_gas)
            runner_dosub_pair1_hydro_aperture_prep_sink_formation(
                r, ci, cj, sink_cut_off_radius, /*gettimer=*/1);
          else if (t->subtype == task_subtype_sink_formation_sink)
            runner_dosub_pair1_hydro_sink_aperture_prep_sink_formation_sink(
                r, ci, cj, sink_cut_off_radius, /*gettimer=*/1);
          else
            error("Unknown/invalid task subtype (%s/%s).",
                  taskID_names[t->type], subtaskID_names[t->subtype]);
          break;

        case task_type_sort:
          /* Cleanup only if any of the indices went stale. */
          runner_do_hydro_sort(
              r, ci, t->flags,
              ci->hydro.dx_max_sort_old > space_maxreldx * ci->dmin,
              /*lock=*/0, cell_get_flag(ci, cell_flag_rt_requests_sort),
              /*clock=*/1);
          /* Reset the sort flags as our work here is done. */
          t->flags = 0;
          break;
        case task_type_rt_sort:
          /* Cleanup only if any of the indices went stale.
           * NOTE: we check whether we reset the sort flags when the
           * recv tasks are running. Cells without an RT recv task
           * don't have rt_sort tasks. */
          runner_do_hydro_sort(
              r, ci, t->flags,
              ci->hydro.dx_max_sort_old > space_maxreldx * ci->dmin,
              /*lock=*/0, /*rt_requests_sorts=*/1, /*clock=*/1);
          /* Reset the sort flags as our work here is done. */
          t->flags = 0;
          break;
        case task_type_stars_sort:
          /* Cleanup only if any of the indices went stale. */
          runner_do_stars_sort(
              r, ci, t->flags,
              ci->stars.dx_max_sort_old > space_maxreldx * ci->dmin, 1);
          /* Reset the sort flags as our work here is done. */
          t->flags = 0;
          break;
        case task_type_init_grav:
          runner_do_init_grav(r, ci, 1);
          break;
        case task_type_ghost:
          runner_do_ghost(r, ci, t->flags, HYDRO_GHOST_NTASK, 1);
          break;
#ifdef EXTRA_HYDRO_LOOP
        case task_type_extra_ghost:
          runner_do_extra_ghost(r, ci, 1);
          break;
#endif
        case task_type_chemistry_flux_ghost:
          runner_do_chemistry_flux_ghost(r, ci, 1);
          break;
        case task_type_stars_ghost:
          runner_do_stars_ghost(r, ci, t->flags, STARS_GHOST_NTASK, 1);
          break;
        case task_type_bh_density_ghost:
          runner_do_black_holes_density_ghost(r, ci, 1);
          break;
        case task_type_bh_swallow_ghost3:
          runner_do_black_holes_swallow_ghost(r, ci, 1);
          break;
        case task_type_sink_density_ghost:
          runner_do_sinks_density_ghost(r, ci, 1);
          break;
        case task_type_drift_part:
          runner_do_drift_part(r, ci, 1);
          break;
        case task_type_drift_spart:
          runner_do_drift_spart(r, ci, 1);
          break;
        case task_type_drift_sink:
          runner_do_drift_sink(r, ci, 1);
          break;
        case task_type_drift_bpart:
          runner_do_drift_bpart(r, ci, 1);
          break;
        case task_type_drift_gpart:
          runner_do_drift_gpart(r, ci, 1);
          break;
        case task_type_kick1:
          runner_do_kick1(r, ci, 1);
          break;
        case task_type_kick2:
          runner_do_kick2(r, ci, 1);
          break;
        case task_type_end_hydro_force:
          runner_do_end_hydro_force(r, ci, 1);
          break;
        case task_type_end_grav_force:
          runner_do_end_grav_force(r, ci, 1);
          break;
        case task_type_csds:
          runner_do_csds(r, ci, 1);
          break;
        case task_type_timestep:
          runner_do_timestep(r, ci, 1);
          break;
        case task_type_timestep_limiter:
          runner_do_limiter(r, ci, 0, 1);
          break;
        case task_type_timestep_sync:
          runner_do_sync(r, ci, 0, 1);
          break;
        case task_type_collect:
          runner_do_timestep_collect(r, ci, 1);
          break;
        case task_type_rt_collect_times:
          runner_do_collect_rt_times(r, ci, 1);
          break;
#ifdef WITH_MPI
        case task_type_send:
          if (t->subtype == task_subtype_tend) {
            free(t->buff);
            /* TODO: sf_sinks and sf will use the same function and
               structs. Hence, add  || (t->subtype ==
               task_subtype_sf_sinks_counts) */
          } else if (t->subtype == task_subtype_sf_counts) {
            free(t->buff);
          } else if (t->subtype == task_subtype_grav_counts) {
            free(t->buff);
          } else if (t->subtype == task_subtype_part_swallow) {
            free(t->buff);
          } else if (t->subtype == task_subtype_bpart_merger) {
            free(t->buff);
          } else if (t->subtype == task_subtype_sink_formation_counts) {
            free(t->buff);
          } else if (t->subtype == task_subtype_sink_gas_swallow) {
            free(t->buff);
          } else if (t->subtype == task_subtype_sink_merger) {
            free(t->buff);
          } else if (t->subtype == task_subtype_limiter) {
            free(t->buff);
          } else if (t->subtype == task_subtype_chemistry_flux_prep) {
            free(t->buff);
          } else if (t->subtype == task_subtype_part_sink_formation) {
            free(t->buff);
          } else if (t->subtype == task_subtype_gpart) {
            free(t->buff);
          } else if (t->subtype == task_subtype_fof) {
            free(t->buff);
          } else if (t->subtype == task_subtype_part_hii_tag) {
            free(t->buff);
          } else if (t->subtype == task_subtype_part_hii_state) {
            free(t->buff);
          }
          break;
        case task_type_recv:
          if (t->subtype == task_subtype_tend) {
            cell_unpack_end_step(ci, (struct pcell_step *)t->buff);
            free(t->buff);
            /* TODO: sf_sinks and sf will use the same function and
               structs. Hence, add  || (t->subtype ==
               task_subtype_sf_sinks_counts) */
          } else if (t->subtype == task_subtype_sf_counts) {
            cell_unpack_sf_counts(ci, (struct pcell_sf_stars *)t->buff);
#ifdef SWIFT_DEBUG_CHECKS
            cell_debug_stamp_sf_counts_recv(ci, r->e->ti_current);
#endif
            cell_clear_stars_sort_flags(ci, /*clear_unused_flags=*/0);
            free(t->buff);
          } else if (t->subtype == task_subtype_grav_counts) {
            cell_unpack_grav_counts(ci, (struct pcell_sf_grav *)t->buff);

            /* The counts just moved: re-derive the pointers the gpart recv
             * will be posted into. */
            const int count_relinked =
                cell_relink_foreign_gparts(ci, ci->grav.parts_foreign_rebuild);
            if (count_relinked > ci->grav.count_total)
              error(
                  "Foreign gparts no longer fit the slice reserved at the "
                  "last rebuild! count_relinked=%d count_total=%d",
                  count_relinked, ci->grav.count_total);
#ifdef SWIFT_DEBUG_CHECKS
            cell_debug_stamp_grav_counts_recv(ci, r->e->ti_current);
#endif
            free(t->buff);
          } else if (t->subtype == task_subtype_sink_formation_counts) {
            cell_unpack_sink_formation_counts(
                ci, (struct pcell_sink_formation_sinks *)t->buff);
            free(t->buff);
          } else if (t->subtype == task_subtype_xv) {
            runner_do_recv_part(r, ci, 1, 1);
          } else if (t->subtype == task_subtype_rho) {
            runner_do_recv_part(r, ci, 0, 1);
          } else if (t->subtype == task_subtype_gradient) {
            runner_do_recv_part(r, ci, 0, 1);
          } else if (t->subtype == task_subtype_rt_gradient) {
            runner_do_recv_part(r, ci, 2, 1);
          } else if (t->subtype == task_subtype_rt_transport) {
            runner_do_recv_part(r, ci, -1, 1);
          } else if (t->subtype == task_subtype_part_swallow) {
            cell_unpack_part_swallow(ci,
                                     (struct black_holes_part_data *)t->buff);
            free(t->buff);
          } else if (t->subtype == task_subtype_bpart_merger) {
            cell_unpack_bpart_swallow(ci,
                                      (struct black_holes_bpart_data *)t->buff);
            free(t->buff);
          } else if (t->subtype == task_subtype_sink_gas_swallow) {
            cell_unpack_sink_gas_swallow(ci, (struct sink_part_data *)t->buff);
            free(t->buff);
          } else if (t->subtype == task_subtype_sink_merger) {
            cell_unpack_sink_swallow(ci, (struct sink_sink_data *)t->buff);
            free(t->buff);
          } else if (t->subtype == task_subtype_limiter ||
                     t->subtype == task_subtype_chemistry_flux_prep ||
                     t->subtype == task_subtype_part_sink_formation) {
            /* Nothing to do here. Unpacking done in a separate task */
          } else if (t->subtype == task_subtype_gpart) {
            runner_do_recv_gpart(r, ci, 1);
          } else if (t->subtype == task_subtype_fof) {
            /* Nothing to do here. */
          } else if (t->subtype == task_subtype_spart_density) {
            runner_do_recv_spart(r, ci, 1, 1);
          } else if (t->subtype == task_subtype_part_prep1) {
            runner_do_recv_part(r, ci, 0, 1);
          } else if (t->subtype == task_subtype_spart_prep2) {
            runner_do_recv_spart(r, ci, 0, 1);
          } else if (t->subtype == task_subtype_spart_prep3) {
            runner_do_recv_spart(r, ci, 0, 1);
          } else if (t->subtype == task_subtype_spart_prep4) {
            runner_do_recv_spart(r, ci, 0, 1);
          } else if (t->subtype == task_subtype_bpart_rho) {
            runner_do_recv_bpart(r, ci, 1, 1);
          } else if (t->subtype == task_subtype_sink_rho ||
                     t->subtype == task_subtype_sink_xv) {
            runner_do_recv_sink(r, ci, 1, 1);
          } else if (t->subtype == task_subtype_bpart_feedback) {
            runner_do_recv_bpart(r, ci, 0, 1);
          } else if (t->subtype == task_subtype_part_hii_tag) {
            /* Owner-side application of the computing rank's tag report,
             * merged by the (r2, star_id) tiebreak. */
            long long collisions = 0;
            double forfeited = 0.;
            cell_unpack_part_hii_tag(ci, (struct hii_tag_report *)t->buff,
                                     &collisions, &forfeited);
#ifdef SWIFT_DEBUG_CHECKS
            if (collisions > 0) {
              atomic_add(&e->radiation_hii_merge_collision_count_local,
                         collisions);
              atomic_add_d(&e->radiation_hii_forfeited_budget_local, forfeited);
            }
#endif
            free(t->buff);
          } else if (t->subtype == task_subtype_part_hii_state) {
            /* Foreign-copy application of the owner's post-cooling
             * state. */
            cell_unpack_part_hii_state(ci, (struct hii_state_update *)t->buff);
            free(t->buff);
          } else {
            error("Unknown/invalid task subtype (%d).", t->subtype);
          }
          break;

        case task_type_pack:
          if (t->subtype == task_subtype_limiter) {
            runner_do_pack_limiter(r, ci, &t->buff, 1);
            task_get_unique_dependent(t)->buff = t->buff;
          } else if (t->subtype == task_subtype_chemistry_flux_prep) {
            runner_do_pack_chemistry_flux_prep(r, ci, &t->buff, 1);
            task_get_unique_dependent(t)->buff = t->buff;
          } else if (t->subtype == task_subtype_part_sink_formation) {
            runner_do_pack_sink_formation_gas(r, ci, &t->buff, 1);
            task_get_unique_dependent(t)->buff = t->buff;
          } else if (t->subtype == task_subtype_gpart) {
            runner_do_pack_gpart(r, ci, &t->buff, 1);
            task_get_unique_dependent(t)->buff = t->buff;
          } else if (t->subtype == task_subtype_fof) {
            runner_do_pack_fof(r, ci, &t->buff, 1);
            task_get_unique_dependent(t)->buff = t->buff;
          } else {
            error("Unknown/invalid task subtype (%d).", t->subtype);
          }
          break;
        case task_type_unpack:
          if (t->subtype == task_subtype_limiter) {
            runner_do_unpack_limiter(r, ci, t->buff, 1);
          } else if (t->subtype == task_subtype_chemistry_flux_prep) {
            runner_do_unpack_chemistry_flux_prep(r, ci, t->buff, 1);
          } else if (t->subtype == task_subtype_part_sink_formation) {
            runner_do_unpack_sink_formation_gas(r, ci, t->buff, 1);
          } else {
            error("Unknown/invalid task subtype (%d).", t->subtype);
          }
          break;
#endif
        case task_type_grav_down:
          runner_do_grav_down(r, t->ci, 1);
          break;
        case task_type_grav_long_range:
          runner_do_grav_long_range(r, t->ci, 1);
          break;
        case task_type_grav_mm:
          runner_dopair_grav_mm_progenies(r, t->flags, t->ci, t->cj);
          break;
        case task_type_cooling:
          runner_do_cooling(r, t->ci, t->flags, HYDRO_COOLING_NTASK, 1);
          break;
        case task_type_star_formation:
          runner_do_star_formation(r, t->ci, 1);
          break;
        case task_type_star_formation_sink:
          runner_do_star_formation_sink(r, t->ci, 1);
          break;
        case task_type_stars_resort:
          runner_do_stars_resort(r, t->ci, 1);
          break;
        case task_type_sink_formation:
          runner_do_sink_formation(r, t->ci);
          break;
        case task_type_fof_self:
          runner_do_fof_search_self(r, t->ci, 1);
          break;
        case task_type_fof_pair:
          runner_do_fof_search_pair(r, t->ci, t->cj, 1);
          break;
        case task_type_fof_attach_self:
          runner_do_fof_attach_self(r, t->ci, 1);
          break;
        case task_type_fof_attach_pair:
          runner_do_fof_attach_pair(r, t->ci, t->cj, 1);
          break;
        case task_type_neutrino_weight:
          runner_do_neutrino_weighting(r, ci, 1);
          break;
        case task_type_rt_ghost1:
          runner_do_rt_ghost1(r, t->ci, 1);
          break;
        case task_type_rt_ghost2:
          runner_do_rt_ghost2(r, t->ci, 1);
          break;
        case task_type_rt_tchem:
          runner_do_rt_tchem(r, t->ci, 1);
          break;
        case task_type_rt_advance_cell_time:
          runner_do_rt_advance_cell_time(r, t->ci, 1);
          break;
        case task_type_stars_hii_ionization_feedback:
          runner_do_stars_hii_ionization_feedback(r, t->ci, 1);
          break;
        default:
          error("Unknown/invalid task type (%d).", t->type);
      }
      r->active_time += (getticks() - task_beg);

/* Mark that we have run this task on these cells */
#ifdef SWIFT_DEBUG_CHECKS
      if (ci != NULL) {
        ci->tasks_executed[t->type]++;
        ci->subtasks_executed[t->subtype]++;
      }
      if (cj != NULL) {
        cj->tasks_executed[t->type]++;
        cj->subtasks_executed[t->subtype]++;
      }

      /* This runner is not doing a task anymore */
      r->t = NULL;
#endif

      /* We're done with this task, see if we get a next one. */
      prev = t;
      t = scheduler_done(sched, t);

    } /* main loop. */
  }
#ifdef WITH_LIKWID
  swift_likwid_marker_stop_region("runner_main");
#endif

  /* Be kind, rewind. */
  return NULL;
}

ticks runner_get_active_time(const struct runner *restrict r) {
  return r->active_time;
}

void runner_reset_active_time(struct runner *restrict r) { r->active_time = 0; }
