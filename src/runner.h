/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2015 Peter W. Draper (p.w.draper@durham.ac.uk)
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
#ifndef SWIFT_RUNNER_H
#define SWIFT_RUNNER_H

/* Config parameters. */
#include <config.h>

/* Local headers. */
#include "cache.h"
#include "gravity_cache.h"

struct cell;
struct engine;
struct task;
struct hii_neighbor;

/* Unique identifier of loop types */
#define TASK_LOOP_DENSITY 0
#define TASK_LOOP_GRADIENT 1
#define TASK_LOOP_FORCE 2
#define TASK_LOOP_LIMITER 3
#define TASK_LOOP_FEEDBACK 4
#define TASK_LOOP_SWALLOW 5
#define TASK_LOOP_SINK_SWALLOW 6
#define TASK_LOOP_SINK_DO_SINK_SWALLOW 7
#define TASK_LOOP_SINK_DO_GAS_SWALLOW 8
#define TASK_LOOP_STARS_PREP1 9
#define TASK_LOOP_STARS_PREP2 10
#define TASK_LOOP_RT_GRADIENT 11
#define TASK_LOOP_RT_TRANSPORT 12
#define TASK_LOOP_STARS_PREP3 13
#define TASK_LOOP_STARS_PREP4 14
#define TASK_LOOP_PREP_SINK_FORMATION 15
#define TASK_LOOP_CHEMISTRY_FLUX_PREP 16

/**
 * @brief A struct representing a runner's thread and its data.
 */
struct runner {

  /*! The id of this thread. */
  int id;

  /*! The actual thread which it is running. */
  pthread_t thread;

  /*! The queue to use to get tasks. */
  int cpuid, qid;

  /*! The engine owing this runner. */
  struct engine *e;

  /*! The particle gravity_cache of cell ci. */
  struct gravity_cache ci_gravity_cache;

  /*! The particle gravity_cache of cell cj. */
  struct gravity_cache cj_gravity_cache;

  /*! Per-runner scratch buffer for the HII maintenance pass's (r2, id)
      ordered charging (runner_radiation_feedback.c): holds every
      already-ionized candidate found by one star's Phase-1 traversal before
      it is sorted and charged in ascending order. Grows on demand, like
      ci_gravity_cache above; region membership can reach 1e4-1e5 particles
      at level 7, too large for a stack buffer. Freed at engine shutdown. */
  struct hii_neighbor *hii_maintenance_buffer;

  /*! Current capacity (entries) of #hii_maintenance_buffer. */
  int hii_maintenance_buffer_size;

  /*! Time this runner was active during the last engine_launch. */
  ticks active_time;

#ifdef WITH_VECTORIZATION

  /*! The particle cache of cell ci. */
  struct cache ci_cache;

  /*! The particle cache of cell cj. */
  struct cache cj_cache;
#endif

#ifdef SWIFT_DEBUG_CHECKS
  /*! Pointer to the task this runner is currently performing */
  const struct task *t;
#endif
};

/* Function prototypes. */
void runner_do_ghost(struct runner *r, struct cell *c, const int offset,
                     const int ntasks, const int timer);
void runner_do_extra_ghost(struct runner *r, struct cell *c, int timer);
void runner_do_chemistry_flux_ghost(struct runner *r, struct cell *c,
                                    int timer);
void runner_do_stars_ghost(struct runner *r, struct cell *c, const int offset,
                           const int ntasks, const int timer);
void runner_do_black_holes_density_ghost(struct runner *r, struct cell *c,
                                         int timer);
void runner_do_black_holes_swallow_ghost(struct runner *r, struct cell *c,
                                         int timer);
void runner_do_sinks_density_ghost(struct runner *r, struct cell *c, int timer);
void runner_do_init_grav(struct runner *r, struct cell *c, int timer);
void runner_do_hydro_sort(struct runner *r, struct cell *c, int flag,
                          const int cleanup, const int lock,
                          const int rt_requests_sort, const int clock);
void runner_do_stars_sort(struct runner *r, struct cell *c, int flag,
                          int cleanup, int clock);
void runner_do_all_hydro_sort(struct runner *r, struct cell *c);
void runner_do_all_stars_sort(struct runner *r, struct cell *c);
void runner_check_sort_shift_hydro(const struct cell *c,
                                   const struct cell *other, const int sid,
                                   const struct engine *e);
void runner_check_sort_shift_stars(const struct cell *c,
                                   const struct cell *other, const int sid,
                                   const struct engine *e);
void runner_do_drift_part(struct runner *r, struct cell *c, int timer);
void runner_do_drift_gpart(struct runner *r, struct cell *c, int timer);
void runner_do_drift_spart(struct runner *r, struct cell *c, int timer);
void runner_do_drift_sink(struct runner *r, struct cell *c, int timer);
void runner_do_drift_bpart(struct runner *r, struct cell *c, int timer);
void runner_do_kick1(struct runner *r, struct cell *c, int timer);
void runner_do_kick2(struct runner *r, struct cell *c, int timer);
void runner_do_timestep(struct runner *r, struct cell *c, int timer);
void runner_do_timestep_collect(struct runner *r, struct cell *c, int timer);
void runner_do_end_hydro_force(struct runner *r, struct cell *c, int timer);
void runner_do_end_grav_force(struct runner *r, struct cell *c, int timer);
void runner_do_init(struct runner *r, struct cell *c, int timer);
void runner_do_cooling(struct runner *r, struct cell *c, const int offset,
                       const int ntasks, const int timer);
void runner_do_limiter(struct runner *r, struct cell *c, int force, int timer);
void runner_do_sync(struct runner *r, struct cell *c, int force, int timer);
void runner_do_grav_mesh(struct runner *r, struct cell *c, int timer);
void runner_do_grav_external(struct runner *r, struct cell *c, int timer);
void runner_do_grav_fft(struct runner *r, int timer);
void runner_do_csds(struct runner *r, struct cell *c, int timer);
void runner_do_fof_search_self(struct runner *r, struct cell *c, int timer);
void runner_do_fof_search_pair(struct runner *r, struct cell *ci,
                               struct cell *cj, int timer);
void runner_do_fof_attach_self(struct runner *r, struct cell *c, int timer);
void runner_do_fof_attach_pair(struct runner *r, struct cell *ci,
                               struct cell *cj, int timer);
void runner_do_rt_ghost1(struct runner *r, struct cell *c, int timer);
void runner_do_rt_ghost2(struct runner *r, struct cell *c, int timer);
void runner_do_rt_tchem(struct runner *r, struct cell *c, int timer);
void runner_do_gas_swallow_self(struct runner *r, struct cell *c, int timer);
void runner_do_bh_swallow_self(struct runner *r, struct cell *c, int timer);
void runner_do_gas_swallow_pair(struct runner *r, struct cell *ci,
                                struct cell *cj, int timer);
void runner_do_bh_swallow_pair(struct runner *r, struct cell *ci,
                               struct cell *cj, int timer);
void runner_do_star_formation(struct runner *r, struct cell *c, int timer);
void runner_do_star_formation_sink(struct runner *r, struct cell *c, int timer);
void runner_do_sink_formation(struct runner *r, struct cell *c);
void runner_do_prepare_part_sink_formation(struct runner *r, struct cell *c,
                                           struct part *restrict p,
                                           struct xpart *restrict xp);
void runner_do_sinks_gas_swallow_self(struct runner *r, struct cell *c,
                                      int timer);
void runner_do_sinks_gas_swallow_pair(struct runner *r, struct cell *ci,
                                      struct cell *cj, int timer);
void runner_do_sinks_sink_swallow_self(struct runner *r, struct cell *c,
                                       int timer);
void runner_do_sinks_sink_swallow_pair(struct runner *r, struct cell *ci,
                                       struct cell *cj, int timer);
void runner_do_stars_resort(struct runner *r, struct cell *c, const int timer);
void runner_do_recv_gpart(struct runner *r, struct cell *c, int timer);
void runner_do_recv_part(struct runner *r, struct cell *c, int clear_sorts,
                         int timer);
void runner_do_recv_spart(struct runner *r, struct cell *c, int clear_sorts,
                          int timer);
void runner_do_recv_bpart(struct runner *r, struct cell *c, int clear_sorts,
                          int timer);
void runner_do_recv_sink(struct runner *r, struct cell *c, int clear_sorts,
                         int timer);
void runner_do_pack_limiter(struct runner *r, struct cell *c, void **buffer,
                            const int timer);
void runner_do_unpack_limiter(struct runner *r, struct cell *c, void *buffer,
                              const int timer);
void runner_do_pack_chemistry_flux_prep(struct runner *r, struct cell *c,
                                        void **buffer, const int timer);
void runner_do_unpack_chemistry_flux_prep(struct runner *r, struct cell *c,
                                          void *buffer, const int timer);
void runner_do_pack_sink_formation_gas(struct runner *r, struct cell *c,
                                       void **buffer, const int timer);
void runner_do_unpack_sink_formation_gas(struct runner *r, struct cell *c,
                                         void *buffer, const int timer);
void runner_do_pack_gpart(struct runner *r, struct cell *c, void **buffer,
                          const int timer);
void runner_do_pack_fof(struct runner *r, struct cell *c, void **buffer,
                        const int timer);
void runner_do_neutrino_weighting(struct runner *r, struct cell *c, int timer);
void runner_do_rt_advance_cell_time(struct runner *r, struct cell *c,
                                    int timer);
void runner_do_collect_rt_times(struct runner *r, struct cell *c,
                                const int timer);
void *runner_main(void *data);

ticks runner_get_active_time(const struct runner *restrict r);
void runner_reset_active_time(struct runner *restrict r);

/*! Loops that read a sort, as indices of the sort state counters. */
enum runner_sort_site {
  /*! Leaf of a pair recursion, which sorts on demand. */
  runner_sort_site_pair_leaf = 0,
  /*! Subset and split-self pairs, which fall back on naive interactions. */
  runner_sort_site_fallback = 1,
};

/*! Sort state of a cell along a direction, as indices of the counters. */
enum runner_sort_state {
  /*! Not sorted along the direction. */
  runner_sort_state_unsorted = 0,
  /*! Sorted, but dx_max_sort_old is above space_maxreldx * dmin. */
  runner_sort_state_stale = 1,
  /*! Sorted, dx_max_sort_old valid, dx_max_sort above the limit. */
  runner_sort_state_beyond = 2,
};

/*! Debug counters of the sort states met by the loops in one step. */
struct runner_sort_counters {

  /*! Indexed by gas (0) or stars (1), site and state. */
  int count[2][2][3];
};

#ifdef SWIFT_DEBUG_CHECKS
void runner_sort_counters_reset(void);
void runner_sort_counters_get(struct runner_sort_counters *counters);
void runner_sort_counters_report(const struct engine *e);
void runner_count_sort_state_hydro(const struct cell *c, const int sid,
                                   const enum runner_sort_site site);
void runner_count_sort_state_stars(const struct cell *c, const int sid,
                                   const enum runner_sort_site site);
#else
static INLINE void runner_sort_counters_reset(void) {}
static INLINE void runner_sort_counters_report(const struct engine *e) {}
static INLINE void runner_count_sort_state_hydro(
    const struct cell *c, const int sid, const enum runner_sort_site site) {}
static INLINE void runner_count_sort_state_stars(
    const struct cell *c, const int sid, const enum runner_sort_site site) {}
#endif

#endif /* SWIFT_RUNNER_H */
