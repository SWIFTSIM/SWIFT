/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2019 Loic Hausammann (loic.hausammann@epfl.ch)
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
#ifndef SWIFT_GEAR_STAR_PART_H
#define SWIFT_GEAR_STAR_PART_H

/* Some standard headers. */
#include <stdlib.h>

/* Read additional subgrid models */
#include "chemistry_struct.h"
#include "feedback_struct.h"
#include "particle_splitting_struct.h"
#include "rt_struct.h"
#include "star_formation_struct.h"
#include "stars_stellar_type.h"
#include "tracers_struct.h"

/**
 * @brief Particle fields for the star particles.
 *
 * All quantities related to gravity are stored in the associate #gpart.
 */
struct spart {

  /*! Particle ID. */
  long long id;

  /*! Pointer to corresponding gravity part. */
  struct gpart *gpart;

  /*! Particle position. */
  double x[3];

  /* Offset between current position and position at last tree rebuild. */
  float x_diff[3];

  /* Offset between current position and position at last tree rebuild. */
  float x_diff_sort[3];

  /*! Particle velocity. */
  float v[3];

  /*! Star mass */
  float mass;

  /*! Particle smoothing length. */
  float h;

  /*! Particle ionization radius / gamma_k. */
  float h_hii;

  /*! HII search length / gamma_k that a search stopped by the neighbour
   * cell margin asks the next passes and rebuilds to cover. */
  float h_hii_request;

  struct {

    /* Number of neighbours. */
    float wcount;

    /* Number of neighbours spatial derivative. */
    float wcount_dh;

  } density;

  /*! Gas properties gathered over the star's density-loop gas neighbours,
   * mirroring struct sink's to_collect (src/sink/GEAR/sink_part.h) exactly.
   * Feeds stars_compute_dt_cfl()'s CFL criterion; reset every density-loop
   * init (stars_init_spart()) and normalized in stars_end_density(). */
  struct {

    /*! Mass-weighted kernel-smoothed gas density (internal units,
     * comoving). */
    float rho_gas;

    /*! Mass-weighted kernel-smoothed gas sound speed (comoving; converted
     * to physical units at the dt_cfl use site, not here). */
    float sound_speed_gas;

    /*! Mass-weighted kernel-smoothed gas velocity in the star's own frame
     * (comoving; converted to physical units at the dt_cfl use site). */
    float velocity_gas[3];

    /*! Minimum smoothing length across the gas neighbours. */
    float minimal_h_gas;

  } to_collect_gas;

  /*! Union for the birth time and birth scale factor */
  union {

    /*! Birth time */
    double birth_time;

    /*! Birth scale factor */
    double birth_scale_factor;
  };

  enum stellar_type star_type;

  /*! Star formation struct */
  struct star_formation_spart_data sf_data;

  /*! Feedback structure */
  struct feedback_spart_data feedback_data;

  /*! Tracer structure */
  struct tracers_spart_data tracers_data;

  /*! Chemistry structure */
  struct chemistry_spart_data chemistry_data;

  /*! Splitting structure */
  struct particle_splitting_data split_data;

#ifdef WITH_CSDS
  /* Additional data for the particle csds */
  struct csds_part_data csds_data;
#endif

  /*! Radiative Transfer data */
  struct rt_spart_data rt_data;

  /*! Particle time bin */
  timebin_t time_bin;

  /*! Tree-depth at which size / 2 <= h * gamma < size */
  char depth_h;

#ifdef SWIFT_DEBUG_CHECKS

  /* Time of the last drift */
  integertime_t ti_drift;

  /* Time of the last kick */
  integertime_t ti_kick;

  /* Time at which this star's smoothing length last converged (no more
   * density passes this step). Used to check whether a gas particle
   * swallowed by a sink was already read by a fully-converged star. */
  integertime_t debug_density_converged_at_tic;

#endif

#ifdef DEBUG_INTERACTIONS_STARS
  /*! Number of interactions in the density SELF and PAIR */
  int num_ngb_density;

  /*! List of interacting particles in the density SELF and PAIR */
  long long ids_ngbs_density[MAX_NUM_OF_NEIGHBOURS_STARS];

  /*! Number of interactions in the feedback SELF and PAIR */
  int num_ngb_feedback;

  /*! List of interacting particles in the force SELF and PAIR */
  long long ids_ngbs_feedback[MAX_NUM_OF_NEIGHBOURS_STARS];
#endif

} SWIFT_STRUCT_ALIGN;

/**
 * @brief Contains all the constants and parameters of the stars scheme
 */
struct stars_props {

  /*! Resolution parameter */
  float eta_neighbours;

  /*! Target weighted number of neighbours (for info only)*/
  float target_neighbours;

  /*! Smoothing length tolerance */
  float h_tolerance;

  /*! Tolerance on neighbour number  (for info only)*/
  float delta_neighbours;

  /*! Maximal number of iterations to converge h */
  int max_smoothing_iterations;

  /*! Maximal change of h over one time-step */
  float log_max_h_change;

  /*! Maximal time-step length of young stars (internal units) */
  double max_time_step_young;

  /*! Maximal time-step length of old stars (internal units) */
  double max_time_step_old;

  /*! Age threshold for the young/old transition (internal units) */
  double age_threshold;

  /*! Age threshold for the transition to unlimited time-step size (internal
   * units) */
  double age_threshold_unlimited;

  /*! Floor applied to the star's final time-step (after combining the
   * age-based bound above with the feedback module's own criteria),
   * guarding against a near-zero remainder violating dt_min (internal
   * units). */
  double min_star_timestep;

  /*! CFL condition for stars_compute_dt_cfl(), mirroring
   * sink_props->CFL_condition (src/sink/GEAR/sink_properties.h). */
  float CFL_condition;

  /*! Are we overwriting the stars' birth time read from the ICs? */
  int overwrite_birth_time;

  /*! Value to set birth time of stars read from ICs */
  float spart_first_init_birth_time;

  /*! Maximal search radius for the HII ionization */
  float HII_max_search_radius;

  /*! Maximal number of full-buffer retries (at a fixed search radius)
   * before giving up on finding every gas particle within that radius for
   * a single HII search pass. The buffer capacity itself
   * (max_ngbs, runner_radiation_feedback.h) is a compile-time
   * constant; this retry count is the runtime knob for adapting to local
   * gas mass resolution without recompiling (e.g. across regions of a
   * cosmological zoom-in). */
  int HII_max_retry_full_buffer;

  /*! Maximal number of search-radius expansions per HII search pass. Once
   * a pass finds every not-yet-ionized particle within the current radius
   * (buffer not full) and photons still remain, the radius itself, not
   * the buffer, is the bottleneck: growing it (up to this many times,
   * see HII_radius_expansion_factor) lets the star claim its full reach
   * within one pass, instead of waiting on the unrelated h_max term to
   * drift the next rebuild's radius outward over many cycles. */
  int HII_max_radius_expansion_tries;

  /*! Growth factor applied to the search radius on each expansion above
   * (e.g. 1.1 = 10% larger per try). Bounded by HII_max_search_radius. */
  float HII_radius_expansion_factor;
};

#endif /* SWIFT_GEAR_STAR_PART_H */
