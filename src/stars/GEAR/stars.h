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
#ifndef SWIFT_GEAR_STARS_H
#define SWIFT_GEAR_STARS_H

#include "cell_stars.h"
#include "feedback.h"
#include "minmax.h"
#include "stars_timestep.h"

#include <float.h>

/**
 * @brief Computes the CFL timestep criterion for a star from its gas
 * neighbours, mirroring sink_compute_timestep()'s CFL term exactly
 * (src/sink/GEAR/sink.h:70-93), cosmology conversion and h_min definition
 * included.
 *
 * @param sp Pointer to the s-particle data.
 * @param stars_properties Properties of the stars model.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static float stars_compute_dt_cfl(
    const struct spart *const sp, const struct stars_props *stars_properties,
    const struct cosmology *cosmo) {

  const float CFL_condition = stars_properties->CFL_condition;

  /* Conversion to physical units: to_collect_gas is comoving-normalized
     by stars_end_density(), so this conversion must happen here, not
     there. */
  const double gas_v_phys[3] = {
      sp->to_collect_gas.velocity_gas[0] * cosmo->a_inv,
      sp->to_collect_gas.velocity_gas[1] * cosmo->a_inv,
      sp->to_collect_gas.velocity_gas[2] * cosmo->a_inv};
  const double gas_v_norm2 = gas_v_phys[0] * gas_v_phys[0] +
                             gas_v_phys[1] * gas_v_phys[1] +
                             gas_v_phys[2] * gas_v_phys[2];

  const double gas_c_phys =
      sp->to_collect_gas.sound_speed_gas * cosmo->a_factor_sound_speed;
  const double gas_c_phys2 = gas_c_phys * gas_c_phys;
  const float denominator = sqrtf(gas_c_phys2 + gas_v_norm2);
  const float h_min =
      cosmo->a * kernel_gamma * min(sp->h, sp->to_collect_gas.minimal_h_gas);

  /* No CFL limit without gas (c = v = 0); gas at rest still limits via c */
  if (denominator <= 0.f) {
    return FLT_MAX;
  }
  return 2.f * CFL_condition * h_min / denominator;
}

/**
 * @brief Computes the time-step length of a given star particle from star
 * physics
 *
 * @param sp Pointer to the s-particle data.
 * @param stars_properties Properties of the stars model.
 * @param feedback_props Properties of the feedback model.
 * @param phys_const The #phys_const.
 * @param us The #unit_system.
 * @param with_cosmology Are we running with cosmological time integration.
 * @param cosmo The current cosmological model (used if running with
 * cosmology).
 * @param ti_current The current time (in integer).
 * @param time The current time (used if running without cosmology).
 * @param time_base The time base.
 */
__attribute__((always_inline)) INLINE static float stars_compute_timestep(
    const struct spart *const sp, const struct stars_props *stars_properties,
    const struct feedback_props *feedback_props,
    const struct phys_const *phys_const, const struct unit_system *us,
    const int with_cosmology, const struct cosmology *cosmo,
    const integertime_t ti_current, const double time, const double time_base) {

  /* Background star particles have no time-step limits */
  if (sp->birth_time == -1.) {
    return FLT_MAX;
  }

  /* Star age (in internal units) */
  double star_age;
  if (with_cosmology) {

    /* Deal with rounding issues */
    if (sp->birth_scale_factor >= cosmo->a) {
      star_age = 0.;
    } else {
      star_age = cosmology_get_delta_time_from_scale_factors(
          cosmo, sp->birth_scale_factor, cosmo->a);
    }
  } else {
    star_age = time - sp->birth_time;
  }

  double age_first_SN, age_last_SN;
  int with_winds;
  float dt_event, dt_HII;
  feedback_get_spart_timestep_limits(
      sp, feedback_props, phys_const, cosmo, time_base, star_age, &age_first_SN,
      &age_last_SN, &with_winds, &dt_event, &dt_HII);

  const float dt_caps =
      stars_compute_dt_caps(&stars_properties->timestep_caps, star_age,
                            age_first_SN, age_last_SN, with_winds, dt_HII);

  const float dt_cfl = feedback_is_star_dead(sp)
                           ? FLT_MAX
                           : stars_compute_dt_cfl(sp, stars_properties, cosmo);

  const float dt_final = stars_combine_timesteps(
      dt_caps, dt_event, dt_cfl, stars_properties->min_star_timestep);

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
  {
    const double to_myr = 1.0 / (1e6 * phys_const->const_year);
    message(
        "Star %lld (star_type=%d): age=%e dt_caps=%e dt_HII=%e dt_event=%e "
        "dt_cfl=%e dt_final=%e [Myr]",
        sp->id, (int)sp->star_type, star_age * to_myr, dt_caps * to_myr,
        dt_HII * to_myr, dt_event * to_myr, dt_cfl * to_myr, dt_final * to_myr);
  }
#endif

  return dt_final;
}

/**
 * @brief Returns the age of a star in internal units
 *
 * @param sp The star particle.
 * @param cosmo The cosmological model.
 * @param time The current time (in internal units).
 * @param with_cosmology Are we running with cosmological integration?
 */
__attribute__((always_inline)) INLINE static float stars_compute_age(
    const struct spart *sp, const struct cosmology *cosmo, double time,
    const int with_cosmology) {

  if (with_cosmology) {
    const double birth = sp->birth_scale_factor;
    return cosmology_get_delta_time_from_scale_factors(
        cosmo, min(birth, cosmo->a), cosmo->a);
  } else {
    return time - sp->birth_time;
  }
}

/**
 * @brief Prepares a s-particle for its interactions
 *
 * @param sp The particle to act upon
 */
__attribute__((always_inline)) INLINE static void stars_init_spart(
    struct spart *sp) {

#ifdef DEBUG_INTERACTIONS_STARS
  for (int i = 0; i < MAX_NUM_OF_NEIGHBOURS_STARS; ++i)
    sp->ids_ngbs_density[i] = -1;
  sp->num_ngb_density = 0;
#endif

  sp->density.wcount = 0.f;
  sp->density.wcount_dh = 0.f;

  /* Reset the gas gather for stars_compute_dt_cfl(), mirroring
     sink_init_sink()'s to_collect reset (src/sink/GEAR/sink.h). */
  sp->to_collect_gas.minimal_h_gas = FLT_MAX;
  sp->to_collect_gas.rho_gas = 0.f;
  sp->to_collect_gas.sound_speed_gas = 0.f;
  sp->to_collect_gas.velocity_gas[0] = 0.f;
  sp->to_collect_gas.velocity_gas[1] = 0.f;
  sp->to_collect_gas.velocity_gas[2] = 0.f;
}

/**
 * @brief Initialises the s-particles for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions.
 *
 * @param sp The particle to act upon.
 * @param stars_properties Properties of the stars model.
 * @param with_cosmology Are we running a cosmological simulation?
 * @param scale_factor The current scale factor.
 * @param time The current time.
 */
__attribute__((always_inline)) INLINE static void stars_first_init_spart(
    struct spart *sp, const struct stars_props *stars_properties,
    const int with_cosmology, const double scale_factor, const double time) {

  sp->time_bin = 0;

  if (stars_properties->overwrite_birth_time)
    sp->birth_time = stars_properties->spart_first_init_birth_time;

  sp->h_hii = 0.0;
  sp->h_hii_request = 0.f;
  stars_init_spart(sp);
}

/**
 * @brief Length / gamma_k the radiation search of a star must cover: its HII
 * radius, or the larger search its last HII pass requested.
 *
 * @param sp The #spart.
 */
__attribute__((always_inline)) INLINE static float stars_get_hii_search_length(
    const struct spart *sp) {
  return sp->h_hii_request > sp->h_hii ? sp->h_hii_request : sp->h_hii;
}

/**
 * @brief Cap the HII radius of a star at the largest radius its cell allows.
 *
 * An unset radius (zero) is set to the cap.
 *
 * @param sp The #spart.
 * @param upper_h_max The largest smoothing length the cell allows.
 */
__attribute__((always_inline)) INLINE static void stars_cap_hii_radius(
    struct spart *sp, const float upper_h_max) {
  if (sp->h_hii == 0.f || sp->h_hii > upper_h_max) sp->h_hii = upper_h_max;
}

/**
 * @brief Factor the top-level cell grid applies to the star radiation term:
 * the HII search safety factor when HII regions are built, 1 otherwise.
 */
__attribute__((always_inline)) INLINE static float
stars_get_grid_radiation_factor(void) {
#ifdef GEAR_SUBGRID_RADIATION_HII
  return radiation_search_radius_factor;
#else
  return 1.f;
#endif
}

/**
 * @brief Predict additional particle fields forward in time when drifting
 *
 * @param sp The particle
 * @param dt_drift The drift time-step for positions.
 */
__attribute__((always_inline)) INLINE static void stars_predict_extra(
    struct spart *restrict sp, float dt_drift) {}

/**
 * @brief Sets the values to be predicted in the drifts to their values at a
 * kick time
 *
 * @param sp The particle.
 */
__attribute__((always_inline)) INLINE static void stars_reset_predicted_values(
    struct spart *restrict sp) {}

/**
 * @brief Finishes the calculation of (non-gravity) forces acting on stars
 *
 * Multiplies the forces and accelerations by the appropiate constants
 *
 * @param sp The particle to act upon
 */
__attribute__((always_inline)) INLINE static void stars_end_feedback(
    struct spart *sp) {}

/**
 * @brief Kick the additional variables
 *
 * @param sp The particle to act upon
 * @param dt The time-step for this kick
 */
__attribute__((always_inline)) INLINE static void stars_kick_extra(
    struct spart *sp, float dt) {}

/**
 * @brief Finishes the calculation of density on stars
 *
 * @param sp The particle to act upon
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void stars_end_density(
    struct spart *sp, const struct cosmology *cosmo) {

  /* Some smoothing length multiples. */
  const float h = sp->h;
  const float h_inv = 1.0f / h;                       /* 1/h */
  const float h_inv_dim = pow_dimension(h_inv);       /* 1/h^d */
  const float h_inv_dim_plus_one = h_inv_dim * h_inv; /* 1/h^(d+1) */

  /* Finish the calculation by inserting the missing h-factors */
  sp->density.wcount *= h_inv_dim;
  sp->density.wcount_dh *= h_inv_dim_plus_one;

  /* Normalize the gas gather for stars_compute_dt_cfl(), mirroring
     sink_end_density()'s normalization exactly (src/sink/GEAR/sink.h):
     rho_gas is the missing mass-weighting denominator that turns
     sound_speed_gas/velocity_gas from raw kernel-weighted sums into actual
     mass-weighted averages. */
  sp->to_collect_gas.rho_gas *= h_inv_dim;
  const float rho_inv = 1.f / sp->to_collect_gas.rho_gas;
  sp->to_collect_gas.sound_speed_gas *= h_inv_dim * rho_inv;
  sp->to_collect_gas.velocity_gas[0] *= h_inv_dim * rho_inv;
  sp->to_collect_gas.velocity_gas[1] *= h_inv_dim * rho_inv;
  sp->to_collect_gas.velocity_gas[2] *= h_inv_dim * rho_inv;
}

/**
 * @brief Sets all particle fields to sensible values when the #spart has 0
 * ngbs.
 *
 * @param sp The particle to act upon
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void stars_spart_has_no_neighbours(
    struct spart *restrict sp, const struct cosmology *cosmo) {

  warning(
      "Star particle with ID %lld treated as having no neighbours (h: %g, "
      "wcount: %g).",
      sp->id, sp->h, sp->density.wcount);

  /* Re-set problematic values */
  sp->density.wcount = 0.f;
  sp->density.wcount_dh = 0.f;

  /* The gas velocity is relative to the star. Drop the unnormalised sound
     speed sum of gas at the kernel edge, so that no gas gives no CFL limit. */
  sp->to_collect_gas.sound_speed_gas = 0.f;
  sp->to_collect_gas.velocity_gas[0] = 0.f;
  sp->to_collect_gas.velocity_gas[1] = 0.f;
  sp->to_collect_gas.velocity_gas[2] = 0.f;
  sp->to_collect_gas.minimal_h_gas = sp->h;
}

/**
 * @brief Reset acceleration fields of a particle
 *
 * This is the equivalent of hydro_reset_acceleration.
 * We do not compute the acceleration on star, therefore no need to use it.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void stars_reset_acceleration(
    struct spart *restrict p) {

#ifdef DEBUG_INTERACTIONS_STARS
  p->num_ngb_feedback = 0;
#endif
}

/**
 * @brief Reset acceleration fields of a particle
 *
 * This is the equivalent of hydro_reset_acceleration.
 * We do not compute the acceleration on star, therefore no need to use it.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void stars_reset_feedback(
    struct spart *restrict p) {

#ifdef DEBUG_INTERACTIONS_STARS
  for (int i = 0; i < MAX_NUM_OF_NEIGHBOURS_STARS; ++i)
    p->ids_ngbs_feedback[i] = -1;
  p->num_ngb_feedback = 0;
#endif
}

/**
 * @brief Maximal search radius of the HII ionization
 * (Stars:HII_max_search_radius).
 *
 * @param stars_properties The #stars_props.
 */
__attribute__((always_inline)) INLINE static float
stars_get_HII_max_search_radius(const struct stars_props *stars_properties) {
  return stars_properties->HII_max_search_radius;
}

/**
 * @brief Maximal number of full-buffer retries of an HII search pass
 * (Stars:HII_max_retry_full_buffer).
 *
 * @param stars_properties The #stars_props.
 */
__attribute__((always_inline)) INLINE static int
stars_get_HII_max_retry_full_buffer(
    const struct stars_props *stars_properties) {
  return stars_properties->HII_max_retry_full_buffer;
}

/**
 * @brief Maximal number of search-radius expansions of an HII search pass
 * (Stars:HII_max_radius_expansion_tries).
 *
 * @param stars_properties The #stars_props.
 */
__attribute__((always_inline)) INLINE static int
stars_get_HII_max_radius_expansion_tries(
    const struct stars_props *stars_properties) {
  return stars_properties->HII_max_radius_expansion_tries;
}

/**
 * @brief Growth factor of the HII search radius per expansion
 * (Stars:HII_radius_expansion_factor).
 *
 * @param stars_properties The #stars_props.
 */
__attribute__((always_inline)) INLINE static float
stars_get_HII_radius_expansion_factor(
    const struct stars_props *stars_properties) {
  return stars_properties->HII_radius_expansion_factor;
}

#endif /* SWIFT_GEAR_STARS_H */
