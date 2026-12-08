/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2025 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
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
#ifndef SWIFT_RADIATION_IACT_GEAR_H
#define SWIFT_RADIATION_IACT_GEAR_H

/**
 * @file src/feedback/GEAR/radiation_iact.h
 * @brief Subgrid radiation feedback for GEAR: functions called from
 * feedback_iact.h and feedback_prepare_feedback().
 */

#include "chemistry.h"
#include "engine.h"
#include "error.h"
#include "feedback.h"
#include "feedback_properties.h"
#include "minmax.h"
#include "radiation.h"
#include "radiation_packet.h"
#include "timestep_sync_part.h"
#include "tracers.h"

#ifdef GEAR_SUBGRID_RADIATION_ISRF
#include "radiation_isrf_extinction.h"
#endif

/**
 * @brief Radiation density interaction between two particles (non-symmetric).
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param si First sparticle.
 * @param pj Second particle (not updated).
 * @param xpj Extra particle data (not updated).
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param hydro_props The #hydro_props.
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param cooling The #cooling_function_data used in the run.
 * @param ti_current Current integer time value
 */
#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
__attribute__((always_inline)) INLINE static void
radiation_iact_nonsym_feedback_density(
    const float r2, const float dx[3], const float hi, const float hj,
    struct spart *si, const struct part *pj, const struct xpart *xpj,
    const struct cosmology *cosmo, const struct feedback_props *fb_props,
    const struct hydro_props *hydro_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {

  /* Exit if no radiation policies are enabled */
  if (fb_props->radiation_policy == radiation_policy_none) {
    return;
  }

  const float mj = hydro_get_mass(pj);
  /* Floor avoids a NaN in dx_unit for a coincident pair (r2 == 0). */
  const float r2_min = 1e-6f * hi * hi;
  const float r = sqrtf(max(r2, r2_min));

  const float hi_inv = 1.0f / hi;
  const float ui = r * hi_inv;
  float wi, wi_dx;
  kernel_deval(ui, &wi, &wi_dx);

  /* Unit vector pointing to pj */
  float dx_unit[3];
  for (int k = 0; k < 3; ++k) {
    dx_unit[k] = dx[k] / r;
  }

  float gradW[3];
  for (int k = 0; k < 3; ++k) {
    gradW[k] = wi_dx * dx_unit[k];
  }

  for (int k = 0; k < 3; ++k) {
    si->feedback_data.grad_rho_star[k] += mj * gradW[k];
  }

  /* Same weighting as the gas density at the star, which normalizes it. */
  si->feedback_data.Z_star +=
      chemistry_get_total_metal_mass_fraction_for_feedback(pj) * mj * wi;
}
#else
__attribute__((always_inline)) INLINE static void
radiation_iact_nonsym_feedback_density(
    const float r2, const float dx[3], const float hi, const float hj,
    struct spart *si, const struct part *pj, const struct xpart *xpj,
    const struct cosmology *cosmo, const struct feedback_props *fb_props,
    const struct hydro_props *hydro_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {}
#endif

/**
 * @brief Store the star's feedback time-step for this step.
 *
 * Cached so the per-pair loop avoids the cosmological lookup. @p dt must be
 * the star's own step, as GEAR's feedback_get_enrichment_timestep() returns.
 * Under cosmology it is a proper time, as in compute_time() of
 * feedback_common.c.
 *
 * @param sp The #spart to update.
 * @param dt Length of the star's feedback step, in internal units.
 * @param ti_begin Integer time at the start of that step.
 */
__attribute__((always_inline)) INLINE static void feedback_star_store_timestep(
    struct spart *restrict sp, const double dt, const integertime_t ti_begin) {

#ifdef GEAR_SUBGRID_RADIATION
  sp->feedback_data.radiation.Delta_t = (float)dt;
#ifdef SWIFT_DEBUG_CHECKS
  sp->feedback_data.radiation.Delta_t_cached_ti_begin = ti_begin;
#else
  (void)ti_begin;
#endif
#endif
}

/**
 * @brief Finalize a #spart's radiation-feedback inputs (density gradient,
 * metallicity) and cache its feedback timestep, once per star per step.
 *
 * This is called in the feedback_prepare_feedback(), which is called in the
 * stars ghost task.
 *
 * @param sp The particle to act upon
 * @param feedback_props The #feedback_props structure.
 * @param cosmo The current cosmological model.
 * @param us The unit system.
 * @param phys_const The #phys_const.
 * @param star_age_beg_step The age of the star at the star of the time-step in
 * internal units.
 * @param dt The time-step size of this star in internal units.
 * @param time The physical time in internal units.
 * @param ti_begin The integer time at the beginning of the step.
 * @param with_cosmology Are we running with cosmology on?
 */
__attribute__((always_inline)) INLINE static void
feedback_prepare_radiation_feedback(
    struct spart *restrict sp, const struct feedback_props *feedback_props,
    const struct cosmology *cosmo, const struct unit_system *us,
    const struct phys_const *phys_const, const double star_age_beg_step,
    const double dt, const double time, const integertime_t ti_begin,
    const int with_cosmology) {
#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
  /* Add missing h factor */
  const float hi_inv = 1.f / sp->h;
  const float hi_inv_dim = pow_dimension(hi_inv);        /* 1/h^d */
  const float hi_inv_dim_plus_one = hi_inv_dim * hi_inv; /* 1/h^(d+1) */

  sp->feedback_data.grad_rho_star[0] *= hi_inv_dim_plus_one;
  sp->feedback_data.grad_rho_star[1] *= hi_inv_dim_plus_one;
  sp->feedback_data.grad_rho_star[2] *= hi_inv_dim_plus_one;

  /* The gas density is 0 only when the Z_star sum is too, so skipping is
     exact. Z_star needs 1/h^d, not the gradient's 1/h^(d+1). */
  const float rho_gas = feedback_get_comoving_gas_density_at_star(sp);
  if (rho_gas > 0.0f) {
    sp->feedback_data.Z_star *= hi_inv_dim / rho_gas;
  }
#endif

  feedback_star_store_timestep(sp, dt, ti_begin);
}

#ifdef GEAR_SUBGRID_RADIATION
/**
 * @brief Feedback time-step of a star, cached once per star by
 * feedback_prepare_radiation_feedback().
 *
 * @param si The star particle.
 * @param ti_current Current integer time
 */
__attribute__((always_inline)) INLINE static float radiation_get_star_Delta_t(
    const struct spart *si, const integertime_t ti_current) {
#ifdef SWIFT_DEBUG_CHECKS
  if (get_integer_time_begin(ti_current, si->time_bin) !=
      si->feedback_data.radiation.Delta_t_cached_ti_begin)
    error(
        "Stale cached Delta_t: star %lld's step boundary moved since it "
        "was cached.",
        si->id);
#endif
  return si->feedback_data.radiation.Delta_t;
}
#else
__attribute__((always_inline)) INLINE static float radiation_get_star_Delta_t(
    const struct spart *si, const integertime_t ti_current) {
  return 0.f;
}
#endif

/**
 * @brief Radiation pressure kick of a star on a gas particle.
 *
 * @param dx Comoving vector separating both particles (si - pj).
 * @param r Comoving distance between the two particles, floored.
 * @param weight Kernel weight of the gas particle in the star's feedback.
 * @param Delta_t Time over which the star radiates.
 * @param si The (star) particle (not updated).
 * @param pj The gas particle.
 * @param xpj Extra particle data
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param phys_const The physical constants (in internal units).
 * @param us The internal system of units.
 */
#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
__attribute__((always_inline)) INLINE static void radiation_pressure_apply(
    const float dx[3], const float r, const double weight, const float Delta_t,
    const struct spart *si, struct part *pj, struct xpart *xpj,
    const struct cosmology *cosmo, const struct feedback_props *fb_props,
    const struct phys_const *phys_const, const struct unit_system *us) {

  const float mj = hydro_get_mass(pj);

  /* Test the policy bit first: L_bol can be positive from two negative
     factors even with the switch off. */
  if ((fb_props->radiation_policy & radiation_policy_radiation_pressure) &&
      si->feedback_data.radiation.L_bol > 0.0) {
    const float p_rad = radiation_get_star_physical_radiation_pressure(
        si, Delta_t, phys_const, us, cosmo);
    const float delta_p_rad = weight * p_rad;

    /* Radially outwards from the star; cosmo->a converts to comoving. */
    for (int i = 0; i < 3; i++) {
      xpj->feedback_data.radiation.delta_p[i] -=
          delta_p_rad * dx[i] / r * cosmo->a;
    }

    /* Tracer. The kick velocity is a magnitude because
       MaxKickVelocityFromRadiationPressure is a running maximum from 0;
       the cumulative momentum carries the sign. */
    tracers_after_radiation_pressure_feedback_part(xpj, delta_p_rad,
                                                   fabsf(delta_p_rad / mj));

    /* Required for feedback_update_part_radiation() to apply the momentum. */
    xpj->feedback_data.hit_by_radiation = 1;
    timestep_sync_part(pj);
  }
}
#else
__attribute__((always_inline)) INLINE static void radiation_pressure_apply(
    const float dx[3], const float r, const double weight, const float Delta_t,
    const struct spart *si, struct part *pj, struct xpart *xpj,
    const struct cosmology *cosmo, const struct feedback_props *fb_props,
    const struct phys_const *phys_const, const struct unit_system *us) {}
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF
/**
 * @brief Instantaneous LW/PE field (packet transport off): zero the field of a
 * gas particle on the first touch of this step, before the stars sum into it.
 *
 * @param pj The gas particle.
 * @param ti_current Current integer time
 */
__attribute__((always_inline)) INLINE static void
radiation_isrf_reset_instantaneous_field(struct part *pj,
                                         const integertime_t ti_current) {
  if (pj->feedback_data.ISRF_last_touch_ti != ti_current) {
    for (int m = 0; m < ISRF_MOMENT_COUNT; m++)
      pj->feedback_data.isrf_moment[m].u = 0.f;
    pj->feedback_data.LW_dissociating_u = 0.;
    pj->feedback_data.ISRF_last_touch_ti = ti_current;
  }
}

/**
 * @brief Add a share of a star's LW/PE light to the instantaneous field of a
 * gas particle (packet transport off).
 *
 * @param r Comoving distance between the two particles, floored.
 * @param weight Share of the star's emission given to the gas particle.
 * @param Delta_t Time over which the star radiates.
 * @param si The (star) particle (not updated).
 * @param pj The gas particle.
 * @param xpj The extended data of the gas particle, or NULL for a foreign
 * copy.
 * @param cosmo The cosmological model.
 * @param hydro_props The properties of the hydro scheme.
 * @param fb_props Properties of the feedback scheme.
 * @param phys_const The physical constants (in internal units).
 * @param us The internal system of units.
 * @param cooling The properties of the cooling scheme.
 * @param ti_current Current integer time
 */
__attribute__((always_inline)) INLINE static void radiation_isrf_inject_share(
    const float r, const double weight, const float Delta_t, struct spart *si,
    struct part *pj, const struct xpart *xpj, const struct cosmology *cosmo,
    const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {

  const float mj = hydro_get_mass(pj);

  /* Also used to renew the LW/PE illumination window. */
  const integertime_t ti_step = get_integer_timestep(si->time_bin);

  const float Z_j = chemistry_get_total_metal_mass_fraction_for_cooling(pj);
  float extinction[ISRF_OPERATOR_COUNT];
  /* Receiver-side: uses pj's own column density, not the source's. */
  const float extinction_path = radiation_get_comoving_extinction_path(
      fb_props, pj, xpj, r, cosmo, phys_const, hydro_props, us, cooling);
  radiation_get_part_ISRF_extinction_factors(
      us, phys_const, cosmo, pj, Z_j, cooling, extinction_path, extinction);

  /* Energy; divided by mj below to get the stored specific energy. */
  double u_inject[ISRF_MOMENT_COUNT];
  for (int m = 0; m < ISRF_MOMENT_COUNT; m++) {
    u_inject[m] = (double)Delta_t * weight *
                  si->feedback_data.radiation.L_band[m] *
                  (double)extinction[radiation_isrf_moment_to_operator[m]];
  }

  /* Instantaneous field: reset on the first touch this step, then sum over
   * the stars. */
  radiation_isrf_reset_instantaneous_field(pj, ti_current);

  /* #u is double: no narrowing cast. */
  for (int m = 0; m < ISRF_MOMENT_COUNT; m++) {
    pj->feedback_data.isrf_moment[m].u += u_inject[m] / (double)mj;
  }
  if (feedback_part_tracks_LW_dissociating(&pj->feedback_data))
    pj->feedback_data.LW_dissociating_u +=
        (double)radiation_get_star_LW_dissociating_factor(si) *
        u_inject[ISRF_MOMENT_LW] / (double)mj;

  /* Renew the window on every touch. The expiry check runs once per step
     in feedback_reset_part(). */
  pj->feedback_data.ISRF_illumination_end_ti =
      ti_current + RADIATION_ISRF_TAG_LIFETIME_INTERVALS * ti_step;

  /* Sync on the first touch only: re-syncing every pass drags the whole
     region to the shortest time bin. */
  if (!pj->feedback_data.is_illuminated_ISRF) {
    pj->feedback_data.is_illuminated_ISRF = 1;
    timestep_sync_part(pj);
  }
}

/**
 * @brief Give a gas neighbour its share of a star's packet emission (packet
 * transport on). The share follows the emission cones of the star, whatever
 * the weights of the feedback module.
 *
 * @param dx Comoving vector separating both particles (si - pj).
 * @param Delta_t Time over which the star radiates.
 * @param si The (star) particle (not updated).
 * @param pj The gas particle.
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time
 */
__attribute__((always_inline)) INLINE static void radiation_isrf_emit_packets(
    const float dx[3], const float Delta_t, const struct spart *si,
    struct part *pj, const struct cosmology *cosmo,
    const struct feedback_props *fb_props, const integertime_t ti_current) {
  if (fb_props->ISRF_propagation)
    radiation_packet_star_emit(si, pj, dx, Delta_t, cosmo->a, cosmo->H,
                               ti_current, &fb_props->ISRF_packet_constants);
}

/**
 * @brief LW/PE light of a star for a gas neighbour that gets a zero share of
 * the feedback module's weights.
 *
 * With the packet transport on, the neighbour still gets its share of the
 * packet emission: the emission cones of the star do not depend on the weights
 * of the module. Without it the field is instantaneous: the neighbour must
 * hold this pass's share (zero), not the value of an earlier pass.
 *
 * @param dx Comoving vector separating both particles (si - pj).
 * @param si The (star) particle (not updated).
 * @param pj The gas particle.
 * @param cosmo The cosmological model.
 * @param fb_props Properties of the feedback scheme.
 * @param ti_current Current integer time
 */
__attribute__((always_inline)) INLINE static void radiation_isrf_zero_share(
    const float dx[3], const struct spart *si, struct part *pj,
    const struct cosmology *cosmo, const struct feedback_props *fb_props,
    const integertime_t ti_current) {
  if (fb_props->ISRF_propagation) {
    radiation_isrf_emit_packets(dx, radiation_get_star_Delta_t(si, ti_current),
                                si, pj, cosmo, fb_props, ti_current);
    return;
  }
  if (si->feedback_data.radiation.L_band[ISRF_MOMENT_PE] == 0.0 &&
      si->feedback_data.radiation.L_band[ISRF_MOMENT_LW] == 0.0)
    return;
  radiation_isrf_reset_instantaneous_field(pj, ti_current);
}

/**
 * @brief Injection of the local Lyman-Werner/PE field of a star into a gas
 * particle.
 *
 * With the packet transport on, the star emits packets instead.
 *
 * @param dx Comoving vector separating both particles (si - pj).
 * @param r Comoving distance between the two particles, floored.
 * @param weight Kernel weight of the gas particle in the star's feedback.
 * @param Delta_t Time over which the star radiates.
 * @param si The (star) particle (not updated).
 * @param pj The gas particle.
 * @param xpj The extended data of the gas particle, or NULL for a foreign
 * copy.
 * @param cosmo The cosmological model.
 * @param hydro_props The properties of the hydro scheme.
 * @param fb_props Properties of the feedback scheme.
 * @param phys_const The physical constants (in internal units).
 * @param us The internal system of units.
 * @param cooling The properties of the cooling scheme.
 * @param ti_current Current integer time
 */
__attribute__((always_inline)) INLINE static void radiation_isrf_inject(
    const float dx[3], const float r, const double weight, const float Delta_t,
    struct spart *si, struct part *pj, const struct xpart *xpj,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {

  if (fb_props->ISRF_propagation) {
    radiation_isrf_emit_packets(dx, Delta_t, si, pj, cosmo, fb_props,
                                ti_current);
  } else if (si->feedback_data.radiation.L_band[ISRF_MOMENT_PE] != 0.0 ||
             si->feedback_data.radiation.L_band[ISRF_MOMENT_LW] != 0.0) {
    /* L_band is zero unless with_interstellar_radiation_field is on. */
    radiation_isrf_inject_share(r, weight, Delta_t, si, pj, xpj, cosmo,
                                hydro_props, fb_props, phys_const, us, cooling,
                                ti_current);
  }
}
#else
__attribute__((always_inline)) INLINE static void radiation_isrf_inject_share(
    const float r, const double weight, const float Delta_t, struct spart *si,
    struct part *pj, const struct xpart *xpj, const struct cosmology *cosmo,
    const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {}
__attribute__((always_inline)) INLINE static void radiation_isrf_emit_packets(
    const float dx[3], const float Delta_t, const struct spart *si,
    struct part *pj, const struct cosmology *cosmo,
    const struct feedback_props *fb_props, const integertime_t ti_current) {}
__attribute__((always_inline)) INLINE static void radiation_isrf_zero_share(
    const float dx[3], const struct spart *si, struct part *pj,
    const struct cosmology *cosmo, const struct feedback_props *fb_props,
    const integertime_t ti_current) {}
__attribute__((always_inline)) INLINE static void radiation_isrf_inject(
    const float dx[3], const float r, const double weight, const float Delta_t,
    struct spart *si, struct part *pj, const struct xpart *xpj,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {}
#endif

#if defined(GEAR_SUBGRID_RADIATION_PRESSURE) || \
    defined(GEAR_SUBGRID_RADIATION_ISRF)
/**
 * @brief Kernel weight of a gas particle in the feedback of a star, shared by
 * the radiation pressure and the ISRF injection.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param hi Comoving smoothing-length of the star.
 * @param si The (star) particle.
 * @param pj The gas particle.
 * @param r (return) Comoving distance between the two particles, floored.
 * @return The weight: gas mass times kernel, over the star's enrichment
 * weight.
 */
__attribute__((always_inline)) INLINE static double radiation_get_pair_weight(
    const float r2, const float hi, const struct spart *si,
    const struct part *pj, float *r) {

  const float mj = hydro_get_mass(pj);
  /* Floor avoids a NaN in the radial kick for a coincident pair (r2 == 0). */
  const float r2_min = 1e-6f * hi * hi;
  *r = sqrtf(max(r2, r2_min));

  float hi_inv = 1.0f / hi;
  float hi_inv_dim = pow_dimension(hi_inv); /* 1/h^d */
  float xi = *r * hi_inv;
  float wi, wi_dx;
  kernel_deval(xi, &wi, &wi_dx);
  wi *= hi_inv_dim;

  const double si_inv_weight = si->feedback_data.enrichment_weight == 0
                                   ? 0.
                                   : 1. / si->feedback_data.enrichment_weight;
  return mj * wi * si_inv_weight;
}

#endif

/**
 * @brief Radiation feedback interaction between two particles (non-symmetric),
 * updating the gas particles neighbouring a star particle.
 *
 * Applies radiation pressure and injects the local Lyman-Werner/PE field.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (si - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param si First (star) particle (not updated).
 * @param pj Second (gas) particle.
 * @param xpj Extra particle data
 * @param cosmo The cosmological model.
 * @param hydro_props The properties of the hydro scheme.
 * @param fb_props Properties of the feedback scheme.
 * @param phys_const The physical constants (in internal units).
 * @param us The internal system of units.
 * @param cooling The properties of the cooling scheme.
 * @param ti_current Current integer time
 */
#if defined(GEAR_SUBGRID_RADIATION_PRESSURE) || \
    defined(GEAR_SUBGRID_RADIATION_ISRF)
__attribute__((always_inline)) INLINE static void
radiation_iact_nonsym_feedback_apply(
    const float r2, const float dx[3], const float hi, const float hj,
    struct spart *si, struct part *pj, struct xpart *xpj,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {

  float r;
  const double weight = radiation_get_pair_weight(r2, hi, si, pj, &r);
  const float Delta_t = radiation_get_star_Delta_t(si, ti_current);

  radiation_pressure_apply(dx, r, weight, Delta_t, si, pj, xpj, cosmo, fb_props,
                           phys_const, us);
  radiation_isrf_inject(dx, r, weight, Delta_t, si, pj, xpj, cosmo, hydro_props,
                        fb_props, phys_const, us, cooling, ti_current);
}
#else
__attribute__((always_inline)) INLINE static void
radiation_iact_nonsym_feedback_apply(
    const float r2, const float dx[3], const float hi, const float hj,
    struct spart *si, struct part *pj, struct xpart *xpj,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct feedback_props *fb_props, const struct phys_const *phys_const,
    const struct unit_system *us, const struct cooling_function_data *cooling,
    const integertime_t ti_current) {}
#endif

/**
 * @brief Update the properties of the particle due to radiation feedback.
 *
 * @param p The #part to consider.
 * @param xp The #xpart to consider.
 * @param e The #engine.
 * @param initial_mass Initial mass of the gas, i.e. before any winds or SN.
 */
#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
__attribute__((always_inline)) INLINE static void
feedback_update_part_radiation(struct part *p, struct xpart *xp,
                               const struct engine *e,
                               const float initial_mass) {

  /* Momentum only; internal energy is handled elsewhere, before cooling. */
  if (xp->feedback_data.hit_by_radiation) {
    for (int i = 0; i < 3; i++) {
      const float dv = xp->feedback_data.radiation.delta_p[i] / initial_mass;
      xp->v_full[i] += dv;
      p->v[i] += dv;

      xp->feedback_data.radiation.delta_p[i] = 0;
    }
    xp->feedback_data.hit_by_radiation = 0;
  }
}
#else
__attribute__((always_inline)) INLINE static void
feedback_update_part_radiation(struct part *p, struct xpart *xp,
                               const struct engine *e,
                               const float initial_mass) {}
#endif

#endif /* SWIFT_RADIATION_IACT_GEAR_H */
