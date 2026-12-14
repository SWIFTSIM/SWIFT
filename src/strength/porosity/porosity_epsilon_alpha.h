/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2025 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
 *               2025 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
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
#ifndef SWIFT_POROSITY_EPSILON_ALPHA_H
#define SWIFT_POROSITY_EPSILON_ALPHA_H

/**
 * @file strength/porosity/porosity_epsilon_alpha.h
 * @brief Collins, Melosh & Wunnemann (2011) epsilon-alpha compaction model.
 */

#include "const.h"
#include "math.h"
#include "strength/porosity/porosity_data.h"

#ifdef PLANETARY_FIXED_ENTROPY
#error "Porosity cannot be used with PLANETARY_FIXED_ENTROPY"
#endif

/**
 * @brief Initialise the porosity state of a particle.
 *
 * @param por The porosity state.
 * @param alpha_0 The initial distension.
 */
__attribute__((always_inline)) INLINE static void porosity_init(
    struct strength_porosity *por, const float alpha_0) {

  por->alpha = alpha_0;
  por->vol_strain = 0.f;
  por->vol_strain_min = 0.f;
}

/**
 * @brief Apply porosity to the bulk density, to give the intrinsic density of
 * the material without pores.
 *
 * @param density The density, bulk on input and intrinsic on output.
 * @param por The porosity state.
 */
__attribute__((always_inline)) INLINE static void porosity_apply_to_density(
    float *density, const struct strength_porosity *por) {

  *density *= por->alpha;
}

/**
 * @brief Apply porosity to the pressure of the material itself, to give the
 * bulk pressure.
 *
 * @param pressure The pressure, at the intrinsic density on input and bulk on
 * output.
 * @param por The porosity state.
 */
__attribute__((always_inline)) INLINE static void porosity_apply_to_pressure(
    float *pressure, const struct strength_porosity *por) {

  *pressure /= por->alpha;
}

/**
 * @brief Evolve the porosity state of a particle over a time-step.
 *
 * One explicit step of the epsilon-alpha model.
 *
 * @param por The porosity state.
 * @param alpha_0 The initial distension.
 * @param vol_strain_rate The mechanical volumetric strain rate.
 * @param dt The time-step.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void porosity_evolve(
    struct strength_porosity *por, const float alpha_0,
    const float vol_strain_rate, const float dt, const struct mat_params *mp) {

  if (alpha_0 == 1.f) return;

  const float alpha_X = mp->porosity_epsilon_alpha_alpha_X;

  /* dalpha/dvol_strain */
  float dalpha_deps;
  if (por->vol_strain_min > mp->porosity_epsilon_alpha_eps_e) {
    /* Elastic */
    const float c_ratio = 1.f + (por->alpha - 1.f) / (alpha_0 - 1.f) *
                                    (mp->porosity_epsilon_alpha_chi - 1.f);
    dalpha_deps = por->alpha * (1.f - c_ratio * c_ratio);
  } else if (vol_strain_rate >= 0.f) {
    /* Plastic unloading */
    dalpha_deps = 0.f;
  } else if (por->alpha > alpha_X) {
    /* Exponential */
    dalpha_deps = mp->porosity_epsilon_alpha_kappa * por->alpha;
  } else if (alpha_X > 1.f) {
    /* Power law */
    dalpha_deps = mp->porosity_epsilon_alpha_kappa * alpha_X *
                  sqrtf((por->alpha - 1.f) / (alpha_X - 1.f));
  } else {
    dalpha_deps = 0.f;
  }

  por->alpha += dalpha_deps * vol_strain_rate * dt;
  por->vol_strain += vol_strain_rate * dt;
  por->vol_strain_min = min(por->vol_strain_min, por->vol_strain);

  por->alpha = max(por->alpha, 1.f);
  por->alpha = min(por->alpha, alpha_0);
}

/**
 * @brief Compute the mechanical volumetric strain rate.
 *
 * @param div_v The velocity divergence.
 * @param u_dt The rate of change of the specific internal energy.
 * @param alpha_0 The initial distension.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static float porosity_mech_strain_rate(
    const float div_v, const float u_dt, const float alpha_0,
    const struct mat_params *mp) {

  if (alpha_0 == 1.f) return div_v;

  const float c_s0 = mp->porosity_epsilon_alpha_c_s0;
  return div_v - mp->porosity_epsilon_alpha_Gamma_s0 / (c_s0 * c_s0) * u_dt;
}

/**
 * @brief Get porosity state of particle at last drift time.
 *
 * @param p The particle of interest.
 */
__attribute__((always_inline)) INLINE static struct strength_porosity
strength_get_porosity(const struct part *restrict p) {

  return p->strength_data.porosity;
}

/**
 * @brief Get porosity state of particle at last kick time.
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 */
__attribute__((always_inline)) INLINE static struct strength_porosity
strength_get_porosity_full(const struct part *restrict p,
                           const struct xpart *restrict xp) {

  return xp->strength_data.porosity_full;
}

/**
 * @brief Computes the mechanical volumetric strain rate.
 *
 * Computed once at the end of the force calculation, from the drifted values.
 *
 * @param p The particle of interest.
 * @param s The strength state of the particle.
 * @param div_v The velocity divergence, from the evolved density.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void porosity_compute_rate(
    struct part *restrict p, const struct strength_state *s, const float div_v,
    const struct mat_params *mp) {

  if (s->reverts_to_fluid) {
    p->strength_data.vol_strain_rate = 0.f;
    return;
  }

  p->strength_data.vol_strain_rate = porosity_mech_strain_rate(
      div_v, p->u_dt, p->strength_data.initial_distension, mp);
}

/**
 * @brief Sets the values of additional particle porosity properties at a
 * kick time
 *
 * @param p The particle of interest.
 * @param xp The extended data of this particle.
 */
__attribute__((always_inline)) INLINE static void
strength_reset_predicted_values_porosity(struct part *restrict p,
                                         const struct xpart *restrict xp) {

  p->strength_data.porosity = xp->strength_data.porosity_full;
}

/**
 * @brief Evolves particle porosity in the drift
 *
 * @param p The particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void porosity_predict_evolve(
    struct part *restrict p, const float dt_therm) {

  porosity_evolve(
      &p->strength_data.porosity, p->strength_data.initial_distension,
      p->strength_data.vol_strain_rate, dt_therm, material_params(p->mat_id));
}

/**
 * @brief Evolves particle porosity in the kick
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void porosity_kick_evolve(
    const struct part *restrict p, struct xpart *restrict xp,
    const float dt_therm) {

  porosity_evolve(
      &xp->strength_data.porosity_full, p->strength_data.initial_distension,
      p->strength_data.vol_strain_rate, dt_therm, material_params(p->mat_id));
}

/**
 * @brief Initialises the porosity properties for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions or assignments between the particle
 * and extended particle fields.
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 */
__attribute__((always_inline)) INLINE static void
strength_first_init_part_porosity(struct part *restrict p,
                                  struct xpart *restrict xp) {

  const float alpha_0 = p->strength_data.initial_distension;
  if (!(alpha_0 >= 1.f))
    error("Particle %lld has initial distension %g, less than 1", p->id,
          alpha_0);

  const struct mat_params *mp = material_params(p->mat_id);
  if ((alpha_0 > 1.f) && (mp->porosity_epsilon_alpha_c_s0 <= 0.f))
    error(
        "Particle %lld has initial distension %g, but material %d has no "
        "PorosityEpsilonAlpha parameters",
        p->id, alpha_0, p->mat_id);

  porosity_init(&p->strength_data.porosity, alpha_0);
  porosity_init(&xp->strength_data.porosity_full, alpha_0);
  p->strength_data.vol_strain_rate = 0.f;
}

#endif /* SWIFT_POROSITY_EPSILON_ALPHA_H */
