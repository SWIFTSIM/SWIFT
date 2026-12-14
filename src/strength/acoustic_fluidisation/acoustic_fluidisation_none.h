/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
 *               2026 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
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
#ifndef SWIFT_ACOUSTIC_FLUIDISATION_NONE_H
#define SWIFT_ACOUSTIC_FLUIDISATION_NONE_H

/**
 * @file strength/acoustic_fluidisation/acoustic_fluidisation_none.h
 * @brief No acoustic fluidisation model.
 */

#include "const.h"
#include "strength/acoustic_fluidisation/acoustic_fluidisation_data.h"

/**
 * @brief Without acoustic fluidisation, no material has the model.
 *
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static int
acoustic_fluidisation_is_enabled(const struct mat_params *mp) {

  return 0;
}

/**
 * @brief Without acoustic fluidisation, the yield stress is unchanged.
 *
 * @param yield_stress The yield stress.
 * @param s The strength state of the particle.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_apply_to_yield_stress(float *yield_stress,
                                            struct strength_state *s,
                                            const struct mat_params *mp) {}

/**
 * @brief Without acoustic fluidisation, there are no rates.
 *
 * @param p The particle of interest.
 * @param s The strength state of the particle, from its drifted values.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_compute_rates(struct part *restrict p,
                                    struct strength_state *s,
                                    const struct mat_params *mp) {}

/**
 * @brief Without acoustic fluidisation, the time-step is unchanged.
 *
 * @param dt_cfl The time-step.
 * @param p The particle of interest.
 * @param props The strength properties.
 */
__attribute__((always_inline)) INLINE static void
strength_compute_timestep_acoustic_fluidisation(
    float *dt_cfl, const struct part *restrict p,
    const struct strength_props *props) {}

/**
 * @brief Without acoustic fluidisation, there is no scattering.
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param G_mean The pair-mean kernel gradient of the force loop.
 * @param r_inv The inverse of the particle separation.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_iact_force(struct part *restrict pi,
                                 struct part *restrict pj,
                                 const float G_mean[3], const float r_inv) {}

/**
 * @brief Without acoustic fluidisation, there is no scattering.
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param G_mean The pair-mean kernel gradient of the force loop.
 * @param r_inv The inverse of the particle separation.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_iact_nonsym_force(struct part *restrict pi,
                                        const struct part *restrict pj,
                                        const float G_mean[3],
                                        const float r_inv) {}

/**
 * @brief Get acoustic fluidisation state of particle at last drift time.
 *
 * @param p The particle of interest.
 */
__attribute__((
    always_inline)) INLINE static struct strength_acoustic_fluidisation
strength_get_acoustic_fluidisation(const struct part *restrict p) {

  struct strength_acoustic_fluidisation af = {.E = 0.f};
  return af;
}

/**
 * @brief Get acoustic fluidisation state of particle at last kick time.
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 */
__attribute__((
    always_inline)) INLINE static struct strength_acoustic_fluidisation
strength_get_acoustic_fluidisation_full(const struct part *restrict p,
                                        const struct xpart *restrict xp) {

  struct strength_acoustic_fluidisation af = {.E = 0.f};
  return af;
}

/**
 * @brief Without acoustic fluidisation, there is nothing to reset.
 *
 * @param p The particle of interest.
 */
__attribute__((always_inline)) INLINE static void
strength_reset_acceleration_acoustic_fluidisation(struct part *restrict p) {}

/**
 * @brief Without acoustic fluidisation, there is nothing to reset.
 *
 * @param p The particle of interest.
 * @param xp The extended data of this particle.
 */
__attribute__((always_inline)) INLINE static void
strength_reset_predicted_values_acoustic_fluidisation(
    struct part *restrict p, const struct xpart *restrict xp) {}

/**
 * @brief Without acoustic fluidisation, there is nothing to drift.
 *
 * @param p The particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_predict_evolve(struct part *restrict p,
                                     const float dt_therm) {}

/**
 * @brief Without acoustic fluidisation, there is nothing to kick.
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_kick_evolve(const struct part *restrict p,
                                  struct xpart *restrict xp,
                                  const float dt_therm) {}

/**
 * @brief Without acoustic fluidisation, there is nothing to initialise.
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 */
__attribute__((always_inline)) INLINE static void
strength_first_init_part_acoustic_fluidisation(struct part *restrict p,
                                               struct xpart *restrict xp) {}

#endif /* SWIFT_ACOUSTIC_FLUIDISATION_NONE_H */
