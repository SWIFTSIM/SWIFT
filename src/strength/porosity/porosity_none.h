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
#ifndef SWIFT_POROSITY_NONE_H
#define SWIFT_POROSITY_NONE_H

/**
 * @file strength/porosity/porosity_none.h
 * @brief No porosity model.
 */

#include "const.h"
#include "math.h"
#include "strength/porosity/porosity_data.h"

/**
 * @brief Without porosity, the intrinsic density is the bulk density.
 *
 * @param density The density.
 * @param por The porosity state.
 */
__attribute__((always_inline)) INLINE static void porosity_apply_to_density(
    float *density, const struct strength_porosity *por) {}

/**
 * @brief Without porosity, the bulk pressure is the pressure of the material
 * itself.
 *
 * @param pressure The pressure.
 * @param por The porosity state.
 */
__attribute__((always_inline)) INLINE static void porosity_apply_to_pressure(
    float *pressure, const struct strength_porosity *por) {}

/**
 * @brief Get porosity state of particle at last drift time.
 *
 * @param p The particle of interest.
 */
__attribute__((always_inline)) INLINE static struct strength_porosity
strength_get_porosity(const struct part *restrict p) {

  struct strength_porosity por = {.alpha = 1.f};
  return por;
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

  struct strength_porosity por = {.alpha = 1.f};
  return por;
}

/**
 * @brief Computes the mechanical volumetric strain rate.
 *
 * @param p The particle of interest.
 * @param s The strength state of the particle.
 * @param div_v The velocity divergence, from the evolved density.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void porosity_compute_rate(
    struct part *restrict p, const struct strength_state *s, const float div_v,
    const struct mat_params *mp) {}

/**
 * @brief Sets the values of additional particle porosity properties at a
 * kick time
 *
 * @param p The particle of interest.
 * @param xp The extended data of this particle.
 */
__attribute__((always_inline)) INLINE static void
strength_reset_predicted_values_porosity(struct part *restrict p,
                                         const struct xpart *restrict xp) {}

/**
 * @brief Evolves particle porosity in the drift
 *
 * @param p The particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void porosity_predict_evolve(
    struct part *restrict p, const float dt_therm) {}

/**
 * @brief Evolves particle porosity in the kick
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void porosity_kick_evolve(
    const struct part *restrict p, struct xpart *restrict xp,
    const float dt_therm) {}

/**
 * @brief Initialises the porosity properties for the first time
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 */
__attribute__((always_inline)) INLINE static void
strength_first_init_part_porosity(struct part *restrict p,
                                  struct xpart *restrict xp) {}

#endif /* SWIFT_POROSITY_NONE_H */
