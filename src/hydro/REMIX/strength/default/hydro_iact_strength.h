/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2024 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
 *               2024 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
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
#ifndef SWIFT_REMIX_STRENGTH_IACT_DEFAULT_H
#define SWIFT_REMIX_STRENGTH_IACT_DEFAULT_H

/**
 * @file REMIX/strength/default/hydro_iact_strength.h
 * @brief REMIX implementation of SPH with default material strength
 */

#include "const.h"
#include "equation_of_state.h"
#include "hydro_parameters.h"
#include "math.h"
#include "strength.h"

/**
 * @brief Calculates the pairwise stress tensors for the force interaction.
 *
 * The stress tensors used for the force interaction between a specific pair of
 * particles. These differ from the particle's own stress tensor, since they
 * factor in the phases of the two particles as well as the contribution of
 * artificial stress for the pairwise interaction.
 *
 * @param pairwise_stress_tensor_i Stress tensor of particle i for its
 * interaction with j.
 * @param pairwise_stress_tensor_j Stress tensor of particle j for its
 * interaction with i.
 * @param pi First particle.
 * @param pj Second particle.
 * @param r The particle separation.
 */
__attribute__((always_inline)) INLINE static void
hydro_set_pairwise_stress_tensors_strength(float pairwise_stress_tensor_i[3][3],
                                           float pairwise_stress_tensor_j[3][3],
                                           const struct part *restrict pi,
                                           const struct part *restrict pj,
                                           const float r) {

  const struct mat_params *mp_i = material_params(pi->mat_id);
  const struct mat_params *mp_j = material_params(pj->mat_id);
  const struct strength_props *strength_props = strength_get_props();

  strength_set_pairwise_stress_tensors(pairwise_stress_tensor_i,
                                       pairwise_stress_tensor_j, pi, pj, r,
                                       mp_i, mp_j, strength_props);
}

/**
 * @brief Extra strength density interaction between two particles
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wj The value of the unmodified kernel function W(r, hj) * hj^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 * @param wj_dx The norm of the gradient of wj: dW(r, hj)/dr * hj^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_density_strength(struct part *restrict pi,
                                   struct part *restrict pj, const float dx[3],
                                   const float wi, const float wj,
                                   const float wi_dx, const float wj_dx) {}

/**
 * @brief Extra strength density interaction between two particles
 * (non-symmetric)
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_nonsym_density_strength(struct part *restrict pi,
                                          const struct part *restrict pj,
                                          const float dx[3], const float wi,
                                          const float wi_dx) {}

/**
 * @brief Extra strength gradient interaction between two particles
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wj The value of the unmodified kernel function W(r, hj) * hj^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 * @param wj_dx The norm of the gradient of wj: dW(r, hj)/dr * hj^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_gradient_strength(struct part *restrict pi,
                                    struct part *restrict pj, const float dx[3],
                                    const float wi, const float wj,
                                    const float wi_dx, const float wj_dx) {}

/**
 * @brief Extra strength gradient interaction between two particles
 * (non-symmetric)
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_nonsym_gradient_strength(struct part *restrict pi,
                                           const struct part *restrict pj,
                                           const float dx[3], const float wi,
                                           const float wi_dx) {}

/**
 * @brief Extra strength force interaction between two particles
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param Gi Kernel gradient for first particle.
 * @param Gj Kernel gradient for second particle.
 * @param G_mean Pair-mean kernel gradient.
 * @param r_inv The inverse of the particle separation.
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_force_strength(struct part *restrict pi,
                                 struct part *restrict pj, const float dx[3],
                                 const float Gi[3], const float Gj[3],
                                 const float G_mean[3], const float r_inv) {

  /* Add contribution to dv/dr for interactions with strength. */
  /* NOTE: currently not linear exact at non-strength boundaries, since
   * particles across boundary are still used to construct the kernel. */
  if (!strength_is_strengthless_interaction(pi, pj)) {
    strength_add_velocity_gradient_contribution(pi->strength_data.dv_force_loop,
                                                pi->v, pj->v, Gi,
                                                pj->mass / pj->rho_evol);
    strength_add_velocity_gradient_contribution(pj->strength_data.dv_force_loop,
                                                pj->v, pi->v, Gj,
                                                pi->mass / pi->rho_evol);
  }

  acoustic_fluidisation_iact_force(pi, pj, G_mean, r_inv);
}

/**
 * @brief Extra strength force interaction between two particles (non-symmetric)
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param Gi Kernel gradient for first particle.
 * @param G_mean Pair-mean kernel gradient.
 * @param r_inv The inverse of the particle separation.
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_nonsym_force_strength(struct part *restrict pi,
                                        const struct part *restrict pj,
                                        const float dx[3], const float Gi[3],
                                        const float G_mean[3],
                                        const float r_inv) {

  /* Add contribution to dv/dr for interactions with strength. */
  /* NOTE: currently not linear exact at non-strength boundaries, since
   * particles across boundary are still used to construct the kernel. */
  if (!strength_is_strengthless_interaction(pi, pj)) {
    strength_add_velocity_gradient_contribution(pi->strength_data.dv_force_loop,
                                                pi->v, pj->v, Gi,
                                                pj->mass / pj->rho_evol);
  }

  acoustic_fluidisation_iact_nonsym_force(pi, pj, G_mean, r_inv);
}

#endif /* SWIFT_REMIX_STRENGTH_IACT_DEFAULT_H */
