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
#ifndef SWIFT_ACOUSTIC_FLUIDISATION_MELOSH_H
#define SWIFT_ACOUSTIC_FLUIDISATION_MELOSH_H

/**
 * @file strength/acoustic_fluidisation/acoustic_fluidisation_melosh.h
 * @brief Melosh acoustic fluidisation, as in Hay et al. (2024) and Rajšić et
 * al. (2024).
 */

#include "const.h"
#include "strength/acoustic_fluidisation/acoustic_fluidisation_data.h"

#include <stdint.h>
#include <string.h>

/**
 * @brief Returns whether a material has the acoustic fluidisation model.
 *
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static int
acoustic_fluidisation_is_enabled(const struct mat_params *mp) {

  return mp->acoustic_fluidisation_lambda > 0.f;
}

/**
 * @brief Computes min(Y_static, Y_eff(tau)), the yield stress limited by the
 * effective yield stress of acoustic fluidisation at shear stress tau.
 *
 * Y_eff is not formed when it would be >= Y_static, so that it never
 * overflows when erfc(chi) underflows.
 *
 * @param tau The shear stress, sqrt(J_2), in chi.
 * @param yield_stress_static The yield stress without acoustic fluidisation.
 * @param Y_eff_strong The effective yield stress for chi = 0.
 * @param pressure The pressure.
 * @param pressure_vib The vibrational pressure.
 * @param mu_d The coefficient of internal friction of damaged material.
 */
__attribute__((always_inline)) INLINE static float
acoustic_fluidisation_compute_limited_yield_stress(
    const float tau, const float yield_stress_static, const float Y_eff_strong,
    const float pressure, const float pressure_vib, const float mu_d) {

  const float chi = fmaxf((pressure - tau / mu_d) / pressure_vib, 0.f);
  const float erfc_chi = erfcf(chi);

  if (2.f * Y_eff_strong >= (yield_stress_static + Y_eff_strong) * erfc_chi) {
    return yield_stress_static;
  }
  return Y_eff_strong * (2.f / erfc_chi - 1.f);
}

/**
 * @brief Limits the yield stress by the effective yield stress of acoustic
 * fluidisation.
 *
 * @param yield_stress The yield stress.
 * @param s The strength state of the particle.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_apply_to_yield_stress(float *yield_stress,
                                            struct strength_state *s,
                                            const struct mat_params *mp) {

  if (!acoustic_fluidisation_is_enabled(mp)) return;
  if (strength_state_get_phase(s, mp) != mat_phase_solid) return;

  const float E = s->acoustic_fluidisation.E;
  if (E <= 0.f) return;

  const float strain_rate_II = sqrtf(strength_state_get_strain_rate_J_2(s, mp));
  if (strain_rate_II == 0.f) return;

  const float density = s->density;
  const float soundspeed = strength_state_get_soundspeed(s, mp);
  const float pressure_vib = density * soundspeed * sqrtf(2.f * E);
  if (pressure_vib <= 0.f) return;

  const float pressure = strength_state_get_pressure(s, mp);
  const float mu_d = mp->yield_stress_collins_mu_d;
  const float yield_stress_static = *yield_stress;

  /* Y_eff = rho lambda c_p / (2 psi) (2 / erfc(chi) - 1) sqrt(J_2(strain
   * rate)). No extra factor 2: Hay et al. (2024) Eq. 8 writes 2 eta_eff but
   * expands it to this, as does Rajsic et al. (2024) Eq. 5, and Hay et al.
   * Section 4.2 calibrates against this form. */
  const float Y_eff_strong =
      density * mp->acoustic_fluidisation_lambda * soundspeed /
      (2.f * mp->acoustic_fluidisation_psi) * strain_rate_II;

  if (acoustic_fluidisation_compute_limited_yield_stress(
          yield_stress_static, yield_stress_static, Y_eff_strong, pressure,
          pressure_vib, mu_d) >= yield_stress_static) {
    return;
  }

  /* Departure from Hay et al. and Rajsic et al. (2024), who presumably evaluate
   * chi from the current stress, which lags one step: Y is instead the root
   * tau* of tau = min(Y_static, Y_eff(tau)), which is unique in [0, Y_static].
   * The bisection is on the bits of tau, which order positive floats, and
   * returns the lower bracket, for which tau <= min(Y_static, Y_eff(tau)). */
  uint32_t bits_low = 0;
  uint32_t bits_high;
  memcpy(&bits_high, &yield_stress_static, sizeof(bits_high));
  for (int i = 0; i < 31; i++) {
    const uint32_t bits = bits_low + (bits_high - bits_low) / 2;
    float tau;
    memcpy(&tau, &bits, sizeof(tau));
    if (tau >= acoustic_fluidisation_compute_limited_yield_stress(
                   tau, yield_stress_static, Y_eff_strong, pressure,
                   pressure_vib, mu_d)) {
      bits_high = bits;
    } else {
      bits_low = bits;
    }
  }
  memcpy(yield_stress, &bits_low, sizeof(bits_low));
}

/**
 * @brief Adds the regeneration and dissipation of acoustic energy to the rate
 * of change of E, and the opposite to the rate of change of u.
 *
 * Computed once at the end of the force calculation, from the drifted values,
 * and used to evolve E in the drift and kicks. The dissipation rate is also
 * stored for the time-step.
 *
 * @param p The particle of interest.
 * @param s The strength state of the particle, from its drifted values.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_compute_rates(struct part *restrict p,
                                    struct strength_state *s,
                                    const struct mat_params *mp) {

  if (!acoustic_fluidisation_is_enabled(mp)) return;

  /* S:edot, with the off-diagonal elements counted twice. In 2D, edot_zz = 0
   * so S_zz does not contribute. Only solid particles regenerate E. */
  float work_rate = 0.f;
  if (strength_state_get_phase(s, mp) == mat_phase_solid) {
    for (int i = 0; i < sym_matrix_num_elements; i++) {
      const float multiplicity = (i < hydro_dimension_integer) ? 1.f : 2.f;
      work_rate += multiplicity * s->deviatoric_stress_tensor.elements[i] *
                   s->strain_rate_tensor.elements[i];
    }
  }

  /* Departure from Hay et al. (2024): the shear work is clipped at zero, so
   * that elastic unloading can't drain E. The u coupling uses the same clipped
   * term, so energy is still conserved exactly. */
  const float shear_work = max(work_rate, 0.f) / s->density;

  /* Departure from Hay et al. (2024): no volumetric source (e_v), which Rajsic
   * et al. (2024) found redundant once shear regeneration is included. */
  const float regeneration = mp->acoustic_fluidisation_e_s * shear_work;

  const float dissipation_rate =
      strength_state_get_soundspeed(s, mp) /
      (mp->acoustic_fluidisation_lambda * mp->acoustic_fluidisation_Q);
  p->strength_data.acoustic_fluidisation_rates.dissipation_rate =
      dissipation_rate;
  const float dissipation = dissipation_rate * s->acoustic_fluidisation.E;

  p->strength_data.acoustic_fluidisation_rates.E_dt +=
      regeneration - dissipation;
  p->u_dt += dissipation - regeneration;
}

/**
 * @brief Limits the time-step by the dissipation and scattering of acoustic
 * energy.
 *
 * @param dt_cfl The time-step, to be limited.
 * @param p The particle of interest.
 * @param props The strength properties.
 */
__attribute__((always_inline)) INLINE static void
strength_compute_timestep_acoustic_fluidisation(
    float *dt_cfl, const struct part *restrict p,
    const struct strength_props *props) {

  if (!acoustic_fluidisation_is_enabled(material_params(p->mat_id))) return;

  const float factor = props->acoustic_fluidisation_timestep_factor;
  const float dissipation_rate =
      p->strength_data.acoustic_fluidisation_rates.dissipation_rate;
  if (dissipation_rate > 0.f) {
    *dt_cfl = min(*dt_cfl, factor / dissipation_rate);
  }

  const float D_max = props->acoustic_fluidisation_D_max;
  if (D_max > 0.f) {
    *dt_cfl = min(*dt_cfl, factor * p->h * p->h / D_max);
  }
}

/**
 * @brief Returns whether acoustic energy scatters between two particles.
 *
 * @param pi First particle.
 * @param pj Second particle.
 */
__attribute__((always_inline)) INLINE static int
acoustic_fluidisation_is_scattering(const struct part *restrict pi,
                                    const struct part *restrict pj) {

  /* Departure from Hay et al. and Rajsic et al. (2024): scattering only acts
   * between solid particles that interact with strength (same object, if
   * object IDs are on), and only when both materials have the model. iSALE
   * instead uses a single bulk E field across mixed cells. */
  return !strength_is_strengthless_interaction(pi, pj) &&
         acoustic_fluidisation_is_enabled(material_params(pi->mat_id)) &&
         acoustic_fluidisation_is_enabled(material_params(pj->mat_id));
}

/**
 * @brief Returns the pair factor of the SPH Laplacian for the scattering of
 * acoustic energy, -2 (D_i + D_j) / (rho_i + rho_j) (E_i - E_j) |G_mean| / r,
 * with D = xi / 4. dE_i/dt gains m_j times this and dE_j/dt loses m_i times
 * it.
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param G_mean The pair-mean kernel gradient of the force loop.
 * @param r_inv The inverse of the particle separation.
 */
__attribute__((always_inline)) INLINE static float
acoustic_fluidisation_scattering_factor(const struct part *restrict pi,
                                        const struct part *restrict pj,
                                        const float G_mean[3],
                                        const float r_inv) {

  const float diffusivity_sum =
      0.25f * (material_params(pi->mat_id)->acoustic_fluidisation_xi +
               material_params(pj->mat_id)->acoustic_fluidisation_xi);
  const float mod_G = sqrtf(G_mean[0] * G_mean[0] + G_mean[1] * G_mean[1] +
                            G_mean[2] * G_mean[2]);

  return -2.f * diffusivity_sum / (pi->rho + pj->rho) *
         (pi->strength_data.acoustic_fluidisation.E -
          pj->strength_data.acoustic_fluidisation.E) *
         mod_G * r_inv;
}

/**
 * @brief Adds the scattering of acoustic energy between two particles to
 * their rates of change of E.
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param G_mean The pair-mean kernel gradient of the force loop.
 * @param r_inv The inverse of the particle separation.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_iact_force(struct part *restrict pi,
                                 struct part *restrict pj,
                                 const float G_mean[3], const float r_inv) {

  if (!acoustic_fluidisation_is_scattering(pi, pj)) return;

  const float factor =
      acoustic_fluidisation_scattering_factor(pi, pj, G_mean, r_inv);
  pi->strength_data.acoustic_fluidisation_rates.E_dt += pj->mass * factor;
  pj->strength_data.acoustic_fluidisation_rates.E_dt -= pi->mass * factor;
}

/**
 * @brief Adds the scattering of acoustic energy from particle j to the rate of
 * change of E of particle i (non-symmetric).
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
                                        const float r_inv) {

  if (!acoustic_fluidisation_is_scattering(pi, pj)) return;

  pi->strength_data.acoustic_fluidisation_rates.E_dt +=
      pj->mass * acoustic_fluidisation_scattering_factor(pi, pj, G_mean, r_inv);
}

/**
 * @brief Get acoustic fluidisation state of particle at last drift time.
 *
 * @param p The particle of interest.
 */
__attribute__((
    always_inline)) INLINE static struct strength_acoustic_fluidisation
strength_get_acoustic_fluidisation(const struct part *restrict p) {

  return p->strength_data.acoustic_fluidisation;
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

  return xp->strength_data.acoustic_fluidisation_full;
}

/**
 * @brief Resets the rate of change of the acoustic energy before the force
 * loop.
 *
 * @param p The particle of interest.
 */
__attribute__((always_inline)) INLINE static void
strength_reset_acceleration_acoustic_fluidisation(struct part *restrict p) {

  p->strength_data.acoustic_fluidisation_rates.E_dt = 0.f;
}

/**
 * @brief Sets the values of additional particle acoustic fluidisation
 * properties at a kick time
 *
 * @param p The particle of interest.
 * @param xp The extended data of this particle.
 */
__attribute__((always_inline)) INLINE static void
strength_reset_predicted_values_acoustic_fluidisation(
    struct part *restrict p, const struct xpart *restrict xp) {

  p->strength_data.acoustic_fluidisation =
      xp->strength_data.acoustic_fluidisation_full;
}

/**
 * @brief Evolves the acoustic energy over a time-step.
 *
 * @param acoustic_fluidisation The acoustic fluidisation state.
 * @param E_dt The rate of change of the acoustic energy.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void acoustic_fluidisation_evolve(
    struct strength_acoustic_fluidisation *acoustic_fluidisation,
    const float E_dt, const float dt_therm) {

  acoustic_fluidisation->E += E_dt * dt_therm;

  /* Departure from Hay et al. and Rajsic et al. (2024): E is floored at 0.
   * With the time-step limits this only catches round-off. */
  acoustic_fluidisation->E = max(acoustic_fluidisation->E, 0.f);
}

/**
 * @brief Evolves particle acoustic energy in the drift
 *
 * @param p The particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_predict_evolve(struct part *restrict p,
                                     const float dt_therm) {

  acoustic_fluidisation_evolve(
      &p->strength_data.acoustic_fluidisation,
      p->strength_data.acoustic_fluidisation_rates.E_dt, dt_therm);
}

/**
 * @brief Evolves particle acoustic energy in the kick
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 * @param dt_therm The time-step duration.
 */
__attribute__((always_inline)) INLINE static void
acoustic_fluidisation_kick_evolve(const struct part *restrict p,
                                  struct xpart *restrict xp,
                                  const float dt_therm) {

  acoustic_fluidisation_evolve(
      &xp->strength_data.acoustic_fluidisation_full,
      p->strength_data.acoustic_fluidisation_rates.E_dt, dt_therm);
}

/**
 * @brief Initialises the acoustic fluidisation properties for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions or assignments between the particle
 * and extended particle fields.
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 */
__attribute__((always_inline)) INLINE static void
strength_first_init_part_acoustic_fluidisation(struct part *restrict p,
                                               struct xpart *restrict xp) {

  const float E_0 = p->strength_data.initial_acoustic_energy;
  if (!(E_0 >= 0.f))
    error("Particle %lld has initial acoustic energy %g, less than 0", p->id,
          E_0);

  if ((E_0 > 0.f) &&
      !acoustic_fluidisation_is_enabled(material_params(p->mat_id)))
    error(
        "Particle %lld has initial acoustic energy %g, but material %d has no "
        "AcousticFluidisationMelosh parameters",
        p->id, E_0, p->mat_id);

  p->strength_data.acoustic_fluidisation.E = E_0;
  xp->strength_data.acoustic_fluidisation_full.E = E_0;
  p->strength_data.acoustic_fluidisation_rates.E_dt = 0.f;
  p->strength_data.acoustic_fluidisation_rates.dissipation_rate = 0.f;
}

#endif /* SWIFT_ACOUSTIC_FLUIDISATION_MELOSH_H */
