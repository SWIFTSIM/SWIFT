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
#ifndef SWIFT_PLANETARY_STRENGTH_DEFAULT_H
#define SWIFT_PLANETARY_STRENGTH_DEFAULT_H

/**
 * @file Planetary/strength/default/hydro_strength.h
 * @brief Planetary implementation of SPH with default material strength
 */

#include "const.h"
#include "equation_of_state.h"
#include "hydro_parameters.h"
#include "math.h"
#include "strength.h"

/**
 * @brief Initialises the strength state of a particle from its drifted values.
 *
 * @param s The strength state to be initialised.
 * @param p The particle of interest.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void
hydro_strength_state_init_drift(struct strength_state *s,
                                const struct part *restrict p,
                                const struct mat_params *mp) {

  strength_state_init(s, p->mat_id, p->mass, p->strength_data.rho_evol, p->u,
                      strength_get_damage(p), strength_get_porosity(p),
                      strength_get_acoustic_fluidisation(p),
                      p->strength_data.deviatoric_stress_tensor,
                      p->strength_data.strain_rate_tensor, p->phase,
                      p->is_h_max, mp);
  strength_state_set_method_fields(s, p, mp);
}

/**
 * @brief Initialises the strength state of a particle from its kicked values.
 *
 * @param s The strength state to be initialised.
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void
hydro_strength_state_init_kick(struct strength_state *s,
                               const struct part *restrict p,
                               const struct xpart *restrict xp,
                               const struct mat_params *mp) {

  strength_state_init(
      s, p->mat_id, p->mass, xp->strength_data.rho_evol_full, xp->u_full,
      strength_get_damage_full(p, xp), strength_get_porosity_full(p, xp),
      strength_get_acoustic_fluidisation_full(p, xp),
      xp->strength_data.deviatoric_stress_tensor_full,
      p->strength_data.strain_rate_tensor, p->phase, p->is_h_max, mp);
  strength_state_set_method_fields(s, p, mp);
}
/**
 * @brief Stores the quantities derived from the strength state on the particle.
 *
 * Every quantity on the particle that is derived from the strength state is set
 * here, so that they always come from the same state.
 *
 * @param p The particle of interest.
 * @param s The strength state of the particle, from its drifted values.
 * @param mp The material parameters.
 */
__attribute__((always_inline)) INLINE static void
hydro_strength_state_store_drift(struct part *restrict p,
                                 struct strength_state *s,
                                 const struct mat_params *mp) {

  p->phase = strength_state_get_phase(s, mp);
  p->strength_data.stress_tensor = strength_state_get_stress_tensor(s, mp);

#ifdef STRENGTH_ARTIFICIAL_STRESS_BASIS_INDEPENDENT
  const float *principal_stresses =
      strength_state_get_principal_stresses(s, mp);
  p->strength_data.max_principal_stress =
      fmaxf(principal_stresses[0],
            fmaxf(principal_stresses[1], principal_stresses[2]));
#endif
}

/**
 * @brief Gets the pressure from the strength state, with tension limited by
 * the minimum pressure and by damage, depending on the yield stress method.
 *
 * @param p The particle of interest.
 * @param pressure The pressure from the EoS.
 */
__attribute__((always_inline)) INLINE static float
hydro_get_comoving_pressure_strength(const struct part *restrict p,
                                     const float pressure) {

  /* Strength state from the drifted values. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);

  return strength_state_get_pressure(&s, mp);
}

/**
 * @brief Gets the sound speed from the strength state.
 *
 * @param p The particle of interest.
 * @param soundspeed The sound speed from the EoS.
 */
__attribute__((always_inline)) INLINE static float
hydro_get_comoving_soundspeed_strength(const struct part *restrict p,
                                       const float soundspeed) {

  /* Strength state from the drifted values. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);

  return strength_state_get_soundspeed(&s, mp);
}

/**
 * @brief Gets the entropy from the strength state.
 *
 * @param p The particle of interest.
 * @param entropy The entropy from the EoS.
 */
__attribute__((always_inline)) INLINE static float
hydro_get_drifted_comoving_entropy_strength(const struct part *restrict p,
                                            const float entropy) {

  /* Strength state from the drifted values. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);

  return strength_state_get_entropy(&s, mp);
}

/**
 * @brief Gets the entropy from the strength state, with the kicked internal
 * energy.
 *
 * @param p The particle of interest.
 * @param xp The extended data of the particle of interest.
 * @param entropy The entropy from the EoS.
 */
__attribute__((always_inline)) INLINE static float
hydro_get_comoving_entropy_strength(const struct part *restrict p,
                                    const struct xpart *restrict xp,
                                    const float entropy) {

  /* Strength state from the drifted values, with the kicked internal energy. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  strength_state_init(
      &s, p->mat_id, p->mass, p->strength_data.rho_evol, xp->u_full,
      strength_get_damage(p), strength_get_porosity(p),
      strength_get_acoustic_fluidisation(p),
      p->strength_data.deviatoric_stress_tensor,
      p->strength_data.strain_rate_tensor, p->phase, p->is_h_max, mp);

  return strength_state_get_entropy(&s, mp);
}

/**
 * @brief Updates the hydro (+ strength) time-step based on strength methods.
 *
 *
 * @param dt_cfl The hydro (+ strength) time-step.
 * @param p The particle of interest.
 * @param hydro_properties The hydro properties.
 */
__attribute__((always_inline)) INLINE static void
hydro_compute_timestep_strength(
    float *dt_cfl, const struct part *restrict p,
    const struct hydro_props *restrict hydro_properties) {

  /* Update dt_cfl with damage contribution. */
  strength_compute_timestep_damage(dt_cfl, p, strength_get_props());

  /* Update dt_cfl with acoustic fluidisation contribution. */
  strength_compute_timestep_acoustic_fluidisation(dt_cfl, p,
                                                  strength_get_props());
}

/**
 * @brief Updates the max wave speed based on strength methods.
 *
 * @param wave_speed The wave speed to be updated.
 * @param p The particle of interest.
 * @param soundspeed The sound speed.
 * @param density The density.
 */
__attribute__((always_inline)) INLINE static void
hydro_compute_max_wave_speed_strength(float *wave_speed,
                                      const struct part *restrict p,
                                      const float soundspeed,
                                      const float density) {

  const struct mat_params *mp = material_params(p->mat_id);

  strength_compute_max_wave_speed_stress_tensor(wave_speed, p, soundspeed,
                                                density, mp);
}

/**
 * @brief Prepares extra strength parameters for a particle for the density
 * calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void hydro_init_part_strength(
    struct part *restrict p) {}

/**
 * @brief Finishes extra strength parts of the density calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void hydro_end_density_strength(
    struct part *restrict p) {}

/**
 * @brief Prepares extra strength parameters for a particle for the force
 * calculation.
 *
 * @param p The particle to act upon
 * @param xp The extended particle data to act upon
 */
__attribute__((always_inline)) INLINE static void hydro_prepare_force_strength(
    struct part *restrict p, struct xpart *restrict xp) {

  /* Set the density to be used in the force loop to be the evolved density. */
  p->rho = p->strength_data.rho_evol;

#ifdef PLANETARY_FIXED_ENTROPY
  /* Override the internal energy to satisfy the fixed entropy.
   * Needs to happen here as well because of the updated rho. */
  p->u = gas_internal_energy_from_entropy(p->rho, p->s_fixed, p->mat_id);
  xp->u_full = p->u;
#endif

  /* Strength state from the drifted values. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);

  /* Store the quantities derived from the state. */
  hydro_strength_state_store_drift(p, &s, mp);
}

/**
 * @brief Resets strength time derivative fields in preparation
 * for the sums taking  place in the various force tasks.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void
hydro_reset_acceleration_strength(struct part *restrict p) {

  p->strength_data.drho_dt = 0.0f;

  memset(p->strength_data.dv_force_loop, 0,
         sizeof(p->strength_data.dv_force_loop));
  zero_sym_matrix(&p->strength_data.dS_dt);
  strength_reset_acceleration_acoustic_fluidisation(p);
}

/**
 * @brief Finishes extra strength parts of the force calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void hydro_end_force_strength(
    struct part *restrict p) {

  /* Compute strain rate and rotation rate. */
  float strain_rate_tensor[hydro_dimension_integer][hydro_dimension_integer];
  float rotation_rate_tensor[hydro_dimension_integer][hydro_dimension_integer];
  strength_compute_strain_rate_tensor(strain_rate_tensor,
                                      p->strength_data.dv_force_loop);
  strength_compute_rotation_rate_tensor(rotation_rate_tensor,
                                        p->strength_data.dv_force_loop);
  get_sym_matrix_from_matrix(&p->strength_data.strain_rate_tensor,
                             strain_rate_tensor);

  /* Strength state from the drifted values. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);

  /* Update dS/dt for timestep. */
  stress_tensor_compute_dS_dt(&p->strength_data.dS_dt, rotation_rate_tensor, &s,
                              mp);

  /* Rates of damage accumulation, for the drift, kicks and time-step. */
  damage_compute_rates(p, &s, mp);

  /* Regeneration and dissipation of acoustic energy, with the opposite change
   * in u. */
  acoustic_fluidisation_compute_rates(p, &s, mp);

  /* Mechanical volumetric strain rate, for the drift and kicks. */
  porosity_compute_rate(
      p, &s, -p->strength_data.drho_dt / p->strength_data.rho_evol, mp);
}

/**
 * @brief Sets the values of additional particle strength properties at a
 * kick time
 *
 * @param p The particle.
 * @param xp The extended data of this particle.
 */
__attribute__((always_inline)) INLINE static void
hydro_reset_predicted_values_strength(struct part *restrict p,
                                      const struct xpart *restrict xp) {

  p->rho = xp->strength_data.rho_evol_full;
  p->strength_data.rho_evol = xp->strength_data.rho_evol_full;

  strength_reset_predicted_values_stress_tensor(p, xp);
  strength_reset_predicted_values_damage(p, xp);
  strength_reset_predicted_values_porosity(p, xp);
  strength_reset_predicted_values_acoustic_fluidisation(p, xp);

  /* Store the quantities derived from the state with the reset values. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);
  hydro_strength_state_store_drift(p, &s, mp);
}

/**
 * @brief Predict additional particle strength properties forward in time when
 * drifting. At beginning of hydro function, before hydro quantities have been
 * drifted.
 *
 * @param p The particle to act upon
 * @param dt_therm The time-step used to evolve hydrodynamical quantities.
 */
__attribute__((always_inline)) INLINE static void
hydro_predict_strength_beginning(struct part *restrict p,
                                 const float dt_therm) {

  /* S and damage are evolved like u, with the rates from the last force loop.
   */

  /* Strength state from the drifted values, before they are evolved. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);

  /* Evolve damage. */
  damage_predict_evolve(p, dt_therm);

  /* Evolve porosity. */
  porosity_predict_evolve(p, dt_therm);

  /* Evolve acoustic energy. */
  acoustic_fluidisation_predict_evolve(p, dt_therm);

  /* Evolve deviatoric stress tensor. */
  stress_tensor_evolve_deviatoric_stress_tensor(
      &p->strength_data.deviatoric_stress_tensor, p->strength_data.dS_dt, &s,
      mp, dt_therm);

  /* Apply yield stress to the stepped deviatoric stress tensor. The yield
   * stress comes from the state, at the start of the step like the rates, but
   * J_2 must be of the stepped tensor, since that is what gets limited. */
  p->strength_data.is_yielding = yield_apply_yield_stress_to_sym_matrix(
      &p->strength_data.deviatoric_stress_tensor,
      p->strength_data.deviatoric_stress_tensor, &s, mp);
}

/**
 * @brief Predict the evolved density forward in time when drifting, and use it
 * as the hydro density. After the hydro quantities have been drifted, and
 * before hydro_predict_strength_end().
 *
 * @param p The particle to act upon
 * @param dt_therm The time-step used to evolve hydrodynamical quantities.
 */
__attribute__((always_inline)) INLINE static void
hydro_predict_strength_density(struct part *restrict p, const float dt_therm) {

  /* Evolve density. */
  p->strength_data.rho_evol += p->strength_data.drho_dt * dt_therm;

  /* Compute minimum density */
  const float h_inv_dim = pow_dimension(1.0f / p->h); /* 1/h^d */
  const float min_rho = p->mass * kernel_root * h_inv_dim;

  /* Use the evolved density as the hydro density. */
  p->strength_data.rho_evol = max(p->strength_data.rho_evol, min_rho);
  p->rho = p->strength_data.rho_evol;
}

/**
 * @brief Predict additional particle strength properties forward in time when
 * drifting. At end of hydro function, after hydro quantities (including the
 * evolved density and internal energy) have been drifted.
 *
 * @param p The particle to act upon
 * @param dt_therm The time-step used to evolve hydrodynamical quantities.
 */
__attribute__((always_inline)) INLINE static void hydro_predict_strength_end(
    struct part *restrict p, const float dt_therm) {

  /* Strength state from the drifted values, with the evolved density. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);

  /* Store the quantities derived from the state. */
  hydro_strength_state_store_drift(p, &s, mp);
}

/**
 * @brief Kick the additional particle strength properties
 * At beginning of hydro function, before hydro quantities have been kicked.
 *
 * Additional hydrodynamic quantities are kicked forward in time here. These
 * include thermal quantities (thermal energy or total energy or entropy, ...).
 *
 * @param p The particle to act upon.
 * @param xp The particle extended data to act upon.
 * @param dt_therm The time-step for this kick (for thermodynamic quantities).
 */
__attribute__((always_inline)) INLINE static void hydro_kick_strength_beginning(
    struct part *restrict p, struct xpart *restrict xp, const float dt_therm) {

  /* Strength state from the kicked values, before they are evolved. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_kick(&s, p, xp, mp);

  /* Evolve damage. */
  damage_kick_evolve(p, xp, dt_therm);

  /* Evolve porosity. */
  porosity_kick_evolve(p, xp, dt_therm);

  /* Evolve acoustic energy. */
  acoustic_fluidisation_kick_evolve(p, xp, dt_therm);

  /* Evolve deviatoric stress tensor. */
  stress_tensor_evolve_deviatoric_stress_tensor(
      &xp->strength_data.deviatoric_stress_tensor_full, p->strength_data.dS_dt,
      &s, mp, dt_therm);

  /* Apply yield stress to the stepped deviatoric stress tensor. The yield
   * stress comes from the state, at the start of the step like the rates, but
   * J_2 must be of the stepped tensor, since that is what gets limited. */
  yield_apply_yield_stress_to_sym_matrix(
      &xp->strength_data.deviatoric_stress_tensor_full,
      xp->strength_data.deviatoric_stress_tensor_full, &s, mp);
}

/**
 * @brief Kick the evolved density forward in time. After the hydro quantities
 * have been kicked, and before hydro_kick_strength_end().
 *
 * @param p The particle to act upon.
 * @param xp The particle extended data to act upon.
 * @param dt_therm The time-step for this kick (for thermodynamic quantities).
 */
__attribute__((always_inline)) INLINE static void hydro_kick_strength_density(
    struct part *restrict p, struct xpart *restrict xp, const float dt_therm) {

  /* Evolve density. Note this comes after e.g. calculation of stress tensor for
   * strength evolution, since the stress tensor used in the evolution must be
   * at the current time. */
  const float delta_rho = p->strength_data.drho_dt * dt_therm;
  xp->strength_data.rho_evol_full =
      max(xp->strength_data.rho_evol_full + delta_rho,
          0.5f * xp->strength_data.rho_evol_full);

  /* Minimum SPH quantities */
  const float h = p->h;
  const float h_inv = 1.0f / h;                 /* 1/h */
  const float h_inv_dim = pow_dimension(h_inv); /* 1/h^d */
  const float floor_rho = p->mass * kernel_root * h_inv_dim;
  if (xp->strength_data.rho_evol_full < floor_rho) {
    xp->strength_data.rho_evol_full = floor_rho;
    p->strength_data.drho_dt = 0.f;
  }
}

/**
 * @brief Kick the additional particle strength properties
 * At end of hydro function, after hydro quantities have been kicked.
 *
 * Additional hydrodynamic quantities are kicked forward in time here. These
 * include thermal quantities (thermal energy or total energy or entropy, ...).
 *
 * @param p The particle to act upon.
 * @param xp The particle extended data to act upon.
 * @param dt_therm The time-step for this kick (for thermodynamic quantities).
 */
__attribute__((always_inline)) INLINE static void hydro_kick_strength_end(
    struct part *restrict p, struct xpart *restrict xp, const float dt_therm) {}

/**
 * @brief Initialises the strength properties for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions or assignments between the particle
 * and extended particle fields.
 *
 * @param p The particle to act upon
 * @param xp The extended particle data to act upon
 */
__attribute__((always_inline)) INLINE static void
hydro_first_init_part_strength(struct part *restrict p,
                               struct xpart *restrict xp) {

  p->strength_data.rho_evol = p->rho;
  xp->strength_data.rho_evol_full = p->strength_data.rho_evol;

  strength_first_init_part_stress_tensor(p, xp);
  strength_first_init_part_damage(p, xp);
  strength_first_init_part_porosity(p, xp);
  strength_first_init_part_acoustic_fluidisation(p, xp);

  /* Store the quantities derived from the initial state. */
  const struct mat_params *mp = material_params(p->mat_id);
  struct strength_state s;
  hydro_strength_state_init_drift(&s, p, mp);
  hydro_strength_state_store_drift(p, &s, mp);
}

#endif /* SWIFT_PLANETARY_STRENGTH_DEFAULT_H */
