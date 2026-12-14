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
#ifndef SWIFT_STRENGTH_STATE_H
#define SWIFT_STRENGTH_STATE_H

/**
 * @file strength/strength_state.h
 * @brief The state of a particle, as passed to the material strength methods.
 */

#include "strength/acoustic_fluidisation/acoustic_fluidisation_data.h"
#include "strength/damage/damage_data.h"
#include "strength/porosity/porosity_data.h"
#include "symmetric_matrix.h"

#include <stdbool.h>

/**
 * @brief Quantities derived from the strength state.
 *
 * Each one is computed the first time it is asked for, by its
 * strength_state_get_*() function, and then reused.
 */
struct strength_state_cache {

  /*! Phase */
  bool phase_computed;
  enum mat_phase phase;

  /*! Pressure */
  bool pressure_computed;
  float pressure;

  /*! Temperature */
  bool temperature_computed;
  float temperature;

  /*! Melting temperature */
  bool T_melt_computed;
  float T_melt;

  /*! Reference density */
  bool rho_0_computed;
  float rho_0;

  /*! Minimum pressure */
  bool P_min_computed;
  float P_min;

  /*! J_2 invariant of the deviatoric stress tensor */
  bool J_2_computed;
  float J_2;

  /*! Stress tensor, including the effects of damage */
  bool stress_tensor_computed;
  struct sym_matrix stress_tensor;

  /*! Principal stresses (eigenvalues of the stress tensor) */
  bool principal_stresses_computed;
  float principal_stresses[3];

  /*! J_2 invariant of the strain rate tensor */
  bool strain_rate_J_2_computed;
  float strain_rate_J_2;

#ifdef STRENGTH_YIELD_STRESS
  /*! Yield stress, including damage and weakening */
  bool yield_stress_computed;
  float yield_stress;
#endif
};

/**
 * @brief Particle properties used by the strength methods.
 *
 * Filled in by strength_state_init() with either the drifted or the
 * kicked values of a particle, so the strength methods don't need to read
 * from the particle directly.
 */
struct strength_state {

  /* Set from the particle */

  /*! Material ID */
  enum eos_planetary_material_id mat_id;

  /*! Mass */
  float mass;

  /*! Density */
  float density;

  /*! Porosity */
  struct strength_porosity porosity;

  /*! Acoustic fluidisation */
  struct strength_acoustic_fluidisation acoustic_fluidisation;

  /*! Specific internal energy */
  float u;

  /*! Damage */
  struct strength_damage damage;

  /*! Deviatoric stress tensor */
  struct sym_matrix deviatoric_stress_tensor;

  /*! Strain rate tensor */
  struct sym_matrix strain_rate_tensor;

  /*! Whether the particle reverts to fluid (e.g. smoothing length at h_max) */
  int reverts_to_fluid;

#ifdef STRENGTH_DAMAGE_SHEAR_COLLINS
  /*! Whether the yield stress limited the deviatoric stress tensor in the
   * last drift */
  int is_yielding;
#endif

#ifdef STRENGTH_DAMAGE_TENSILE_BENZ_ASPHAUG
  /*! Number of flaws for tensile damage accumulation */
  int number_of_flaws;

  /*! Activation thresholds of the flaws (points into the flaws loaded from
   * the ICs) */
  const float *activation_thresholds;
#endif

  /*! Quantities derived from the above, only read through
   * strength_state_get_*() */
  struct strength_state_cache cache;
};

/*
 * Getters for the derived quantities. They are declared here so that any
 * strength method can use them, and defined in strength_state_setup.h.
 */
__attribute__((always_inline)) INLINE static enum mat_phase
strength_state_get_phase(struct strength_state *s, const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float
strength_state_get_intrinsic_density(const struct strength_state *s);

__attribute__((always_inline)) INLINE static float strength_state_get_pressure(
    struct strength_state *s, const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float
strength_state_get_soundspeed(struct strength_state *s,
                              const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float
strength_state_get_temperature(struct strength_state *s,
                               const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float strength_state_get_T_melt(
    struct strength_state *s, const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float strength_state_get_rho_0(
    struct strength_state *s, const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float strength_state_get_P_min(
    struct strength_state *s, const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float strength_state_get_J_2(
    struct strength_state *s, const struct mat_params *mp);

__attribute__((always_inline)) INLINE static struct sym_matrix
strength_state_get_stress_tensor(struct strength_state *s,
                                 const struct mat_params *mp);

__attribute__((always_inline)) INLINE static const float *
strength_state_get_principal_stresses(struct strength_state *s,
                                      const struct mat_params *mp);

__attribute__((always_inline)) INLINE static float
strength_state_get_strain_rate_J_2(struct strength_state *s,
                                   const struct mat_params *mp);

#ifdef STRENGTH_YIELD_STRESS
__attribute__((always_inline)) INLINE static float
strength_state_get_yield_stress(struct strength_state *s,
                                const struct mat_params *mp);
#endif

#endif /* SWIFT_STRENGTH_STATE_H */
