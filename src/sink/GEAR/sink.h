/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2021 Loic Hausammann (loic.hausammann@epfl.ch)
 *               2024 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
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
#ifndef SWIFT_GEAR_SINK_H
#define SWIFT_GEAR_SINK_H

#include <float.h>

/* Put pragma if gsl around here */
#ifdef HAVE_LIBGSL
#include <gsl/gsl_cdf.h>
#endif

/* Local includes */
#include "active.h"
#include "chemistry.h"
#include "cooling.h"
#include "feedback.h"
#include "minmax.h"
#include "periodic.h"
#include "random.h"
#include "sink_getters.h"
#include "sink_part.h"
#include "sink_properties.h"
#include "sink_setters.h"
#include "star_formation.h"

#ifdef SWIFT_GRAVITY_NO_POTENTIAL
#error "GEAR sink particles require the gravitational potential"
#endif

/**
 * @brief Computes the time-step of a given sink particle.
 *
 * @param sink Pointer to the sink-particle data.
 * @param sink_properties Properties of the sink model.
 * @param with_cosmology Are we running with cosmological time integration.
 * @param cosmo The current cosmological model (used if running with
 * cosmology).
 * @param grav_props The current gravity properties.
 * @param time The current time (used if running without cosmology).
 * @param time_base The time base.
 */
__attribute__((always_inline)) INLINE static float sink_compute_timestep(
    const struct sink *const sink, const struct sink_props *sink_properties,
    const int with_cosmology, const struct cosmology *cosmo,
    const struct gravity_props *grav_props, const double time,
    const double time_base) {

  /* Background sink particles have no time-step limits */
  if (sink->birth_data.time == -1.) {
    return FLT_MAX;
  }

  /* CFL condition for sink. Notice the conversion to physical units ------- */
  const float CFL_condition = sink_properties->CFL_condition;
  const double gas_v_phys[3] = {
      sink->to_collect.velocity_gas[0] * cosmo->a_inv,
      sink->to_collect.velocity_gas[1] * cosmo->a_inv,
      sink->to_collect.velocity_gas[2] * cosmo->a_inv};
  double gas_v_norm2 = gas_v_phys[0] * gas_v_phys[0] +
                       gas_v_phys[1] * gas_v_phys[1] +
                       gas_v_phys[2] * gas_v_phys[2];

  const double gas_c_phys =
      sink->to_collect.sound_speed_gas * cosmo->a_factor_sound_speed;
  const double gas_c_phys2 = gas_c_phys * gas_c_phys;
  const float denominator = sqrtf(gas_c_phys2 + gas_v_norm2);
  const float h_min =
      cosmo->a * kernel_gamma * min(sink->h, sink->to_collect.minimal_h_gas);
  float dt_cfl = 0.0;

  /* This case can happen if the sink is just born. */
  if (gas_v_norm2 == 0.0) {
    dt_cfl = FLT_MAX;
  } else {
    dt_cfl = 2.f * CFL_condition * h_min / denominator;
  }

  /* Free fall time condition: the sink must anticipate gas collapse ------- */
  const float rho_sink =
      3.0 * sink->mass / (4.0 * M_PI * h_min * h_min * h_min);
  const float dt_ff =
      sqrtf(3.0 * M_PI / (32.0 * grav_props->G_Newton * rho_sink));

  /* Compute sink-sink orbital integration timestep ------------------------ */
  float dt_2_body = 0.0;

  /* If there are no sink neighbours, then the values are FLT_MAX. Prevent
     giving a NaN to the timestep */
  if ((sink->to_collect.minimal_sink_t_c == FLT_MAX) ||
      (sink->to_collect.minimal_sink_t_dyn == FLT_MAX)) {
    dt_2_body = FLT_MAX;
  } else {
    dt_2_body = sink->to_collect.minimal_sink_t_c *
                sink->to_collect.minimal_sink_t_dyn /
                (sink->to_collect.minimal_sink_t_c +
                 sink->to_collect.minimal_sink_t_dyn);
  }

  /* SF - accretion timestep ------------------------------------------------*/
  /* Now, limit timestep by computing how much we restricted the sink accretion
     for SF reasons compared to an unrestricted accretion.
     Note: If we divide by mass_eligible_swallow, we get the relative error
     compared to unrestricted swallow. */
  const float Delta_M =
      sink->to_collect.mass_swallowed - sink->to_collect.mass_eligible_swallow;

  /* We want a big timestep if the error is small. */
  float dt_SF = FLT_MAX;

  /* If Delta_M < 0, then we are limiting the accretion rate by a huge factor.
     To avoid biasing the SFR too much, do a small timestep to accrete the
     remaining mass sooner. */
  if (sink_properties->n_IMF > 0 && Delta_M < 0) {
    /* Compute an accretion rate using this Delta_M. Use the minmal timestep
     based on the local gas properties. If we use the current timestep, then we
     can end up with timesteps smaller and smaller until they are smaller than
     the minimal engine timestep. */
    const float dt_tmp = min3(dt_cfl, dt_ff, dt_2_body);
    const float M_dot = Delta_M / dt_tmp;
    dt_SF = sink_properties->tolerance_SF_timestep *
            sink->to_collect.mass_eligible_swallow / fabsf(M_dot);
  }

  /* Sink age (in internal units) */
  double sink_age = sink_get_sink_age(sink, with_cosmology, cosmo, time);

  /* Take the minimum dt --------------------------------------------------- */
  float dt = min3(dt_cfl, dt_ff, dt_SF);

  /* What age category are we in? */
  if (sink_age > sink_properties->age_threshold_unlimited) {
    return dt_2_body;
  } else if (sink_age > sink_properties->age_threshold) {
    dt = min3(dt, dt_2_body, sink_properties->max_time_step_old);
    return dt;
  } else {
    dt = min3(dt, dt_2_body, sink_properties->max_time_step_young);
    return dt;
  }
}

/**
 * @brief Initialises the sink-particles for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions.
 *
 * @param sp The #sink particle to act upon.
 * @param sink_props The properties of the sink particles scheme.
 * @param e The #engine
 */
__attribute__((always_inline)) INLINE static void sink_first_init_sink(
    struct sink *sp, const struct sink_props *sink_props,
    const struct engine *e) {

  /* Set the smoothing length if it is fixed. Note that, otherwise, the
     smoothing lengths were read from the ICs. */
  if (sink_props->use_fixed_r_cut) {
    sp->h = sink_props->cut_off_radius / kernel_gamma;
  }

  sp->time_bin = 0;

  sp->number_of_gas_swallows = 0;
  sp->number_of_direct_gas_swallows = 0;
  sp->number_of_sink_swallows = 0;
  sp->number_of_direct_sink_swallows = 0;
  sp->swallowed_angular_momentum[0] = 0.f;
  sp->swallowed_angular_momentum[1] = 0.f;
  sp->swallowed_angular_momentum[2] = 0.f;
  sp->accretion_rate = 0.f;
  sp->SFR = 0.f;
  sp->n_stars = 0;

  sp->has_IMF_changed_from_popIII_to_popII = 0;

  sink_mark_sink_as_not_swallowed(&sp->merger_data);
  feedback_first_init_sink(sp);

  /* Bug fix: Setup the target mass for sink formation after reading the
     ICs. Otherwise sink->target_mass_Msun = 0.0 and a sink present in the IC
     spawn a star of mass 0.0... */
  sink_update_target_mass(sp, sink_props, e, 0);

  /* Initialize to the mass of the sink */
  sp->mass_tot_before_star_spawning = sp->mass;

  /* Init properties based on the local gas */
  sp->to_collect.minimal_h_gas = FLT_MAX;
  sp->to_collect.rho_gas = 0.0;
  sp->to_collect.internal_energy_gas = 0.0;
  sp->to_collect.sound_speed_gas = 0.0;
  sp->to_collect.velocity_gas[0] = 0.0;
  sp->to_collect.velocity_gas[1] = 0.0;
  sp->to_collect.velocity_gas[2] = 0.0;
  sp->to_collect.minimal_sink_t_c = FLT_MAX;
  sp->to_collect.minimal_sink_t_dyn = FLT_MAX;
  sp->to_collect.mass_eligible_swallow = 0.0;
  sp->to_collect.mass_swallowed = sp->mass;
}

/**
 * @brief Initialisation of particle data before the hydro density loop.
 * Note: during initalisation (space_init)
 *
 * @param p The #part to act upon.
 * @param sink_props The properties of the sink particles scheme.
 */
__attribute__((always_inline)) INLINE static void sink_init_part(
    struct part *restrict p, const struct sink_props *sink_props) {

  struct sink_part_data *cpd = &p->sink_data;

  if (sink_props->disable_sink_formation) {
    cpd->can_form_sink = 0;
  } else {
    cpd->can_form_sink = 1;
  }
  cpd->N_neighbours = 0;
  cpd->M_tot = 0.0;
  cpd->max_potential = cpd->potential;
  cpd->min_neighbour_potential = FLT_MAX;

  cpd->E_kin_neighbours = 0.f;
  cpd->E_int_neighbours = 0.f;
  cpd->E_pot_neighbours = 0.f;
  cpd->E_rot_neighbours[0] = 0.f;
  cpd->E_rot_neighbours[1] = 0.f;
  cpd->E_rot_neighbours[2] = 0.f;

  /* Do not reset the potential to 0. Keep the value computed at the end of the
  last step. This value is used to determine whether this particle sits at a
  local potential minimum (see sink_is_forming() and
  sink_prepare_part_sink_formation_gas_criteria()). This value is used
  instead of gpart->potential because:
  1) cpd->potential does not break MPI, while gpart->potential does
  2) gpart->potential is not yet computed at the time the sink-formation
  neighbour loop runs. */
  /* cpd->potential = 0.f; */
  cpd->E_mec_bound = 0.f; /* Gravitationally bound particles will have
                             E_mec_bound < 0. This is checked before comparing
                             any other value with this one. So no need to put
                             it to the max of float. */
  cpd->is_overlapping_sink = 0;

#ifdef SWIFT_DEBUG_CHECKS_HYDRO_SINKS_FORMATION_COUNT_CHECKS
  cpd->N_check_formation = 0;
  /* Sentinel: -2 means "sink_init_part ran this step; brute-force should run."
   * The brute-force mapper skips particles whose value is not -2, so only
   * particles that were properly initialised (cell in the drift task graph)
   * are ever checked.  This prevents spurious mismatches for limiter-woken
   * particles whose cell was absent from the task graph. */
  cpd->N_check_formation_exact = -2;
#endif
}

/**
 * @brief Initialisation of sink particle data before sink loops.
 * Note: during initalisation (space_init_sinks)
 *
 * @param sp The #sink particle to act upon.
 */
__attribute__((always_inline)) INLINE static void sink_init_sink(
    struct sink *sp) {

  sp->density.wcount = 0.f;
  sp->density.wcount_dh = 0.f;

  /* Reset to the mass of the sink */
  sp->mass_tot_before_star_spawning = sp->mass;

  /* Init properties based on the local gas */
  sp->to_collect.minimal_h_gas = FLT_MAX;
  sp->to_collect.rho_gas = 0.0;
  sp->to_collect.internal_energy_gas = 0.0;
  sp->to_collect.sound_speed_gas = 0.0;
  sp->to_collect.velocity_gas[0] = 0.0;
  sp->to_collect.velocity_gas[1] = 0.0;
  sp->to_collect.velocity_gas[2] = 0.0;
  sp->to_collect.minimal_sink_t_c = FLT_MAX;
  sp->to_collect.minimal_sink_t_dyn = FLT_MAX;
  sp->to_collect.mass_eligible_swallow = 0.0;
  sp->to_collect.mass_swallowed = sp->mass;
  sp->accretion_rate = 0.f;
  /* Do not reset the SFR! It stores the last timestep the sink was
     star-forming */
  sp->num_ngbs = 0;

#ifdef DEBUG_INTERACTIONS_SINKS
  for (int i = 0; i < MAX_NUM_OF_NEIGHBOURS_SINKS; ++i)
    sp->ids_ngbs_accretion[i] = -1;
  sp->num_ngb_accretion = 0;

  for (int i = 0; i < MAX_NUM_OF_NEIGHBOURS_SINKS; ++i)
    sp->ids_ngbs_merger[i] = -1;
  sp->num_ngb_merger = 0;

  for (int i = 0; i < MAX_NUM_OF_NEIGHBOURS_SINKS; ++i)
    sp->ids_ngbs_formation[i] = -1;
  sp->num_ngb_formation = 0;
#endif

#ifdef SWIFT_SINK_DENSITY_CHECKS
  sp->N_check_density = 0;
  sp->N_check_density_exact = 0;
  sp->rho_check = 0.f;
  sp->rho_check_exact = 0.f;
  sp->n_check = 0.f;
  sp->n_check_exact = 0.f;
  sp->inhibited_check_exact = 0;
#endif
}

/**
 * @brief Predict additional particle fields forward in time when drifting
 *
 * @param sp The #sink.
 * @param dt_drift The drift time-step for positions.
 */
__attribute__((always_inline)) INLINE static void sink_predict_extra(
    struct sink *restrict sp, float dt_drift) {}

/**
 * @brief Sets the values to be predicted in the drifts to their values at a
 * kick time
 *
 * @param sp The #sink particle.
 */
__attribute__((always_inline)) INLINE static void sink_reset_predicted_values(
    struct sink *restrict sp) {}

/**
 * @brief Kick the additional variables
 *
 * @param sp The #sink particle to act upon
 * @param dt The time-step for this kick
 */
__attribute__((always_inline)) INLINE static void sink_kick_extra(
    struct sink *sp, float dt) {}

/**
 * @brief Finishes the calculation of density on sinks
 *
 * @param si The particle to act upon
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void sink_end_density(
    struct sink *si, const struct cosmology *cosmo) {

  const float h = si->h;
  const float h_inv = 1.0f / h;                       /* 1/h */
  const float h_inv_dim = pow_dimension(h_inv);       /* 1/h^d */
  const float h_inv_dim_plus_one = h_inv_dim * h_inv; /* 1/h^(d+1) */

  /* --- Finish the calculation by inserting the missing h factors --- */
  si->to_collect.rho_gas *= h_inv_dim;
  const float rho_inv = 1.f / si->to_collect.rho_gas;

  /* For the following, we also have to undo the mass smoothing
   * (N.B.: bp->velocity_gas is in sink frame, in internal units). */
  si->to_collect.internal_energy_gas *= h_inv_dim * rho_inv;
  si->to_collect.sound_speed_gas *= h_inv_dim * rho_inv;
  si->to_collect.velocity_gas[0] *= h_inv_dim * rho_inv;
  si->to_collect.velocity_gas[1] *= h_inv_dim * rho_inv;
  si->to_collect.velocity_gas[2] *= h_inv_dim * rho_inv;

  /* Finish the calculation by inserting the missing h-factors */
  si->density.wcount *= h_inv_dim;
  si->density.wcount_dh *= h_inv_dim_plus_one;

#ifdef SWIFT_SINK_DENSITY_CHECKS
  si->rho_check *= h_inv_dim;
  si->n_check *= h_inv_dim;
#endif
}

/**
 * @brief Sets all particle fields to sensible values when the #sink has 0
 * ngbs.
 *
 * @param sp The particle to act upon
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void sinks_sink_has_no_neighbours(
    struct sink *restrict sp, const struct cosmology *cosmo) {

  /* warning( */
  /* "Sink particle with ID %lld treated as having no neighbours (h: %g, " */
  /* "numb_ngbs: %i).", */
  /* sp->id, sp->h, sp->num_ngbs); */

  /* Some smoothing length multiples. */
  const float h = sp->h;
  const float h_inv = 1.0f / h;                 /* 1/h */
  const float h_inv_dim = pow_dimension(h_inv); /* 1/h^d */

  /* Reset problematic values */
  sp->to_collect.internal_energy_gas = -FLT_MAX;
  sp->to_collect.velocity_gas[0] = sp->v[0];
  sp->to_collect.velocity_gas[1] = sp->v[1];
  sp->to_collect.velocity_gas[2] = sp->v[2];
  sp->to_collect.minimal_h_gas = h;
  sp->density.wcount = kernel_root * h_inv_dim;
  sp->density.wcount_dh = 0.f;
}

/**
 * @brief Compute the accretion rate of the sink and any quantities
 * required swallowing based on an accretion rate
 *
 * @param si The sink particle.
 * @param props The properties of the sink scheme.
 * @param constants The physical constants (in internal units).
 * @param cosmo The cosmological model.
 * @param cooling Properties of the cooling model.
 * @param floor_props Properties of the entropy floor.
 * @param time Time since the start of the simulation (non-cosmo mode).
 * @param with_cosmology Are we running with cosmology?
 * @param dt The time-step size (in physical internal units).
 * @param ti_begin Integer time value at the beginning of timestep
 */
__attribute__((always_inline)) INLINE static void sink_prepare_swallow(
    struct sink *restrict si, const struct sink_props *props,
    const struct phys_const *constants, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling,
    const struct entropy_floor_properties *floor_props, const double time,
    const int with_cosmology, const double dt, const integertime_t ti_begin) {}

/**
 * @brief Calculate if the gas has the potential of becoming
 * a sink.
 *
 * Return 0 if no sink formation should occur.
 * Note: called in runner_do_sink_formation
 *
 * @param p the gas particles.
 * @param xp the additional properties of the gas particles.
 * @param sink_props the sink properties to use.
 * @param phys_const the physical constants in internal units.
 * @param cosmo the cosmological parameters and properties.
 * @param hydro_props The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cooling The cooling data struct.
 * @param entropy_floor The entropy_floor properties.
 *
 */
INLINE static int sink_is_forming(
    const struct part *restrict p, const struct xpart *restrict xp,
    const struct sink_props *sink_props, const struct phys_const *phys_const,
    const struct cosmology *cosmo,
    const struct hydro_props *restrict hydro_props,
    const struct unit_system *restrict us,
    const struct cooling_function_data *restrict cooling,
    const struct entropy_floor_properties *restrict entropy_floor) {

  /* The particle is not elligible */
  if (!p->sink_data.can_form_sink || p->sink_data.N_neighbours < 1) return 0;

  /* TODO: Update doc */
  /* If you are tagged as ionized, you cannot be star-forming */
  if (feedback_is_part_tagged_as_ionized(p, xp)) {
    return 0;
  }

  const struct sink_part_data *sink_data = &p->sink_data;

  const float temperature_threshold = sink_props->temperature_threshold;
  const float temperature = cooling_get_temperature(phys_const, hydro_props, us,
                                                    cosmo, cooling, p, xp);

  const float density_threshold = sink_props->density_threshold;
  const float maximal_density_threshold = sink_props->maximal_density_threshold;
  const float density = hydro_get_physical_density(p, cosmo);

  const float div_v = sink_get_physical_div_v_from_part(p, cosmo);

  const float h = p->h;
  const float sink_cut_off_radius = sink_props->cut_off_radius;
  const float M_tot = sink_data->M_tot;
  const float max_potential = sink_data->max_potential;

  const float E_int = sink_data->E_int_neighbours;
  const float E_grav_max = 0.5 * M_tot * max_potential * cosmo->a_inv;
  const float E_grav = sink_data->E_pot_neighbours - E_grav_max;
  const float E_rot = sink_compute_neighbour_rotation_energy_magnitude(p);
  const float E_kin = sink_data->E_kin_neighbours;
  const float E_tot = E_kin + E_int + E_grav;

  /* If density > maximal_density_threshold, and we do not overlap with other
     sinks, form a sink. */
  if (density > maximal_density_threshold &&
      (sink_props->sink_formation_overlapping_sink_criterion &&
       !sink_data->is_overlapping_sink)) {
    message("Gas particle %lld can form a sink !", p->id);
    return 1;
  }
  /* Otherwise, proceed with the regular sink formation criteria */

  /* Density criterion */
  if (density < density_threshold) {
    return 0;
  }
  /* Here we have density >= density_threshold */

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
  const float pot = p->sink_data.potential;
  const int N_neighbours = p->sink_data.N_neighbours;
  message(
      "[%lld] rho_thr1 = %e, rho_thr2 = %e, T_thr = %e, r_acc = %e | "
      " rho = %e, T = %e, div_v = %e, h = %e, potential = %e, max_pot = %e,"
      " N_neighbours = %i, M_tot = %e | E_int = %e, E_grav = %e, "
      "E_grav_unormalized = %e, "
      "E_grav_max = %e, E_rot = %e, E_kin =%e, E_tot = %e | E_int < "
      "0.5*|E_grav| = %i, "
      "E_int + E_rot < |E_grav| = %i, E_tot < 0 = %i",
      p->id, density_threshold, maximal_density_threshold,
      temperature_threshold, sink_cut_off_radius, density, temperature, div_v,
      h, pot, max_potential, N_neighbours, M_tot, E_int, E_grav,
      sink_data->E_pot_neighbours, E_grav_max, E_rot, E_kin, E_tot,
      (E_int < 0.5 * fabs(E_grav)), (E_int + E_rot < fabs(E_grav)),
      (E_tot < 0.0));
#endif

  /* Temperature criterion */
  if (temperature > temperature_threshold) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Temperature criterion failed!", p->id);
#endif
    return 0;
  }

  /* Contracting gas criterion */
  if ((sink_props->sink_formation_contracting_gas_criterion) && (div_v > 0)) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Divergence criterion failed!", p->id);
#endif
    return 0;
  }

  /* Smoothing length criterion. Only meaningful when the accretion radius is
     fixed: it checks whether the local resolution (kernel_gamma * h) is
     coarse relative to the externally-imposed target cut_off_radius. In the
     adaptive case the accretion radius *is* kernel_gamma * h by definition,
     so the comparison would be a tautology; skip the criterion instead. */
  if (sink_props->use_fixed_r_cut &&
      (sink_props->sink_formation_smoothing_length_criterion) &&
      (kernel_gamma * h >= sink_cut_off_radius)) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Size criterion failed!", p->id);
#endif
    return 0;
  }

  /* Jeans instability criterion */
  if ((sink_props->sink_formation_jeans_instability_criterion) &&
      (E_int >= 0.5f * fabs(E_grav))) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Jeans instability criterion 1 failed!", p->id);
#endif
    return 0;
  }

  if ((sink_props->sink_formation_jeans_instability_criterion) &&
      (E_int + E_rot >= fabs(E_grav))) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Jeans instability criterion 2 failed!", p->id);
#endif
    return 0;
  }

  /* Bound state criterion */
  if ((sink_props->sink_formation_bound_state_criterion) && (E_tot >= 0)) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Bound state criterion failed!", p->id);
#endif
    return 0;
  }

  /* Potential minimum criterion: only allow this particle to form a sink if
     its own potential is the lowest among its gas neighbours within r_acc
     (accumulated in sink_prepare_part_sink_formation_gas_criteria()). */
  if (sink_data->potential > sink_data->min_neighbour_potential) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Potential minimum criterion failed!", p->id);
#endif
    return 0;
  }

  /* Overlapping existing sinks criterion */
  if (sink_props->sink_formation_overlapping_sink_criterion &&
      sink_data->is_overlapping_sink) {
#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    message("[%lld] Overlapping sink criterion failed!", p->id);
#endif
    return 0;
  }

  /* message("Gas particle %lld can form a sink !", p->id); */
  return 1;
}

/**
 * @brief Decides whether a particle should be converted into a
 * sink or not.
 *
 * No SF should occur, so return 0.
 * Note: called in runner_do_sink_formation
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param sink_props The properties of the sink model.
 * @param e The #engine (for random numbers).
 * @param dt_sink The time-step of this particle
 * @return 1 if a conversion should be done, 0 otherwise.
 */
INLINE static int sink_should_convert_to_sink(
    const struct part *p, const struct xpart *xp,
    const struct sink_props *sink_props, const struct engine *e,
    const double dt_sink) {

  /* We do not use a stockastic approach.
   * Once elligible (sink_is_forming), the gas particle form a sink */

  return 1;
}

/**
 * @brief Copies the properties of the gas particle over to the
 * sink particle.
 *
 * @param p The gas particles.
 * @param xp The additional properties of the gas particles.
 * @param sink the new created #sink particle.
 * @param e The #engine.
 * @param sink_props The sink properties to use.
 * @param cosmo the cosmological parameters and properties.
 * @param with_cosmology if we run with cosmology.
 * @param phys_const The physical constants in internal units.
 * @param hydro_props The hydro properties to use.
 * @param us The internal unit system.
 * @param cooling The cooling function to use.
 */
INLINE static void sink_copy_properties(
    const struct part *p, const struct xpart *xp, struct sink *sink,
    const struct engine *e, const struct sink_props *sink_props,
    const struct cosmology *cosmo, const int with_cosmology,
    const struct phys_const *phys_const,
    const struct hydro_props *restrict hydro_props,
    const struct unit_system *restrict us,
    const struct cooling_function_data *restrict cooling) {

  /* First initialisation */
  sink_init_sink(sink);

  /* Set a smoothing length */
  if (sink_props->use_fixed_r_cut) {
    sink->h = sink_props->cut_off_radius / kernel_gamma;
  } else {
    sink->h = p->h;
  }

  /* Flag it as not swallowed */
  sink_mark_sink_as_not_swallowed(&sink->merger_data);

  /* Additional initialisation */
  sink->number_of_gas_swallows = 0;
  sink->number_of_direct_gas_swallows = 0;
  sink->number_of_sink_swallows = 0;
  sink->number_of_direct_sink_swallows = 0;
  sink->swallowed_angular_momentum[0] = 0.f;
  sink->swallowed_angular_momentum[1] = 0.f;
  sink->swallowed_angular_momentum[2] = 0.f;
  sink->n_stars = 0;
  sink->has_IMF_changed_from_popIII_to_popII = 0;

  /* The sink has just been converted. Hence it is not star-forming */
  sink->SFR = 0.0;

  /* setup the target mass for sink star formation */
  sink_update_target_mass(sink, sink_props, e, 0);

  /* Copy the chemistry properties */
  chemistry_copy_sink_properties(p, xp, sink);

  feedback_first_init_sink(sink);
  feedback_book_removed_gas_to_sink(p, sink);

  /* Note, we do not need to update sp->mass_tot_before_star_spawning because
     it is performed within the 'sink_init_sink()' function. */

  /* Set the birth properties of the sink */
  const float birth_density = hydro_get_physical_density(p, cosmo);
  const float birth_temperature = cooling_get_temperature(
      phys_const, hydro_props, us, cosmo, cooling, p, xp);

  sink_set_sink_birth_density(sink, birth_density);
  sink_set_sink_birth_temperature(sink, birth_temperature);
  sink_set_sink_birth_time_or_scale_factor(sink, e->time, cosmo->a,
                                           with_cosmology);
}

/**
 * @brief Update the properties of a sink particles by swallowing
 * a gas particle.
 *
 * @param sp The #sink to update.
 * @param p The #part that is swallowed.
 * @param xp The #xpart that is swallowed.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void sink_swallow_part(
    struct sink *sp, const struct part *p, const struct xpart *xp,
    const struct cosmology *cosmo) {

  /* Get the current dynamical masses */
  const float gas_mass = hydro_get_mass(p);
  const float sink_mass = sp->mass;

  /* store the mass of the sink part i */
  const float msp_old = sp->mass;

  /* Increase the dynamical mass of the sink. */
  sp->mass += gas_mass;
  sp->gpart->mass += gas_mass;

  /* Comoving and physical distance between the particles. We set our frame of
     reference on the sink particle. */
  const float dx[3] = {p->x[0] - sp->x[0], p->x[1] - sp->x[1],
                       p->x[2] - sp->x[2]};
  const float dx_physical[3] = {dx[0] * cosmo->a, dx[1] * cosmo->a,
                                dx[2] * cosmo->a};

  /* Relative velocity between the sink and the part */
  const float dv[3] = {p->v[0] - sp->v[0], p->v[1] - sp->v[1],
                       p->v[2] - sp->v[2]};

  const float a = cosmo->a;
  const float H = cosmo->H;
  const float a2H = a * a * H;

  /* Calculate the velocity with the Hubble flow */
  const float v_plus_H_flow[3] = {a2H * dx[0] + dv[0], a2H * dx[1] + dv[1],
                                  a2H * dx[2] + dv[2]};

  /* Compute the physical relative velocity between the particles */
  const float dv_physical[3] = {v_plus_H_flow[0] * cosmo->a_inv,
                                v_plus_H_flow[1] * cosmo->a_inv,
                                v_plus_H_flow[2] * cosmo->a_inv};

  /* Collect the swallowed angular momentum */
  sp->swallowed_angular_momentum[0] +=
      gas_mass *
      (dx_physical[1] * dv_physical[2] - dx_physical[2] * dv_physical[1]);
  sp->swallowed_angular_momentum[1] +=
      gas_mass *
      (dx_physical[2] * dv_physical[0] - dx_physical[0] * dv_physical[2]);
  sp->swallowed_angular_momentum[2] +=
      gas_mass *
      (dx_physical[0] * dv_physical[1] - dx_physical[1] * dv_physical[0]);

  /* Update the sink momentum */
  const float sink_mom[3] = {sink_mass * sp->v[0] + gas_mass * p->v[0],
                             sink_mass * sp->v[1] + gas_mass * p->v[1],
                             sink_mass * sp->v[2] + gas_mass * p->v[2]};

  sp->v[0] = sink_mom[0] / sp->mass;
  sp->v[1] = sink_mom[1] / sp->mass;
  sp->v[2] = sink_mom[2] / sp->mass;
  sp->gpart->v_full[0] = sp->v[0];
  sp->gpart->v_full[1] = sp->v[1];
  sp->gpart->v_full[2] = sp->v[2];

  /* Update the sink metal masses fraction */
  chemistry_add_part_to_sink(sp, p, msp_old);
  feedback_book_removed_gas_to_sink(p, sp);

  /* This sink swallowed a gas particle */
  sp->number_of_gas_swallows++;
  sp->number_of_direct_gas_swallows++;

  /* Update the total mass before star spawning */
  sp->mass_tot_before_star_spawning = sp->mass;

#ifdef SWIFT_DEBUG_CHECKS
  /* const float dr = sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]); */
  /* message( */
  /*     "sink %lld swallow gas particle %lld. " */
  /*     "(Mass = %e, " */
  /*     "Delta_v = [%f, %f, %f] U_V, " */
  /*     "Delta_x = [%f, %f, %f] U_L, " */
  /*     "Delta_v_rad = %f)", */
  /*     sp->id, p->id, sp->mass, -dv[0], -dv[1], -dv[2], -dx[0], -dx[1],
   * -dx[2], */
  /*     (dv[0] * dx[0] + dv[1] * dx[1] + dv[2] * dx[2]) / dr); */
#endif
}

/**
 * @brief Update the properties of a sink particles by swallowing
 * a sink particle.
 *
 * @param spi The #sink to update.
 * @param spj The #sink that is swallowed.
 * @param cosmo The current cosmological model.
 */
__attribute__((always_inline)) INLINE static void sink_swallow_sink(
    struct sink *spi, const struct sink *spj, const struct cosmology *cosmo) {

  /* Get the current dynamical masses */
  const float spi_dyn_mass = spi->mass;
  const float spj_dyn_mass = spj->mass;

  /* store the mass of the sink part i */
  const float mi_old = spi->mass;

  /* Increase the masses of the sink. */
  spi->mass += spj->mass;
  spi->gpart->mass += spj->mass;

  /* Collect the swallowed angular momentum */
  spi->swallowed_angular_momentum[0] += spj->swallowed_angular_momentum[0];
  spi->swallowed_angular_momentum[1] += spj->swallowed_angular_momentum[1];
  spi->swallowed_angular_momentum[2] += spj->swallowed_angular_momentum[2];

  /* Update the sink momentum */
  const float sink_mom[3] = {
      spi_dyn_mass * spi->v[0] + spj_dyn_mass * spj->v[0],
      spi_dyn_mass * spi->v[1] + spj_dyn_mass * spj->v[1],
      spi_dyn_mass * spi->v[2] + spj_dyn_mass * spj->v[2]};

  spi->v[0] = sink_mom[0] / spi->mass;
  spi->v[1] = sink_mom[1] / spi->mass;
  spi->v[2] = sink_mom[2] / spi->mass;
  spi->gpart->v_full[0] = spi->v[0];
  spi->gpart->v_full[1] = spi->v[1];
  spi->gpart->v_full[2] = spi->v[2];

  /* Update the sink metal masses fraction */
  chemistry_add_sink_to_sink(spi, spj, mi_old);

  feedback_book_sink_merger(spi, spj);

  /* This sink swallowed a sink particle */
  spi->number_of_sink_swallows++;
  spi->number_of_direct_sink_swallows++;

  /* Add all other swallowed particles swallowed by the swallowed sink */
  spi->number_of_sink_swallows += spj->number_of_sink_swallows;
  spi->number_of_gas_swallows += spj->number_of_gas_swallows;

  /* Add the stars spawned by the swallowed sink */
  spi->n_stars += spj->n_stars;

  /* Update masses */
  spi->mass_tot_before_star_spawning = spi->mass;
  spi->to_collect.mass_eligible_swallow +=
      spj->to_collect.mass_eligible_swallow;
  spi->to_collect.mass_swallowed += spj->to_collect.mass_swallowed;

#ifdef SWIFT_DEBUG_CHECKS
  message("sink %lld swallows sink particle %lld. New mass: %e.", spi->id,
          spj->id, spi->mass);
#endif
}

/**
 * @brief Should the sink spawn a star particle?
 *
 * @param sink the sink particle.
 * @param e The #engine
 * @param sink_props The sink properties to use.
 * @param cosmo The cosmological parameters and properties.
 * @param with_cosmology If we run with cosmology.
 * @param phys_const The physical constants in internal units.
 * @param us The internal unit system.
 */
INLINE static int sink_spawn_star(struct sink *sink, const struct engine *e,
                                  const struct sink_props *sink_props,
                                  const struct cosmology *cosmo,
                                  const int with_cosmology,
                                  const struct phys_const *phys_const,
                                  const struct unit_system *restrict us) {

  /* Exit if we have disabled SF */
  if (sink_props->disable_star_formation) {
    return 0;
  }

  /* Convenient variables in internal units */
  const float target_mass =
      sink->target_mass_Msun * phys_const->const_solar_mass;
  const float minimal_mass =
      sink_props->sink_minimal_mass_Msun * phys_const->const_solar_mass;

  /* To spawn a star, the sink must:
     1) m_sink > target_mass,
     2) and m_sink - target_mass >= minimal_sink_mass mass.
     The second condition is relevant for low resolution simulations, where a
     new born sink can already spawn stars. After spawning the stars, the sink
     has a mass << gas mass and can get kicked away by gravitational
     interactions. Also, if the sink's mass << gas' mass, the gas is never bound
     to the sink and is thus never accreted. */
  if (sink->mass > target_mass && (sink->mass - target_mass >= minimal_mass))
    return 1;
  else
    return 0;
}

/**
 * @brief Give the #spart a new position.
 *
 * In GEAR: Positions are set by randomly sampling coordinates in an homogeneous
 * sphere centered on the #sink with radius the sink's r_cut.
 *
 * @param e The #engine.
 * @param si The #sink generating a star.
 * @param sp The #spart generated.
 * @param (return) displacement The 3D displacement vector of the star with
 * respect to the sink position.
 */
INLINE static void sink_star_formation_give_new_position(
    const struct engine *e, struct sink *si, struct spart *sp,
    float displacement[3]) {
#ifdef SWIFT_DEBUG_CHECKS
  if (si->x[0] != sp->x[0] || si->x[1] != sp->x[1] || si->x[2] != sp->x[2]) {
    error(
        "Moving particles that are not at the same location."
        " (%g, %g, %g) - (%g, %g, %g)",
        si->x[0], si->x[1], si->x[2], sp->x[0], sp->x[1], sp->x[2]);
  }
#endif

  /* Put the star randomly within the sink's smoothing length */
  const float max_displacement = 1.0;
  const float rmax = si->h * max_displacement;
  const double r = rmax * random_unit_interval(sp->id, e->ti_current,
                                               (enum random_number_type)4);
  const double phi =
      2 * M_PI *
      random_unit_interval(sp->id, e->ti_current, (enum random_number_type)3);
  const double cos_theta =
      1.0 - 2.0 * random_unit_interval(sp->id, e->ti_current,
                                       (enum random_number_type)5);
  const double sin_theta = sqrt(1.0 - cos_theta * cos_theta);

  displacement[0] = r * sin_theta * cos(phi);
  displacement[1] = r * sin_theta * sin(phi);
  displacement[2] = r * cos_theta;

  /* Assign this new position to the star and its gpart */
  sp->x[0] += displacement[0];
  sp->x[1] += displacement[1];
  sp->x[2] += displacement[2];
  sp->gpart->x[0] = sp->x[0];
  sp->gpart->x[1] = sp->x[1];
  sp->gpart->x[2] = sp->x[2];
}

/**
 * @brief Give a velocity to the #spart.
 *
 * In GEAR: Currently, a gaussian centered on 0 is used. The standard deviation
 * is computed based on the local gravitational dynamics of the system.
 *
 * @param e The #engine.
 * @param si The #sink generating a star.
 * @param sp The new #spart.
 * @param sink_props The sink properties to use.
 */
INLINE static void sink_star_formation_give_new_velocity(
    const struct engine *e, struct sink *si, struct spart *sp,
    const struct sink_props *sink_props) {

#ifdef HAVE_LIBGSL
  /* Those intermediate variables are the values that will be given to the star
     and subtracted from the sink. */
  double v_given[3] = {0.0, 0.0, 0.0};
  const double G_newton = e->physical_constants->const_newton_G;
  const float rmax = si->h * kernel_gamma;
  const double sigma_2 = G_newton * si->mass_tot_before_star_spawning / rmax;
  const double sigma = sink_props->star_spawning_sigma_factor * sqrt(sigma_2);

  for (int i = 0; i < 3; ++i) {

    /* Draw a random value in unform interval (0, 1] */
    const double random_number = random_unit_interval_part_ID_and_index(
        sp->id, i, e->ti_current, (enum random_number_type)1);

    /* Sample a gaussian with mu=0 and sigma=sigma */
    double v_i_random = gsl_cdf_gaussian_Pinv(random_number, sigma);
    v_given[i] = v_i_random;
  }

  /* Update the star velocity. Do not forget to update the gpart velocity */
  sp->v[0] = si->v[0] + v_given[0];
  sp->v[1] = si->v[1] + v_given[1];
  sp->v[2] = si->v[2] + v_given[2];
  sp->gpart->v_full[0] = sp->v[0];
  sp->gpart->v_full[1] = sp->v[1];
  sp->gpart->v_full[2] = sp->v[2];
  /* message( */
  /*     "New star velocity: v = (%lf %lf %lf). Sink velocity: v = (%lf %lf
   * %lf). " */
  /*     "Sigma = %lf", */
  /*     sp->v[0], sp->v[1], sp->v[2], si->v[0], si->v[1], si->v[2], sigma); */
#else
  error("Code not compiled with GSL. Can't compute Star new velocity.");
#endif
}

/**
 * @brief Compute the mean molecular weight of the gas around a #sink, to get
 * the birth temperature of a star.
 *
 * A sink without gas neighbours keeps rho_gas = 0 and an energy of -FLT_MAX.
 * It has no state to equilibrate, so the neutral weight is returned.
 *
 * The shielding length is the physical cut-off radius: a sink stands for an
 * unresolved clump of that size.
 *
 * @param sink The #sink particle.
 * @param sink_props The sink properties to use.
 * @param cosmo The cosmological model.
 * @param phys_const The physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cooling The cooling function data.
 */
__attribute__((always_inline)) INLINE static double
sink_get_birth_mean_molecular_weight(
    const struct sink *sink, const struct sink_props *sink_props,
    const struct cosmology *cosmo, const struct phys_const *phys_const,
    const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling) {

  const float internal_energy_gas = sink->to_collect.internal_energy_gas;
  const double rho_gas_physical = sink->to_collect.rho_gas * cosmo->a3_inv;

  if (!(rho_gas_physical > 0.) || !(internal_energy_gas >= 0.f))
    return hydro_props->mu_neutral;

  const double cut_off_radius = sink_props->use_fixed_r_cut
                                    ? sink_props->cut_off_radius
                                    : kernel_gamma * sink->h;

  return cooling_get_equilibrium_mean_molecular_weight(
      internal_energy_gas, rho_gas_physical,
      chemistry_get_sink_total_metal_mass_fraction(sink),
      cut_off_radius * cosmo->a, phys_const, hydro_props, cooling);
}

/**
 * @brief Copy the properties of the sink particle towards the new star. Also,
 * give the stars some properties such as position and velocity.
 *
 * This function also needs to update the sink particle.
 *
 * @param sink The #sink particle.
 * @param sp The star particle.
 * @param e The #engine
 * @param sink_props The sink properties to use.
 * @param hydro_properties The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param cosmo The cosmological parameters and properties.
 * @param with_cosmology If we run with cosmology.
 * @param phys_const The physical constants in internal units.
 * @param us The internal unit system.
 * @param (return) displacement The 3D displacement vector of the star with
 * respect to the sink position.
 */
INLINE static void sink_copy_properties_to_star(
    struct sink *sink, struct spart *sp, const struct engine *e,
    const struct sink_props *sink_props, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, const struct cosmology *cosmo,
    const int with_cosmology, const struct phys_const *phys_const,
    const struct unit_system *restrict us, float displacement[3]) {

  /* Give the stars a new position */
  sink_star_formation_give_new_position(e, sink, sp, displacement);

  /* Set the mass (do not forget the star's gpart friend!) */
  sp->mass = sink->target_mass_Msun * phys_const->const_solar_mass;
  sp->gpart->mass = sp->mass;

  /* Give a new velocity to the stars */
  sink_star_formation_give_new_velocity(e, sink, sp, sink_props);

  /* Sph smoothing length */
  sp->h = sink->h;
  sp->h_hii = 0.0;
  sp->h_hii_request = 0.f;

  /* Feedback related initialisation */
  /* ------------------------------- */

  /* Initialize the feedback */
  feedback_init_after_star_formation(sp, e->feedback_props, sink->target_type);

  /* Star formation related initalisation */
  /* ------------------------------------ */

  /* Note: The sink module need to be compiled with GEAR SF as we store data
     in the SF struct. However, we do not need to run with --star-formation */

  /* We use the equilibrium assumption to compute T. We only need an
     approximation. */
  const double m_p = phys_const->const_proton_mass;
  const double k_b = phys_const->const_boltzmann_k;
  const float internal_energy_gas = sink->to_collect.internal_energy_gas;
  const double mu = sink_get_birth_mean_molecular_weight(
      sink, sink_props, cosmo, phys_const, hydro_props, cooling);
  const float T_gas = cooling_temperature_from_internal_energy(
      internal_energy_gas, mu, k_b, m_p);

  /* Birth properties. */
  star_formation_set_spart_birth_density(sp, sink->to_collect.rho_gas);
  star_formation_set_spart_birth_temperature(sp, T_gas);
  star_formation_set_spart_birth_mass(sp, sp->mass);
  star_formation_set_spart_birth_time_or_scale_factor(sp, e->time, cosmo->a,
                                                      with_cosmology);
  star_formation_set_spart_progenitor_id(sp, sink->id);

  /* Copy the chemistry properties */
  /* ----------------------------- */

  chemistry_copy_sink_properties_to_star(sink, sp);
}

/**
 * @brief Update the #sink particle properties before spawning a star.
 *
 * In GEAR, we check if the sink had an IMF change from pop III to pop II
 * during the last gas/sink accretion loops. If so, we draw a new target mass
 * with the correct IMF so that stars have the right metallicities.
 *
 * @param sink The #sink particle.
 * @param e The #engine
 * @param sink_props The sink properties to use.
 * @param phys_const The physical constants in internal units.
 */
INLINE static void sink_update_sink_properties_before_star_formation(
    struct sink *sink, const struct engine *e,
    const struct sink_props *sink_props, const struct phys_const *phys_const) {

  /* Has the sink accumulated enough metallicity so that the target mass
     should be updated before spawning stars?
     Between the last update of the target_mass_Msun, the sink may have accreted
     gas with metallicities that that are higher than those of population III
     stars. However, the target mass was set with the pop
     III IMF. */

  const struct feedback_props *feedback_props = e->feedback_props;

  /* Pick the correct table. (if only one table, threshold is < 0) */
  const float metal =
      chemistry_get_sink_total_iron_mass_fraction_for_feedback(sink);
  const float threshold = feedback_props->metallicity_max_first_stars;

  /* If metal < threshold, then the sink generate first star particles. */
  const int is_first_star = metal < threshold;

  /* If the sink has not changed its IMF yet
     (has_IMF_changed_from_popIII_to_popII = 0)
     but is eligible to (sink metal > threshold), get a target_mass_Msun of the
     pop II stars. */
  if (!(sink->has_IMF_changed_from_popIII_to_popII) && !is_first_star) {
    sink_update_target_mass(sink, sink_props, e, 0);

    /* Flag the sink to have made the transition of IMF. This ensures that next
    time we do not update the target_mass_Msun because metal > threshold
    (otherwise we would update it without needing to) */
    sink->has_IMF_changed_from_popIII_to_popII = 1;
    /* message("IMF transition : Sink %lld will now spawn Pop II stars.", */
    /*         sink->id); */
  }
}

/**
 * @brief Update the #sink particle properties right after spawning a star.
 *
 * In GEAR: Important properties that are updated are the sink mass and the
 * sink->target_mass_Msun to draw the next star mass.
 *
 * @param sink The #sink particle that spawed stars.
 * @param sp The #spart particle spawned.
 * @param e The #engine
 * @param sink_props the sink properties to use.
 * @param phys_const the physical constants in internal units.
 * @param star_counter The star loop counter.
 */
INLINE static void sink_update_sink_properties_during_star_formation(
    struct sink *sink, const struct spart *sp, const struct engine *e,
    const struct sink_props *sink_props, const struct phys_const *phys_const,
    int star_counter) {

  /* count the number of stars spawned by this particle */
  sink->n_stars++;

  /* Update the mass */
  sink->mass =
      sink->mass - sink->target_mass_Msun * phys_const->const_solar_mass;

  /* Bug fix: Do not forget to update the sink gpart's mass. */
  sink->gpart->mass = sink->mass;

  /* This message must be put carefully after giving the star its mass,
     updated the sink mass and before changing the target_type */
  message(
      "%010lld spawn a star (%010lld) with mass %8.2f Msol type=%d  "
      "star_counter=%03d. Sink remaining mass: %e Msol.",
      sink->id, sp->id, sp->mass / phys_const->const_solar_mass,
      sink->target_type, star_counter,
      sink->mass / phys_const->const_solar_mass);

  /* Sample the IMF to the get next target mass */
  sink_update_target_mass(sink, sink_props, e, star_counter);
}

/**
 * @brief Update the #sink particle properties after star formation.
 *
 * In GEAR, we compute the sink SFR after we finished creating stars.
 *
 * @param sink The #sink particle.
 * @param with_cosmology if we run with cosmology.
 * @param cosmo The cosmological parameters and properties.
 * @param sink_props The sink properties to use.
 * @param phys_const The physical constants in internal units.
 * @param ti_current Current integer time value (for random numbers).
 * @param time current physical time in the simulation.
 * @param time_base The time base.
 */
INLINE static void sink_update_sink_properties_after_star_formation(
    struct sink *sink, const int with_cosmology, const struct cosmology *cosmo,
    const struct sink_props *sink_props, const struct phys_const *phys_const,
    const integertime_t ti_current, const double time, const double time_base) {

  /* At this stage in the code (See runner_others.c:
     runner_do_star_formation_sink), sink->mass is what remains after spawning
     stars. */
  const float mass_stars = sink->mass_tot_before_star_spawning - sink->mass;

  if (mass_stars > 0.0) {
    /* Compute the instantaneous star formation rate */
    double delta_t = 0.0;
    if (with_cosmology) {
      const integertime_t ti_step = get_integer_timestep(sink->time_bin);
      const integertime_t ti_begin =
          get_integer_time_begin(ti_current - 1, sink->time_bin);
      delta_t = cosmology_get_delta_time(cosmo, ti_begin, ti_begin + ti_step);
    } else {
      delta_t = get_timestep(sink->time_bin, time_base);
    }

    sink->SFR = (delta_t == 0.0) ? 0.0 : mass_stars / delta_t;

    /* Check if it is the first time steps after star formation. */
  } else if (sink->SFR > 0.0) {
    /* Record the current time as an indicator of when this particle was last
       star-forming. */
    if (with_cosmology) {
      sink->SFR = -cosmo->a;
    } else {
      sink->SFR = -time;
    }
  }
}
/**
 * @brief Store the gravitational potential of a particle by copying it from
 * its #gpart friend.
 *
 * @param p_data The sink data of a gas particle.
 * @param gp The part's #gpart.
 */
__attribute__((always_inline)) INLINE static void sink_store_potential_in_part(
    struct sink_part_data *p_data, const struct gpart *gp) {
  p_data->potential = gp->potential;
}

/**
 * @brief Fold the candidate particle's own mass, internal energy, and
 * self-potential into its sink-formation totals.
 *
 * sink_prepare_part_sink_formation_gas_criteria() only runs on genuine
 * neighbour pairs found by the fixed-aperture gas-gas neighbour loop, so
 * pi's own contribution to M_tot, E_int_neighbours and E_pot_neighbours is
 * otherwise missing. E_kin_neighbours and E_rot_neighbours[] need no self
 * term (pi has zero velocity/rotation relative to itself), and
 * max_potential is already seeded with pi's own potential in
 * sink_init_part(). min_neighbour_potential must NOT include self (it is a
 * neighbours-only reduction, checked explicitly in sink_is_forming()), so
 * this function deliberately does not touch it. This function must be
 * called exactly once per active candidate particle, before
 * sink_is_forming() is evaluated.
 *
 * @param with_self_gravity Whether self-gravity is enabled.
 * @param pi The #part for which we compute the quantities.
 * @param cosmo The cosmological parameters and properties.
 */
INLINE static void sink_prepare_part_sink_formation(
    const int with_self_gravity, struct part *restrict pi,
    const struct cosmology *cosmo) {

  /* If for some reason the particle has been flagged to not form sink,
     do not continue and save some computationnal ressources. */
  if (!pi->sink_data.can_form_sink) {
    return;
  }

  const float mi = hydro_get_mass(pi);
  const float u_inter_i = hydro_get_drifted_physical_internal_energy(pi, cosmo);

  pi->sink_data.M_tot += mi;
  pi->sink_data.E_int_neighbours += mi * u_inter_i;

  if (with_self_gravity) {
    pi->sink_data.E_pot_neighbours +=
        0.5 * mi * pi->sink_data.potential * cosmo->a_inv;
  }
}

/**
 * @brief Compute all quantities required for the formation of a sink such as
 * kinetic energy, potential energy, etc. This function works on the
 * neighbouring gas particles j.
 *
 * The caller is solely responsible for only invoking this function on pairs
 * already known to be within the applicable accretion radius (the fixed
 * aperture loop filters by r_cut before calling; the adaptive-h density loop
 * filters by kernel_gamma*max(hi,hj) before calling) -- this function does
 * not re-check the distance itself.
 *
 * @param with_self_gravity Whether self-gravity is enabled.
 * @param pi The #part for which we compute the quantities.
 * @param pj A neighbouring #part of #pi.
 * @param dx Comoving vector separating both particles (pi - pj), already
 * wrapped for periodicity by the caller.
 * @param cosmo The cosmological parameters and properties.
 */
INLINE static void sink_prepare_part_sink_formation_gas_criteria(
    const int with_self_gravity, struct part *restrict pi,
    const struct part *restrict pj, const float dx[3],
    const struct cosmology *cosmo) {

  const float a = cosmo->a;
  const float H = cosmo->H;
  const float a2H = a * a * H;

  /* If for some reason the particle has been flagged to not form sink,
     do not continue and save some computationnal ressources. */
  if (!pi->sink_data.can_form_sink) {
    return;
  }

  /* No need to check if the particle has been flagged to form a sink or
     not. This is done in runner_prepare_part_sink_formation(). */

  /* dx is comoving and already periodicity-wrapped by the caller (see
     runner_doiact_functions_hydro_aperture.h); convert to physical here
     instead of recomputing from raw particle positions. */
  const float dx_physical[3] = {dx[0] * a, dx[1] * a, dx[2] * a};

  const float mj = hydro_get_mass(pj);
  const float u_inter_j = hydro_get_drifted_physical_internal_energy(pj, cosmo);

  /* Compute the relative comoving velocity between pi and pj, matching the
     dx = pi - pj convention. */
  const float dv[3] = {pi->v[0] - pj->v[0], pi->v[1] - pj->v[1],
                       pi->v[2] - pj->v[2]};

  /* Calculate the velocity with the Hubble flow */
  const float v_plus_H_flow[3] = {a2H * dx[0] + dv[0], a2H * dx[1] + dv[1],
                                  a2H * dx[2] + dv[2]};

  /* Compute the physical relative velocity between the particles */
  const float dv_physical[3] = {v_plus_H_flow[0] * cosmo->a_inv,
                                v_plus_H_flow[1] * cosmo->a_inv,
                                v_plus_H_flow[2] * cosmo->a_inv};

  const float dv_physical_squared = dv_physical[0] * dv_physical[0] +
                                    dv_physical[1] * dv_physical[1] +
                                    dv_physical[2] * dv_physical[2];

  /* Compute specific physical angular momentum between pk and pi */
  const float specific_angular_momentum[3] = {
      dx_physical[1] * dv_physical[2] - dx_physical[2] * dv_physical[1],
      dx_physical[2] * dv_physical[0] - dx_physical[0] * dv_physical[2],
      dx_physical[0] * dv_physical[1] - dx_physical[1] * dv_physical[0]};

  /* Accumulate number of neighbours and mass */
  pi->sink_data.M_tot += mj;
  pi->sink_data.N_neighbours += 1;

  /* Updates the energies */
  pi->sink_data.E_kin_neighbours += 0.5f * mj * dv_physical_squared;
  pi->sink_data.E_int_neighbours += mj * u_inter_j;

  if (with_self_gravity) {
    pi->sink_data.E_pot_neighbours +=
        0.5 * mj * pj->sink_data.potential * cosmo->a_inv;
    pi->sink_data.max_potential =
        max(pi->sink_data.max_potential, pj->sink_data.potential);
    pi->sink_data.min_neighbour_potential =
        min(pi->sink_data.min_neighbour_potential, pj->sink_data.potential);
  }

  /* Compute rotation energies per component */
  const float Dx = dx_physical[0];
  const float Dy = dx_physical[1];
  const float Dz = dx_physical[2];
  const float R_yz = sqrtf(Dy * Dy + Dz * Dz);
  const float R_xz = sqrtf(Dx * Dx + Dz * Dz);
  const float R_xy = sqrtf(Dx * Dx + Dy * Dy);
  const float L_x2 =
      specific_angular_momentum[0] * specific_angular_momentum[0];
  const float L_y2 =
      specific_angular_momentum[1] * specific_angular_momentum[1];
  const float L_z2 =
      specific_angular_momentum[2] * specific_angular_momentum[2];

  /* Limiting behaviour when R=0:
               L = R*v_phi => E_rot = 0.5*m*L^2/R = 0.5*m*R*v_phi^2.
     So, if R = 0, then E_rot = 0. */
  if (R_yz > 0.0) pi->sink_data.E_rot_neighbours[0] += 0.5 * mj * L_x2 / R_yz;
  if (R_xz > 0.0) pi->sink_data.E_rot_neighbours[1] += 0.5 * mj * L_y2 / R_xz;
  if (R_xy > 0.0) pi->sink_data.E_rot_neighbours[2] += 0.5 * mj * L_z2 / R_xy;

  /* Shall we reset the values of the energies for the next timestep? No, it is
     done in cell_drift.c and space_init.c, for active particles. The
     potential is set in runner_others.c->runner_do_end_grav_force() */
}

/**
 * @brief Size of the data of a gas particle that the fixed-aperture formation
 * loop of another rank reads.
 */
__attribute__((always_inline)) INLINE static size_t
sink_formation_gas_data_size(void) {
  return sizeof(struct sink_formation_gas_data);
}

/**
 * @brief Pack the velocity, internal energy and potential of a particle for
 * the fixed-aperture formation loop of another rank.
 *
 * @param p The #part.
 * @param cosmo The #cosmology.
 * @param buffer Where to write sink_formation_gas_data_size() bytes.
 */
__attribute__((always_inline)) INLINE static void sink_pack_formation_gas_data(
    const struct part *restrict p, const struct cosmology *cosmo,
    char *restrict buffer) {

  const struct sink_formation_gas_data data = {
      .v = {p->v[0], p->v[1], p->v[2]},
      .u = hydro_get_drifted_physical_internal_energy(p, cosmo),
      .potential = p->sink_data.potential};
  memcpy(buffer, &data, sizeof(data));
}

/**
 * @brief Unpack the data of sink_pack_formation_gas_data() into a foreign
 * particle.
 *
 * @param p The #part.
 * @param cosmo The #cosmology.
 * @param pressure_floor The #pressure_floor_props.
 * @param buffer Where to read sink_formation_gas_data_size() bytes.
 */
__attribute__((always_inline)) INLINE static void
sink_unpack_formation_gas_data(
    struct part *restrict p, const struct cosmology *cosmo,
    const struct pressure_floor_props *pressure_floor,
    const char *restrict buffer) {

  struct sink_formation_gas_data data;
  memcpy(&data, buffer, sizeof(data));
  p->v[0] = data.v[0];
  p->v[1] = data.v[1];
  p->v[2] = data.v[2];
  hydro_set_drifted_physical_internal_energy(p, cosmo, pressure_floor, data.u);
  p->sink_data.potential = data.potential;
}

/**
 * @brief Can the gas particle form a sink?
 *
 * Used to skip the overlap test of the gas-sink formation loop for gas that
 * cannot form a sink.
 *
 * @param p The #part.
 */
__attribute__((always_inline)) INLINE static int sink_part_can_form_sink(
    const struct part *restrict p) {
  return p->sink_data.can_form_sink;
}

/**
 * @brief Compute all quantities required for the formation of a sink. This
 * function works on the neighbouring sink particles.
 *
 * @param e The #engine.
 * @param p The #part for which we compute the quantities.
 * @param xp The #xpart data of the particle #p.
 * @param si A neighbouring #sink of #p.
 * @param cosmo The cosmological parameters and properties.
 * @param sink_props The sink properties to use.
 * @param r_acc_p Accretion radius of #p if it forms a sink. Same for all #si,
 * so the caller computes it once.
 * @param dim Box size in each direction. 0 if the box is not periodic.
 */
INLINE static void sink_prepare_part_sink_formation_sink_criteria(
    struct engine *e, struct part *restrict pi, struct xpart *restrict xpi,
    struct sink *restrict sj, const int with_cosmology,
    const struct cosmology *cosmo, const struct sink_props *sink_props,
    const double time, const float r_acc_p, const double dim[3]) {

  /* Do not continue if the gas cannot form sink for any reason */
  if (!pi->sink_data.can_form_sink) {
    return;
  }

  /* Determine if the sink is dead, i.e. if its age is bigger than the
     age_threshold_unlimited */
  const double sink_age = sink_get_sink_age(sj, with_cosmology, cosmo, time);
  char is_dead = sink_age > sink_props->age_threshold_unlimited;

  /* If the sink is dead, do not check the criteria for the si - p pair. */
  if (is_dead) {
    return;
  }

  /* Physical accretion radius of sink si */
  const float rmax = sj->h * kernel_gamma;
  const float r_acc_sj = rmax * cosmo->a;

  /* Comoving distance between p and the sink. In a periodic box, use the
     nearest periodic image. */
  double dx_com[3] = {pi->x[0] - sj->x[0], pi->x[1] - sj->x[1],
                      pi->x[2] - sj->x[2]};
  for (int k = 0; k < 3; k++) {
    if (dim[k] > 0.) dx_com[k] = nearest(dx_com[k], dim[k]);
  }

  /* Physical distance */
  const float dx[3] = {(float)(dx_com[0] * cosmo->a),
                       (float)(dx_com[1] * cosmo->a),
                       (float)(dx_com[2] * cosmo->a)};
  const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

  /* If forming a sink from this particle will create a sink overlapping an
     existing sink's accretion radius, do not form a sink. This criterion can
     be disabled. */
  if (r2 < (r_acc_sj + r_acc_p) * (r_acc_sj + r_acc_p)) {
    pi->sink_data.is_overlapping_sink = 1;
  }
}

#endif /* SWIFT_GEAR_SINK_H */
