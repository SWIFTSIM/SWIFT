/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Darwin Roduit (darwin.roduit@epfl.ch)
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
#ifndef SWIFT_RADIATION_RATES_TO_CHEMISTRY_H
#define SWIFT_RADIATION_RATES_TO_CHEMISTRY_H

/**
 * @file src/cooling/radiation_rates_to_chemistry.h
 * @brief Coupling of the GEAR radiation model to a cooling module.
 *
 * Shared by the cooling modules that solve a chemistry network. A module
 * defines #COOLING_NETWORK, its network level (0 to 3), and includes its own
 * cooling_utils.h before this file. The header reads no library type.
 */

#ifndef COOLING_NETWORK
#error "COOLING_NETWORK must be defined before radiation_rates_to_chemistry.h"
#endif

#if defined(GEAR_COOLING)
#if (defined(COOLING_GRACKLE) + defined(COOLING_GEAJAY)) != 1
#error "GEAR_COOLING needs exactly one of COOLING_GRACKLE and COOLING_GEAJAY"
#endif

#include "../feedback/GEAR/radiation.h"
#include "chemistry.h"
#include "hydro.h"
#include "minmax.h"

/**
 * @brief Lyman-Werner H2 dissociation rate of a particle, from the radiation
 * model.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param p Pointer to the particle data.
 * @return H2 photodissociation rate, internal 1/time.
 */
INLINE static double rates_to_chemistry_get_LW_dissociation_rate(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct part *p) {
  if (radiation_get_part_LW_dissociating_track(p))
    return radiation_get_part_LW_dissociation_rate_with_dissociating_internal(
        phys_const, us, cosmo, p);
  return radiation_get_part_LW_dissociation_rate_internal(phys_const, us, cosmo,
                                                          p);
}

/**
 * @brief Ionize gas particles due to stellar feedback.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param u_ad_before The physical internal energy after this step's
 *        hydrodynamic heating, from which the ordinary cooling solve starts.
 * @param time The current simulation time.
 * @param u_out (return) The internal energy the particle is held at while
 *        ionized, only set if this returns 1. The caller must apply it through
 *        du/dt, as cooling_cool_part does: writing it to the particle here
 *        would apply the change twice.
 * @return 1 if the particle is held at the subgrid-ionized floor, 0 otherwise.
 *         The caller must then skip Grackle's solve, which would lower the
 *         energy again within the same step. A particle whose u_ad_before
 *         exceeds #RADIATION_TAG_RELEASE_ENERGY_RATIO times the floor loses
 *         its tag and returns 0.
 */
INLINE static int cooling_ionize_part_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double u_ad_before, double time, float *u_out) {
#ifndef IONIZATION_FEEDBACK_DEBUG_NO_COOLING
  if (!radiation_is_part_tagged_as_ionized(p, xp)) {
    return 0;
  }

#if COOLING_NETWORK > 0
  if (cooling->HII_couple_ionization_rate) {
    /* Rate-coupled path: Grackle solves with this particle's rates, so the
       energy is not forced. The tag expires only after a successful solve
       (cooling_new_energy_or_keep_previous), so it survives a failed one. */
    return 0;
  }
#endif

  /* Specific internal energy this particle is held at while ionized
     (shared with radiation_get_part_rate_to_fully_ionize, which uses the
     same value to evaluate the temperature-dependent case-B
     recombination coefficient, keeping the two consistent). */
  const struct radiation_gas_context gas = {phys_const, hydro_props, us, cosmo,
                                            cooling};
  const float u_new = radiation_get_part_ionized_internal_energy(&gas, p, xp);

  /* Photoionization cannot hold gas far hotter than its photoionized value:
     forcing it down would remove the heat another source gave it. Held gas
     stores last step's floor, so this step's heating (e.g. by a shock) is
     only in du/dt, which u_ad_before includes. */
  if (u_ad_before > RADIATION_TAG_RELEASE_ENERGY_RATIO * u_new) {
    radiation_reset_part_ionized_tag(p, xp);
    radiation_count_tag_release(radiation_tag_release_heated);
    return 0;
  }
  *u_out = u_new;

#if COOLING_NETWORK > 0
  /* Set the hydrogen fully ionized. e_frac is scaled by the proton mass
     (Grackle's convention), so the freed electrons add the same value.
     Incrementing keeps the helium and molecular electrons and makes the update
     idempotent, as it runs on every step of the tag. */
  const float HI_frac_ionized = xp->cooling_data.HI_frac;
  xp->cooling_data.e_frac += HI_frac_ionized;
  xp->cooling_data.HII_frac += HI_frac_ionized;
  xp->cooling_data.HI_frac = 0.f;
#endif

  /* Keep the particle flagged (and re-floored above, every step) until
     the tag end time, RADIATION_TAG_LIFETIME_INTERVALS rebuild intervals
     after the last claim or renewal, or until it is heated well above the
     floor. */
  if (time >= radiation_get_part_ionized_end_time(p, xp)) {
    radiation_reset_part_ionized_tag(p, xp);
    radiation_count_tag_release(radiation_tag_release_expired_held);
  }
  return 1;
#else
  return 0;
#endif
}

/**
 * @brief Update the gas properties with subgrid physics.
 *
 * GEAR ionize gas particles due to stellar feedback.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param u_ad_before The physical internal energy after this step's
 *        hydrodynamic heating. See #cooling_ionize_part_subgrid.
 * @param time The current simulation time.
 * @param u_out (return) The internal energy the particle is held at, only
 *        set if this returns 1. See #cooling_ionize_part_subgrid.
 * @return 1 if the particle was held at the subgrid-ionized floor this
 *         call, 0 otherwise. See #cooling_ionize_part_subgrid.
 */
INLINE static int cooling_update_part_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double u_ad_before, double time, float *u_out) {

  /* Apply ionization */
  const int ionized_this_step =
      cooling_ionize_part_subgrid(phys_const, us, cosmo, hydro_props, cooling,
                                  p, xp, u_ad_before, time, u_out);

  /* TODO: apply a space-time varying UV background. */

  return ionized_this_step;
}

/**
 * @brief Debug-only: hold every non-ionized particle fixed at
 * IONIZATION_FEEDBACK_DEBUG_FIXED_NEUTRAL_TEMPERATURE_K, bypassing
 * Grackle's solve. With
 * IONIZATION_FEEDBACK_DEBUG_FIXED_IONIZED_TEMPERATURE_K, this reproduces
 * STARBENCH's two-temperature setup.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param u_out (return) The forced internal energy, only set if this
 *        returns 1. Not written to the particle here: the caller must land
 *        it through its own du/dt integration (see #cooling_ionize_part_subgrid
 *        for why writing u_full directly here would double-apply it).
 * @return 1 if the particle's energy was forced (caller should skip
 *         Grackle's own solve and return u_out directly), 0 otherwise
 *         (i.e. always 0 unless compiled with
 *         IONIZATION_FEEDBACK_DEBUG_FIXED_NEUTRAL_TEMPERATURE_K).
 */
INLINE static int cooling_debug_fix_neutral_temperature_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, float *u_out) {
#ifdef IONIZATION_FEEDBACK_DEBUG_FIXED_NEUTRAL_TEMPERATURE_K
  const double mu = cooling_get_mean_molecular_weight(
      phys_const, us, cosmo, hydro_props, cooling, p, xp);
  const double T_o_internal =
      (double)IONIZATION_FEEDBACK_DEBUG_FIXED_NEUTRAL_TEMPERATURE_K /
      units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);
  const float u_o = cooling_internal_energy_from_T(
      T_o_internal, mu, phys_const->const_boltzmann_k,
      phys_const->const_proton_mass);
  *u_out = u_o;
  return 1;
#else
  return 0;
#endif
}

/**
 * @brief Tell whether a particle holds a GEAR rate-coupled HII tag
 * (GEARFeedback:HII_couple_ionization_rate).
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @return 1 if the cooling solve receives this particle's own HII rates.
 */
INLINE static int cooling_is_part_rate_coupled_subgrid(
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp) {
#if COOLING_NETWORK > 0
  return cooling->HII_couple_ionization_rate &&
         radiation_is_part_tagged_as_ionized(p, xp);
#else
  return 0;
#endif
}

/**
 * @brief Compute Grackle's RT_heating_rate/RT_HI_ionization_rate for a
 * particle tagged by GEAR's rate-coupled HII feedback
 * (GEARFeedback:HII_couple_ionization_rate).
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param time_units Internal-time-to-cgs-time conversion factor.
 * @param heating_rate_cgs (return) Heating rate, in raw cgs.
 * @param HI_ionization_rate (return) Photoionization rate coefficient, in
 *        internal 1/time (Grackle's own expected unit for this field).
 * @return 1 if this particle is rate-coupled and both rates were set, 0
 *         otherwise. The caller should then fall back to its own generic
 *         RT fields.
 */
INLINE static int cooling_get_rate_coupled_RT_fields_subgrid(
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp, double time_units, double *heating_rate_cgs,
    double *HI_ionization_rate) {
#if COOLING_NETWORK > 0
  if (!cooling_is_part_rate_coupled_subgrid(cooling, p, xp)) return 0;

  const double Gamma_HI =
      radiation_get_part_photoionization_rate_coefficient(p, xp);
  *HI_ionization_rate = Gamma_HI;

  /* excess_photon_energy_HI is cached in cgs already (see
     radiation_get_mean_excess_photon_energy_HI_from_raw /
     radiation_get_mean_excess_photon_energy_HI_from_integral). */
  const double Gamma_HI_cgs = Gamma_HI / time_units;
  const double E_excess_cgs =
      (double)radiation_get_part_excess_photon_energy_HI(p, xp);
  *heating_rate_cgs = Gamma_HI_cgs * E_excess_cgs;
  return 1;
#else
  return 0;
#endif
}

/**
 * @brief Compute Grackle's per-particle isrf_habing for the local
 * Lyman-Werner/PE feedback (GEARFeedback:with_interstellar_radiation_field).
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @return G0 in Habing units, 0 if with_ISRF is off.
 */
INLINE static double cooling_get_isrf_habing_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct cooling_function_data *cooling,
    const struct part *p) {
  if (!cooling->with_ISRF) return 0.;
  return radiation_get_part_isrf_habing(phys_const, us, cosmo, p);
}

/**
 * @brief Tell whether the run provides a local Lyman-Werner field.
 *
 * This is a property of the run, not of the particle: a local rate of
 * exactly zero is then dark gas, not a missing field.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @return 1 if the radiation model supplies the H2 dissociation rate of
 * every particle (with_ISRF on and COOLING_NETWORK > 1), 0 otherwise.
 */
INLINE static int cooling_has_local_LW_dissociation_rate_subgrid(
    const struct cooling_function_data *cooling) {
#if COOLING_NETWORK > 1
  return cooling->with_ISRF;
#else
  return 0;
#endif
}

/**
 * @brief Compute Grackle's per-particle RT_H2_dissociation_rate for the
 * local Lyman-Werner/PE feedback. COOLING_NETWORK > 1 only: H2 is
 * untracked otherwise.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @return H2 photodissociation rate, internal 1/time; 0 if with_ISRF is
 * off or COOLING_NETWORK <= 1.
 */
INLINE static double cooling_get_LW_dissociation_rate_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct cooling_function_data *cooling,
    const struct part *p) {
#if COOLING_NETWORK > 1
  if (!cooling->with_ISRF) return 0.;
  return rates_to_chemistry_get_LW_dissociation_rate(phys_const, us, cosmo, p);
#else
  return 0.;
#endif
}

/**
 * @brief Expire a GEAR rate-coupled HII tag once Grackle has consumed it for
 * this step's solve (see #cooling_get_rate_coupled_RT_fields_subgrid,
 * called earlier via cooling_copy_to_grackle: resetting the tag before
 * that call would erase it before Grackle ever sees the rate).
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param time The current simulation time.
 */
INLINE static void cooling_expire_rate_coupled_tag_subgrid(
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double time) {
#if COOLING_NETWORK > 0
  if (cooling_is_part_rate_coupled_subgrid(cooling, p, xp) &&
      time >= radiation_get_part_ionized_end_time(p, xp)) {
    radiation_reset_part_ionized_tag(p, xp);
    radiation_count_tag_release(radiation_tag_release_expired_rate_coupled);
  }
#endif
}

/**
 * @brief Neutral hydrogen mass fraction of a #part, from the tracked species.
 *
 * Counts the hydrogen locked in H2 and H- as neutral (COOLING_NETWORK >= 2);
 * H2II is already singly ionized and is excluded. A foreign copy has no
 * #xpart: it reads the value cached by
 * #cooling_cache_neutral_H_fraction_subgrid, which follows the same
 * convention. A network that tracks no species counts all hydrogen as neutral
 * and returns the total fraction.
 *
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data, or NULL for a foreign
 * copy.
 * @param total_fraction Total hydrogen mass fraction of the particle.
 * @return Neutral hydrogen mass fraction.
 */
INLINE static double cooling_get_neutral_hydrogen_fraction_subgrid(
    const struct part *p, const struct xpart *xp, const double total_fraction) {
#if COOLING_NETWORK >= 1
#ifdef WITH_MPI
  if (xp == NULL) {
#ifdef SWIFT_DEBUG_CHECKS
    /* feedback_part_can_be_ionized is the only caller allowed to reach a
       still-sentinel (-1.f, "not yet primed") cache; anything else reading
       it here is a bypass of that gate. */
    if (p->feedback_data.neutral_H_frac < 0.f)
      error(
          "Reading un-primed neutral_H_frac (foreign copy id=%lld): caller "
          "must gate on feedback_part_can_be_ionized before pricing.",
          p->id);
#endif
    return p->feedback_data.neutral_H_frac;
  }
#endif

  const struct cooling_xpart_data *cool_data = &xp->cooling_data;
  double X_HI = cool_data->HI_frac;
#if COOLING_NETWORK >= 2
  X_HI += cool_data->H2I_frac + cool_data->HM_frac;
#endif
  return X_HI;
#else
  return total_fraction;
#endif
}

/**
 * @brief Cache this step's neutral hydrogen mass fraction on the particle's
 * feedback-model core (struct part's feedback_data.neutral_H_frac).
 *
 * Called once per particle per cooling call, on every path through
 * #cooling_new_energy: right after Grackle's own species update
 * (cooling_copy_from_grackle) has run, and also on the two paths that
 * bypass that solve, namely the subgrid-ionized floor
 * (#cooling_ionize_part_subgrid, which forces the species itself) and
 * #cooling_debug_fix_neutral_temperature_subgrid (which leaves them
 * untouched). radiation_get_part_number_neutral_hydrogen_atoms prices a
 * foreign copy's fresh HII claim against this field, so it must follow the
 * particle's current composition rather than hold the one it had before its
 * most recent ionized episode.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
INLINE static void cooling_cache_neutral_H_fraction_subgrid(
    const struct cooling_function_data *cooling, struct part *p,
    const struct xpart *xp) {
#if COOLING_NETWORK > 0
  float X_HI = xp->cooling_data.HI_frac;
#if COOLING_NETWORK >= 2
  /* Hydrogen locked in H2/H- is also neutral (not yet stripped): must match
     #cooling_get_neutral_hydrogen_fraction_subgrid, or
     a foreign copy reading this cache disagrees with a local particle's
     direct species read at the same mode. */
  X_HI += xp->cooling_data.H2I_frac + xp->cooling_data.HM_frac;
#endif
  p->feedback_data.neutral_H_frac = X_HI;
#else
  /* No species tracked at this mode: fixed placeholder, not a measurement. */
  p->feedback_data.neutral_H_frac = 1.0f;
#endif
}

/**
 * @brief H2 mass fraction of a particle, for the radiation model.
 *
 * @param xp Pointer to the extended particle data.
 * @return The H2 mass fraction, 0 if the network does not track H2.
 */
INLINE static double cooling_get_H2_mass_fraction_subgrid(
    const struct xpart *xp) {
#if COOLING_NETWORK > 1
  return xp->cooling_data.H2I_frac;
#else
  return 0.;
#endif
}

/**
 * @brief Mean molecular weight of a particle held ionized by the HII model,
 * for a cooling network that tracks no species.
 *
 * Such a network reads the weight from the energy, which places gas held
 * below 10^4 K on the hydrogen ionization plateau. Held gas is photoionized,
 * not collisionally ionized, so it keeps the ionized weight.
 *
 * Returns 0 under IONIZATION_FEEDBACK_DEBUG_NO_COOLING: the floor never runs
 * there, so a tagged particle keeps its cold energy and needs its own weight.
 *
 * @param hydro_props The #hydro_props.
 * @return The ionized weight in Grackle mode 0, else 0: the species give it.
 */
INLINE static double cooling_get_held_gas_mean_molecular_weight_subgrid(
    const struct hydro_props *hydro_props) {
#if defined(COOLING_GRACKLE_MODE) && COOLING_GRACKLE_MODE == 0 && \
    !defined(IONIZATION_FEEDBACK_DEBUG_NO_COOLING)
  return hydro_props->mu_ionised;
#else
  return 0.;
#endif
}

/**
 * @brief Mean molecular weight to read the temperature of a tagged particle
 * with, see #cooling_get_held_gas_mean_molecular_weight_subgrid.
 *
 * @param hydro_props The #hydro_props.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @return The weight if the particle is tagged as ionized and the network
 *         needs it, else 0.
 */
INLINE static double cooling_get_tagged_part_mean_molecular_weight_subgrid(
    const struct hydro_props *hydro_props, const struct part *p,
    const struct xpart *xp) {
  if (!radiation_is_part_tagged_as_ionized(p, xp)) return 0.;
  return cooling_get_held_gas_mean_molecular_weight_subgrid(hydro_props);
}

/**
 * @brief Cache this step's HII eligibility temperature and mean molecular
 * weight on the particle (struct part's feedback_data.T_eligibility and
 * mu_eligibility).
 *
 * WITH_MPI only: a foreign copy has no struct xpart, so the temperature and
 * mu getters read these caches. Both come from one energy state. mu is stored
 * because the internal energy reaches a foreign copy at a different time, so
 * it cannot be recovered there.
 *
 * @p u is explicit so that a caller can pass the energy of the subgrid-ionized
 * floor before it is applied to the particle. At COOLING_NETWORK 0, mu depends
 * on the energy and must be evaluated at the same @p u, except for a tagged
 * particle in Grackle mode 0, which keeps the held-gas weight.
 *
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param u The specific internal energy both caches are evaluated at.
 */
INLINE static void cooling_cache_eligibility_temperature_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    const struct xpart *xp, const double u) {
#if defined(WITH_MPI) && defined(GEAR_SUBGRID_RADIATION_HII)
#if COOLING_NETWORK == 0
  const double mu_tagged =
      cooling_get_tagged_part_mean_molecular_weight_subgrid(hydro_props, p, xp);
  const double mu =
      mu_tagged > 0.
          ? mu_tagged
          : cooling_get_equilibrium_mean_molecular_weight(
                u, hydro_get_physical_density(p, cosmo),
                chemistry_get_total_metal_mass_fraction_for_cooling(p), -1.,
                phys_const, hydro_props, cooling);
#else
  const double mu = cooling_get_mean_molecular_weight(
      phys_const, us, cosmo, hydro_props, cooling, p, xp);
#endif
  p->feedback_data.mu_eligibility = mu;
  p->feedback_data.T_eligibility = cooling_temperature_from_internal_energy(
      u, mu, phys_const->const_boltzmann_k, phys_const->const_proton_mass);
#endif
}

#else /* GEAR_COOLING */

/**
 * @brief Update the gas properties with subgrid physics.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param u_ad_before The physical internal energy after this step's
 *        hydrodynamic heating. Unused.
 * @param time The current simulation time.
 * @param u_out (return) The forced internal energy. Unused.
 * @return Always 0: this subgrid model never floors a particle's energy.
 */
INLINE static int cooling_update_part_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double u_ad_before, double time, float *u_out) {
  return 0;
}

/**
 * @brief Tell whether a particle holds a GEAR rate-coupled HII tag. No-op
 * here: this subgrid model never tags particles as rate-coupled.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @return Always 0.
 */
INLINE static int cooling_is_part_rate_coupled_subgrid(
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp) {
  return 0;
}

/**
 * @brief Compute Grackle's RT_heating_rate/RT_HI_ionization_rate for a
 * particle tagged by GEAR's rate-coupled HII feedback. No-op here: this
 * subgrid model never tags particles as rate-coupled.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param time_units Internal-time-to-cgs-time conversion factor.
 * @param heating_rate_cgs (return) Heating rate, in raw cgs. Unused.
 * @param HI_ionization_rate (return) Photoionization rate coefficient, in
 *        internal 1/time. Unused.
 * @return Always 0: no per-particle rates from this subgrid model.
 */
INLINE static int cooling_get_rate_coupled_RT_fields_subgrid(
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp, double time_units, double *heating_rate_cgs,
    double *HI_ionization_rate) {
  return 0;
}

/**
 * @brief Compute Grackle's per-particle isrf_habing for the local
 * Lyman-Werner/PE feedback. No-op here: this subgrid model has no
 * radiation model to source it from.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @return Always 0.
 */
INLINE static double cooling_get_isrf_habing_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct cooling_function_data *cooling,
    const struct part *p) {
  return 0.;
}

/**
 * @brief Tell whether the run provides a local Lyman-Werner field. No-op
 * here: this subgrid model has no radiation model to source it from.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @return Always 0.
 */
INLINE static int cooling_has_local_LW_dissociation_rate_subgrid(
    const struct cooling_function_data *cooling) {
  return 0;
}

/**
 * @brief Compute Grackle's per-particle RT_H2_dissociation_rate for the
 * local Lyman-Werner/PE feedback. No-op here: this subgrid model has no
 * radiation model to source it from.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @return Always 0.
 */
INLINE static double cooling_get_LW_dissociation_rate_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct cooling_function_data *cooling,
    const struct part *p) {
  return 0.;
}

/**
 * @brief Debug-only: hold every non-ionized particle fixed at a fixed
 * temperature. No-op here: this subgrid model never forces a particle's
 * energy.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param u_out (return) The forced internal energy. Unused.
 * @return Always 0: this subgrid model never forces a particle's energy.
 */
INLINE static int cooling_debug_fix_neutral_temperature_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, float *u_out) {
  return 0;
}

/**
 * @brief Expire a GEAR rate-coupled HII tag once Grackle has consumed it
 * for this step's solve. No-op here: this subgrid model never tags
 * particles as rate-coupled.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param time The current simulation time.
 */
INLINE static void cooling_expire_rate_coupled_tag_subgrid(
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double time) {}

/**
 * @brief Neutral hydrogen mass fraction of a #part. Here no species is
 * tracked: all hydrogen counts as neutral.
 *
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data, or NULL for a foreign
 * copy.
 * @param total_fraction Total hydrogen mass fraction of the particle.
 * @return The total hydrogen mass fraction.
 */
INLINE static double cooling_get_neutral_hydrogen_fraction_subgrid(
    const struct part *p, const struct xpart *xp, const double total_fraction) {
  return total_fraction;
}

/**
 * @brief Cache this step's neutral hydrogen mass fraction on the
 * particle's feedback-model core. No-op here: this subgrid model has no
 * tag core to cache into.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
INLINE static void cooling_cache_neutral_H_fraction_subgrid(
    const struct cooling_function_data *cooling, struct part *p,
    const struct xpart *xp) {}

/**
 * @brief H2 mass fraction of a particle. No-op here: this subgrid model has
 * no radiation model to read it.
 *
 * @param xp Pointer to the extended particle data.
 * @return Always 0.
 */
INLINE static double cooling_get_H2_mass_fraction_subgrid(
    const struct xpart *xp) {
  return 0.;
}

/**
 * @brief Held-gas mean molecular weight. Always 0 here: this subgrid model
 * has no HII.
 *
 * @param hydro_props The #hydro_props.
 * @return 0.
 */
INLINE static double cooling_get_held_gas_mean_molecular_weight_subgrid(
    const struct hydro_props *hydro_props) {
  return 0.;
}

/**
 * @brief Mean molecular weight of a tagged particle. Always 0 here: this
 * subgrid model has no HII.
 *
 * @param hydro_props The #hydro_props.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @return 0.
 */
INLINE static double cooling_get_tagged_part_mean_molecular_weight_subgrid(
    const struct hydro_props *hydro_props, const struct part *p,
    const struct xpart *xp) {
  return 0.;
}

/**
 * @brief Cache the HII eligibility temperature and mean molecular weight.
 * No-op here: this subgrid model has no HII.
 *
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param u The specific internal energy.
 */
INLINE static void cooling_cache_eligibility_temperature_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    const struct xpart *xp, const double u) {}

#endif /* GEAR_COOLING */

/**
 * @brief Resolve the H2 dissociation rate given to the chemistry solver.
 *
 * When the run has a local Lyman-Werner field (see
 * #cooling_has_local_LW_dissociation_rate_subgrid), its rate is used, zero
 * included. Only a run without that field takes the constant rate of the
 * parameter file, converted to internal units.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param constant_rate_cgs The constant rate of the parameter file, in 1/s.
 * @param time_units Internal-time-to-cgs-time conversion factor.
 * @return The H2 dissociation rate, internal 1/time.
 */
INLINE static double cooling_resolve_LW_dissociation_rate_subgrid(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct cooling_function_data *cooling,
    const struct part *p, const float constant_rate_cgs,
    const float time_units) {
  if (cooling_has_local_LW_dissociation_rate_subgrid(cooling)) {
    return cooling_get_LW_dissociation_rate_subgrid(phys_const, us, cosmo,
                                                    cooling, p);
  }
  double rate = constant_rate_cgs;
  rate /= (1. / time_units);
  return rate;
}

/**
 * @brief Resolve the HI photoionization rate and the photoheating rate given
 * to the chemistry solver.
 *
 * A particle tagged by the rate-coupled HII feedback gets its own rates. Any
 * other particle gets the constants of the parameter file.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param constant_heating_rate The constant heating rate of the parameter
 *        file, per HI atom, in cgs.
 * @param constant_HI_ionization_rate_cgs The constant HI ionization rate of
 *        the parameter file, in 1/s.
 * @param time_units Internal-time-to-cgs-time conversion factor.
 * @param heating_rate (return) Heating rate per HI atom, in cgs.
 * @param HI_ionization_rate (return) HI ionization rate, internal 1/time.
 */
INLINE static void cooling_resolve_RT_rates_subgrid(
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp, const float constant_heating_rate,
    const float constant_HI_ionization_rate_cgs, const float time_units,
    double *heating_rate, double *HI_ionization_rate) {
  double heating_rate_cgs, HI_rate;
  if (cooling_get_rate_coupled_RT_fields_subgrid(cooling, p, xp, time_units,
                                                 &heating_rate_cgs, &HI_rate)) {
    *heating_rate = heating_rate_cgs;
    *HI_ionization_rate = HI_rate;
  } else {
    *heating_rate = constant_heating_rate;
    *HI_ionization_rate = constant_HI_ionization_rate_cgs;
    *HI_ionization_rate /= (1. / time_units);
  }
}

#endif /* SWIFT_RADIATION_RATES_TO_CHEMISTRY_H */
