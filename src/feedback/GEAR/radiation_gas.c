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
/**
 * @file src/feedback/GEAR/radiation_gas.c
 * @brief Per-gas-particle radiation feedback physics for GEAR: hydrogen
 * content, ionized state, ionizing photon budget and the ionization tag.
 */

/* Config parameters. */
#include <config.h>

/* Include header */
#include "atomic.h"
#include "chemistry.h"
#include "cooling.h"
#include "engine.h"
#include "error.h"
#include "inline.h"
#include "minmax.h"
#include "radiation.h"
#include "units.h"

#include <float.h>
#include <stdint.h>
#include <string.h>

/* Warning throttle of the negative-value clamps: the first N events are
   reported, then one summary per interval. */
#define RADIATION_NEGATIVE_CLAMP_WARN_LIMIT 10
#define RADIATION_NEGATIVE_CLAMP_SUMMARY_INTERVAL 10000

#if defined(GEAR_SUBGRID_RADIATION_HII) || defined(GEAR_SUBGRID_RADIATION_ISRF)

/**
 * @brief Check that a stored double is finite (not NaN or +/-Inf).
 *
 * Reads the bit pattern because -ffast-math lets the compiler assume isnan()
 * is false. The test on the exponent bits is an integer test, so the compiler
 * cannot fold it to true.
 *
 * @param x Pointer to the value.
 * @return 1 if *x is finite, 0 otherwise.
 */
__attribute__((noinline)) static int radiation_double_is_finite(
    const double *x) {
  uint64_t bits;
  memcpy(&bits, x, sizeof(bits));
  return ((bits >> 52) & 0x7FFULL) != 0x7FFULL;
}

#endif /* HII || ISRF */

#ifdef GEAR_SUBGRID_RADIATION_HII

/**
 * @brief Total hydrogen mass fraction of this #part, from its composition.
 *
 * Not cooling_get_hydrogen_mass_fraction(): with H2 tracked that omits the
 * hydrogen bound in H2/H-.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p The particle.
 * @return Total hydrogen mass fraction.
 */
__attribute__((always_inline)) INLINE static double
radiation_get_part_total_hydrogen_mass_fraction(
    const struct cooling_function_data *cooling, const struct part *p) {

  const double Z = chemistry_get_total_metal_mass_fraction_for_cooling(p);

  /* Clamped: Z > HydrogenFractionByMass would give a negative photon cost. */
  return max(cooling->HydrogenFractionByMass - Z, 0.);
}

/**
 * @brief Get the gas number of hydrogen atoms.
 *
 * @param gas The #radiation_gas_context of the run.
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return Number of hydrogen atoms.
 */
double radiation_get_part_number_hydrogen_atoms(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp) {

  const float m = hydro_get_mass(p);
  const double m_p = gas->phys_const->const_proton_mass;
  const double X_H =
      radiation_get_part_total_hydrogen_mass_fraction(gas->cooling, p);

  /* Number of hydrogen atoms in b (Hu et al. 2017; Smith et al. 2021). */
  const double N_H = (X_H * m) / m_p;

  return N_H;
}

/**
 * @brief Get the gas number of NEUTRAL hydrogen atoms, from the tracked
 * species fractions.
 *
 * Prices only the one-off cost of claiming a fresh candidate: an already
 * (partly) ionized particle need not pay again. The maintenance cost uses the
 * total. A cooling network that tracks no species counts every hydrogen atom
 * neutral, so this equals the total N_H there.
 *
 * @param gas The #radiation_gas_context of the run.
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return Number of neutral hydrogen atoms.
 */
double radiation_get_part_number_neutral_hydrogen_atoms(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp) {

  const double X_H =
      radiation_get_part_total_hydrogen_mass_fraction(gas->cooling, p);
  const double X_HI = cooling_get_neutral_hydrogen_fraction_subgrid(p, xp, X_H);

  const float m = hydro_get_mass(p);
  const double m_p = gas->phys_const->const_proton_mass;
  const double N_HI = (X_HI * m) / m_p;

  /* Capped at the composition total: species can transiently exceed it. */
  const double N_H = radiation_get_part_number_hydrogen_atoms(gas, p, xp);

  return min(N_HI, N_H);
}

/* Fit of the mean temperature of ionised gas to Cloudy models,
   T = T0 / (1 + (Z / Z0)^p), with Z in solar units
   (theory/GEAR/Radiation/01_algorithm.tex, Eq. ionizedgastemperature). */
#define RADIATION_IONISED_T0_K 17255.0
#define RADIATION_IONISED_Z0_OVER_Z_SUN 0.78
#define RADIATION_IONISED_METALLICITY_EXPONENT 0.683
#define RADIATION_Z_SUN 0.02
/* The Cloudy models reach 2 Zsun; above it the temperature is held constant. */
#define RADIATION_IONISED_Z_MAX_OVER_Z_SUN 2.0

/**
 * @brief Temperature at which ionised gas is held, as a function of Z
 * (Cloudy fit; theory/GEAR/Radiation/01_algorithm.tex, Eq.
 * ionizedgastemperature).
 *
 * Compile with -DIONIZATION_FEEDBACK_DEBUG_FIXED_IONIZED_TEMPERATURE_K=<value>
 * to force a fixed value regardless of Z.
 *
 * @param Z Metal mass fraction.
 * @return Temperature of the ionised gas (Kelvin).
 */
__attribute__((always_inline)) INLINE double
radiation_get_ionized_gas_temperature_K(const double Z) {

#ifdef IONIZATION_FEEDBACK_DEBUG_FIXED_IONIZED_TEMPERATURE_K
  return IONIZATION_FEEDBACK_DEBUG_FIXED_IONIZED_TEMPERATURE_K;
#else
  /* Z <= 0 and a non-finite Z give the metal-free value, never a NaN. */
  if (Z <= 0. || !radiation_double_is_finite(&Z)) return RADIATION_IONISED_T0_K;

  const double Z0 = RADIATION_Z_SUN * RADIATION_IONISED_Z0_OVER_Z_SUN;
  const double Z_fit =
      min(Z, RADIATION_Z_SUN * RADIATION_IONISED_Z_MAX_OVER_Z_SUN);
  return RADIATION_IONISED_T0_K /
         (1. + pow(Z_fit / Z0, RADIATION_IONISED_METALLICITY_EXPONENT));
#endif
}

/**
 * @brief Mean molecular weight of a #part, safe for a foreign copy.
 *
 * A foreign copy has no #xpart, so it returns the value cached at the owner's
 * last cooling call and sent with the post-cooling state. The cache is read
 * as it stands: the internal energy on the xv/rho channel is an earlier
 * snapshot, so inverting the cached temperature against it would mix epochs.
 *
 * @param gas The #radiation_gas_context of the run.
 * @param p The particle.
 * @param xp The extended data of the particle, or NULL for a foreign copy.
 * @return Mean molecular weight.
 */
double radiation_get_part_mean_molecular_weight(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp) {

#ifdef WITH_MPI
  if (xp == NULL) {
#ifdef SWIFT_DEBUG_CHECKS
    /* Only feedback_part_can_be_ionized may meet the -1 "not yet primed"
       sentinel; any other reader here bypasses that gate. */
    if (p->feedback_data.mu_eligibility < 0.f)
      error(
          "Reading un-primed mu_eligibility (foreign copy id=%lld): caller "
          "must gate on feedback_part_can_be_ionized before pricing.",
          p->id);
#endif
    return p->feedback_data.mu_eligibility;
  }
#endif

  return cooling_get_mean_molecular_weight(gas->phys_const, gas->us, gas->cosmo,
                                           gas->hydro_props, gas->cooling, p,
                                           xp);
}

/**
 * @brief Mean molecular weight of this #part once ionized, to price the energy
 * it is held at. See #cooling_get_held_gas_mean_molecular_weight_subgrid.
 *
 * @param gas The #radiation_gas_context of the run.
 * @param p The particle.
 * @param xp The extended data of the particle, or NULL for a foreign copy.
 * @return Mean molecular weight.
 */
static double radiation_get_part_ionized_mean_molecular_weight(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp) {

  const double mu_held =
      cooling_get_held_gas_mean_molecular_weight_subgrid(gas->hydro_props);
  if (mu_held > 0.) return mu_held;

  return radiation_get_part_mean_molecular_weight(gas, p, xp);
}

/**
 * @brief Specific internal energy of this #part once ionized: the minimum of
 * the energy to fully ionize it and the energy at the fit temperature.
 *
 * Shared by cooling_ionize_part_subgrid() and
 * radiation_get_part_rate_to_fully_ionize().
 *
 * @param gas The #radiation_gas_context of the run.
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return Specific internal energy (physical, code units).
 */
double radiation_get_part_ionized_internal_energy(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp) {

  const double m_p = gas->phys_const->const_proton_mass;
  const double k_B = gas->phys_const->const_boltzmann_k;

  const double N_H = radiation_get_part_number_hydrogen_atoms(gas, p, xp);
  const double E_ion = RADIATION_HI_IONIZATION_ENERGY_CGS /
                       units_cgs_conversion_factor(gas->us, UNIT_CONV_ENERGY);
  const double Delta_u_ionized = N_H * E_ion / hydro_get_mass(p);

  const double Z = chemistry_get_total_metal_mass_fraction_for_feedback(p);
  const double mu =
      radiation_get_part_ionized_mean_molecular_weight(gas, p, xp);

  const double T_ionized_gas =
      radiation_get_ionized_gas_temperature_K(Z) /
      units_cgs_conversion_factor(gas->us, UNIT_CONV_TEMPERATURE);
  const double u_ionized_gas =
      cooling_internal_energy_from_T(T_ionized_gas, mu, k_B, m_p);

  return min(Delta_u_ionized, u_ionized_gas);
}

/**
 * @brief Case-B hydrogen recombination coefficient, temperature-dependent (Hui
 * & Gnedin 1997, MNRAS 292, 27, Appendix A).
 *
 * @param T Temperature in Kelvin.
 * @return alpha_B in cm^3/s (CGS).
 */
__attribute__((always_inline)) INLINE double
radiation_get_case_b_recombination_coefficient_cgs(const double T) {
  /* Floor avoids lambda=inf and inf*0 = NaN for T=0. */
  const double lambda = 315614.0 / max(T, 1.0);
  return 2.753e-14 * pow(lambda, 1.5) *
         pow(1.0 + pow(lambda / 2.740, 0.407), -2.242);
}

/**
 * @brief Get the gas ionizing rate needed to fully ionize the #part.
 *
 * @param gas The #radiation_gas_context of the run.
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return Ionizing photon rate to ionize this #part (physical units).
 */
double radiation_get_part_rate_to_fully_ionize(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp) {

  const float rho = hydro_get_physical_density(p, gas->cosmo);
  const double m_p = gas->phys_const->const_proton_mass;
  const double k_B = gas->phys_const->const_boltzmann_k;
  const double X_H =
      radiation_get_part_total_hydrogen_mass_fraction(gas->cooling, p);

  /* Number of hydrogen atoms in b */
  const double N_H = radiation_get_part_number_hydrogen_atoms(gas, p, xp);

  /* Z >= HydrogenFractionByMass gives N_H = 0: nothing to ionize, and T=0
     would give a NaN in the recombination fit. */
  if (N_H <= 0.) return 0.;

  /* Electron density assuming full ionization (n_e ~= n_H). */
  const double n_e = (X_H * rho) / m_p;

  /* Case-B coefficient at the temperature the gas is held at once ionized. */
  const double u_ionized =
      radiation_get_part_ionized_internal_energy(gas, p, xp);
  const double mu =
      radiation_get_part_ionized_mean_molecular_weight(gas, p, xp);

  const double T_ionized_K =
      cooling_temperature_from_internal_energy(u_ionized, mu, k_B, m_p) *
      units_cgs_conversion_factor(gas->us, UNIT_CONV_TEMPERATURE);

  const double beta_cgs =
      radiation_get_case_b_recombination_coefficient_cgs(T_ionized_K);
  const float dimension_alphaB[5] = {0, 3, -1, 0, 0}; /* [cm^3 s^-1] */
  const double beta =
      beta_cgs / units_general_cgs_conversion_factor(gas->us, dimension_alphaB);

  /* Required ionizing rate in [photons / internal time unit] */
  const double Delta_N_dot = N_H * beta * n_e;

  return Delta_N_dot;
}

/**
 * @brief Set the #spart's ionizing photon rate, split evenly across the active
 * angular pixels.
 *
 * @param sp The star.
 * @param dot_N_ion_total The total ionizing photon rate for this star.
 * @param n_HII_pixels Number of active angular pixels (from
 * GEARFeedback:HII_angular_nside via #radiation.n_HII_pixels).
 */
__attribute__((always_inline)) INLINE void radiation_set_ionizing_photon_rate(
    struct spart *sp, double dot_N_ion_total, int n_HII_pixels) {

  sp->feedback_data.radiation.n_HII_pixels = n_HII_pixels;

  const double dot_N_ion_per_pixel = dot_N_ion_total / n_HII_pixels;
  for (int pixel = 0; pixel < n_HII_pixels; pixel++) {
    sp->feedback_data.radiation.dot_N_ion_pix[pixel] = dot_N_ion_per_pixel;
  }
}

/**
 * @brief Open this #spart's ionizing photon budget for one HII rebuild pass:
 * the photons emitted over dt_back, plus the unspent photons of the last pass
 * if it stopped at the edge of the gas the tree covered.
 *
 * The rate is integrated with the trapezoid rule, because a declining SSP rate
 * makes the rectangle rule under-issue photons.
 *
 * @param sp The star.
 * @param dt_back Interval whose photons this pass issues.
 */
__attribute__((always_inline)) INLINE void
radiation_open_ionizing_photon_budget(struct spart *sp, double dt_back) {

  /* The carry is used once. */
  const int with_carry = sp->feedback_data.radiation.HII_photons_carried;
  sp->feedback_data.radiation.HII_photons_carried = 0;

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
  /* All pixels share one rate, so log once per star. */
  double issued_total = 0.;
  double carried_total = 0.;
  double rate_prev_dbg = 0.;
  double rate_now_dbg = 0.;
  double rate_used_dbg = 0.;
#endif

  for (int pixel = 0; pixel < sp->feedback_data.radiation.n_HII_pixels;
       pixel++) {
    /* Without a carry the unspent photons escaped. A pixel never ends a pass
       below zero: a won roll on a candidate costing more than the budget
       takes what is left, and the roll's p = budget / cost keeps the spend
       unbiased. */
    const double rate_now = sp->feedback_data.radiation.dot_N_ion_pix[pixel];
    const double rate_prev =
        sp->feedback_data.radiation.dot_N_ion_pix_prev[pixel];
    /* rate_prev < 0: first pass, no previous sample, so use rate_now. */
    const double rate_used =
        rate_prev < 0. ? rate_now : 0.5 * (rate_prev + rate_now);
    const double issued = rate_used * dt_back;
    const double carried =
        with_carry ? sp->feedback_data.radiation.N_ion_budget_pix[pixel] : 0.;

    sp->feedback_data.radiation.N_ion_budget_pix[pixel] = issued + carried;
    sp->feedback_data.radiation.dot_N_ion_pix_prev[pixel] = rate_now;

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
    issued_total += issued;
    carried_total += carried;
    rate_prev_dbg = rate_prev;
    rate_now_dbg = rate_now;
    rate_used_dbg = rate_used;
#endif
  }

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
  message(
      "HII budget open: star %lld dt_back=%e rate_prev=%e rate_now=%e "
      "rate_used=%e issued_total=%.17g carried_total=%.17g",
      sp->id, dt_back, rate_prev_dbg, rate_now_dbg, rate_used_dbg, issued_total,
      carried_total);
#endif
}

/**
 * @brief Resync the cached previous rate to the rate now, without opening a
 * budget.
 *
 * Call it when a gas-free cell skips the budget but its interval counts as
 * issued. Otherwise the next trapezoid averages against a
 * stale, too-high rate and over-issues photons.
 *
 * @param sp The star.
 */
__attribute__((always_inline)) INLINE void
radiation_resync_ionizing_photon_rate_cache(struct spart *sp) {

  for (int pixel = 0; pixel < sp->feedback_data.radiation.n_HII_pixels;
       pixel++) {
    sp->feedback_data.radiation.dot_N_ion_pix_prev[pixel] =
        sp->feedback_data.radiation.dot_N_ion_pix[pixel];
  }
}

/**
 * @brief Consume the #spart ionizing photon budget, down to zero at most.
 *
 * @param sp The star.
 * @param pixel The angular pixel to consume from.
 * @param Delta_N_ion The ionizing photon count to remove.
 * @return The photon count actually removed.
 */
__attribute__((always_inline)) INLINE double radiation_consume_ionizing_photons(
    struct spart *sp, int pixel, double Delta_N_ion) {
  double *budget = &sp->feedback_data.radiation.N_ion_budget_pix[pixel];
  if (*budget <= 0.) return 0.;

  if (Delta_N_ion >= *budget) {
    const double taken = *budget;
    *budget = 0.;
    return taken;
  }

  *budget -= Delta_N_ion;
  return Delta_N_ion;
}

/**
 * @brief Tag the #part as ionized. The cooling task applies the tag.
 *
 * @param p The particle.
 * @param xp The extended data of the particle, or NULL for a foreign gas
 * copy under MPI owner-computes. The two tracer floats below are then
 * skipped (not stored anywhere retrievable for that copy); the #part fields
 * above are always written, since @p p is never NULL.
 * @param star_id The id of the star that ionized this particle.
 * @param end_time The simulation time until which the particle stays tagged
 * (RADIATION_TAG_LIFETIME_INTERVALS rebuild intervals after the claim).
 * @param excess_photon_energy_HI Mean photon energy above the 13.6 eV HI
 * threshold, erg; 0 unless GEARFeedback:HII_couple_ionization_rate is on.
 * @param photoionization_rate_HI Gamma_HI at the particle, internal 1/time; 0
 * unless GEARFeedback:HII_couple_ionization_rate is on.
 */
__attribute__((always_inline)) INLINE void radiation_tag_part_as_ionized(
    struct part *p, struct xpart *xp, long long star_id, double end_time,
    float excess_photon_energy_HI, float photoionization_rate_HI) {
  p->feedback_data.is_ionized = 1;
  p->feedback_data.star_id = star_id;
  p->feedback_data.end_time = end_time;

  /* A foreign copy has no xpart. The payload is only read by rate coupling,
     which is refused on more than one rank. */
  if (xp == NULL) return;

  xp->feedback_data.HII_region.excess_photon_energy_HI =
      excess_photon_energy_HI;
  xp->feedback_data.HII_region.photoionization_rate_HI =
      photoionization_rate_HI;
  return;
}

/**
 * @brief Reset the #part ionization tag.
 *
 * @param p The particle.
 * @param xp The extended data of the particle.
 */
__attribute__((always_inline)) INLINE void radiation_reset_part_ionized_tag(
    struct part *p, struct xpart *xp) {
  p->feedback_data.is_ionized = 0;
  return;
}

/**
 * @brief Is this #part *tagged* as ionized ?
 *
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return Is the particle *tagged* ionized?
 */
__attribute__((always_inline)) INLINE char radiation_is_part_tagged_as_ionized(
    const struct part *p, const struct xpart *xp) {
  return p->feedback_data.is_ionized;
}

/**
 * @brief Mark a #part as freshly claimed by an HII pass, so that its next
 * time step is bounded by its tag (#radiation_hii_claim_part_timestep).
 *
 * A renewal does not mark: bounding every held particle would pull the whole
 * region down to the time bin of its star.
 *
 * @param p The particle.
 */
void radiation_mark_part_claimed_since_drift(struct part *p) {
  p->feedback_data.HII_claimed_since_drift = 1;
}

/**
 * @brief Clear the fresh-claim mark of a #part. Called at every drift, which
 * comes after the time step of the claim step, and at first initialisation.
 *
 * @param p The particle.
 */
void radiation_clear_part_claimed_since_drift(struct part *p) {
  p->feedback_data.HII_claimed_since_drift = 0;
}

/**
 * @brief Time-step bound of a #part freshly claimed by an HII pass: the
 * remaining life of its tag.
 *
 * A particle active in the claim step cannot act on the time-step
 * synchronization the claim asks for. Without this bound it keeps its long
 * step and stays cold until that step ends. Cooling heats tagged gas at its
 * next call, also after the end time, so the floors only delay the heating.
 *
 * @param p The particle.
 * @param e The #engine.
 * @return The bound (before the cosmology factor), or FLT_MAX for a particle
 * not claimed since its last drift or whose tag has ended.
 */
float radiation_hii_claim_part_timestep(const struct part *p,
                                        const struct engine *e) {
  if (!p->feedback_data.HII_claimed_since_drift || !p->feedback_data.is_ionized)
    return FLT_MAX;

  const double remaining = p->feedback_data.end_time - e->time;
  if (remaining <= 0.) return FLT_MAX;

  /* The shortest tag the scheme intends, and a factor 2 above dt_min after
     the cosmology factor against rounding under -ffast-math. */
  const double floor_tag = 2. * e->feedback_props->HII_rebuild_floor_time;
  const double floor_dt_min = 2. * e->dt_min / e->cosmology->time_step_factor;
  return (float)max3(remaining, floor_tag, floor_dt_min);
}

/**
 * @brief The simulation time at which the ionization tag expires. Valid only
 * while tagged ionized.
 *
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return The simulation time at which the ionization tag expires.
 */
__attribute__((always_inline)) INLINE double
radiation_get_part_ionized_end_time(const struct part *p,
                                    const struct xpart *xp) {
  return p->feedback_data.end_time;
}

/**
 * @brief Id of the star that ionized this #part. Valid only while tagged
 * ionized.
 *
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @return The id of the ionizing star.
 */
__attribute__((always_inline)) INLINE long long
radiation_get_part_ionized_star_id(const struct part *p,
                                   const struct xpart *xp) {
  return p->feedback_data.star_id;
}

/**
 * @brief Mean photon energy above the 13.6 eV HI threshold of the tagging star,
 * in cgs (erg), frozen at tag time. Valid only while tagged ionized.
 *
 * @param p The particle.
 * @param xp The extended data of the particle. Must not be NULL: a foreign
 * copy never stores this value.
 * @return Mean excess photon energy above the HI threshold, cgs erg.
 */
__attribute__((always_inline)) INLINE float
radiation_get_part_excess_photon_energy_HI(const struct part *p,
                                           const struct xpart *xp) {
#ifdef SWIFT_DEBUG_CHECKS
  if (xp == NULL)
    error(
        "radiation_get_part_excess_photon_energy_HI called with xp == NULL "
        "(part %lld); this value is never stored for a foreign gas copy.",
        p->id);
#endif
  return xp->feedback_data.HII_region.excess_photon_energy_HI;
}

/**
 * @brief Photoionization rate coefficient Gamma_HI frozen at tag time (internal
 * 1/time). Valid only while tagged ionized.
 *
 * @param p The particle.
 * @param xp The extended data of the particle. Must not be NULL: a foreign
 * copy never stores this value.
 * @return Photoionization rate coefficient Gamma_HI, internal 1/time.
 */
__attribute__((always_inline)) INLINE float
radiation_get_part_photoionization_rate_coefficient(const struct part *p,
                                                    const struct xpart *xp) {
#ifdef SWIFT_DEBUG_CHECKS
  if (xp == NULL)
    error(
        "radiation_get_part_photoionization_rate_coefficient called with "
        "xp == NULL (part %lld); this value is never stored for a foreign "
        "gas copy.",
        p->id);
#endif
  return xp->feedback_data.HII_region.photoionization_rate_HI;
}

/**
 * @brief Photoionization rate coefficient Gamma_HI from an HI-ionizing photon
 * flux (internal units).
 *
 * Uses sigma_HI = 6.3e-18 cm^2 (Osterbrock & Ferland 2006). The raw flux
 * overflows float32, so the product is formed at tag time.
 *
 * @param us Unit system.
 * @param ionizing_flux_HI HI-ionizing photon flux (internal units).
 * @return Gamma_HI (internal units).
 */
__attribute__((always_inline)) INLINE double
radiation_get_photoionization_rate_coefficient_from_flux_HI(
    const struct unit_system *us, const double ionizing_flux_HI) {

  const double sigma_HI_cgs = 6.3e-18; /* [cm^2], Osterbrock & Ferland 2006 */
  const float dimension_area[5] = {0, 2, 0, 0, 0}; /* [cm^2] */
  const double sigma_HI =
      sigma_HI_cgs / units_general_cgs_conversion_factor(us, dimension_area);

  return sigma_HI * ionizing_flux_HI;
}

#ifdef SWIFT_DEBUG_CHECKS
/*! Tag releases of this rank, the same summed over the ranks at the end of
    each step, and that sum at the last report. Doubles, so that the ranks sum
    them in one reduction. Cumulative since the run or its last restart. */
static double radiation_tag_release_local[radiation_tag_release_cause_count];
static double radiation_tag_release_total[radiation_tag_release_cause_count];
static double
    radiation_tag_release_last_report[radiation_tag_release_cause_count];

/**
 * @brief Count one release of a photoionized tag. Thread-safe.
 *
 * @param cause Why the tag was released.
 */
void radiation_count_tag_release(enum radiation_tag_release_cause cause) {
  atomic_add_d(&radiation_tag_release_local[cause], 1.);
}

/**
 * @brief Tag releases of this rank since the run or its last restart.
 *
 * @param cause Why the tags were released.
 * @return The number of releases of that cause.
 */
double radiation_get_tag_release_count(enum radiation_tag_release_cause cause) {
  return radiation_tag_release_local[cause];
}

/**
 * @brief Sum the tag releases of all the ranks. Collective.
 */
void radiation_tag_release_reduce(void) {
#ifdef WITH_MPI
  if (MPI_Allreduce(radiation_tag_release_local, radiation_tag_release_total,
                    radiation_tag_release_cause_count, MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD) != MPI_SUCCESS)
    error("Failed to aggregate the HII tag releases.");
#else
  memcpy(radiation_tag_release_total, radiation_tag_release_local,
         sizeof(radiation_tag_release_total));
#endif
}

/**
 * @brief Print the HII tag releases of the run when a step added some.
 * Rank 0 only.
 */
void radiation_tag_release_report(void) {

  static const char *const cause_names[radiation_tag_release_cause_count] = {
      "heated", "expired while held", "expired rate-coupled"};

  for (int i = 0; i < radiation_tag_release_cause_count; i++) {
    const double added =
        radiation_tag_release_total[i] - radiation_tag_release_last_report[i];
    if (added > 0.)
      message("HII tag releases, %s: %.0f cumulative (+%.0f this step).",
              cause_names[i], radiation_tag_release_total[i], added);
  }
  memcpy(radiation_tag_release_last_report, radiation_tag_release_total,
         sizeof(radiation_tag_release_last_report));
}
#endif /* SWIFT_DEBUG_CHECKS */

#endif /* GEAR_SUBGRID_RADIATION_HII */

/**
 * @brief Zero a #spart's radiation output, for when no radiation table is
 * loaded (#radiation.is_active = 0).
 *
 * The zero-pointered tables must not be read, and n_HII_pixels=0 would divide
 * by zero in radiation_set_ionizing_photon_rate().
 *
 * @param sp The star to zero.
 */
__attribute__((always_inline)) INLINE void radiation_zero_spart_output(
    struct spart *sp) {
  radiation_set_star_bolometric_luminosity(sp, 0.f);
  radiation_set_star_mean_excess_photon_energy_HI(sp, 0.f);

  for (int moment = 0; moment < ISRF_MOMENT_COUNT; moment++)
    radiation_set_star_band_luminosity(sp, (enum radiation_isrf_moment)moment,
                                       0.);

  radiation_set_star_effective_temperature(sp, 0.f);
  radiation_set_ionizing_photon_rate(sp, 0.0, 1);
}

#ifdef GEAR_SUBGRID_RADIATION_ISRF

/**
 * @brief Clear #part::feedback_data.is_illuminated_ISRF once its illumination
 * window has lapsed. Called once per step per particle (feedback_reset_part).
 *
 * With LW/PE propagation off, the band u values are also zeroed: nothing else
 * decays them. With propagation on, the packet transport rewrites them every
 * step.
 *
 * @param p The particle.
 * @param e The #engine.
 */
__attribute__((always_inline)) INLINE void
radiation_reset_part_ISRF_illumination_tag(struct part *p,
                                           const struct engine *e) {
  if (!p->feedback_data.is_illuminated_ISRF) return;
  if (e->ti_current < p->feedback_data.ISRF_illumination_end_ti) return;

  p->feedback_data.is_illuminated_ISRF = 0;

  if (!e->feedback_props->ISRF_propagation) {
    for (int moment = 0; moment < ISRF_MOMENT_COUNT; moment++)
      p->feedback_data.isrf_moment[moment].u = 0.f;
    p->feedback_data.LW_dissociating_u = 0.;
  }
}

/**
 * @brief Clamp a quantity about to reach Grackle to be non-negative, with a
 * throttled warning.
 *
 * The propagated PE/LW energy can undershoot below zero, and a negative flux
 * would act as spurious cooling or dissociation in Grackle. This masks the
 * undershoot at the interface, it does not fix it.
 *
 * @param name Human-readable name of the quantity, for the warning message.
 * @param value The value about to be sent to Grackle.
 * @param count Running clamp-event count for this quantity (updated).
 * @param worst Most negative value seen for this quantity so far (updated).
 * @return value, or 0 if value was negative.
 */
static double radiation_clamp_nonnegative_for_grackle(const char *name,
                                                      double value,
                                                      volatile long long *count,
                                                      volatile double *worst) {

  if (value >= 0.) return value;

  atomic_min_d(worst, value);
  const long long n = atomic_add(count, 1LL) + 1LL;

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
  message("Clamped negative %s = %g to 0 before passing it to Grackle.", name,
          value);
#endif

  if (n <= RADIATION_NEGATIVE_CLAMP_WARN_LIMIT ||
      n % RADIATION_NEGATIVE_CLAMP_SUMMARY_INTERVAL == 0) {
    warning(
        "Clamped %lld negative %s value(s) reaching Grackle to zero so far "
        "this run (this occurrence: %g, worst seen: %g). A negative flux is "
        "unphysical; it indicates an undershoot in the LW/PE propagation "
        "scheme that this clamp only masks at the Grackle interface.",
        n, name, value, *worst);
  }

  return 0.;
}

/*! Moment names for the clamp warnings, indexed by #radiation_isrf_moment. */
static const char *const radiation_isrf_moment_clamp_name[] = {
    "PE-band specific energy", "LW-band specific energy",
    "LW-band photon-number specific energy"};
_Static_assert(sizeof(radiation_isrf_moment_clamp_name) /
                       sizeof(radiation_isrf_moment_clamp_name[0]) ==
                   ISRF_MOMENT_COUNT,
               "radiation_isrf_moment_clamp_name needs one initialiser per "
               "ISRF_MOMENT_COUNT entry.");

/**
 * @brief Fetch one ISRF band's specific energy, clamped to be non-negative.
 *
 * Each band is clamped before any sum, so a negative LW energy cannot cancel
 * a positive PE energy unnoticed. The count is per band read, not per
 * particle. The stored value is unchanged. A non-finite value stops the run.
 *
 * @param p The particle.
 * @param moment The moment to read (#radiation_isrf_moment).
 * @return The band's specific energy, or 0 if it was negative.
 */
static double radiation_get_band_u_nonnegative(const struct part *p,
                                               const int moment) {

  static volatile long long band_clamp_count[ISRF_MOMENT_COUNT] = {0};
  static volatile double band_clamp_worst[ISRF_MOMENT_COUNT] = {0.};

  /* A NaN passes the clamp below under -ffast-math: test the bit pattern. */
  if (!radiation_double_is_finite(&p->feedback_data.isrf_moment[moment].u))
    error("Non-finite %s for particle id=%lld.",
          radiation_isrf_moment_clamp_name[moment], p->id);

  return radiation_clamp_nonnegative_for_grackle(
      radiation_isrf_moment_clamp_name[moment],
      (double)p->feedback_data.isrf_moment[moment].u, &band_clamp_count[moment],
      &band_clamp_worst[moment]);
}

/**
 * @brief Local ISRF strength in Habing units: G0 = c*rho*u /
 * #RADIATION_HABING_FLUX_CGS, with u the PE+LW specific energy.
 *
 * Feeds Grackle's isrf_habing array. Zero for a particle never illuminated.
 *
 * Each band is clamped to be non-negative before the sum, so an undershot band
 * cannot cancel the other (#radiation_get_band_u_nonnegative).
 *
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @param p The particle.
 * @return G0, dimensionless (Habing units), never negative.
 */
double radiation_get_part_isrf_habing(const struct phys_const *phys_const,
                                      const struct unit_system *us,
                                      const struct cosmology *cosmo,
                                      const struct part *p) {

  const double rho = hydro_get_physical_density(p, cosmo);
  const double u_sum = radiation_get_band_u_nonnegative(p, ISRF_MOMENT_PE) +
                       radiation_get_band_u_nonnegative(p, ISRF_MOMENT_LW);
  const double flux = phys_const->const_speed_light_c * rho * u_sum;
  const double flux_cgs =
      flux *
      units_cgs_conversion_factor(us, UNIT_CONV_ENERGY_FLUX_PER_UNIT_SURFACE);

  static volatile long long isrf_habing_clamp_count = 0;
  static volatile double isrf_habing_clamp_worst = 0.;

  return radiation_clamp_nonnegative_for_grackle(
      "ISRF Habing flux", flux_cgs / RADIATION_HABING_FLUX_CGS,
      &isrf_habing_clamp_count, &isrf_habing_clamp_worst);
}

/**
 * @brief H2 photodissociation rate from a Lyman-Werner specific energy:
 * k_diss = (sigma_H2 / E_LW) * c * rho * u. The energy is the whole LW band or
 * only its dissociating part.
 *
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param rho Physical gas density.
 * @param u_LW Specific energy in the LW band or its dissociating part.
 * @return H2 photodissociation rate, internal 1/time, not clamped.
 */
static double radiation_LW_dissociation_rate_from_specific_energy(
    const struct phys_const *phys_const, const struct unit_system *us,
    const double rho, const double u_LW) {

  const double flux_LW = phys_const->const_speed_light_c * rho * u_LW;
  const double flux_LW_cgs =
      flux_LW *
      units_cgs_conversion_factor(us, UNIT_CONV_ENERGY_FLUX_PER_UNIT_SURFACE);

  const double k_diss_cgs = RADIATION_SIGMA_H2_OVER_E_LW_CGS * flux_LW_cgs;
  return k_diss_cgs / units_cgs_conversion_factor(us, UNIT_CONV_INV_TIME);
}

/**
 * @brief H2 Lyman-Werner photodissociation rate from this #part's LW-band
 * specific energy: k_diss = (sigma_H2 / E_LW) * energy flux.
 *
 * Only the quotient is constrained, so it is read from
 * #RADIATION_SIGMA_H2_OVER_E_LW_CGS. The mean LW photon energy of the table
 * is only reported at start-up. Feeds Grackle's RT_H2_dissociation_rate
 * (COOLING_NETWORK > 1 only). The band and the rate are both clamped to
 * be non-negative.
 *
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @param p The particle.
 * @return H2 photodissociation rate, internal 1/time, never negative.
 */
double radiation_get_part_LW_dissociation_rate_internal(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct part *p) {

  const double rho = hydro_get_physical_density(p, cosmo);
  const double u_LW = radiation_get_band_u_nonnegative(p, ISRF_MOMENT_LW);
  const double k_diss = radiation_LW_dissociation_rate_from_specific_energy(
      phys_const, us, rho, u_LW);

  static volatile long long lw_dissociation_clamp_count = 0;
  static volatile double lw_dissociation_clamp_worst = 0.;

  return radiation_clamp_nonnegative_for_grackle(
      "LW photodissociation rate", k_diss, &lw_dissociation_clamp_count,
      &lw_dissociation_clamp_worst);
}

/**
 * @brief H2 Lyman-Werner photodissociation rate of a particle with the
 * transported H2 column or the population factor: the rate of
 * #radiation_get_part_LW_dissociation_rate_internal
 * with the dissociating specific energy in place of the LW-band specific
 * energy.
 *
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @param p The particle.
 * @return H2 photodissociation rate, internal 1/time, never negative.
 */
double radiation_get_part_LW_dissociation_rate_with_dissociating_internal(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct part *p) {

  static volatile long long dissociating_clamp_count = 0;
  static volatile double dissociating_clamp_worst = 0.;

  const double rho = hydro_get_physical_density(p, cosmo);
  const double u_LW = radiation_clamp_nonnegative_for_grackle(
      "LW dissociating specific energy", p->feedback_data.LW_dissociating_u,
      &dissociating_clamp_count, &dissociating_clamp_worst);
  const double k_diss = radiation_LW_dissociation_rate_from_specific_energy(
      phys_const, us, rho, u_LW);

  static volatile long long lw_dissociation_clamp_count = 0;
  static volatile double lw_dissociation_clamp_worst = 0.;

  return radiation_clamp_nonnegative_for_grackle(
      "LW photodissociation rate with H2 lines", k_diss,
      &lw_dissociation_clamp_count, &lw_dissociation_clamp_worst);
}

#endif /* GEAR_SUBGRID_RADIATION_ISRF */
