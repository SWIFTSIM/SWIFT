/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2016 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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
 * @file src/cooling/geajay/cooling.c
 * @brief Cooling using the geajay library.
 */

#include <config.h>

/* Include header */
#include "cooling.h"

/* Some standard headers. */
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* The geajay library itself */
#include <geajay.h>
#include <geajay_cosmic_ray.h>
#include <geajay_message.h>
#include <geajay_options.h>
#include <geajay_particle.h>

/* Local includes. */
#include "../cooling_catch_up.h"
#include "atomic.h"
#include "chemistry.h"
#include "cooling_io.h"
#include "engine.h"
#include "entropy_floor.h"
#include "error.h"
#include "hydro.h"
#include "parser.h"
#include "part.h"
#include "physical_constants.h"
#include "units.h"

#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV
#include "../../feedback/GEAR/radiation.h"
#endif

/* TODO: Move these to cooling.h */
geajay_float cooling_new_energy(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_properties,
    const struct pressure_floor_props *pressure_floor,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double dt, double dt_therm, double time);

double cooling_get_physical_density(
    const struct part *p, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling);

/*! geajay solves on this rank that failed after every retry since the last
 * report. Each kept the particle's previous state. */
static long long cooling_geajay_failed_solves = 0;

/*! The failed solves among them that stopped on a species that became NaN or
 * infinite (reason GEAJAY_PARTICLE_SPECIES_NOT_FINITE). */
static long long cooling_geajay_not_finite_solves = 0;

/*! geajay solves on this rank that failed once and then succeeded in a
 * retry since the last report. */
static long long cooling_geajay_recovered_solves = 0;

/*! geajay solves on this rank that ended with the accuracy bound exceeded
 * (GEAJAY_FLAG_ACCURACY_BOUND_EXCEEDED) since the last report. The solve
 * succeeded and its result is stored. */
static long long cooling_geajay_accuracy_bound_solves = 0;

/*! geajay solves on this rank that ended with the dust-temperature solve not
 * converged (GEAJAY_FLAG_DUST_NOT_CONVERGED) since the last report. The solve
 * continued with its best estimate of the dust temperature and its result is
 * stored. */
static long long cooling_geajay_dust_not_converged_solves = 0;

/*! geajay solves on this rank that ended with the metal density above the gas
 * density (GEAJAY_FLAG_METAL_ABOVE_DENSITY) since the last report. */
static long long cooling_geajay_metal_above_density_solves = 0;

/*! Set by the first particle above the density range of the Cloudy table. */
static int cooling_geajay_table_edge_warned = 0;

/*! Dust-to-gas ratio of the dust cross-sections (Pollack et al. 1994, the
 * Grackle default local_dust_to_gas_ratio). */
#define COOLING_GEAJAY_REFERENCE_DUST_TO_GAS_RATIO 0.009387

/*! 1 when a dust switch reads the dust-to-gas ratio, for the snapshot field. */
static int cooling_geajay_dust_to_gas_ratio_on = 0;

/**
 * @brief Does the snapshot hold the dust-to-gas ratio?
 *
 * @return 1 when a dust switch or the per_band dust attenuation is on, 0
 * otherwise.
 */
int cooling_with_dust_to_gas_ratio(void) {
  return cooling_geajay_dust_to_gas_ratio_on;
}

/**
 * @brief Dust-to-gas mass ratio of a particle for the dust law of the run.
 *
 * It is computed from the metal mass fraction of the particle, as the dust
 * attenuation of the backgrounds does. Nothing is stored.
 *
 * @param cooling The #cooling_function_data.
 * @param p The #part.
 * @return The ratio of dust mass to gas mass, 0 without a dust switch.
 */
double cooling_get_dust_to_gas_ratio(
    const struct cooling_function_data *cooling, const struct part *p) {
  if (!cooling_geajay_dust_to_gas_ratio_on) return 0.;
  return cooling_attenuation_dust_to_gas_ratio(
      cooling,
      max(chemistry_get_total_metal_mass_fraction_for_cooling(p), 0.f));
}

/*! 1 when the run has cosmic rays, for the snapshot fields. */
static int cooling_geajay_cosmic_rays_on = 0;

/*! 1 when the cosmic-ray input is the energy density, for the snapshot units.
 */
static int cooling_geajay_cosmic_ray_energy_density = 0;

/**
 * @brief Does the run have cosmic rays?
 *
 * @return 1 with GeajayCooling:cosmic_rays on, 0 otherwise.
 */
int cooling_with_cosmic_rays(void) { return cooling_geajay_cosmic_rays_on; }

/**
 * @brief Is the cosmic-ray input of the run the energy density?
 *
 * @return 1 with GeajayCooling:cosmic_ray_input energy_density, 0 otherwise.
 */
int cooling_cosmic_ray_input_is_energy_density(void) {
  return cooling_geajay_cosmic_ray_energy_density;
}

/*! 1 when the cosmic-ray source is per_particle. */
static int cooling_geajay_cosmic_ray_per_particle = 0;

/*! 1 when the cosmic-ray source is fire2. */
static int cooling_geajay_cosmic_ray_fire2 = 0;

/**
 * @brief Does the run compute the cosmic-ray value from the local n_H?
 *
 * @return 1 with GeajayCooling:cosmic_ray_source fire2, 0 otherwise.
 */
int cooling_cosmic_ray_source_is_fire2(void) {
  return cooling_geajay_cosmic_ray_fire2;
}

/**
 * @brief Does the run store a cosmic-ray energy density in each particle?
 *
 * @return 1 with GeajayCooling:cosmic_ray_source per_particle, 0 otherwise.
 */
int cooling_cosmic_ray_source_is_per_particle(void) {
  return cooling_geajay_cosmic_ray_per_particle;
}

/**
 * @brief Set the cosmic-ray energy density stored in a particle.
 *
 * For the module that injects cosmic rays, e.g. supernova feedback: it sets
 * the new density, and takes out of it the energy that the cooling used (see
 * cooling_get_cosmic_ray_energy_loss_rate()). The cooling reads the value at
 * its next solve and never changes it. Stops the run when the source is not
 * per_particle: the value would be ignored.
 *
 * @param xp Pointer to the particle extra data.
 * @param energy_density The energy density, proper, eV cm^-3, finite and >= 0.
 */
void cooling_set_cosmic_ray_energy_density(struct xpart *xp,
                                           const double energy_density) {
#if COOLING_GEAJAY_MODE >= 1
  if (!cooling_geajay_cosmic_ray_per_particle)
    error(
        "A cosmic-ray energy density is set, but "
        "GeajayCooling:cosmic_ray_source is not per_particle.");
  if (!(energy_density >= 0.) || energy_density > FLT_MAX)
    error(
        "The cosmic-ray energy density must be >= 0 and fit in a float, got "
        "%e.",
        energy_density);
  xp->cooling_data.cosmic_ray_value = (float)energy_density;
#else
  error("GeajayCooling has no cosmic rays without a species network.");
#endif
}

/**
 * @brief Get the cosmic-ray energy density stored in a particle.
 *
 * @param xp Pointer to the particle extra data.
 * @return The energy density, proper, eV cm^-3; 0 until it is set.
 */
double cooling_get_cosmic_ray_energy_density(const struct xpart *xp) {
#if COOLING_GEAJAY_MODE >= 1
  return xp->cooling_data.cosmic_ray_value;
#else
  return 0.;
#endif
}

static int cooling_stored_value_is_valid(const float *x, const int positive);

/**
 * @brief Get the energy loss rate of the cosmic rays in the last solve of a
 * particle.
 *
 * The cooling does not take this energy out of the stored density. The
 * injector multiplies the rate by its time-step and depletes the density.
 *
 * @param xp Pointer to the particle extra data.
 * @return The rate, proper, eV cm^-3 s^-1, averaged over the step; 0 before
 * the first solve, with an input other than energy_density and after a failed
 * solve, which skips the step. The snapshot field keeps the NaN of a failed
 * solve.
 */
double cooling_get_cosmic_ray_energy_loss_rate(const struct xpart *xp) {
#if COOLING_GEAJAY_MODE >= 1
  if (!cooling_stored_value_is_valid(
          &xp->cooling_data.cosmic_ray_energy_loss_rate, /*positive=*/0))
    return 0.;
  return xp->cooling_data.cosmic_ray_energy_loss_rate;
#else
  return 0.;
#endif
}

/**
 * @brief Number of energy rate channels of the run.
 *
 * @return GEAJAY_RATE_NCHANNELS, or GEAJAY_RATE_NCHANNELS_COSMIC_RAY with
 * cosmic rays.
 */
int cooling_rate_channel_count(void) {
  return cooling_geajay_cosmic_rays_on ? GEAJAY_RATE_NCHANNELS_COSMIC_RAY
                                       : GEAJAY_RATE_NCHANNELS;
}

/**
 * @brief Name of an energy rate channel of the run.
 *
 * @param channel The channel, below cooling_rate_channel_count().
 * @return Its static name.
 */
const char *cooling_rate_channel_name(const int channel) {
  return channel < GEAJAY_RATE_NCHANNELS
             ? geajay_rate_channel_name(channel)
             : geajay_cosmic_ray_rate_channel_name(channel);
}

/**
 * @brief Return the number of geajay solves on this rank that ended with the
 * accuracy bound exceeded since the last call, and reset it to zero.
 *
 * @return The number of solves.
 */
long long cooling_pop_geajay_accuracy_bound_count(void) {
  return atomic_swap(&cooling_geajay_accuracy_bound_solves, 0);
}

/**
 * @brief Return the numbers of geajay solves on this rank that ended with the
 * dust-temperature solve not converged and with the metal density above the
 * gas density since the last call, and reset both to zero.
 *
 * @param dust_not_converged (return) Solves whose dust temperature did not
 * converge.
 * @param metal_above_density (return) Solves with the metal density above the
 * gas density.
 */
static void cooling_pop_geajay_dust_flag_counts(
    long long *dust_not_converged, long long *metal_above_density) {
  *dust_not_converged =
      atomic_swap(&cooling_geajay_dust_not_converged_solves, 0);
  *metal_above_density =
      atomic_swap(&cooling_geajay_metal_above_density_solves, 0);
}

/**
 * @brief Count the warnings that a solve reports in its status flags: the
 * accuracy bound exceeded, the dust temperature not converged and the metal
 * density above the gas density.
 *
 * @param p The particle.
 * @param status What happened in the solve.
 */
static void cooling_count_solve_flags(const struct part *p,
                                      const geajay_particle_status *status) {
  if (status->flags & GEAJAY_FLAG_DUST_NOT_CONVERGED)
    atomic_inc(&cooling_geajay_dust_not_converged_solves);
  if (status->flags & GEAJAY_FLAG_METAL_ABOVE_DENSITY)
    atomic_inc(&cooling_geajay_metal_above_density_solves);
  if (!(status->flags & GEAJAY_FLAG_ACCURACY_BOUND_EXCEEDED)) return;
  atomic_inc(&cooling_geajay_accuracy_bound_solves);
#ifdef SWIFT_DEBUG_CHECKS
  message(
      "Particle %lld: the geajay solve ended with the accuracy bound exceeded.",
      p->id);
#else
  (void)p;
#endif
}

/**
 * @brief Return the numbers of failed and of recovered geajay solves on this
 * rank since the last call, and reset both to zero.
 *
 * @param failed (return) Solves that kept the particle's previous state.
 * @param not_finite (return) The failed solves that stopped on a species that
 * is not finite.
 * @param recovered (return) Solves that succeeded in a retry.
 */
void cooling_pop_geajay_solve_failure_counts(long long *failed,
                                             long long *not_finite,
                                             long long *recovered) {
  *failed = atomic_swap(&cooling_geajay_failed_solves, 0);
  *not_finite = atomic_swap(&cooling_geajay_not_finite_solves, 0);
  *recovered = atomic_swap(&cooling_geajay_recovered_solves, 0);
}

/**
 * @brief Test that a stored value is finite and, optionally, strictly
 * positive, from its IEEE-754 bits.
 *
 * -ffast-math marks a float parameter passed by value nofpclass(nan inf),
 * making the bit test legally foldable even in a noinline function; a
 * pointer to the stored field carries no such annotation.
 *
 * @param x Pointer to the stored value.
 * @param positive Also require *x > 0.
 * @return 1 if the test passes, 0 otherwise.
 */
__attribute__((noinline)) static int cooling_stored_value_is_valid(
    const float *x, const int positive) {
  uint32_t bits;
  memcpy(&bits, x, sizeof(bits));
  if (((bits >> 23) & 0xffU) == 0xffU) return 0;
  if (!positive) return 1;
  return (bits >> 31) == 0 && bits != 0;
}

/**
 * @brief Record the time when cooling was switched off for a particle.
 *
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 * @param time The time when the cooling was switched off.
 */
INLINE void cooling_set_part_time_cooling_off(struct part *p, struct xpart *xp,
                                              const double time) {
  xp->cooling_data.time_last_event = time;
}

/**
 * @brief Common operations performed on the cooling function at a
 * given time-step or redshift.
 *
 * @param phys_const The #phys_const.
 * @param cosmo The current cosmological model.
 * @param pressure_floor Properties of the pressure floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param s The #space containing all the particles.
 * @param time The current system time
 */
void cooling_update(const struct phys_const *phys_const,
                    const struct cosmology *cosmo,
                    const struct pressure_floor_props *pressure_floor,
                    struct cooling_function_data *cooling, struct space *s,
                    const double time) {
  /* cosmology_init_no_cosmo sets H0 to 0, cosmology_init sets it above 0 */
  if (cosmo->H0 > 0. && cooling->redshift != -1)
    error(
        "GeajayCooling:redshift is %g, but the run has cosmology. A fixed "
        "redshift replaces the scale factor, so the UV background and the CMB "
        "would not follow the expansion. Set GeajayCooling:redshift to -1.",
        cooling->redshift);

  /* set current time */
  if (cooling->redshift == -1)
    cooling->units.a_value = cosmo->a;
  else
    cooling->units.a_value = 1. / (1. + cooling->redshift);

  if (geajay_context_update(cooling->context, &cooling->units) == GEAJAY_FAIL)
    error("Error in geajay_context_update.");
  if (cooling->sink_context != NULL &&
      geajay_context_update(cooling->sink_context, &cooling->units) ==
          GEAJAY_FAIL)
    error("Error in geajay_context_update of the sink context.");

  if (s != NULL) {
    cooling->ti_current = s->e->ti_current;
    cooling->time_base = s->e->time_base;
    cooling->with_cosmology = (s->e->policy & engine_policy_cosmology);
  }

  /* Report the geajay failures of the previous step */
  long long failed, not_finite, recovered;
  cooling_pop_geajay_solve_failure_counts(&failed, &not_finite, &recovered);
  if (failed > 0 || recovered > 0)
    message(
        "geajay solves in the previous step: %lld failed (particles kept "
        "their previous state; %lld of them on a species that became NaN or "
        "infinite), %lld recovered by retrying.",
        failed, not_finite, recovered);

  const long long accuracy_bound = cooling_pop_geajay_accuracy_bound_count();
  if (accuracy_bound > 0)
    message(
        "geajay solves in the previous step that ended with the accuracy "
        "bound exceeded: %lld (the results are stored).",
        accuracy_bound);

  long long dust_not_converged, metal_above_density;
  cooling_pop_geajay_dust_flag_counts(&dust_not_converged,
                                      &metal_above_density);
  if (dust_not_converged > 0 || metal_above_density > 0)
    message(
        "geajay solves in the previous step with a warning in the status: "
        "%lld with the dust temperature not converged (the best estimate was "
        "used), %lld with the metal density above the gas density (the "
        "results are stored).",
        dust_not_converged, metal_above_density);
}

/**
 * @brief Print the chemical network
 *
 * @param xp The #xpart to print
 */
void cooling_print_fractions(const struct xpart *restrict xp) {

  const struct cooling_xpart_data tmp = xp->cooling_data;
#if COOLING_GEAJAY_MODE > 0
  message("HI %g, HII %g, HeI %g, HeII %g, HeIII %g, e %g", tmp.HI_frac,
          tmp.HII_frac, tmp.HeI_frac, tmp.HeII_frac, tmp.HeIII_frac,
          tmp.e_frac);
#endif

#if COOLING_GEAJAY_MODE > 1
  message("HM %g, H2I %g, H2II %g", tmp.HM_frac, tmp.H2I_frac, tmp.H2II_frac);
#endif

#if COOLING_GEAJAY_MODE > 2
  message("DI %g, DII %g, HDI %g", tmp.DI_frac, tmp.DII_frac, tmp.HDI_frac);
#endif

#if COOLING_GEAJAY_MODE > 3
  message("DM %g, HDII %g, HeHII %g", tmp.DM_frac, tmp.HDII_frac,
          tmp.HeHII_frac);
#endif
  message("Metal: %g", tmp.metal_frac);
}

/**
 * @brief Check if the difference of a given field is lower than limit
 *
 * @param xp First #xpart
 * @param old Second #xpart
 * @param field The field to check
 * @param limit Difference limit
 *
 * @return 0 if diff > limit
 */
#define cooling_check_field(xp, old, field, limit)                \
  ({                                                              \
    float tmp = xp->cooling_data.field - old->cooling_data.field; \
    tmp = fabs(tmp) / xp->cooling_data.field;                     \
    if (tmp > limit) return 0;                                    \
  })

/**
 * @brief Check if difference between two particles is lower than a given value
 *
 * @param xp One of the #xpart
 * @param old The other #xpart
 * @param limit The difference limit
 */
int cooling_converged(const struct xpart *restrict xp,
                      const struct xpart *restrict old, const float limit) {

#if COOLING_GEAJAY_MODE > 0
  cooling_check_field(xp, old, HI_frac, limit);
  cooling_check_field(xp, old, HII_frac, limit);
  cooling_check_field(xp, old, HeI_frac, limit);
  cooling_check_field(xp, old, HeII_frac, limit);
  cooling_check_field(xp, old, HeIII_frac, limit);
  cooling_check_field(xp, old, e_frac, limit);
#endif
#if COOLING_GEAJAY_MODE > 1
  cooling_check_field(xp, old, HM_frac, limit);
  cooling_check_field(xp, old, H2I_frac, limit);
  cooling_check_field(xp, old, H2II_frac, limit);
#endif

#if COOLING_GEAJAY_MODE > 2
  cooling_check_field(xp, old, DI_frac, limit);
  cooling_check_field(xp, old, DII_frac, limit);
  cooling_check_field(xp, old, HDI_frac, limit);
#endif

#if COOLING_GEAJAY_MODE > 3
  cooling_check_field(xp, old, DM_frac, limit);
  cooling_check_field(xp, old, HDII_frac, limit);
  cooling_check_field(xp, old, HeHII_frac, limit);
#endif

  return 1;
}

/**
 * @brief Number of H nuclei per H nucleus of the gas that the initial ratios
 * place in the species other than HI and HII.
 *
 * The initial ratios are number ratios to the H nuclei: H2 and H2+ hold two,
 * H-, HD, HD+ and HeH+ one each.
 *
 * @param cooling The cooling properties.
 */
static double cooling_initial_h_in_other_species(
    const struct cooling_function_data *cooling) {

  double h = 0.;
#if COOLING_GEAJAY_MODE >= 2
  if (cooling->initial_hm_to_h_ratio >= 0.f)
    h += cooling->initial_hm_to_h_ratio;
  if (cooling->initial_h2i_to_h_ratio >= 0.f)
    h += 2. * cooling->initial_h2i_to_h_ratio;
  if (cooling->initial_h2ii_to_h_ratio >= 0.f)
    h += 2. * cooling->initial_h2ii_to_h_ratio;
#endif
#if COOLING_GEAJAY_MODE >= 3
  if (cooling->initial_hdi_to_h_ratio >= 0.f)
    h += cooling->initial_hdi_to_h_ratio;
#endif
#if COOLING_GEAJAY_MODE >= 4
  if (cooling->initial_hdii_to_h_ratio >= 0.f)
    h += cooling->initial_hdii_to_h_ratio;
  if (cooling->initial_hehii_to_h_ratio >= 0.f)
    h += cooling->initial_hehii_to_h_ratio;
#endif
  return h;
}

/**
 * @brief Stop if the initial species hold more H nuclei than the gas has.
 *
 * @param cooling The cooling properties.
 */
static void cooling_check_initial_hydrogen(
    const struct cooling_function_data *cooling) {

  const double h_in_hii = cooling->initial_hii_to_h_ratio >= 0.f
                              ? cooling->initial_hii_to_h_ratio
                              : 0.;
  const double h_in_other = cooling_initial_h_in_other_species(cooling);
  if (h_in_hii + h_in_other <= 1. + 1e-6) return;

  error(
      "The initial species ratios hold more hydrogen than the gas has. The "
      "ratios are numbers per H nucleus: HII holds %.9g of the H nuclei, and "
      "H-, H2 (counted twice), H2+, HD, HD+ and HeH+ together %.9g, which is "
      "%.9g > 1. Lower initial_hii_to_h_ratio, initial_hm_to_h_ratio, "
      "initial_h2i_to_h_ratio, initial_h2ii_to_h_ratio, "
      "initial_hdi_to_h_ratio, "
      "initial_hdii_to_h_ratio or initial_hehii_to_h_ratio (GeajayCooling:).",
      h_in_hii, h_in_other, h_in_hii + h_in_other);
}

/**
 * @brief Number of He nuclei per H nucleus of the gas that the initial ratios
 * place in the species other than HeI.
 *
 * HeII, HeIII and HeH+ hold one He nucleus each.
 *
 * @param cooling The cooling properties.
 */
static double cooling_initial_he_in_other_species(
    const struct cooling_function_data *cooling) {

  double he = 0.;
  if (cooling->initial_heii_to_h_ratio >= 0.f)
    he += cooling->initial_heii_to_h_ratio;
  if (cooling->initial_heiii_to_h_ratio >= 0.f)
    he += cooling->initial_heiii_to_h_ratio;
#if COOLING_GEAJAY_MODE >= 4
  if (cooling->initial_hehii_to_h_ratio >= 0.f)
    he += cooling->initial_hehii_to_h_ratio;
#endif
  return he;
}

/**
 * @brief Stop if the initial species hold more He nuclei than the gas has,
 * with the helium I ratio unset.
 *
 * An unset initial_hei_to_h_ratio makes HeI take the He nuclei that the other
 * species do not hold. Needs the hydrogen mass fraction that geajay resolved.
 *
 * @param cooling The cooling properties.
 */
static void cooling_check_initial_helium(
    const struct cooling_function_data *cooling) {

  if (cooling->initial_hei_to_h_ratio >= 0.f) return;

  const double he_in_other = cooling_initial_he_in_other_species(cooling);
  const double X = cooling->HydrogenFractionByMass;
  const double he_per_h = (1. - X) / (4. * X);
  if (he_in_other <= he_per_h * (1. + 1e-6)) return;

  error(
      "The initial helium ratios hold more helium than the gas has. The "
      "ratios are numbers per H nucleus: HeII, HeIII and HeH+ together hold "
      "%.9g He nuclei per H nucleus, and the gas has %.9g with the hydrogen "
      "mass fraction %.9g. Lower initial_heii_to_h_ratio, "
      "initial_heiii_to_h_ratio or initial_hehii_to_h_ratio (GeajayCooling:), "
      "or set initial_hei_to_h_ratio.",
      he_in_other, he_per_h, X);
}

/**
 * @brief Compute equilibrium fraction
 *
 * @param phys_const The #phys_const.
 * @param us The #unit_system.
 * @param hydro_properties The #hydro_props.
 * @param cosmo The #cosmology
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
void cooling_compute_equilibrium(const struct phys_const *phys_const,
                                 const struct unit_system *us,
                                 const struct hydro_props *hydro_properties,
                                 const struct cosmology *cosmo,
                                 const struct cooling_function_data *cooling,
                                 const struct part *p, struct xpart *xp) {

  return;
}

/**
 * @brief Sets the cooling properties of the (x-)particles to a valid start
 * state.
 *
 * @param phys_const The #phys_const.
 * @param us The #unit_system.
 * @param hydro_props The #hydro_props.
 * @param cosmo The #cosmology.
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
void cooling_first_init_part(const struct phys_const *phys_const,
                             const struct unit_system *us,
                             const struct hydro_props *hydro_props,
                             const struct cosmology *cosmo,
                             const struct cooling_function_data *cooling,
                             const struct part *p, struct xpart *xp) {

  xp->cooling_data.radiated_energy = 0.f;
  xp->cooling_data.time_last_event = -cooling->thermal_time;

#if COOLING_GEAJAY_MODE >= 1
  geajay_float zero = 1.e-20;

  /* NOTE: if the ratio with respect to hydrogen is given, use it. Instead,
   * we assume neutral gas.
   * A better determination of the abundances can be done in
   * cooling_post_init_part */

  /* Compute nH (formally divided by the gas density and assuming the proton
   * mass to be one) */
  const int has_context = (cooling->context != NULL);
  const double nH =
      has_context ? cooling->chemistry_data.HydrogenFractionByMass : 1.;

  /* Compute nHe (formally divided by the gas density and assuming the proton
   * mass to be one) */
  const double nHe =
      has_context ? (1. - cooling->chemistry_data.HydrogenFractionByMass) / 4.
                  : 0.;

  /* Electron density */
  double ne = zero;

  /* Sum of mass fraction (to test its consistency) */
  double Xtot = 0.f;

  /* primordial chemistry >= 1 */

  /* Hydrogen I: the hydrogen that HII and the other species do not hold */
  double HI_frac = cooling->initial_hii_to_h_ratio >= 0.f
                       ? nH * (1.f - cooling->initial_hii_to_h_ratio)
                       : nH;
  const double h_in_other_species = cooling_initial_h_in_other_species(cooling);
  if (h_in_other_species > 0.) {
    HI_frac -= nH * h_in_other_species;
    /* Round-off only: cooling_check_initial_hydrogen refuses a negative HI */
    if (HI_frac < 0.) HI_frac = 0.;
  }
  xp->cooling_data.HI_frac = HI_frac;

  Xtot += xp->cooling_data.HI_frac;

  /* Hydrogen II */
  if (cooling->initial_hii_to_h_ratio >= 0.f) {
    double nHII = nH * cooling->initial_hii_to_h_ratio;
    xp->cooling_data.HII_frac = nHII;
    ne += nHII;
  } else
    xp->cooling_data.HII_frac = zero;

  Xtot += xp->cooling_data.HII_frac;

  /* Helium I */
  if (cooling->initial_hei_to_h_ratio >= 0.f) {
    double nHeI = nH * cooling->initial_hei_to_h_ratio;
    xp->cooling_data.HeI_frac = nHeI * 4.f;
  } else {
    /* The He nuclei that HeII, HeIII and HeH+ do not hold */
    double nHeI = nHe;
    const double he_in_other_species =
        cooling_initial_he_in_other_species(cooling);
    if (he_in_other_species > 0.) {
      nHeI -= nH * he_in_other_species;
      /* Round-off only: cooling_check_initial_helium refuses a negative HeI */
      if (nHeI < 0.) nHeI = 0.;
    }
    xp->cooling_data.HeI_frac = nHeI * 4.f;
  }

  Xtot += xp->cooling_data.HeI_frac;

  /* Helium II */
  if (cooling->initial_heii_to_h_ratio >= 0.f) {
    double nHeII = nH * cooling->initial_heii_to_h_ratio;
    xp->cooling_data.HeII_frac = nHeII * 4.f;
    ne += nHeII;
  } else
    xp->cooling_data.HeII_frac = zero;

  Xtot += xp->cooling_data.HeII_frac;

  /* Helium III */
  if (cooling->initial_heiii_to_h_ratio >= 0.f) {
    double nHeIII = nH * cooling->initial_heiii_to_h_ratio;
    xp->cooling_data.HeIII_frac = nHeIII * 4.f;
    ne += 2.f * nHeIII;
  } else
    xp->cooling_data.HeIII_frac = zero;

  Xtot += xp->cooling_data.HeIII_frac;

  /* electron mass fraction (multiplied by the proton mass (Grackle convention)
   */
  xp->cooling_data.e_frac = ne;

#endif  // MODE >= 1

#if COOLING_GEAJAY_MODE >= 2
  /* primordial chemistry >= 2 */

  /* Hydrogen- */
  if (cooling->initial_hm_to_h_ratio >= 0.f) {
    double nHM = nH * cooling->initial_hm_to_h_ratio;
    xp->cooling_data.HM_frac = nHM;
    ne -= nHM;
  } else
    xp->cooling_data.HM_frac = zero;

  Xtot += xp->cooling_data.HM_frac;

  /* H2I */
  if (cooling->initial_h2i_to_h_ratio >= 0.f) {
    double nH2I = nH * cooling->initial_h2i_to_h_ratio;
    xp->cooling_data.H2I_frac = nH2I * 2.f;
  } else
    xp->cooling_data.H2I_frac = zero;

  Xtot += xp->cooling_data.H2I_frac;

  /* H2II */
  if (cooling->initial_h2ii_to_h_ratio >= 0.f) {
    double nH2II = nH * cooling->initial_h2ii_to_h_ratio;
    xp->cooling_data.H2II_frac = nH2II * 2.f;
    ne += nH2II;
  } else
    xp->cooling_data.H2II_frac = zero;

  Xtot += xp->cooling_data.H2II_frac;

  /* electron mass fraction (multiplied by the proton mass (Grackle convention)
   */
  xp->cooling_data.e_frac = ne;

#endif  // MODE >= 2

#if COOLING_GEAJAY_MODE >= 3
  /* primordial chemistry >= 3 */

  /* Deuterium I */
  if (cooling->initial_di_to_h_ratio >= 0.f) {
    double nDI = nH * cooling->initial_di_to_h_ratio;
    xp->cooling_data.DI_frac = nDI * 2.f;
  } else {
    xp->cooling_data.DI_frac =
        cooling->chemistry_data.DeuteriumToHydrogenRatio *
        cooling->chemistry_data.HydrogenFractionByMass;
  }

  Xtot += xp->cooling_data.DI_frac;

  /* Deuterium II */
  if (cooling->initial_dii_to_h_ratio >= 0.f) {
    double nDII = nH * cooling->initial_dii_to_h_ratio;
    xp->cooling_data.DII_frac = nDII * 2.f;
    ne += nDII;
  } else
    xp->cooling_data.DII_frac = zero;

  Xtot += xp->cooling_data.DII_frac;

  /* HD I */
  if (cooling->initial_hdi_to_h_ratio >= 0.f) {
    double nHDI = nH * cooling->initial_hdi_to_h_ratio;
    xp->cooling_data.HDI_frac = nHDI * 3.f;
  } else
    xp->cooling_data.HDI_frac = zero;

  Xtot += xp->cooling_data.HDI_frac;

  /* electron mass fraction (multiplied by the proton mass (Grackle convention)
   */
  xp->cooling_data.e_frac = ne;

#endif  // MODE >= 3

#if COOLING_GEAJAY_MODE >= 4
  /* primordial chemistry >= 4 */

  /* Deuterium- */
  if (cooling->initial_dm_to_h_ratio >= 0.f) {
    double nDM = nH * cooling->initial_dm_to_h_ratio;
    xp->cooling_data.DM_frac = nDM * 2.f;
    ne -= nDM;
  } else
    xp->cooling_data.DM_frac = zero;

  Xtot += xp->cooling_data.DM_frac;

  /* HD+ */
  if (cooling->initial_hdii_to_h_ratio >= 0.f) {
    double nHDII = nH * cooling->initial_hdii_to_h_ratio;
    xp->cooling_data.HDII_frac = nHDII * 3.f;
    ne += nHDII;
  } else
    xp->cooling_data.HDII_frac = zero;

  Xtot += xp->cooling_data.HDII_frac;

  /* HeH+ */
  if (cooling->initial_hehii_to_h_ratio >= 0.f) {
    double nHeHII = nH * cooling->initial_hehii_to_h_ratio;
    xp->cooling_data.HeHII_frac = nHeHII * 5.f;
    ne += nHeHII;
  } else
    xp->cooling_data.HeHII_frac = zero;

  Xtot += xp->cooling_data.HeHII_frac;

  /* electron mass fraction (multiplied by the proton mass (Grackle convention)
   */
  xp->cooling_data.e_frac = ne;

#endif  // MODE >= 4

#if COOLING_GEAJAY_MODE >= 1
  /* Consistency check: the species mass fractions accumulated above
     (whichever tiers are compiled in for this COOLING_GEAJAY_MODE) must
     sum to the total gas mass fraction. */
  if (fabs(Xtot - 1.0) > 1e-3)
    error("Got total mass fraction of gas = %.6g", Xtot);

  xp->cooling_data.cosmic_ray_value = 0.f;
  xp->cooling_data.cosmic_ray_energy_loss_rate = 0.f;
#endif  // MODE >= 1
}

/**
 * @brief Sets the cooling properties of the (x-)particles to a valid start
 * state. The function requires the density to be defined and thus must
 * be called after its computation.
 *
 * @param phys_const The #phys_const.
 * @param us The #unit_system.
 * @param hydro_props The #hydro_props.
 * @param cosmo The #cosmology.
 * @param cooling The properties of the cooling function.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 */
void cooling_post_init_part(const struct phys_const *phys_const,
                            const struct unit_system *us,
                            const struct hydro_props *hydro_props,
                            const struct cosmology *cosmo,
                            const struct cooling_function_data *cooling,
                            const struct part *p, struct xpart *xp) {

#if COOLING_GEAJAY_MODE > 0
  /* The function below currently does nothing. Will have to be updated. */
  cooling_compute_equilibrium(phys_const, us, hydro_props, cosmo, cooling, p,
                              xp);
#endif
}

/**
 * @brief Returns the total radiated energy by this particle.
 *
 * @param xp The extended particle data
 */
float cooling_get_radiated_energy(const struct xpart *xp) {

  return xp->cooling_data.radiated_energy;
}

/**
 * @brief Prints the properties of the cooling model to stdout.
 *
 * @param cooling The properties of the cooling function.
 */
void cooling_print_backend(const struct cooling_function_data *cooling) {

  if (engine_rank != 0) {
    return;
  }

  message("Cooling function is 'geajay'.");
  const geajay_version version = geajay_get_version();
  message("geajay version = %s, branch %s, revision %s", version.version,
          version.branch, version.revision);
  message("Using geajay = %i", cooling->chemistry_data.use_grackle);
  message("Chemical network = %i",
          cooling->chemistry_data.primordial_chemistry);
  message(
      "geajay radiation coupling: ISRF %s, photoionization %s, HII rate "
      "coupling %s, network %i; compiled parts: hii %s, isrf %s",
      cooling->with_ISRF ? "on" : "off",
      cooling->with_photoionization ? "on" : "off",
      cooling->HII_couple_ionization_rate ? "on" : "off",
      cooling->chemistry_data.primordial_chemistry,
      RADIATION_COMPILED_HII ? "yes" : "no",
      RADIATION_COMPILED_ISRF ? "yes" : "no");
  message(
      "geajay radiation flags: dust chemistry %i, photoelectric heating %i, "
      "ISRF field %i, RT fields %i, hydrogen-only RT %i",
      cooling->chemistry_data.dust_chemistry,
      cooling->chemistry_data.photoelectric_heating,
      cooling->chemistry_data.use_isrf_field,
      cooling->chemistry_data.use_radiative_transfer,
      cooling->chemistry_data.radiative_transfer_hydrogen_only);
  message("CloudyTable = %s", cooling->cloudy_table);
  if (cooling->fuv_table_depletion_file[0] != '\0')
    message("FUV table depletion file = %s", cooling->fuv_table_depletion_file);
  message("Redshift = %g", cooling->redshift);
  message("UV background = %d", cooling->with_uv_background);
  message("Metal cooling = %i", cooling->chemistry_data.metal_cooling);
  message("Compton X-ray heating = %d",
          cooling->chemistry_data.Compton_xray_heating);
  message("Self Shielding = %i", (int)cooling->uv_self_shielding);
  if (cooling->uv_self_shielding ==
      cooling_uv_self_shielding_HI_HeI_HeII_column) {
    message("Column shielding file = %s", cooling->uv_shielding_table_file);
    message(
        "Column shielding length = %s, factor = %g",
        cooling->uv_shielding_length_method == GEAJAY_UV_SHIELDING_LENGTH_GIVEN
            ? (cooling->uv_shielding_path_in_kernel_radii == 1.0f
                   ? "given, one kernel support radius"
                   : "given, one kernel support diameter")
            : "Jeans",
        cooling->uv_shielding_length_factor);
#ifdef SINK_GEAR
    message("Column shielding length of a sink = its cut-off radius%s",
            cooling->sink_context != NULL ? " (second geajay context)" : "");
#endif
  }
  message(
      "Cloudy table density range = [%g, %g] cm^-3, beyond it the lookup %s",
      cooling->table_density_min_Hpcm3, cooling->table_density_max_Hpcm3,
      cooling->table_density_edge == GEAJAY_TABLE_EDGE_EDGE
          ? "holds the edge value (table_density_edge: edge)"
          : "extrapolates (table_density_edge: extrapolate)");
  message("AGORA CMB temperature floor = %d",
          cooling->agora_cmb_temperature_floor);
  if (cooling->uv_self_shielding ==
      cooling_uv_self_shielding_density_threshold) {
    message("Self Shelding density = %g", cooling->uv_shielding_threshold);
  }

  message("Thermal time = %g", cooling->thermal_time);
  message("Max geajay sub-steps = %d (0 in the parameters: the geajay default)",
          cooling->max_substeps);
  message("geajay retries on failure = %d", cooling->subcycle_on_failure);
  message("geajay energy change limit = %g (0: the geajay default)",
          cooling->energy_change_limit);
  message("geajay cheap energy update = %d (0 explicit, 1 second order)",
          cooling->chemistry_data.cheap_energy_update);
  message("geajay radiative cooling = %d (0: the energy is not updated)",
          cooling->with_radiative_cooling);
  message("geajay solver = %d (0 cheap, 1 accurate)",
          cooling->chemistry_data.solver);
  message("geajay accurate tolerances: relative %g, absolute %g",
          cooling->chemistry_data.accurate_relative_tolerance,
          cooling->chemistry_data.accurate_absolute_tolerance);
  if (cooling->maximal_density > 0.)
    message("Maximal density passed to geajay = %e (internal units)",
            cooling->maximal_density);
  else
    message("Maximal density passed to geajay: none");
  message("Background mode = %s, dust attenuation = %s",
          cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND
              ? "per_band"
              : "grackle",
          cooling->dust_background_attenuation ==
                  GEAJAY_DUST_BACKGROUND_ATTENUATION_PER_BAND
              ? "per_band"
              : "none");
  if (cooling->with_ISRF)
    message(
        "G_0 of the solve = the ISRF field of each particle (isrf_habing = "
        "%g Habing)",
        cooling->isrf_habing);
  else if (cooling->isrf_habing >= 0.)
    message("G_0 of every particle (isrf_habing) = %g Habing",
            cooling->isrf_habing);
  else if (cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND)
    message("G_0 of every particle (isrf_habing) = not read (per_band)");
  else
    message("G_0 of every particle (isrf_habing) = unset");
  if (cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND)
    message(
        "Background models (-1: default): ionising %d, LW %d, G_0 %d (G_0 = "
        "%g); dust cross-sections LW %g cm^2, PE %g cm^2",
        cooling->ionising_background_model, cooling->lw_background_model,
        cooling->isrf_background_model, cooling->isrf_background_habing,
        cooling->dust_cross_section_lw_cgs, cooling->dust_cross_section_pe_cgs);
  if (cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND) {
    const char *main_file = cooling->uv_rates_file[0] != '\0'
                                ? cooling->uv_rates_file
                                : cooling->cloudy_table;
    message("UV rates file = %s", main_file);
    message(
        "Band files: ionising = %s, LW = %s, G_0 = %s",
        cooling->ionising_rates_file[0] != '\0' ? cooling->ionising_rates_file
                                                : main_file,
        cooling->lw_rates_file[0] != '\0' ? cooling->lw_rates_file : main_file,
        cooling->isrf_rates_file[0] != '\0' ? cooling->isrf_rates_file
                                            : main_file);
  }
  const geajay_cosmic_ray_settings *cr = &cooling->cosmic_ray_settings;
  message("Cosmic rays = %s",
          geajay_cosmic_ray_choice_name("cosmic_rays", cr->network));
  if (cr->network != GEAJAY_COSMIC_RAYS_OFF) {
    message("Cosmic-ray input = %s (initial value %g), heating = %s",
            geajay_cosmic_ray_choice_name("cosmic_ray_input", cr->input),
            cooling->cosmic_ray_initial_value,
            geajay_cosmic_ray_choice_name("cosmic_ray_heating", cr->heating));
    message("Cosmic-ray source = %d (0 constant, 1 per_particle, 2 fire2)",
            (int)cooling->cosmic_ray_source);
    if (cooling->cosmic_ray_source == cooling_cosmic_ray_source_fire2)
      message("Cosmic-ray FIRE-2 energy density e_cr = %g eV cm^-3",
              cooling->cosmic_ray_fire2_energy_density);
    if (cr->input == GEAJAY_COSMIC_RAY_INPUT_CONSTANT)
      message("Cosmic-ray constant rate = %g s^-1", cr->constant_rate);
    if (cr->input == GEAJAY_COSMIC_RAY_INPUT_ENERGY_DENSITY)
      message(
          "Cosmic-ray rate per energy density = %g s^-1 / (eV cm^-3), Coulomb "
          "and hadronic loss coefficients = %g, %g cm^3 s^-1",
          cr->rate_per_energy_density, cr->coulomb_loss_coefficient,
          cr->hadronic_loss_coefficient);
    if (cr->heating == GEAJAY_COSMIC_RAY_HEATING_FIXED_ENERGY)
      message("Cosmic-ray heat per ionisation = %g eV",
              cr->heat_per_ionisation);
  }
  message("Specific Heating Rates = %g", cooling->specific_heating_rates);
  message("Volumetric Heating Rates = %g", cooling->volumetric_heating_rates);

  message("chemistry_data.RT_heating_rate = %g", cooling->rt_heating_rate);
  message("chemistry_data.RT_HI_ionization_rate = %g",
          cooling->rt_hi_ionisation_rate);
  message("chemistry_data.RT_HeI_ionization_rate = %g",
          cooling->rt_hei_ionisation_rate);
  message("chemistry_data.RT_HeII_ionization_rate = %g",
          cooling->rt_heii_ionisation_rate);
  message("chemistry_data.RT_H2_dissociation_rate = %g",
          cooling->rt_h2_dissociation_rate);
  message("cooling.initial_hii_to_h_ratio= %g",
          cooling->initial_hii_to_h_ratio);
  message("cooling.initial_hei_to_h_ratio= %g",
          cooling->initial_hei_to_h_ratio);
  message("cooling.initial_heii_to_h_ratio= %g",
          cooling->initial_heii_to_h_ratio);
  message("cooling.initial_heiii_to_h_ratio= %g",
          cooling->initial_heiii_to_h_ratio);
  message("cooling.initial_di_to_h_ratio= %g", cooling->initial_di_to_h_ratio);
  message("cooling.initial_dii_to_h_ratio= %g",
          cooling->initial_dii_to_h_ratio);
  message("cooling.initial_hm_to_h_ratio= %g", cooling->initial_hm_to_h_ratio);
  message("cooling.initial_h2i_to_h_ratio= %g",
          cooling->initial_h2i_to_h_ratio);
  message("cooling.initial_h2ii_to_h_ratio= %g",
          cooling->initial_h2ii_to_h_ratio);
  message("cooling.initial_hdi_to_h_ratio= %g",
          cooling->initial_hdi_to_h_ratio);
  message("Units:");
  message("\tComoving = %i", cooling->units.comoving_coordinates);
  message("\tLength = %g", cooling->units.length_units);
  message("\tDensity = %g", cooling->units.density_units);
  message("\tTime = %g", cooling->units.time_units);
  message("\tScale Factor = %g (units: %g)", cooling->units.a_value,
          cooling->units.a_units);

  message("geajay parameters:");
  message("chemistry_data.use_grackle = %d",
          cooling->chemistry_data.use_grackle);
  message("chemistry_data.with_radiative_cooling %d",
          cooling->chemistry_data.with_radiative_cooling);
  message("chemistry_data.primordial_chemistry = %d",
          cooling->chemistry_data.primordial_chemistry);
  message("chemistry_data.three_body_rate = %d",
          cooling->chemistry_data.three_body_rate);
  message("chemistry_data.cmb_temperature_floor = %d",
          cooling->chemistry_data.cmb_temperature_floor);
  message("chemistry_data.cie_cooling = %d",
          cooling->chemistry_data.cie_cooling);
  message("chemistry_data.dust_chemistry = %d",
          cooling->chemistry_data.dust_chemistry);
  message("chemistry_data.metal_cooling = %d",
          cooling->chemistry_data.metal_cooling);
  message("chemistry_data.UVbackground = %d",
          cooling->chemistry_data.UVbackground);
  message("chemistry_data.CaseBRecombination = %d",
          cooling->chemistry_data.CaseBRecombination);
  message("chemistry_data.grackle_data_file = %s",
          cooling->chemistry_data.grackle_data_file);
  message("chemistry_data.use_radiative_transfer = %d",
          cooling->chemistry_data.use_radiative_transfer);
  message("chemistry_data.use_volumetric_heating_rate = %d",
          cooling->chemistry_data.use_volumetric_heating_rate);
  message("chemistry_data.use_specific_heating_rate = %d",
          cooling->chemistry_data.use_specific_heating_rate);
  message("chemistry_data.self_shielding_method = %d",
          cooling->chemistry_data.self_shielding_method);
  message("chemistry_data.H2_self_shielding = %d",
          cooling->chemistry_data.H2_self_shielding);
  message("H2 self-shielding length method = %d",
          (int)cooling->h2_shielding_length_method);
  if (cooling->h2_shielding_sobolev)
    message(
        "H2 shielding length = sobolev: rho / |grad rho|, between the "
        "particle spacing and kernel_gamma h");
  message("h2_transported_lw_rate_shielding = %d",
          (int)cooling->h2_transported_lw_rate_shielding);
  if (cooling->h2_shielding_length_method ==
      cooling_h2_shielding_length_hybrid_chimes)
    message(
        "HYBRID-CHIMES length: factor = %g, turbulent velocity = %g cm/s, cap "
        "= %g kpc (z low) and %g kpc (z high), transition z = %g",
        cooling->hybrid_chimes_factor,
        cooling->hybrid_chimes_turbulent_velocity_cgs,
        cooling->hybrid_chimes_max_length_low_z_kpc,
        cooling->hybrid_chimes_max_length_high_z_kpc,
        cooling->hybrid_chimes_transition_redshift);
  message("chemistry_data.HydrogenFractionByMass = %.3g",
          cooling->chemistry_data.HydrogenFractionByMass);
  message("chemistry_data.Gamma = %.6g", cooling->chemistry_data.Gamma);
  message(
      "chemistry_data.UVbackground_redshift_on, _fullon, _drop, _off = %g, "
      "%g, %g, %g",
      cooling->chemistry_data.UVbackground_redshift_on,
      cooling->chemistry_data.UVbackground_redshift_fullon,
      cooling->chemistry_data.UVbackground_redshift_drop,
      cooling->chemistry_data.UVbackground_redshift_off);
  message("chemistry_data.LWbackground_sawtooth_suppression = %d",
          cooling->chemistry_data.LWbackground_sawtooth_suppression);
  message("chemistry_data.DeuteriumToHydrogenRatio = %.6g",
          cooling->chemistry_data.DeuteriumToHydrogenRatio);
  message("chemistry_data.h2_on_dust = %d", cooling->chemistry_data.h2_on_dust);
  message("chemistry_data.dust_to_gas_model = %d",
          cooling->chemistry_data.dust_to_gas_model);
  message("dust_to_gas_model of the user = %d", cooling->dust_to_gas_model);
  message("chemistry_data.photoelectric_heating = %d",
          cooling->chemistry_data.photoelectric_heating);
  message("chemistry_data.dust_recombination_cooling = %d",
          cooling->chemistry_data.dust_recombination_cooling);
  message("chemistry_data.photoelectric_heating_rate = %.3g",
          cooling->chemistry_data.photoelectric_heating_rate);
  message("chemistry_data.interstellar_radiation_field = %g",
          cooling->chemistry_data.interstellar_radiation_field);
  message("chemistry_data.local_dust_to_gas_ratio = %.3g",
          cooling->chemistry_data.local_dust_to_gas_ratio);
}

/**
 * @brief Fill the inputs of one geajay call for a particle.
 *
 * The species are not part of the inputs: geajay reads them in place in the
 * #xpart, through the layout of the cooling.
 *
 * The radiation inputs of the particle (G0, LW and HII rates) are filled only
 * when @c xp is not NULL. A caller that needs none of them passes NULL for
 * @c phys_const, @c us and @c xp.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cooling The #cooling_function_data used in the run.
 * @param p The #part.
 * @param xp The #xpart, or NULL.
 * @param cosmo The #cosmology.
 * @param density The physical density passed to geajay.
 * @param energy The physical specific internal energy passed to geajay.
 * @param inputs (return) The inputs.
 */
static void cooling_fill_inputs(const struct phys_const *phys_const,
                                const struct unit_system *us,
                                const struct cooling_function_data *cooling,
                                const struct part *p, const struct xpart *xp,
                                const struct cosmology *cosmo,
                                const double density, const double energy,
                                geajay_particle_inputs *inputs) {

  const float time_units = cooling->units.time_units;

  geajay_particle_inputs_init(cooling->context, inputs);

  inputs->density = density;
  inputs->internal_energy = energy;

  inputs->has_metal = 1;
  inputs->metal =
      chemistry_get_total_metal_mass_fraction_for_cooling(p) * density;

  if (cooling->chemistry_data.use_volumetric_heating_rate)
    inputs->volumetric_heating_rate = cooling->volumetric_heating_rates;

  if (cooling->chemistry_data.use_specific_heating_rate)
    inputs->specific_heating_rate = cooling->specific_heating_rates;

  /* The rates are given in 1/s: the library wants 1/internal_time_units */
  if (cooling->chemistry_data.use_radiative_transfer) {
    inputs->RT_HeI_ionization_rate =
        cooling->rt_hei_ionisation_rate / (1. / time_units);
    inputs->RT_HeII_ionization_rate =
        cooling->rt_heii_ionisation_rate / (1. / time_units);

    if (xp != NULL) {
      /* A tagged particle gets its own HII rates, any other the constants */
      cooling_resolve_RT_rates_subgrid(cooling, p, xp, cooling->rt_heating_rate,
                                       cooling->rt_hi_ionisation_rate,
                                       time_units, &inputs->RT_heating_rate,
                                       &inputs->RT_HI_ionization_rate);
      inputs->RT_H2_dissociation_rate =
          cooling_resolve_LW_dissociation_rate_subgrid(
              phys_const, us, cosmo, cooling, p,
              cooling->rt_h2_dissociation_rate, time_units);
    } else {
      inputs->RT_heating_rate = cooling->rt_heating_rate;
      inputs->RT_HI_ionization_rate =
          cooling->rt_hi_ionisation_rate / (1. / time_units);
      inputs->RT_H2_dissociation_rate =
          cooling->rt_h2_dissociation_rate / (1. / time_units);
    }
  }

  /* Local ISRF strength in Habing units, read instead of the scalar G0
     (GeajayCooling:isrf_habing). */
  if (cooling->chemistry_data.use_isrf_field && cooling->with_ISRF &&
      xp != NULL)
    inputs->isrf_habing =
        cooling_get_isrf_habing_subgrid(phys_const, us, cosmo, cooling, p);

  /* The length is the full chosen path of
     h2_shielding_path_in_kernel_radii kernel support radii H =
     kernel_gamma h. geajay forms N_H2 = n_H2 l from it (src/h2.h of geajay).
     With comoving_coordinates = 0, a physical length in length_units is
     expected. */
  if (cooling->h2_shielding_length_method ==
          cooling_h2_shielding_length_given ||
      cooling->h2_shielding_length_method ==
          cooling_h2_shielding_length_hybrid_chimes)
    inputs->H2_self_shielding_length =
        cooling->h2_shielding_path_in_kernel_radii * kernel_gamma * p->h *
        cosmo->a;

  /* Sobolev length rho / |grad rho| of the gas, between the particle spacing
     and the kernel radius. The comoving ratio times a is the physical ratio.
     It also sets the dust column of the backgrounds below. */
#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV
  if (cooling->h2_shielding_sobolev)
    inputs->H2_self_shielding_length =
        radiation_get_part_sobolev_length(p) * cosmo->a;
#endif

  /* Proper length in length_units for the column shielding of the UV
     background; SWIFT runs with comoving_coordinates = 0. */
  if (cooling->uv_shielding_length_method == GEAJAY_UV_SHIELDING_LENGTH_GIVEN)
    inputs->uv_shielding_length = cooling->uv_shielding_path_in_kernel_radii *
                                  kernel_gamma * p->h * cosmo->a;

  /* HYBRID-CHIMES: the proper length in length_units from the temperature at
     the entry of the call and the density. The kernel radius set above stays
     for a caller without the species of the particle, since the temperature
     needs them. */
  if (cooling->h2_shielding_length_method ==
          cooling_h2_shielding_length_hybrid_chimes &&
      xp != NULL) {
    double temperature;
    if (geajay_particle_temperature(cooling->context, &cooling->layout, xp,
                                    inputs, &temperature) != GEAJAY_SUCCESS)
      error("Particle %lld: geajay refused the arguments of the temperature.",
            p->id);
    const double length = cooling_hybrid_chimes_length(
        cooling, temperature, density,
        cooling_hybrid_chimes_cap_redshift(cooling, cosmo));
    if (!cooling_double_is_finite(&length) || !(length > 0.))
      error(
          "Particle %lld: the HYBRID-CHIMES shielding length is %e for T = %e "
          "K and density = %e (internal units).",
          p->id, length, temperature, density);
    inputs->H2_self_shielding_length = length;
  }

  /* Dust attenuation of the backgrounds, through the column of the H2
     self-shielding: N_H = rho * path / (1.4 m_p), with the dust-to-gas
     ratio of the dust_to_gas_model key. */
  if (cooling->dust_background_attenuation ==
      GEAJAY_DUST_BACKGROUND_ATTENUATION_PER_BAND) {
    const double path = inputs->H2_self_shielding_length;
    /* The column uses the capped density. */
    const double column = cooling->column_factor * density * path;
    const double dust_ratio =
        cooling_attenuation_dust_to_gas_ratio(
            cooling,
            max(chemistry_get_total_metal_mass_fraction_for_cooling(p), 0.f)) /
        COOLING_GEAJAY_REFERENCE_DUST_TO_GAS_RATIO;
    inputs->lw_background_attenuation =
        exp(-cooling->dust_cross_section_lw_cgs * dust_ratio * column);
    inputs->pe_background_attenuation =
        exp(-cooling->dust_cross_section_pe_cgs * dust_ratio * column);
  }

  /* Self shielding by a density threshold: switch the UV background off */
  if (cooling->with_uv_background &&
      cooling->uv_self_shielding ==
          cooling_uv_self_shielding_density_threshold &&
      hydro_get_physical_density(p, cosmo) > cooling->uv_shielding_threshold)
    inputs->uvb_off = 1;
}

/**
 * @brief A quiet NaN made from its bits, for a value that is only stored.
 *
 * SWIFT builds with -ffinite-math-only, under which a NaN constant is
 * undefined: the volatile keeps the compiler from seeing one.
 *
 * @return A quiet NaN.
 */
static double cooling_stored_nan(void) {
  volatile uint64_t bits = 0x7ff8000000000000ULL;
  const uint64_t value = bits;
  double nan_value;
  memcpy(&nan_value, &value, sizeof(nan_value));
  return nan_value;
}

/**
 * @brief Cosmic-ray value passed to geajay for a particle.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param cosmo The #cosmology.
 * @param xp Pointer to the particle extra data.
 * @param inputs The inputs of the solve (density in internal units).
 * @return The value of the source: the constant of the run, the stored energy
 * density, or e_cr n_H / (0.01 + n_H) with n_H the local hydrogen number
 * density in cm^-3, and 0 in a cosmological run when the gas density is not
 * above 1000 times the mean baryonic density (Hopkins et al. 2018, eq. B25).
 * 0 with the input "constant".
 */
static double cooling_cosmic_ray_value(
    const struct cooling_function_data *cooling, const struct cosmology *cosmo,
    const struct xpart *xp, const geajay_particle_inputs *inputs) {
#if COOLING_GEAJAY_MODE >= 1
  switch (cooling->cosmic_ray_source) {
    case cooling_cosmic_ray_source_per_particle:
      return xp->cooling_data.cosmic_ray_value;
    case cooling_cosmic_ray_source_fire2: {
      /* mean_density_Omega_b is 0 without cosmology: no cut */
      if (!(inputs->density > 1000. * cosmo->mean_density_Omega_b)) return 0.;
      const double n_H =
          cooling->HydrogenFractionByMass * (inputs->density - inputs->metal) *
          cooling->units.density_units / cooling->proton_mass_cgs;
      return cooling->cosmic_ray_fire2_energy_density *
             geajay_cosmic_ray_density_factor_fire2(n_H);
    }
    case cooling_cosmic_ray_source_constant:
      if (cooling->cosmic_ray_settings.input !=
          GEAJAY_COSMIC_RAY_INPUT_CONSTANT)
        return cooling->cosmic_ray_initial_value;
  }
#endif
  return 0.;
}

/**
 * @brief Set the cosmic-ray energy loss rate of a particle.
 *
 * @param xp Pointer to the particle extra data.
 * @param loss The loss rate, eV cm^-3 s^-1.
 */
static void cooling_set_cosmic_ray_loss(struct xpart *xp, const double loss) {
#if COOLING_GEAJAY_MODE >= 1
  xp->cooling_data.cosmic_ray_energy_loss_rate = loss;
#endif
}

/**
 * @brief The energy at the end of this step after a solve that also covered
 * the stretch of a cut step before it.
 *
 * The kicks already applied the energy change of that stretch, so only this
 * step's share of the solved change is returned.
 *
 * @param energy_before The energy passed to the solve.
 * @param energy_after The energy the solve returned.
 * @param dt The time-step of this particle.
 * @param dt_skipped The time before this step that the solve also covered.
 */
static double cooling_energy_of_this_step(const double energy_before,
                                          const double energy_after,
                                          const double dt,
                                          const double dt_skipped) {
  if (dt_skipped <= 0.) return energy_after;
  return energy_before +
         (energy_after - energy_before) * dt / (dt + dt_skipped);
}

/**
 * @brief The solve of cooling_new_energy_or_keep_previous() with the reduced
 * cosmic-ray network.
 *
 * The loss rate is used only after a successful return code: a failed solve
 * stores NaN, and geajay does not write the output on a refusal, which stops
 * the run.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param cosmo The #cosmology.
 * @param xp Pointer to the particle extra data.
 * @param inputs The inputs of the solve.
 * @param dt The time to integrate over (time-step plus skipped time).
 * @param energy The energy passed to geajay.
 * @param status (return) What happened in the solve.
 * @param kept_previous_state (return) 1 if every solve failed.
 * @return The new internal energy, or @p energy if every solve failed.
 */
static double cooling_new_energy_cosmic_rays(
    const struct cooling_function_data *cooling, const struct part *p,
    const struct cosmology *cosmo, struct xpart *xp,
    const geajay_particle_inputs *inputs, const double dt, const double energy,
    geajay_particle_status *status, int *kept_previous_state) {

  geajay_cosmic_ray_output output = {.size = sizeof(output)};

  const int solved =
      geajay_particle_solve_cosmic_ray_reduced(
          cooling->cosmic_ray_context, &cooling->layout, xp, inputs,
          cooling_cosmic_ray_value(cooling, cosmo, xp, inputs), dt,
          /*n_substeps=*/1, &output, status) != GEAJAY_FAIL;

  if (status->reason == GEAJAY_PARTICLE_BAD_ARGUMENT) {
    cooling_print_fractions(xp);
    error(
        "Particle %lld: geajay refused the arguments of the cosmic-ray solve: "
        "a value is not finite or out of range (cosmic-ray value %e, "
        "density %e, energy %e, metal density %e, H2 shielding length %e, "
        "LW attenuation %e, PE attenuation %e; species above). geajay: %s",
        p->id, cooling_cosmic_ray_value(cooling, cosmo, xp, inputs),
        inputs->density, inputs->internal_energy, inputs->metal,
        inputs->H2_self_shielding_length, inputs->lw_background_attenuation,
        inputs->pe_background_attenuation, geajay_last_error_message());
  }

  if (!solved) {
    cooling_set_cosmic_ray_loss(xp, cooling_stored_nan());
    atomic_inc(&cooling_geajay_failed_solves);
    if (status->reason == GEAJAY_PARTICLE_SPECIES_NOT_FINITE)
      atomic_inc(&cooling_geajay_not_finite_solves);
    *kept_previous_state = 1;
    return energy;
  }

  cooling_set_cosmic_ray_loss(xp, output.cosmic_ray_energy_loss_rate);
  if (status->retries > 0) atomic_inc(&cooling_geajay_recovered_solves);
  cooling_count_solve_flags(p, status);

  return output.internal_energy;
}

/**
 * @brief Expire the HII tag and refresh the caches of the HII path after a
 * solve.
 *
 * The tag expires only after a successful solve, so a failed solve leaves
 * the rate alive for the next one.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param time The current simulation time.
 * @param solved 1 if the solve succeeded, 0 otherwise.
 * @param u The internal energy after the solve.
 */
static void cooling_finish_hii_after_solve(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, const double time, const int solved, const double u) {

  if (solved) {
    cooling_expire_rate_coupled_tag_subgrid(cooling, p, xp, time);
    cooling_cache_neutral_H_fraction_subgrid(cooling, p, xp);
    cooling_cache_eligibility_temperature_subgrid(
        phys_const, us, cosmo, hydro_props, cooling, p, xp, u);
  } else {
    cooling_cache_neutral_H_fraction_subgrid(cooling, p, xp);
  }
}

/**
 * @brief Compute the energy of a particle after dt and update the particle
 * chemistry data, or keep the previous state if geajay fails.
 *
 * A failed solve (e.g. more than max_substeps sub-cycle iterations, or a
 * species that became NaN or infinite) is retried subcycle_on_failure times
 * by geajay, retry i with 2^i sub-steps of dt/2^i. If every retry fails, the
 * species are not changed and this step's cooling and heating are skipped,
 * not deferred: the next step integrates its dt and any cut stretch.
 * The failure is counted, as is a non-finite species. A refused
 * argument (a value that is not finite, a species included) stops the run
 * with the particle ID. A non-positive energy after the
 * minimal-energy floor (a legitimate state, not a geajay failure) takes the
 * same kept-previous-state path without ever calling geajay.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param pressure_floor Properties of the pressure floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param dt The time-step of this particle.
 * @param dt_therm The time-step operator used for thermal quantities.
 * @param time The current simulation time.
 * @param kept_previous_state (return) 1 if the particle kept its previous
 * state (every solve failed, or the solve was skipped), 0 otherwise.
 *
 * @return The new internal energy, or the energy passed to geajay if
 * kept_previous_state is 1.
 */
static geajay_float cooling_new_energy_or_keep_previous(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct pressure_floor_props *pressure_floor,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double dt, double dt_therm, double time,
    int *kept_previous_state) {

  *kept_previous_state = 0;

  /* Energy after this step's hydrodynamic heating: the solve starts from it,
     and the subgrid forcing releases gas heated well above its floor. */
  const geajay_float u_ad_before =
      hydro_get_physical_internal_energy(p, xp, cosmo) +
      dt_therm * hydro_get_physical_internal_energy_dt(p, cosmo);

  /* A particle held at the subgrid-ionized floor this step skips the solve:
     the solver does not know the forcing and would cool the floored energy
     back down within the same step. The floor sets the species itself. */
  float u_ionized;
  if (cooling_update_part_subgrid(phys_const, us, cosmo, hydro_props, cooling,
                                  p, xp, u_ad_before, time, &u_ionized)) {
    cooling_cache_neutral_H_fraction_subgrid(cooling, p, xp);
    cooling_cache_eligibility_temperature_subgrid(
        phys_const, us, cosmo, hydro_props, cooling, p, xp, u_ionized);
    if (cooling->cosmic_ray_context != NULL)
      cooling_set_cosmic_ray_loss(xp, 0.);
    return u_ionized;
  }

  {
    float u_o;
    if (cooling_debug_fix_neutral_temperature_subgrid(
            phys_const, us, cosmo, hydro_props, cooling, p, xp, &u_o)) {
      cooling_cache_neutral_H_fraction_subgrid(cooling, p, xp);
      cooling_cache_eligibility_temperature_subgrid(
          phys_const, us, cosmo, hydro_props, cooling, p, xp, u_o);
      if (cooling->cosmic_ray_context != NULL)
        cooling_set_cosmic_ray_loss(xp, 0.);
      return u_o;
    }
  }

  /* A non-finite stored value, or a non-positive stored density, cannot be
     integrated: geajay would freeze the cell at its energy floor. The
     stored energy is not required positive here: the minimal-energy floor
     just below can legitimately clamp it to exactly 0 (the default
     hydro_props_default_min_temp is 0 K), which is not itself an error. */
  const float rho_stored = hydro_get_comoving_density(p);
  const float u_stored = hydro_get_comoving_internal_energy(p, xp);
  const float u_dt_stored = hydro_get_comoving_internal_energy_dt(p);
  if (!cooling_stored_value_is_valid(&rho_stored, /*positive=*/1) ||
      !cooling_stored_value_is_valid(&u_stored, /*positive=*/0) ||
      !cooling_stored_value_is_valid(&u_dt_stored, /*positive=*/0))
    error(
        "Particle %lld has an invalid state before the geajay solve: "
        "comoving density = %e, comoving internal energy = %e, its time "
        "derivative = %e.",
        p->id, rho_stored, u_stored, u_dt_stored);

  /* general particle data */
  const double density = cooling_get_physical_density(p, cosmo, cooling);
  geajay_float energy = u_ad_before;
  energy = max(energy, hydro_props->minimal_internal_energy);

  /* The stored density already passed the finite/positive guard above, so a
     non-positive physical density here is a real bug (e.g. a bad comoving
     conversion): stop the run. */
  if (density <= 0.)
    error(
        "Particle %lld has a non-positive physical density before the "
        "geajay solve: physical density = %e.",
        p->id, density);

  /* A non-positive energy after the minimal-energy floor is not a bug:
     geajay cannot integrate from it, so skip the solve and keep the
     particle's previous state instead of calling error(). */
  if (energy <= 0.) {
    if (cooling->cosmic_ray_context != NULL)
      cooling_set_cosmic_ray_loss(xp, cooling_stored_nan());
    atomic_inc(&cooling_geajay_failed_solves);
    *kept_previous_state = 1;
    cooling_cache_neutral_H_fraction_subgrid(cooling, p, xp);
    return energy;
  }

  geajay_particle_inputs inputs;
  cooling_fill_inputs(phys_const, us, cooling, p, xp, cosmo, density, energy,
                      &inputs);

  /* The particle keeps its previous state on a final failure */
  inputs.store_on_failure = 0;

  const double dt_skipped =
      cooling_get_catch_up_time_subgrid(cooling, p, xp, cosmo);
  const double dt_solve = dt + dt_skipped;

  geajay_particle_status status = {.size = sizeof(status)};

  if (cooling->cosmic_ray_context != NULL) {
    const double u_cr = cooling_energy_of_this_step(
        energy,
        cooling_new_energy_cosmic_rays(cooling, p, cosmo, xp, &inputs, dt_solve,
                                       energy, &status, kept_previous_state),
        dt, dt_skipped);
    cooling_finish_hii_after_solve(phys_const, us, cosmo, hydro_props, cooling,
                                   p, xp, time, !*kept_previous_state, u_cr);
    return u_cr;
  }

  geajay_particle_output output = {.size = sizeof(output)};

  const int solved =
      geajay_particle_solve(cooling->context, &cooling->layout, xp, &inputs,
                            dt_solve, /*n_substeps=*/1, &output,
                            &status) != GEAJAY_FAIL;

  if (status.reason == GEAJAY_PARTICLE_BAD_ARGUMENT) {
    cooling_print_fractions(xp);
    error(
        "Particle %lld: geajay refused the arguments of the solve: a value "
        "is not finite or out of range (density %e, energy %e, metal "
        "density %e, H2 shielding length %e, LW attenuation %e, PE "
        "attenuation %e; species above). geajay: %s",
        p->id, inputs.density, inputs.internal_energy, inputs.metal,
        inputs.H2_self_shielding_length, inputs.lw_background_attenuation,
        inputs.pe_background_attenuation, geajay_last_error_message());
  }

  if (!solved) {
    atomic_inc(&cooling_geajay_failed_solves);
    if (status.reason == GEAJAY_PARTICLE_SPECIES_NOT_FINITE)
      atomic_inc(&cooling_geajay_not_finite_solves);
    *kept_previous_state = 1;
    cooling_finish_hii_after_solve(phys_const, us, cosmo, hydro_props, cooling,
                                   p, xp, time, /*solved=*/0, energy);
    return energy;
  }

  if (status.retries > 0) atomic_inc(&cooling_geajay_recovered_solves);
  cooling_count_solve_flags(p, &status);

  const double u_step = cooling_energy_of_this_step(
      energy, output.internal_energy, dt, dt_skipped);
  cooling_finish_hii_after_solve(phys_const, us, cosmo, hydro_props, cooling, p,
                                 xp, time, /*solved=*/1, u_step);

  return u_step;
}

/**
 * @brief Compute the energy of a particle after dt and update the particle
 * chemistry data
 *
 * See #cooling_new_energy_or_keep_previous for the handling of a failed
 * geajay solve.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The #cosmology.
 * @param hydro_props The #hydro_props.
 * @param pressure_floor Properties of the pressure floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param dt The time-step of this particle.
 * @param dt_therm The time-step operator used for thermal quantities.
 * @param time The current simulation time.
 *
 * @return The new internal energy.
 */
geajay_float cooling_new_energy(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct pressure_floor_props *pressure_floor,
    const struct cooling_function_data *cooling, struct part *p,
    struct xpart *xp, double dt, double dt_therm, double time) {
  int kept_previous_state;
  return cooling_new_energy_or_keep_previous(
      phys_const, us, cosmo, hydro_props, pressure_floor, cooling, p, xp, dt,
      dt_therm, time, &kept_previous_state);
}

/**
 * @brief Check that the library has the channels of the header.
 *
 * The library names exactly its channels and returns NULL beyond them.
 *
 * @return 1 if the library has GEAJAY_RATE_NCHANNELS channels.
 */
static int cooling_channel_count_matches(void) {
  return geajay_rate_channel_name(GEAJAY_RATE_NCHANNELS - 1) != NULL &&
         geajay_rate_channel_name(GEAJAY_RATE_NCHANNELS) == NULL;
}

/**
 * @brief Compute the cooling time of a particle at its stored state.
 *
 * Signed as in Grackle: negative for net cooling, +inf at a net rate of 0.
 * geajay reads the particle and writes nothing to it.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param hydro_props The #hydro_props.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 *
 * @return The physical cooling time in internal units, NaN if geajay refuses
 * the particle.
 */
double cooling_time(const struct phys_const *phys_const,
                    const struct unit_system *us,
                    const struct hydro_props *hydro_props,
                    const struct cosmology *cosmo,
                    const struct cooling_function_data *cooling,
                    const struct part *p, const struct xpart *xp) {

  /* general particle data */
  const double density = cooling_get_physical_density(p, cosmo, cooling);
  geajay_float energy = hydro_get_physical_internal_energy(p, xp, cosmo);
  energy = max(energy, hydro_props->minimal_internal_energy);

  geajay_particle_inputs inputs;
  cooling_fill_inputs(phys_const, us, cooling, p, xp, cosmo, density, energy,
                      &inputs);

  double cooling_time;
  const int ok =
      cooling->cosmic_ray_context != NULL
          ? geajay_particle_cooling_time_cosmic_ray_reduced(
                cooling->cosmic_ray_context, &cooling->layout, xp, &inputs,
                cooling_cosmic_ray_value(cooling, cosmo, xp, &inputs),
                &cooling_time)
          : geajay_particle_cooling_time(cooling->context, &cooling->layout, xp,
                                         &inputs, &cooling_time);
  if (ok != GEAJAY_SUCCESS) return cooling_stored_nan();

  return cooling_time;
}

/**
 * @brief Compute the energy rates of a particle at its stored state, one per
 * channel of geajay (geajay_rate_channel_name()).
 *
 * The rates are du/dt in internal units, physical, positive for heating.
 * geajay reads the particle and writes nothing to it.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param hydro_props The #hydro_props.
 * @param cosmo The #cosmology.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 * @param rates (return) The cooling_rate_channel_count() rates, NaN if geajay
 * refuses the particle.
 */
void cooling_energy_rates(const struct phys_const *phys_const,
                          const struct unit_system *us,
                          const struct hydro_props *hydro_props,
                          const struct cosmology *cosmo,
                          const struct cooling_function_data *cooling,
                          const struct part *p, const struct xpart *xp,
                          double rates[GEAJAY_RATE_NCHANNELS_COSMIC_RAY]) {

  const double density = cooling_get_physical_density(p, cosmo, cooling);
  geajay_float energy = hydro_get_physical_internal_energy(p, xp, cosmo);
  energy = max(energy, hydro_props->minimal_internal_energy);

  geajay_particle_inputs inputs;
  cooling_fill_inputs(phys_const, us, cooling, p, xp, cosmo, density, energy,
                      &inputs);

  geajay_particle_rates result;
  result.size = sizeof(result);
  const int ok =
      (cooling->cosmic_ray_context != NULL
           ? geajay_particle_energy_rates_cosmic_ray_reduced(
                 cooling->cosmic_ray_context, &cooling->layout, xp, &inputs,
                 cooling_cosmic_ray_value(cooling, cosmo, xp, &inputs), &result)
           : geajay_particle_energy_rates(cooling->context, &cooling->layout,
                                          xp, &inputs, &result)) ==
      GEAJAY_SUCCESS;
  const int num_channels = cooling_rate_channel_count();
  for (int k = 0; k < num_channels; k++)
    rates[k] = ok ? result.channel[k] : cooling_stored_nan();
}

/**
 * @brief Apply the cooling function to a particle.
 *
 * @param phys_const The physical constants in internal units.
 * @param us The internal system of units.
 * @param cosmo The current cosmological model.
 * @param hydro_props The #hydro_props.
 * @param floor_props Properties of the entropy floor.
 * @param pressure_floor Properties of the pressure floor.
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle' extended data.
 * @param dt The time-step of this particle.
 * @param dt_therm The time-step operator used for thermal quantities.
 * @param time The current time (since the Big Bang or start of the run) in
 * internal units.
 */
void cooling_cool_part(const struct phys_const *phys_const,
                       const struct unit_system *us,
                       const struct cosmology *cosmo,
                       const struct hydro_props *hydro_props,
                       const struct entropy_floor_properties *floor_props,
                       const struct pressure_floor_props *pressure_floor,
                       const struct cooling_function_data *cooling,
                       struct part *p, struct xpart *xp, const double dt,
                       const double dt_therm, const double time) {

  /* Nothing to do here? The first step has dt = 0: write the caches a
     foreign copy reads, so that gas not yet cooled is not left at the
     "not yet primed" sentinel and excluded from the HII search of another
     rank. */
  if (dt == 0.) {
    cooling_cache_neutral_H_fraction_subgrid(cooling, p, xp);
    cooling_cache_eligibility_temperature_subgrid(
        phys_const, us, cosmo, hydro_props, cooling, p, xp,
        hydro_get_physical_internal_energy(p, xp, cosmo));
    return;
  }

  /* A gradient loop has run before any step with dt > 0, unless the feedback
     is off (no --feedback) and never summed the gradient. */
#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV
  if (cooling->h2_shielding_sobolev && !radiation_part_has_sobolev_length(p))
    error(
        "Particle %lld has no density gradient for the sobolev length "
        "of " RADIATION_SELECTION_H2_SHIELDING_KEY
        ". Run with the feedback on.",
        p->id);
#endif

  /* Current energy */
  const float u_old = hydro_get_physical_internal_energy(p, xp, cosmo);

  /* Energy after the adiabatic cooling */
  float u_ad_before =
      u_old + dt_therm * hydro_get_physical_internal_energy_dt(p, cosmo);

  double u_CMB_agora = 0.0;
  if (cooling->agora_cmb_temperature_floor) {
    u_CMB_agora = cooling_agora_cmb_floor_internal_energy(
        phys_const, us, cosmo, hydro_props, cooling, p, xp, u_ad_before);

    if (u_ad_before < u_CMB_agora) {
      u_ad_before = u_CMB_agora;
      const float du_dt = (u_ad_before - u_old) / dt_therm;
      hydro_set_physical_internal_energy_dt(p, cosmo, du_dt);
    }
  }

  /* We now need to check that we are not going to go below any of the limits */
  const double u_minimal = hydro_props->minimal_internal_energy;
  if (u_ad_before < u_minimal) {
    u_ad_before = u_minimal;
    const float du_dt = (u_ad_before - u_old) / dt_therm;
    hydro_set_physical_internal_energy_dt(p, cosmo, du_dt);
  }

  /* Calculate energy after dt */
  geajay_float u_new = 0;

  /* Is the cooling turn off */
  if (time - xp->cooling_data.time_last_event < cooling->thermal_time) {
    u_new = u_ad_before;
    if (cooling->cosmic_ray_context != NULL)
      cooling_set_cosmic_ray_loss(xp, 0.);
    cooling_cache_neutral_H_fraction_subgrid(cooling, p, xp);
    cooling_cache_eligibility_temperature_subgrid(
        phys_const, us, cosmo, hydro_props, cooling, p, xp, u_ad_before);
  } else {
    int kept_previous_state;
    u_new = cooling_new_energy_or_keep_previous(
        phys_const, us, cosmo, hydro_props, pressure_floor, cooling, p, xp, dt,
        dt_therm, time, &kept_previous_state);

    /* No cooling this step: exactly the adiabatic energy */
    if (kept_previous_state) {
      u_new = u_ad_before;
      cooling_cache_eligibility_temperature_subgrid(
          phys_const, us, cosmo, hydro_props, cooling, p, xp, u_ad_before);
    }

    /* The solve evolves the ion/molecule fractions that set mu;
       recompute the floor from the post-solve composition. */
    if (cooling->agora_cmb_temperature_floor) {
      u_CMB_agora = cooling_agora_cmb_floor_internal_energy(
          phys_const, us, cosmo, hydro_props, cooling, p, xp, u_new);
    }
  }

  /* Get the change in internal energy due to hydro forces */
  float hydro_du_dt = hydro_get_physical_internal_energy_dt(p, cosmo);

  /* We now need to check that we are not going to go below any of the limits.
     Any energy this adds is a floor, not radiative cooling/heating: fold it
     into hydro_du_dt (excluded from radiated_energy below) instead of
     cool_du_dt, matching the pre-solve floor clamp above, so both book the
     floor the same way regardless of when it triggers. */
  const geajay_float u_new_solved = u_new;
  u_new = max3(u_new, u_minimal, u_CMB_agora);
  const float floor_injection = u_new - u_new_solved;
  if (floor_injection > 0.f) hydro_du_dt += floor_injection / dt_therm;

  /* Calculate the cooling rate */
  float cool_du_dt = (u_new_solved - u_ad_before) / dt_therm;
  float du_dt = cool_du_dt + hydro_du_dt;

  /* Update the internal energy time derivative */
  hydro_set_physical_internal_energy_dt(p, cosmo, du_dt);

  /* Store the radiated energy */
  xp->cooling_data.radiated_energy -= hydro_get_mass(p) * cool_du_dt * dt_therm;
}

/**
 * @brief Compute the temperature of a #part at a given energy, based on geajay.
 *
 * @param cosmo #cosmology data structure.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 * @param u Physical specific internal energy.
 */
double cooling_get_temperature_at_energy(
    const struct cosmology *cosmo, const struct cooling_function_data *cooling,
    const struct part *p, const struct xpart *xp, const double u) {

  const double density = cooling_get_physical_density(p, cosmo, cooling);

  geajay_particle_inputs inputs;
  cooling_fill_inputs(NULL, NULL, cooling, p, NULL, cosmo, density, u, &inputs);

  double temperature;
  if (geajay_particle_temperature(cooling->context, &cooling->layout, xp,
                                  &inputs, &temperature) != GEAJAY_SUCCESS)
    error("Particle %lld: geajay refused the arguments of the temperature.",
          p->id);

  return temperature;
}

/**
 * @brief Compute the temperature of a #part based on the cooling function.
 *
 * @param phys_const #phys_const data structure.
 * @param hydro_props The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cosmo #cosmology data structure.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 */
float cooling_get_temperature(const struct phys_const *phys_const,
                              const struct hydro_props *hydro_props,
                              const struct unit_system *us,
                              const struct cosmology *cosmo,
                              const struct cooling_function_data *cooling,
                              const struct part *p, const struct xpart *xp) {

  return cooling_get_temperature_at_energy(
      cosmo, cooling, p, xp,
      hydro_get_drifted_physical_internal_energy(p, cosmo));
}

/**
 * @brief Compute the mean molecular weight of a #part at a given energy.
 *
 * @param cosmo #cosmology data structure.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 * @param u Physical specific internal energy.
 */
static double cooling_get_mean_molecular_weight_at_energy(
    const struct cosmology *cosmo, const struct cooling_function_data *cooling,
    const struct part *p, const struct xpart *xp, const double u) {

  const double density = cooling_get_physical_density(p, cosmo, cooling);

  geajay_particle_inputs inputs;
  cooling_fill_inputs(NULL, NULL, cooling, p, NULL, cosmo, density, u, &inputs);

  double mu;
  if (geajay_particle_mean_molecular_weight(cooling->context, &cooling->layout,
                                            xp, &inputs, &mu) != GEAJAY_SUCCESS)
    error(
        "Particle %lld: geajay refused the arguments of the mean molecular "
        "weight.",
        p->id);

  return mu;
}

/**
 * @brief Compute the mean molecular weight of a #part based on geajay.
 *
 * @param phys_const #phys_const data structure.
 * @param us The internal system of units.
 * @param cosmo #cosmology data structure.
 * @param hydro_props The properties of the hydro scheme.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 */
double cooling_get_mean_molecular_weight(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp) {

  return cooling_get_mean_molecular_weight_at_energy(
      cosmo, cooling, p, xp,
      hydro_get_drifted_physical_internal_energy(p, cosmo));
}

/**
 * @brief Compute the specific internal energy at which a #part has a given
 * temperature, based on geajay.
 *
 * @param phys_const #phys_const data structure.
 * @param us The internal system of units.
 * @param cosmo #cosmology data structure.
 * @param hydro_props The properties of the hydro scheme.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 * @param T_target The temperature in K.
 * @return The physical specific internal energy.
 */
double cooling_get_internal_energy_from_temperature(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp, const double T_target) {

  const double density = cooling_get_physical_density(p, cosmo, cooling);

  /* In mode 0 the energy is the first guess of the iteration. */
  geajay_particle_inputs inputs;
  cooling_fill_inputs(phys_const, us, cooling, p, xp, cosmo, density,
                      hydro_get_drifted_physical_internal_energy(p, cosmo),
                      &inputs);

  double u;
  if (geajay_particle_internal_energy_from_temperature(
          cooling->context, &cooling->layout, xp, &inputs, T_target, &u) !=
      GEAJAY_SUCCESS)
    error(
        "Particle %lld: geajay cannot give the energy for T = %e K "
        "(refused arguments or an energy that is not positive).",
        p->id, T_target);

  return u;
}

/**
 * @brief Compute the mean molecular weight of gas in ionisation equilibrium
 * based on geajay.
 *
 * The gas has no species here, so geajay uses its density, energy and
 * metallicity. The UV background is switched off above the self-shielding
 * density, as for a particle.
 *
 * @param u Physical specific internal energy.
 * @param rho_physical Physical gas density.
 * @param metal_mass_fraction Metal mass fraction of the gas.
 * @param shielding_length Physical shielding length in internal units, passed
 * as the UV shielding length of the column shielding, whatever the length
 * method of the gas.
 * @param phys_const #phys_const data structure.
 * @param hydro_props The properties of the hydro scheme.
 * @param cooling #cooling_function_data struct.
 */
double cooling_get_equilibrium_mean_molecular_weight(
    const float u, const double rho_physical, const double metal_mass_fraction,
    const double shielding_length, const struct phys_const *phys_const,
    const struct hydro_props *hydro_props,
    const struct cooling_function_data *cooling) {

  const geajay_context *context =
      cooling->sink_context != NULL ? cooling->sink_context : cooling->context;

  geajay_particle_inputs inputs;
  geajay_particle_inputs_init(context, &inputs);
  const double rho = cooling->maximal_density > 0.
                         ? fmin(rho_physical, cooling->maximal_density)
                         : rho_physical;
  inputs.density = rho;
  inputs.internal_energy = u;
  inputs.has_metal = 1;
  inputs.metal = metal_mass_fraction * rho;

  if (cooling->uv_self_shielding ==
      cooling_uv_self_shielding_HI_HeI_HeII_column) {
    if (!(shielding_length > 0.))
      error(
          "The equilibrium mean molecular weight needs a positive shielding "
          "length with GeajayCooling:uv_self_shielding: HI_HeI_HeII_column, "
          "got %e.",
          shielding_length);
    inputs.uv_shielding_length = shielding_length;
  }

  if (cooling->with_uv_background &&
      cooling->uv_self_shielding ==
          cooling_uv_self_shielding_density_threshold &&
      rho_physical > cooling->uv_shielding_threshold)
    inputs.uvb_off = 1;

  double mu;
  if (geajay_particle_equilibrium_mean_molecular_weight(context, &inputs,
                                                        &mu) != GEAJAY_SUCCESS)
    error(
        "geajay refused the arguments of the equilibrium mean molecular "
        "weight (density %e, energy %e, metal mass fraction %e).",
        rho_physical, (double)u, metal_mass_fraction);

  return mu;
}

/**
 * @brief Compute the y-Compton contribution of a #part based on the cooling
 * function.
 *
 * Does not exist in this model. We return 0.
 *
 * @param phys_const #phys_const data structure.
 * @param hydro_props The properties of the hydro scheme.
 * @param us The internal system of units.
 * @param cosmo #cosmology data structure.
 * @param cooling #cooling_function_data struct.
 * @param p #part data.
 * @param xp Pointer to the #xpart data.
 */
double cooling_get_ycompton(const struct phys_const *phys_const,
                            const struct hydro_props *hydro_props,
                            const struct unit_system *us,
                            const struct cosmology *cosmo,
                            const struct cooling_function_data *cooling,
                            const struct part *p, const struct xpart *xp) {

  return 0.;
}

/**
 * @brief Computes the cooling time-step.
 *
 * We return FLT_MAX so as to impose no limit on the time-step.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param phys_const The physical constants in internal units.
 * @param cosmo The #cosmology.
 * @param us The internal system of units.
 * @param hydro_props The #hydro_props.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the particle extra data
 */
float cooling_timestep(const struct cooling_function_data *cooling,
                       const struct phys_const *phys_const,
                       const struct cosmology *cosmo,
                       const struct unit_system *us,
                       const struct hydro_props *hydro_props,
                       const struct part *p, const struct xpart *xp) {

  return FLT_MAX;
}

/**
 * @brief Split the cooling content of a particle into n pieces
 *
 * @param p The #part.
 * @param xp The #xpart.
 * @param n The number of pieces to split into.
 */
void cooling_split_part(struct part *p, struct xpart *xp, double n) {

  xp->cooling_data.radiated_energy /= n;
}

/**
 * @brief Initialises the cooling unit system.
 *
 * @param us The current internal system of units.
 * @param phys_const The #phys_const.
 * @param cooling The cooling properties to initialize
 */
void cooling_init_units(const struct unit_system *us,
                        const struct phys_const *phys_const,
                        struct cooling_function_data *cooling) {

  /* These are conversions from code units to cgs. */

  /* first cosmo */
  cooling->units.a_units = 1.0;  // units for the expansion factor
  cooling->units.a_value = 1.0;

  /* We assume here all physical quantities to
     be in proper coordinate (not comobile)  */
  cooling->units.comoving_coordinates = 0;

  /* then units */
  cooling->units.density_units =
      units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);
  cooling->units.length_units =
      units_cgs_conversion_factor(us, UNIT_CONV_LENGTH);
  cooling->units.time_units = units_cgs_conversion_factor(us, UNIT_CONV_TIME);
  cooling->units.velocity_units =
      units_cgs_conversion_factor(us, UNIT_CONV_VELOCITY);

  /* Self shielding */
  if (cooling->uv_self_shielding ==
      cooling_uv_self_shielding_density_threshold) {
    cooling->uv_shielding_threshold *=
        phys_const->const_proton_mass *
        pow(units_cgs_conversion_factor(us, UNIT_CONV_LENGTH), 3.);
  }
}

/**
 * @brief Describe where the species live in the #xpart.
 *
 * The species are stored as mass fractions of the particle density, as floats.
 *
 * @param layout (return) The layout.
 */
static void cooling_init_species_layout(geajay_species_layout *layout) {

  geajay_species_layout_init(layout, GEAJAY_FLOAT, GEAJAY_MASS_FRACTION);

#if COOLING_GEAJAY_MODE >= 1
  layout->offset[GEAJAY_HI] = offsetof(struct xpart, cooling_data.HI_frac);
  layout->offset[GEAJAY_HII] = offsetof(struct xpart, cooling_data.HII_frac);
  layout->offset[GEAJAY_HeI] = offsetof(struct xpart, cooling_data.HeI_frac);
  layout->offset[GEAJAY_HeII] = offsetof(struct xpart, cooling_data.HeII_frac);
  layout->offset[GEAJAY_HeIII] =
      offsetof(struct xpart, cooling_data.HeIII_frac);
  layout->offset[GEAJAY_E] = offsetof(struct xpart, cooling_data.e_frac);
#endif

#if COOLING_GEAJAY_MODE >= 2
  layout->offset[GEAJAY_HM] = offsetof(struct xpart, cooling_data.HM_frac);
  layout->offset[GEAJAY_H2I] = offsetof(struct xpart, cooling_data.H2I_frac);
  layout->offset[GEAJAY_H2II] = offsetof(struct xpart, cooling_data.H2II_frac);
#endif

#if COOLING_GEAJAY_MODE >= 3
  layout->offset[GEAJAY_DI] = offsetof(struct xpart, cooling_data.DI_frac);
  layout->offset[GEAJAY_DII] = offsetof(struct xpart, cooling_data.DII_frac);
  layout->offset[GEAJAY_HDI] = offsetof(struct xpart, cooling_data.HDI_frac);
#endif

#if COOLING_GEAJAY_MODE >= 4
  layout->offset[GEAJAY_DM] = offsetof(struct xpart, cooling_data.DM_frac);
  layout->offset[GEAJAY_HDII] = offsetof(struct xpart, cooling_data.HDII_frac);
  layout->offset[GEAJAY_HeHII] =
      offsetof(struct xpart, cooling_data.HeHII_frac);
#endif
}

/**
 * @brief Create the context from the options, for background_mode "per_band"
 * or the column shielding of the UV background.
 *
 * The context owns a second copy of the rate storage, filled from the same
 * parameters as #cooling_function_data.chemistry_rates.
 *
 * @param cooling The cooling properties.
 * @param chemistry The chemistry parameters before their initialisation.
 * @param uv_shielding_length_method The length method of the column
 * shielding.
 * @param context_error (return) The reason of a refusal.
 * @return The context, or NULL.
 */
static geajay_context *cooling_create_options_context(
    const struct cooling_function_data *cooling,
    const geajay_chemistry_data *chemistry,
    const int uv_shielding_length_method, geajay_context_error *context_error) {

  geajay_options options;
  geajay_options_set_defaults(&options);
  if (geajay_options_from_chemistry_data(chemistry, &options) == GEAJAY_FAIL)
    error("geajay refused the chemistry parameters as options: %s",
          geajay_last_error_message());

  options.background_mode = cooling->background_mode;
  options.ionising_background_model = cooling->ionising_background_model;
  options.lw_background_model = cooling->lw_background_model;
  options.isrf_background_model = cooling->isrf_background_model;
  options.isrf_background_habing = cooling->isrf_background_habing;
  options.dust_background_attenuation = cooling->dust_background_attenuation;
  if (cooling->uv_rates_file[0] != '\0')
    options.uv_rates_file = cooling->uv_rates_file;
  if (cooling->ionising_rates_file[0] != '\0')
    options.ionising_rates_file = cooling->ionising_rates_file;
  if (cooling->lw_rates_file[0] != '\0')
    options.lw_rates_file = cooling->lw_rates_file;
  if (cooling->isrf_rates_file[0] != '\0')
    options.isrf_rates_file = cooling->isrf_rates_file;

  if (cooling->uv_self_shielding ==
      cooling_uv_self_shielding_HI_HeI_HeII_column) {
    options.uv_self_shielding = GEAJAY_UV_SHIELDING_COLUMN;
    options.uv_shielding_length_method = uv_shielding_length_method;
    options.uv_shielding_length_factor = cooling->uv_shielding_length_factor;
    options.uv_shielding_table_file = cooling->uv_shielding_table_file;
  }

  return geajay_context_create_from_options(&options, &cooling->units,
                                            context_error);
}

/**
 * @brief Stop if the initial deuterium species hold a total other than the
 * deuterium_to_hydrogen_mass_ratio of geajay.
 *
 * geajay rescales the species holding deuterium to that total at every call:
 * D, D+ and HD, and with network 4 also D- and HD+ (one D atom each; HeH+
 * holds none). The initial ratios are number ratios to H and a D atom weighs 2
 * H atoms, so the total by mass is 2 (n_DI + n_DII + n_HDI + n_DM + n_HDII) /
 * n_H. An unset initial_di_to_h_ratio starts at the library total.
 *
 * @param cooling The cooling properties.
 */
static void cooling_check_initial_deuterium(
    const struct cooling_function_data *cooling) {

  const double wanted = cooling->chemistry_data.DeuteriumToHydrogenRatio;
  const double initial_ratios[5] = {
      cooling->initial_di_to_h_ratio, cooling->initial_dii_to_h_ratio,
      cooling->initial_hdi_to_h_ratio, cooling->initial_dm_to_h_ratio,
      cooling->initial_hdii_to_h_ratio};
  const int n_ratios = cooling->primordial_chemistry >= 4 ? 5 : 3;
  double total = initial_ratios[0] >= 0. ? 2. * initial_ratios[0] : wanted;
  for (int i = 1; i < n_ratios; i++)
    if (initial_ratios[i] >= 0.) total += 2. * initial_ratios[i];

  if (fabs(total - wanted) <= 1e-6 * wanted) return;

  /* An unset DI counts as the whole total, so no key value can match. */
  int other_ratio_set = 0;
  for (int i = 1; i < n_ratios; i++)
    if (initial_ratios[i] >= 0.) other_ratio_set = 1;
  if (initial_ratios[0] < 0. && other_ratio_set)
    error(
        "GeajayCooling:initial_di_to_h_ratio is not set, but another initial "
        "D ratio is. An unset initial_di_to_h_ratio counts as the whole "
        "deuterium total of geajay (%.9g), so the D ratios give %.9g, and "
        "geajay rescales the deuterium to its total at the first call. Please "
        "set initial_di_to_h_ratio too, so that 2 x (sum of all D ratios) "
        "equals the key GeajayCooling:deuterium_to_hydrogen_mass_ratio.",
        wanted, total);

  error(
      "GeajayCooling:initial_di_to_h_ratio, initial_dii_to_h_ratio, "
      "initial_hdi_to_h_ratio and, with the network H_He_H2_D_ions, "
      "initial_dm_to_h_ratio and initial_hdii_to_h_ratio (number ratios to "
      "H) give a deuterium to hydrogen mass ratio of %.9g, but the total of "
      "geajay is %.9g and it rescales the deuterium to it at the first "
      "call. Set GeajayCooling:deuterium_to_hydrogen_mass_ratio to %.9g, or "
      "change the initial ratios so that 2 x their sum is %.9g.",
      total, wanted, total, wanted);
}

/**
 * @brief Initialises geajay.
 *
 * @param cooling The cooling properties to initialize
 */
void cooling_init_geajay(struct cooling_function_data *cooling) {

  geajay_chemistry_data *chemistry = &cooling->chemistry_data;

  /* Create a chemistry object for parameters and rate data. */
  if (geajay_global_set_default_chemistry_parameters(chemistry) == 0) {
    error("Error in geajay_global_set_default_chemistry_parameters.");
  }

  /* -1 is the library value for an unset G_0 */
  if (chemistry->interstellar_radiation_field != -1.)
    error(
        "The geajay library is too old: it still has a default G_0 "
        "(interstellar_radiation_field = %g instead of -1, unset). Rebuild "
        "with the geajay library branch that removes the default.",
        chemistry->interstellar_radiation_field);

  // Set parameter values for chemistry.
  chemistry->use_grackle = 1;
  chemistry->with_radiative_cooling = cooling->with_radiative_cooling;

  /* molecular network with H, He, D
   From Cloudy table */
  chemistry->primordial_chemistry = cooling->primordial_chemistry;
  chemistry->metal_cooling = cooling->with_metal_cooling;
  chemistry->UVbackground = cooling->with_uv_background;
  chemistry->three_body_rate = cooling->H2_three_body_rate;
  chemistry->cmb_temperature_floor = cooling->cmb_temperature_floor;
  chemistry->cie_cooling = cooling->H2_cie_cooling;
  chemistry->dust_chemistry = cooling->dust_model;
  chemistry->dust_to_gas_model = cooling->dust_to_gas_model;
  /* The library refuses remy_ruyer_2014 when no dust switch is on. The
   * attenuation of the background then needs the user's law only for its own
   * column, which the module computes, so the library gets linear. */
  if (!cooling_dust_switch_is_on(cooling) &&
      cooling->dust_background_attenuation ==
          GEAJAY_DUST_BACKGROUND_ATTENUATION_PER_BAND &&
      cooling->dust_to_gas_model == GEAJAY_DUST_TO_GAS_REMY_RUYER_2014)
    chemistry->dust_to_gas_model = GEAJAY_DUST_TO_GAS_LINEAR;
  chemistry->photoelectric_heating = cooling->photoelectric_heating_model;
  if (cooling->photoelectric_heating_rate >= 0.)
    chemistry->photoelectric_heating_rate = cooling->photoelectric_heating_rate;
  chemistry->h2_on_dust = cooling->H2_on_dust;
  chemistry->dust_recombination_cooling = cooling->dust_recombination_cooling;
  chemistry->H2_photodissociation_heating =
      cooling->H2_photodissociation_heating;
  chemistry->Compton_xray_heating = cooling->compton_xray_heating;
  chemistry->grackle_data_file = cooling->cloudy_table;
#ifdef HAVE_GEAJAY_FUV_TABLE_DEPLETION_FILE
  chemistry->fuv_table_depletion_file = cooling->fuv_table_depletion_file;
#endif

  if (cooling->reference_dust_to_gas_ratio > 0)
    chemistry->local_dust_to_gas_ratio = cooling->reference_dust_to_gas_ratio;

  /* radiative transfer */
#if COOLING_GEAJAY_MODE == 0
  if (cooling->rt_use_fields)
    error(
        "The parameter GeajayCooling:rt_use_fields cannot be "
        "set "
        "to 1 in geajay mode 0 !");
#endif

  chemistry->use_radiative_transfer = cooling->rt_use_fields;

  /* The ISRF gives the LW rate when H2 is tracked, the HII rate gives the
     ionization rate of the H and He species. Both are rate inputs of the
     radiative transfer fields. The flags come from the persistent members,
     so that a restart sets them again. */
  if ((cooling->with_ISRF && cooling->primordial_chemistry >= 2) ||
      (cooling->HII_couple_ionization_rate &&
       cooling->primordial_chemistry >= 1))
    chemistry->use_radiative_transfer = 1;

  /* The HII rates are of hydrogen only: the He rates are not an RT source */
  if (cooling->HII_couple_ionization_rate)
    chemistry->radiative_transfer_hydrogen_only = 1;

#if defined(WITH_MPI)
  /* The claim report across ranks does not carry the rates of the owner */
  if (cooling->HII_couple_ionization_rate) {
    int nr_nodes = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);
    if (nr_nodes > 1)
      error(
          "GEARFeedback:HII_couple_ionization_rate is not supported on more "
          "than one MPI rank (%d ranks requested): the cross-rank HII claim "
          "report does not carry the per-particle photoionization rate.",
          nr_nodes);
  }
#endif

  if (cooling->volumetric_heating_rates > 0)
    chemistry->use_volumetric_heating_rate = 1;

  if (cooling->specific_heating_rates > 0)
    chemistry->use_specific_heating_rate = 1;

  /* hydrogen fraction by mass */
  chemistry->HydrogenFractionByMass = cooling->HydrogenFractionByMass;

  if (cooling->deuterium_to_hydrogen_mass_ratio >= 0.)
    chemistry->DeuteriumToHydrogenRatio =
        cooling->deuterium_to_hydrogen_mass_ratio;
  if (cooling->primordial_chemistry >= 3)
    cooling_check_initial_deuterium(cooling);
  cooling_check_initial_hydrogen(cooling);

  chemistry->CaseBRecombination = cooling->case_b_recombination;

  /* hydro_gamma is a float: at 5/3 the library value keeps its double bits */
  const double adiabatic_index = hydro_gamma;
  if (fabs(adiabatic_index / chemistry->Gamma - 1.) > 1e-6)
    chemistry->Gamma = adiabatic_index;

  if (cooling->specific_heating_rates > 0 &&
      cooling->volumetric_heating_rates > 0)
    error(
        "You should specified either the specific or the volumetric "
        "heating rates, not both");

  /* self shielding */
  switch (cooling->uv_self_shielding) {
    case cooling_uv_self_shielding_density_threshold:
    case cooling_uv_self_shielding_none:
    case cooling_uv_self_shielding_HI_HeI_HeII_column:
      /* The column method is passed through the options of the context */
      chemistry->self_shielding_method = GEAJAY_UV_SHIELDING_NONE;
      break;
    case cooling_uv_self_shielding_HI:
    case cooling_uv_self_shielding_HI_HeI:
    case cooling_uv_self_shielding_HI_HeI_no_HeII:
      chemistry->self_shielding_method = (int)cooling->uv_self_shielding;
      break;
    default:
      error("Unknown self-shielding method %d.",
            (int)cooling->uv_self_shielding);
  }

#ifdef HAVE_GEAJAY_H2_TRANSPORTED_LW_RATE_SHIELDING
  chemistry->h2_transported_lw_rate_shielding =
      (int)cooling->h2_transported_lw_rate_shielding;
#endif

  chemistry->H2_self_shielding =
      cooling->h2_shielding_length_method ==
              cooling_h2_shielding_length_hybrid_chimes
          ? (int)cooling_h2_shielding_length_given
          : (int)cooling->h2_shielding_length_method;

  if (cooling->lw_background_j21 >= 0.)
    chemistry->LWbackground_intensity = cooling->lw_background_j21;
  chemistry->LWbackground_sawtooth_suppression =
      cooling->lw_background_sawtooth_suppression;
  if (cooling->uv_background_redshift_on > COOLING_GEAJAY_REDSHIFT_UNSET)
    chemistry->UVbackground_redshift_on = cooling->uv_background_redshift_on;
  if (cooling->uv_background_redshift_full_on > COOLING_GEAJAY_REDSHIFT_UNSET)
    chemistry->UVbackground_redshift_fullon =
        cooling->uv_background_redshift_full_on;
  if (cooling->uv_background_redshift_drop > COOLING_GEAJAY_REDSHIFT_UNSET)
    chemistry->UVbackground_redshift_drop =
        cooling->uv_background_redshift_drop;
  if (cooling->uv_background_redshift_off > COOLING_GEAJAY_REDSHIFT_UNSET)
    chemistry->UVbackground_redshift_off = cooling->uv_background_redshift_off;
  if (cooling->isrf_from_field || cooling->with_ISRF)
    chemistry->use_isrf_field = 1;
  if (cooling->isrf_habing >= 0.)
    chemistry->interstellar_radiation_field = cooling->isrf_habing;
  else if (cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND)
    /* The init refuses -1 when a term reads G_0; under per_band the background
       is added to this local field later by the library */
    chemistry->interstellar_radiation_field = 0.;

  /* Sub-cycle limit. Exceeding it is a failure that geajay retries, instead of
     a state integrated over only part of the time-step. */
  chemistry->max_iterations = cooling->max_substeps;
  chemistry->exit_after_iterations_exceeded = 1;
  chemistry->energy_change_limit = cooling->energy_change_limit;
  if (cooling->cheap_energy_update >= 0)
    chemistry->cheap_energy_update = cooling->cheap_energy_update;
  if (cooling->solver >= 0) chemistry->solver = cooling->solver;
  if (cooling->accurate_relative_tolerance > 0.)
    chemistry->accurate_relative_tolerance =
        cooling->accurate_relative_tolerance;
  if (cooling->accurate_absolute_tolerance > 0.)
    chemistry->accurate_absolute_tolerance =
        cooling->accurate_absolute_tolerance;

  /* The options of "per_band" start from the parameters as set here */
  const geajay_chemistry_data chemistry_as_set = *chemistry;

  if (geajay_initialize_chemistry_data(&cooling->chemistry_data,
                                       &cooling->chemistry_rates,
                                       &cooling->units) == 0) {
    error("Error in geajay_initialize_chemistry_data: %s",
          geajay_last_error_message());
  }

  /* geajay resolves a negative hydrogen mass fraction to its own value */
  cooling->HydrogenFractionByMass =
      cooling->chemistry_data.HydrogenFractionByMass;
  cooling_check_initial_helium(cooling);

#if defined(GEAR_SUBGRID_RADIATION_ISRF)
  /* The transport scales its dust opacity with the same solar value */
  if (cooling->with_ISRF &&
      fabs(cooling->chemistry_data.SolarMetalFractionByMass /
               RADIATION_GRACKLE_SOLAR_METAL_FRACTION -
           1.) > 1e-6)
    error(
        "The solar metal mass fraction of geajay (%g) differs from the one "
        "of the ISRF transport (%g): the dust opacity and the dust heating "
        "would use different dust-to-gas ratios.",
        cooling->chemistry_data.SolarMetalFractionByMass,
        RADIATION_GRACKLE_SOLAR_METAL_FRACTION);
#endif

  /* Here, so that a restart pads the reloaded tables again */
  if (geajay_set_table_density_edge(&cooling->chemistry_rates,
                                    cooling->table_density_edge) == GEAJAY_FAIL)
    error("geajay refused GeajayCooling:table_density_edge: %s",
          geajay_last_error_message());

  if (geajay_table_density_range(
          &cooling->chemistry_rates, &cooling->table_density_min_Hpcm3,
          &cooling->table_density_max_Hpcm3) == GEAJAY_FAIL)
    error("geajay could not give the density range of the Cloudy table.");
  cooling->table_edge_density =
      cooling->table_density_max_Hpcm3 * cooling->proton_mass_cgs /
      (cooling->HydrogenFractionByMass * cooling->units.density_units);

  if (!cooling_channel_count_matches())
    error(
        "The geajay library has a different number of energy rate channels "
        "than the geajay header this SWIFT was compiled with (%d). Rebuild "
        "SWIFT against the installed library.",
        (int)GEAJAY_RATE_NCHANNELS);

  geajay_context_error context_error;
  if (cooling->background_mode == GEAJAY_BACKGROUND_MODE_GRACKLE &&
      cooling->uv_self_shielding !=
          cooling_uv_self_shielding_HI_HeI_HeII_column)
    cooling->context = geajay_context_create(&cooling->chemistry_data,
                                             &cooling->chemistry_rates,
                                             &cooling->units, &context_error);
  else
    cooling->context = cooling_create_options_context(
        cooling, &chemistry_as_set, cooling->uv_shielding_length_method,
        &context_error);
  if (cooling->context == NULL)
    error("geajay refused the chemistry parameters (error %d)%s: %s",
          (int)context_error,
          cooling->uv_self_shielding ==
                  cooling_uv_self_shielding_HI_HeI_HeII_column
              ? " (with GeajayCooling:uv_self_shielding: HI_HeI_HeII_column, "
                "see the keys GeajayCooling:uv_shielding_*)"
              : "",
          geajay_last_error_message());

  /* A sink is shielded over its cut-off radius, which a Jeans context
     ignores */
  cooling->sink_context = NULL;
#ifdef SINK_GEAR
  if (cooling->uv_self_shielding ==
          cooling_uv_self_shielding_HI_HeI_HeII_column &&
      cooling->uv_shielding_length_method == GEAJAY_UV_SHIELDING_LENGTH_JEANS) {
    cooling->sink_context = cooling_create_options_context(
        cooling, &chemistry_as_set, GEAJAY_UV_SHIELDING_LENGTH_GIVEN,
        &context_error);
    if (cooling->sink_context == NULL)
      error("geajay refused the sink context (error %d): %s",
            (int)context_error, geajay_last_error_message());
  }
#endif

  if (cooling->redshift != -1 &&
      (geajay_context_set_redshift(cooling->context, cooling->redshift) ==
           GEAJAY_FAIL ||
       (cooling->sink_context != NULL &&
        geajay_context_set_redshift(cooling->sink_context, cooling->redshift) ==
            GEAJAY_FAIL)))
    error("Invalid redshift %g for geajay.", cooling->redshift);

  geajay_context_set_subcycle_on_failure(cooling->context,
                                         cooling->subcycle_on_failure);
  if (cooling->sink_context != NULL)
    geajay_context_set_subcycle_on_failure(cooling->sink_context,
                                           cooling->subcycle_on_failure);

  cooling_init_species_layout(&cooling->layout);
  if (geajay_context_check_layout(cooling->context, &cooling->layout,
                                  sizeof(struct xpart)) == GEAJAY_FAIL)
    error("The species layout of the xpart does not fit the geajay context.");

  cooling_geajay_dust_to_gas_ratio_on = cooling_dust_is_used(cooling);

  cooling->cosmic_ray_context = NULL;
  cooling_geajay_cosmic_rays_on =
      cooling->cosmic_ray_settings.network != GEAJAY_COSMIC_RAYS_OFF;
  cooling_geajay_cosmic_ray_per_particle =
      cooling_geajay_cosmic_rays_on &&
      cooling->cosmic_ray_source == cooling_cosmic_ray_source_per_particle;
  cooling_geajay_cosmic_ray_fire2 =
      cooling_geajay_cosmic_rays_on &&
      cooling->cosmic_ray_source == cooling_cosmic_ray_source_fire2;
  cooling_geajay_cosmic_ray_energy_density =
      cooling_geajay_cosmic_rays_on &&
      cooling->cosmic_ray_settings.input ==
          GEAJAY_COSMIC_RAY_INPUT_ENERGY_DENSITY;
  if (cooling_geajay_cosmic_rays_on) {
    cooling->cosmic_ray_context = geajay_cosmic_ray_reduced_context_create(
        cooling->context, &cooling->cosmic_ray_settings, &context_error);
    if (cooling->cosmic_ray_context == NULL)
      error("geajay refused the cosmic-ray options (error %d): %s",
            (int)context_error, geajay_last_error_message());
  }
}

/**
 * @brief Initialises the cooling properties.
 *
 * @param parameter_file The parsed parameter file.
 * @param us The current internal system of units.
 * @param phys_const The physical constants in internal units.
 * @param hydro_props The properties of the hydro scheme.
 * @param cooling The cooling properties to initialize
 */
void cooling_init_backend(struct swift_params *parameter_file,
                          const struct unit_system *us,
                          const struct phys_const *phys_const,
                          const struct hydro_props *hydro_props,
                          struct cooling_function_data *cooling) {

  /* read parameters */
  cooling_read_parameters(parameter_file, cooling, phys_const, us);

  /* Set up the units system. */
  cooling_init_units(us, phys_const, cooling);

  /* Set up geajay */
  cooling_init_geajay(cooling);

  /* No skipped time until the engine sets its time-line (e.g. unit tests) */
  cooling->ti_current = 0;
  cooling->time_base = 0.;
  cooling->with_cosmology = 0;

  if (engine_rank == 0 && cooling->h2_shielding_length_method ==
                              cooling_h2_shielding_length_hybrid_chimes) {
    /* The Jeans length of geajay, with the mean molecular weight and the
       adiabatic index of the HYBRID-CHIMES column, for comparison. */
    const double kB_cgs =
        phys_const->const_boltzmann_k *
        units_cgs_conversion_factor(us, UNIT_CONV_ENERGY) /
        units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);
    const double G_cgs =
        phys_const->const_newton_G *
        pow(units_cgs_conversion_factor(us, UNIT_CONV_LENGTH), 3.) /
        (units_cgs_conversion_factor(us, UNIT_CONV_MASS) *
         pow(units_cgs_conversion_factor(us, UNIT_CONV_TIME), 2.));
    const double pc_cgs = 3.0857e18;
    const double X_H = cooling->HydrogenFractionByMass;
    const double mu = GEAJAY_HYBRID_CHIMES_MEAN_MOLECULAR_WEIGHT;
    const double n_H_cgs[2] = {10., 1000.};
    for (int i = 0; i < 2; i++) {
      const double rho_cgs = n_H_cgs[i] * cooling->proton_mass_cgs / X_H;
      const double jeans_cgs =
          sqrt(GEAJAY_HYBRID_CHIMES_GAMMA * M_PI * kB_cgs * 100. /
               (G_cgs * mu * cooling->proton_mass_cgs * rho_cgs));
      const double length_internal = cooling_hybrid_chimes_length(
          cooling, 100., rho_cgs / cooling->units.density_units, 0.);
      message(
          "HYBRID-CHIMES length at T = 100 K, n_H = %g cm^-3, z = 0: %g pc; "
          "Jeans length (mu = %g, gamma = 5/3): %g pc",
          n_H_cgs[i], length_internal * cooling->units.length_units / pc_cgs,
          mu, jeans_cgs / pc_cgs);
    }
  }
}

/**
 * @brief Clean-up the memory allocated for the cooling routines
 *
 * @param cooling the cooling data structure.
 */
void cooling_clean(struct cooling_function_data *cooling) {
  geajay_cosmic_ray_reduced_context_free(cooling->cosmic_ray_context);
  cooling->cosmic_ray_context = NULL;
  if (cooling->sink_context != NULL) geajay_context_free(cooling->sink_context);
  cooling->sink_context = NULL;
  geajay_context_free(cooling->context);
  cooling->context = NULL;

  /* Clean up the rate data. This is a call to a geajay function */
  geajay_free_chemistry_data(&cooling->chemistry_data,
                             &cooling->chemistry_rates);
}

/*! Version of the restart layout record of the cooling. Restart files
 * written before the record existed (network H_He_H2_D_ions) are refused. 2:
 * the cosmic-ray source mode and its fixed energy density are in the struct.
 * 3: with_radiative_cooling is in the struct. 4: isrf_habing is in the
 * struct. 5: fuv_table_depletion_file is in the struct. */
#define COOLING_GEAJAY_RESTART_FORMAT 5

/*! The advice of the restart refusals: a start from a snapshot sets every
 * species from the parameter file. */
#define COOLING_GEAJAY_RESTART_ADVICE                                        \
  "Start again from the initial conditions. A start from a snapshot is for " \
  "debugging and optimisation only: it sets every species from the "         \
  "parameter file, and cosmological initial conditions carry no "            \
  "abundances, so real physics never restarts from a snapshot."

/*! Record written before the cooling struct in a restart file. */
struct cooling_restart_layout {

  /*! Tag, to recognise the record */
  char magic[8];

  /*! Version of this record */
  int format;

  /*! COOLING_GEAJAY_MODE of the writer */
  int mode;

  /*! Number of species stored per particle by the writer */
  int n_species;

  /*! sizeof(struct cooling_function_data) of the writer */
  size_t cooling_size;

  /*! sizeof(struct cooling_xpart_data) of the writer */
  size_t xpart_size;
};

/**
 * @brief The layout record of this build.
 *
 * @param layout (return) The record.
 */
static void cooling_get_restart_layout(struct cooling_restart_layout *layout) {

  memset(layout, 0, sizeof(*layout));
  memcpy(layout->magic, "GEAJAYC", 8);
  layout->format = COOLING_GEAJAY_RESTART_FORMAT;
  layout->mode = COOLING_GEAJAY_MODE;
#if COOLING_GEAJAY_MODE > 4
#error \
    "The species count formula and the output list of the geajay cooling hold up to COOLING_GEAJAY_MODE 4."
#endif
  layout->n_species =
      COOLING_GEAJAY_MODE <= 0 ? 0 : 6 + 3 * (COOLING_GEAJAY_MODE - 1);
  layout->cooling_size = sizeof(struct cooling_function_data);
  layout->xpart_size = sizeof(struct cooling_xpart_data);
}

/**
 * @brief Write a cooling struct to the given FILE as a stream of bytes.
 *
 * A record of the layout (network, number of species, struct sizes) comes
 * first, so that a restart of another layout stops with a clear message.
 *
 * @param cooling the struct
 * @param stream the file stream
 */
void cooling_struct_dump(const struct cooling_function_data *cooling,
                         FILE *stream) {
  struct cooling_restart_layout layout;
  cooling_get_restart_layout(&layout);
  restart_write_blocks(&layout, sizeof(layout), 1, stream, "cooling layout",
                       "cooling layout");

  restart_write_blocks((void *)cooling, sizeof(struct cooling_function_data), 1,
                       stream, "cooling", "cooling function");
}

/**
 * @brief Restore a hydro_props struct from the given FILE as a stream of
 * bytes.
 *
 * Stops if the layout record is missing, damaged or differs from this build.
 * A file written before the record existed starts with the cooling struct:
 * the length in the header of its first block differs from the record size.
 *
 * @param cooling the struct
 * @param stream the file stream
 * @param cosmo #cosmology structure
 */
void cooling_struct_restore(struct cooling_function_data *cooling, FILE *stream,
                            const struct cosmology *cosmo) {
  struct cooling_restart_layout stored, mine;
  cooling_get_restart_layout(&mine);

  /* The first member of a restart block header is the data length. */
  const long start = ftell(stream);
  size_t first_len = 0;
  if (start >= 0 && fread(&first_len, sizeof(first_len), 1, stream) == 1 &&
      first_len != sizeof(stored))
    error(
        "The restart file has no geajay layout record: it was written by a "
        "SWIFT before the geajay layout record (network H_He_H2_D_ions) and "
        "SWIFT refuses it. " COOLING_GEAJAY_RESTART_ADVICE);
  if (start >= 0) fseek(stream, start, SEEK_SET);

  restart_read_blocks(&stored, sizeof(stored), 1, stream, NULL,
                      "cooling layout record: the file has no record or a "
                      "damaged one");
  if (memcmp(stored.magic, mine.magic, sizeof(mine.magic)) != 0)
    error(
        "The cooling layout record of the restart file is not a geajay "
        "record: the restart file is corrupt or not from this cooling.");
  if (stored.format != mine.format || stored.mode != mine.mode ||
      stored.n_species != mine.n_species ||
      stored.cooling_size != mine.cooling_size ||
      stored.xpart_size != mine.xpart_size)
    error(
        "The restart file was written with another geajay cooling layout "
        "(record format %d, network %d, %d species per particle, cooling "
        "struct %zu bytes, particle cooling data %zu bytes). This SWIFT has "
        "record format %d, network %d, %d species, %zu bytes, %zu bytes. "
        "SWIFT refuses it. " COOLING_GEAJAY_RESTART_ADVICE,
        stored.format, stored.mode, stored.n_species, stored.cooling_size,
        stored.xpart_size, mine.format, mine.mode, mine.n_species,
        mine.cooling_size, mine.xpart_size);

  restart_read_blocks((void *)cooling, sizeof(struct cooling_function_data), 1,
                      stream, NULL, "cooling function");

  /* A run without cooling dumps a zeroed struct: there is no geajay to set
   * up. */
  if (cooling->cloudy_table[0] == '\0') return;

  /* Set up geajay: the context pointer read above is stale */
  cooling_init_geajay(cooling);
}

/**
 * @brief Get the physical density of the #part passed to geajay.
 *
 * A positive maximal_density caps it, as in the Grackle module.
 * The first particle of a run above the density range of the Cloudy table
 * prints a warning. Its n_H is X_H rho / m_p, close to the n_H of geajay,
 * which sums the hydrogen species.
 *
 * Note: This function is called in cooling_time() and cooling_new_energy().
 *
 * @param p #part data.
 * @param cosmo #cosmology data structure.
 * @param cooling #cooling_function_data struct.
 */
double cooling_get_physical_density(
    const struct part *p, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling) {

  double part_density = hydro_get_physical_density(p, cosmo);
  const double cooling_max_density = cooling->maximal_density;

#ifdef SWIFT_DEBUG_CHECKS
  if (cooling_max_density > 0.0 && part_density > cooling_max_density) {
    warning(
        "Gas particle %lld physical density (%e) is higher than the maximal "
        "physical density set in the parameter files (%e).",
        p->id, part_density, cooling_max_density);
  }
#endif
  if (cooling_max_density > 0.0)
    part_density = fmin(part_density, cooling_max_density);

  if (part_density > cooling->table_edge_density &&
      !cooling_geajay_table_edge_warned &&
      atomic_cas(&cooling_geajay_table_edge_warned, 0, 1) == 0)
    warning(
        "Gas particle %lld has n_H = %e cm^-3, above the Cloudy table range "
        "(%e cm^-3): the table lookup %s. Printed once per rank, and again "
        "after a restart.",
        p->id,
        cooling->table_density_max_Hpcm3 * part_density /
            cooling->table_edge_density,
        cooling->table_density_max_Hpcm3,
        cooling->table_density_edge == GEAJAY_TABLE_EDGE_EDGE
            ? "holds the edge value"
            : "extrapolates");

  return part_density;
}
