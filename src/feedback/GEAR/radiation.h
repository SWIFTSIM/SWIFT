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
#ifndef SWIFT_RADIATION_GEAR_H
#define SWIFT_RADIATION_GEAR_H

/**
 * @file src/feedback/GEAR/radiation.h
 * @brief Subgrid radiation feedback for GEAR. This file contains functions to
 * compute quantities for the radiation feedback.
 */

#include "../../feedback_properties.h"
#include "cooling_properties.h"
#include "hdf5_functions.h"
#include "hydro.h"
#include "minmax.h"
#include "part.h"
#include "physical_constants.h"
#include "radiation_isrf.h"
#include "radiation_selection.h"
#include "stellar_evolution_struct.h"
#include "units.h"

#include <float.h>

/*! Scale of the dot_N_ion tables: they store (raw value / this factor) to fit
    float, and every reader multiplies back. */
#define RADIATION_DOT_N_ION_TABLE_SCALING 1e50

/*! Lifetime of an ionization tag, in rebuild intervals. Must exceed 1 so the
    tag outlives the gap to its star's next rebuild pass. */
#define RADIATION_TAG_LIFETIME_INTERVALS 2.0

/*! Ratio of the internal energy after this step's hydrodynamic heating to the
    photoionized internal energy above which the cooling drops the ionization
    tag, so that gas heated by another source (e.g. a supernova or a shock)
    cools by its own physics. Must exceed the step-to-step jump of
    the photoionized energy of held gas: 2.1 when the equilibrium mean
    molecular weight of Grackle mode 0 switches between 1.23 and 0.59. */
#define RADIATION_TAG_RELEASE_ENERGY_RATIO 3.0

/*! Lifetime of an LW/PE illumination episode, in integer timesteps of the
    illuminating star. Must exceed 1 so it outlives the gap to the star's next
    visit. */
#define RADIATION_ISRF_TAG_LIFETIME_INTERVALS 2

/*! Ceiling, in rebuild cadences, on the interval the per-pass photon budget
    is integrated over. Photons emitted while the star's cell held no gas
    escaped and must not be handed to the next pass. */
#define HII_DT_BACK_MAX_INTERVALS 2.0

/*! Floor applied to a Data/Radiation CGS value before log10(). It matches
    pychem's `_LOG_FLOOR` bit for bit, so a native-zero entry means the same in
    both codes. Applied to the CGS value, before the unit conversion. */
#define RADIATION_LOG_FLOOR_CGS 1e-300

/*! Mean mass per hydrogen nucleon (He included), in proton masses. It pairs
    with the per-hydrogen dust cross-sections below. It is not the run's
    hydrogen fraction: the dust-to-gas mass ratio cancels the composition. */
#define RADIATION_MU_H 1.4

/*! Dust cross-section per hydrogen nucleon, cm^2: PE (6-11.2 eV) and
    Lyman-Werner (11.2-13.6 eV). Both values are from Kim et al. 2023,
    Table 3. The PE value is also the default of the geajay dust background
    (src/cooling/geajay/cooling_io.h). */
#define RADIATION_SIGMA_D_PE_CGS 8.6e-22
#define RADIATION_SIGMA_D_LW_CGS 1.5e-21

/*! Grackle's solar metal mass fraction (SolarMetalFractionByMass), used to
    scale the dust-to-gas ratio as Grackle does. */
#define RADIATION_GRACKLE_SOLAR_METAL_FRACTION 0.01295

/*! Grackle's default local_dust_to_gas_ratio (Pollack et al. 1994), used when
    GrackleCooling:local_dust_to_gas_ratio is unset. */
#define RADIATION_GRACKLE_DEFAULT_DUST_TO_GAS_RATIO 0.009387

/**
 * @brief Dust-to-gas ratio relative to the Milky Way, following Grackle:
 * `(fgr/fgr_default) * Z/z_solar`.
 *
 * See #RADIATION_GRACKLE_DEFAULT_DUST_TO_GAS_RATIO.
 *
 * @param Z Gas metal mass fraction.
 * @param local_dust_to_gas_ratio Resolved chemistry_data value, not the raw
 * `-1` sentinel.
 * @return Dust-to-gas ratio relative to the Milky Way.
 */
__attribute__((always_inline)) INLINE static float
radiation_get_dust_to_gas_ratio_relative_to_MW(float Z,
                                               float local_dust_to_gas_ratio) {
  const float D_relative_Z =
      max(Z, 0.f) / RADIATION_GRACKLE_SOLAR_METAL_FRACTION;
  return D_relative_Z * (local_dust_to_gas_ratio /
                         (float)RADIATION_GRACKLE_DEFAULT_DUST_TO_GAS_RATIO);
}

/*! Habing flux, erg/s/cm^2: G0=1 is this flux over the PE+LW bands. */
#define RADIATION_HABING_FLUX_CGS 1.6e-3

/*! H2 Lyman-Werner photodissociation coefficient sigma_H2/E_LW, cm^2 erg^-1,
    for the Draine (1978) field. The particle carries only the LW energy flux,
    so the rate depends on this quotient alone. Mean of three computations,
    1.4425e-7 +- 1.9%: an H2 line-list integral (Abgrall et al. 2000),
    Sternberg et al. 2014 (ApJ 790:10) and Draine & Bertoldi 1996 (Table 2).
    A hotter spectrum raises the coefficient (+17% for a 2e4 K blackbody). See
    theory/GEAR/Radiation/04_isrf_packet_transport.tex. */
#define RADIATION_SIGMA_H2_OVER_E_LW_CGS 1.4425206587e-07

/*! Representative Lyman-Werner photon energy, eV (Kim et al. 2023, Table 3).
    Not used by the dissociation rate. */
#define RADIATION_LW_PHOTON_ENERGY_EV 12.2

/*! Effective H2 LW cross section, cm^2: the quotient above times
    #RADIATION_LW_PHOTON_ENERGY_EV in erg. The rate does not read it. It is a
    literal so the check scripts can parse it; a unit test asserts it equals
    the product. */
#define RADIATION_SIGMA_H2_LW_CGS 2.8196309e-18

/*! Metallicity mass fraction at which the diagnostic mean LW photon energy is
    read from a 2D table (#radiation_set_LW_photon_energy_cgs). The gas particle
    is source-anonymous, so one representative rung is used. */
#define RADIATION_LW_PHOTON_ENERGY_REFERENCE_METALLICITY 0.014

/*! Relative epsilon by which a 2D IMF-integrated query mass is nudged below
    the table's top mass edge, so an exact mass_max query takes the blended
    branch of interpolate_2d(). */
#define RADIATION_2D_EDGE_EPS 1e-5f

/*! PE/LW band lower edges, eV. Photons redshift downward through these
    energies (fixed in physical energy). See
    theory/GEAR/Radiation/04_isrf_packet_transport.tex. */
#define RADIATION_PE_BAND_LOWER_EDGE_EV 6.0
#define RADIATION_LW_BAND_LOWER_EDGE_EV 11.2

/*! LW band upper edge, eV: the HI ionisation threshold. The PE upper edge is
    #RADIATION_LW_BAND_LOWER_EDGE_EV. */
#define RADIATION_LW_BAND_UPPER_EDGE_EV 13.6

/*! #RADIATION_LW_BAND_UPPER_EDGE_EV in erg. */
#define RADIATION_LW_BAND_UPPER_EDGE_CGS 2.1789602e-11

/*! HI ionisation energy in erg (13.598 eV), the energy per atom the ionized
    floor temperature is built from. It differs from
    #RADIATION_LW_BAND_UPPER_EDGE_CGS (13.6 eV); the two are not merged so
    that no result changes. */
#define RADIATION_HI_IONIZATION_ENERGY_CGS 2.17872e-11

/*! The band lower edges in erg (1 eV = 1.602176634e-12 erg), hardcoded because
    eV is not an internal unit. They enter only a dimensionless ratio. */
#define RADIATION_PE_BAND_LOWER_EDGE_CGS 9.6130598e-12
#define RADIATION_LW_BAND_LOWER_EDGE_CGS 1.7944378e-11

/*! Fallback band-edge weights lambda_E(PE), lambda_E(LW), lambda_N(LW). They
    initialise the #feedback_props band_edge weights and are used when the
    table's Integrated_L_PE or Integrated_L_LW denominator vanishes.
    lambda_E(b) = 1 + Lambda_b * E_lo(b)/<E>_b (theory/GEAR/Radiation/
    04_isrf_packet_transport.tex). The values are the young-population end of
    the spectral family, which dominates the LW luminosity. An aged
    population's Lambda_LW reaches about 18.3, 3x higher. The bias against a
    population average is not sized. */
#define RADIATION_BAND_EDGE_WEIGHT_PE_DEFAULT 2.154
#define RADIATION_BAND_EDGE_WEIGHT_LW_DEFAULT 6.508
#define RADIATION_BAND_EDGE_PHOTON_WEIGHT_LW_DEFAULT 6.0

/**
 * @brief Read-time grid metadata shared by the datasets of a Data/Radiation
 * HDF5 group. Rebuilt on every read, not stored in #radiation.
 */
struct radiation_grid_metadata {
  /*! "M" (mass-only) or "M,Z" (mass x metallicity). */
  char dimensionality[8];

  /*! Is this a 2D ("M,Z") table? */
  int is_2d;

  /*! log10(mass grid minimum). */
  float log_mass_min;

  /*! log10 mass grid step. */
  float mass_step;

  /*! Number of mass grid points. */
  int n_mass;

  /*! Number of metallicity grid points (0 for a 1D table). */
  int n_metallicity;

  /*! Metallicity grid (mass fraction, NULL for 1D). Increasing and positive,
      not log-uniform, so 2D tables keep it as their own axis. */
  float *metallicity;

  /*! Mass-axis boundary condition for "Luminosity" (2D only). The metallicity
      axis always clamps. */
  enum interpolate_boundary_condition edge_policy_luminosity;

  /*! Mass-axis boundary condition for "Q_H" (2D only), read from the generic
      edge_policy_q_h_below/above attributes written by pychem. */
  enum interpolate_boundary_condition edge_policy_q_h;

  /*! Mass-axis boundary condition for "DotEExcess" (2D only). It may differ
      from #edge_policy_q_h. */
  enum interpolate_boundary_condition edge_policy_mean_excess_energy;

  /*! Mass-axis boundary condition for "Teff" (2D only, if present). */
  enum interpolate_boundary_condition edge_policy_effective_temperature;

  /*! Mass-axis boundary condition for "L_PE" (2D only, if present). It has its
      own attribute pair, separate from #edge_policy_luminosity. */
  enum interpolate_boundary_condition edge_policy_luminosity_PE;

  /*! Mass-axis boundary condition for "L_LW" (2D only, if present). */
  enum interpolate_boundary_condition edge_policy_luminosity_LW;
};

/**
 * @brief The run-wide inputs of the gas getters of the HII scheme.
 */
struct radiation_gas_context {

  /*! Physical constants. */
  const struct phys_const *phys_const;

  /*! Hydro scheme properties. */
  const struct hydro_props *hydro_props;

  /*! Unit system. */
  const struct unit_system *us;

  /*! Cosmological model. */
  const struct cosmology *cosmo;

  /*! Cooling function properties. */
  const struct cooling_function_data *cooling;
};

/*----------------------------------------------------------------------------*/
/* HII regions (--with-subgrid-radiation part hii)                            */
/*----------------------------------------------------------------------------*/

#ifdef GEAR_SUBGRID_RADIATION_HII

double radiation_get_part_number_hydrogen_atoms(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp);

double radiation_get_part_number_neutral_hydrogen_atoms(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp);

double radiation_get_part_rate_to_fully_ionize(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp);

double radiation_get_part_ionized_internal_energy(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp);

double radiation_get_part_mean_molecular_weight(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp);

double radiation_get_case_b_recombination_coefficient_cgs(const double T);

double radiation_get_ionized_gas_temperature_K(const double Z);

double radiation_get_photoionization_rate_coefficient_from_flux_HI(
    const struct unit_system *us, const double ionizing_flux_HI);

void radiation_tag_part_as_ionized(struct part *p, struct xpart *xp,
                                   long long star_id, double end_time,
                                   float excess_photon_energy_HI,
                                   float photoionization_rate_HI);
void radiation_reset_part_ionized_tag(struct part *p, struct xpart *xp);
char radiation_is_part_tagged_as_ionized(const struct part *p,
                                         const struct xpart *xp);
void radiation_mark_part_claimed_since_drift(struct part *p);
void radiation_clear_part_claimed_since_drift(struct part *p);
float radiation_hii_claim_part_timestep(const struct part *p,
                                        const struct engine *e);
double radiation_get_part_ionized_end_time(const struct part *p,
                                           const struct xpart *xp);
long long radiation_get_part_ionized_star_id(const struct part *p,
                                             const struct xpart *xp);
float radiation_get_part_excess_photon_energy_HI(const struct part *p,
                                                 const struct xpart *xp);
float radiation_get_part_photoionization_rate_coefficient(
    const struct part *p, const struct xpart *xp);
void radiation_set_ionizing_photon_rate(struct spart *sp,
                                        double dot_N_ion_total,
                                        int n_HII_pixels);
void radiation_open_ionizing_photon_budget(struct spart *sp, double dt_back);
void radiation_resync_ionizing_photon_rate_cache(struct spart *sp);
double radiation_consume_ionizing_photons(struct spart *sp, int pixel,
                                          double Delta_N_ion);

/**
 * @brief Set the mean photon energy above 13.6 eV of a star, in erg.
 *
 * @param sp The #spart.
 * @param E The energy.
 */
__attribute__((always_inline)) INLINE static void
radiation_set_star_mean_excess_photon_energy_HI(struct spart *sp,
                                                const float E) {
  sp->feedback_data.radiation.mean_excess_photon_energy_HI = E;
}

/**
 * @brief Mark whether a star runs the HII ionization loop this step.
 *
 * @param sp The #spart.
 * @param flag 1 to run it, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static void
radiation_set_star_will_do_HII_ionization(struct spart *sp, const char flag) {
  sp->feedback_data.will_do_HII_ionization = flag;
}

#else /* GEAR_SUBGRID_RADIATION_HII */

/* Without the part: no gas is ever tagged, and the star carries no HII
   state. */

__attribute__((always_inline)) INLINE static double
radiation_get_part_ionized_internal_energy(
    const struct radiation_gas_context *gas, const struct part *p,
    const struct xpart *xp) {
  return 0.;
}
__attribute__((always_inline)) INLINE static void radiation_tag_part_as_ionized(
    struct part *p, struct xpart *xp, long long star_id, double end_time,
    float excess_photon_energy_HI, float photoionization_rate_HI) {}
__attribute__((always_inline)) INLINE static void
radiation_reset_part_ionized_tag(struct part *p, struct xpart *xp) {}
__attribute__((always_inline)) INLINE static char
radiation_is_part_tagged_as_ionized(const struct part *p,
                                    const struct xpart *xp) {
  return 0;
}
__attribute__((always_inline)) INLINE static void
radiation_mark_part_claimed_since_drift(struct part *p) {}
__attribute__((always_inline)) INLINE static void
radiation_clear_part_claimed_since_drift(struct part *p) {}
__attribute__((always_inline)) INLINE static float
radiation_hii_claim_part_timestep(const struct part *p,
                                  const struct engine *e) {
  return FLT_MAX;
}
__attribute__((always_inline)) INLINE static double
radiation_get_part_ionized_end_time(const struct part *p,
                                    const struct xpart *xp) {
  return 0.;
}
__attribute__((always_inline)) INLINE static long long
radiation_get_part_ionized_star_id(const struct part *p,
                                   const struct xpart *xp) {
  return 0;
}
__attribute__((always_inline)) INLINE static float
radiation_get_part_excess_photon_energy_HI(const struct part *p,
                                           const struct xpart *xp) {
  return 0.f;
}
__attribute__((always_inline)) INLINE static float
radiation_get_part_photoionization_rate_coefficient(const struct part *p,
                                                    const struct xpart *xp) {
  return 0.f;
}
__attribute__((always_inline)) INLINE static void
radiation_set_ionizing_photon_rate(struct spart *sp, double dot_N_ion_total,
                                   int n_HII_pixels) {}
__attribute__((always_inline)) INLINE static void
radiation_set_star_mean_excess_photon_energy_HI(struct spart *sp,
                                                const float E) {}
__attribute__((always_inline)) INLINE static void
radiation_set_star_will_do_HII_ionization(struct spart *sp, const char flag) {}

#endif /* GEAR_SUBGRID_RADIATION_HII */

/**
 * @brief Why a photoionized tag was released.
 */
enum radiation_tag_release_cause {

  /*! Gas heated above #RADIATION_TAG_RELEASE_ENERGY_RATIO times its floor. */
  radiation_tag_release_heated,

  /*! The tag end time passed while the gas was held at its floor. */
  radiation_tag_release_expired_held,

  /*! The tag end time passed after Grackle solved with the rate-coupled
      rates. */
  radiation_tag_release_expired_rate_coupled,

  radiation_tag_release_cause_count
};

#if defined(GEAR_SUBGRID_RADIATION_HII) && defined(SWIFT_DEBUG_CHECKS)
void radiation_count_tag_release(enum radiation_tag_release_cause cause);
double radiation_get_tag_release_count(enum radiation_tag_release_cause cause);
void radiation_tag_release_reduce(void);
void radiation_tag_release_report(void);
#else
__attribute__((always_inline)) INLINE static void radiation_count_tag_release(
    enum radiation_tag_release_cause cause) {}
__attribute__((always_inline)) INLINE static void radiation_tag_release_reduce(
    void) {}
__attribute__((always_inline)) INLINE static void radiation_tag_release_report(
    void) {}
#endif

/*----------------------------------------------------------------------------*/
/* Sobolev length (--with-subgrid-radiation part isrf or sobolev)             */
/*----------------------------------------------------------------------------*/

/**
 * @brief Sobolev length rho / |grad rho|, between a floor and a cap.
 *
 * The test needs no division, so a zero gradient gives the cap exactly under
 * -ffast-math. The SPH gradient cannot resolve a density change below the
 * particle spacing, so no shorter length is returned.
 *
 * @param rho Density, above 0.
 * @param grad_norm Norm of the density gradient, finite and at least 0.
 * @param floor The particle spacing, in the length unit of rho / grad_norm.
 * @param cap The cap, above floor, in the same unit.
 * @return max(min(rho / grad_norm, cap), floor).
 */
__attribute__((always_inline)) INLINE static double radiation_sobolev_length(
    const double rho, const double grad_norm, const double floor,
    const double cap) {
  if (grad_norm * cap <= rho) return cap;
  return fmax(rho / grad_norm, floor);
}

#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV

/**
 * @brief First-init of the density gradient sum and the Sobolev length of a
 * particle: no gradient summed yet.
 *
 * @param p The #part.
 */
__attribute__((always_inline)) INLINE static void
radiation_first_init_density_gradient(struct part *p) {
  p->feedback_data.density_gradient_sum[0] = 0.f;
  p->feedback_data.density_gradient_sum[1] = 0.f;
  p->feedback_data.density_gradient_sum[2] = 0.f;
  p->feedback_data.sobolev_length = -1.f;
}

/**
 * @brief Close the density gradient sum of a particle after its gradient loop:
 * store its comoving Sobolev length, between the particle spacing h / eta and
 * the kernel support radius kernel_gamma h, and zero the sum for the next
 * loop.
 *
 * @param p The #part.
 * @param constants The #radiation_packet_constants, or NULL.
 */
__attribute__((always_inline)) INLINE static void
radiation_end_density_gradient(
    struct part *p, const struct radiation_packet_constants *constants) {
  if (constants == NULL || !constants->density_gradient) return;

  float *sum = p->feedback_data.density_gradient_sum;
  const double sum_norm =
      sqrt((double)sum[0] * sum[0] + (double)sum[1] * sum[1] +
           (double)sum[2] * sum[2]);

  /* In double: h^-(d+1) overflows a float for a small h. */
  const double grad_norm =
      sum_norm * pow(1. / (double)p->h, hydro_dimension + 1.);
  p->feedback_data.sobolev_length = (float)radiation_sobolev_length(
      hydro_get_comoving_density(p), grad_norm,
      constants->sobolev_floor_over_h * p->h, kernel_gamma * p->h);

  sum[0] = 0.f;
  sum[1] = 0.f;
  sum[2] = 0.f;
}

/**
 * @brief Has a gradient loop set the Sobolev length of a particle?
 *
 * @param p The #part.
 */
__attribute__((always_inline)) INLINE static int
radiation_part_has_sobolev_length(const struct part *p) {
  return p->feedback_data.sobolev_length >= 0.f;
}

/**
 * @brief Comoving Sobolev length of a gas particle from its last gradient
 * loop, between the particle spacing and the kernel support radius
 * kernel_gamma h. The cap before the first gradient loop.
 *
 * @param p The #part.
 */
__attribute__((always_inline)) INLINE static double
radiation_get_part_sobolev_length(const struct part *p) {
  if (!radiation_part_has_sobolev_length(p)) return kernel_gamma * p->h;
  return p->feedback_data.sobolev_length;
}

#else /* GEAR_SUBGRID_RADIATION_SOBOLEV */

/* Without the density gradient: every length is the cap. */

__attribute__((always_inline)) INLINE static void
radiation_first_init_density_gradient(struct part *p) {}
__attribute__((always_inline)) INLINE static void
radiation_end_density_gradient(
    struct part *p, const struct radiation_packet_constants *constants) {}
__attribute__((always_inline)) INLINE static int
radiation_part_has_sobolev_length(const struct part *p) {
  return 0;
}
__attribute__((always_inline)) INLINE static double
radiation_get_part_sobolev_length(const struct part *p) {
  return kernel_gamma * p->h;
}

#endif /* GEAR_SUBGRID_RADIATION_SOBOLEV */

/*----------------------------------------------------------------------------*/
/* Local LW/PE radiation field (--with-subgrid-radiation part isrf)           */
/*----------------------------------------------------------------------------*/

#ifdef GEAR_SUBGRID_RADIATION_ISRF

void radiation_reset_part_ISRF_illumination_tag(struct part *p,
                                                const struct engine *e);
double radiation_get_part_isrf_habing(const struct phys_const *phys_const,
                                      const struct unit_system *us,
                                      const struct cosmology *cosmo,
                                      const struct part *p);
double radiation_get_part_LW_dissociation_rate_internal(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct part *p);
double radiation_get_part_LW_dissociation_rate_with_dissociating_internal(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct part *p);

/**
 * @brief Is the transported H2 column of the LW light on for a
 * particle?
 *
 * @param p The #part.
 * @return Non-zero if GeajayCooling:h2_self_shielding selects the transported
 * column.
 */
__attribute__((always_inline)) INLINE static int
radiation_get_part_H2_transported_column(const struct part *p) {
  return feedback_part_has_H2_transported_column(&p->feedback_data);
}

/**
 * @brief Is the H2 dissociation rate of a particle read from its dissociating
 * LW energy rather than from its LW energy?
 *
 * @param p The #part.
 * @return Non-zero with the transported H2 column or the population factor on.
 */
__attribute__((always_inline)) INLINE static int
radiation_get_part_LW_dissociating_track(const struct part *p) {
  return feedback_part_tracks_LW_dissociating(&p->feedback_data);
}

/**
 * @brief Set the H2 dissociation factor of a star's LW light.
 *
 * @param sp The #spart.
 * @param f The factor, see #radiation_get_LW_dissociating_factor.
 */
__attribute__((always_inline)) INLINE static void
radiation_set_star_LW_dissociating_factor(struct spart *sp, const float f) {
  sp->feedback_data.radiation.LW_dissociating_factor = f;
}

/**
 * @brief H2 dissociation factor of a star's LW light.
 *
 * @param sp The #spart.
 */
__attribute__((always_inline)) INLINE static float
radiation_get_star_LW_dissociating_factor(const struct spart *sp) {
  return sp->feedback_data.radiation.LW_dissociating_factor;
}

/**
 * @brief Set the luminosity of a star in one ISRF moment.
 *
 * @param sp The #spart.
 * @param moment The #radiation_isrf_moment.
 * @param L The luminosity (physical units).
 */
__attribute__((always_inline)) INLINE static void
radiation_set_star_band_luminosity(struct spart *sp,
                                   const enum radiation_isrf_moment moment,
                                   const double L) {
  sp->feedback_data.radiation.L_band[moment] = L;
}

/**
 * @brief Luminosity of a star in one ISRF moment (physical units).
 *
 * @param sp The #spart.
 * @param moment The #radiation_isrf_moment.
 */
__attribute__((always_inline)) INLINE static double
radiation_get_star_band_luminosity(const struct spart *sp,
                                   const enum radiation_isrf_moment moment) {
  return sp->feedback_data.radiation.L_band[moment];
}

/**
 * @brief Set the packet photon number a star emits per unit energy in one
 * band, `E_lo / E_bar`, from its mean photon energy. A mean energy outside
 * the band, possible only at a table edge, is moved to the nearest edge.
 *
 * @param sp The #spart.
 * @param o The band, a #radiation_isrf_operator.
 * @param E_bar_cgs Mean photon energy of the band, erg.
 */
__attribute__((always_inline)) INLINE static void
radiation_set_star_packet_photon_fraction(struct spart *sp,
                                          const enum radiation_isrf_operator o,
                                          const double E_bar_cgs) {
  const double E_lo = o == ISRF_OPERATOR_PE ? RADIATION_PE_BAND_LOWER_EDGE_CGS
                                            : RADIATION_LW_BAND_LOWER_EDGE_CGS;
  const double E_hi = o == ISRF_OPERATOR_PE ? RADIATION_LW_BAND_LOWER_EDGE_CGS
                                            : RADIATION_LW_BAND_UPPER_EDGE_CGS;

  double E = E_bar_cgs;
  if (!(E >= E_lo)) E = E_lo;
  if (E > E_hi) E = E_hi;
  sp->feedback_data.radiation.packet.photon_fraction[o] = (float)(E_lo / E);
}

#else /* GEAR_SUBGRID_RADIATION_ISRF */

/* Without the part: the gas carries no LW/PE field. */

__attribute__((always_inline)) INLINE static void
radiation_reset_part_ISRF_illumination_tag(struct part *p,
                                           const struct engine *e) {}
__attribute__((always_inline)) INLINE static double
radiation_get_part_isrf_habing(const struct phys_const *phys_const,
                               const struct unit_system *us,
                               const struct cosmology *cosmo,
                               const struct part *p) {
  return 0.;
}
__attribute__((always_inline)) INLINE static double
radiation_get_part_LW_dissociation_rate_internal(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct part *p) {
  return 0.;
}
__attribute__((always_inline)) INLINE static double
radiation_get_part_LW_dissociation_rate_with_dissociating_internal(
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo, const struct part *p) {
  return 0.;
}
__attribute__((always_inline)) INLINE static int
radiation_get_part_H2_transported_column(const struct part *p) {
  return 0;
}
__attribute__((always_inline)) INLINE static int
radiation_get_part_LW_dissociating_track(const struct part *p) {
  return 0;
}
__attribute__((always_inline)) INLINE static void
radiation_set_star_LW_dissociating_factor(struct spart *sp, const float f) {}
__attribute__((always_inline)) INLINE static float
radiation_get_star_LW_dissociating_factor(const struct spart *sp) {
  return 1.f;
}
__attribute__((always_inline)) INLINE static void
radiation_set_star_band_luminosity(struct spart *sp,
                                   const enum radiation_isrf_moment moment,
                                   const double L) {}
__attribute__((always_inline)) INLINE static double
radiation_get_star_band_luminosity(const struct spart *sp,
                                   const enum radiation_isrf_moment moment) {
  return 0.;
}
__attribute__((always_inline)) INLINE static void
radiation_set_star_packet_photon_fraction(struct spart *sp, const int o,
                                          const double E_bar_cgs) {}

#endif /* GEAR_SUBGRID_RADIATION_ISRF */

/*----------------------------------------------------------------------------*/
/* Radiation pressure (--with-subgrid-radiation part rp)                      */
/*----------------------------------------------------------------------------*/

#ifdef GEAR_SUBGRID_RADIATION_PRESSURE

float radiation_get_comoving_gas_column_density_at_star(const struct spart *sp);

float radiation_get_star_physical_radiation_pressure(
    const struct spart *sp, const float Delta_t,
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo);

/**
 * @brief Set the bolometric luminosity of a star (physical units).
 *
 * @param sp The #spart.
 * @param L The luminosity.
 */
__attribute__((always_inline)) INLINE static void
radiation_set_star_bolometric_luminosity(struct spart *sp, const double L) {
  sp->feedback_data.radiation.L_bol = L;
}

/**
 * @brief Bolometric luminosity of a star (physical units).
 *
 * @param sp The #spart.
 */
__attribute__((always_inline)) INLINE static double
radiation_get_star_bolometric_luminosity(const struct spart *sp) {
  return sp->feedback_data.radiation.L_bol;
}

/**
 * @brief Did a gas particle receive radiation pressure momentum this step?
 *
 * @param xp The #xpart.
 */
__attribute__((always_inline)) INLINE static char
radiation_is_part_kicked_by_pressure(const struct xpart *xp) {
  return xp->feedback_data.hit_by_radiation;
}

/**
 * @brief Zero the gas column and metallicity a star accumulates in its
 * density loop for the radiation pressure.
 *
 * @param sp The #spart.
 */
__attribute__((always_inline)) INLINE static void
radiation_reset_star_pressure_inputs(struct spart *sp) {
  sp->feedback_data.gas_column_star = 0.0;
  sp->feedback_data.Z_star = 0.0;
}

#else /* GEAR_SUBGRID_RADIATION_PRESSURE */

/* Without the part: the star exerts no radiation pressure. */

__attribute__((always_inline)) INLINE static void
radiation_set_star_bolometric_luminosity(struct spart *sp, const double L) {}
__attribute__((always_inline)) INLINE static double
radiation_get_star_bolometric_luminosity(const struct spart *sp) {
  return 0.;
}
__attribute__((always_inline)) INLINE static char
radiation_is_part_kicked_by_pressure(const struct xpart *xp) {
  return 0;
}
__attribute__((always_inline)) INLINE static void
radiation_reset_star_pressure_inputs(struct spart *sp) {}

#endif /* GEAR_SUBGRID_RADIATION_PRESSURE */

/*----------------------------------------------------------------------------*/
/* Star state shared by the parts                                             */
/*----------------------------------------------------------------------------*/

void radiation_zero_spart_output(struct spart *sp);

/**
 * @brief Set the photospheric effective temperature of a star (diagnostic).
 *
 * @param sp The #spart.
 * @param effective_temperature The temperature (internal units).
 */
__attribute__((always_inline)) INLINE static void
radiation_set_star_effective_temperature(struct spart *sp,
                                         const float effective_temperature) {
#ifdef GEAR_SUBGRID_RADIATION
  sp->feedback_data.radiation.effective_temperature = effective_temperature;
#endif
}

/******************************************************************************/
/* Functions to deal with integrated data over an IMF. These functions read,
   interpolate and integrate. */
/******************************************************************************/
/*! Names of the radiation table's optional provenance attributes, in the
    order #radiation.table_source stores them. Defined in
    radiation_table_io.c, which reads them. */
extern const char
    *const radiation_table_source_keys[RADIATION_TABLE_SOURCE_COUNT];

void radiation_print(const struct radiation *rad);
void radiation_init(struct radiation *rad, struct swift_params *params,
                    const struct stellar_model *sm,
                    const struct unit_system *us,
                    const struct phys_const *phys_const);
void radiation_dump(const struct radiation *rad, FILE *stream,
                    const struct stellar_model *sm);
void radiation_restore(struct radiation *rad, FILE *stream,
                       const struct stellar_model *sm,
                       const struct unit_system *us,
                       const struct phys_const *phys_const,
                       const char with_radiation);
void radiation_clean(struct radiation *rad);
void radiation_zero_pointers(struct radiation *rad);
void radiation_reset_loaded_table(struct radiation *rad);

float radiation_get_bolometric_luminosity_from_integral(
    const struct radiation *rad, float log_m1, float log_m2);
float radiation_get_bolometric_luminosity_from_raw(const struct radiation *rad,
                                                   float log_m);
double radiation_get_ionization_rate_from_integral(const struct radiation *rad,
                                                   float log_m1, float log_m2);
double radiation_get_ionization_rate_from_raw(const struct radiation *rad,
                                              float log_m);
double radiation_get_mean_excess_photon_energy_HI_from_integral(
    const struct radiation *rad, float log_m1, float log_m2);
double radiation_get_mean_excess_photon_energy_HI_from_raw(
    const struct radiation *rad, float log_m);

float radiation_get_log_metallicity(float Z);
float radiation_get_bolometric_luminosity_from_raw_2d(
    const struct radiation *rad, float log_z, float log_m);
double radiation_get_ionization_rate_from_raw_2d(const struct radiation *rad,
                                                 float log_z, float log_m,
                                                 float star_age_myr);
double radiation_get_mean_excess_photon_energy_HI_from_raw_2d(
    const struct radiation *rad, float log_z, float log_m, float star_age_myr);

float radiation_get_bolometric_luminosity_from_integral_2d(
    const struct radiation *rad, float log_z, float log_m1, float log_m2);
double radiation_get_ionization_rate_from_integral_2d(
    const struct radiation *rad, float log_z, float log_m1, float log_m2);
double radiation_get_mean_excess_photon_energy_HI_from_integral_2d(
    const struct radiation *rad, float log_z, float log_m1, float log_m2);
float radiation_get_main_sequence_lifetime_inverse_mass_2d(
    const struct radiation *rad, float log_z, float star_age_myr, float m_min);

float radiation_get_star_luminosity(const struct radiation *rad, float log_m,
                                    float log_z);
double radiation_get_star_ionization_rate(const struct radiation *rad,
                                          float log_m, float log_z,
                                          float star_age_myr);
double radiation_get_star_mean_excess_photon_energy_HI(
    const struct radiation *rad, float log_m, float log_z, float star_age_myr);

float radiation_get_effective_temperature_from_raw(const struct radiation *rad,
                                                   float log_m);
float radiation_get_effective_temperature_from_raw_2d(
    const struct radiation *rad, float log_z, float log_m);
float radiation_get_star_effective_temperature(const struct radiation *rad,
                                               float log_m, float log_z);

float radiation_get_luminosity_PE_from_raw(const struct radiation *rad,
                                           float log_m);
float radiation_get_luminosity_PE_from_raw_2d(const struct radiation *rad,
                                              float log_z, float log_m);
float radiation_get_star_luminosity_PE(const struct radiation *rad, float log_m,
                                       float log_z);
float radiation_get_luminosity_LW_from_raw(const struct radiation *rad,
                                           float log_m);
float radiation_get_luminosity_LW_from_raw_2d(const struct radiation *rad,
                                              float log_z, float log_m);
double radiation_get_mean_photon_energy_LW_from_raw(const struct radiation *rad,
                                                    float log_m);
double radiation_get_mean_photon_energy_LW_from_raw_2d(
    const struct radiation *rad, float log_z, float log_m);
double radiation_get_star_mean_photon_energy_LW(const struct radiation *rad,
                                                float log_m, float log_z);
double radiation_get_star_mean_photon_energy_PE(const struct radiation *rad,
                                                float log_m, float log_z);
double radiation_get_population_mean_photon_energy_PE(
    const struct radiation *rad, float log_z, float log_m);
double radiation_get_population_mean_photon_energy_LW(
    const struct radiation *rad, float log_z, float log_m);
float radiation_get_population_luminosity_PE(const struct radiation *rad,
                                             float log_z, float log_m1,
                                             float log_m2);
float radiation_get_population_luminosity_LW(const struct radiation *rad,
                                             float log_z, float log_m1,
                                             float log_m2);
float radiation_get_population_edge_photon_rate_PE(const struct radiation *rad,
                                                   float log_z, float log_m1,
                                                   float log_m2);
float radiation_get_population_edge_photon_rate_LW(const struct radiation *rad,
                                                   float log_z, float log_m1,
                                                   float log_m2);
double radiation_get_mean_photon_energy_LW_from_integral(
    const struct radiation *rad, float log_m);
double radiation_get_mean_photon_energy_LW_from_integral_2d(
    const struct radiation *rad, float log_z, float log_m);
float radiation_get_star_luminosity_LW(const struct radiation *rad, float log_m,
                                       float log_z);

float radiation_get_luminosity_PE_from_integral(const struct radiation *rad,
                                                float log_m1, float log_m2);
float radiation_get_luminosity_PE_from_integral_2d(const struct radiation *rad,
                                                   float log_z, float log_m1,
                                                   float log_m2);
float radiation_get_luminosity_LW_from_integral(const struct radiation *rad,
                                                float log_m1, float log_m2);
float radiation_get_luminosity_LW_from_integral_2d(const struct radiation *rad,
                                                   float log_z, float log_m1,
                                                   float log_m2);
float radiation_get_LW_dissociating_factor(
    const double luminosity_LW_dissociating, const double luminosity_LW,
    const float f_max);
float radiation_get_single_star_LW_dissociating_factor(
    const struct radiation *rad, float log_m, float log_z);
float radiation_get_population_LW_dissociating_factor(
    const struct radiation *rad, float log_z, float log_m1, float log_m2);

float radiation_get_edge_photon_rate_PE_from_integral(
    const struct radiation *rad, float log_m1, float log_m2);
float radiation_get_edge_photon_rate_PE_from_integral_2d(
    const struct radiation *rad, float log_z, float log_m1, float log_m2);
float radiation_get_edge_photon_rate_LW_from_integral(
    const struct radiation *rad, float log_m1, float log_m2);
float radiation_get_edge_photon_rate_LW_from_integral_2d(
    const struct radiation *rad, float log_z, float log_m1, float log_m2);

void radiation_read_data(struct radiation *rad, struct swift_params *params,
                         const struct stellar_model *sm,
                         const struct unit_system *us,
                         const struct phys_const *phys_const,
                         const int restart);
void radiation_read_main_sequence_lifetime_array(
    struct radiation *rad, hid_t group_id,
    const struct radiation_grid_metadata *grid, const struct stellar_model *sm,
    const struct unit_system *us);
void radiation_read_main_sequence_lifetime_inverse_array(
    struct radiation *rad, hid_t group_id,
    const struct radiation_grid_metadata *grid, const struct stellar_model *sm,
    const struct unit_system *us);

#endif /* SWIFT_RADIATION_GEAR_H */
