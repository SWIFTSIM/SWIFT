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
#ifndef SWIFT_COOLING_PROPERTIES_GRACKLE_H
#define SWIFT_COOLING_PROPERTIES_GRACKLE_H

/* skip deprecation warnings. I cleaned old API calls. */
#define OMIT_LEGACY_INTERNAL_GRACKLE_FUNC

/* include grackle */
#include <grackle.h>

/* Local includes */
#include "timeline.h"

/**
 * @file src/cooling/grackle/cooling_properties.h
 * @brief Empty infrastructure for the cases without cooling function
 */

/**
 * @brief Properties of the cooling function.
 */
struct cooling_function_data {

  /*! Filename of the Cloudy Table */
  char cloudy_table[200];

  /*! Enable/Disable UV backgroud */
  int with_uv_background;

  /*! Chemistry network */
  int primordial_chemistry;

  /*! Set the three-body reaction rate (see grackle documentation) */
  int H2_three_body_rate;

  /*! Enable/disable H2 collision-induced emission cooling from Ripamonti & Abel
   * (2004) */
  int H2_cie_cooling;

  /*! Flag to enable H2 formation on dust grains (-1: not set by the user) */
  int H2_on_dust;

  /*! The ratio of total dust mass to gas mass in the local Universe. */
  double local_dust_to_gas_ratio;

  /*! Enable/disable CMB temperature floor */
  int cmb_temperature_floor;

  /*! Flag to enable the AGORA redshift dependent CMB floor:
                    T_CMB = T_CMB,0 * (1+z)
      This floor is different from the `cmb_temperature_floor`, which is
      internal to Grackle.
  */
  char agora_cmb_temperature_floor;

  /*! Redshift to use for the UV backgroud (-1 to use cosmological one) */
  double redshift;

  /*! unit system */
  code_units units;

  /*! grackle chemistry data */
  chemistry_data chemistry_data;

  /*! grackle chemistry data storage
   * (needed for local function calls) */
  chemistry_data_storage chemistry_rates;

  /*! Enable/Disable metal cooling */
  int with_metal_cooling;

  /*! Arrays of ionization and heating rates are provided */
  int use_radiative_transfer;

  /*! Rate-couple GEAR's HII photoionization into Grackle's RT fields
      instead of flooring the particle's energy directly (see
      cooling_ionize_part_subgrid). Forces use_radiative_transfer on
      internally when set. Branches on this flag, in call order along the
      feedback/cooling task chain: feedback/GEAR/feedback_common.c
      (feedback_iact_HII_ionization, freezes Gamma_HI/excess photon energy
      onto the tagged particle, itself frozen unconditionally per star in
      feedback/GEAR/stellar_evolution.c) ->
      cooling/grackle/cooling.c (cooling_copy_to_grackle, both call sites)
      -> cooling/radiation_rates_to_chemistry.h
      (cooling_ionize_part_subgrid, cooling_expire_rate_coupled_tag_subgrid)
      -> cooling/grackle/cooling_io.h (parsing, forces
      use_radiative_transfer). Keep this list in sync when adding a new
      branch on the flag. */
  int HII_couple_ionization_rate;

  /*! Grackle RT_heating_rate (in IU) */
  float RT_heating_rate;

  /*! Grackle RT_HI_ionization_rate (in IU) */
  float RT_HI_ionization_rate;

  /*! Grackle RT_HeI_ionization_rate (in IU) */
  float RT_HeI_ionization_rate;

  /*! Grackle RT_HeII_ionization_rate (in IU) */
  float RT_HeII_ionization_rate;

  /*! Grackle RT_H2_dissociation_rate (in IU) */
  float RT_H2_dissociation_rate;

  /*! Rate-couple GEAR's local Lyman-Werner/PE feedback into Grackle's
      per-particle isrf_habing (photoelectric heating/dust chemistry) and,
      at COOLING_GRACKLE_MODE > 1, RT_H2_dissociation_rate (H2
      photodissociation) fields, instead of Grackle's spatially-uniform
      scalars. Forces use_isrf_field/dust_chemistry/photoelectric_heating
      on internally (cooling_init_grackle) and, at COOLING_GRACKLE_MODE >
      1, use_radiative_transfer (cooling_io.h). See
      radiation_rates_to_chemistry.h's
      cooling_get_isrf_habing_subgrid/cooling_get_LW_dissociation_rate_
      subgrid. */
  int with_ISRF;

  /*! Grackle photoelectric_heating option used when with_ISRF is on,
      from GrackleCooling:photoelectric_heating_efficiency: 2 (constant) or
      3 (wolfire1995). */
  int photoelectric_heating_efficiency;

  /*! Volumetric heating rates */
  float volumetric_heating_rates;

  /*! Specific heating rates */
  float specific_heating_rates;

  /*! Hydrogen fraction by mass */
  float HydrogenFractionByMass;

  /*! initial nHII to nH ratio (number density ratio) */
  float initial_nHII_to_nH_ratio;

  /*! initial nHeI to nH ratio (number density ratio) */
  float initial_nHeI_to_nH_ratio;

  /*! initial nHeII to nH ratio (number density ratio) */
  float initial_nHeII_to_nH_ratio;

  /*! initial nHeIII to nH ratio (number density ratio) */
  float initial_nHeIII_to_nH_ratio;

  /*! initial nDI to nH ratio (number density ratio) */
  float initial_nDI_to_nH_ratio;

  /*! initial nDII to nH ratio (number density ratio) */
  float initial_nDII_to_nH_ratio;

  /*! initial nHM to nH ratio (number density ratio) */
  float initial_nHM_to_nH_ratio;

  /*! initial nH2I to nH ratio (number density ratio) */
  float initial_nH2I_to_nH_ratio;

  /*! initial nH2II to nH ratio (number density ratio) */
  float initial_nH2II_to_nH_ratio;

  /*! initial nHDI to nH ratio (number density ratio) */
  float initial_nHDI_to_nH_ratio;

  /*! Self shielding method (1 -> 3 for grackle's ones, 0 for none and -1 for
   * GEAR) */
  int self_shielding_method;

  /*! Self shielding threshold */
  float self_shielding_threshold;

  /*! Grackle's H2 self-shielding mode (chemistry_data.H2_self_shielding):
   * 0 = off, 2 = shielding length supplied per particle, half the column
   * path set by H2_self_shielding_path (one kernel support radius
   * kernel_gamma * h, physical, by default), 3 = local Jeans length
   * (computed internally by Grackle).
   * Mode 1 (Sobolev-like, differences neighbouring grid cells) is rejected
   * at start-up, since SWIFT calls Grackle on a single particle. Unrelated
   * to self_shielding_method above, which is a separate Grackle field
   * gating UV-background self-shielding. */
  int H2_self_shielding;

  /*! Mode-2 H2 shielding path in kernel support radii kernel_gamma * h: 1
   * for "kernel_radius" (default), 2 for "kernel_diameter"
   * (GrackleCooling:H2_self_shielding_path). Grackle forms N_H2 = 2 n_H2 l,
   * so the length handed to it is half this path. */
  float H2_self_shielding_path_in_kernel_radii;

  /*! Maximal number of Grackle sub-cycle iterations per solve
   * (GrackleCooling:max_steps, Grackle's chemistry_data.max_iterations). */
  int max_step;

  /*! Number of retries of a failed Grackle solve
   * (GrackleCooling:subcycle_on_failure). Retry i splits the time-step into
   * 2^i consecutive solves. 0 disables the retries. */
  int subcycle_on_failure;

  /*! Duration for switching off cooling after an event (e.g. supernovae) */
  double thermal_time;

  /*! Engine time-line, copied at each step to find a cut step */
  integertime_t ti_current;
  double time_base;
  int with_cosmology;

  /*! Maximal allowed density for cooling (in internal units). */
  double cooling_density_max;

  /*! Debug/test-only: skip cooling_cool_part()'s per-particle energy
      update entirely (leaving hydro's own internal-energy derivative
      untouched), while cooling_init() and everything it resolves (table
      loading, chemistry_data, including local_dust_to_gas_ratio) still
      run completely normally. For isolating a Grackle-consuming subgrid
      channel (e.g. LW/PE propagation) from Grackle's actual
      thermal/dynamical response without losing chemistry_data
      resolution. Never set in a production run. */
  int disable_cooling_for_debugging;
};

#endif /* SWIFT_COOLING_PROPERTIES_GRACKLE_H */
