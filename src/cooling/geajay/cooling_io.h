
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
#ifndef SWIFT_COOLING_GEAJAY_IO_H
#define SWIFT_COOLING_GEAJAY_IO_H

/* Local includes */
#include "../../feedback/GEAR/radiation_selection.h"
#include "adiabatic_index.h"
#include "cooling.h"
#include "cooling_properties.h"
#include "cooling_struct.h"
#include "dimension.h"
#include "engine.h"
#include "io_properties.h"
#include "physical_constants.h"
#include "units.h"

#include <float.h>
#include <geajay.h>
#include <geajay_message.h>
#include <geajay_options.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef HAVE_HDF5

/**
 * @brief Writes the current model of cooling  to the file
 *
 * @param h_grp The HDF5 group in which to write
 * @param h_grp_columns The HDF5 group containing named columns
 * @param cooling The #cooling_function_data
 */
__attribute__((always_inline)) INLINE static void cooling_write_flavour(
    hid_t h_grp, hid_t h_grp_columns,
    const struct cooling_function_data *cooling) {

#if COOLING_GEAJAY_MODE == 0
  io_write_attribute_s(h_grp, "Cooling Model", "geajay");
#elif COOLING_GEAJAY_MODE == 1
  io_write_attribute_s(h_grp, "Cooling Model", "geajay1");
#elif COOLING_GEAJAY_MODE == 2
  io_write_attribute_s(h_grp, "Cooling Model", "geajay2");
#elif COOLING_GEAJAY_MODE == 3
  io_write_attribute_s(h_grp, "Cooling Model", "geajay3");
#elif COOLING_GEAJAY_MODE == 4
  io_write_attribute_s(h_grp, "Cooling Model", "geajay4");
#else
  error("This function should be called only with one of the geajay cooling.");
#endif

  /* Names of the components of CoolingRates */
  const int name_length = 32;
  const int num_channels = cooling_rate_channel_count();
  char names[GEAJAY_RATE_NCHANNELS_COSMIC_RAY][32];
  memset(names, 0, sizeof(names));
  for (int k = 0; k < num_channels; k++)
    snprintf(names[k], name_length, "%s", cooling_rate_channel_name(k));
  hsize_t dims[1] = {num_channels};
  hid_t type = H5Tcopy(H5T_C_S1);
  H5Tset_size(type, name_length);
  hid_t space = H5Screate_simple(1, dims, NULL);
  hid_t dset = H5Dcreate(h_grp_columns, "CoolingRates", type, space,
                         H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, names[0]);
  H5Dclose(dset);
  H5Tclose(type);
  H5Sclose(space);
}
#endif

/**
 * @brief Cooling time of a particle for the snapshot.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The physical cooling time.
 */
INLINE static void convert_part_cooling_time(const struct engine *e,
                                             const struct part *p,
                                             const struct xpart *xp,
                                             double *ret) {
  *ret =
      cooling_time(e->physical_constants, e->internal_units,
                   e->hydro_properties, e->cosmology, e->cooling_func, p, xp);
}

/**
 * @brief Energy rates of a particle for the snapshot.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The physical rate of each channel.
 */
INLINE static void convert_part_cooling_rates(const struct engine *e,
                                              const struct part *p,
                                              const struct xpart *xp,
                                              double *ret) {
  cooling_energy_rates(e->physical_constants, e->internal_units,
                       e->hydro_properties, e->cosmology, e->cooling_func, p,
                       xp, ret);
}

/**
 * @brief Whether a library dust switch is on, i.e. a switch that makes the
 * library read the dust density.
 *
 * As in the library (geajay_dust_is_used), a switch left at default follows
 * dust_model. The dust attenuation of the background is not a switch: the
 * module computes it.
 *
 * @param cooling The #cooling_function_data.
 * @return 1 if a switch is on.
 */
INLINE static int cooling_dust_switch_is_on(
    const struct cooling_function_data *cooling) {
  return cooling->dust_model != GEAJAY_DUST_MODEL_NONE ||
         cooling->H2_on_dust == GEAJAY_H2_ON_DUST_ENABLED ||
         cooling->dust_recombination_cooling ==
             GEAJAY_DUST_RECOMBINATION_ENABLED ||
         cooling->photoelectric_heating_model > GEAJAY_PHOTOELECTRIC_NONE;
}

/**
 * @brief Does a dust switch or the per_band dust attenuation read the
 * dust-to-gas ratio?
 *
 * @param cooling The #cooling_function_data.
 * @return 1 if the ratio enters the cooling, 0 otherwise.
 */
INLINE static int cooling_dust_is_used(
    const struct cooling_function_data *cooling) {
  return cooling_dust_switch_is_on(cooling) ||
         cooling->dust_background_attenuation ==
             GEAJAY_DUST_BACKGROUND_ATTENUATION_PER_BAND;
}

/**
 * @brief Dust-to-gas ratio of a particle for the snapshot.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The ratio of dust mass to gas mass.
 */
INLINE static void convert_part_dust_to_gas_ratio(const struct engine *e,
                                                  const struct part *p,
                                                  const struct xpart *xp,
                                                  float *ret) {
  *ret = (float)cooling_get_dust_to_gas_ratio(e->cooling_func, p);
}

#if COOLING_GEAJAY_MODE >= 1
/**
 * @brief Cosmic-ray value of a particle in internal units, for the snapshot.
 *
 * With the source per_particle it is the stored energy density, else the
 * value of the run. It is proper and in cgs: s^-1 for an ionisation rate, eV
 * cm^-3 for an energy density.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The value, 1 / time or energy / volume.
 */
INLINE static void convert_part_cosmic_ray_value(const struct engine *e,
                                                 const struct part *p,
                                                 const struct xpart *xp,
                                                 float *ret) {
  const struct unit_system *us = e->internal_units;
  double factor = units_cgs_conversion_factor(us, UNIT_CONV_TIME);
  if (cooling_cosmic_ray_input_is_energy_density())
    factor = e->physical_constants->const_electron_volt *
             pow(units_cgs_conversion_factor(us, UNIT_CONV_LENGTH), 3.);
  const double value = cooling_cosmic_ray_source_is_per_particle()
                           ? xp->cooling_data.cosmic_ray_value
                           : e->cooling_func->cosmic_ray_initial_value;
  *ret = (float)(value * factor);
}

/**
 * @brief Cosmic-ray energy loss rate of a particle in internal units, for
 * the snapshot.
 *
 * The stored value is proper and in eV cm^-3 s^-1.
 *
 * @param e The #engine.
 * @param p The #part.
 * @param xp The #xpart.
 * @param ret (return) The rate, energy / volume / time.
 */
INLINE static void convert_part_cosmic_ray_energy_loss_rate(
    const struct engine *e, const struct part *p, const struct xpart *xp,
    float *ret) {
  const struct unit_system *us = e->internal_units;
  const double factor =
      e->physical_constants->const_electron_volt *
      pow(units_cgs_conversion_factor(us, UNIT_CONV_LENGTH), 3.) *
      units_cgs_conversion_factor(us, UNIT_CONV_TIME);
  *ret = (float)(xp->cooling_data.cosmic_ray_energy_loss_rate * factor);
}
#endif

/**
 * @brief Specifies which particle fields to write to a dataset
 *
 * @param parts The particle array.
 * @param xparts The extra particle array.
 * @param list The list of i/o properties to write.
 *
 * @return Returns the number of fields to write.
 */
__attribute__((always_inline)) INLINE static int cooling_write_particles(
    const struct part *parts, const struct xpart *xparts,
    struct io_props *list) {

  int num = 0;

#if COOLING_GEAJAY_MODE >= 1
  /* List what we want to write */
  list[0] =
      io_make_output_field("HI", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HI_frac, "HI mass fraction");

  list[1] =
      io_make_output_field("HII", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HII_frac, "HII mass fraction");

  list[2] =
      io_make_output_field("HeI", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HeI_frac, "HeI mass fraction");

  list[3] =
      io_make_output_field("HeII", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HeII_frac, "HeII mass fraction");

  list[4] =
      io_make_output_field("HeIII", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HeIII_frac, "HeIII mass fraction");

  list[5] =
      io_make_output_field("e", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.e_frac, "free electron mass fraction");

  num += 6;
#endif

#if COOLING_GEAJAY_MODE >= 2
  list[6] =
      io_make_output_field("HM", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HM_frac, "H- mass fraction");

  list[7] =
      io_make_output_field("H2I", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.H2I_frac, "H2I mass fraction");

  list[8] =
      io_make_output_field("H2II", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.H2II_frac, "H2II mass fraction");

  num += 3;
#endif

#if COOLING_GEAJAY_MODE >= 3
  list[9] =
      io_make_output_field("DI", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.DI_frac, "DI mass fraction");

  list[10] =
      io_make_output_field("DII", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.DII_frac, "DII mass fraction");

  list[11] =
      io_make_output_field("HDI", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HDI_frac, "HDI mass fraction");
  num += 3;
#endif

#if COOLING_GEAJAY_MODE >= 4
  list[12] =
      io_make_output_field("DM", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.DM_frac, "DM mass fraction");

  list[13] =
      io_make_output_field("HDII", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HDII_frac, "HDII mass fraction");

  list[14] =
      io_make_output_field("HeHII", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, xparts,
                           cooling_data.HeHII_frac, "HeHII mass fraction");
  num += 3;
#endif

  list[num] = io_make_physical_output_field_convert_part(
      "CoolingTimes", DOUBLE, 1, UNIT_CONV_TIME, 0.f, parts, xparts,
      /*can convert to comoving=*/1, convert_part_cooling_time,
      "Cooling times u / (du/dt) of the gas at its stored state, not a step "
      "average: u is the energy of the last kick, not the drifted "
      "InternalEnergies. Negative for net cooling, +inf at a net rate of "
      "exactly 0, NaN if geajay refused the particle; do not store with a "
      "lossy filter. Cosmological runs: the redshift is the one of the end of "
      "the step that contains the snapshot.");
  num++;

  list[num] = io_make_physical_output_field_convert_part(
      "CoolingRates", DOUBLE, cooling_rate_channel_count(),
      UNIT_CONV_ENERGY_PER_UNIT_MASS_PER_TIME, -3.f * hydro_gamma_minus_one,
      parts, xparts,
      /*can convert to comoving=*/1, convert_part_cooling_rates,
      "Energy rates du/dt of the gas at the state of CoolingTimes, not a step "
      "average, one per process (names in SubgridScheme/NamedColumns/"
      "CoolingRates); "
      "positive heats. Their sum is the net rate of CoolingTimes up to double "
      "rounding, without the H2 formation heating that the solver adds in a "
      "step. NaN if geajay "
      "refused the particle. Cosmological runs: the redshift is the one of the "
      "end of the step that contains the snapshot.");
  num++;

  if (cooling_with_dust_to_gas_ratio()) {
    list[num] = io_make_physical_output_field_convert_part(
        "DustToGasRatios", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts, xparts,
        /*can convert to comoving=*/0, convert_part_dust_to_gas_ratio,
        "Dust-to-gas mass ratio of the dust law of GeajayCooling:"
        "dust_to_gas_model, from the metal mass fraction of the particle, as "
        "the cooling reads it. Written only when a dust switch is on.");
    num++;
  }

#if COOLING_GEAJAY_MODE >= 1
  if (cooling_with_cosmic_rays()) {
    if (!cooling_cosmic_ray_source_is_fire2()) {
      list[num] = io_make_physical_output_field_convert_part(
          "CosmicRayValues", FLOAT, 1,
          cooling_cosmic_ray_input_is_energy_density()
              ? UNIT_CONV_ENERGY_DENSITY
              : UNIT_CONV_INV_TIME,
          0.f, parts, xparts, /*can convert to comoving=*/0,
          convert_part_cosmic_ray_value,
          "Cosmic-ray value of the cooling, proper: the primary ionisation "
          "rate per H or the cosmic-ray energy density, as "
          "GeajayCooling:cosmic_ray_input says. The energy density stored in "
          "the particle with GeajayCooling:cosmic_ray_source per_particle, "
          "else the value of the run (not read with the input constant).");
      num++;
    }

    list[num] = io_make_physical_output_field_convert_part(
        "CosmicRayEnergyLossRates", FLOAT, 1, UNIT_CONV_POWER_DENSITY, 0.f,
        parts, xparts, /*can convert to comoving=*/0,
        convert_part_cosmic_ray_energy_loss_rate,
        "Coulomb and hadronic energy loss rate of the cosmic rays in the last "
        "solve, proper, averaged over the step; 0 unless the input is the "
        "energy density or when no solve ran, NaN after a failed solve.");
    num++;
  }
#endif

  return num;
}

/**
 * @brief The dust-to-gas ratio of the attenuation of the background, with the
 * law of the user. The library may hold linear instead, see
 * cooling_init_geajay().
 *
 * @param cooling The cooling properties.
 * @param metal_mass_fraction The metal mass fraction.
 * @return The dust-to-gas ratio (mass per mass).
 */
INLINE static double cooling_attenuation_dust_to_gas_ratio(
    const struct cooling_function_data *cooling,
    const double metal_mass_fraction) {
  const geajay_chemistry_data *chemistry = &cooling->chemistry_data;
  geajay_chemistry_data user_law;
  if (chemistry->dust_to_gas_model != cooling->dust_to_gas_model) {
    user_law = cooling->chemistry_data;
    user_law.dust_to_gas_model = cooling->dust_to_gas_model;
    chemistry = &user_law;
  }
  return geajay_dust_to_gas_ratio(chemistry, metal_mass_fraction, 1.);
}

/**
 * @brief Read a geajay choice parameter given by the name of its value or by
 * its integer.
 *
 * @param parameter_file The parser parameter file.
 * @param key The parameter, e.g. "GeajayCooling:h2_cie_cooling".
 * @param option The geajay option, e.g. "h2_cie_cooling".
 * @param def The default value.
 * @param swift_name A name handled by SWIFT, or NULL.
 * @param swift_value The value of swift_name.
 * @return The value.
 */
INLINE static int cooling_read_choice(struct swift_params *parameter_file,
                                      const char *key, const char *option,
                                      int def, const char *swift_name,
                                      int swift_value) {
  char text[PARSER_MAX_LINE_SIZE], def_text[32];
  snprintf(def_text, sizeof(def_text), "%d", def);
  parser_get_opt_param_string(parameter_file, key, text, def_text);

  char *end;
  const long number = strtol(text, &end, 10);
  if (end != text && *end == '\0') {
    if (number < INT_MIN || number > INT_MAX)
      error("%s must be a name or a number that fits an int, got %s.", key,
            text);
    return (int)number;
  }

  if (swift_name != NULL && strcmp(text, swift_name) == 0) return swift_value;

  int value;
  if (geajay_choice_from_string(option, text, &value) == GEAJAY_FAIL)
    error("%s: %s%s%s%s", key, geajay_last_error_message(),
          swift_name != NULL ? ", or \"" : "",
          swift_name != NULL ? swift_name : "", swift_name != NULL ? "\"" : "");
  return value;
}

/**
 * @brief Stop if a key that the chosen options do not read is in the file.
 *
 * For a key without a default value: any value is refused.
 *
 * @param parameter_file The parser parameter file.
 * @param key The parameter.
 * @param reason Why the key is not read.
 */
INLINE static void cooling_refuse_unread_key(
    struct swift_params *parameter_file, const char *key, const char *reason) {
  if (parser_does_param_exist(parameter_file, key))
    error("%s is set, but it is not read: %s.", key, reason);
}

/**
 * @brief Stop if a number that the chosen options do not read differs from
 * its default.
 *
 * @param parameter_file The parser parameter file.
 * @param key The parameter.
 * @param def The default value.
 * @param reason Why the key is not read.
 */
INLINE static void cooling_refuse_unread_double(
    struct swift_params *parameter_file, const char *key, const double def,
    const char *reason) {
  if (parser_does_param_exist(parameter_file, key) &&
      parser_get_param_double(parameter_file, key) != def)
    error(
        "%s is set to a value other than its default %g, but it is not "
        "read: %s.",
        key, def, reason);
}

/**
 * @brief Stop if a choice that the chosen options do not read differs from
 * its default. A name and its integer are the same value.
 *
 * @param parameter_file The parser parameter file.
 * @param key The parameter.
 * @param option The geajay option of the choice.
 * @param def The default value.
 * @param reason Why the key is not read.
 */
INLINE static void cooling_refuse_unread_choice(
    struct swift_params *parameter_file, const char *key, const char *option,
    const int def, const char *reason) {
  if (parser_does_param_exist(parameter_file, key) &&
      cooling_read_choice(parameter_file, key, option, def, NULL, 0) != def)
    error(
        "%s is set to a value other than its default, but it is not read: "
        "%s.",
        key, reason);
}

/**
 * @brief Stop if a string that the chosen options do not read differs from
 * its default.
 *
 * @param parameter_file The parser parameter file.
 * @param key The parameter.
 * @param def The default value.
 * @param reason Why the key is not read.
 */
INLINE static void cooling_refuse_unread_string(
    struct swift_params *parameter_file, const char *key, const char *def,
    const char *reason) {
  if (!parser_does_param_exist(parameter_file, key)) return;
  char text[PARSER_MAX_LINE_SIZE];
  parser_get_param_string(parameter_file, key, text);
  if (strcmp(text, def) != 0)
    error(
        "%s is set to a value other than its default '%s', but it is not "
        "read: %s.",
        key, def, reason);
}

/**
 * @brief Stop if a cosmic-ray choice that the chosen options do not read
 * differs from its geajay default.
 *
 * @param parameter_file The parser parameter file.
 * @param option The geajay option name: "cosmic_ray_input",
 * "cosmic_ray_heating" or "cosmic_ray_heat_per_ionisation".
 * @param reason Why the key is not read.
 */
INLINE static void cooling_refuse_unread_cosmic_ray_option(
    struct swift_params *parameter_file, const char *option,
    const char *reason) {

  char key[PARSER_MAX_LINE_SIZE], text[PARSER_MAX_LINE_SIZE];
  snprintf(key, sizeof(key), "GeajayCooling:%s", option);
  if (!parser_does_param_exist(parameter_file, key)) return;
  parser_get_param_string(parameter_file, key, text);

  geajay_cosmic_ray_settings defaults, given;
  geajay_cosmic_ray_settings_init(&defaults);
  geajay_cosmic_ray_settings_init(&given);
  if (geajay_cosmic_ray_settings_set(&given, option, text) == GEAJAY_FAIL)
    error("%s: geajay refused the value '%s': %s", key, text,
          geajay_last_error_message());

  int is_default = 0;
  if (strcmp(option, "cosmic_ray_input") == 0)
    is_default = given.input == defaults.input;
  else if (strcmp(option, "cosmic_ray_heating") == 0)
    is_default = given.heating == defaults.heating;
  else if (strcmp(option, "cosmic_ray_heat_per_ionisation") == 0)
    is_default = given.heat_per_ionisation == defaults.heat_per_ionisation;
  else
    error("%s has no default to compare with.", key);

  if (!is_default)
    error(
        "%s is set to a value other than its default, but it is not read: "
        "%s.",
        key, reason);
}

/**
 * @brief Stop if a key that the chosen options do not read was set to a value
 * other than its default.
 *
 * For a key that the module has already read with its default value, so that
 * the other cooling_refuse_unread_ functions cannot read it again.
 *
 * @param key The parameter.
 * @param differs Whether the value read differs from the default.
 * @param reason Why the key is not read.
 */
INLINE static void cooling_refuse_unread_setting(const char *key,
                                                 const int differs,
                                                 const char *reason) {
  if (differs)
    error(
        "%s is set to a value other than its default, but it is not read: "
        "%s.",
        key, reason);
}

/**
 * @brief Pass one cosmic-ray option to geajay, if the parameter file has it.
 *
 * @param parameter_file The parser parameter file.
 * @param settings The cosmic-ray settings.
 * @param option The geajay option name, e.g. "cosmic_ray_input".
 */
INLINE static void cooling_set_cosmic_ray_option(
    struct swift_params *parameter_file, geajay_cosmic_ray_settings *settings,
    const char *option) {

  char key[PARSER_MAX_LINE_SIZE], text[PARSER_MAX_LINE_SIZE];
  snprintf(key, sizeof(key), "GeajayCooling:%s", option);
  if (!parser_does_param_exist(parameter_file, key)) return;
  parser_get_param_string(parameter_file, key, text);
  if (geajay_cosmic_ray_settings_set(settings, option, text) == GEAJAY_FAIL)
    error("%s: geajay refused the value '%s': %s", key, text,
          geajay_last_error_message());
}

/**
 * @brief Read the cosmic-ray options of geajay and the initial value of the
 * particles.
 *
 * An option is read only when the choices above it use it. An option that is
 * not read stops the run when it holds a value other than its default.
 *
 * @param parameter_file The parser parameter file.
 * @param cooling The cooling properties to initialize.
 */
INLINE static void cooling_read_cosmic_ray_parameters(
    struct swift_params *parameter_file,
    struct cooling_function_data *cooling) {

  geajay_cosmic_ray_settings *settings = &cooling->cosmic_ray_settings;
  geajay_cosmic_ray_settings_init(settings);
  cooling->cosmic_ray_initial_value = 0.f;
  cooling->cosmic_ray_source = cooling_cosmic_ray_source_constant;
  cooling->cosmic_ray_fire2_energy_density = 0.;

  cooling_set_cosmic_ray_option(parameter_file, settings, "cosmic_rays");
  if (settings->network == GEAJAY_COSMIC_RAYS_OFF) {
    const char *off = "GeajayCooling:cosmic_rays is off";
    cooling_refuse_unread_string(
        parameter_file, "GeajayCooling:cosmic_ray_source", "constant", off);
    cooling_refuse_unread_key(
        parameter_file, "GeajayCooling:cosmic_ray_fire2_energy_density", off);
    cooling_refuse_unread_cosmic_ray_option(parameter_file, "cosmic_ray_input",
                                            off);
    cooling_refuse_unread_cosmic_ray_option(parameter_file,
                                            "cosmic_ray_heating", off);
    cooling_refuse_unread_cosmic_ray_option(
        parameter_file, "cosmic_ray_heat_per_ionisation", off);
    cooling_refuse_unread_key(parameter_file,
                              "GeajayCooling:cosmic_ray_constant_rate", off);
    cooling_refuse_unread_key(
        parameter_file, "GeajayCooling:cosmic_ray_rate_per_energy_density",
        off);
    cooling_refuse_unread_key(
        parameter_file, "GeajayCooling:cosmic_ray_coulomb_loss_coefficient",
        off);
    cooling_refuse_unread_key(
        parameter_file, "GeajayCooling:cosmic_ray_hadronic_loss_coefficient",
        off);
    cooling_refuse_unread_key(parameter_file,
                              "GeajayCooling:cosmic_ray_initial_value", off);
    return;
  }

  char source[PARSER_MAX_LINE_SIZE];
  parser_get_opt_param_string(parameter_file, "GeajayCooling:cosmic_ray_source",
                              source, "constant");
  if (strcmp(source, "constant") == 0)
    cooling->cosmic_ray_source = cooling_cosmic_ray_source_constant;
  else if (strcmp(source, "per_particle") == 0)
    cooling->cosmic_ray_source = cooling_cosmic_ray_source_per_particle;
  else if (strcmp(source, "fire2") == 0)
    cooling->cosmic_ray_source = cooling_cosmic_ray_source_fire2;
  else
    error(
        "GeajayCooling:cosmic_ray_source must be constant, per_particle or "
        "fire2, got '%s'.",
        source);
  const int host_source =
      cooling->cosmic_ray_source != cooling_cosmic_ray_source_constant;

  cooling_set_cosmic_ray_option(parameter_file, settings, "cosmic_ray_input");
  if (host_source) {
    if (parser_does_param_exist(parameter_file,
                                "GeajayCooling:cosmic_ray_input") &&
        settings->input != GEAJAY_COSMIC_RAY_INPUT_ENERGY_DENSITY)
      error(
          "GeajayCooling:cosmic_ray_input must be energy_density with "
          "GeajayCooling:cosmic_ray_source %s.",
          source);
    if (geajay_cosmic_ray_settings_set(settings, "cosmic_ray_input",
                                       "energy_density") == GEAJAY_FAIL)
      error("geajay refused the input energy_density: %s",
            geajay_last_error_message());
  }
  cooling_set_cosmic_ray_option(parameter_file, settings, "cosmic_ray_heating");
  if (settings->input == GEAJAY_COSMIC_RAY_INPUT_CONSTANT)
    cooling_set_cosmic_ray_option(parameter_file, settings,
                                  "cosmic_ray_constant_rate");
  else
    cooling_refuse_unread_key(parameter_file,
                              "GeajayCooling:cosmic_ray_constant_rate",
                              "GeajayCooling:cosmic_ray_input is not constant");
  static const char *energy_density_options[] = {
      "cosmic_ray_rate_per_energy_density",
      "cosmic_ray_coulomb_loss_coefficient",
      "cosmic_ray_hadronic_loss_coefficient"};
  for (int i = 0; i < 3; i++) {
    if (settings->input == GEAJAY_COSMIC_RAY_INPUT_ENERGY_DENSITY) {
      cooling_set_cosmic_ray_option(parameter_file, settings,
                                    energy_density_options[i]);
    } else {
      char key[PARSER_MAX_LINE_SIZE];
      snprintf(key, sizeof(key), "GeajayCooling:%s", energy_density_options[i]);
      cooling_refuse_unread_key(
          parameter_file, key,
          "GeajayCooling:cosmic_ray_input is not energy_density");
    }
  }
  if (settings->heating == GEAJAY_COSMIC_RAY_HEATING_FIXED_ENERGY)
    cooling_set_cosmic_ray_option(parameter_file, settings,
                                  "cosmic_ray_heat_per_ionisation");
  else
    cooling_refuse_unread_cosmic_ray_option(
        parameter_file, "cosmic_ray_heat_per_ionisation",
        "GeajayCooling:cosmic_ray_heating is not fixed_energy");

  /* The fixed e_cr is SWIFT's: read by the source fire2 only */
  const char *fire2_key = "GeajayCooling:cosmic_ray_fire2_energy_density";
  if (cooling->cosmic_ray_source == cooling_cosmic_ray_source_fire2) {
    if (!parser_does_param_exist(parameter_file, fire2_key))
      error("%s is required with GeajayCooling:cosmic_ray_source: fire2.",
            fire2_key);
    cooling->cosmic_ray_fire2_energy_density =
        parser_get_param_double(parameter_file, fire2_key);
    if (!double_is_finite(&cooling->cosmic_ray_fire2_energy_density) ||
        !(cooling->cosmic_ray_fire2_energy_density > 0.))
      error("%s must be finite and > 0, got %e.", fire2_key,
            cooling->cosmic_ray_fire2_energy_density);
  } else
    cooling_refuse_unread_key(parameter_file, fire2_key,
                              "GeajayCooling:cosmic_ray_source is not fire2");

  /* The constant value is SWIFT's: read by the source constant only */
  if (host_source)
    cooling_refuse_unread_key(
        parameter_file, "GeajayCooling:cosmic_ray_initial_value",
        "GeajayCooling:cosmic_ray_source is not constant");
  else if (settings->input == GEAJAY_COSMIC_RAY_INPUT_CONSTANT)
    cooling_refuse_unread_key(parameter_file,
                              "GeajayCooling:cosmic_ray_initial_value",
                              "GeajayCooling:cosmic_ray_input is constant");
  else {
    const char *initial_key = "GeajayCooling:cosmic_ray_initial_value";
    if (!parser_does_param_exist(parameter_file, initial_key))
      error("%s is required with the cosmic-ray input %s.", initial_key,
            geajay_cosmic_ray_choice_name("cosmic_ray_input", settings->input));
    const double value = parser_get_param_double(parameter_file, initial_key);
    if (!(value >= 0.) || value > FLT_MAX)
      error("%s must be >= 0 and fit in a float, got %e.", initial_key, value);
    cooling->cosmic_ray_initial_value = (float)value;
  }

  if (geajay_cosmic_ray_settings_check(settings) == GEAJAY_FAIL)
    error("geajay refused the cosmic-ray options: %s",
          geajay_last_error_message());

  if (cooling->primordial_chemistry < 1)
    error(
        "GeajayCooling:cosmic_rays needs a species network (H_He or above): "
        "GeajayCooling:primordial_chemistry_network is %d.",
        cooling->primordial_chemistry);
}

/**
 * @brief Read the background options of geajay.
 *
 * The per-band options are read with background_mode "per_band" only, so
 * that "grackle" keeps the context of the chemistry. An option that is not
 * read stops the run when it holds a value other than its default.
 *
 * @param parameter_file The parser parameter file.
 * @param cooling The cooling properties to initialize.
 * @param us The internal system of units.
 */
INLINE static void cooling_read_background_parameters(
    struct swift_params *parameter_file, struct cooling_function_data *cooling,
    const struct unit_system *us) {

  cooling->background_mode = cooling_read_choice(
      parameter_file, "GeajayCooling:background_mode", "background_mode",
      GEAJAY_BACKGROUND_MODE_GRACKLE, NULL, 0);

  cooling->lw_background_j21 = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:lw_background_j21", -1.);
  if (!double_is_finite(&cooling->lw_background_j21) ||
      (cooling->lw_background_j21 != -1. &&
       !(cooling->lw_background_j21 >= 0.)))
    error(
        "GeajayCooling:lw_background_j21 must be -1 (the library value) or a "
        "finite number >= 0, got %g.",
        cooling->lw_background_j21);
  cooling->isrf_from_field = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:isrf_from_field", 0);
  if (cooling->isrf_from_field != 0 &&
      cooling->background_mode != GEAJAY_BACKGROUND_MODE_PER_BAND)
    error(
        "GeajayCooling:isrf_from_field is %d: with background_mode grackle the "
        "module fills the particle field only from the ISRF "
        "(GEARFeedback:with_interstellar_radiation_field), which needs no "
        "key; otherwise use isrf_habing.",
        cooling->isrf_from_field);

  /* Unset is -1 in the library; any key value below 0 is refused here */
  cooling->isrf_habing = -1.;
  if (parser_does_param_exist(parameter_file, "GeajayCooling:isrf_habing")) {
    if (cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND)
      cooling_refuse_unread_key(
          parameter_file, "GeajayCooling:isrf_habing",
          "GeajayCooling:background_mode is per_band (G_0 comes from "
          "isrf_background_model and isrf_background_habing)");
    const double g0 =
        parser_get_param_double(parameter_file, "GeajayCooling:isrf_habing");
    if (!double_is_finite(&g0) || g0 < 0.)
      error("GeajayCooling:isrf_habing must be finite and >= 0, got %g.", g0);
    cooling->isrf_habing = g0;
  }

  cooling->ionising_background_model = GEAJAY_IONISING_BACKGROUND_DEFAULT;
  cooling->lw_background_model = GEAJAY_LW_BACKGROUND_DEFAULT;
  cooling->isrf_background_model = GEAJAY_ISRF_BACKGROUND_DEFAULT;
  cooling->isrf_background_habing = -1.;
  cooling->dust_background_attenuation =
      GEAJAY_DUST_BACKGROUND_ATTENUATION_NONE;
  cooling->uv_rates_file[0] = '\0';
  cooling->ionising_rates_file[0] = '\0';
  cooling->lw_rates_file[0] = '\0';
  cooling->isrf_rates_file[0] = '\0';
  cooling->dust_cross_section_lw_cgs = 0.;
  cooling->dust_cross_section_pe_cgs = 0.;

  static const char *per_band_keys[] = {
      "GeajayCooling:ionising_background_model",
      "GeajayCooling:lw_background_model",
      "GeajayCooling:isrf_background_model",
      "GeajayCooling:isrf_background_habing",
      "GeajayCooling:dust_background_attenuation",
      "GeajayCooling:dust_cross_section_lw_cm2",
      "GeajayCooling:dust_cross_section_pe_cm2",
      "GeajayCooling:uv_rates_file",
      "GeajayCooling:ionising_rates_file",
      "GeajayCooling:lw_rates_file",
      "GeajayCooling:isrf_rates_file"};
  if (cooling->background_mode != GEAJAY_BACKGROUND_MODE_PER_BAND) {
    const char *grackle = "GeajayCooling:background_mode is not per_band";
    cooling_refuse_unread_choice(parameter_file, per_band_keys[0],
                                 "ionising_background_model",
                                 GEAJAY_IONISING_BACKGROUND_DEFAULT, grackle);
    cooling_refuse_unread_choice(parameter_file, per_band_keys[1],
                                 "lw_background_model",
                                 GEAJAY_LW_BACKGROUND_DEFAULT, grackle);
    cooling_refuse_unread_choice(parameter_file, per_band_keys[2],
                                 "isrf_background_model",
                                 GEAJAY_ISRF_BACKGROUND_DEFAULT, grackle);
    cooling_refuse_unread_double(parameter_file, per_band_keys[3], -1.,
                                 grackle);
    cooling_refuse_unread_choice(
        parameter_file, per_band_keys[4], "dust_background_attenuation",
        GEAJAY_DUST_BACKGROUND_ATTENUATION_NONE, grackle);
    cooling_refuse_unread_double(parameter_file, per_band_keys[5], 1.5e-21,
                                 grackle);
    cooling_refuse_unread_double(parameter_file, per_band_keys[6], 8.6e-22,
                                 grackle);
    for (int i = 7; i < 11; i++)
      cooling_refuse_unread_key(parameter_file, per_band_keys[i], grackle);
    return;
  }

  cooling->ionising_background_model = cooling_read_choice(
      parameter_file, per_band_keys[0], "ionising_background_model",
      GEAJAY_IONISING_BACKGROUND_DEFAULT, NULL, 0);
  cooling->lw_background_model = cooling_read_choice(
      parameter_file, per_band_keys[1], "lw_background_model",
      GEAJAY_LW_BACKGROUND_DEFAULT, NULL, 0);
  cooling->isrf_background_model = cooling_read_choice(
      parameter_file, per_band_keys[2], "isrf_background_model",
      GEAJAY_ISRF_BACKGROUND_DEFAULT, NULL, 0);
  cooling->isrf_background_habing =
      parser_get_opt_param_double(parameter_file, per_band_keys[3], -1.);
  cooling->dust_background_attenuation = cooling_read_choice(
      parameter_file, per_band_keys[4], "dust_background_attenuation",
      GEAJAY_DUST_BACKGROUND_ATTENUATION_NONE, NULL, 0);
  /* An empty default cannot be stored in the parameter table, so the
     parameter is read only when the file sets it. */
  if (parser_does_param_exist(parameter_file, per_band_keys[7]))
    parser_get_param_string(parameter_file, per_band_keys[7],
                            cooling->uv_rates_file);
  if (parser_does_param_exist(parameter_file, per_band_keys[8]))
    parser_get_param_string(parameter_file, per_band_keys[8],
                            cooling->ionising_rates_file);
  if (parser_does_param_exist(parameter_file, per_band_keys[9]))
    parser_get_param_string(parameter_file, per_band_keys[9],
                            cooling->lw_rates_file);
  if (parser_does_param_exist(parameter_file, per_band_keys[10]))
    parser_get_param_string(parameter_file, per_band_keys[10],
                            cooling->isrf_rates_file);

  if (cooling->table_density_edge != GEAJAY_TABLE_EDGE_EXTRAPOLATE)
    error(
        "GeajayCooling:table_density_edge: edge cannot be used with "
        "background_mode: per_band: the context owns its tables.");

  if (cooling->dust_background_attenuation !=
      GEAJAY_DUST_BACKGROUND_ATTENUATION_PER_BAND) {
    const char *no_dust =
        "GeajayCooling:dust_background_attenuation is not per_band";
    cooling_refuse_unread_double(parameter_file, per_band_keys[5], 1.5e-21,
                                 no_dust);
    cooling_refuse_unread_double(parameter_file, per_band_keys[6], 8.6e-22,
                                 no_dust);
    return;
  }

  /* The dust column is the one of the H2 self-shielding */
  if (cooling->h2_shielding_length_method !=
          cooling_h2_shielding_length_given &&
      cooling->h2_shielding_length_method !=
          cooling_h2_shielding_length_hybrid_chimes)
    error(
        "GeajayCooling:dust_background_attenuation: per_band needs the "
        "(background) length of " RADIATION_SELECTION_H2_SHIELDING_KEY
        " to be kernel_radius, kernel_diameter, sobolev or hybrid_chimes: it "
        "is also the path of the dust column.");

  /* Kim et al. 2023, Table 3 (WD01 R_V = 3.1, per H nucleon, mu_H = 1.4):
     LW (11.2-13.6 eV) 1.5e-21 cm^2, PE (6-11.2 eV) 8.6e-22 cm^2. They are
     scaled by D/D_sun, with the reference dust-to-gas ratio 0.009387
     (Grackle's) taken as Kim's Zd' = 1, which is 0.0081 by mass. */
  cooling->dust_cross_section_lw_cgs =
      parser_get_opt_param_double(parameter_file, per_band_keys[5], 1.5e-21);
  cooling->dust_cross_section_pe_cgs =
      parser_get_opt_param_double(parameter_file, per_band_keys[6], 8.6e-22);
  if (!double_is_finite(&cooling->dust_cross_section_lw_cgs) ||
      !(cooling->dust_cross_section_lw_cgs >= 0.))
    error("%s must be a finite number >= 0, got %g.", per_band_keys[5],
          cooling->dust_cross_section_lw_cgs);
  if (!double_is_finite(&cooling->dust_cross_section_pe_cgs) ||
      !(cooling->dust_cross_section_pe_cgs >= 0.))
    error("%s must be a finite number >= 0, got %g.", per_band_keys[6],
          cooling->dust_cross_section_pe_cgs);

  /* Mass per H nucleon, He included, that pairs with the cross-sections per
     H. 1.4 m_p is the value of RADIATION_MU_H of the GEAR radiation, so both
     attenuate with the same column. It is not the hydrogen fraction of the
     run: the dust-to-gas ratio cancels the composition. */
  const double mass_per_H_nucleon_cgs = 1.4 * cooling->proton_mass_cgs;
  cooling->column_factor = units_cgs_conversion_factor(us, UNIT_CONV_MASS) /
                           (units_cgs_conversion_factor(us, UNIT_CONV_AREA) *
                            mass_per_H_nucleon_cgs);
}

/**
 * @brief Read the options of the column shielding of the UV background.
 *
 * The options are read with the method uv_self_shielding: HI_HeI_HeII_column.
 * An option that is not read stops the run when it holds a value other than
 * its default.
 *
 * @param parameter_file The parser parameter file.
 * @param cooling The cooling properties to initialize.
 */
INLINE static void cooling_read_column_shielding_parameters(
    struct swift_params *parameter_file,
    struct cooling_function_data *cooling) {

  static const char *keys[] = {"GeajayCooling:uv_shielding_table_file",
                               "GeajayCooling:uv_shielding_length_method",
                               "GeajayCooling:uv_shielding_length_factor",
                               "GeajayCooling:uv_shielding_path"};

  cooling->uv_shielding_length_method = GEAJAY_UV_SHIELDING_LENGTH_NONE;
  cooling->uv_shielding_length_factor = 1.;
  cooling->uv_shielding_path_in_kernel_radii = 1.0f;
  cooling->uv_shielding_table_file[0] = '\0';

  if (cooling->uv_self_shielding !=
      cooling_uv_self_shielding_HI_HeI_HeII_column) {
    const char *no_column =
        "GeajayCooling:uv_self_shielding is not HI_HeI_HeII_column";
    cooling_refuse_unread_key(parameter_file, keys[0], no_column);
    cooling_refuse_unread_choice(parameter_file, keys[1],
                                 "uv_shielding_length_method",
                                 GEAJAY_UV_SHIELDING_LENGTH_NONE, no_column);
    cooling_refuse_unread_double(parameter_file, keys[2], 1., no_column);
    cooling_refuse_unread_string(parameter_file, keys[3], "kernel_radius",
                                 no_column);
    return;
  }

#if COOLING_GEAJAY_MODE >= 1
  if (cooling->primordial_chemistry < 1)
    error(
        "GeajayCooling:uv_self_shielding: HI_HeI_HeII_column needs a species "
        "network (H_He or above): GeajayCooling:primordial_chemistry_network "
        "is %d.",
        cooling->primordial_chemistry);
#else
  error(
      "GeajayCooling:uv_self_shielding: HI_HeI_HeII_column needs a species "
      "network: this SWIFT was compiled with COOLING_GEAJAY_MODE 0.");
#endif

  /* The method shields the UV background, which must exist */
  const int ionising_background_on =
      cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND
          ? (cooling->ionising_background_model ==
                 GEAJAY_IONISING_BACKGROUND_UV_TABLE ||
             (cooling->ionising_background_model ==
                  GEAJAY_IONISING_BACKGROUND_DEFAULT &&
              cooling->with_uv_background))
          : cooling->with_uv_background;
  if (!ionising_background_on)
    error(
        "GeajayCooling:uv_self_shielding: HI_HeI_HeII_column shields the UV "
        "background, but none is loaded. Set GeajayCooling:with_uv_background: "
        "1 (background_mode: grackle), or ionising_background_model: "
        "uv_table (background_mode: per_band).");

  /* The context owns its tables, which the edge setting does not reach */
  if (cooling->table_density_edge != GEAJAY_TABLE_EDGE_EXTRAPOLATE)
    error(
        "GeajayCooling:table_density_edge: edge cannot be used with "
        "uv_self_shielding: HI_HeI_HeII_column: the context owns its tables.");

  if (!parser_does_param_exist(parameter_file, keys[0]))
    error(
        "GeajayCooling:uv_self_shielding: HI_HeI_HeII_column needs "
        "GeajayCooling:uv_shielding_table_file, the column file of the UV "
        "background.");
  parser_get_param_string(parameter_file, keys[0],
                          cooling->uv_shielding_table_file);
  FILE *column_file = fopen(cooling->uv_shielding_table_file, "r");
  if (column_file == NULL)
    error("%s: cannot open '%s'.", keys[0], cooling->uv_shielding_table_file);
  fclose(column_file);

  cooling->uv_shielding_length_method =
      cooling_read_choice(parameter_file, keys[1], "uv_shielding_length_method",
                          GEAJAY_UV_SHIELDING_LENGTH_NONE, NULL, 0);
  if (cooling->uv_shielding_length_method != GEAJAY_UV_SHIELDING_LENGTH_GIVEN &&
      cooling->uv_shielding_length_method != GEAJAY_UV_SHIELDING_LENGTH_JEANS)
    error(
        "%s must be given_length or Jeans (or %d or %d) with "
        "uv_self_shielding: HI_HeI_HeII_column, got %d.",
        keys[1], (int)GEAJAY_UV_SHIELDING_LENGTH_GIVEN,
        (int)GEAJAY_UV_SHIELDING_LENGTH_JEANS,
        cooling->uv_shielding_length_method);

  cooling->uv_shielding_length_factor =
      parser_get_opt_param_double(parameter_file, keys[2], 1.);
  if (!(cooling->uv_shielding_length_factor > 0.) ||
      !(cooling->uv_shielding_length_factor < 1e300))
    error("%s must be finite and above 0, got %g.", keys[2],
          cooling->uv_shielding_length_factor);

  char path[PARSER_MAX_LINE_SIZE];
  parser_get_opt_param_string(parameter_file, keys[3], path, "kernel_radius");
  if (cooling->uv_shielding_length_method == GEAJAY_UV_SHIELDING_LENGTH_JEANS) {
    if (strcmp(path, "kernel_radius") != 0)
      error("%s is set, but %s is Jeans: geajay computes the length.", keys[3],
            keys[1]);
    return;
  }

  if (strcmp(path, "kernel_radius") == 0)
    cooling->uv_shielding_path_in_kernel_radii = 1.0f;
  else if (strcmp(path, "kernel_diameter") == 0)
    cooling->uv_shielding_path_in_kernel_radii = 2.0f;
  else
    error("%s must be kernel_radius or kernel_diameter, got '%s'.", keys[3],
          path);
}

/**
 * @brief Does a band of the per_band background read the UV table?
 *
 * @param cooling The cooling properties, read up to the background options.
 * @return 1 when background_mode is per_band and the ionising, LW or ISRF
 * model is uv_table, 0 otherwise.
 */
INLINE static int cooling_band_reads_uv_table(
    const struct cooling_function_data *cooling) {
  return cooling->background_mode == GEAJAY_BACKGROUND_MODE_PER_BAND &&
         (cooling->ionising_background_model ==
              GEAJAY_IONISING_BACKGROUND_UV_TABLE ||
          cooling->lw_background_model == GEAJAY_LW_BACKGROUND_UV_TABLE ||
          cooling->isrf_background_model == GEAJAY_ISRF_BACKGROUND_UV_TABLE);
}

/**
 * @brief Does the run start without cosmic rays?
 *
 * The source per_particle counts as without: the value starts at 0 and only a
 * module that injects cosmic rays changes it.
 *
 * @param cooling The cooling properties, with the cosmic-ray options read.
 */
INLINE static int cooling_starts_without_cosmic_rays(
    const struct cooling_function_data *cooling) {

  const geajay_cosmic_ray_settings *settings = &cooling->cosmic_ray_settings;

  if (settings->network == GEAJAY_COSMIC_RAYS_OFF ||
      cooling->cosmic_ray_source == cooling_cosmic_ray_source_per_particle)
    return 1;

  if (cooling->cosmic_ray_source == cooling_cosmic_ray_source_fire2) return 0;

  return settings->input == GEAJAY_COSMIC_RAY_INPUT_CONSTANT
             ? settings->constant_rate == 0.
             : cooling->cosmic_ray_initial_value == 0.f;
}

/**
 * @brief Warn if the photoelectric heating depends on the free electrons and no
 * cosmic rays make them in cold neutral gas.
 *
 * @param cooling The cooling properties, with the photoelectric, cosmic-ray and
 * background options read.
 */
INLINE static void cooling_warn_without_electron_source(
    const struct cooling_function_data *cooling) {

  const int with_starlight =
      cooling->with_ISRF || cooling->isrf_habing > 0. ||
      cooling->isrf_background_model > GEAJAY_ISRF_BACKGROUND_NONE;

  if (with_starlight &&
      cooling->photoelectric_heating_model ==
          GEAJAY_PHOTOELECTRIC_GRAIN_CHARGE_EPSILON &&
      cooling_starts_without_cosmic_rays(cooling))
    warning(
        "GeajayCooling:photoelectric_heating_model is grain_charge_epsilon "
        "and the run starts without cosmic rays. This heating needs free "
        "electrons and cold neutral gas has almost none without cosmic rays, "
        "so starlight hardly heats it. Set GeajayCooling:cosmic_rays to "
        "reduced and give GeajayCooling:cosmic_ray_initial_value, or use "
        "GeajayCooling:cosmic_ray_source fire2 in a cosmological run.");
}

/**
 * @brief Stop if a key that the chosen options do not use is in the file with
 * a value other than its default.
 *
 * The keys are read with a default before this function runs, so the read
 * values are compared with the defaults. A key set to its default is
 * accepted. The cosmic-ray, per_band and column shielding keys refuse their
 * own inert keys in their readers.
 *
 * @param cooling The cooling properties, all read.
 */
INLINE static void cooling_refuse_inert_keys(
    const struct cooling_function_data *cooling) {

  cooling_refuse_unread_setting(
      "GeajayCooling:metal_cooling_cmb_floor",
      !cooling->with_metal_cooling && cooling->cmb_temperature_floor != 1,
      "GeajayCooling:with_metal_cooling is 0");

  cooling_refuse_unread_setting(
      "GeajayCooling:reference_dust_to_gas_ratio",
      !cooling_dust_is_used(cooling) &&
          cooling->reference_dust_to_gas_ratio != -1.,
      "no dust switch and no per_band dust attenuation reads the dust-to-gas "
      "ratio");

  cooling_refuse_unread_setting(
      "GeajayCooling:photoelectric_heating_rate",
      cooling->photoelectric_heating_model != GEAJAY_PHOTOELECTRIC_FIXED_RATE &&
          cooling->photoelectric_heating_rate != -1.,
      "GeajayCooling:photoelectric_heating_model is not fixed_rate");

  cooling_refuse_unread_setting(
      "GeajayCooling:case_b_recombination",
      cooling->primordial_chemistry < 1 &&
          cooling->case_b_recombination != GEAJAY_RECOMBINATION_CASE_B,
      "GeajayCooling:primordial_chemistry_network is 0");

  const char *no_h2 =
      "the species network GeajayCooling:primordial_chemistry_network has no "
      "H2";
  cooling_refuse_unread_setting(
      "GeajayCooling:lw_background_j21",
      cooling->primordial_chemistry < 2 && cooling->lw_background_j21 != -1.,
      no_h2);

  /* The dust column of per_band attenuation uses the H2 shielding path */
  cooling_refuse_unread_setting(
      RADIATION_SELECTION_H2_SHIELDING_KEY,
      cooling->primordial_chemistry < 2 &&
          cooling->dust_background_attenuation !=
              GEAJAY_DUST_BACKGROUND_ATTENUATION_PER_BAND &&
          cooling->h2_shielding_length_method !=
              cooling_h2_shielding_length_none,
      "the species network GeajayCooling:primordial_chemistry_network has no "
      "H2 and GeajayCooling:dust_background_attenuation is not per_band");

  if (cooling->uv_self_shielding ==
          cooling_uv_self_shielding_density_threshold &&
      !cooling->with_uv_background && cooling_band_reads_uv_table(cooling))
    error(
        "GeajayCooling:uv_self_shielding: density_threshold has no effect "
        "with GeajayCooling:with_uv_background: 0. The threshold switches off "
        "that UV background only, and the bands of per_band that read the UV "
        "table do not use it. Set GeajayCooling:with_uv_background: 1 or use "
        "another uv_self_shielding.");

  /* The default solver of geajay is the cheap one */
  const int accurate = cooling->solver == GEAJAY_SOLVER_ACCURATE;
  cooling_refuse_unread_setting("GeajayCooling:energy_change_limit",
                                accurate && cooling->energy_change_limit != 0.,
                                "GeajayCooling:solver is accurate");
  cooling_refuse_unread_setting("GeajayCooling:cheap_energy_update",
                                accurate && cooling->cheap_energy_update != -1,
                                "GeajayCooling:solver is accurate");
  cooling_refuse_unread_setting(
      "GeajayCooling:accurate_relative_tolerance",
      !accurate && cooling->accurate_relative_tolerance != -1.,
      "GeajayCooling:solver is not accurate");
  cooling_refuse_unread_setting(
      "GeajayCooling:accurate_absolute_tolerance",
      !accurate && cooling->accurate_absolute_tolerance != -1.,
      "GeajayCooling:solver is not accurate");
}

/*! The lengths of GeajayCooling:h2_self_shielding */
#define COOLING_H2_LENGTHS \
  "none, kernel_radius, kernel_diameter, sobolev, Jeans, hybrid_chimes"

/**
 * @brief Set the H2 shielding length from its name in
 * GeajayCooling:h2_self_shielding.
 *
 * @param cooling The cooling properties.
 * @param name One of #COOLING_H2_LENGTHS.
 * @param transported_column Did the value start with the transported column
 * prefix?
 */
INLINE static void cooling_set_h2_shielding_length(
    struct cooling_function_data *cooling, const char *name,
    const int transported_column) {
  cooling->h2_shielding_length_method = cooling_h2_shielding_length_given;
  cooling->h2_shielding_path_in_kernel_radii = 1.0f;
  cooling->h2_shielding_sobolev = 0;

  if (strcmp(name, "kernel_diameter") == 0) {
    cooling->h2_shielding_path_in_kernel_radii = 2.0f;
  } else if (strcmp(name, RADIATION_SELECTION_SOBOLEV_LENGTH) == 0) {
    cooling->h2_shielding_sobolev = 1;
  } else if (strcmp(name, "none") == 0) {
    cooling->h2_shielding_length_method = cooling_h2_shielding_length_none;
  } else if (strcmp(name, "Jeans") == 0) {
    cooling->h2_shielding_length_method = cooling_h2_shielding_length_Jeans;
  } else if (strcmp(name, "hybrid_chimes") == 0) {
    cooling->h2_shielding_length_method =
        cooling_h2_shielding_length_hybrid_chimes;
  } else if (strcmp(name, "kernel_radius") != 0) {
    error(
        RADIATION_SELECTION_H2_SHIELDING_KEY
        " must be a length, " COOLING_H2_LENGTHS
        ", or " RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX
        "<one of these>; got '%s%s'.",
        transported_column ? RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX : "",
        name);
  }
}

/**
 * @brief Warn if GeajayCooling:h2_self_shielding uses the former name of the
 * transported column.
 *
 * @param parameter_file The parser parameter file, which sets the key.
 * @param length The background length of the value.
 */
INLINE static void cooling_warn_former_h2_shielding_value(
    struct swift_params *parameter_file, const char *length) {

  char value[PARSER_MAX_LINE_SIZE];
  parser_get_param_string(parameter_file, RADIATION_SELECTION_H2_SHIELDING_KEY,
                          value);
  if (engine_rank == 0 &&
      strncmp(value, RADIATION_SELECTION_FORMER_COLUMN_PREFIX,
              strlen(RADIATION_SELECTION_FORMER_COLUMN_PREFIX)) == 0)
    warning(RADIATION_SELECTION_H2_SHIELDING_KEY
            ": '%s' is the former name of '%s%s', which this run uses.",
            value, RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX, length);
}

/**
 * @brief Parser the parameter file and initialize the #cooling_function_data
 *
 * @param parameter_file The parser parameter file
 * @param cooling The cooling properties to initialize
 * @param phys_const The #phys_const.
 * @param us The internal system of units.
 */
__attribute__((always_inline)) INLINE static void cooling_read_parameters(
    struct swift_params *parameter_file, struct cooling_function_data *cooling,
    const struct phys_const *phys_const, const struct unit_system *us) {

  parser_get_param_string(parameter_file, "GeajayCooling:cloudy_table_file",
                          cooling->cloudy_table);

  /* The parser cannot store an empty default */
  cooling->fuv_table_depletion_file[0] = '\0';
  if (parser_does_param_exist(parameter_file,
                              "GeajayCooling:fuv_table_depletion_file"))
    parser_get_param_string(parameter_file,
                            "GeajayCooling:fuv_table_depletion_file",
                            cooling->fuv_table_depletion_file);
#ifndef HAVE_GEAJAY_FUV_TABLE_DEPLETION_FILE
  if (cooling->fuv_table_depletion_file[0] != '\0')
    error(
        "GeajayCooling:fuv_table_depletion_file needs a geajay library with "
        "the option fuv_table_depletion_file.");
#endif

  cooling->primordial_chemistry = cooling_read_choice(
      parameter_file, "GeajayCooling:primordial_chemistry_network",
      "species_network", COOLING_GEAJAY_MODE, NULL, 0);

  if (cooling->primordial_chemistry < 0)
    error(
        "GeajayCooling:primordial_chemistry_network must be 0 or above, got "
        "%i.",
        cooling->primordial_chemistry);

  if (cooling->primordial_chemistry > GEAJAY_NETWORK_H_HE_H2_D_IONS)
    error("GeajayCooling:primordial_chemistry_network must be 0 to %i, got %i.",
          GEAJAY_NETWORK_H_HE_H2_D_IONS, cooling->primordial_chemistry);

  if (cooling->primordial_chemistry > COOLING_GEAJAY_MODE)
    error(
        "GeajayCooling:primordial_chemistry_network is %i, but this SWIFT is "
        "configured with --with-cooling=geajay_%i. Lower the key to %i or "
        "below, or reconfigure with --with-cooling=geajay_%i.",
        cooling->primordial_chemistry, COOLING_GEAJAY_MODE, COOLING_GEAJAY_MODE,
        cooling->primordial_chemistry);

  cooling->HII_couple_ionization_rate = radiation_selection_get_switch(
      parameter_file, "GEARFeedback:HII_couple_ionization_rate",
      RADIATION_COMPILED_HII);
  cooling->with_ISRF = radiation_selection_get_switch(
      parameter_file, "GEARFeedback:with_interstellar_radiation_field",
      RADIATION_COMPILED_ISRF);
  /* How H2 shields itself has no default when the network tracks H2 */
  if (cooling->primordial_chemistry >= 2 &&
      !parser_does_param_exist(parameter_file,
                               RADIATION_SELECTION_H2_SHIELDING_KEY))
    error(RADIATION_SELECTION_H2_SHIELDING_KEY
          " is required: this network tracks H2. Values: " COOLING_H2_LENGTHS
          ", or " RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX
          "<one of these>.");
  char H2_length[PARSER_MAX_LINE_SIZE];
  const int H2_transported_column =
      radiation_selection_read_H2_shielding(parameter_file, H2_length);
  cooling_set_h2_shielding_length(cooling, H2_length, H2_transported_column);
  if (H2_transported_column)
    cooling_warn_former_h2_shielding_value(parameter_file, H2_length);

  /* With the transported H2 column the packet carries the column, so the
     library must leave the transported LW rate out of its H2 shielding. */
  cooling->h2_transported_lw_rate_shielding =
      H2_transported_column ? cooling_transported_lw_shielding_background_only
                            : cooling_transported_lw_shielding_shielded_sum;
  radiation_selection_refuse_H2_transported_column(
      H2_transported_column, cooling->with_ISRF, cooling->primordial_chemistry,
#ifdef HAVE_GEAJAY_H2_TRANSPORTED_LW_RATE_SHIELDING
      NULL
#else
      "the geajay library shields the transported LW rate with its own "
      "factor and has no option to leave it out."
#endif
  );
  cooling->with_photoionization = radiation_selection_get_switch(
      parameter_file, "GEARFeedback:with_photoionization",
      RADIATION_COMPILED_HII);
  if (cooling->HII_couple_ionization_rate && cooling->primordial_chemistry < 1)
    error(
        "GEARFeedback:HII_couple_ionization_rate needs geajay mode 1 or "
        "higher: the ionization rate acts on the H and He species, which the "
        "tabulated network (mode 0) does not track.");
#if COOLING_GEAJAY_MODE >= 1
  if (cooling->with_photoionization && cooling->primordial_chemistry < 1)
    error(
        "GEARFeedback:with_photoionization needs the run-time network to be "
        "1 or higher. The tabulated solve (network 0) does not write the "
        "species back, so the neutral hydrogen of expired HII gas would stay "
        "at 0. Build with geajay_0 to run network 0.");
#endif

  cooling->H2_three_body_rate =
      cooling_read_choice(parameter_file, "GeajayCooling:h2_three_body_fit",
                          "h2_three_body_fit", 0, NULL, 0);

  cooling->H2_cie_cooling =
      cooling_read_choice(parameter_file, "GeajayCooling:h2_cie_cooling",
                          "h2_cie_cooling", 0, NULL, 0);

  cooling->dust_model =
      cooling_read_choice(parameter_file, "GeajayCooling:dust_model",
                          "dust_model", GEAJAY_DUST_MODEL_NONE, NULL, 0);
  if (cooling->dust_model != GEAJAY_DUST_MODEL_NONE &&
      cooling->dust_model != GEAJAY_DUST_MODEL_BASIC)
    error("GeajayCooling:dust_model must be none (0) or basic (1), got %d.",
          cooling->dust_model);

  /* The ISRF heats through the dust, so it forces the dust chemistry on. */
  if (cooling->with_ISRF) cooling->dust_model = GEAJAY_DUST_MODEL_BASIC;

  cooling->H2_on_dust = cooling_read_choice(
      parameter_file, "GeajayCooling:h2_formation_on_dust",
      "h2_formation_on_dust", GEAJAY_H2_ON_DUST_DEFAULT, NULL, 0);
  if (cooling->H2_on_dust < GEAJAY_H2_ON_DUST_DEFAULT ||
      cooling->H2_on_dust > GEAJAY_H2_ON_DUST_ENABLED)
    error(
        "GeajayCooling:h2_formation_on_dust must be default (-1), disabled "
        "(0) or enabled (1), got %d.",
        cooling->H2_on_dust);

  cooling->photoelectric_heating_model = cooling_read_choice(
      parameter_file, "GeajayCooling:photoelectric_heating_model",
      "photoelectric_heating_model", GEAJAY_PHOTOELECTRIC_DEFAULT, NULL, 0);
  if (cooling->photoelectric_heating_model < GEAJAY_PHOTOELECTRIC_DEFAULT ||
      cooling->photoelectric_heating_model >
          GEAJAY_PHOTOELECTRIC_DENSITY_EPSILON)
    error(
        "GeajayCooling:photoelectric_heating_model must be default (-1), "
        "none (0), fixed_rate (1), constant_efficiency (2), "
        "grain_charge_epsilon (3) or density_epsilon (4), got %d.",
        cooling->photoelectric_heating_model);

  /* Every model above none scales with the G_0 of the particle. */
  if (cooling->with_ISRF &&
      cooling->photoelectric_heating_model == GEAJAY_PHOTOELECTRIC_NONE)
    warning(
        "GEARFeedback:with_interstellar_radiation_field is on and "
        "GeajayCooling:photoelectric_heating_model is none (0): the ISRF "
        "field gives no photoelectric heating. Use fixed_rate (1), "
        "constant_efficiency (2), grain_charge_epsilon (3) or density_epsilon "
        "(4) for a photoelectric heating that follows the ISRF.");

  cooling->photoelectric_heating_rate = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:photoelectric_heating_rate", -1.);
  if (!double_is_finite(&cooling->photoelectric_heating_rate) ||
      (cooling->photoelectric_heating_rate != -1. &&
       !(cooling->photoelectric_heating_rate >= 0.)))
    error(
        "GeajayCooling:photoelectric_heating_rate must be -1 (the library "
        "value) or a finite number >= 0, got %g.",
        cooling->photoelectric_heating_rate);

  cooling->dust_recombination_cooling = cooling_read_choice(
      parameter_file, "GeajayCooling:dust_recombination_cooling",
      "dust_recombination_cooling", GEAJAY_DUST_RECOMBINATION_DEFAULT, NULL, 0);
  if (cooling->dust_recombination_cooling < GEAJAY_DUST_RECOMBINATION_DEFAULT ||
      cooling->dust_recombination_cooling > GEAJAY_DUST_RECOMBINATION_ENABLED)
    error(
        "GeajayCooling:dust_recombination_cooling must be default (-1), "
        "disabled (0) or enabled (1), got %d.",
        cooling->dust_recombination_cooling);

  /* Reading a key with a default adds it to the parameter table. */
  const int dust_to_gas_key_given = parser_does_param_exist(
      parameter_file, "GeajayCooling:dust_to_gas_model");
  cooling->dust_to_gas_model = cooling_read_choice(
      parameter_file, "GeajayCooling:dust_to_gas_model", "dust_to_gas_model",
      GEAJAY_DUST_TO_GAS_LINEAR, NULL, 0);
  if (cooling->dust_to_gas_model != GEAJAY_DUST_TO_GAS_LINEAR &&
      cooling->dust_to_gas_model != GEAJAY_DUST_TO_GAS_REMY_RUYER_2014)
    error(
        "GeajayCooling:dust_to_gas_model must be linear (0) or "
        "remy_ruyer_2014 (1), got %d.%s",
        cooling->dust_to_gas_model,
        cooling->dust_to_gas_model == GEAJAY_DUST_TO_GAS_FROM_FIELD
            ? " from_field is not available: SWIFT has no per-particle dust "
              "field."
            : "");

  cooling->H2_photodissociation_heating = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:h2_photodissociation_heating", 0);
#if COOLING_GEAJAY_MODE < 2
  if (cooling->H2_photodissociation_heating)
    error(
        "GeajayCooling:h2_photodissociation_heating needs "
        "COOLING_GEAJAY_MODE >= 2 (H2 species tracked); this SWIFT was "
        "compiled with mode %d.",
        COOLING_GEAJAY_MODE);
#endif

  /* The H2 species start with network 2 */
  if (cooling->primordial_chemistry < 2) {
    const struct {
      const char *key;
      int value;
    } h2_switches[] = {
        {"GeajayCooling:h2_three_body_fit", cooling->H2_three_body_rate},
        {"GeajayCooling:h2_cie_cooling", cooling->H2_cie_cooling},
        {"GeajayCooling:h2_photodissociation_heating",
         cooling->H2_photodissociation_heating}};
    for (size_t i = 0; i < sizeof(h2_switches) / sizeof(h2_switches[0]); i++)
      if (h2_switches[i].value != 0)
        error(
            "%s is set to a value other than its default, but it is not "
            "read: the species network "
            "GeajayCooling:primordial_chemistry_network has no H2.",
            h2_switches[i].key);
  }

  cooling->compton_xray_heating = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:compton_xray_heating", 0);
  if (cooling->compton_xray_heating != 0 && cooling->compton_xray_heating != 1)
    error("GeajayCooling:compton_xray_heating must be 0 or 1, got %d.",
          cooling->compton_xray_heating);

  cooling->case_b_recombination = cooling_read_choice(
      parameter_file, "GeajayCooling:case_b_recombination",
      "case_b_recombination", GEAJAY_RECOMBINATION_CASE_B, NULL, 0);
  if (cooling->case_b_recombination != GEAJAY_RECOMBINATION_CASE_A &&
      cooling->case_b_recombination != GEAJAY_RECOMBINATION_CASE_B)
    error("GeajayCooling:case_b_recombination must be A (0) or B (1), got %d.",
          cooling->case_b_recombination);

  cooling->reference_dust_to_gas_ratio = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:reference_dust_to_gas_ratio", -1);
  if (!double_is_finite(&cooling->reference_dust_to_gas_ratio) ||
      (cooling->reference_dust_to_gas_ratio != -1. &&
       !(cooling->reference_dust_to_gas_ratio > 0.)))
    error(
        "GeajayCooling:reference_dust_to_gas_ratio must be -1 (the library "
        "value) or a finite number above 0, got %g.",
        cooling->reference_dust_to_gas_ratio);

  cooling->cmb_temperature_floor = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:metal_cooling_cmb_floor", 1);

  cooling->agora_cmb_temperature_floor = (char)parser_get_opt_param_int(
      parameter_file, "GeajayCooling:agora_cmb_temperature_floor", 0);

  cooling->with_uv_background =
      parser_get_param_int(parameter_file, "GeajayCooling:with_uv_background");

  static const char *uvb_redshift_keys[] = {
      "GeajayCooling:uv_background_redshift_on",
      "GeajayCooling:uv_background_redshift_full_on",
      "GeajayCooling:uv_background_redshift_drop",
      "GeajayCooling:uv_background_redshift_off"};
  double uvb_redshifts[4];
  for (int i = 0; i < 4; i++) {
    uvb_redshifts[i] = parser_get_opt_param_double(
        parameter_file, uvb_redshift_keys[i], COOLING_GEAJAY_REDSHIFT_UNSET);
    if (!double_is_finite(&uvb_redshifts[i]))
      error("%s must be a finite redshift, got %g.", uvb_redshift_keys[i],
            uvb_redshifts[i]);
  }
  cooling->uv_background_redshift_on = uvb_redshifts[0];
  cooling->uv_background_redshift_full_on = uvb_redshifts[1];
  cooling->uv_background_redshift_drop = uvb_redshifts[2];
  cooling->uv_background_redshift_off = uvb_redshifts[3];

  cooling->lw_background_sawtooth_suppression = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:lw_background_sawtooth_suppression", 0);
  if (cooling->lw_background_sawtooth_suppression != 0 &&
      cooling->lw_background_sawtooth_suppression != 1)
    error(
        "GeajayCooling:lw_background_sawtooth_suppression must be 0 or 1, got "
        "%d.",
        cooling->lw_background_sawtooth_suppression);

  cooling->redshift =
      parser_get_param_double(parameter_file, "GeajayCooling:redshift");
  if (!double_is_finite(&cooling->redshift) ||
      (cooling->redshift != -1. && !(cooling->redshift >= -0.99)))
    error(
        "GeajayCooling:redshift must be -1 (follow the scale factor of the "
        "run) or a finite redshift of at least -0.99, got %g.",
        cooling->redshift);

  cooling->with_metal_cooling =
      parser_get_param_int(parameter_file, "GeajayCooling:with_metal_cooling");

  cooling->rt_use_fields = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:rt_use_fields", 0);

  static const char *rt_keys[] = {
      "GeajayCooling:rt_heating_rate_cgs",
      "GeajayCooling:rt_hi_ionisation_rate_per_s",
      "GeajayCooling:rt_hei_ionisation_rate_per_s",
      "GeajayCooling:rt_heii_ionisation_rate_per_s",
      "GeajayCooling:rt_h2_dissociation_rate_per_s"};
  double rt_rates[5] = {0., 0., 0., 0., 0.};
  for (int i = 0; i < 5; i++) {
    if (cooling->rt_use_fields)
      rt_rates[i] = parser_get_opt_param_double(parameter_file, rt_keys[i], 0.);
    else
      cooling_refuse_unread_double(parameter_file, rt_keys[i], 0.,
                                   "GeajayCooling:rt_use_fields is 0");
  }
  cooling->rt_heating_rate = rt_rates[0];
  cooling->rt_hi_ionisation_rate = rt_rates[1];
  cooling->rt_hei_ionisation_rate = rt_rates[2];
  cooling->rt_heii_ionisation_rate = rt_rates[3];
  cooling->rt_h2_dissociation_rate = rt_rates[4];

  if (cooling->HII_couple_ionization_rate &&
      (cooling->rt_hei_ionisation_rate != 0. ||
       cooling->rt_heii_ionisation_rate != 0.))
    error(
        "GEARFeedback:HII_couple_ionization_rate: 1 is combined with a "
        "nonzero GeajayCooling:rt_hei_ionisation_rate_per_s or "
        "GeajayCooling:rt_heii_ionisation_rate_per_s. The HII coupling gives "
        "hydrogen rates only and the helium rates would be ignored. Set both "
        "helium rates to 0, or set GEARFeedback:HII_couple_ionization_rate "
        "to 0.");

  if (cooling->with_ISRF && cooling->primordial_chemistry >= 2 &&
      cooling->rt_h2_dissociation_rate != 0.)
    warning(
        "GEARFeedback:with_interstellar_radiation_field is on and "
        "GeajayCooling:rt_h2_dissociation_rate_per_s is nonzero. That "
        "constant is ignored: the per-particle LW-band-derived rate replaces "
        "it, zero included. If it is a leftover from before "
        "with_interstellar_radiation_field was enabled, set it to 0.");

  static const char *heating_keys[] = {
      "GeajayCooling:volumetric_heating_rates_cgs",
      "GeajayCooling:specific_heating_rates_cgs"};
  double heating_rates[2];
  for (int i = 0; i < 2; i++) {
    heating_rates[i] =
        parser_get_opt_param_double(parameter_file, heating_keys[i], 0);
    if (!double_is_finite(&heating_rates[i]) || heating_rates[i] < 0.)
      error(
          "%s must be a finite number >= 0, got %g. A negative rate would be "
          "extra cooling, which this module does not apply.",
          heating_keys[i], heating_rates[i]);
  }
  cooling->volumetric_heating_rates = heating_rates[0];
  cooling->specific_heating_rates = heating_rates[1];

  cooling->HydrogenFractionByMass = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:hydrogen_mass_fraction", -1.);

  /* Initial species ratios, with the lowest network that has the species */
  struct {
    const char *key;
    int network;
    float *value;
  } initial_ratios[] = {{"GeajayCooling:initial_hii_to_h_ratio", 1,
                         &cooling->initial_hii_to_h_ratio},
                        {"GeajayCooling:initial_hei_to_h_ratio", 1,
                         &cooling->initial_hei_to_h_ratio},
                        {"GeajayCooling:initial_heii_to_h_ratio", 1,
                         &cooling->initial_heii_to_h_ratio},
                        {"GeajayCooling:initial_heiii_to_h_ratio", 1,
                         &cooling->initial_heiii_to_h_ratio},
                        {"GeajayCooling:initial_hm_to_h_ratio", 2,
                         &cooling->initial_hm_to_h_ratio},
                        {"GeajayCooling:initial_h2i_to_h_ratio", 2,
                         &cooling->initial_h2i_to_h_ratio},
                        {"GeajayCooling:initial_h2ii_to_h_ratio", 2,
                         &cooling->initial_h2ii_to_h_ratio},
                        {"GeajayCooling:initial_di_to_h_ratio", 3,
                         &cooling->initial_di_to_h_ratio},
                        {"GeajayCooling:initial_dii_to_h_ratio", 3,
                         &cooling->initial_dii_to_h_ratio},
                        {"GeajayCooling:initial_hdi_to_h_ratio", 3,
                         &cooling->initial_hdi_to_h_ratio},
                        {"GeajayCooling:initial_dm_to_h_ratio", 4,
                         &cooling->initial_dm_to_h_ratio},
                        {"GeajayCooling:initial_hdii_to_h_ratio", 4,
                         &cooling->initial_hdii_to_h_ratio},
                        {"GeajayCooling:initial_hehii_to_h_ratio", 4,
                         &cooling->initial_hehii_to_h_ratio}};
  for (size_t i = 0; i < sizeof(initial_ratios) / sizeof(initial_ratios[0]);
       i++) {
    *initial_ratios[i].value = -1.f;
    if (cooling->primordial_chemistry >= initial_ratios[i].network)
      *initial_ratios[i].value = parser_get_opt_param_double(
          parameter_file, initial_ratios[i].key, -1.);
    else
      cooling_refuse_unread_double(
          parameter_file, initial_ratios[i].key, -1.,
          "the species network GeajayCooling:primordial_chemistry_network "
          "has no such species");
  }

  cooling->deuterium_to_hydrogen_mass_ratio = -1.;
  if (cooling->primordial_chemistry >= 3) {
    cooling->deuterium_to_hydrogen_mass_ratio = parser_get_opt_param_double(
        parameter_file, "GeajayCooling:deuterium_to_hydrogen_mass_ratio", -1.);
    if (!double_is_finite(&cooling->deuterium_to_hydrogen_mass_ratio) ||
        (cooling->deuterium_to_hydrogen_mass_ratio != -1. &&
         !(cooling->deuterium_to_hydrogen_mass_ratio >= 0.)))
      error(
          "GeajayCooling:deuterium_to_hydrogen_mass_ratio must be -1 (the "
          "library value) or a finite number >= 0, got %g.",
          cooling->deuterium_to_hydrogen_mass_ratio);
  } else
    cooling_refuse_unread_double(
        parameter_file, "GeajayCooling:deuterium_to_hydrogen_mass_ratio", -1.,
        "the species network GeajayCooling:primordial_chemistry_network has "
        "no deuterium");

  /* Self shielding */
  const int uv_shielding = cooling_read_choice(
      parameter_file, "GeajayCooling:uv_self_shielding", "uv_self_shielding", 0,
      "density_threshold", cooling_uv_self_shielding_density_threshold);
  switch (uv_shielding) {
    case cooling_uv_self_shielding_density_threshold:
    case cooling_uv_self_shielding_none:
    case cooling_uv_self_shielding_HI:
    case cooling_uv_self_shielding_HI_HeI:
    case cooling_uv_self_shielding_HI_HeI_no_HeII:
    case cooling_uv_self_shielding_HI_HeI_HeII_column:
      break;
    default:
      error(
          "GeajayCooling:uv_self_shielding must be -1, 0, 1, 2, 3 or 4, got "
          "%d.",
          uv_shielding);
  }
  cooling->uv_self_shielding = (enum cooling_uv_self_shielding)uv_shielding;

  if (cooling->uv_self_shielding == cooling_uv_self_shielding_density_threshold)
    cooling->uv_shielding_threshold = parser_get_param_float(
        parameter_file, "GeajayCooling:uv_shielding_threshold_nucleon_per_cm3");
  else
    cooling_refuse_unread_key(
        parameter_file, "GeajayCooling:uv_shielding_threshold_nucleon_per_cm3",
        "GeajayCooling:uv_self_shielding is not density_threshold");

  if (H2_transported_column &&
      cooling->h2_shielding_length_method == cooling_h2_shielding_length_none) {
    warning(RADIATION_SELECTION_H2_SHIELDING_KEY
            " is transported_column_background_none: the library does not "
            "shield the background rate with H2 self-shielding, so the run "
            "has no library H2 shielding of the background.");
  } else if (cooling->with_ISRF && cooling->primordial_chemistry >= 2 &&
             cooling->h2_shielding_length_method ==
                 cooling_h2_shielding_length_none) {
    /* Without a column length, the local LW dissociation rate reaches the
       solver unshielded and H2 cannot survive in an illuminated cloud. */
    warning(
        "GEARFeedback:with_interstellar_radiation_field is on with "
        "GeajayCooling:primordial_chemistry_network at H_He_H2 or above (H2 "
        "tracked) and " RADIATION_SELECTION_H2_SHIELDING_KEY
        " is none: the local LW dissociation rate reaches geajay with no H2 "
        "self-shielding applied. Choose a length or the transported column "
        "unless this is deliberate.");
  }

  const char *hybrid_chimes_reason = RADIATION_SELECTION_H2_SHIELDING_KEY
      " does not name the hybrid_chimes length";
  if (cooling->h2_shielding_length_method ==
      cooling_h2_shielding_length_hybrid_chimes) {
    cooling->hybrid_chimes_factor = parser_get_opt_param_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_factor",
        GEAJAY_HYBRID_CHIMES_SHIELDING_FACTOR);
    cooling->hybrid_chimes_turbulent_velocity_cgs =
        1.e5 * parser_get_opt_param_double(
                   parameter_file,
                   "GeajayCooling:h2_hybrid_chimes_turbulent_velocity_km_per_s",
                   6.);
    cooling->hybrid_chimes_max_length_low_z_kpc = parser_get_opt_param_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_max_length_low_z_kpc",
        GEAJAY_HYBRID_CHIMES_LOW_Z_MAX_LENGTH_KPC);
    cooling->hybrid_chimes_max_length_high_z_kpc = parser_get_opt_param_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_max_length_high_z_kpc",
        GEAJAY_HYBRID_CHIMES_HIGH_Z_MAX_LENGTH_KPC);
    cooling->hybrid_chimes_transition_redshift = parser_get_opt_param_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_transition_redshift",
        GEAJAY_HYBRID_CHIMES_TRANSITION_REDSHIFT);

    /* A refused value would give a NaN length for every particle. */
    const double hybrid_chimes_probe = geajay_shielding_length_hybrid_chimes(
        100., 1., cooling->hybrid_chimes_factor,
        cooling->hybrid_chimes_turbulent_velocity_cgs,
        geajay_shielding_max_length_hybrid_chimes_kpc(
            0., cooling->hybrid_chimes_max_length_low_z_kpc,
            cooling->hybrid_chimes_max_length_high_z_kpc,
            cooling->hybrid_chimes_transition_redshift));
    if (!double_is_finite(&hybrid_chimes_probe) || !(hybrid_chimes_probe > 0.))
      error(
          "GeajayCooling:h2_hybrid_chimes_*: geajay refuses the values (factor "
          "%g above 0, turbulent velocity %g cm/s at least 0, caps %g and %g "
          "kpc at least 0, transition redshift %g above 0.4).",
          cooling->hybrid_chimes_factor,
          cooling->hybrid_chimes_turbulent_velocity_cgs,
          cooling->hybrid_chimes_max_length_low_z_kpc,
          cooling->hybrid_chimes_max_length_high_z_kpc,
          cooling->hybrid_chimes_transition_redshift);
  } else {
    cooling_refuse_unread_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_factor",
        GEAJAY_HYBRID_CHIMES_SHIELDING_FACTOR, hybrid_chimes_reason);
    cooling_refuse_unread_double(
        parameter_file,
        "GeajayCooling:h2_hybrid_chimes_turbulent_velocity_km_per_s", 6.,
        hybrid_chimes_reason);
    cooling_refuse_unread_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_max_length_low_z_kpc",
        GEAJAY_HYBRID_CHIMES_LOW_Z_MAX_LENGTH_KPC, hybrid_chimes_reason);
    cooling_refuse_unread_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_max_length_high_z_kpc",
        GEAJAY_HYBRID_CHIMES_HIGH_Z_MAX_LENGTH_KPC, hybrid_chimes_reason);
    cooling_refuse_unread_double(
        parameter_file, "GeajayCooling:h2_hybrid_chimes_transition_redshift",
        GEAJAY_HYBRID_CHIMES_TRANSITION_REDSHIFT, hybrid_chimes_reason);
  }

  /* The GEAR feedback sums the density gradient in the gradient loop of its
     isrf or sobolev part; without it every length would be the cap. */
#ifndef GEAR_SUBGRID_RADIATION_SOBOLEV
  if (cooling->h2_shielding_sobolev)
    error(RADIATION_SELECTION_H2_SHIELDING_KEY
          ": the sobolev length needs the density gradient of the GEAR "
          "feedback: build with "
          "--with-feedback=GEAR, the isrf or the sobolev part of "
          "--with-subgrid-radiation and a hydro scheme with a gradient loop.");
#endif

  /* Sub-cycle iteration limit */
  cooling->max_substeps =
      parser_get_opt_param_int(parameter_file, "GeajayCooling:max_substeps", 0);
  if (cooling->max_substeps < 0)
    error("GeajayCooling:max_substeps must be >= 0, got %d.",
          cooling->max_substeps);

  /* Retries of a failed solve, each one halving the sub-step. Default 2:
   * two retries give 4x the iteration budget, so stiff cells keep being
   * integrated instead of skipping their cooling. */
  cooling->subcycle_on_failure = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:subcycle_on_failure", 2);
  if (cooling->subcycle_on_failure < 0 || cooling->subcycle_on_failure > 20)
    error("GeajayCooling:subcycle_on_failure must be in [0, 20], got %d.",
          cooling->subcycle_on_failure);

  /* Largest fraction of the internal energy that one sub-step may change;
     0 keeps the geajay default */
  cooling->energy_change_limit = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:energy_change_limit", 0.);
  if (!(cooling->energy_change_limit == 0. ||
        (cooling->energy_change_limit > 0. &&
         cooling->energy_change_limit <= 1.)))
    error(
        "GeajayCooling:energy_change_limit must be 0 (the geajay default) or "
        "in (0, 1], got %g.",
        cooling->energy_change_limit);

  /* Energy update of the cheap solver; geajay checks the value */
  cooling->cheap_energy_update = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:cheap_energy_update", -1);

  /* 0 evolves the chemistry and leaves the energy to the other modules */
  cooling->with_radiative_cooling = parser_get_opt_param_int(
      parameter_file, "GeajayCooling:with_radiative_cooling", 1);
  if (cooling->with_radiative_cooling != 0 &&
      cooling->with_radiative_cooling != 1)
    error("GeajayCooling:with_radiative_cooling must be 0 or 1, got %d.",
          cooling->with_radiative_cooling);

  /* Solver choice and accurate-solver tolerances; geajay checks the values */
  cooling->solver =
      parser_get_opt_param_int(parameter_file, "GeajayCooling:solver", -1);
  cooling->accurate_relative_tolerance = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:accurate_relative_tolerance", -1.);
  cooling->accurate_absolute_tolerance = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:accurate_absolute_tolerance", -1.);
  if (cooling->solver < -1)
    error("GeajayCooling:solver must be 0 (cheap) or 1 (accurate), got %d.",
          cooling->solver);
  if (cooling->accurate_relative_tolerance != -1. &&
      !(cooling->accurate_relative_tolerance > 0.))
    error("GeajayCooling:accurate_relative_tolerance must be > 0, got %g.",
          cooling->accurate_relative_tolerance);
  if (cooling->accurate_absolute_tolerance != -1. &&
      !(cooling->accurate_absolute_tolerance > 0.))
    error("GeajayCooling:accurate_absolute_tolerance must be > 0, got %g.",
          cooling->accurate_absolute_tolerance);

  /* Thermal time */
  cooling->thermal_time =
      parser_get_param_double(parameter_file, "GeajayCooling:thermal_time_myr");
  cooling->thermal_time *= phys_const->const_year * 1e6;

  char table_edge[PARSER_MAX_LINE_SIZE];
  parser_get_opt_param_string(parameter_file,
                              "GeajayCooling:table_density_edge", table_edge,
                              "extrapolate");
  if (geajay_table_edge_from_string(table_edge, &cooling->table_density_edge) ==
      GEAJAY_FAIL)
    error(
        "GeajayCooling:table_density_edge must be extrapolate or edge, got "
        "'%s'.",
        table_edge);

  cooling->proton_mass_cgs = phys_const->const_proton_mass *
                             units_cgs_conversion_factor(us, UNIT_CONV_MASS);

  /* Density cap, given as n_H = rho / m_p in cm^-3 as in the Grackle module.
   * Zero or negative: no cap. */
  cooling->maximal_density = parser_get_opt_param_double(
      parameter_file, "GeajayCooling:maximal_density_nucleon_per_cm3", -1.);
  cooling->maximal_density *=
      cooling->proton_mass_cgs /
      units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);

  cooling_read_cosmic_ray_parameters(parameter_file, cooling);
  cooling_read_background_parameters(parameter_file, cooling, us);
  cooling_read_column_shielding_parameters(parameter_file, cooling);
  cooling_warn_without_electron_source(cooling);

  /* As in the library (geajay_dust_is_used), the model is required only when a
   * switch reads the dust density. A switch left at default follows
   * dust_model. The module also counts the per_band dust attenuation of the
   * background, which reads the dust-to-gas ratio. */
  const int dust_is_used = cooling_dust_is_used(cooling);
  if (dust_is_used && !dust_to_gas_key_given)
    error(
        "GeajayCooling:dust_to_gas_model is required and has no default. Set "
        "it to linear or remy_ruyer_2014. A dust switch needs it: dust_model "
        "basic, h2_formation_on_dust enabled, dust_recombination_cooling "
        "enabled, a photoelectric_heating_model above none or "
        "dust_background_attenuation per_band.");

  /* The redshifts are used by the UV table, which a model of per_band can load
   * with with_uv_background 0 */
  const int uv_table_loaded =
      cooling->with_uv_background || cooling_band_reads_uv_table(cooling);
  const double uvb_redshift_values[4] = {
      cooling->uv_background_redshift_on,
      cooling->uv_background_redshift_full_on,
      cooling->uv_background_redshift_drop,
      cooling->uv_background_redshift_off};
  for (int i = 0; i < 4; i++)
    if (!uv_table_loaded &&
        uvb_redshift_values[i] > COOLING_GEAJAY_REDSHIFT_UNSET)
      error(
          "%s is set, but it is not read: no UV background table is loaded "
          "(GeajayCooling:with_uv_background is 0 and no model of per_band is "
          "uv_table).",
          uvb_redshift_keys[i]);

  cooling_refuse_inert_keys(cooling);
}

#endif /* SWIFT_COOLING_GEAJAY_IO_H */
