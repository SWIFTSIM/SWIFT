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
 * @file src/feedback/GEAR/radiation_table_io.c
 * @brief HDF5 reading and interpolation-table building for GEAR radiation
 * feedback.
 */

/* Config parameters. */
#include <config.h>

/* Include header */
#include "engine.h"
#include "error.h"
#include "hdf5_functions.h"
#include "interpolation.h"
#include "minmax.h"
#include "radiation.h"
#include "stellar_evolution.h"
#include "stellar_evolution_struct.h"
#include "units.h"

#include <float.h>
#include <string.h>

/**
 * @brief Read a scalar HDF5 string attribute (fixed- or variable-length)
 * into a NUL-terminated buffer.
 *
 * io_read_attribute() cannot read the variable-length UTF-8 strings that
 * pychem writes.
 *
 * @param group_id Open HDF5 group id.
 * @param name Attribute name.
 * @param out Output buffer, NUL-terminated on return.
 * @param out_size Size of out, including the terminating NUL.
 * @param truncate If 0, an attribute too long for out_size is fatal; if
 * non-zero, it is silently truncated to fit.
 */
static void radiation_read_string_attribute_impl(hid_t group_id,
                                                 const char *name, char *out,
                                                 size_t out_size,
                                                 const int truncate) {

  const hid_t h_attr = H5Aopen(group_id, name, H5P_DEFAULT);
  if (h_attr < 0) error("Error while opening attribute '%s'", name);

  const hid_t h_type = H5Aget_type(h_attr);
  if (h_type < 0) error("Error while getting the type of attribute '%s'", name);

  if (H5Tis_variable_str(h_type) > 0) {
    /* Read into the attribute's native type: a fresh H5T_C_S1 type differs in
       character set (ASCII vs UTF-8) and has no registered conversion. */
    char *tmp = NULL;
    if (H5Aread(h_attr, h_type, &tmp) < 0)
      error("Error while reading string attribute '%s'", name);

    const size_t len = strlen(tmp);
    if (len >= out_size && !truncate) {
      error(
          "String attribute '%s' (%zu bytes) does not fit in the %zu-byte "
          "buffer.",
          name, len, out_size);
    }

    strncpy(out, tmp, out_size - 1);
    out[out_size - 1] = '\0';

    const hid_t h_space = H5Aget_space(h_attr);
    H5Dvlen_reclaim(h_type, h_space, H5P_DEFAULT, &tmp);
    H5Sclose(h_space);
  } else {
    const size_t fixed_size = H5Tget_size(h_type);
    if (fixed_size >= out_size && !truncate)
      error(
          "String attribute '%s' (%zu bytes) does not fit in the %zu-byte "
          "buffer.",
          name, fixed_size, out_size);

    char *tmp = (char *)calloc(fixed_size + 1, sizeof(char));
    if (tmp == NULL) error("Failed to allocate string attribute buffer.");
    if (H5Aread(h_attr, h_type, tmp) < 0)
      error("Error while reading string attribute '%s'", name);
    const size_t kept = min(fixed_size, out_size - 1);
    memcpy(out, tmp, kept);
    out[kept] = '\0';
    free(tmp);
  }

  H5Tclose(h_type);
  H5Aclose(h_attr);
}

/**
 * @brief Read a string attribute, failing if it does not fit.
 *
 * The caller parses the result, so truncation is not acceptable.
 *
 * @param group_id Open HDF5 group id.
 * @param name The attribute's name.
 * @param out (output) The buffer to fill.
 * @param out_size The size of @p out, in bytes.
 */
static void radiation_read_string_attribute(hid_t group_id, const char *name,
                                            char *out, size_t out_size) {
  radiation_read_string_attribute_impl(group_id, name, out, out_size,
                                       /*truncate=*/0);
}

/**
 * @brief Read a string attribute, truncating it if it does not fit.
 *
 * For values that are only reported, never parsed.
 *
 * @param group_id Open HDF5 group id.
 * @param name The attribute's name.
 * @param out (output) The buffer to fill.
 * @param out_size The size of @p out, in bytes.
 */
static void radiation_read_string_attribute_truncating(hid_t group_id,
                                                       const char *name,
                                                       char *out,
                                                       size_t out_size) {
  radiation_read_string_attribute_impl(group_id, name, out, out_size,
                                       /*truncate=*/1);
}

const char *const radiation_table_source_keys[RADIATION_TABLE_SOURCE_COUNT] = {
    "qh_source", "lwpe_source", "stellar_evolution_source", "source"};

/**
 * @brief Read the table's own provenance into the #radiation model.
 *
 * Reported by #radiation_print. Every attribute is optional: a table with
 * none leaves every #radiation.table_source entry empty.
 *
 * @param rad (output) The #radiation model to fill.
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param grid The #radiation_grid_metadata already read from @p group_id.
 */
static void radiation_read_table_identity(
    struct radiation *rad, hid_t group_id,
    const struct radiation_grid_metadata *grid) {

  for (int i = 0; i < RADIATION_TABLE_SOURCE_COUNT; i++) {
    rad->table_source[i][0] = '\0';

    if (H5Aexists(group_id, radiation_table_source_keys[i]) <= 0) continue;

    radiation_read_string_attribute_truncating(
        group_id, radiation_table_source_keys[i], rad->table_source[i],
        RADIATION_TABLE_SOURCE_SIZE);
  }

  rad->table_n_mass = grid->n_mass;
  rad->table_mass_min = (float)exp10((double)grid->log_mass_min);
  rad->table_mass_max =
      (float)exp10((double)grid->log_mass_min +
                   (grid->n_mass - 1) * (double)grid->mass_step);

  if (grid->is_2d) {
    rad->table_n_metallicity = grid->n_metallicity;
    rad->table_metallicity_min = grid->metallicity[0];
    rad->table_metallicity_max = grid->metallicity[grid->n_metallicity - 1];
  } else {
    rad->table_n_metallicity = 0;
    rad->table_metallicity_min = 0.f;
    rad->table_metallicity_max = 0.f;
  }
}

/**
 * @brief Check that a Data/Radiation dataset's "units" attribute matches
 * the unit the reader assumes.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param dataset_name Name of the dataset to check.
 * @param expected_units The expected unit string (e.g. "erg/s"), compared
 * verbatim.
 */
static void radiation_check_dataset_units(hid_t group_id,
                                          const char *dataset_name,
                                          const char *expected_units) {

  const hid_t h_dataset = H5Dopen(group_id, dataset_name, H5P_DEFAULT);
  if (h_dataset < 0)
    error("Error while opening dataset '%s' to check its units.", dataset_name);

  char actual_units[64];
  radiation_read_string_attribute(h_dataset, "units", actual_units,
                                  sizeof(actual_units));

  H5Dclose(h_dataset);

  if (strcmp(actual_units, expected_units) != 0) {
    error(
        "Data/Radiation/%s declares units='%s', but SWIFT's reader assumes "
        "'%s'. This table's unit convention no longer matches what this "
        "code converts. Aborting rather than silently misinterpreting "
        "the physics.",
        dataset_name, actual_units, expected_units);
  }
}

/**
 * @brief Turn one field's edge_policy_<field>_below/above attribute pair
 * into an #interpolate_boundary_condition on the mass axis.
 *
 * "linear" is not supported, and "constant below / zero above" has no
 * #interpolate_boundary_condition. Both stop the run.
 *
 * @param below The field's edge_policy_<field>_below value.
 * @param above The field's edge_policy_<field>_above value.
 * @param field_name Name of the field these came from, for the error
 * message only.
 * @return The matching #interpolate_boundary_condition.
 */
static enum interpolate_boundary_condition radiation_parse_edge_policy(
    const char *below, const char *above, const char *field_name) {

  int zero_below = 0;
  if (strcmp(below, "zero") == 0) {
    zero_below = 1;
  } else if (strcmp(below, "constant") != 0) {
    error(
        "Data/Radiation field '%s': edge_policy_%s_below='%s' has no SWIFT "
        "#interpolate_boundary_condition equivalent (only \"zero\" and "
        "\"constant\" are supported).",
        field_name, field_name, below);
  }

  int zero_above = 0;
  if (strcmp(above, "zero") == 0) {
    zero_above = 1;
  } else if (strcmp(above, "constant") != 0) {
    error(
        "Data/Radiation field '%s': edge_policy_%s_above='%s' has no SWIFT "
        "#interpolate_boundary_condition equivalent (only \"zero\" and "
        "\"constant\" are supported).",
        field_name, field_name, above);
  }

  if (zero_below && zero_above) return boundary_condition_zero;
  if (zero_below && !zero_above) return boundary_condition_zero_const;
  if (!zero_below && !zero_above) return boundary_condition_const;

  error(
      "Data/Radiation field '%s': edge policy 'constant below / zero "
      "above' has no SWIFT #interpolate_boundary_condition equivalent.",
      field_name);
  return boundary_condition_error;
}

/**
 * @brief Read one field's edge_policy_<field>_below/above attribute pair and
 * parse it, see radiation_parse_edge_policy().
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param field_name The <field> of the attribute names.
 * @param gating_dataset The dataset the pair belongs to, or NULL if the pair
 * is always required. A pair of a missing dataset is not read.
 * @return The mass-axis #interpolate_boundary_condition, or
 * #boundary_condition_error if the gating dataset is missing.
 */
static enum interpolate_boundary_condition radiation_read_edge_policy(
    hid_t group_id, const char *field_name, const char *gating_dataset) {

  if (gating_dataset != NULL &&
      H5Lexists(group_id, gating_dataset, H5P_DEFAULT) <= 0)
    return boundary_condition_error;

  char below_attribute[64], above_attribute[64];
  snprintf(below_attribute, sizeof(below_attribute), "edge_policy_%s_below",
           field_name);
  snprintf(above_attribute, sizeof(above_attribute), "edge_policy_%s_above",
           field_name);

  char below[16], above[16];
  radiation_read_string_attribute(group_id, below_attribute, below,
                                  sizeof(below));
  radiation_read_string_attribute(group_id, above_attribute, above,
                                  sizeof(above));

  return radiation_parse_edge_policy(below, above, field_name);
}

/**
 * @brief Read the grid metadata of the Data/Radiation group.
 *
 * Reads "dimensionality" ("M" or "M,Z"), the "m0"/"dm"/"nm" mass grid and,
 * for "M,Z", "nz", "Metallicity" and the mass-axis edge_policy_* attributes,
 * see radiation_read_edge_policy(). The edge_policy_* of L_PE, L_LW and Teff
 * are read only if their dataset exists.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param grid (output) The #radiation_grid_metadata to fill in.
 */
void radiation_read_grid_metadata(hid_t group_id,
                                  struct radiation_grid_metadata *grid) {

  radiation_read_string_attribute(group_id, "dimensionality",
                                  grid->dimensionality,
                                  sizeof(grid->dimensionality));

  io_read_attribute(group_id, "m0", FLOAT, &grid->log_mass_min);
  io_read_attribute(group_id, "dm", FLOAT, &grid->mass_step);
  io_read_attribute(group_id, "nm", INT, &grid->n_mass);

  if (!(grid->mass_step > 0.f))
    error(
        "Data/Radiation's 'dm' attribute is %.4g; it must be a strictly "
        "positive mass-grid step.",
        (double)grid->mass_step);

  if (grid->n_mass < 2)
    error(
        "Data/Radiation's 'nm' attribute is %d; at least 2 mass points are "
        "needed to interpolate.",
        grid->n_mass);

  grid->n_metallicity = 0;
  grid->metallicity = NULL;

  if (strcmp(grid->dimensionality, "M,Z") == 0) {
    grid->is_2d = 1;

    io_read_attribute(group_id, "nz", INT, &grid->n_metallicity);

    if (grid->n_metallicity < 2)
      error(
          "Data/Radiation's 'nz' attribute is %d; at least 2 metallicity "
          "points are needed to interpolate the log10(Z) axis.",
          grid->n_metallicity);

    grid->metallicity = (float *)malloc(sizeof(float) * grid->n_metallicity);
    if (grid->metallicity == NULL)
      error("Failed to allocate the radiation table metallicity grid.");

    io_read_array_dataset(group_id, "Metallicity", FLOAT, grid->metallicity,
                          grid->n_metallicity);

    for (int i = 0; i < grid->n_metallicity; i++) {
      if (grid->metallicity[i] <= 0.f)
        error(
            "Data/Radiation's 'Metallicity' dataset entry %d is %.4g "
            "(<= 0): the metallicity axis is interpolated in log10(Z), "
            "which requires every entry to be strictly positive.",
            i, (double)grid->metallicity[i]);
      if (i > 0 && !(grid->metallicity[i] > grid->metallicity[i - 1]))
        error(
            "Data/Radiation's 'Metallicity' dataset is not strictly "
            "increasing at entry %d (%.4g after %.4g): the metallicity axis "
            "is bracketed node by node, which requires a sorted grid.",
            i, (double)grid->metallicity[i], (double)grid->metallicity[i - 1]);
    }

    grid->edge_policy_luminosity =
        radiation_read_edge_policy(group_id, "luminosity", NULL);
    grid->edge_policy_q_h = radiation_read_edge_policy(group_id, "q_h", NULL);
    grid->edge_policy_mean_excess_energy =
        radiation_read_edge_policy(group_id, "mean_excess_energy", NULL);

    /* Teff, L_PE and L_LW are optional, see #with_ISRF: guard on the dataset
       so an older table still loads. */
    grid->edge_policy_effective_temperature =
        radiation_read_edge_policy(group_id, "teff", "Teff");
    grid->edge_policy_luminosity_PE =
        radiation_read_edge_policy(group_id, "l_pe", "L_PE");
    grid->edge_policy_luminosity_LW =
        radiation_read_edge_policy(group_id, "l_lw", "L_LW");
  } else if (strcmp(grid->dimensionality, "M") == 0) {
    grid->is_2d = 0;
    grid->edge_policy_luminosity = boundary_condition_error;
    grid->edge_policy_q_h = boundary_condition_error;
    grid->edge_policy_mean_excess_energy = boundary_condition_error;
    grid->edge_policy_effective_temperature = boundary_condition_error;
    grid->edge_policy_luminosity_PE = boundary_condition_error;
    grid->edge_policy_luminosity_LW = boundary_condition_error;
  } else {
    error(
        "Data/Radiation has an unrecognised 'dimensionality' attribute "
        "'%s' (expected 'M' or 'M,Z').",
        grid->dimensionality);
  }
}

/**
 * @brief Check a table's IMF attributes ("imf_a_s", "imf_m_s",
 * "mass_min_msun", "mass_max_msun") against the run's IMF.
 *
 * A table without "Integrated_Q_H" is skipped. "imf_m_s" holds only the
 * interior breakpoints, compared with #initial_mass_function.mass_limits[1 ..
 * n_parts - 1]; mass_min_msun and mass_max_msun stand for the outer two.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param sm The #stellar_model (its imf must already be initialised).
 */
static void radiation_check_imf_consistency(hid_t group_id,
                                            const struct stellar_model *sm) {

  const htri_t exists = H5Lexists(group_id, "Integrated_Q_H", H5P_DEFAULT);
  if (exists <= 0) return;

  const struct initial_mass_function *imf = &sm->imf;

  double mass_min_msun, mass_max_msun;
  io_read_attribute(group_id, "mass_min_msun", DOUBLE, &mass_min_msun);
  io_read_attribute(group_id, "mass_max_msun", DOUBLE, &mass_max_msun);

  /* Check the segment count first, for a clearer error. */
  const hid_t attr_a_s = H5Aopen(group_id, "imf_a_s", H5P_DEFAULT);
  if (attr_a_s < 0) error("Error while opening attribute 'imf_a_s'");
  const hsize_t n_a_s = io_get_number_element_in_attribute(attr_a_s);
  H5Aclose(attr_a_s);
  if (n_a_s != (hsize_t)imf->n_parts)
    error(
        "Data/Radiation's 'imf_a_s' attribute has %llu segment(s), but "
        "sm->imf (read from this same file's Data/IMF group) has %d: "
        "Data/Radiation's Integrated_* datasets were precomputed against a "
        "different IMF than this file's own Data/IMF. Regenerate this "
        "table with pychem so Data/Radiation and Data/IMF agree, or point "
        "GEARFeedback:yields_table (or yields_table_first_stars) at a "
        "table whose Data/IMF already matches its own Integrated_* "
        "datasets.",
        (unsigned long long)n_a_s, imf->n_parts);

  double *imf_a_s = (double *)malloc(sizeof(double) * imf->n_parts);
  if (imf_a_s == NULL) error("Failed to allocate the 'imf_a_s' buffer.");
  io_read_array_attribute(group_id, "imf_a_s", DOUBLE, imf_a_s,
                          (hsize_t)imf->n_parts);

  const int n_interior = imf->n_parts - 1;
  double *imf_m_s = NULL;
  if (n_interior > 0) {
    const hid_t attr_m_s = H5Aopen(group_id, "imf_m_s", H5P_DEFAULT);
    if (attr_m_s < 0) error("Error while opening attribute 'imf_m_s'");
    const hsize_t n_m_s = io_get_number_element_in_attribute(attr_m_s);
    H5Aclose(attr_m_s);
    if (n_m_s != (hsize_t)n_interior)
      error(
          "Data/Radiation's 'imf_m_s' attribute has %llu segment(s), but "
          "sm->imf (read from this same file's Data/IMF group) has %d "
          "interior breakpoint(s): Data/Radiation's Integrated_* datasets "
          "were precomputed against a different IMF than this file's own "
          "Data/IMF. Regenerate this table with pychem so Data/Radiation "
          "and Data/IMF agree, or point GEARFeedback:yields_table (or "
          "yields_table_first_stars) at a table whose Data/IMF already "
          "matches its own Integrated_* datasets.",
          (unsigned long long)n_m_s, n_interior);

    imf_m_s = (double *)malloc(sizeof(double) * n_interior);
    if (imf_m_s == NULL) error("Failed to allocate the 'imf_m_s' buffer.");
    io_read_array_attribute(group_id, "imf_m_s", DOUBLE, imf_m_s,
                            (hsize_t)n_interior);
  }

  for (int k = 0; k <= imf->n_parts; k++) {
    const double expected = (k == 0)              ? mass_min_msun
                            : (k == imf->n_parts) ? mass_max_msun
                                                  : imf_m_s[k - 1];
    const float a = imf->mass_limits[k];
    const float b = (float)expected;
    if (fabsf(a - b) > 1e-4f * fmaxf(1.f, fabsf(a)))
      error(
          "Data/Radiation's IMF attrs disagree with sm->imf.mass_limits[%d] "
          "(table=%.8g Msun, SWIFT=%.8g Msun, read from this same file's "
          "Data/IMF group): Data/Radiation's Integrated_* datasets were "
          "precomputed against a different IMF than this file's own "
          "Data/IMF. Regenerate this table with pychem so Data/Radiation "
          "and Data/IMF agree, or point GEARFeedback:yields_table (or "
          "yields_table_first_stars) at a table whose Data/IMF already "
          "matches its own Integrated_* datasets.",
          k, b, a);
  }

  for (int k = 0; k < imf->n_parts; k++) {
    const float a = imf->exp[k];
    const float b = (float)imf_a_s[k];
    if (fabsf(a - b) > 1e-4f * fmaxf(1.f, fabsf(a)))
      error(
          "Data/Radiation's 'imf_a_s' attribute disagrees with "
          "sm->imf.exp[%d] (table=%.8g, SWIFT=%.8g, read from this same "
          "file's Data/IMF group): Data/Radiation's Integrated_* datasets "
          "were precomputed against a different IMF than this file's own "
          "Data/IMF. Regenerate this table with pychem so Data/Radiation "
          "and Data/IMF agree, or point GEARFeedback:yields_table (or "
          "yields_table_first_stars) at a table whose Data/IMF already "
          "matches its own Integrated_* datasets.",
          k, b, a);
  }

  free(imf_a_s);
  free(imf_m_s);
}

/**
 * @brief Read one CGS-valued Data/Radiation dataset, convert it to internal
 * units (and #RADIATION_DOT_N_ION_TABLE_SCALING) as float, optional log10.
 *
 * Aborts on float overflow. With debug checks, warns when a nonzero CGS value
 * collapses to exactly zero.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param dataset_name Name of the dataset to read.
 * @param count Number of elements ("nm", or "nm" * "nz" for a 2D table).
 * @param conversion_factor CGS values are divided by this to reach internal
 * units.
 * @param extra_scaling Additional divisor (#RADIATION_DOT_N_ION_TABLE_SCALING
 * for Q_H/DotEExcess, 1 for Luminosity).
 * @param expected_units Asserted against the dataset's "units" attribute.
 * @param log_data_internal (output, optional) If not NULL, array of length
 * @p count filled with log10 of the internal-unit value, floored at
 * #RADIATION_LOG_FLOOR_CGS on the CGS side.
 * @return Newly malloc'd float array of length @p count, in linear (not
 * logged) internal units. Caller must free().
 */
static float *radiation_read_cgs_array(hid_t group_id, const char *dataset_name,
                                       hsize_t count, double conversion_factor,
                                       double extra_scaling,
                                       const char *expected_units,
                                       float *log_data_internal) {

  radiation_check_dataset_units(group_id, dataset_name, expected_units);

  double *data_cgs = (double *)malloc(sizeof(double) * count);
  if (data_cgs == NULL)
    error("Failed to allocate the radiation table yields for %s.",
          dataset_name);

  io_read_array_dataset(group_id, dataset_name, DOUBLE, data_cgs, count);

  float *data = (float *)malloc(sizeof(float) * count);
  if (data == NULL)
    error("Failed to allocate the radiation table yields for %s.",
          dataset_name);

  /* log10(internal value) = log10(cgs value) - log_conversion */
  const double log_conversion = log10(conversion_factor) + log10(extra_scaling);

  for (hsize_t j = 0; j < count; j++) {
    const double value_internal =
        data_cgs[j] / conversion_factor / extra_scaling;

    if (fabs(value_internal) > (double)FLT_MAX) {
      error(
          "Radiation table '%s' entry %llu (%e cgs) converts to %e in "
          "internal units, exceeding FLT_MAX. This is a units/scaling bug; "
          "aborting rather than silently corrupting the physics.",
          dataset_name, (unsigned long long)j, data_cgs[j], value_internal);
    }

#ifdef SWIFT_DEBUG_CHECKS
    if (data_cgs[j] != 0. && (float)value_internal == 0.0f) {
      message(
          "WARNING: radiation table '%s' entry %llu (%e cgs, nonzero) "
          "collapsed to exactly 0 in internal units after conversion. "
          "Check RADIATION_DOT_N_ION_TABLE_SCALING and the unit system.",
          dataset_name, (unsigned long long)j, data_cgs[j]);
    }
#endif

    data[j] = (float)value_internal;

    if (log_data_internal != NULL) {
      const double floored_cgs = max(data_cgs[j], RADIATION_LOG_FLOOR_CGS);
      const double log_value_internal = log10(floored_cgs) - log_conversion;
      log_data_internal[j] = (float)log_value_internal;

#ifdef SWIFT_DEBUG_CHECKS
      /* Check the log10/exp10 round trip against the linear value, away from
         the floor. */
      if (data_cgs[j] > RADIATION_LOG_FLOOR_CGS * 1e10) {
        const double round_trip = exp10(log_value_internal);
        const double rel_diff =
            fabs(round_trip - value_internal) / fabs(value_internal);
        if (rel_diff > 1e-4) {
          error(
              "Radiation table '%s' entry %llu: log10/exp10 round-trip "
              "mismatch (internal=%e, round-trip=%e, rel_diff=%e). This "
              "indicates a bug in the log-log conversion, not the data.",
              dataset_name, (unsigned long long)j, value_internal, round_trip,
              rel_diff);
        }
      }
#endif
    }
  }

  free(data_cgs);
  return data;
}

/*! Marks an unused member offset in a #radiation_table_dataset. */
#define RADIATION_NO_OFFSET ((size_t)-1)

/**
 * @brief Conversion from the table's CGS values to internal units.
 */
enum radiation_table_conversion {

  /*! Erg per second. */
  radiation_conversion_power,

  /*! Rate-only factor, also for a dataset stored in erg/s: the scaling then
      cancels in #radiation_get_mean_excess_photon_energy_HI_from_integral,
      which returns cgs erg. */
  radiation_conversion_photons_per_time,

  /*! Kelvin. */
  radiation_conversion_temperature,

  /*! Spectral photon rate at the PE band lower edge, times its squared edge
      energy: comparable to the PE band emission rate. */
  radiation_conversion_power_PE_edge,

  /*! Same as #radiation_conversion_power_PE_edge for the LW band. */
  radiation_conversion_power_LW_edge,

  /*! The dataset is kept in its own (cgs or Myr) units. */
  radiation_conversion_none,
};

/**
 * @brief Which condition makes a dataset part of the read.
 */
enum radiation_table_condition {

  /*! Every table. */
  radiation_table_always,

  /*! Only if the group carries a Teff dataset
      (#radiation.has_effective_temperature). */
  radiation_table_if_effective_temperature,

  /*! Only with the ISRF (#radiation.with_ISRF). */
  radiation_table_if_ISRF,

  /*! Only if the group carries the PE photon energy datasets
      (#radiation.has_mean_photon_energy_PE). */
  radiation_table_if_mean_photon_energy_PE,

  /*! Only with the population dissociation factor and its datasets
      (#radiation.has_luminosity_LW_dissociating). */
  radiation_table_if_LW_dissociating,
};

/**
 * @brief How to read one Data/Radiation dataset into the #radiation tables.
 */
struct radiation_table_dataset {

  /*! Name of the dataset in the table. */
  const char *name;

  /*! Conversion to internal units. */
  enum radiation_table_conversion conversion;

  /*! Additional divisor (#RADIATION_DOT_N_ION_TABLE_SCALING for the photon
      rates, 1 otherwise). */
  double extra_scaling;

  /*! Asserted against the dataset's "units" attribute. */
  const char *units;

  /*! Offset in #radiation of the raw table (1D and 2D share a union). */
  size_t raw_offset;

  /*! Offset in #radiation of the IMF-integrated table, or
      #RADIATION_NO_OFFSET when the dataset has no "Integrated_<name>"
      companion. */
  size_t integrated_offset;

  /*! Offset in #radiation_grid_metadata of the mass-axis edge policy, or
      #RADIATION_NO_OFFSET to clamp. */
  size_t edge_policy_offset;

  /*! Lower band edge in eV the dataset's provenance must declare, or 0 for
      no such check. */
  double provenance_lower_edge_ev;

  /*! When the dataset is read. */
  enum radiation_table_condition condition;
};

/**
 * @brief Conversion factor from CGS to internal units.
 *
 * @param conversion The #radiation_table_conversion.
 * @param us The unit system.
 */
static double radiation_table_conversion_factor(
    const enum radiation_table_conversion conversion,
    const struct unit_system *us) {

  switch (conversion) {
    case radiation_conversion_power:
      return units_cgs_conversion_factor(us, UNIT_CONV_POWER);
    case radiation_conversion_photons_per_time:
      return units_cgs_conversion_factor(us, UNIT_CONV_PHOTONS_PER_TIME);
    case radiation_conversion_temperature:
      return units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);
    case radiation_conversion_power_PE_edge:
      return units_cgs_conversion_factor(us, UNIT_CONV_POWER) /
             (RADIATION_PE_BAND_LOWER_EDGE_CGS *
              RADIATION_PE_BAND_LOWER_EDGE_CGS);
    case radiation_conversion_power_LW_edge:
      return units_cgs_conversion_factor(us, UNIT_CONV_POWER) /
             (RADIATION_LW_BAND_LOWER_EDGE_CGS *
              RADIATION_LW_BAND_LOWER_EDGE_CGS);
    case radiation_conversion_none:
      return 1.;
  }
  error("Unknown radiation table conversion %d.", (int)conversion);
  return 1.;
}

/**
 * @brief Read the "Integrated_<dataset name>" companion of a Data/Radiation
 * dataset. The values stay in linear space.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param dataset_name Name of the raw dataset.
 * @param count Number of values.
 * @param conversion_factor Conversion of the raw dataset. "per Msun" is a fixed
 * physical mass, so it applies unchanged.
 * @param extra_scaling Extra scaling of the raw dataset.
 * @param expected_units Units of the raw dataset.
 * @return The values, to be freed by the caller.
 */
static float *radiation_read_integrated_array(hid_t group_id,
                                              const char *dataset_name,
                                              const hsize_t count,
                                              const double conversion_factor,
                                              const double extra_scaling,
                                              const char *expected_units) {

  char integrated_dataset_name[64];
  int written =
      snprintf(integrated_dataset_name, sizeof(integrated_dataset_name),
               "Integrated_%s", dataset_name);
  if (written < 0 || (size_t)written >= sizeof(integrated_dataset_name))
    error("Dataset name 'Integrated_%s' does not fit in the buffer.",
          dataset_name);

  const htri_t integrated_exists =
      H5Lexists(group_id, integrated_dataset_name, H5P_DEFAULT);
  if (integrated_exists <= 0) {
    error(
        "This Data/Radiation group has no '%s' dataset. This table was "
        "generated before pychem added the precomputed IMF-integrated "
        "datasets and needs regenerating: run pychem's "
        "pychem_generate_hdf5_parameters on this table's own chimieparam "
        "file, then point GEARFeedback:yields_table (or "
        "yields_table_first_stars, for the PopIII model) at the "
        "regenerated file.",
        integrated_dataset_name);
  }

  char integrated_expected_units[32];
  written =
      snprintf(integrated_expected_units, sizeof(integrated_expected_units),
               "%s/Msun", expected_units);
  if (written < 0 || (size_t)written >= sizeof(integrated_expected_units))
    error("Units string '%s/Msun' does not fit in the buffer.", expected_units);

  /* NULL: the integral stays in linear space. */
  return radiation_read_cgs_array(group_id, integrated_dataset_name, count,
                                  conversion_factor, extra_scaling,
                                  integrated_expected_units, NULL);
}

/**
 * @brief What building the tables of one dataset needs, shared by the 1D and
 * the 2D build.
 */
struct radiation_table_build_inputs {

  /*! Open HDF5 "Data/Radiation" group id. */
  hid_t group_id;

  /*! The dataset to build. */
  const struct radiation_table_dataset *dataset;

  /*! The group's grid metadata. */
  const struct radiation_grid_metadata *grid;

  /*! Factor from the table's units to internal units. */
  double conversion_factor;

  /*! Number of points of the output mass grid. */
  int interpolation_size;

  /*! log10 of the output mass-grid bounds. */
  float log_mass_min_out;
  float log_mass_max_out;

  /*! The raw table in the #radiation struct (1D or 2D, they share a union). */
  void *raw;

  /*! The integrated table, or NULL if the dataset has none. */
  void *integrated;

  /*! Mass-axis boundary condition of the raw table. */
  enum interpolate_boundary_condition boundary_condition_mass;
};

/**
 * @brief Build the raw and integrated tables of a 1D (mass only) dataset.
 *
 * @param inputs The #radiation_table_build_inputs.
 */
static void radiation_build_tables_1d(
    const struct radiation_table_build_inputs *inputs) {

  const struct radiation_grid_metadata *grid = inputs->grid;
  const char *dataset_name = inputs->dataset->name;

  float *log_data = (float *)malloc(sizeof(float) * grid->n_mass);
  if (log_data == NULL)
    error("Failed to allocate the radiation table log-value yields for %s.",
          dataset_name);
  float *data = radiation_read_cgs_array(
      inputs->group_id, dataset_name, (hsize_t)grid->n_mass,
      inputs->conversion_factor, inputs->dataset->extra_scaling,
      inputs->dataset->units, log_data);

  interpolate_1d_init(inputs->raw, inputs->log_mass_min_out,
                      inputs->log_mass_max_out, inputs->interpolation_size,
                      grid->log_mass_min, grid->mass_step, grid->n_mass,
                      log_data, boundary_condition_const);
  free(data);
  free(log_data);

  if (inputs->integrated == NULL) return;

  /* The integrated table is read from the precomputed integral, see
     radiation_build_tables(). */
  float *integrated_data = radiation_read_integrated_array(
      inputs->group_id, dataset_name, (hsize_t)grid->n_mass,
      inputs->conversion_factor, inputs->dataset->extra_scaling,
      inputs->dataset->units);

  interpolate_1d_init(inputs->integrated, inputs->log_mass_min_out,
                      inputs->log_mass_max_out, inputs->interpolation_size,
                      grid->log_mass_min, grid->mass_step, grid->n_mass,
                      integrated_data, boundary_condition_const);

  free(integrated_data);
}

/**
 * @brief Build the raw and integrated tables of a 2D (mass and metallicity)
 * dataset.
 *
 * @param inputs The #radiation_table_build_inputs.
 */
static void radiation_build_tables_2d(
    const struct radiation_table_build_inputs *inputs) {

  const struct radiation_grid_metadata *grid = inputs->grid;
  const char *dataset_name = inputs->dataset->name;

  const hsize_t count = (hsize_t)grid->n_mass * (hsize_t)grid->n_metallicity;
  float *log_data = (float *)malloc(sizeof(float) * count);
  if (log_data == NULL)
    error("Failed to allocate the radiation table 2D log-value yields for %s.",
          dataset_name);
  float *data = radiation_read_cgs_array(
      inputs->group_id, dataset_name, count, inputs->conversion_factor,
      inputs->dataset->extra_scaling, inputs->dataset->units, log_data);

  float *log_z_nodes = (float *)malloc(sizeof(float) * grid->n_metallicity);
  if (log_z_nodes == NULL)
    error("Failed to allocate the radiation table 2D log10(Z) axis for %s.",
          dataset_name);
  for (int i = 0; i < grid->n_metallicity; i++)
    log_z_nodes[i] = log10f(grid->metallicity[i]);

  /* interpolate_2d_init() takes a double source array. */
  double *log_data_double = (double *)malloc(sizeof(double) * count);
  if (log_data_double == NULL)
    error("Failed to allocate the radiation table 2D log-value yields for %s.",
          dataset_name);
  for (hsize_t i = 0; i < count; i++) log_data_double[i] = (double)log_data[i];

  interpolate_2d_init(
      inputs->raw, log_z_nodes, grid->n_metallicity, log_z_nodes,
      grid->n_metallicity, inputs->log_mass_min_out, inputs->log_mass_max_out,
      inputs->interpolation_size, grid->log_mass_min, grid->mass_step,
      grid->n_mass, log_data_double, boundary_condition_const,
      inputs->boundary_condition_mass);

  free(log_data_double);
  free(log_data);
  free(data);

  if (inputs->integrated == NULL) {
    free(log_z_nodes);
    return;
  }

  /* The integrated table is read from the precomputed integral, see
     radiation_build_tables(). */
  float *integrated_data = radiation_read_integrated_array(
      inputs->group_id, dataset_name, count, inputs->conversion_factor,
      inputs->dataset->extra_scaling, inputs->dataset->units);

  double *integrated_data_double = (double *)malloc(sizeof(double) * count);
  if (integrated_data_double == NULL)
    error("Failed to allocate the radiation table 2D integrated yields for %s.",
          dataset_name);
  for (hsize_t i = 0; i < count; i++)
    integrated_data_double[i] = (double)integrated_data[i];

  /* Both axes clamp. */
  interpolate_2d_init(inputs->integrated, log_z_nodes, grid->n_metallicity,
                      log_z_nodes, grid->n_metallicity,
                      inputs->log_mass_min_out, inputs->log_mass_max_out,
                      inputs->interpolation_size, grid->log_mass_min,
                      grid->mass_step, grid->n_mass, integrated_data_double,
                      boundary_condition_const, boundary_condition_const);

  free(integrated_data_double);
  free(integrated_data);
  free(log_z_nodes);
}

/**
 * @brief Build the raw and IMF-integrated interpolation tables of one
 * Data/Radiation quantity, for a 1D or 2D table.
 *
 * The raw table holds log10(value in internal units, pychem-floored) so that
 * the linear interpolators act as log-log ones: every raw getter must
 * exponentiate the result. The
 * integrated table stays in linear space. It is read from the table's
 * "Integrated_<dataset name>" dataset (number-weighted, cumulative from
 * Mmin) and shares the output-grid bounds of the raw 2D table, so a
 * two-point subtraction query never sees a Z-axis mismatch. The 2D
 * metallicity axis uses the "Metallicity" nodes and is linear in log10(Z).
 * The mass-axis boundary condition of the 2D raw table comes from the
 * dataset's edge policy (a 1D table, the integrated tables and the
 * metallicity axis always clamp).
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param dataset The #radiation_table_dataset to build.
 * @param grid The group's own grid metadata (see
 * radiation_read_grid_metadata()).
 * @param sm The #stellar_model (for the output mass-grid bounds).
 * @param us The unit system.
 * @param rad The #radiation model whose tables are filled.
 */
static void radiation_build_tables(
    hid_t group_id, const struct radiation_table_dataset *dataset,
    const struct radiation_grid_metadata *grid, const struct stellar_model *sm,
    const struct unit_system *us, struct radiation *rad) {

  char *integrated_slot = dataset->integrated_offset == RADIATION_NO_OFFSET
                              ? NULL
                              : (char *)rad + dataset->integrated_offset;

  const struct radiation_table_build_inputs inputs = {
      .group_id = group_id,
      .dataset = dataset,
      .grid = grid,
      .conversion_factor =
          radiation_table_conversion_factor(dataset->conversion, us),
      .interpolation_size = rad->interpolation_size,
      .log_mass_min_out = log10f(sm->imf.mass_min),
      .log_mass_max_out = log10f(sm->imf.mass_max),
      /* The 1D and 2D tables of a quantity share a union, so one offset
         serves both. */
      .raw = (char *)rad + dataset->raw_offset,
      .integrated = integrated_slot,
      .boundary_condition_mass =
          dataset->edge_policy_offset == RADIATION_NO_OFFSET
              ? boundary_condition_const
              : *(const enum interpolate_boundary_condition
                      *)((const char *)grid + dataset->edge_policy_offset)};

  if (grid->is_2d)
    radiation_build_tables_2d(&inputs);
  else
    radiation_build_tables_1d(&inputs);
}

/**
 * @brief Check the provenance of a band-edge spectral-rate dataset.
 *
 * Its "lower_edge_energy" must match the band edge SWIFT assumes, and
 * "native_grid_spacing_dlnE" must be present (a value of 0.0 is legitimate).
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param dataset_name Name of the raw (non-"Integrated_") dataset to check.
 * @param expected_lower_edge_ev The band lower edge this reader is about to
 * assume, in eV.
 */
static void radiation_check_band_edge_provenance(
    hid_t group_id, const char *dataset_name, double expected_lower_edge_ev) {

  const hid_t h_dataset = H5Dopen(group_id, dataset_name, H5P_DEFAULT);
  if (h_dataset < 0)
    error("Error while opening dataset '%s' to check its provenance.",
          dataset_name);

  if (H5Aexists(h_dataset, "native_grid_spacing_dlnE") <= 0) {
    H5Dclose(h_dataset);
    error(
        "Data/Radiation/%s has no 'native_grid_spacing_dlnE' attribute: this "
        "table was generated before pychem recorded the edge value's own "
        "grid provenance and needs regenerating with pychem's "
        "pychem_generate_hdf5_parameters.",
        dataset_name);
  }

  char units[16];
  radiation_read_string_attribute(h_dataset, "lower_edge_energy_units", units,
                                  sizeof(units));
  if (strcmp(units, "eV") != 0) {
    H5Dclose(h_dataset);
    error(
        "Data/Radiation/%s declares lower_edge_energy_units='%s', but SWIFT "
        "assumes 'eV'.",
        dataset_name, units);
  }

  double lower_edge_energy_ev = 0.;
  io_read_attribute(h_dataset, "lower_edge_energy", DOUBLE,
                    &lower_edge_energy_ev);
  H5Dclose(h_dataset);

  if (fabs(lower_edge_energy_ev - expected_lower_edge_ev) >
      1e-6 * expected_lower_edge_ev) {
    error(
        "Data/Radiation/%s declares lower_edge_energy=%.6g eV, but SWIFT's "
        "own band split assumes %.6g eV: this table was generated for a "
        "different PE/LW band split than the code's, or is corrupted.",
        dataset_name, lower_edge_energy_ev, expected_lower_edge_ev);
  }
}

#define RADIATION_TABLE_DATASET(name, conversion, scaling, units, member, \
                                policy, edge_ev, condition)               \
  {name,                                                                  \
   conversion,                                                            \
   scaling,                                                               \
   units,                                                                 \
   offsetof(struct radiation, raw.member),                                \
   offsetof(struct radiation, integrated.member),                         \
   offsetof(struct radiation_grid_metadata, policy),                      \
   edge_ev,                                                               \
   condition}

/* A dataset with no "Integrated_" companion keeps its integrated offset unused;
   the Integrated_MeanPhotonEnergy* datasets are read as independent raw tables
   into #radiation.integrated. */
#define RADIATION_TABLE_DATASET_RAW_ONLY(name, conversion, units, raw_table, \
                                         policy, condition)                  \
  {name,                                                                     \
   conversion,                                                               \
   1.,                                                                       \
   units,                                                                    \
   offsetof(struct radiation, raw_table),                                    \
   RADIATION_NO_OFFSET,                                                      \
   policy,                                                                   \
   0.,                                                                       \
   condition}

/*! The datasets read by radiation_read_data(), in reading order.

    Q_H and DotEExcess use the rate-only conversion (DotEExcess is stored in
    erg/s). The band-edge datasets are E_lo^2 * dQ/dE in internal power units,
    comparable to the band emission rates, and their provenance is checked.
    The mean photon energies stay in cgs erg: Integrated_MeanPhotonEnergy* is
    the ratio of the integrated band rates, not a cumulative integral, so both
    datasets are raw tables, and both axes clamp (the fallback below the mass
    floor is the band midpoint, which L's "zero below" policy would not give).
    Teff has no Integrated_ dataset. */
static const struct radiation_table_dataset radiation_table_datasets[] = {
    RADIATION_TABLE_DATASET("Luminosity", radiation_conversion_power, 1.,
                            "erg/s", luminosities, edge_policy_luminosity, 0.,
                            radiation_table_always),
    RADIATION_TABLE_DATASET("Q_H", radiation_conversion_photons_per_time,
                            RADIATION_DOT_N_ION_TABLE_SCALING, "1/s", dot_N_ion,
                            edge_policy_q_h, 0., radiation_table_always),
    RADIATION_TABLE_DATASET("DotEExcess", radiation_conversion_photons_per_time,
                            RADIATION_DOT_N_ION_TABLE_SCALING, "erg/s",
                            dot_E_excess, edge_policy_mean_excess_energy, 0.,
                            radiation_table_always),
    RADIATION_TABLE_DATASET_RAW_ONLY(
        "Teff", radiation_conversion_temperature, "K",
        raw.effective_temperature,
        offsetof(struct radiation_grid_metadata,
                 edge_policy_effective_temperature),
        radiation_table_if_effective_temperature),
    RADIATION_TABLE_DATASET("L_PE", radiation_conversion_power, 1., "erg/s",
                            luminosity_PE, edge_policy_luminosity_PE, 0.,
                            radiation_table_if_ISRF),
    RADIATION_TABLE_DATASET("L_LW", radiation_conversion_power, 1., "erg/s",
                            luminosity_LW, edge_policy_luminosity_LW, 0.,
                            radiation_table_if_ISRF),
    RADIATION_TABLE_DATASET("L_LW_dissociating", radiation_conversion_power, 1.,
                            "erg/s", luminosity_LW_dissociating,
                            edge_policy_luminosity_LW, 0.,
                            radiation_table_if_LW_dissociating),
    RADIATION_TABLE_DATASET(
        "SpectralPhotonRateAtPEEdge", radiation_conversion_power_PE_edge, 1.,
        "1/s/erg", edge_photon_rate_PE, edge_policy_luminosity_PE,
        RADIATION_PE_BAND_LOWER_EDGE_EV, radiation_table_if_ISRF),
    RADIATION_TABLE_DATASET(
        "SpectralPhotonRateAtLWEdge", radiation_conversion_power_LW_edge, 1.,
        "1/s/erg", edge_photon_rate_LW, edge_policy_luminosity_LW,
        RADIATION_LW_BAND_LOWER_EDGE_EV, radiation_table_if_ISRF),
    RADIATION_TABLE_DATASET_RAW_ONLY(
        "MeanPhotonEnergyLW", radiation_conversion_none, "erg",
        raw.mean_photon_energy_LW, RADIATION_NO_OFFSET, radiation_table_always),
    RADIATION_TABLE_DATASET_RAW_ONLY(
        "Integrated_MeanPhotonEnergyLW", radiation_conversion_none, "erg",
        integrated.mean_photon_energy_LW, RADIATION_NO_OFFSET,
        radiation_table_always),
    RADIATION_TABLE_DATASET_RAW_ONLY(
        "MeanPhotonEnergyPE", radiation_conversion_none, "erg",
        raw.mean_photon_energy_PE, RADIATION_NO_OFFSET,
        radiation_table_if_mean_photon_energy_PE),
    RADIATION_TABLE_DATASET_RAW_ONLY(
        "Integrated_MeanPhotonEnergyPE", radiation_conversion_none, "erg",
        integrated.mean_photon_energy_PE, RADIATION_NO_OFFSET,
        radiation_table_if_mean_photon_energy_PE),
};

/**
 * @brief Upper bound of L_LW_dissociating / L_LW over the built tables.
 *
 * A single star reads the exp of a (bi)linear mix of the node log ratios, so
 * the node maximum bounds it. A population window is a positive mix of mass
 * cell increments of the cumulative tables, so the largest cell ratio bounds
 * it.
 *
 * @param rad The #radiation model, with both LW tables built.
 * @return The bound, at least 1.
 */
static float radiation_compute_LW_dissociating_factor_max(
    const struct radiation *rad) {

  double f_max = 1.;
  const float *raw_LW, *raw_diss, *int_LW, *int_diss;
  int n_rows, n_mass;
  if (rad->is_2d) {
    raw_LW = rad->raw.luminosity_LW_2d.data;
    raw_diss = rad->raw.luminosity_LW_dissociating_2d.data;
    int_LW = rad->integrated.luminosity_LW_2d.data;
    int_diss = rad->integrated.luminosity_LW_dissociating_2d.data;
    n_rows = rad->integrated.luminosity_LW_2d.Nx;
    n_mass = rad->integrated.luminosity_LW_2d.Ny;
  } else {
    raw_LW = rad->raw.luminosity_LW.data;
    raw_diss = rad->raw.luminosity_LW_dissociating.data;
    int_LW = rad->integrated.luminosity_LW.data;
    int_diss = rad->integrated.luminosity_LW_dissociating.data;
    n_rows = 1;
    n_mass = rad->integrated.luminosity_LW.N;
  }

  for (int k = 0; k < n_rows * n_mass; k++)
    f_max = fmax(f_max, exp10((double)raw_diss[k] - (double)raw_LW[k]));

  for (int i = 0; i < n_rows; i++) {
    for (int j = 0; j + 1 < n_mass; j++) {
      const int k = i * n_mass + j;
      const double d_LW = (double)int_LW[k + 1] - (double)int_LW[k];
      const double d_diss = (double)int_diss[k + 1] - (double)int_diss[k];
      if (d_LW > 0. && d_diss > 0.) f_max = fmax(f_max, d_diss / d_LW);
    }
  }
  return (float)f_max;
}

/*! Relative tolerance of the table's h2_dissociation_reference against the
    code constant #RADIATION_SIGMA_H2_OVER_E_LW_CGS. */
#define RADIATION_H2_REFERENCE_RELATIVE_TOLERANCE 1e-6

/*! Bound of L_LW_dissociating / L_LW above which the table is suspect: a
    stellar LW spectrum gives at most about 1.4. */
#define RADIATION_LW_DISSOCIATING_FACTOR_WARNING_LIMIT 3.f

/**
 * @brief Check that L_LW_dissociating is defined against the H2 dissociation
 * rate per unit LW energy that the code multiplies it by.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param sm The #stellar_model.
 */
static void radiation_check_LW_dissociating_reference(
    hid_t group_id, const struct stellar_model *sm) {

  if (H5Aexists(group_id, "h2_dissociation_reference") <= 0)
    error(
        "'%s': Data/Radiation carries L_LW_dissociating but no "
        "'h2_dissociation_reference' attribute.",
        sm->yields_table);
  double reference = 0.;
  io_read_attribute(group_id, "h2_dissociation_reference", DOUBLE, &reference);
  if (!(fabs(reference - RADIATION_SIGMA_H2_OVER_E_LW_CGS) <=
        RADIATION_H2_REFERENCE_RELATIVE_TOLERANCE *
            RADIATION_SIGMA_H2_OVER_E_LW_CGS))
    error(
        "'%s': L_LW_dissociating is defined against "
        "h2_dissociation_reference = %.10g cm^2/erg, but the code multiplies "
        "it by %.10g cm^2/erg.",
        sm->yields_table, reference, RADIATION_SIGMA_H2_OVER_E_LW_CGS);
}

/**
 * @brief Set #radiation.LW_dissociating_factor_max from the built
 * L_LW_dissociating and L_LW tables, and warn about a bound above 3.
 *
 * @param rad The #radiation model, with both LW tables built.
 * @param sm The #stellar_model.
 */
static void radiation_set_LW_dissociating_factor_max(
    struct radiation *rad, const struct stellar_model *sm) {

  rad->LW_dissociating_factor_max =
      radiation_compute_LW_dissociating_factor_max(rad);

  /* A larger bound weakens the clamps on the line transmission. */
  if (rad->LW_dissociating_factor_max >
          RADIATION_LW_DISSOCIATING_FACTOR_WARNING_LIMIT &&
      engine_rank == 0)
    warning(
        "'%s': L_LW_dissociating / L_LW reaches %.6g. Check the table: a "
        "stellar LW spectrum gives at most about 1.4.",
        sm->yields_table, (double)rad->LW_dissociating_factor_max);
}

/**
 * @brief Read the main-sequence lifetime table (2D "M,Z" tables only).
 *
 * MainSequenceLifetime has no 1D analogue, so @p grid must be 2D.
 *
 * Read in Myr, not internal units, see
 * #radiation.raw.main_sequence_lifetime_2d.
 *
 * Both axes clamp: a star below (above) the tabulated mass range is very
 * long-lived (short-lived).
 *
 * @param rad The #radiation model.
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param grid The group's own grid metadata; must be a 2D ("M,Z") table.
 * @param sm The #stellar_model.
 * @param us The unit system (unused).
 */
void radiation_read_main_sequence_lifetime_array(
    struct radiation *rad, hid_t group_id,
    const struct radiation_grid_metadata *grid, const struct stellar_model *sm,
    const struct unit_system *us) {

  if (!grid->is_2d) {
    error(
        "radiation_read_main_sequence_lifetime_array() called on a 1D "
        "('M') table: MainSequenceLifetime has no 1D analogue.");
  }

  const htri_t exists =
      H5Lexists(group_id, "MainSequenceLifetime", H5P_DEFAULT);
  if (exists <= 0) {
    error(
        "This 2D ('M,Z') Data/Radiation group has no 'MainSequenceLifetime' "
        "dataset. This table was generated before pychem added it and "
        "needs regenerating: run pychem's pychem_generate_hdf5_parameters "
        "on this table's own chimieparam file, then point "
        "GEARFeedback:yields_table (or yields_table_first_stars, for the "
        "PopIII model) at the regenerated file.");
  }

  const struct radiation_table_dataset main_sequence_lifetime = {
      "MainSequenceLifetime",
      radiation_conversion_none,
      1.,
      "Myr",
      offsetof(struct radiation, raw.main_sequence_lifetime_2d),
      RADIATION_NO_OFFSET,
      RADIATION_NO_OFFSET,
      0.,
      radiation_table_always};
  radiation_build_tables(group_id, &main_sequence_lifetime, grid, sm, us, rad);
}

/**
 * @brief Read the main-sequence-lifetime-inverse table of a 2D table (Age,
 * MainSequenceLifetimeInverse, MainSequenceLifetimeInverseExcluded).
 *
 * Does not use #radiation_build_tables(): the output axis is age, not mass.
 * The Z axis keeps the native log10(Z) nodes and the age axis is the native
 * "Age" grid (identity resample, so no blending with the placeholder value
 * of Excluded cells). Each row's Excluded cells must be contiguous to the
 * end of the row. They are reduced to #radiation.longest_ms_lifetime_myr per
 * native Z row: the largest non-Excluded age, or FLT_MAX if none is Excluded.
 *
 * @param rad The #radiation model.
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param grid The group's own grid metadata; must be a 2D ("M,Z") table.
 * @param sm The #stellar_model (unused).
 * @param us The unit system (unused).
 */
void radiation_read_main_sequence_lifetime_inverse_array(
    struct radiation *rad, hid_t group_id,
    const struct radiation_grid_metadata *grid, const struct stellar_model *sm,
    const struct unit_system *us) {

  if (!grid->is_2d) {
    error(
        "radiation_read_main_sequence_lifetime_inverse_array() called on a "
        "1D ('M') table: MainSequenceLifetimeInverse has no 1D analogue.");
  }

  if (grid->n_metallicity > RADIATION_MAX_METALLICITY_ROWS) {
    error(
        "Data/Radiation's 'nz' attribute is %d, exceeding this build's "
        "RADIATION_MAX_METALLICITY_ROWS=%d. Increase that compile-time cap "
        "(stellar_evolution_struct.h) and rebuild to load this table.",
        grid->n_metallicity, RADIATION_MAX_METALLICITY_ROWS);
  }

  const htri_t age_exists = H5Lexists(group_id, "Age", H5P_DEFAULT);
  const htri_t msli_exists =
      H5Lexists(group_id, "MainSequenceLifetimeInverse", H5P_DEFAULT);
  const htri_t excl_exists =
      H5Lexists(group_id, "MainSequenceLifetimeInverseExcluded", H5P_DEFAULT);
  if (age_exists <= 0 || msli_exists <= 0 || excl_exists <= 0) {
    error(
        "This 2D ('M,Z') Data/Radiation group is missing one of 'Age'/"
        "'MainSequenceLifetimeInverse'/'MainSequenceLifetimeInverseExcluded'. "
        "This table was generated before pychem added the population "
        "main-sequence-lifetime cap and needs regenerating: run pychem's "
        "pychem_generate_hdf5_parameters on this table's own chimieparam "
        "file, then point GEARFeedback:yields_table (or "
        "yields_table_first_stars, for the PopIII model) at the "
        "regenerated file.");
  }

  double a0, da, age_max_myr;
  int na;
  io_read_attribute(group_id, "a0", DOUBLE, &a0);
  io_read_attribute(group_id, "da", DOUBLE, &da);
  io_read_attribute(group_id, "na", INT, &na);
  io_read_attribute(group_id, "age_max_myr", DOUBLE, &age_max_myr);

  if (!(da > 0.))
    error(
        "Data/Radiation's 'da' attribute is %.4g; it must be a strictly "
        "positive log10(age) grid step.",
        da);
  if (na < 2)
    error(
        "Data/Radiation's 'na' attribute is %d; at least 2 age points are "
        "needed to interpolate.",
        na);

  rad->age_max_myr = (float)age_max_myr;

  /* Native log10(Z) axis, as in radiation_build_tables(). */
  float *log_z_nodes = (float *)malloc(sizeof(float) * grid->n_metallicity);
  if (log_z_nodes == NULL)
    error(
        "Failed to allocate the radiation table MainSequenceLifetimeInverse "
        "log10(Z) "
        "axis.");
  for (int i = 0; i < grid->n_metallicity; i++)
    log_z_nodes[i] = log10f(grid->metallicity[i]);

  /* Identity resample of the native age grid. */
  const float log_age_min = (float)a0;
  const float log_age_max = (float)(a0 + (na - 1) * da);

  const hsize_t count = (hsize_t)grid->n_metallicity * (hsize_t)na;

  float *log_data = (float *)malloc(sizeof(float) * count);
  if (log_data == NULL)
    error(
        "Failed to allocate the radiation table MainSequenceLifetimeInverse "
        "log-value "
        "buffer.");
  float *data = radiation_read_cgs_array(
      group_id, "MainSequenceLifetimeInverse", count, 1., 1., "Msun", log_data);

  double *log_data_double = (double *)malloc(sizeof(double) * count);
  if (log_data_double == NULL)
    error(
        "Failed to allocate the radiation table MainSequenceLifetimeInverse "
        "log-value "
        "double buffer.");
  for (hsize_t i = 0; i < count; i++) log_data_double[i] = (double)log_data[i];

  interpolate_2d_init(&rad->raw.main_sequence_lifetime_inverse_2d, log_z_nodes,
                      grid->n_metallicity, log_z_nodes, grid->n_metallicity,
                      log_age_min, log_age_max, na, log_age_min, (float)da, na,
                      log_data_double, boundary_condition_const,
                      boundary_condition_const);

  free(log_z_nodes);
  free(log_data_double);
  free(log_data);
  free(data);

  /* Reduce the Excluded mask to one scalar per native Z row. */
  hbool_t *excluded = (hbool_t *)malloc(sizeof(hbool_t) * count);
  if (excluded == NULL)
    error(
        "Failed to allocate the radiation table "
        "MainSequenceLifetimeInverseExcluded "
        "buffer.");
  io_read_array_dataset(group_id, "MainSequenceLifetimeInverseExcluded", BOOL,
                        excluded, count);

  double *age = (double *)malloc(sizeof(double) * na);
  if (age == NULL) error("Failed to allocate the radiation table Age buffer.");
  io_read_array_dataset(group_id, "Age", DOUBLE, age, na);

  for (int z = 0; z < grid->n_metallicity; z++) {
    int longest_index = -1;
    int seen_excluded = 0;
    for (int a = 0; a < na; a++) {
      const int is_excluded = excluded[(hsize_t)z * na + a] != 0;
      if (!is_excluded) {
        if (seen_excluded)
          error(
              "Data/Radiation's 'MainSequenceLifetimeInverseExcluded' row "
              "%d is not contiguous-True-to-the-end (a non-Excluded age "
              "follows an Excluded one at age index %d): the MS-lifetime "
              "cap's min()-gate safety proof requires this shape. "
              "Regenerate the table with pychem, or report this as a "
              "genuine pychem bug.",
              z, a);
        longest_index = a;
      } else {
        seen_excluded = 1;
      }
    }
    if (!seen_excluded) {
      rad->longest_ms_lifetime_myr[z] = FLT_MAX;
    } else if (longest_index >= 0) {
      rad->longest_ms_lifetime_myr[z] = (float)age[longest_index];
    } else {
      /* Every age of this row is Excluded: a threshold of 0 rejects every
         query for this row. */
      rad->longest_ms_lifetime_myr[z] = 0.f;
    }
  }

  free(age);
  free(excluded);
}

/**
 * @brief Open the "Data/Radiation" group of a yields table. The error names
 * the file and the regeneration step if the group is missing.
 *
 * @param filename The yields table filename to open (sm->yields_table).
 * @param file_id (output) The opened HDF5 file id.
 * @param group_id (output) The opened "Data/Radiation" group id.
 */
static void radiation_open_data_group(const char *filename, hid_t *file_id,
                                      hid_t *group_id) {

  *file_id = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (*file_id < 0) error("unable to open file %s.\n", filename);

  const htri_t exists = H5Lexists(*file_id, "Data/Radiation", H5P_DEFAULT);
  if (exists <= 0) {
    error(
        "'%s' has no 'Data/Radiation' group. This yields table was "
        "generated before the radiation-table migration and needs "
        "regenerating: run pychem's pychem_generate_hdf5_parameters on "
        "this table's own chimieparam file, then point "
        "GEARFeedback:yields_table (or yields_table_first_stars, for the "
        "PopIII model) at the regenerated file.",
        filename);
  }

  *group_id = H5Gopen(*file_id, "Data/Radiation", H5P_DEFAULT);
  if (*group_id < 0)
    error("unable to open group 'Data/Radiation' in %s.\n", filename);
}

/**
 * @brief Stop the run, naming the missing ones, if a required dataset is
 * absent from the Data/Radiation group.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param yields_table The yields table filename, for the message.
 * @param subject What is incomplete, e.g. "Data/Radiation", for the message.
 * @param dataset_names The names of the required datasets.
 * @param n_names The number of names.
 */
static void radiation_require_datasets(hid_t group_id, const char *yields_table,
                                       const char *subject,
                                       const char *const *dataset_names,
                                       const int n_names) {

  char missing[256] = "";
  for (int i = 0; i < n_names; i++) {
    if (H5Lexists(group_id, dataset_names[i], H5P_DEFAULT) > 0) continue;
    strncat(missing, " '", sizeof(missing) - strlen(missing) - 1);
    strncat(missing, dataset_names[i], sizeof(missing) - strlen(missing) - 1);
    strncat(missing, "'", sizeof(missing) - strlen(missing) - 1);
  }

  if (missing[0] != '\0')
    error(
        "'%s': %s group is missing%s. Regenerate the table with pychem's "
        "pychem_generate_hdf5_parameters on its own chimieparam file.",
        yields_table, subject, missing);
}

/**
 * @brief Check the datasets the run needs: the ISRF ones only if the ISRF is
 * on.
 *
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param rad The #radiation model, with #with_ISRF set.
 * @param yields_table The yields table filename, for the messages.
 */
static void radiation_check_required_datasets(hid_t group_id,
                                              const struct radiation *rad,
                                              const char *yields_table) {

  if (rad->with_ISRF) {
    const char *isrf_subject =
        "GEARFeedback:with_interstellar_radiation_field is on but this "
        "Data/Radiation";

    const char *const luminosity_datasets[] = {
        "L_PE", "L_LW", "Integrated_L_PE", "Integrated_L_LW"};
    radiation_require_datasets(group_id, yields_table, isrf_subject,
                               luminosity_datasets, 4);

    const char *const edge_photon_rate_datasets[] = {
        "SpectralPhotonRateAtPEEdge", "SpectralPhotonRateAtLWEdge",
        "Integrated_SpectralPhotonRateAtPEEdge",
        "Integrated_SpectralPhotonRateAtLWEdge"};
    radiation_require_datasets(group_id, yields_table, isrf_subject,
                               edge_photon_rate_datasets, 4);
  }

  const char *const mean_photon_energy_datasets[] = {
      "MeanPhotonEnergyLW", "Integrated_MeanPhotonEnergyLW"};
  radiation_require_datasets(group_id, yields_table, "Data/Radiation",
                             mean_photon_energy_datasets, 2);
}

/**
 * @brief Stop the run if the table's mass grid does not cover the IMF's mass
 * range.
 *
 * A star outside the grid would silently get the nearest edge's value. The
 * tolerance of half a grid cell absorbs float rounding of the two
 * independently computed bounds.
 *
 * @param grid The #radiation_grid_metadata of the table.
 * @param sm The #stellar_model, for the IMF and the table filename.
 */
static void radiation_check_mass_grid_covers_imf(
    const struct radiation_grid_metadata *grid,
    const struct stellar_model *sm) {

  const float log_mass_min_imf = log10f(sm->imf.mass_min);
  const float log_mass_max_imf = log10f(sm->imf.mass_max);
  const double log_mass_max_table =
      (double)grid->log_mass_min + (grid->n_mass - 1) * (double)grid->mass_step;
  const double tol = 0.5 * (double)grid->mass_step;

  if ((double)log_mass_min_imf < (double)grid->log_mass_min - tol ||
      (double)log_mass_max_imf > log_mass_max_table + tol) {
    error(
        "'%s': Data/Radiation's native mass grid [%.4g, %.4g] Msun does not "
        "cover the IMF's mass range [%.4g, %.4g] Msun. A star outside the "
        "table's own range would silently receive the nearest edge's "
        "photon budget (boundary_condition_const) instead of its own "
        "value. Regenerate the table over (at least) the IMF's mass range "
        "with pychem, or adjust the IMF's own mass_min/mass_max to fit "
        "inside the table.",
        sm->yields_table, (double)exp10(grid->log_mass_min),
        (double)exp10(log_mass_max_table), (double)sm->imf.mass_min,
        (double)sm->imf.mass_max);
  }
}

/**
 * @brief Set the flags of the optional datasets the table carries.
 *
 * Without Teff every star reports 0. Without L_LW_dissociating every star
 * keeps the factor 1. Only the ISRF packet transport needs the mean photon
 * energy of the PE band, and it checks for it.
 *
 * @param rad (output) The #radiation model whose flags are set.
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param sm The #stellar_model, for the messages.
 */
static void radiation_read_optional_dataset_flags(
    struct radiation *rad, hid_t group_id, const struct stellar_model *sm) {

  rad->has_effective_temperature =
      (char)(H5Lexists(group_id, "Teff", H5P_DEFAULT) > 0);

  if (rad->with_ISRF && rad->with_LW_population_dissociation) {
    rad->has_luminosity_LW_dissociating =
        (char)(H5Lexists(group_id, "L_LW_dissociating", H5P_DEFAULT) > 0 &&
               H5Lexists(group_id, "Integrated_L_LW_dissociating",
                         H5P_DEFAULT) > 0);
    if (rad->has_luminosity_LW_dissociating)
      radiation_check_LW_dissociating_reference(group_id, sm);
    else if (engine_rank == 0)
      warning(
          "'%s' has no L_LW_dissociating and Integrated_L_LW_dissociating: "
          "GEARFeedback:ISRF_LW_population_dissociation is on, but the stars "
          "of this table dissociate H2 at the constant rate per unit LW "
          "energy.",
          sm->yields_table);
  }

  rad->has_mean_photon_energy_PE =
      (char)(H5Lexists(group_id, "MeanPhotonEnergyPE", H5P_DEFAULT) > 0 &&
             H5Lexists(group_id, "Integrated_MeanPhotonEnergyPE", H5P_DEFAULT) >
                 0);
}

/**
 * @brief Build the tables of every dataset whose condition holds.
 *
 * The datasets the ISRF and the mean photon energy of the LW band need were
 * checked to exist before.
 *
 * @param rad The #radiation model whose tables are filled.
 * @param group_id Open HDF5 "Data/Radiation" group id.
 * @param grid The #radiation_grid_metadata of the table.
 * @param sm The #stellar_model.
 * @param us The unit system.
 */
static void radiation_build_all_tables(
    struct radiation *rad, hid_t group_id,
    const struct radiation_grid_metadata *grid, const struct stellar_model *sm,
    const struct unit_system *us) {

  const int n_datasets =
      sizeof(radiation_table_datasets) / sizeof(radiation_table_datasets[0]);
  for (int i = 0; i < n_datasets; i++) {
    const struct radiation_table_dataset *dataset =
        &radiation_table_datasets[i];

    switch (dataset->condition) {
      case radiation_table_always:
        break;
      case radiation_table_if_effective_temperature:
        if (!rad->has_effective_temperature) continue;
        break;
      case radiation_table_if_ISRF:
        if (!rad->with_ISRF) continue;
        break;
      case radiation_table_if_mean_photon_energy_PE:
        if (!rad->has_mean_photon_energy_PE) continue;
        break;
      case radiation_table_if_LW_dissociating:
        if (!rad->has_luminosity_LW_dissociating) continue;
        break;
    }

    if (dataset->provenance_lower_edge_ev > 0.)
      radiation_check_band_edge_provenance(group_id, dataset->name,
                                           dataset->provenance_lower_edge_ev);

    radiation_build_tables(group_id, dataset, grid, sm, us, rad);
  }
}

/**
 * @brief Stop the run if the table that was rebuilt on restart differs from
 * the one of the dumped run.
 *
 * @param rad The #radiation model, rebuilt from the table.
 * @param yields_table The yields table filename, for the message.
 * @param has_luminosity_LW_dissociating_before Whether the dumped run's table
 * had L_LW_dissociating.
 * @param LW_dissociating_factor_max_before The dumped run's dissociation
 * factor bound.
 */
static void radiation_check_table_unchanged_since_restart(
    const struct radiation *rad, const char *yields_table,
    const char has_luminosity_LW_dissociating_before,
    const float LW_dissociating_factor_max_before) {

  if (rad->has_luminosity_LW_dissociating ==
          has_luminosity_LW_dissociating_before &&
      rad->LW_dissociating_factor_max == LW_dissociating_factor_max_before)
    return;

  error(
      "'%s' changed since the restart files were written: "
      "L_LW_dissociating present %d -> %d, dissociation factor bound %.9g "
      "-> %.9g. Restart with the same table, or rerun from the ICs.",
      yields_table, (int)has_luminosity_LW_dissociating_before,
      (int)rad->has_luminosity_LW_dissociating,
      (double)LW_dissociating_factor_max_before,
      (double)rad->LW_dissociating_factor_max);
}

/**
 * @brief Read the radiation table yields.
 *
 * The tables are in internal units, except for a 2D table:
 * raw.main_sequence_lifetime_2d stays in Myr and
 * raw.main_sequence_lifetime_inverse_2d in Msun.
 *
 * @param rad The #radiation model.
 * @param params The simulation parameters.
 * @param sm The #stellar_model.
 * @param us The unit system.
 * @param phys_const The physical constants in internal units.
 * @param restart Are we restarting the simulation? (Is params NULL?)
 */
void radiation_read_data(struct radiation *rad, struct swift_params *params,
                         const struct stellar_model *sm,
                         const struct unit_system *us,
                         const struct phys_const *phys_const,
                         const int restart) {

  if (!restart) {
    rad->interpolation_size = parser_get_opt_param_int(
        params, "GEARRadiation:interpolation_size_mass", 500);
    if (rad->interpolation_size < 2) {
      error(
          "GEARRadiation:interpolation_size_mass must be >= 2; got "
          "%d.",
          rad->interpolation_size);
    }
  }

  /* On restart, the values of the dumped run, which #feedback_props keeps. */
  const char has_luminosity_LW_dissociating_before =
      rad->has_luminosity_LW_dissociating;
  const float LW_dissociating_factor_max_before =
      rad->LW_dissociating_factor_max;

  /* Zero every table so that radiation_clean() is safe whichever of the 1D
     and 2D variants is built. */
  radiation_reset_loaded_table(rad);

  hid_t file_id, group_id;
  radiation_open_data_group(sm->yields_table, &file_id, &group_id);

  struct radiation_grid_metadata grid;
  radiation_read_grid_metadata(group_id, &grid);
  rad->is_2d = grid.is_2d;

  radiation_read_table_identity(rad, group_id, &grid);

  radiation_check_required_datasets(group_id, rad, sm->yields_table);

  /* A no-op on a table without precomputed IMF-integrated datasets. */
  radiation_check_imf_consistency(group_id, sm);

  radiation_check_mass_grid_covers_imf(&grid, sm);

  if (rad->is_2d && engine_rank == 0) {
    message(
        "'%s' is a mass x metallicity (2D) radiation table; both "
        "individual-star and population (SSP/continuous_IMF) feedback are "
        "supported.",
        sm->yields_table);
  }

  radiation_read_optional_dataset_flags(rad, group_id, sm);

  radiation_build_all_tables(rad, group_id, &grid, sm, us);

  if (rad->has_luminosity_LW_dissociating)
    radiation_set_LW_dissociating_factor_max(rad, sm);

  if (restart)
    radiation_check_table_unchanged_since_restart(
        rad, sm->yields_table, has_luminosity_LW_dissociating_before,
        LW_dissociating_factor_max_before);

  /* These datasets exist only for 2D tables. */
  if (grid.is_2d) {
    radiation_read_main_sequence_lifetime_array(rad, group_id, &grid, sm, us);
    radiation_read_main_sequence_lifetime_inverse_array(rad, group_id, &grid,
                                                        sm, us);
  }

  free(grid.metallicity);
  h5_close_group(file_id, group_id);

  /* Mark the tables valid. */
  rad->is_active = 1;
}
