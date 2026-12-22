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
#ifndef SWIFT_FEEDBACK_GEAR_RADIATION_SELECTION_H
#define SWIFT_FEEDBACK_GEAR_RADIATION_SELECTION_H

/**
 * @file src/feedback/GEAR/radiation_selection.h
 * @brief The parts of the GEAR subgrid radiation compiled into this build
 * (./configure --with-subgrid-radiation) and the reading of their run-time
 * switches.
 *
 * Standalone, so that the cooling and stars modules can read a switch too.
 */

/* Config parameters. */
#include <config.h>

/* Local includes */
#include "error.h"
#include "inline.h"
#include "parser.h"

/* Standard includes */
#include <string.h>

#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
#define RADIATION_COMPILED_PRESSURE 1
#else
#define RADIATION_COMPILED_PRESSURE 0
#endif

#ifdef GEAR_SUBGRID_RADIATION_HII
#define RADIATION_COMPILED_HII 1
#else
#define RADIATION_COMPILED_HII 0
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF
#define RADIATION_COMPILED_ISRF 1
#else
#define RADIATION_COMPILED_ISRF 0
#endif

/* Compiled by the isrf part too. */
#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV
#define RADIATION_COMPILED_SOBOLEV 1
#else
#define RADIATION_COMPILED_SOBOLEV 0
#endif

/*! Bit of a part in #radiation_selection_absent_mask(). */
#define RADIATION_SELECTION_BIT_PRESSURE 1
#define RADIATION_SELECTION_BIT_HII 2
#define RADIATION_SELECTION_BIT_ISRF 4
#define RADIATION_SELECTION_BIT_SOBOLEV 8

/**
 * @brief The parts of the subgrid radiation NOT compiled into this build.
 *
 * @return Sum of the RADIATION_SELECTION_BIT_* of the absent parts; 0 for
 * --with-subgrid-radiation=all.
 */
__attribute__((always_inline)) INLINE static int
radiation_selection_absent_mask(void) {
  return (RADIATION_COMPILED_PRESSURE ? 0 : RADIATION_SELECTION_BIT_PRESSURE) |
         (RADIATION_COMPILED_HII ? 0 : RADIATION_SELECTION_BIT_HII) |
         (RADIATION_COMPILED_ISRF ? 0 : RADIATION_SELECTION_BIT_ISRF) |
         (RADIATION_COMPILED_SOBOLEV ? 0 : RADIATION_SELECTION_BIT_SOBOLEV);
}

/**
 * @brief Read the on/off switch of a part of the subgrid radiation.
 *
 * @param params The parsed parameters.
 * @param name The switch, e.g. "GEARFeedback:with_photoionization".
 * @param compiled Is the part compiled into this build?
 * @return The value of the switch (default 0), or 0 if the part is absent.
 */
__attribute__((always_inline)) INLINE static int radiation_selection_get_switch(
    struct swift_params *params, const char *name, const int compiled) {
  if (!compiled) return 0;
  return parser_get_opt_param_int(params, name, 0);
}

/*! The H2 self-shielding choice of the geajay cooling. */
#define RADIATION_SELECTION_H2_SHIELDING_KEY "GeajayCooling:h2_self_shielding"

/*! A value of that key with this start selects the transported H2 column: the
    packet carries the H2 column of its path, which shields the light of the
    stars, and the H2 lines absorb light on that path. The rest of the value
    names the length that shields the background. */
#define RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX \
  "transported_column_background_"

/*! The former name of that start, accepted so that old files still run. */
#define RADIATION_SELECTION_FORMER_COLUMN_PREFIX "line_absorption_background_"

/*! The length of that key that is rho / |grad rho|. */
#define RADIATION_SELECTION_SOBOLEV_LENGTH "sobolev"

/**
 * @brief Find the background length in a value that selects the transported H2
 * column.
 *
 * @param value The value of #RADIATION_SELECTION_H2_SHIELDING_KEY.
 * @return The text after the current or the former prefix, or NULL if the value
 * has neither.
 */
__attribute__((always_inline)) INLINE static const char *
radiation_selection_get_background_length(const char *value) {

  const char *const prefixes[] = {RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX,
                                  RADIATION_SELECTION_FORMER_COLUMN_PREFIX};

  for (int k = 0; k < 2; k++) {
    const size_t length = strlen(prefixes[k]);
    if (strncmp(value, prefixes[k], length) == 0) return value + length;
  }
  return NULL;
}

/**
 * @brief Read the H2 self-shielding choice of the geajay cooling.
 *
 * Read here so that the feedback, which needs the transported column and the
 * Sobolev length, and the cooling agree. An absent key reads as "none" and is
 * not saved as a default, so that the cooling can still require it. Another
 * cooling does not use the key, but stops the run if its value asks for the
 * transported column.
 *
 * @param params The parsed parameters.
 * @param length (return) The shielding length, of the background alone with
 * the transported column. Not checked here. Size PARSER_MAX_LINE_SIZE.
 * @return 1 if the value selects the transported H2 column, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int
radiation_selection_read_H2_shielding(struct swift_params *params,
                                      char *length) {
  strcpy(length, "none");
#if defined(COOLING_GEAJAY)
  if (!parser_does_param_exist(params, RADIATION_SELECTION_H2_SHIELDING_KEY))
    return 0;
  char value[PARSER_MAX_LINE_SIZE];
  parser_get_param_string(params, RADIATION_SELECTION_H2_SHIELDING_KEY, value);
  const char *background_length =
      radiation_selection_get_background_length(value);
  strcpy(length, background_length != NULL ? background_length : value);
  return background_length != NULL;
#else
  /* Read in place: parser_get_*() would list this ignored key as used */
  for (int i = 0; i < params->paramCount; i++) {
    if (strcmp(params->data[i].name, RADIATION_SELECTION_H2_SHIELDING_KEY) ==
            0 &&
        strncmp(params->data[i].value,
                RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX,
                strlen(RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX)) == 0)
      error(RADIATION_SELECTION_H2_SHIELDING_KEY
            " is '%s', but this build has no geajay cooling. The "
            "transported H2 column needs ./configure --with-cooling=geajay_N. "
            "With another cooling, "
            "remove the key or give it a plain length or "
            "none.",
            params->data[i].value);
  }
  return 0;
#endif
}

/**
 * @brief Does the H2 self-shielding of the cooling use the Sobolev length,
 * which needs the density gradient of the gradient loop?
 *
 * @param params The parsed parameters.
 * @return 1 for the Sobolev length, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int
radiation_selection_wants_density_gradient(struct swift_params *params) {
  char length[PARSER_MAX_LINE_SIZE];
  radiation_selection_read_H2_shielding(params, length);
  return strcmp(length, RADIATION_SELECTION_SOBOLEV_LENGTH) == 0;
}

/**
 * @brief Stop the run if the transported H2 column is on and the cooling cannot
 * support it.
 *
 * The packet carries the H2 column and the cooling library must not shield the
 * transported rate a second time. Called by the cooling module when it reads
 * its switches.
 *
 * @param transported_column Is the transported H2 column selected?
 * @param with_ISRF Is the ISRF on?
 * @param network Level of the chemistry network of the cooling (0 to 3).
 * @param library_refusal Why the library cannot leave the transported rate
 * unshielded, or NULL if it can.
 */
__attribute__((always_inline)) INLINE static void
radiation_selection_refuse_H2_transported_column(const int transported_column,
                                                 const int with_ISRF,
                                                 const int network,
                                                 const char *library_refusal) {
  if (!transported_column) return;
  if (!with_ISRF)
    error(RADIATION_SELECTION_H2_SHIELDING_KEY
          ": the transported column needs the ISRF: a build with the isrf part "
          "of "
          "--with-subgrid-radiation and "
          "GEARFeedback:with_interstellar_radiation_field: 1.");
  if (network < 2)
    error(RADIATION_SELECTION_H2_SHIELDING_KEY
          ": the transported column needs a cooling network that tracks H2 "
          "(level 2 or above), this cooling has level %d.",
          network);
  if (library_refusal != NULL)
    error(RADIATION_SELECTION_H2_SHIELDING_KEY
          ": the transported column is not supported: %s",
          library_refusal);
}

/**
 * @brief Warn once if the parameter file sets keys of an absent part.
 *
 * A key belongs to the part if its name starts with one of @p prefixes. The
 * keys are ignored, never an error.
 *
 * @param params The parsed parameters.
 * @param part The part's configure name (rp, hii or isrf).
 * @param prefixes The key prefixes of the part, NULL-terminated.
 */
__attribute__((always_inline)) INLINE static void
radiation_selection_warn_absent_part_keys(const struct swift_params *params,
                                          const char *part,
                                          const char *const *prefixes) {
  int count = 0;
  const char *first = NULL;
  for (int i = 0; i < params->paramCount; i++) {
    for (int k = 0; prefixes[k] != NULL; k++) {
      if (strncmp(params->data[i].name, prefixes[k], strlen(prefixes[k])) ==
          0) {
        if (first == NULL) first = params->data[i].name;
        count++;
        break;
      }
    }
  }
  if (count > 0 && engine_rank == 0)
    warning(
        "%d parameter(s) of the subgrid radiation part '%s' (first: %s) are "
        "ignored: this build has no '%s' (./configure "
        "--with-subgrid-radiation).",
        count, part, first, part);
}

/**
 * @brief Warn once per absent part whose keys the parameter file sets.
 *
 * @param params The parsed parameters.
 */
__attribute__((always_inline)) INLINE static void
radiation_selection_warn_absent_parts(const struct swift_params *params) {
  if (!RADIATION_COMPILED_PRESSURE) {
    const char *const keys[] = {"GEARFeedback:with_radiation_pressure",
                                "GEARFeedback:radiation_pressure_", NULL};
    radiation_selection_warn_absent_part_keys(params, "rp", keys);
  }
  if (!RADIATION_COMPILED_HII) {
    const char *const keys[] = {"GEARFeedback:with_photoionization",
                                "GEARFeedback:HII_", "Stars:HII_", NULL};
    radiation_selection_warn_absent_part_keys(params, "hii", keys);
  }
  if (!RADIATION_COMPILED_ISRF) {
    const char *const keys[] = {
        "GEARFeedback:with_interstellar_radiation_field", "GEARFeedback:ISRF_",
        NULL};
    radiation_selection_warn_absent_part_keys(params, "isrf", keys);
  }
}

#endif /* SWIFT_FEEDBACK_GEAR_RADIATION_SELECTION_H */
