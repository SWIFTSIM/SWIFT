/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2024 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
 *               2024 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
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
#ifndef SWIFT_PLANETARY_EOS_UTILITIES_H
#define SWIFT_PLANETARY_EOS_UTILITIES_H

/**
 * @file equation_of_state/planetary/eos_utilities.h
 *
 * Utitilies for the planetary equations of state.
 */

/* Local headers. */
#include "eos_hm80.h"
#include "eos_ideal_gas.h"
#include "eos_linear.h"
#include "eos_sesame.h"
#include "eos_setup.h"
#include "eos_tillotson.h"
#include "parser.h"

/**
 * @brief The parameters of the equation of state.
 *
 * Parameter structs for all EoS of each type.
 */
struct eos_parameters {
  // Primary EoS parameters, with different elements for each EoS type
  struct idg_params all_idg[eos_count_idg];
  struct Til_params all_Til[eos_count_Til];
  struct Til_params all_Til_custom[eos_count_Til_custom];
  struct HM80_params all_HM80[eos_count_HM80];
  struct SESAME_params all_SESAME[eos_count_SESAME];
  struct SESAME_params all_ANEOS[eos_count_ANEOS];
  struct linear_params all_linear[eos_count_linear];
  struct SESAME_params all_custom[eos_count_custom];

  // Material parameters, for any EoS type
  struct mat_params all_mat_params[eos_count_total];

#ifdef MATERIAL_STRENGTH
  // Material strength parameters that are loaded from the simulation YAML file.
  struct strength_props strength_props;
#endif

#ifdef STRENGTH_DAMAGE_TENSILE_BENZ_ASPHAUG
  // Flaws for tensile damage, loaded from the ICs.
  struct strength_flaws strength_flaws;
#endif
};

/*! Primary EoS parameter struct */
extern struct eos_parameters eos;

/**
 * @brief Returns the index of a material in all_mat_params.
 *
 * @param mat_id The material ID.
 */
__attribute__((always_inline)) INLINE static int material_index_from_mat_id(
    enum eos_planetary_material_id mat_id) {

  const enum eos_planetary_type_id type =
      (enum eos_planetary_type_id)(mat_id / eos_type_factor);
  const int unit_id = mat_id % eos_type_factor;

  /* Select the material base type */
  switch (type) {

    /* Ideal gas EoS */
    case eos_type_idg:
      if (unit_id < eos_count_idg) return eos_cumul_count_idg + unit_id;
      break;

    /* Tillotson EoS */
    case eos_type_Til:
      if (unit_id < eos_count_Til) return eos_cumul_count_Til + unit_id;
      break;

    /* Custom user-provided Tillotson EoS */
    case eos_type_Til_custom:
      if (unit_id < eos_count_Til_custom)
        return eos_cumul_count_Til_custom + unit_id;
      break;

    /* Hubbard & MacFarlane (1980) EoS */
    case eos_type_HM80:
      if (unit_id < eos_count_HM80) return eos_cumul_count_HM80 + unit_id;
      break;

    /* SESAME EoS */
    case eos_type_SESAME:
      if (unit_id < eos_count_SESAME) return eos_cumul_count_SESAME + unit_id;
      break;

    /* ANEOS -- using SESAME-style tables */
    case eos_type_ANEOS:
      if (unit_id < eos_count_ANEOS) return eos_cumul_count_ANEOS + unit_id;
      break;

    /*! Linear EoS -- user-provided parameters */
    case eos_type_linear:
      if (unit_id < eos_count_linear) return eos_cumul_count_linear + unit_id;
      break;

    /*! Generic user-provided custom tables */
    case eos_type_custom:
      if (unit_id < eos_count_custom) return eos_cumul_count_custom + unit_id;
      break;

    default:
      break;
  }

  error("Unknown material ID %d", mat_id);
  return -1;
}

#endif /* SWIFT_PLANETARY_EOS_UTILITIES_H */
