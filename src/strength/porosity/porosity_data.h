/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2025 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
 *               2025 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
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
#ifndef SWIFT_POROSITY_DATA_H
#define SWIFT_POROSITY_DATA_H

/**
 * @file strength/porosity/porosity_data.h
 * @brief The porosity state of a particle.
 */

/**
 * @brief The porosity state of a particle.
 */
struct strength_porosity {

  /*! Distension, the ratio of matrix to bulk density (1 if non-porous) */
  float alpha;

#ifdef STRENGTH_POROSITY_EPSILON_ALPHA
  /*! Volumetric strain due to mechanical compression */
  float vol_strain;

  /*! Minimum volumetric strain reached */
  float vol_strain_min;
#endif
};

#endif /* SWIFT_POROSITY_DATA_H */
