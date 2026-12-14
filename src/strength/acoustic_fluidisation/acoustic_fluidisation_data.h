/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
 *               2026 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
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
#ifndef SWIFT_ACOUSTIC_FLUIDISATION_DATA_H
#define SWIFT_ACOUSTIC_FLUIDISATION_DATA_H

/**
 * @file strength/acoustic_fluidisation/acoustic_fluidisation_data.h
 * @brief The acoustic fluidisation state of a particle.
 */

/**
 * @brief The acoustic fluidisation state of a particle.
 */
struct strength_acoustic_fluidisation {

  /*! Specific acoustic energy */
  float E;
};

/**
 * @brief The rates of change of the acoustic fluidisation state of a particle.
 */
struct strength_acoustic_fluidisation_rates {

  /*! Time derivative of the specific acoustic energy */
  float E_dt;

  /*! Rate of dissipation of acoustic energy, for the time-step */
  float dissipation_rate;
};

#endif /* SWIFT_ACOUSTIC_FLUIDISATION_DATA_H */
