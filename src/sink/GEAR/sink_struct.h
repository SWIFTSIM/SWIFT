/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2022 Yves Revaz (yves.revaz@epfl.ch)
 *               2024 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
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
#ifndef SWIFT_SINK_STRUCT_DEFAULT_H
#define SWIFT_SINK_STRUCT_DEFAULT_H

/**
 * @brief Sink-related fields carried by each *gas* particle.
 */
struct sink_part_data {

  /*! ID of the sink that will swallow this #part. */
  long long swallow_id;

  /*! Gravitational potential of the particle */
  char can_form_sink;

  /*! Does the future sink overalp an existing one ? */
  char is_overlapping_sink;

  /*! Number of neigbouring particles */
  int N_neighbours;

  /*! Total mass of the neighbouring particles */
  float M_tot;

  /*! Potential of the particle copied from the #gpart */
  float potential;

  /*! Maximal potential among the neighbours */
  float max_potential;

  /*! Minimal potential among the neighbours (used to check whether this
   * particle sits at a local potential minimum) */
  float min_neighbour_potential;

  /*! Kinetic energy of the neighbours within r_acc */
  float E_kin_neighbours;

  /*! Internal energy of the neighbours within r_acc */
  float E_int_neighbours;

  /*! Gravitational potential energy of the neighbours within r_acc */
  float E_pot_neighbours;

  /*! Rotational energy of the neighbours per Cartesian component (x,y,z) */
  float E_rot_neighbours[3];

  /*! Total mechanical energy bound to the particle (E_kin + E_int + E_pot).
   * Negative means gravitationally bound. */
  float E_mec_bound;

#ifdef SWIFT_DEBUG_CHECKS_HYDRO_SINKS_FORMATION_COUNT_CHECKS

  /* Integer number of gas neighbours in the formation loop (optimised) */
  int N_check_formation;

  /* Integer number of gas neighbours in the formation loop (brute-force) */
  int N_check_formation_exact;

#endif
};

/**
 * @brief Sink-related fields carried by each *sink* particle.
 */
struct sink_sink_data {

  /*! ID of the sink that will swallow this #sink. */
  long long swallow_id;

  /*! Mass of the sink that will swallow this #sink. */
  float swallow_mass;
};

/**
 * @brief Data of a gas particle that the fixed-aperture formation loop of
 * another rank reads. They change in the kick, after the xv message.
 */
struct sink_formation_gas_data {

  /*! Velocity of the particle */
  float v[3];

  /*! Physical internal energy of the particle */
  float u;

  /*! Potential of the particle */
  float potential;
};

/**
 * @brief Return the ID of the sink that should swallow this #part.
 *
 * @param s_data The #part's #sink_part_data structure.
 */
__attribute__((always_inline)) INLINE static long long sink_get_part_swallow_id(
    struct sink_part_data *s_data) {

  return s_data->swallow_id;
}

/**
 * @brief Update a given #part's sink data field to mark the particle has
 * not yet been swallowed.
 *
 * @param s_data The #part's #sink_part_data structure.
 */
__attribute__((always_inline)) INLINE static void
sink_mark_part_as_not_swallowed(struct sink_part_data *s_data) {

  s_data->swallow_id = -1;
}

/**
 * @brief Update a given #part's sink data field to mark the particle has
 * having been been swallowed.
 *
 * @param p_data The #part's #sink_part_data structure.
 */
__attribute__((always_inline)) INLINE static void sink_mark_part_as_swallowed(
    struct sink_part_data *s_data) {

  s_data->swallow_id = -2;
}

/**
 * @brief Update a given #sink's sink data field to mark the particle has
 * not yet been swallowed.
 *
 * @param s_data The #sink's #sink_sink_data structure.
 */
__attribute__((always_inline)) INLINE static void
sink_mark_sink_as_not_swallowed(struct sink_sink_data *s_data) {

  s_data->swallow_id = -1;
  s_data->swallow_mass = 0.f;
}

/**
 * @brief Update a given #sink's sink data field to mark the particle has
 * having been been swallowed.
 *
 * @param s_data The #sink's #bsink_sink_data structure.
 */
__attribute__((always_inline)) INLINE static void sink_mark_sink_as_merged(
    struct sink_sink_data *s_data) {

  s_data->swallow_id = -2;
  s_data->swallow_mass = -1.f;
}

/**
 * @brief Return the ID of the sink that should swallow this #sink.
 *
 * @param s_data The #sink's #sink_sink_data structure.
 */
__attribute__((always_inline)) INLINE static long long sink_get_sink_swallow_id(
    struct sink_sink_data *s_data) {

  return s_data->swallow_id;
}

#endif /* SWIFT_SINK_STRUCT_DEFAULT_H */
