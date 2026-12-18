/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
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
#ifndef SWIFT_RADIATION_PACKET_INTERNAL_GEAR_H
#define SWIFT_RADIATION_PACKET_INTERNAL_GEAR_H

/**
 * @file src/feedback/GEAR/radiation_packet_internal.h
 * @brief What the source files of the packet transport share and nothing else
 * includes: the state of the light speed and of the reach margin, the arrival
 * counters and their empty versions.
 */

#include "radiation_packet.h"

/*! What a placement places. A new share of a receiver with a known step, on a
    lattice that is final, counts in the far share
    (#radiation_packet_far_share_report). A new share of a receiver without a
    known step is placed again when its step is set: it counts apart. Light that
    waited and is placed again after a change of the lattice does not count. */
enum radiation_packet_placing {
  radiation_packet_placing_again,
  radiation_packet_placing_known_step,
  radiation_packet_placing_unknown_step
};

/*! Rounding scale of the reach margin per unit of 1 / h, set at every rebuild
 * by radiation_packet_set_frame_width(). 0 only before the first refresh. */
extern float radiation_packet_guard_scale;

/*! The speed limit of the light of a share, set once at start-up by
   radiation_packet_set_light_speed(). */
extern double radiation_packet_limit_speed;

/*! Counters of the arrival containers, per step and since the start of this
    run segment. */
enum radiation_packet_diagnostic {
  radiation_packet_diagnostic_placed_new,
  radiation_packet_diagnostic_placed_again,
  radiation_packet_diagnostic_overflow_inside_new,
  radiation_packet_diagnostic_overflow_inside_again,
  radiation_packet_diagnostic_overflow_after_end_new,
  radiation_packet_diagnostic_overflow_after_end_again,
  radiation_packet_diagnostic_overflow_before_end_new,
  radiation_packet_diagnostic_overflow_before_end_again,
  radiation_packet_diagnostic_past_end_taken,
  radiation_packet_diagnostic_past_end_due,
  radiation_packet_diagnostic_overflow_released,
  radiation_packet_diagnostic_scale_at_limit,
  radiation_packet_diagnostic_overflow_waiting,
  radiation_packet_diagnostic_far_waiting,
  radiation_packet_diagnostic_near_waiting,
  radiation_packet_diagnostic_emitted,
  radiation_packet_diagnostic_count
};

#ifdef SWIFT_DEBUG_CHECKS_ISRF
void radiation_packet_count_coarsening(void);
void radiation_packet_count_overflow(void);
void radiation_packet_count_clamp(void);
void radiation_packet_placed_add_piece(
    const float piece_energy[ISRF_OPERATOR_COUNT], const int j, double *placed,
    double *placed_far);
void radiation_packet_placed_add_share(
    const enum radiation_packet_placing placing, const double placed,
    const double placed_far);
void radiation_packet_diagnostic(const enum radiation_packet_diagnostic k,
                                 const double energy);
void radiation_packet_diagnostic_released(const double energy, const double now,
                                          const double end,
                                          const integertime_t old_width);
#else
INLINE static void radiation_packet_count_coarsening(void) {}

INLINE static void radiation_packet_count_overflow(void) {}

INLINE static void radiation_packet_count_clamp(void) {}

INLINE static void radiation_packet_placed_add_piece(
    const float piece_energy[ISRF_OPERATOR_COUNT], const int j, double *placed,
    double *placed_far) {}

INLINE static void radiation_packet_placed_add_share(
    const enum radiation_packet_placing placing, const double placed,
    const double placed_far) {}

INLINE static void radiation_packet_diagnostic(
    const enum radiation_packet_diagnostic k, const double energy) {}

INLINE static void radiation_packet_diagnostic_released(
    const double energy, const double now, const double end,
    const integertime_t old_width) {}
#endif

#endif /* SWIFT_RADIATION_PACKET_INTERNAL_GEAR_H */
