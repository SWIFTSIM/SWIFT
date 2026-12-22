/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2018 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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
#ifndef SWIFT_FEEDBACK_STRUCT_GEAR_H
#define SWIFT_FEEDBACK_STRUCT_GEAR_H

/* Config parameters. */
#include <config.h>

/* Local includes */
#include "../GEAR/feedback_tracers_struct.h"
#include "chemistry_struct.h"
#include "timeline.h"

/*! Maximum number of HEALPix pixels (12*nside_max^2) of a star's HII budget,
    set by ./configure --with-number-of-hii-angular-pixels. */
#ifndef HII_MAX_ANGULAR_PIXELS
#error "HII_MAX_ANGULAR_PIXELS should be defined by configure (config.h)"
#endif

/**
 * @brief The ISRF moments: PE (6-11.2 eV) and Lyman-Werner (11.2-13.6 eV)
 * specific energy, and the Lyman-Werner photon-number moment.
 *
 * Indexes #feedback_part_data.isrf_moment and
 * #feedback_spart_data.radiation.L_band.
 *
 * #ISRF_MOMENT_LW_PHOTON uses the operator of #ISRF_MOMENT_LW.
 */
enum radiation_isrf_moment {
  ISRF_MOMENT_PE = 0,
  ISRF_MOMENT_LW,
  ISRF_MOMENT_LW_PHOTON,
  ISRF_MOMENT_COUNT
};

/**
 * @brief The band operators (dust opacity) a moment is evaluated against.
 * Indexes #feedback_part_data.isrf_operator.
 */
enum radiation_isrf_operator {
  ISRF_OPERATOR_PE = 0,
  ISRF_OPERATOR_LW,
  ISRF_OPERATOR_COUNT
};

/**
 * @brief Operator used by each #radiation_isrf_moment.
 *
 * Unsized, so that a missing initialiser fails the _Static_assert below.
 */
/*! Equal solid-angle cones (HEALPix nside 1) a star splits its packet
    emission into. */
#define RADIATION_PACKET_EMISSION_CONES 12

static const enum radiation_isrf_operator radiation_isrf_moment_to_operator[] =
    {ISRF_OPERATOR_PE, ISRF_OPERATOR_LW, ISRF_OPERATOR_LW};

_Static_assert(sizeof(radiation_isrf_moment_to_operator) /
                       sizeof(radiation_isrf_moment_to_operator[0]) ==
                   ISRF_MOMENT_COUNT,
               "radiation_isrf_moment_to_operator needs one entry per "
               "ISRF_MOMENT_COUNT.");

/**
 * @brief Owning moment of each #radiation_isrf_operator, the reverse of
 * #radiation_isrf_moment_to_operator.
 *
 * Writers of an #feedback_isrf_operator_data field loop over operators and
 * use this map, so a shared operator is written once. Each entry MUST be the
 * lowest-index moment mapping to that operator, see
 * #feedback_check_isrf_operator_owner_map(). Unsized, like the forward map.
 */
static const enum radiation_isrf_moment radiation_isrf_operator_owner[] = {
    ISRF_MOMENT_PE, ISRF_MOMENT_LW};

_Static_assert(sizeof(radiation_isrf_operator_owner) /
                       sizeof(radiation_isrf_operator_owner[0]) ==
                   ISRF_OPERATOR_COUNT,
               "radiation_isrf_operator_owner needs one entry per "
               "ISRF_OPERATOR_COUNT.");

/**
 * @brief Per-moment ISRF state of a hydro particle.
 */
struct feedback_isrf_moment_data {

  /*! Local specific radiation field of the band (physical, per unit mass).
      Double, as the field it is set from. */
  double u;
};

/**
 * @brief Per-operator ISRF band coefficients of a hydro particle.
 */
struct feedback_isrf_operator_data {

  /*! Local linear dust absorption rate of the band, cached once per step. Not
      the injection-side kappa of #radiation_get_part_ISRF_extinction_factors.
   */
  float kappa;
};

/*! What the cooling reads as the LW energy that dissociates H2, for the
    kernel-mean field (#radiation_packet_constants.cooling_reads_own_field 0).
    Set by GEARFeedback:ISRF_cooling_field. */
enum radiation_dissociating_input {

  /*! Kernel mean of the dissociating energy of the neighbours. */
  radiation_dissociating_input_kernel_mean = 0,

  /*! Kernel mean of the LW energy times the H2 transmission of the particle's
      own light. */
  radiation_dissociating_input_own_transmission,

  /*! Kernel mean of the LW energy times the clipped log mean of the H2
      transmission of the lit neighbours
      (#RADIATION_PACKET_LN_TRANSMISSION_CLIP). */
  radiation_dissociating_input_log_mean_transmission
};

/*! Values of GEARFeedback:ISRF_cooling_field: the first sets
    #radiation_packet_constants.cooling_reads_own_field, the others are those
    of #radiation_dissociating_input. */
#define radiation_cooling_field_name_own_field "own_field"
#define radiation_dissociating_input_name_kernel_mean "kernel_mean"
#define radiation_dissociating_input_name_own_transmission "own_transmission"
#define radiation_dissociating_input_name_log_mean_transmission \
  "log_mean_transmission"

/**
 * @brief Name of a #radiation_dissociating_input, as in the parameter file.
 *
 * @param input The #radiation_dissociating_input.
 * @return The name. A value outside the enum gives the name of the kernel
 * mean, the default.
 */
__attribute__((always_inline)) static inline const char *
radiation_dissociating_input_name(const int input) {
  switch (input) {
    case radiation_dissociating_input_own_transmission:
      return radiation_dissociating_input_name_own_transmission;
    case radiation_dissociating_input_log_mean_transmission:
      return radiation_dissociating_input_name_log_mean_transmission;
    default:
      return radiation_dissociating_input_name_kernel_mean;
  }
}

/*! Number of test beams of the packet transport, see
    #radiation_packet_inject_test_beams. */
#define RADIATION_PACKET_TEST_BEAMS 2

/*! Numbers of a test beam: the lower and the upper corner of the box (3 + 3),
    the direction (3) and the energy per particle in the PE and LW band (2). */
#define RADIATION_PACKET_TEST_BEAM_FIELDS 11
#define RADIATION_PACKET_TEST_BEAM_LOWER 0
#define RADIATION_PACKET_TEST_BEAM_UPPER 3
#define RADIATION_PACKET_TEST_BEAM_DIRECTION 6
#define RADIATION_PACKET_TEST_BEAM_ENERGY_PE 9
#define RADIATION_PACKET_TEST_BEAM_ENERGY_LW 10

/**
 * @brief Constants of the packet transport, the same for every particle and
 * set once at start-up. A member of #feedback_props, passed to the pair-loop
 * functions of the transport.
 */
struct radiation_packet_constants {

  /*! Row-major rotation matrix from the box to the frame of the reception
      slots. */
  float octant_frame[9];

  /*! Power `p` of the transmission cone `W max(0, mu)^p`. */
  float cone_power;

  /*! Is the speed of the light of a share limited? */
  int light_speed_limited;

  /*! Do the stars give their LW light their own H2 dissociation factor? Set
      when GEARFeedback:ISRF_LW_population_dissociation is on and a yields
      table carries L_LW_dissociating. */
  int LW_population_track;

  /*! Upper bound of the dissociation factor of every star, over both stellar
      models: the bound of the dissociating over the LW energy of any light.
      Exactly 1 without #LW_population_track. */
  float LW_dissociating_factor_max;

  /*! Does the cooling read the particle's own field, not its kernel mean?
      Set by GEARFeedback:ISRF_cooling_field: own_field. */
  int cooling_reads_own_field;

  /*! The H2-dissociating energy that the cooling reads, as an
      #radiation_dissociating_input. Set by GEARFeedback:ISRF_cooling_field.
   */
  int cooling_dissociating_input;

  /*! Does the gradient loop sum the density gradient of the gas, for the
      Sobolev length rho / |grad rho| of the H2 self-shielding? Set by the
      sobolev length of GeajayCooling:h2_self_shielding. */
  int density_gradient;

  /*! Floor of the Sobolev length in units of h: the particle spacing h / eta,
      with eta the resolution_eta of the hydro scheme. */
  float sobolev_floor_over_h;
};

/*! Reception slots of the packet of a gas particle: one per cell of an
    equal-solid-angle partition of the directions, fixed in the frame
    #radiation_packet_constants.octant_frame (#radiation_packet_slot). Set by
    `--with-isrf-packet-slots`: 12 (the default), 8 (the octants of the
    frame), 16 (octants halved by the plane `|x| = |y|`), 24 (the faces of a
    tetrakis hexahedron) or 48 (the faces of a disdyakis dodecahedron). Each
    slot costs `sizeof(struct
    feedback_isrf_packet_slot_data)` bytes in every gas particle. */
#ifndef RADIATION_PACKET_SLOTS
#define RADIATION_PACKET_SLOTS 12
#endif

/*! Near arrival bins per slot, one step wide each, on the receiver's own step
    lattice. Set with `CFLAGS="-DRADIATION_PACKET_BINS=<n>"` at configure time,
    from 1 to 31. The default is
    8.

    Memory: every slot costs 20 B per bin (two bands, two floats per bin and
    band, and one stamp float), so `20 * RADIATION_PACKET_SLOTS` B per bin in
    every gas particle: 240 B at 12 slots, 960 B at 48. The slot is rounded up
    to a multiple of 8 B, so an odd count costs up to 4 B more per slot.

    Horizon: light that crosses a distance `r` towards a receiver of step
    `dt_r` and smoothing length `h_r` arrives `r / (v dt_r) + s` receiver steps
    after the departure of the sender, `s` the step ratio of the sender to the
    receiver (1 for equal steps), `v` the limit speed. The bins hold it if
    that is at most `RADIATION_PACKET_BINS`. With `q = v dt_r / h_r` and `r_h`
    the sender smoothing length over `h_r`, the bulk of the light (mean hop
    `0.97 h`) needs `ceil(0.97 r_h / q) + s` bins and the kernel edge
    `ceil(kernel_gamma r_h / q) + s`. Light beyond the bins waits in the far
    cells and leaves late (see #RADIATION_PACKET_FAR_CELLS); the start-up
    report and the far-share counter of the packet transport state the demand
    and the loss of a run. Slow light of 0.43 h per base step on the half step
    (q = 0.215) from a sender twice as coarse (s = 2) needs 7 bins for the bulk
    and 12 for the kernel edge: 8 hold the bulk. */
#ifndef RADIATION_PACKET_BINS
#define RADIATION_PACKET_BINS 8
#endif

/*! Far arrival cells per slot, for light that arrives beyond the near bins.
    Their width is a power of two times the step. */
#ifndef RADIATION_PACKET_FAR_CELLS
#define RADIATION_PACKET_FAR_CELLS 2
#endif

/*! Width of the far arrival cells of a particle with a known step, as a power
    of two times the step, as long as the waiting light fits. Light beyond the
    last cell widens them to the smallest power that fits. Negligible light does
   not widen them and does not move the time of other light that waits in the
   last cell. */
#ifndef RADIATION_PACKET_FAR_SCALE
#define RADIATION_PACKET_FAR_SCALE 3
#endif

#if RADIATION_PACKET_SLOTS != 8 && RADIATION_PACKET_SLOTS != 12 &&  \
    RADIATION_PACKET_SLOTS != 16 && RADIATION_PACKET_SLOTS != 24 && \
    RADIATION_PACKET_SLOTS != 48
#error "RADIATION_PACKET_SLOTS must be 8, 12, 16, 24 or 48."
#endif

/*! The type of the mask of occupied slots: 16 bits up to 16 slots, 64 bits
   above. The work type is the one its set-bit walk uses. */
#if RADIATION_PACKET_SLOTS <= 16
typedef uint16_t radiation_packet_mask_t;
typedef uint32_t radiation_packet_work_mask_t;
#else
typedef uint64_t radiation_packet_mask_t;
typedef uint64_t radiation_packet_work_mask_t;
#endif

_Static_assert(RADIATION_PACKET_SLOTS <= 8 * sizeof(radiation_packet_mask_t),
               "The mask of occupied slots must hold one bit per slot.");

#if RADIATION_PACKET_BINS < 1 || RADIATION_PACKET_BINS > 31
#error "RADIATION_PACKET_BINS must be from 1 to 31."
#endif

#if RADIATION_PACKET_FAR_CELLS < 1 || RADIATION_PACKET_FAR_CELLS > 15
#error "RADIATION_PACKET_FAR_CELLS must be from 1 to 15."
#endif

#if RADIATION_PACKET_FAR_SCALE > 15
#error "RADIATION_PACKET_FAR_SCALE must not exceed 15."
#endif

#if RADIATION_PACKET_FAR_SCALE < 0
#error "RADIATION_PACKET_FAR_SCALE must not be negative."
#endif

/*! Text of the snapshot descriptions: what a reception slot is. */
#if RADIATION_PACKET_SLOTS == 8
#define RADIATION_PACKET_SLOT_TEXT                                         \
  "8 reception slots at its last merge, away from its origin: slot 0 "     \
  "first, then x, y, z. Slot k is the octant of the fixed frame with bit " \
  "0 set for positive first frame coordinate, bit 1 for the second, bit "  \
  "2 for the third."
#elif RADIATION_PACKET_SLOTS == 12
#define RADIATION_PACKET_SLOT_TEXT                                          \
  "12 reception slots at its last merge, away from its origin: slot 0 "     \
  "first, then x, y, z. Slot k = 4 m + 2 a + b is the face of a rhombic "   \
  "dodecahedron in the fixed frame: m is the frame axis with the smallest " \
  "absolute coordinate (the lowest axis on a tie), a and b are 1 for a "    \
  "coordinate that is zero or positive on the two other axes, in axis "     \
  "order."
#elif RADIATION_PACKET_SLOTS == 16
#define RADIATION_PACKET_SLOT_TEXT                                          \
  "16 reception slots at its last merge, away from its origin: slot 0 "     \
  "first, then x, y, z. Slot k = o + 8 h: o is the octant of the fixed "    \
  "frame (bit 0 set for positive first frame coordinate, bit 1 for the "    \
  "second, bit 2 for the third) and h is 1 when the absolute second frame " \
  "coordinate exceeds the absolute first."
#elif RADIATION_PACKET_SLOTS == 24
#define RADIATION_PACKET_SLOT_TEXT                                        \
  "24 reception slots at its last merge, away from its origin: slot 0 "   \
  "first, then x, y, z. Slot k = 4 (2 m + s) + 2 t + b is the face of a " \
  "tetrakis hexahedron in the fixed frame. m is the axis of the largest " \
  "absolute coordinate (lowest axis on a tie), s is 1 if that "           \
  "coordinate is zero or positive, t is 1 if the first of the other two " \
  "axes has the larger or equal absolute coordinate, and b is 1 if the "  \
  "larger of those two is zero or positive."
#else
#define RADIATION_PACKET_SLOT_TEXT                                         \
  "48 reception slots at its last merge, away from its origin: slot 0 "    \
  "first, then x, y, z. Slot k = 8 (2 m + s) + 4 t + 2 b + c is the face " \
  "of a disdyakis dodecahedron in the fixed frame. m is the axis of the "  \
  "largest absolute coordinate (lowest axis on a tie), s is 1 if that "    \
  "coordinate is not negative, t is 1 if the first of the other two axes " \
  "has the larger or equal absolute coordinate, and b and c are 1 if the " \
  "larger and the smaller of those two are not negative."
#endif

/**
 * @brief One band of the own field and, with SWIFT_DEBUG_CHECKS_ISRF, the
 * budget of a gas particle.
 *
 * Photon numbers are stored as `N E_lo`, the number times the lower edge photon
 * energy of the band: a raw count overflows a float. The mean photon energy is
 * then `E_lo energy / photons`. Budget terms are double.
 */
struct feedback_isrf_packet_band_data {

  /*! Own field: specific energy read off the held packet, summed over the
      slots, or its running mean over
      #feedback_props.ISRF_packet_read_mean_time. */
  float field_energy;

  /*! Own field of the photon number, as `N E_lo` per unit mass. */
  float field_photons;

  /*! Kernel mean of #field_energy over the neighbours and the particle,
      accumulated in the force loop and normalised at its end. */
  float ngb_mean_field_energy;

  /*! Kernel mean of #field_photons, as #ngb_mean_field_energy. */
  float ngb_mean_field_photons;

#ifdef SWIFT_DEBUG_CHECKS_ISRF
  /*! Energy absorbed by dust in this particle, cumulative. */
  double absorbed_energy;

  /*! Photon number absorbed by dust in this particle, as `N E_lo`. */
  double absorbed_photons;

  /*! Energy of packets with no downstream neighbour, cumulative. */
  double escaped_energy;

  /*! Photon number escaped, as `N E_lo`. */
  double escaped_photons;

  /*! Energy removed from this band by the expansion in the shares booked into
      this particle, cumulative: redshift and band-edge loss, minus the gain
      from the other band. Zero in a static box. */
  double redshifted_energy;

  /*! Photon number removed by the expansion, as `N E_lo`, net of the gain
      from the other band. */
  double redshifted_photons;
#endif
};

/**
 * @brief One band of one reception slot: the transported light.
 */
struct feedback_isrf_packet_slot_band_data {

  /*! Energy held, sent downstream at this particle's next active step. */
  float energy;

  /*! Photon number held, as `N E_lo`. */
  float photons;

  /*! Energy received and not yet released, per near arrival bin (see
      #RADIATION_PACKET_BINS). Without a speed limit everything is in bin 0. */
  float bin_energy[RADIATION_PACKET_BINS];

  /*! Photon number in the near arrival bins, as `N E_lo`. */
  float bin_photons[RADIATION_PACKET_BINS];

  /*! The speed of the light is limited
      (#radiation_packet_constants.light_speed_limited)
      or not, for the whole run, so the two sets of fields below share their
      bytes. */
  union {
    struct {
      /*! Energy in the far arrival cells (see #RADIATION_PACKET_FAR_CELLS),
          with a speed limit. */
      float far_energy[RADIATION_PACKET_FAR_CELLS];

      /*! Photon number in the far arrival cells, as `N E_lo`. */
      float far_photons[RADIATION_PACKET_FAR_CELLS];
    };
    struct {
      /*! Energy received from coarser senders, released over their step,
          without a speed limit. */
      float reservoir_energy;

      /*! Photon number in the reservoir, as `N E_lo`. */
      float reservoir_photons;
    };
  };
};

/*! One of the two time stamps of a far arrival cell: either a time or, when
    the cell holds a shape, bits of the packed shape of its light. The rule
    for a shaped cell is in #far_first_below.
 */
union feedback_isrf_packet_far_stamp {

  /*! Distance below the end of the cell, rounded so that the time is later. */
  float time_below_end;

  /*! The bits of the packed shape. */
  uint32_t shape_bits;
};

/**
 * @brief One reception slot of a gas particle: the light that arrived from one
 * cell of the fixed frame, with one direction and origin for all bands.
 */
struct feedback_isrf_packet_slot_data {

  /*! Per-band contents, indexed by #radiation_isrf_operator. */
  struct feedback_isrf_packet_slot_band_data band[ISRF_OPERATOR_COUNT];

  /*! Unit direction of propagation, away from the origin. */
  float direction[3];

  /*! Comoving distance from the origin to this particle. */
  float origin_distance;

  /*! Sum over the arrived shares of their origin weight (LW energy, PE as a
      fallback) times the comoving offset from this particle to their origin. */
  double arrived_origin_offset[3];

  /*! Sum of the transmission weights over the downstream neighbours, from
      the gradient loop. */
  float weight_sum;

  /*! Weighted mean comoving advance along #direction per hop, from the
      gradient loop. */
  float forward_advance;

  /*! Fraction of the held LW light that the H2 lines let through. Set at the
      merge: 1 if the merge leaves no LW light, 0 before the first merge. */
  float H2_transmission;

  /*! H2 column in cm^-2 that the held light has crossed since its source or
      its last velocity reset. Set at the merge, 0 if it leaves no LW light. */
  float H2_column;

  /*! Velocity shift of the held light relative to the gas that holds its
      column, signed, in internal units. Set at the merge. */
  float H2_velocity_shift;

  /*! Sum over the waiting LW light of its dissociating energy over the
      shielding factor of its column, in the fit of this particle. The merge
      inverts the ratio of #H2_waiting_dissociating_energy to it for the
      column. The largest float marks a saturated sum. */
  float H2_waiting_energy_over_factor;

  /*! Dissociating energy of the waiting LW light: the sum of its energy times
      the transmission of the H2 lines. It is released and dropped with the
      waiting LW energy. A double: a negligible share is below the smallest
     normal float, which flush-to-zero turns into 0. */
  double H2_waiting_dissociating_energy;

  /*! Sum over the waiting LW light of its dissociating energy times its
      velocity shift. A double for the same reason. */
  double H2_waiting_velocity_sum;

  /*! The speed of the light is limited
      (#radiation_packet_constants.light_speed_limited)
      or not, for the whole run, so the two sets of fields below share their
      bytes. */
  union {
    struct {
      /*! Same sum as #arrived_origin_offset, over the reservoir, without a
         speed limit. */
      double reservoir_origin_offset[3];

      /*! Integer time by which the reservoir is fully released, without a
          speed limit. */
      integertime_t reservoir_end_ti;
    };
    struct {
      /*! Latest arrival time of the light of each near arrival bin, as the
          distance below the end of the bin. Rounded so that the time is
          later, never earlier. A negligible piece of a particle with a known
         step takes the time of the bulk (#radiation_packet_join_below_end).
          Valid for a bin that holds energy. */
      float bin_stamp_below_end[RADIATION_PACKET_BINS];

      /*! Distance from the end of each far cell down to the first arrival
          time of its light, when the cell holds the light of one share, which
          arrives evenly between this time and the one of #far_last_below. A
          negative value marks a cell that holds the light of several shares,
          or a shape. Rounded so that the time is later. A cell holds a shape,
          the light over its sub-steps as bits in this and #far_last_below
          (sign bit set, top four exponent bits zero), only when the step of
          the particle is known, the light does not arrive past the end of
          the cell or is negligible, and the cell is empty or already shaped
          (see radiation_packet_arrival.c). */
      union feedback_isrf_packet_far_stamp
          far_first_below[RADIATION_PACKET_FAR_CELLS];

      /*! Distance from the end of each far cell down to the latest arrival
          time of its light, rounded so that the time is later. Negative for
          light that arrives beyond the end of the last cell, which then leaves
          as one pulse. Bits of the shape for a shaped cell. Valid for a cell
          that holds energy. */
      union feedback_isrf_packet_far_stamp
          far_last_below[RADIATION_PACKET_FAR_CELLS];
    };
  };
};

/**
 * @brief Radiation packet of a gas particle: the reception slots, the own field
 * and the budget.
 */
struct feedback_isrf_packet_data {

  /*! Per-band field and budget, indexed by #radiation_isrf_operator. */
  struct feedback_isrf_packet_band_data band[ISRF_OPERATOR_COUNT];

  /*! Reception slots, indexed by #radiation_packet_slot. */
  struct feedback_isrf_packet_slot_data slot[RADIATION_PACKET_SLOTS];

  /*! Sum of the kernel weights of the field mean. Scratch. */
  float ngb_field_weight_sum;

  /*! Own field of the LW dissociating energy, as the LW #field_energy with
      the transmission of the H2 lines. Zero without the transported H2
      column. */
  float field_dissociating_energy;

  /*! Kernel mean of #field_dissociating_energy. A double: the sum of
      weights times negligible fields falls below the smallest normal float,
     which flush-to-zero turns into 0. */
  double ngb_mean_field_dissociating_energy;

  /*! The width of the far arrival cells is the length of the step times two
      to this power (#radiation_packet_far_end): at least
      #RADIATION_PACKET_FAR_SCALE once the step is known, fitted to the
      waiting light before. Placed
      before the 8-byte members, where it fills padding. */
  unsigned char far_scale;

  /*! Set at the first merge with a step of non-zero length. Until then the
      test beams (#radiation_packet_inject_test_beams) are injected at every
      merge. Fills padding. */
  unsigned char has_merged_step;

  /*! Bit `s` is set when the held packet of slot `s` has energy in any band
      (#radiation_packet_slot_is_empty is false). Kept by every writer of the
      held energy, see #radiation_packet_refresh_occupied. Fills padding up to
      16 slots, 64 bits above (#radiation_packet_mask_t). */
  radiation_packet_mask_t occupied_slots;

  /*! End of the current step of the particle, set at its merge, or at the
      drift of its first step if it is inactive then
      (#radiation_packet_set_first_step). A finer receiver releases its shares
      by then. */
  integertime_t step_end_ti;

  /*! Length of this particle's current step, set like #step_end_ti. The merge
      time, from which the held packet departs, is #step_end_ti minus this. */
  integertime_t step_ti;

#ifdef SWIFT_DEBUG_CHECKS
  /*! Number of non-zero shares booked into this particle, reset by a test. */
  int shares_received;
#endif
};

#ifdef SWIFT_DEBUG_CHECKS_ISRF
/**
 * @brief Packet budget of the gas that a star or a sink formed from or
 * swallowed, or that left a non-periodic box, per band
 * (#radiation_isrf_operator).
 *
 * The light in flight is booked as escaped, the gas's own budgets as inherited.
 */
struct feedback_isrf_packet_removed_data {

  /*! Energy in flight in the gas when it was removed, lost with it. */
  double removed_energy[ISRF_OPERATOR_COUNT];

  /*! Photon number in flight when the gas was removed, as `N E_lo`. */
  double removed_photons[ISRF_OPERATOR_COUNT];

  /*! Absorbed, escaped and redshifted energy of the gas's own budget, carried
      over. */
  double inherited_energy[ISRF_OPERATOR_COUNT];

  /*! Absorbed, escaped and redshifted photon number of the gas, as `N E_lo`. */
  double inherited_photons[ISRF_OPERATOR_COUNT];
};

/**
 * @brief Packet budgets of stars, per band (#radiation_isrf_operator): the
 * fields of the star's own budget, summed.
 */
struct feedback_isrf_packet_star_budget_data {

  /*! Energy emitted by the stars. */
  double emitted_energy[ISRF_OPERATOR_COUNT];

  /*! Photon number emitted by the stars, as `N E_lo`. */
  double emitted_photons[ISRF_OPERATOR_COUNT];

  /*! Emitted energy that escaped the stars' empty emission cones. */
  double escaped_energy[ISRF_OPERATOR_COUNT];

  /*! Emitted photon number that escaped the empty cones, as `N E_lo`. */
  double escaped_photons[ISRF_OPERATOR_COUNT];

  /*! Budgets of the gas particles the stars were converted from. */
  struct feedback_isrf_packet_removed_data removed;
};

/**
 * @brief Box budget of the particles that took packet light out of the
 * simulation, other than the gas that left a non-periodic box.
 */
struct feedback_isrf_packet_box_data {

  /*! Budgets of the stars that left a non-periodic box. */
  struct feedback_isrf_packet_star_budget_data stars_left_box;

  /*! Budgets of the sinks that left a non-periodic box. */
  struct feedback_isrf_packet_removed_data sinks_left_box;

  /*! Packet of the gas swallowed by black holes. */
  struct feedback_isrf_packet_removed_data gas_swallowed_by_black_holes;
};
#endif /* SWIFT_DEBUG_CHECKS_ISRF */

/**
 * @brief Feedback fields carried by each hydro particle.
 *
 * Lives in #part, not #xpart, so the HII tag follows MPI exchange and
 * restarts.
 */
struct feedback_part_data {

  /* Members are ordered from large to small alignment. The padding of struct
     part depends on whether the MPI HII floats are compiled in. */

#ifdef GEAR_SUBGRID_RADIATION_HII
  /*! Id of the star that ionized this particle. */
  long long star_id;

  /*! Simulation time until which this particle stays flagged as ionized. */
  double end_time;
#endif

#if defined(SWIFT_DEBUG_CHECKS) && defined(WITH_MPI) && \
    defined(GEAR_SUBGRID_RADIATION_HII)
  /*! Photons debited from the claiming star's budget for this claim. Read by
      the owner-side merge when this claim loses a collision, to count the
      forfeited budget. */
  double cost;
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF
  /*! Per-moment ISRF state, indexed by #radiation_isrf_moment. */
  struct feedback_isrf_moment_data isrf_moment[ISRF_MOMENT_COUNT];

  /*! Step (#engine.ti_current) at which #feedback_isrf_moment_data.u was
      last written. With ISRF_propagation off, a match with the current step
      means a further star sums into u, a mismatch means u is zeroed first.
      Set to -1 at first init. */
  integertime_t ISRF_last_touch_ti;

  /*! Integer time until which #is_illuminated_ISRF stays set, renewed on
      every injection touch with a margin of
      RADIATION_ISRF_TAG_LIFETIME_INTERVALS star steps. Set to -1 at first
      init. */
  integertime_t ISRF_illumination_end_ti;
#endif

#ifdef GEAR_COOLING
  /*! Neutral hydrogen mass fraction cached by every cooling call (grackle_0:
      1.0f). Read only for a foreign copy, which has no #xpart. Set to -1 at
      first init, so "not yet primed" is unambiguous. */
  float neutral_H_frac;
#endif

#if defined(WITH_MPI) && defined(GEAR_SUBGRID_RADIATION_HII)
  /*! HII eligibility temperature cached by the owner's cooling call, for a
      foreign copy with no #xpart. 0 before the first cooling call, which
      reads as cold: an unprimed copy of hot gas then reads as cold. */
  float T_eligibility;

  /*! Mean molecular weight cached by the same cooling call as
      #T_eligibility, so the two describe one internal energy. Set to -1 at
      first init. */
  float mu_eligibility;

  /*! Squared comoving distance to the star of the current claim, at claim
      time. The owner-side merge keeps the claim with the smallest
      (r2, star_id). */
  float r2;
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF
  /*! Per-operator ISRF band-physics coefficients, indexed by
      #radiation_isrf_operator; a moment reaches its own operator through
      #radiation_isrf_moment_to_operator. */
  struct feedback_isrf_operator_data isrf_operator[ISRF_OPERATOR_COUNT];

  /*! LW specific energy weighted by the H2 line transmission, the fraction of
      the dissociation rate that the lines let through. The kernel mean of the
      packet field, or the value that GEARFeedback:ISRF_cooling_field selects.
      Written with #isrf_moment,
      read for the H2 dissociation rate with the transported H2 column on. */
  double LW_dissociating_u;

  /*! H2 column per unit internal length of path, in cm^-2, of the gas of this
      particle, cached at every drift. */
  float H2_column_per_length;

  /*! Exponent of the H2 self-shielding fit at the gas density and temperature
      of this particle. The fit (this, #H2_line_width_km_s and
      #H2_velocity_limit) is frozen over the particle's step: it is set after
      the merge of an active drift, so every share summed into a slot between
      two merges uses the fit that the next merge inverts with. */
  float H2_shielding_exponent;

  /*! Thermal line width of H2 in km/s, part of the fit. 0 until the first fit
      and if the temperature was not positive. */
  float H2_line_width_km_s;

  /*! Relative velocity in internal units beyond which light no longer sees
      the H2 column it carries, part of the fit. */
  float H2_velocity_limit;

  /*! Comoving density snapshot of the previous step, read by the packet
      transport. Seeded to 1 at first init, never 0. */
  float rho_prev;

  /*! Physical time since the last packet merge, cached once per step at the
      drift. */
  float dt_prev;

  /*! Radiation packet of the packet transport. */
  struct feedback_isrf_packet_data isrf_packet;
#endif

#ifdef GEAR_SUBGRID_RADIATION_HII
  /*! Tag to mark the particle as ionized. */
  char is_ionized;

  /*! Set by a fresh HII claim and cleared at the next drift, so that only
      the time step computed right after the claim is bounded by the tag. */
  char HII_claimed_since_drift;
#endif

#if defined(WITH_MPI) && defined(GEAR_SUBGRID_RADIATION_HII)
  /*! Set when this rank claims a foreign copy of this particle, so the claim
      is reported to the owner. Cleared when the report is packed. */
  char claimed_this_pass;
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF
  /*! Is the particle illuminated by a star's injection pass, with the
      episode still live? Gates a first-touch-only timestep_sync_part call and
      is cleared once #ISRF_illumination_end_ti lapses, like #is_ionized. */
  char is_illuminated_ISRF;

  /*! Copy of #feedback_props.ISRF_propagation, set at drift and in the extra
      ghost, so the neighbour loops read it without the engine. */
  char ISRF_packet_transport;

  /*! Is the log-mean transmission input on
      (#radiation_dissociating_input_log_mean_transmission)? Set at drift like
      #ISRF_packet_transport. Gates the neighbour sums of
      #ngb_ln_transmission_sum. */
  char ISRF_log_mean_transmission_input;

  /*! Bits of the LW dissociation transport, set at the drift:
      #RADIATION_ISRF_H2_TRANSPORTED_COLUMN (the switch
      #feedback_props.ISRF_H2_transported_column) and
      #RADIATION_ISRF_LW_POPULATION
      (#radiation_packet_constants.LW_population_track).
      Any bit set turns on the dissociating energy bookkeeping. Read through
      #feedback_part_has_H2_transported_column and
      #feedback_part_tracks_LW_dissociating. */
  char ISRF_LW_dissociation_bits;

  /*! H2 column in cm^-2 of the own LW light, weighted by its dissociating
      energy, from the end of the gradient loop. 0 without dissociating light
      or without the transported H2 column. */
  float LW_line_H2_column;

  /*! Natural log of the H2 transmission of the own light of this step, own
      dissociating over own LW energy, formed from the double sums at the end
      of the gradient loop. #RADIATION_PACKET_LN_TRANSMISSION_FLOOR stands for
      a transmission of 0. Only with #ISRF_log_mean_transmission_input. */
  float LW_ln_transmission;

  /*! Sum, over the neighbours and the particle with a positive own LW field,
      of the kernel weight times the clipped difference of #LW_ln_transmission
      from that of this particle. Scratch of the force loop. */
  float ngb_ln_transmission_sum;

  /*! Sum of the kernel weights of that sum. Scratch of the force loop. */
  float ngb_ln_transmission_weight;

  /* With 10 chemistry elements, #LW_line_H2_column,
     #ISRF_log_mean_transmission_input and the fields after them keep
     sizeof(struct part) at 4256 B. Other builds can still reach 4096 B, a
     stride that costs CPU time. The start-up refuses it with the transported
     H2 column on (#feedback_props_init_isrf). */
#endif

#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV
  /*! Sum over the neighbours of the comoving density gradient, before the
      factor h^-(d+1). Scratch of the gradient loop, zeroed when the loop is
      closed. Only with #radiation_packet_constants.density_gradient. */
  float density_gradient_sum[3];

  /*! Comoving Sobolev length rho / |grad rho| of the last gradient loop,
      between the particle spacing and kernel_gamma h. Set to -1 at first
      init: no gradient summed yet. Only with
      #radiation_packet_constants.density_gradient. */
  float sobolev_length;
#endif
};

#ifdef GEAR_SUBGRID_RADIATION_ISRF
/*! Bit of #feedback_part_data.ISRF_LW_dissociation_bits: the H2 lines absorb
    the transported LW light on its path. */
#define RADIATION_ISRF_H2_TRANSPORTED_COLUMN 1

/*! Bit of #feedback_part_data.ISRF_LW_dissociation_bits: the stars give their
    LW light their own H2 dissociation factor. */
#define RADIATION_ISRF_LW_POPULATION 2

/**
 * @brief Do the H2 lines absorb the LW light received by this particle?
 *
 * @param fd The feedback data of the particle.
 */
__attribute__((always_inline)) static inline int
feedback_part_has_H2_transported_column(const struct feedback_part_data *fd) {
  return (fd->ISRF_LW_dissociation_bits &
          RADIATION_ISRF_H2_TRANSPORTED_COLUMN) != 0;
}

/**
 * @brief Does this particle carry the H2-dissociating part of its LW light?
 *
 * @param fd The feedback data of the particle.
 */
__attribute__((always_inline)) static inline int
feedback_part_tracks_LW_dissociating(const struct feedback_part_data *fd) {
  return fd->ISRF_LW_dissociation_bits != 0;
}
#endif

#if defined(WITH_MPI) && defined(GEAR_SUBGRID_RADIATION_HII)

/**
 * @brief HII claim sent back by the rank that ran the star's search to the
 * rank that owns the gas (task_subtype_part_hii_tag).
 *
 * One entry per particle of the cell. The owner merges only the entries
 * stamped by #claimed_this_pass.
 */
struct hii_tag_report {

  /*! Id of the star that claimed the particle. */
  long long star_id;

  /*! Simulation time until which the particle stays tagged. */
  double end_time;

#ifdef SWIFT_DEBUG_CHECKS
  /*! Photons charged for this claim, counted as forfeited if it loses. */
  double cost;
#endif

  /*! Squared distance to the claiming star at claim time. The owner may hold
      no copy of that star, so it is sent, not recomputed. */
  float r2;

  /*! Ionization tag of the claim. */
  char is_ionized;

  /*! Set if this entry is a claim of this pass; others are not merged. */
  char claimed_this_pass;
};

/**
 * @brief Post-cooling HII state sent by the gas owner to every rank that
 * holds a foreign copy (task_subtype_part_hii_state).
 *
 * The search on the other rank then sees the owner's tag and eligibility
 * caches of this step, not the pre-cooling snapshot of the xv/rho channel.
 * The unpack writes only these fields.
 */
struct hii_state_update {

  /*! Id of the star holding the tag. */
  long long star_id;

  /*! Simulation time until which the particle stays tagged. */
  double end_time;

#ifdef SWIFT_DEBUG_CHECKS
  /*! Photons debited for the current claim. */
  double cost;
#endif

  /*! Eligibility temperature cache, see #feedback_part_data. */
  float T_eligibility;

  /*! Mean molecular weight cache, see #feedback_part_data. */
  float mu_eligibility;

  /*! Neutral hydrogen mass fraction cache, see #feedback_part_data. */
  float neutral_H_frac;

  /*! Squared distance to the star holding the tag, at claim time. */
  float r2;

  /*! Ionization tag. */
  char is_ionized;
};

#else

/*! Empty payloads: without HII under MPI these subtypes carry nothing. */
struct hii_tag_report {};
struct hii_state_update {};

#endif

/**
 * @brief Extra feedback fields carried by each hydro particles
 */
struct feedback_xpart_data {
  /*! mass received from supernovae */
  float delta_mass;

  /*! Values of the events for the tracers, given at the update */
  struct feedback_tracers_pending tracers_pending;

  /*! Thermal energy (not specific) received from supernovae and winds */
  float delta_E_th;

  /*! Momentum received from a supernova */
  float delta_p[3];

  /*! Part of delta_p that the winds direct away from the stars, the part that
     the multiple-event correction rescales (comoving) */
  float delta_p_directed[3];

  /*! Sum over the events of the squared physical directed momentum */
  float delta_p_norm_2_sum;

  /*! Sum over the events of the physical kinetic energy that each event would
     give to the particle alone */
  float delta_E_kin_events;

  /*! Physical work of the directed momentum against the Hubble flow around
     each star */
  float delta_p_hubble_work;

  /*! Number of supernova events received in this timestep (counted only with
     the multiple-event correction) */
  unsigned int number_SN;

  /*! Number of stellar wind events received in this timestep (counted only
     with the multiple-event correction) */
  unsigned int number_winds;

#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
  /*! Radiation struct */
  struct {

    /*! Momentum received from radiation pressure */
    float delta_p[3];

    /*! Sum over the events of the signed radial momentum received over the
        lifetime of the particle (physical). */
    float cumulative_momentum;

    /*! Largest kick velocity magnitude of a single event received over the
        lifetime of the particle (physical). */
    float max_kick_velocity;
  } radiation;
#endif

#ifdef GEAR_SUBGRID_RADIATION_HII
  /*! HII ionization payload computed by the owner, local to its rank. The tag
      itself lives in #feedback_part_data. */
  struct {

    /*! Mean photon energy of the tagging star above 13.6 eV, frozen at tag
        time, in erg. Only set with GEARFeedback:HII_couple_ionization_rate. */
    float excess_photon_energy_HI;

    /*! Photoionization rate coefficient Gamma_HI of the tagging star at this
        particle, frozen at tag time (internal 1/time). Only set with
        GEARFeedback:HII_couple_ionization_rate, 0 otherwise. */
    float photoionization_rate_HI;

  } HII_region;
#endif

  /*! Indicator if the particule receive energy from SN specifically */
  char hit_by_SN;

  /*! Indicator if the particle receives energy from SW specifically */
  char hit_by_winds;

#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
  /*! Indicator if the particle receives energy from radiation pressure
   * specifically */
  char hit_by_radiation;
#endif
};

/**
 * @brief Feedback fields carried by each star particles
 */
struct feedback_spart_data {

  /*! Is the star dead? */
  int is_dead;

  /*! Gas density at the star location. This is also the inverse of
   * normalisation factor used for the enrichment. */
  float enrichment_weight;

  /*! Does the particle needs to go through the feedback loops? */
  char will_do_feedback;

#ifdef GEAR_SUBGRID_RADIATION_HII
  /*! Does the particle needs to go through the HII ionization loop? */
  char will_do_HII_ionization;
#endif

  /*! Integer number of neighbours */
  int num_ngbs;

#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
  /*! Comoving gas column density around the star */
  float gas_column_star;

  /*! Gas metallicity at the star location */
  float Z_star;
#endif

  /*! Number of Ia supernovae */
  float number_snia;

  /*! Number of II supernovae */
  float number_snii;

  /* Supernovae data struct */
  struct {

    /*! Energy injected in the surrounding particles */
    float energy_ejected;

    /*! Total mass ejected by the supernovae */
    float mass_ejected;

  } supernovae;

  /*! Chemical composition of the mass ejected */
  double metal_mass_ejected[GEAR_CHEMISTRY_ELEMENT_COUNT];

  /*! Stellar winds data struct */
  struct {

    /*! Energy injected in the surrounding particles */
    float energy_ejected;

    /*! Mass injected in the surrounding particles */
    float mass_ejected;

  } winds;

  /*! Radiation data structs */
  struct {

#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
    /*! Bolometric luminosity (physical units) from the stellar evolution */
    double L_bol;
#endif

#ifdef GEAR_SUBGRID_RADIATION_HII
    /*! Ionizing photon rate of each active pixel (physical units): the star's
        total, split evenly. Double, since the value is huge. A pure rate,
        never debited. */
    double dot_N_ion_pix[HII_MAX_ANGULAR_PIXELS];

    /*! dot_N_ion_pix at the previous HII rebuild pass, for the trapezoid rule
        of radiation_open_ionizing_photon_budget(). Negative until the first
        pass. */
    double dot_N_ion_pix_prev[HII_MAX_ANGULAR_PIXELS];

    /*! Photon count spendable per pixel this rebuild pass, `dot_N_ion_pix *
        dt_back`, debited by radiation_consume_ionizing_photons. */
    double N_ion_budget_pix[HII_MAX_ANGULAR_PIXELS];

    /*! Tree reach (cell_radiation_tree_reach()) of the last pass stopped
        because the tree covered no more gas. 0: no such stop. */
    float HII_coverage_stop_tree_reach;

    /*! 1 if the unspent photons of that pass wait in N_ion_budget_pix for the
        next pass. */
    char HII_photons_carried;

    /*! Number of active angular pixels this star is currently using
        (1 = spherical/HEALPix disabled) */
    int n_HII_pixels;

    /*! Mass in the HII region generated by this star particle */
    float mass_HII_region;

    /*! Co-moving HII region radius when the star died or stopped being
        eligible. */
    float final_HII_radius;

    /*! Ionized gas mass of the final HII region. */
    float final_HII_mass;

    /*! Star age at this HII region's last rebuild pass. Double, since
        dt_back (age now minus this) scales the whole photon budget above. */
    double HII_region_last_rebuild;

    /*! Star age at the last rebuild attempt, whether or not gas was found.
        Clock of the rebuild cadence and of the tag lifetime. */
    double HII_region_last_attempt;

    /*! Star age up to which the ionizing photons have been issued to HII
        passes. Each pass issues the photons from here to its own age, so no
        instant is counted twice. */
    double HII_photons_issued_age;

    /*! Number of HII passes made by this star, the clock of the cone frame
        redraw. */
    int HII_pass_count;

    /*! Mean photon energy above 13.6 eV, cached once per HII rebuild pass, in
        erg. Only set with GEARFeedback:HII_couple_ionization_rate. */
    float mean_excess_photon_energy_HI;
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF
    /*! H2 dissociation rate per unit LW energy of this star over the constant
        RADIATION_SIGMA_H2_OVER_E_LW_CGS, from the radiation table. Exactly 1
        without GEARFeedback:ISRF_LW_population_dissociation. */
    float LW_dissociating_factor;

    /*! Moment luminosity (physical units) by #radiation_isrf_moment, from the
        radiation table. 0 unless the interstellar radiation field is on. */
    double L_band[ISRF_MOMENT_COUNT];

    /*! Emission of the ISRF packet transport. */
    struct {
      /*! Sum of the receivers' weights in each emission cone, from the star
          density loop. */
      double cone_weight[RADIATION_PACKET_EMISSION_CONES];

      /*! Sum over the gas neighbours, from the star density loop, of
          `m / rho W(r, h)` times their H2 column per length. */
      double H2_column_per_length_sum;

      /*! Sum over the gas neighbours of `m / rho W(r, h)`. */
      double H2_volume_weight_sum;

      /*! `E_lo / E_bar` per band, the photon number (as `N E_lo`) emitted
          per unit energy. Indexed by #radiation_isrf_operator. */
      float photon_fraction[ISRF_OPERATOR_COUNT];

#ifdef SWIFT_DEBUG_CHECKS_ISRF
      /*! Energy emitted by the star, cumulative. */
      double emitted_energy[ISRF_OPERATOR_COUNT];

      /*! Photon number (as `N E_lo`) emitted by the star, cumulative. */
      double emitted_photons[ISRF_OPERATOR_COUNT];

      /*! Emitted energy that escapes the cones, cumulative. */
      double escaped_energy[ISRF_OPERATOR_COUNT];

      /*! Emitted photon number (as `N E_lo`) that escapes the cones. */
      double escaped_photons[ISRF_OPERATOR_COUNT];

      /*! Budget of the gas particle the star was converted from. */
      struct feedback_isrf_packet_removed_data removed;
#endif

#ifdef SWIFT_DEBUG_CHECKS
      /*! Per cone, density loop: receivers, the sum of their IDs, and gas
          inside the kernel beyond the emission edge. */
      int cone_count[RADIATION_PACKET_EMISSION_CONES];
      long long cone_id_sum[RADIATION_PACKET_EMISSION_CONES];
      int cone_edge_count[RADIATION_PACKET_EMISSION_CONES];

      /*! The same over the feedback loop's deliveries, and their weights. */
      int cone_count_delivered[RADIATION_PACKET_EMISSION_CONES];
      long long cone_id_sum_delivered[RADIATION_PACKET_EMISSION_CONES];
      double cone_weight_delivered[RADIATION_PACKET_EMISSION_CONES];

      /*! Smoothing length of the density loop and of the feedback loop. */
      float h_density;
      float h_feedback;

      /*! Was this step's emission booked, so the deliveries can be checked? */
      char cones_booked;
#endif
    } packet;
#endif

#ifdef GEAR_SUBGRID_RADIATION
    /*! Photospheric effective temperature (internal units), a diagnostic no
        feedback channel uses. For a population particle, the hottest
        surviving star. 0 without a "Teff" table dataset. */
    float effective_temperature;

    /*! This star's feedback timestep (proper time, internal units), cached once
        per step by feedback_prepare_radiation_feedback. */
    float Delta_t;

#ifdef SWIFT_DEBUG_CHECKS
    /*! Integer time at the start of the step #Delta_t was cached for. */
    integertime_t Delta_t_cached_ti_begin;
#endif
#endif

  } radiation;
};

/**
 * @brief Feedback fields carried by each sink particle.
 */
struct feedback_sink_data {

#if defined(GEAR_SUBGRID_RADIATION_ISRF) && defined(SWIFT_DEBUG_CHECKS_ISRF)
  /*! Packet budget of the gas the sink formed from and swallowed, and of the
      sinks it merged with. */
  struct feedback_isrf_packet_removed_data isrf_packet;
#endif
};

#endif /* SWIFT_FEEDBACK_STRUCT_GEAR_H */
