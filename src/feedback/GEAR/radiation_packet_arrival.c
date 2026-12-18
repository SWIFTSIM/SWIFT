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
#include <config.h>

/* This object's header. */
#include "radiation_packet.h"

/* Local includes. */
#include "radiation_packet_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>

/* Constants. */

/*! Equal sub-steps over which a far cell of a particle with a known step keeps
    the arrival of its light. */
#define RADIATION_PACKET_FAR_SUBSTEPS 8

#if RADIATION_PACKET_FAR_SUBSTEPS != 8
#error "The packing of the far shape is written for 8 sub-steps."
#endif

/*! Levels of the stored arrived fraction at the end of each sub-step but the
    last. The shape is stored as its rank among the non-decreasing sequences of
    7 fractions, `C(levels + 7, 7)` of them, in 59 bits. */
#define RADIATION_PACKET_FAR_LEVELS 1000

/*! Number of bits of the packed shape: the 27 low bits of `far_first_below`
    and the 32 of `far_last_below`. The ranks of 1000 levels use 35 per cent of
    the range. */
#define RADIATION_PACKET_FAR_PACK_BITS 59

/*! Number of low bits of the rank of a shape that `far_first_below` holds, its
    mask, and the tag in the bits above: sign set, top four exponent bits
    zero. */
#define RADIATION_PACKET_FAR_RANK_BITS 27
#define RADIATION_PACKET_FAR_RANK_MASK 0x7ffffffu
#define RADIATION_PACKET_FAR_SHAPE_TAG 0x10u

/*! Number of shapes of a far cell, `C(levels + 7, 7)`, as a 128-bit integer for
    the compile-time check that they fit in #RADIATION_PACKET_FAR_PACK_BITS. */
#define RADIATION_PACKET_FAR_RANKS                                         \
  ((unsigned __int128)(RADIATION_PACKET_FAR_LEVELS + 7) *                  \
   (RADIATION_PACKET_FAR_LEVELS + 6) * (RADIATION_PACKET_FAR_LEVELS + 5) * \
   (RADIATION_PACKET_FAR_LEVELS + 4) * (RADIATION_PACKET_FAR_LEVELS + 3) * \
   (RADIATION_PACKET_FAR_LEVELS + 2) * (RADIATION_PACKET_FAR_LEVELS + 1) / \
   5040)
_Static_assert(RADIATION_PACKET_FAR_RANKS <=
                   ((unsigned __int128)1 << RADIATION_PACKET_FAR_PACK_BITS),
               "The far shapes do not fit in the bits of their packing.");

/*! Largest number of records of a slot that #radiation_packet_regrid places
    again: the near bins and the sub-steps of the far cells. */
#define RADIATION_PACKET_RECORDS \
  (RADIATION_PACKET_BINS +       \
   RADIATION_PACKET_FAR_CELLS * RADIATION_PACKET_FAR_SUBSTEPS)

/*! Largest width of a far cell, in integer times. */
#define RADIATION_PACKET_MAX_FAR_WIDTH ((integertime_t)1 << 60)

/*! Largest far scale: the shift `s + 1` stays below the width of an integer
    time. */
#define RADIATION_PACKET_MAX_FAR_SCALE (8 * (int)sizeof(integertime_t) - 2)

/*! Distance to the border of its slot above which a mean origin direction
    cannot change slot by rounding to float (debug check). */
#define RADIATION_PACKET_BORDER_TOLERANCE 1e-5

/*! Weight of the PE light in the mean origin of a slot, relative to the LW
    light. It is far below 1: the PE light alone decides the origin only when
    no LW energy entered the origin sum. */
#define RADIATION_PACKET_ORIGIN_PE_FALLBACK 1e-6

/*! Number of arrival containers of a slot: the near bins, then the far cells.
 */
#define RADIATION_PACKET_PIECES \
  (RADIATION_PACKET_BINS + RADIATION_PACKET_FAR_CELLS)

/**
 * @brief Weight in the mean origin of a merged slot of the energy of one band.
 *
 * @param b The band.
 * @param energy Energy in the band.
 */
__attribute__((always_inline)) INLINE static double
radiation_packet_origin_weight(const int b, const double energy) {
  return (b == ISRF_OPERATOR_PE ? RADIATION_PACKET_ORIGIN_PE_FALLBACK : 1.0) *
         energy;
}

/**
 * @brief Weight of a delivered share in the mean origin of its slot.
 *
 * The merges sum the same weights of the light they release.
 *
 * @param transmitted_energy Energy of the share in each band, after the dust.
 * @return The weight.
 */
double radiation_packet_origin_delivery_weight(
    const float transmitted_energy[ISRF_OPERATOR_COUNT]) {
  double w = 0.0;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
    w += radiation_packet_origin_weight(b, (double)transmitted_energy[b]);
  return w;
}

#ifdef SWIFT_DEBUG_CHECKS_ISRF
/*! Is the current placing a re-placement of waiting light? */
static _Thread_local int radiation_packet_diagnostic_again = 0;

/**
 * @brief Say whether the placing of this thread is a re-placement of waiting
 * light.
 *
 * @param again Is it?
 */
static void radiation_packet_diagnostic_set_again(const int again) {
  radiation_packet_diagnostic_again = again;
}

/**
 * @brief Sum a record energy over the bands.
 *
 * @param e The energy of each band.
 */
static double radiation_packet_diagnostic_sum(
    const float e[ISRF_OPERATOR_COUNT]) {
  double sum = 0.;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) sum += (double)e[b];
  return sum;
}
#else
INLINE static void radiation_packet_diagnostic_set_again(const int again) {}

INLINE static double radiation_packet_diagnostic_sum(
    const float e[ISRF_OPERATOR_COUNT]) {
  return 0.;
}
#endif

/**
 * @brief Largest float not above a distance, for a stored distance below the
 * end of a bin or a cell: a smaller distance is a later time, which is the
 * safe side. The result is at most @p x and within one float step of it.
 *
 * @param x The distance.
 */
static float radiation_packet_round_down(const double x) {
  /* Through memory: -ffast-math folds (double)(float)x to x, so that the float
     is rounded to the nearest and never corrected downwards. */
  volatile float rounded = (float)x;
  float f = rounded;
  if ((double)f > x) f = nextafterf(f, -FLT_MAX);
  return f;
}

/**
 * @brief Latest arrival time of a bin or cell after a piece joins it, as a
 * distance below its end, for a particle with a known step.
 *
 * A part whose energy is below the float rounding of the other part
 * (`FLT_EPSILON` of it) takes the time of the other part, so the time at which
 * the light leaves is set by its bulk, not by light near the photon cutoff.
 * That negligible part may leave before it arrives. Otherwise the later time is
 * kept.
 *
 * The energies are sums over both bands. The result depends on the order in
 * which the pieces arrive: negligible pieces that come before the bulk can set
 * the time, so the bulk then leaves late, never early.
 *
 * @param held Energy in the bin or cell before the piece.
 * @param held_below Its time, as a distance below the end.
 * @param piece Energy of the piece.
 * @param piece_below Time of the piece, as a distance below the end.
 */
static float radiation_packet_join_below_end(const float held,
                                             const float held_below,
                                             const float piece,
                                             const float piece_below) {
  if (!(held > 0.f) || held < FLT_EPSILON * piece) return piece_below;
  if (piece < FLT_EPSILON * held) return held_below;
  return fminf(held_below, piece_below);
}

/**
 * @brief The packed rank of the shape of a far cell, from the bits of its two
 * stamps.
 *
 * @param slot The slot.
 * @param c The cell.
 */
static uint64_t radiation_packet_far_rank(
    const struct feedback_isrf_packet_slot_data *slot, const int c) {
  const uint32_t first = slot->far_first_below[c].shape_bits;
  return (uint64_t)(first & RADIATION_PACKET_FAR_RANK_MASK) |
         ((uint64_t)slot->far_last_below[c].shape_bits
          << RADIATION_PACKET_FAR_RANK_BITS);
}

/**
 * @brief Does a far cell keep the shape of its light?
 *
 * A shaped cell has the sign bit of `far_first_below` set and the top four
 * bits of its exponent zero, a pattern that no stamp takes. Its two stamps then
 * hold the shape as bits and are never read as floats. The packed rank must
 * also be valid, which rejects an interval with two stamps of -0.0.
 *
 * @param slot The slot.
 * @param c The cell.
 */
static int radiation_packet_far_has_shape(
    const struct feedback_isrf_packet_slot_data *slot, const int c) {
  const uint32_t first = slot->far_first_below[c].shape_bits;
  return (first >> RADIATION_PACKET_FAR_RANK_BITS) ==
             RADIATION_PACKET_FAR_SHAPE_TAG &&
         radiation_packet_far_rank(slot, c) < RADIATION_PACKET_FAR_RANKS;
}

/**
 * @brief Does a far cell hold one uniform interval of light: the share of a
 * particle without a known step, which arrives evenly between two times (a
 * stamp of zero or more in `far_first_below`)?
 *
 * @param slot The slot.
 * @param c The cell.
 */
static int radiation_packet_far_has_interval(
    const struct feedback_isrf_packet_slot_data *slot, const int c) {
  return (slot->far_first_below[c].shape_bits >> 31) == 0u;
}

/**
 * @brief Distance from the end of a far cell down to the latest arrival time
 * of its light: zero for a shaped cell, whose light arrives by its end.
 *
 * @param slot The slot.
 * @param c The cell.
 */
static float radiation_packet_far_last_below(
    const struct feedback_isrf_packet_slot_data *slot, const int c) {
  return radiation_packet_far_has_shape(slot, c)
             ? 0.f
             : slot->far_last_below[c].time_below_end;
}

/*! Binomial coefficients `C(n, k)` for `k` up to the number of fractions of a
    shape and `n` up to the number of levels plus that number, filled once
    before `main`. */
static uint64_t radiation_packet_binomial[RADIATION_PACKET_FAR_SUBSTEPS]
                                         [RADIATION_PACKET_FAR_LEVELS +
                                          RADIATION_PACKET_FAR_SUBSTEPS];

/**
 * @brief Fill #radiation_packet_binomial with Pascal's rule, before `main`.
 */
__attribute__((constructor)) static void radiation_packet_binomial_fill(void) {
  const int n_max = RADIATION_PACKET_FAR_LEVELS + RADIATION_PACKET_FAR_SUBSTEPS;
  for (int n = 0; n < n_max; n++) {
    radiation_packet_binomial[0][n] = 1;
    for (int k = 1; k < RADIATION_PACKET_FAR_SUBSTEPS; k++)
      radiation_packet_binomial[k][n] =
          n == 0 ? 0
                 : radiation_packet_binomial[k - 1][n - 1] +
                       radiation_packet_binomial[k][n - 1];
  }
}

/**
 * @brief Read the shape of a far cell: the fraction of its light that has
 * arrived by the end of each sub-step but the last, in units of
 * 1 / #RADIATION_PACKET_FAR_LEVELS.
 *
 * @param slot The slot.
 * @param c The cell, shaped.
 * @param C (return) The fractions, not decreasing.
 */
static void radiation_packet_far_shape_get(
    const struct feedback_isrf_packet_slot_data *slot, const int c,
    int C[RADIATION_PACKET_FAR_SUBSTEPS - 1]) {
  uint64_t r = radiation_packet_far_rank(slot, c);

  for (int i = RADIATION_PACKET_FAR_SUBSTEPS - 2; i >= 0; i--) {
    /* Largest d with C(d, i + 1) <= r, d in [i, levels + i]. */
    int lo = i;
    int hi = RADIATION_PACKET_FAR_LEVELS + i;
    while (lo < hi) {
      const int mid = (lo + hi + 1) / 2;
      if (radiation_packet_binomial[i + 1][mid] <= r)
        lo = mid;
      else
        hi = mid - 1;
    }

    r -= radiation_packet_binomial[i + 1][lo];
    C[i] = lo - i;
  }
}

/**
 * @brief Store the shape of a far cell (#radiation_packet_far_shape_get).
 *
 * @param slot The slot.
 * @param c The cell.
 * @param C The fractions, not decreasing, from 0 to
 * #RADIATION_PACKET_FAR_LEVELS.
 */
static void radiation_packet_far_shape_set(
    struct feedback_isrf_packet_slot_data *slot, const int c,
    const int C[RADIATION_PACKET_FAR_SUBSTEPS - 1]) {
  uint64_t r = 0;
  for (int i = 0; i < RADIATION_PACKET_FAR_SUBSTEPS - 1; i++)
    r += radiation_packet_binomial[i + 1][C[i] + i];

  slot->far_first_below[c].shape_bits =
      (RADIATION_PACKET_FAR_SHAPE_TAG << RADIATION_PACKET_FAR_RANK_BITS) |
      (uint32_t)(r & RADIATION_PACKET_FAR_RANK_MASK);
  slot->far_last_below[c].shape_bits =
      (uint32_t)(r >> RADIATION_PACKET_FAR_RANK_BITS);
}

/*! Light of one container (a near bin or a far cell) that waits to be
    placed again: it arrives evenly between `first` and `last`. */
struct radiation_packet_record {
  float energy[ISRF_OPERATOR_COUNT];
  float photons[ISRF_OPERATOR_COUNT];
  double first;
  double last;
};

/*! End and width of a far cell, on the lattice that its light is stored in. */
struct radiation_packet_cell {
  double end;
  double width;
};

/**
 * @brief Add a piece of light that arrives by the end of a far cell to its
 * shape.
 *
 * The new fraction at each sub-step end is the mean of the stored one and the
 * one of the piece, weighted by the light held before and by the piece. It is
 * taken as the smallest over the energy and the photon number of each band,
 * and rounded down, so that no band leaves before it has arrived, up to the
 * float rounding of the weights. The shape is shared by the bands, so light of
 * one band that arrives late holds back the light of the other bands of the
 * cell. A piece beyond the end (negligible overflow) counts in the last
 * sub-step.
 *
 * @param slot The slot.
 * @param c The cell.
 * @param held_light The light of the cell before the piece (the times are
 * unused).
 * @param piece_light The piece, with its first and last arrival times.
 * @param cell The end and the width of the cell.
 * @param empty Did the cell hold no light before the piece?
 */
static void radiation_packet_far_shape_add(
    struct feedback_isrf_packet_slot_data *slot, const int c,
    const struct radiation_packet_record *held_light,
    const struct radiation_packet_record *piece_light,
    const struct radiation_packet_cell *cell, const int empty) {

  const double lo = piece_light->first;
  const double hi = piece_light->last;
  const double end = cell->end;
  const double width = cell->width;
  const int m = RADIATION_PACKET_FAR_SUBSTEPS - 1;
  const double levels = (double)RADIATION_PACKET_FAR_LEVELS;
  int C[RADIATION_PACKET_FAR_SUBSTEPS - 1];

  if (empty)
    for (int i = 0; i < m; i++) C[i] = 0;
  else
    radiation_packet_far_shape_get(slot, c, C);

  double held[2 * ISRF_OPERATOR_COUNT];
  double piece[2 * ISRF_OPERATOR_COUNT];
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    held[2 * b] = empty ? 0. : (double)held_light->energy[b];
    held[2 * b + 1] = empty ? 0. : (double)held_light->photons[b];
    piece[2 * b] = (double)piece_light->energy[b];
    piece[2 * b + 1] = (double)piece_light->photons[b];
  }

  const double sub = width / RADIATION_PACKET_FAR_SUBSTEPS;
  const double start = end - width;
  int next[RADIATION_PACKET_FAR_SUBSTEPS - 1];

  for (int i = 0; i < m; i++) {
    const double b_end = start + (double)(i + 1) * sub;
    double g;
    if (hi > end)
      g = 0.;
    else if (hi <= b_end)
      g = 1.;
    else if (lo >= b_end)
      g = 0.;
    else
      g = (b_end - lo) / (hi - lo);

    double best = levels;
    for (int x = 0; x < 2 * ISRF_OPERATOR_COUNT; x++) {
      const double sum = held[x] + piece[x];
      if (!(sum > 0.) || held[x] < 0. || piece[x] < 0.) continue;
      best = fmin(best, (held[x] * (double)C[i] + piece[x] * levels * g) / sum);
    }

    const double f = floor(best);
    next[i] = f < 0. ? 0 : (f > levels ? RADIATION_PACKET_FAR_LEVELS : (int)f);
  }

  for (int i = m - 2; i >= 0; i--)
    if (next[i] > next[i + 1]) next[i] = next[i + 1];

  radiation_packet_far_shape_set(slot, c, next);
}

/**
 * @brief Add a piece of a share to a near arrival bin.
 *
 * @param slot The slot.
 * @param j The bin.
 * @param energy Energy of the piece per band.
 * @param photons Photon number of the piece per band.
 * @param below_end Distance from the end of the bin to the latest arrival time
 * of the piece, rounded down.
 * @param salt Salt of the share (#radiation_packet_share_salt).
 * @param known_step Does the particle have a known step
 * (#radiation_packet_join_below_end)?
 */
static void radiation_packet_add_to_bin(
    struct feedback_isrf_packet_slot_data *slot, const int j,
    const float energy[ISRF_OPERATOR_COUNT],
    const float photons[ISRF_OPERATOR_COUNT], const float below_end,
    const uint32_t salt, const int known_step) {
  float held = 0.f;
  float piece = 0.f;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    held += slot->band[b].bin_energy[j];
    piece += energy[b];
  }

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    slot->band[b].bin_energy[j] = radiation_packet_add_stochastic(
        slot->band[b].bin_energy[j], energy[b], salt);
    slot->band[b].bin_photons[j] = radiation_packet_add_stochastic(
        slot->band[b].bin_photons[j], photons[b], salt);
  }

  if (known_step)
    slot->bin_stamp_below_end[j] = radiation_packet_join_below_end(
        held, slot->bin_stamp_below_end[j], piece, below_end);
  else
    slot->bin_stamp_below_end[j] =
        held > 0.f ? fminf(slot->bin_stamp_below_end[j], below_end) : below_end;
}

/**
 * @brief Add a piece of a share to a far arrival cell.
 *
 * The first piece in a cell keeps its interval, over which its light arrives
 * evenly. With a second piece the cell keeps one interval (the later first and
 * last times) if both are intervals inside it, else only the latest arrival
 * time. A piece carrying light below the photon cutoff keeps its own interval:
 * the carried light arrived earlier, so it never leaves before its arrival. See
 * theory/GEAR/Radiation/04_isrf_packet_transport.tex (the paragraph on arrival
 * bins and cells, and the limit on the far light at a slow speed).
 *
 * @param slot The slot.
 * @param c The cell.
 * @param incoming The piece, with its first and last arrival times.
 * @param cell The end and the width of the cell.
 * @param salt Salt of the share (#radiation_packet_share_salt).
 * @param known_step Does the particle have a known step?
 * @param is_negligible Is the light beyond the end of the cell negligible
 * (#radiation_packet_negligible_energy)?
 */
static void radiation_packet_add_to_far(
    struct feedback_isrf_packet_slot_data *slot, const int c,
    const struct radiation_packet_record *incoming,
    const struct radiation_packet_cell *cell, const uint32_t salt,
    const int known_step, const int is_negligible) {
  const float *energy = incoming->energy;
  const float *photons = incoming->photons;
  const double lo = incoming->first;
  const double hi = incoming->last;
  const double end = cell->end;
  float held = 0.f;
  struct radiation_packet_record held_light;

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    held_light.energy[b] = slot->band[b].far_energy[c];
    held_light.photons[b] = slot->band[b].far_photons[c];
    held += held_light.energy[b];
  }
  held_light.first = 0.;
  held_light.last = 0.;

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    slot->band[b].far_energy[c] = radiation_packet_add_stochastic(
        slot->band[b].far_energy[c], energy[b], salt);
    slot->band[b].far_photons[c] = radiation_packet_add_stochastic(
        slot->band[b].far_photons[c], photons[b], salt);
  }

  const float last_below = (hi <= end || is_negligible) && known_step
                               ? 0.f
                               : radiation_packet_round_down(end - hi);

  if (known_step) {
    const int empty = !(held > 0.f);
    if (last_below == 0.f &&
        (empty || radiation_packet_far_has_shape(slot, c))) {
      radiation_packet_far_shape_add(slot, c, &held_light, incoming, cell,
                                     empty);
    } else {
      float piece = 0.f;
      for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) piece += energy[b];

      slot->far_last_below[c].time_below_end = radiation_packet_join_below_end(
          held, radiation_packet_far_last_below(slot, c), piece, last_below);
      slot->far_first_below[c].time_below_end = -1.f;
    }
  } else if (held > 0.f) {
    /* Two uniform intervals make one from the later of the first times to the
       later of the last times: the light of each share arrives, along its
       line, at or above the line of the merged interval, so the cell never
       releases more than has arrived. A cell that holds light beyond its end
       keeps only the latest arrival time. */
    const int interval =
        radiation_packet_far_has_interval(slot, c) && hi <= end;
    slot->far_first_below[c].time_below_end =
        interval ? fminf(slot->far_first_below[c].time_below_end,
                         radiation_packet_round_down(end - lo))
                 : -1.f;
    slot->far_last_below[c].time_below_end =
        fminf(radiation_packet_far_last_below(slot, c), last_below);
  } else {
    /* Light that arrives beyond the end of the cell cannot be kept as an
       interval inside it. */
    slot->far_first_below[c].time_below_end =
        hi <= end ? radiation_packet_round_down(end - lo) : -1.f;
    slot->far_last_below[c].time_below_end = last_below;
  }
}

/**
 * @brief Width of the near arrival bins: the length of the step.
 *
 * @param packet The packet of the receiver.
 */
static integertime_t radiation_packet_step_width(
    const struct feedback_isrf_packet_data *packet) {
  return packet->step_ti > 0 ? packet->step_ti : 1;
}

/**
 * @brief End of a near arrival bin on the receiver's step lattice.
 *
 * The bins are one step wide and lie on the multiples of the step. Bin 0 ends
 * at the first multiple at or after the end of the current step, and bin `j`
 * at `j` steps later. A lattice that does not move with the step keeps what
 * waits in a bin in place, so that its light comes nearer the merge time as
 * time passes. The bins never become wider: light that arrives beyond the
 * last bin goes to the far cells.
 *
 * @param packet The packet of the receiver.
 * @param j The bin.
 * @return The end of the bin, an integer time.
 */
integertime_t radiation_packet_bin_end(
    const struct feedback_isrf_packet_data *packet, const int j) {
  const integertime_t w = radiation_packet_step_width(packet);
  return ((packet->step_end_ti + w - 1) / w) * w + (integertime_t)j * w;
}

/**
 * @brief Largest far scale for a step: the width stays below
 * #RADIATION_PACKET_MAX_FAR_WIDTH.
 *
 * @param w The length of the step.
 */
static int radiation_packet_far_scale_limit(const integertime_t w) {
  int s = 0;
  while (s < RADIATION_PACKET_MAX_FAR_SCALE &&
         w <= (RADIATION_PACKET_MAX_FAR_WIDTH >> (s + 1)))
    s++;
  return s;
}

/**
 * @brief End of a far arrival cell for a given scale.
 *
 * The cells are `2^scale` steps wide and lie on the multiples of that width.
 * Cell 0 ends at the first multiple after the end of the last near bin, so
 * that it holds the light that arrives beyond the near bins, and cell `c` at
 * `c` widths later.
 *
 * @param packet The packet of the receiver.
 * @param scale The far scale.
 * @param c The cell.
 * @return The end of the cell, an integer time.
 */
static integertime_t radiation_packet_far_end_at(
    const struct feedback_isrf_packet_data *packet, const int scale,
    const int c) {
  const integertime_t width = radiation_packet_step_width(packet) << scale;
  const integertime_t reach =
      radiation_packet_bin_end(packet, RADIATION_PACKET_BINS - 1);
  return (reach / width + 1 + (integertime_t)c) * width;
}

/**
 * @brief End of a far arrival cell.
 *
 * @param packet The packet of the receiver.
 * @param c The cell.
 * @return The end of the cell, an integer time.
 */
integertime_t radiation_packet_far_end(
    const struct feedback_isrf_packet_data *packet, const int c) {
  return radiation_packet_far_end_at(packet, packet->far_scale, c);
}

/**
 * @brief Ends of the near bins and of the far cells of a receiver, as doubles.
 *
 * Gives the same values as #radiation_packet_bin_end and
 * #radiation_packet_far_end with two divisions in all.
 *
 * @param packet The packet of the receiver.
 * @param piece_end (return) The ends: the near bins first, then the far cells.
 */
static void radiation_packet_piece_ends(
    const struct feedback_isrf_packet_data *packet,
    double piece_end[RADIATION_PACKET_PIECES]) {
  const integertime_t w = radiation_packet_step_width(packet);
  const integertime_t e0 = ((packet->step_end_ti + w - 1) / w) * w;

  for (int j = 0; j < RADIATION_PACKET_BINS; j++)
    piece_end[j] = (double)(e0 + (integertime_t)j * w);

  const integertime_t reach =
      e0 + (integertime_t)(RADIATION_PACKET_BINS - 1) * w;
  const integertime_t width = w << packet->far_scale;
  const integertime_t f0 = (reach / width + 1) * width;

  for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
    piece_end[RADIATION_PACKET_BINS + c] =
        (double)(f0 + (integertime_t)c * width);
}

/**
 * @brief Time of a stamp stored as a distance below the end of a near bin or
 * a far cell.
 *
 * A distance of zero or more is a time at or before the end. From 2^53 on the
 * rounding up of #radiation_packet_time_later would put a time that the
 * double holds exactly, such as the end itself, past the end, and the light
 * would leave one bin or cell late. Such a time is capped at the end.
 *
 * @param end The end of the bin or the cell.
 * @param below The distance below the end.
 */
static double radiation_packet_time_below_end(const double end,
                                              const float below) {
  const double later_time = radiation_packet_time_later(end - (double)below);
  return below >= 0.f ? fmin(later_time, end) : later_time;
}

/**
 * @brief Does the slot wait for light in any near bin or far cell?
 *
 * @param slot The slot.
 */
static int radiation_packet_slot_is_pending(
    const struct feedback_isrf_packet_slot_data *slot) {
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    for (int j = 0; j < RADIATION_PACKET_BINS; j++)
      if (slot->band[b].bin_energy[j] != 0.f ||
          slot->band[b].bin_photons[j] != 0.f)
        return 1;
    for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
      if (slot->band[b].far_energy[c] != 0.f ||
          slot->band[b].far_photons[c] != 0.f)
        return 1;
  }
  return 0;
}

/**
 * @brief Take the light of a near bin out of a slot as a pulse at its latest
 * arrival time.
 *
 * @param slot The slot.
 * @param j The bin.
 * @param end The end of the bin, on the lattice that the light was stored in.
 * @param rec (return) The light.
 * @return Did the bin hold light?
 */
static int radiation_packet_take_bin(
    struct feedback_isrf_packet_slot_data *slot, const int j,
    const integertime_t end, struct radiation_packet_record *rec) {
  int occupied = 0;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
    rec->energy[b] = band->bin_energy[j];
    rec->photons[b] = band->bin_photons[j];
    if (rec->energy[b] != 0.f || rec->photons[b] != 0.f) occupied = 1;
    band->bin_energy[j] = 0.f;
    band->bin_photons[j] = 0.f;
  }

  rec->last = radiation_packet_time_below_end((double)end,
                                              slot->bin_stamp_below_end[j]);
  rec->first = rec->last;

  if (occupied && slot->bin_stamp_below_end[j] >= 0.f &&
      rec->last > (double)end)
    radiation_packet_diagnostic(radiation_packet_diagnostic_past_end_taken,
                                radiation_packet_diagnostic_sum(rec->energy));

  slot->bin_stamp_below_end[j] = 0.f;
  return occupied;
}

/*! What the split of a share into consecutive pieces carries from one piece to
    the next: the sum given to the earlier pieces, and the part of a piece below
    the photon cutoff that joins the next later piece. */
struct radiation_packet_split {
  double given_e[ISRF_OPERATOR_COUNT];
  double given_n[ISRF_OPERATOR_COUNT];
  float carry_e[ISRF_OPERATOR_COUNT];
  float carry_n[ISRF_OPERATOR_COUNT];
};

/**
 * @brief Start the split of a share.
 *
 * @param split The state of the split.
 */
static void radiation_packet_split_init(struct radiation_packet_split *split) {
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    split->given_e[b] = 0.;
    split->given_n[b] = 0.;
    split->carry_e[b] = 0.f;
    split->carry_n[b] = 0.f;
  }
}

/**
 * @brief Take the next piece of a share.
 *
 * A piece that is not the last is rounded down, so that no part of the share
 * is placed before its arrival allows. The last piece takes the rest. A piece
 * below the photon cutoff in a band joins the next later piece, never an
 * earlier one.
 *
 * @param split (in/out) The state of the split.
 * @param energy Energy of the share per band.
 * @param photons Photon number of the share per band.
 * @param share Fraction of the share in this piece.
 * @param is_last Is this the last piece?
 * @param piece_energy (return) Energy of the piece per band.
 * @param piece_photons (return) Photon number of the piece per band.
 * @return Does the piece hold any light?
 */
static int radiation_packet_split_next(
    struct radiation_packet_split *split,
    const float energy[ISRF_OPERATOR_COUNT],
    const float photons[ISRF_OPERATOR_COUNT], const double share,
    const int is_last, float piece_energy[ISRF_OPERATOR_COUNT],
    float piece_photons[ISRF_OPERATOR_COUNT]) {
  int any = 0;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    if (is_last) {
      piece_energy[b] = (float)((double)energy[b] - split->given_e[b]);
      piece_photons[b] = (float)((double)photons[b] - split->given_n[b]);
    } else {
      piece_energy[b] = radiation_packet_round_down((double)energy[b] * share);
      piece_photons[b] =
          radiation_packet_round_down((double)photons[b] * share);
    }

    split->given_e[b] += (double)piece_energy[b];
    split->given_n[b] += (double)piece_photons[b];
    piece_energy[b] += split->carry_e[b];
    piece_photons[b] += split->carry_n[b];
    split->carry_e[b] = 0.f;
    split->carry_n[b] = 0.f;

    if (!is_last && piece_photons[b] > 0.f &&
        piece_photons[b] < RADIATION_PACKET_MIN_PHOTONS) {
      split->carry_e[b] = piece_energy[b];
      split->carry_n[b] = piece_photons[b];
      piece_energy[b] = 0.f;
      piece_photons[b] = 0.f;
    }

    if (piece_energy[b] != 0.f || piece_photons[b] != 0.f) any = 1;
  }
  return any;
}

/**
 * @brief Light of a shaped far cell as pulses, one at the end of each
 * sub-step that holds light.
 *
 * Each pulse but the last is rounded down, so that the light that has left by
 * a time is never above the stored fraction; the last takes the rest. A band
 * of a pulse below the photon cutoff joins the next later pulse.
 *
 * @param C The shape (#radiation_packet_far_shape_get).
 * @param energy Energy of the cell per band.
 * @param photons Photon number of the cell per band.
 * @param end End of the cell.
 * @param width Width of the cell.
 * @param rec (return) The pulses.
 * @return The number of pulses.
 */
static int radiation_packet_far_shape_pulses(
    const int C[RADIATION_PACKET_FAR_SUBSTEPS - 1],
    const float energy[ISRF_OPERATOR_COUNT],
    const float photons[ISRF_OPERATOR_COUNT], const double end,
    const double width, struct radiation_packet_record *rec) {

  const double sub = width / RADIATION_PACKET_FAR_SUBSTEPS;
  const double start = end - width;
  struct radiation_packet_split split;
  radiation_packet_split_init(&split);

  int k = 0;
  int prev = 0;
  for (int i = 0; i < RADIATION_PACKET_FAR_SUBSTEPS; i++) {
    const int is_last = i == RADIATION_PACKET_FAR_SUBSTEPS - 1;
    const int cumulative_level = is_last ? RADIATION_PACKET_FAR_LEVELS : C[i];
    if (!is_last && cumulative_level == prev) continue;

    const double share =
        (double)(cumulative_level - prev) / (double)RADIATION_PACKET_FAR_LEVELS;
    prev = cumulative_level;

    const int any = radiation_packet_split_next(
        &split, energy, photons, share, is_last, rec[k].energy, rec[k].photons);

    if (!any) continue;
    rec[k].last = is_last ? end : start + (double)(i + 1) * sub;
    rec[k].first = rec[k].last;
    k++;
  }

  return k;
}

/**
 * @brief Move the light of a far cell, with its stamps or shape, to another
 * cell of the same end and width, which is empty.
 *
 * @param slot The slot.
 * @param from The cell that holds the light.
 * @param to The empty cell.
 */
static void radiation_packet_move_far(
    struct feedback_isrf_packet_slot_data *slot, const int from, const int to) {
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
    band->far_energy[to] = band->far_energy[from];
    band->far_photons[to] = band->far_photons[from];
    band->far_energy[from] = 0.f;
    band->far_photons[from] = 0.f;
  }

  slot->far_first_below[to] = slot->far_first_below[from];
  slot->far_last_below[to] = slot->far_last_below[from];

  slot->far_first_below[from].time_below_end = 0.f;
  slot->far_last_below[from].time_below_end = 0.f;
}

/**
 * @brief Take the light of a far cell out of a slot: a uniform interval if the
 * cell holds one share of a particle with an unknown step, a pulse at the end
 * of each sub-step if the cell is shaped, a pulse at its latest arrival time
 * otherwise.
 *
 * @param slot The slot.
 * @param c The cell.
 * @param end The end of the cell, on the lattice that the light was stored in.
 * @param width The width of the cell on that lattice.
 * @param rec (return) The light, up to #RADIATION_PACKET_FAR_SUBSTEPS records.
 * @return The number of records: 0 if the cell held no light.
 */
static int radiation_packet_take_far(
    struct feedback_isrf_packet_slot_data *slot, const int c,
    const integertime_t end, const double width,
    struct radiation_packet_record *rec) {
  int occupied = 0;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
    rec->energy[b] = band->far_energy[c];
    rec->photons[b] = band->far_photons[c];
    if (rec->energy[b] != 0.f || rec->photons[b] != 0.f) occupied = 1;
    band->far_energy[c] = 0.f;
    band->far_photons[c] = 0.f;
  }

  if (occupied && radiation_packet_far_has_shape(slot, c)) {
    int C[RADIATION_PACKET_FAR_SUBSTEPS - 1];
    radiation_packet_far_shape_get(slot, c, C);

    float e[ISRF_OPERATOR_COUNT];
    float n[ISRF_OPERATOR_COUNT];
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      e[b] = rec->energy[b];
      n[b] = rec->photons[b];
    }

    slot->far_first_below[c].time_below_end = 0.f;
    slot->far_last_below[c].time_below_end = 0.f;
    return radiation_packet_far_shape_pulses(C, e, n, (double)end, width, rec);
  }

  if (radiation_packet_far_has_shape(slot, c)) {
    slot->far_first_below[c].time_below_end = 0.f;
    slot->far_last_below[c].time_below_end = 0.f;
    return 0;
  }

  const float first_below = slot->far_first_below[c].time_below_end;
  const float last_below = slot->far_last_below[c].time_below_end;
  rec->last = radiation_packet_time_below_end((double)end, last_below);
  rec->first = first_below >= 0.f
                   ? radiation_packet_time_below_end((double)end, first_below)
                   : rec->last;

  if (occupied && last_below >= 0.f && rec->last > (double)end)
    radiation_packet_diagnostic(radiation_packet_diagnostic_past_end_taken,
                                radiation_packet_diagnostic_sum(rec->energy));

  slot->far_first_below[c].time_below_end = 0.f;
  slot->far_last_below[c].time_below_end = 0.f;
  return occupied;
}

#ifdef SWIFT_DEBUG_CHECKS_ISRF
/**
 * @brief Count one piece of a placed share, and whether it fell beyond the
 * last far cell.
 *
 * @param piece_energy Energy of the piece in each band.
 * @param j Index of the arrival container of the piece.
 * @param last Last arrival time of the share.
 * @param piece_end End of each arrival container.
 */
static void radiation_packet_diagnostic_placed(
    const float piece_energy[ISRF_OPERATOR_COUNT], const int j,
    const double last, const double piece_end[RADIATION_PACKET_PIECES]) {
  const int n = RADIATION_PACKET_PIECES;
  double piece = 0.;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
    piece += (double)piece_energy[b];
  const int again = radiation_packet_diagnostic_again;
  radiation_packet_diagnostic(again ? radiation_packet_diagnostic_placed_again
                                    : radiation_packet_diagnostic_placed_new,
                              piece);
  if (j == n) {
    if (last <= piece_end[n - 1])
      radiation_packet_diagnostic(
          again ? radiation_packet_diagnostic_overflow_inside_again
                : radiation_packet_diagnostic_overflow_inside_new,
          piece);
    else if (last >= (double)max_nr_timesteps)
      radiation_packet_diagnostic(
          again ? radiation_packet_diagnostic_overflow_after_end_again
                : radiation_packet_diagnostic_overflow_after_end_new,
          piece);
    else
      radiation_packet_diagnostic(
          again ? radiation_packet_diagnostic_overflow_before_end_again
                : radiation_packet_diagnostic_overflow_before_end_new,
          piece);
  }
}
#else
INLINE static void radiation_packet_diagnostic_placed(
    const float piece_energy[ISRF_OPERATOR_COUNT], const int j,
    const double last, const double piece_end[RADIATION_PACKET_PIECES]) {}
#endif

/**
 * @brief Fraction of a share that has arrived by the end of each piece.
 *
 * A pulse (a last arrival time that is not after the first) lies wholly in the
 * first piece that ends at or after it.
 *
 * @param first First arrival time of the share.
 * @param last Last arrival time of the share.
 * @param piece_end The ends of the near bins and the far cells of the receiver
 * (#radiation_packet_piece_ends).
 * @param cumulative_fraction (return) The fraction in the pieces 0 to `j`, for
 * each `j`, and in all pieces and beyond them for the last entry.
 */
static void radiation_packet_cumulative_fractions(
    const double first, const double last,
    const double piece_end[RADIATION_PACKET_PIECES],
    double cumulative_fraction[RADIATION_PACKET_PIECES + 1]) {

  const int n = RADIATION_PACKET_PIECES;

  if (!(last > first)) {
    int j = 0;
    while (j < n && piece_end[j] < first) j++;
    for (int i = 0; i <= n; i++) cumulative_fraction[i] = i >= j ? 1. : 0.;
  } else {
    /* A piece that ends at or after the last arrival holds the rest exactly:
       under -freciprocal-math the quotient can be one rounding below 1. */
    const double length = last - first;
    for (int i = 0; i < n; i++)
      cumulative_fraction[i] =
          piece_end[i] >= last
              ? 1.
              : fmin(1., fmax(0., (fmin(last, piece_end[i]) - first) / length));
    cumulative_fraction[n] = 1.;
  }
}

/**
 * @brief Put a share into the arrival bins and cells of a slot, on the
 * current lattices of the receiver.
 *
 * The near bins hold the light that arrives by the end of the bin: bin 0 the
 * light that arrives by its end `E`, bin `j` the light in `(E + (j - 1) w, E +
 * j w]`, `w` the step. The far cells hold the light beyond the last bin. A
 * share arrives evenly between @p first and @p last. A pulse goes whole into
 * its bin or cell. A longer share is split by its overlap with the bins and
 * cells (#radiation_packet_split_next). Light beyond the last far cell goes to
 * it and counts as overflow.
 *
 * When a bin or a cell leaves is in
 * theory/GEAR/Radiation/04_isrf_packet_transport.tex (the paragraph on arrival
 * bins and cells).
 *
 * @param slot The slot.
 * @param piece_end The ends of the near bins and the far cells of the receiver
 * (#radiation_packet_piece_ends).
 * @param far_width Width of the far cells of the receiver.
 * @param light The share, with its first and last arrival times.
 * @param salt Salt of the share (#radiation_packet_share_salt).
 * @param known_step Does the receiver have a known step
 * (#radiation_packet_add_to_far)?
 * @param negligible_energy Energy below which light is negligible
 * (#radiation_packet_negligible_energy).
 * @param placing What is placed, see #radiation_packet_placing.
 */
static void radiation_packet_place(
    struct feedback_isrf_packet_slot_data *slot,
    const double piece_end[RADIATION_PACKET_PIECES], const double far_width,
    const struct radiation_packet_record *light, const uint32_t salt,
    const int known_step, const double negligible_energy,
    const enum radiation_packet_placing placing) {

  const int n = RADIATION_PACKET_PIECES;
  const float *energy = light->energy;
  const float *photons = light->photons;
  const double first = light->first;
  const double last = light->last;

  /* With a known step, negligible light does not widen the far cells
     (#radiation_packet_regrid), so its overflow must not move the time of the
     light in the last cell either. Light after the end of the time line does
     not widen them either, but it never arrives and keeps its time. */
  double share_energy = 0.;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
    share_energy += fabs((double)energy[b]);
  const int is_negligible = known_step && share_energy < negligible_energy;

  double cumulative_fraction[RADIATION_PACKET_PIECES + 1];
  radiation_packet_cumulative_fractions(first, last, piece_end,
                                        cumulative_fraction);

  int last_piece = n;
  for (int i = 0; i <= n; i++)
    if (cumulative_fraction[i] >= 1.) {
      last_piece = i;
      break;
    }

  struct radiation_packet_split split;
  radiation_packet_split_init(&split);

  double placed = 0.;
  double placed_far = 0.;
  for (int j = 0; j <= last_piece; j++) {
    float piece_energy[ISRF_OPERATOR_COUNT];
    float piece_photons[ISRF_OPERATOR_COUNT];
    const double share =
        cumulative_fraction[j] - (j > 0 ? cumulative_fraction[j - 1] : 0.);
    const int any = radiation_packet_split_next(&split, energy, photons, share,
                                                j == last_piece, piece_energy,
                                                piece_photons);

    if (!any) continue;
    radiation_packet_placed_add_piece(piece_energy, j, &placed, &placed_far);

    radiation_packet_diagnostic_placed(piece_energy, j, last, piece_end);

    const uint32_t piece_salt =
        salt ^ ((uint32_t)j * RADIATION_PACKET_HASH_MIX_2);

    struct radiation_packet_record piece;
    struct radiation_packet_cell cell;
    cell.width = far_width;
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      piece.energy[b] = piece_energy[b];
      piece.photons[b] = piece_photons[b];
    }

    if (j < RADIATION_PACKET_BINS) {
      const double stamp = fmin(last, piece_end[j]);
      radiation_packet_add_to_bin(
          slot, j, piece_energy, piece_photons,
          radiation_packet_round_down(piece_end[j] - stamp), piece_salt,
          known_step);
    } else if (j < n) {
      piece.first = fmax(first, piece_end[j - 1]);
      piece.last = fmin(last, piece_end[j]);
      cell.end = piece_end[j];
      radiation_packet_add_to_far(slot, j - RADIATION_PACKET_BINS, &piece,
                                  &cell, piece_salt, known_step, 0);
    } else {
      piece.first = fmax(first, piece_end[n - 1]);
      piece.last = last;
      cell.end = piece_end[n - 1];
      radiation_packet_add_to_far(slot, RADIATION_PACKET_FAR_CELLS - 1, &piece,
                                  &cell, piece_salt, known_step, is_negligible);
      radiation_packet_count_overflow();
    }
  }

  radiation_packet_placed_add_share(placing, placed, placed_far);
}

/*! The near and far lattices of a packet at one moment: the end of bin 0, the
    width of the near bins, the far scale and the ends of the far cells. */
struct radiation_packet_lattice {
  integertime_t first;
  integertime_t width;
  int scale;
  integertime_t far_end[RADIATION_PACKET_FAR_CELLS];
};

/**
 * @brief Save the lattices that the light of a packet waits on, before the
 * step of the packet changes.
 *
 * @param packet The packet of the particle.
 * @return The lattices.
 */
static struct radiation_packet_lattice radiation_packet_lattice_save(
    const struct feedback_isrf_packet_data *packet) {
  struct radiation_packet_lattice l;
  l.first = radiation_packet_bin_end(packet, 0);
  l.width = radiation_packet_step_width(packet);
  l.scale = packet->far_scale;
  for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
    l.far_end[c] = radiation_packet_far_end(packet, c);
  return l;
}

/**
 * @brief Energy below which light of a particle with a known step is
 * negligible.
 *
 * Negligible light is below `FLT_EPSILON` of all the light that waits in the
 * particle, summed over the slots, the bins, the cells and the bands, and of
 * the share about to be placed. It does not widen the far cells
 * (#radiation_packet_regrid), and when it lands beyond the last far cell it
 * does not move the time of the light there (#radiation_packet_place).
 *
 * @param packet The packet of the particle.
 * @param extra_energy Energy of a share about to be placed, or 0.
 */
static double radiation_packet_negligible_energy(
    const struct feedback_isrf_packet_data *packet, const double extra_energy) {
  double bulk = extra_energy;
  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++) {
    const struct feedback_isrf_packet_slot_data *slot = &packet->slot[s];
    if (!radiation_packet_slot_is_pending(slot)) continue;
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      for (int j = 0; j < RADIATION_PACKET_BINS; j++)
        bulk += fabs((double)slot->band[b].bin_energy[j]);
      for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
        bulk += fabs((double)slot->band[b].far_energy[c]);
    }
  }
  return (double)FLT_EPSILON * bulk;
}

/**
 * @brief Does the light of a bin or a cell count when the far cells are
 * fitted: is it not zero, and not negligible?
 *
 * @param energy Energy per band.
 * @param photons Photon number per band.
 * @param negligible_energy Energy below which light is negligible
 * (#radiation_packet_negligible_energy).
 */
static int radiation_packet_light_is_significant(
    const float energy[ISRF_OPERATOR_COUNT],
    const float photons[ISRF_OPERATOR_COUNT], const double negligible_energy) {
  float absolute_sum = 0.f;
  float absolute_energy = 0.f;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    absolute_sum += fabsf(energy[b]) + fabsf(photons[b]);
    absolute_energy += fabsf(energy[b]);
  }
  return absolute_sum != 0.f && (double)absolute_energy >= negligible_energy;
}

/**
 * @brief The latest arrival time of all the light that waits in a particle and
 * of a share about to be placed.
 *
 * @param packet The packet of the particle.
 * @param old The lattices that the waiting light is stored on.
 * @param extra_last Last arrival time of the share, or a negative value for
 * none.
 * @param extra_energy Energy of the share, summed over the bands.
 * @param negligible_energy Energy below which light is negligible
 * (#radiation_packet_negligible_energy).
 * @param known_step Does the particle have a known step?
 * @param pending (return) Is there any light, in the share or waiting?
 * @return The time, or a negative value if no light counts.
 */
static double radiation_packet_latest_waiting_arrival(
    const struct feedback_isrf_packet_data *packet,
    const struct radiation_packet_lattice *old, const double extra_last,
    const double extra_energy, const double negligible_energy,
    const int known_step, int *pending) {

  double need = extra_energy < negligible_energy ? -1. : extra_last;
  *pending = extra_last >= 0.;

  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++) {
    const struct feedback_isrf_packet_slot_data *slot = &packet->slot[s];
    if (!radiation_packet_slot_is_pending(slot)) continue;
    *pending = 1;

    for (int j = 0; j < RADIATION_PACKET_BINS; j++) {
      float energy[ISRF_OPERATOR_COUNT];
      float photons[ISRF_OPERATOR_COUNT];
      for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
        energy[b] = slot->band[b].bin_energy[j];
        photons[b] = slot->band[b].bin_photons[j];
      }
      if (radiation_packet_light_is_significant(energy, photons,
                                                negligible_energy))
        need = fmax(need, (double)(old->first + (integertime_t)j * old->width) -
                              (double)slot->bin_stamp_below_end[j]);
    }

    for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++) {
      float energy[ISRF_OPERATOR_COUNT];
      float photons[ISRF_OPERATOR_COUNT];
      for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
        energy[b] = slot->band[b].far_energy[c];
        photons[b] = slot->band[b].far_photons[c];
      }

      const double latest = (double)old->far_end[c] -
                            (double)radiation_packet_far_last_below(slot, c);

      /* Light that arrives after the end of the time line never arrives. */
      if (radiation_packet_light_is_significant(energy, photons,
                                                negligible_energy) &&
          !(known_step && latest >= (double)max_nr_timesteps))
        need = fmax(need, latest);
    }
  }

  return need;
}

/**
 * @brief Move the waiting light of a particle to the lattices of its new step
 * and, when needed, to another far scale.
 *
 * Call it after the step of the packet changed, or before placing a share that
 * arrives beyond the far cells (@p extra_last). The far scale becomes the
 * smallest at which all waiting light and the share fit. With a known step it
 * is at least #RADIATION_PACKET_FAR_SCALE, and negligible light (below
 * `FLT_EPSILON` of the waiting energy) or light past the time line cannot widen
 * the cells. Waiting light is never moved earlier.
 *
 * @param packet The packet of the particle.
 * @param old The previous lattices.
 * @param extra_last Last arrival time of a share about to be placed, or a
 * negative value for none.
 * @param extra_energy Energy of that share, summed over the bands.
 * @param salt Salt of the roundings (#radiation_packet_salt).
 */
static void radiation_packet_regrid(struct feedback_isrf_packet_data *packet,
                                    const struct radiation_packet_lattice *old,
                                    const double extra_last,
                                    const double extra_energy,
                                    const uint32_t salt) {

  const int n = RADIATION_PACKET_BINS;
  const integertime_t w = radiation_packet_step_width(packet);
  const integertime_t new_first = radiation_packet_bin_end(packet, 0);
  const int known_step = packet->step_ti > 0;
  const int limit = radiation_packet_far_scale_limit(w);

  /* Negligible light does not set the width of the cells of a known step. */
  const double negligible_energy =
      known_step ? radiation_packet_negligible_energy(packet, extra_energy)
                 : 0.;

  int pending;
  const double need = radiation_packet_latest_waiting_arrival(
      packet, old, extra_last, extra_energy, negligible_energy, known_step,
      &pending);

  const int base_scale =
      known_step ? min(RADIATION_PACKET_FAR_SCALE, limit) : 0;

  if (!pending) {
    packet->far_scale = base_scale;
    return;
  }

  /* The smallest far scale at which it fits. */
  int scale = base_scale;
  if (need > (double)radiation_packet_bin_end(packet, n - 1))
    while (scale < limit &&
           (double)radiation_packet_far_end_at(
               packet, scale, RADIATION_PACKET_FAR_CELLS - 1) < need)
      scale++;

  const int near_changed = new_first != old->first || w != old->width;
  const int far_changed =
      scale != old->scale || w != old->width ||
      radiation_packet_far_end_at(packet, scale, 0) != old->far_end[0];
  packet->far_scale = (unsigned char)scale;
  if (!near_changed && !far_changed) return;

  double piece_end[RADIATION_PACKET_PIECES];
  radiation_packet_piece_ends(packet, piece_end);
  const double far_width = (double)(w << scale);
  const double old_far_width = (double)(old->width << old->scale);

  /* A far lattice that only slides by one cell keeps the shaped cells whole. */
  const int slide = RADIATION_PACKET_FAR_CELLS > 1 && w == old->width &&
                    scale == old->scale &&
                    (double)old->far_end[1] == piece_end[RADIATION_PACKET_BINS];

  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++) {
    struct feedback_isrf_packet_slot_data *slot = &packet->slot[s];
    if (!radiation_packet_slot_is_pending(slot)) continue;

    struct radiation_packet_record rec[RADIATION_PACKET_RECORDS];
    int count = 0;
    if (near_changed)
      for (int j = 0; j < n; j++)
        if (radiation_packet_take_bin(
                slot, j, old->first + (integertime_t)j * old->width,
                &rec[count]))
          count++;

    if (far_changed)
      for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++) {
        if (slide && c > 0 && radiation_packet_far_has_shape(slot, c))
          radiation_packet_move_far(slot, c, c - 1);
        else
          count += radiation_packet_take_far(slot, c, old->far_end[c],
                                             old_far_width, &rec[count]);
      }

    radiation_packet_diagnostic_set_again(1);

    for (int i = 0; i < count; i++)
      radiation_packet_place(slot, piece_end, far_width, &rec[i],
                             radiation_packet_salt_index(salt, (uint32_t)i),
                             known_step, negligible_energy,
                             radiation_packet_placing_again);
    radiation_packet_diagnostic_set_again(0);
  }
}

/**
 * @brief Put a share into the arrival bins and cells of a slot.
 *
 * If the last light of the share is beyond the last far cell, the far cells
 * become wider until it fits (#radiation_packet_regrid), up to a limit. The
 * near bins never widen. The placing is #radiation_packet_place. Light does
 * not leave before it has arrived, except negligible light
 * (#radiation_packet_negligible_energy).
 *
 * The widening of the far cells, the negligible-light rule and the limit of the
 * far light are in theory/GEAR/Radiation/04_isrf_packet_transport.tex (the
 * paragraph on arrival bins and cells, and the limit on the far light at a slow
 * speed).
 *
 * @param packet The packet of the receiver.
 * @param slot The slot.
 * @param energy Energy of the share per band.
 * @param photons Photon number of the share per band.
 * @param first First arrival time of the share.
 * @param last Last arrival time of the share.
 * @param salt Salt of the share (#radiation_packet_share_salt).
 */
void radiation_packet_deposit(struct feedback_isrf_packet_data *packet,
                              struct feedback_isrf_packet_slot_data *slot,
                              const float energy[ISRF_OPERATOR_COUNT],
                              const float photons[ISRF_OPERATOR_COUNT],
                              const double first, const double last,
                              const uint32_t salt) {

  double piece_end[RADIATION_PACKET_PIECES];
  radiation_packet_piece_ends(packet, piece_end);
  const int known_step = packet->step_ti > 0;
  double energy_sum = 0.;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
    energy_sum += fabs((double)energy[b]);

  if (last < (double)max_nr_timesteps &&
      last > piece_end[RADIATION_PACKET_PIECES - 1] &&
      packet->far_scale < radiation_packet_far_scale_limit(
                              radiation_packet_step_width(packet))) {
    const struct radiation_packet_lattice old =
        radiation_packet_lattice_save(packet);

    radiation_packet_regrid(packet, &old, last, energy_sum, salt);

    if (packet->far_scale != old.scale) radiation_packet_count_coarsening();
    radiation_packet_piece_ends(packet, piece_end);
  }

  const double negligible_energy =
      known_step && last > piece_end[RADIATION_PACKET_PIECES - 1]
          ? radiation_packet_negligible_energy(packet, energy_sum)
          : 0.;
  const double far_width =
      (double)(radiation_packet_step_width(packet) << packet->far_scale);

  struct radiation_packet_record share;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    share.energy[b] = energy[b];
    share.photons[b] = photons[b];
  }
  share.first = first;
  share.last = last;

  radiation_packet_place(slot, piece_end, far_width, &share, salt, known_step,
                         negligible_energy,
                         known_step ? radiation_packet_placing_known_step
                                    : radiation_packet_placing_unknown_step);
}

/**
 * @brief Book the bands of a bucket whose whole photon number is below the
 * cutoff as absorbed, as the delivery does.
 *
 * @param energy (in/out) Energy of the bucket in a band.
 * @param photons (in/out) Photon number of the bucket in a band.
 * @param budget The budget of the band.
 */
static void radiation_packet_absorb_below_cutoff(
    float *energy, float *photons,
    struct feedback_isrf_packet_band_data *budget) {
  /* A negative value cannot be released either. */
  if ((*photons != 0.f || *energy != 0.f) &&
      *photons < RADIATION_PACKET_MIN_PHOTONS) {
    radiation_packet_budget_absorbed(budget, (double)*energy, (double)*photons);
    *energy = 0.f;
    *photons = 0.f;
  }
}

#ifdef SWIFT_DEBUG_CHECKS
/**
 * @brief Stop if the direction of a slot is outside its cell.
 *
 * A cell is convex, so the mean origin of its shares lies in it too. A
 * direction near a border may flip by rounding to float.
 *
 * @param slot The slot, after its merge.
 * @param slot_index Index of the slot.
 * @param frame Octant frame.
 */
static void radiation_packet_check_slot_direction(
    const struct feedback_isrf_packet_slot_data *slot, const int slot_index,
    const float frame[9]) {
  if (!(slot->origin_distance > 0.f)) return;

  if (radiation_packet_slot_border_distance(frame, slot->direction) >
          RADIATION_PACKET_BORDER_TOLERANCE &&
      radiation_packet_slot(frame, slot->direction) != slot_index)
    error("The direction of slot %d is in slot %d.", slot_index,
          radiation_packet_slot(frame, slot->direction));
}
#else
__attribute__((always_inline)) INLINE static void
radiation_packet_check_slot_direction(
    const struct feedback_isrf_packet_slot_data *slot, const int slot_index,
    const float frame[9]) {}
#endif

/**
 * @brief Set the origin and the direction of the held packet of a slot from
 * the weighted sum of the origin offsets.
 *
 * @param slot The slot.
 * @param offset (in, out) Sum of weight times offset of what was released, then
 * the mean offset.
 * @param released_weight Sum of the weights of what was released
 * (#radiation_packet_origin_weight).
 */
static void radiation_packet_set_origin(
    struct feedback_isrf_packet_slot_data *slot, double offset[3],
    const double released_weight) {
  for (int k = 0; k < 3; k++) offset[k] /= released_weight;

  const double d = sqrt(offset[0] * offset[0] + offset[1] * offset[1] +
                        offset[2] * offset[2]);

  slot->origin_distance = (float)d;

  if (d > 0.0) {
    for (int k = 0; k < 3; k++) slot->direction[k] = (float)(-offset[k] / d);
  } else {
    /* Mean origin on the particle: any direction is as good. It can lie
       outside the cell of the slot, which is harmless: shares are binned by
       their own geometry. */
    slot->direction[0] = 0.f;
    slot->direction[1] = 0.f;
    slot->direction[2] = 1.f;
  }
}

/*! Relative distance below the shielding factor at column 0 within which the
    harmonic factor of merged light counts as clear light. A column of that
    factor is below about 1e10 cm^-2. */
#define RADIATION_PACKET_LINE_CLEAR_TOLERANCE 1e-6

/**
 * @brief The H2 line state of a slot before a merge, from which
 * #radiation_packet_line_end sets the held and the waiting state after it.
 */
struct radiation_packet_line_state {

  /*! LW energy that waits in the slot. */
  double waiting;

  /*! LW energy that the slot holds. */
  double held;

  /*! Dissociating energy that the slot holds. */
  double held_dissociating;

  /*! Dissociating energy over the shielding factor of its column, of the held
      light, in the fit of the merging particle. */
  double held_over_factor;

  /*! Dissociating energy times velocity shift of the held light. */
  double held_shift;

  /*! Dissociating energy that waits in the slot. */
  double waiting_dissociating;

  /*! Dissociating energy over the shielding factor of its column, of the
      waiting light. */
  double waiting_over_factor;

  /*! Dissociating energy times velocity shift of the waiting light. */
  double waiting_shift;

  /*! Column of the held light before the merge, in cm^-2. */
  double held_column;

  /*! Is the sum over the factor of the held or the waiting light saturated
      at the largest float? */
  int saturated;
};

/**
 * @brief LW energy that waits in a slot: the near bins and the far cells or
 * the reservoir.
 *
 * @param slot The slot.
 * @param constants The #radiation_packet_constants.
 * @return The LW energy that waits in the slot.
 */
static double radiation_packet_waiting_LW_energy(
    const struct feedback_isrf_packet_slot_data *slot,
    const struct radiation_packet_constants *constants) {
  const struct feedback_isrf_packet_slot_band_data *band =
      &slot->band[ISRF_OPERATOR_LW];
  double waiting = 0.;
  for (int j = 0; j < RADIATION_PACKET_BINS; j++)
    waiting += (double)band->bin_energy[j];
  if (constants->light_speed_limited) {
    for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
      waiting += (double)band->far_energy[c];
  } else {
    waiting += (double)band->reservoir_energy;
  }
  return waiting;
}

/**
 * @brief H2 column whose shielding factor is the ratio of a dissociating
 * energy to its sum over the factor, in the fit of a particle: the column of
 * merged light whose factor is the harmonic mean of the factors of its parts.
 *
 * A ratio within float rounding of the factor at column 0 gives column 0, so
 * clear light keeps no column and needs no inverse. Without a line width the
 * light counts as clear light and the column is 0.
 *
 * @param dissociating The dissociating energy, positive.
 * @param over_factor Its sum over the factor, not saturated. A sum of exactly 0
 * is a float sum that flushed and is read as the smallest normal float: one
 * flushed share gets a column at least its own, several in one slot get less.
 * @param alpha Exponent of the fit.
 * @param b5 Thermal line width of H2 of the fit in km/s.
 * @param N_guess First guess of the column in cm^-2, or 0 for none.
 * @return The column in cm^-2.
 */
static double radiation_packet_line_harmonic_column(const double dissociating,
                                                    double over_factor,
                                                    const double alpha,
                                                    const double b5,
                                                    const double N_guess) {
  if (!(b5 > 0.)) return 0.;
  /* A sum of 0 means a flushed float sum: the column cannot be recovered. */
  if (!(over_factor > 0.)) over_factor = FLT_MIN;
  const double shielding_factor = dissociating / over_factor;
  if (shielding_factor >= radiation_h2_shielding_factor_at_zero() *
                              (1. - RADIATION_PACKET_LINE_CLEAR_TOLERANCE))
    return 0.;
  return radiation_h2_shielding_inverse_from(shielding_factor, alpha, b5,
                                             N_guess);
}

/**
 * @brief Record the H2 line state of a slot before its merge.
 *
 * @param slot The slot.
 * @param fd The feedback data of the merging particle, whose fit is used.
 * @param constants The #radiation_packet_constants.
 * @param st (return) The state.
 */
static void radiation_packet_line_begin(
    const struct feedback_isrf_packet_slot_data *slot,
    const struct feedback_part_data *fd,
    const struct radiation_packet_constants *constants,
    struct radiation_packet_line_state *st) {
  st->waiting = radiation_packet_waiting_LW_energy(slot, constants);
  st->held = (double)slot->band[ISRF_OPERATOR_LW].energy;
  st->held_dissociating = st->held * (double)slot->H2_transmission;
  st->held_column = slot->H2_column;
  st->held_over_factor = 0.;
  if (st->held_dissociating > 0.) {
    const double b5 = fd->H2_line_width_km_s;
    const double shielding_factor =
        b5 > 0. && st->held_column > 0.
            ? radiation_h2_shielding_factor(st->held_column,
                                            fd->H2_shielding_exponent, b5)
            : radiation_h2_shielding_factor_at_zero();
    st->held_over_factor = st->held_dissociating / shielding_factor;
  }
  st->held_shift = st->held_dissociating * (double)slot->H2_velocity_shift;
  st->waiting_dissociating = slot->H2_waiting_dissociating_energy;
  st->waiting_over_factor = slot->H2_waiting_energy_over_factor;
  st->waiting_shift = slot->H2_waiting_velocity_sum;
  st->saturated = !(slot->H2_waiting_energy_over_factor < FLT_MAX) ||
                  !(st->held_over_factor < (double)FLT_MAX);
}

/**
 * @brief Set the held and the waiting H2 line state of a slot after its merge.
 *
 * The waiting light keeps its mean transmission, its mean inverse factor and
 * its shift whether the merge releases it or drops it below the photon cutoff:
 * its three sums leave in the share of the LW energy that leaves. The held
 * light takes the dissociating energy of what was released, so its
 * transmission is the dissociating over the LW energy, at most
 * #radiation_packet_constants.LW_dissociating_factor_max. Its column
 * is the one whose factor is the harmonic mean of the factors of the merged
 * light, weighted by the dissociating energy
 * (#radiation_packet_line_harmonic_column). A saturated sum gives the column
 * cap, and held light with nothing released keeps its column.
 *
 * @param slot The slot.
 * @param fd The feedback data of the merging particle, whose fit is used.
 * @param constants The #radiation_packet_constants.
 * @param st The state before the merge.
 */
static void radiation_packet_line_end(
    struct feedback_isrf_packet_slot_data *slot,
    const struct feedback_part_data *fd,
    const struct radiation_packet_constants *constants,
    const struct radiation_packet_line_state *st) {

  const double left = radiation_packet_waiting_LW_energy(slot, constants);
  const double energy = (double)slot->band[ISRF_OPERATOR_LW].energy;

  double released_share = 0.;
  double left_share = 0.;
  if (st->waiting > 0.) {
    double released = energy - st->held;
    if (released < 0.) released = 0.;
    released_share = fmin(1., released / st->waiting);
    left_share = fmin(1., left / st->waiting);
  }
  const double released_waiting = st->waiting_dissociating * released_share;
  const double released_dissociating = st->held_dissociating + released_waiting;
  const double released_over_factor =
      st->held_over_factor + st->waiting_over_factor * released_share;
  const double released_shift =
      st->held_shift + st->waiting_shift * released_share;

  if (left > 0.) {
    slot->H2_waiting_dissociating_energy =
        st->waiting_dissociating * left_share;
    slot->H2_waiting_energy_over_factor =
        st->saturated ? FLT_MAX
                      : radiation_packet_add_saturated(
                            0.f, st->waiting_over_factor * left_share);
    slot->H2_waiting_velocity_sum = st->waiting_shift * left_share;
  } else {
    slot->H2_waiting_dissociating_energy = 0.;
    slot->H2_waiting_energy_over_factor = 0.f;
    slot->H2_waiting_velocity_sum = 0.;
  }

  double transmission = 1.;
  double column = 0.;
  double velocity_shift = 0.;
  if (energy > 0.) {
    transmission = released_dissociating / energy;
    if (!(transmission > 0.)) transmission = 0.;
    if (transmission > (double)constants->LW_dissociating_factor_max)
      transmission = (double)constants->LW_dissociating_factor_max;
    if (!(released_dissociating > 0.)) {
      column = RADIATION_H2_SHIELDING_COLUMN_CAP_CM2;
    } else {
      velocity_shift = released_shift / released_dissociating;
      if (!(released_waiting > 0.))
        column = st->held_column;
      else if (st->saturated || !(released_over_factor < (double)FLT_MAX))
        column = RADIATION_H2_SHIELDING_COLUMN_CAP_CM2;
      else
        column = radiation_packet_line_harmonic_column(
            released_dissociating, released_over_factor,
            fd->H2_shielding_exponent, fd->H2_line_width_km_s, st->held_column);
    }
  }
  slot->H2_transmission = (float)transmission;
  slot->H2_column = (float)column;
  slot->H2_velocity_shift = (float)velocity_shift;
}

/**
 * @brief Move the sum over the factor of the light that waits in each slot of
 * a particle from its old fit to its new one: the column of the waiting light
 * in the old fit (#radiation_packet_line_harmonic_column) gives the sum in the
 * new.
 *
 * Exact for waiting light of one column. A saturated sum stays saturated, and
 * clear waiting light keeps its sum.
 *
 * @param p The particle, with its new fit.
 * @param old_alpha Exponent of the old fit.
 * @param old_b5 Thermal line width of H2 of the old fit in km/s.
 */
void radiation_packet_line_refit(struct part *p, const float old_alpha,
                                 const float old_b5) {
  const struct feedback_part_data *fd = &p->feedback_data;
  const double alpha = fd->H2_shielding_exponent;
  const double b5 = fd->H2_line_width_km_s;
  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++) {
    struct feedback_isrf_packet_slot_data *slot =
        &p->feedback_data.isrf_packet.slot[s];
    const double A = slot->H2_waiting_dissociating_energy;
    const double B = slot->H2_waiting_energy_over_factor;
    if (!(A > 0.) || !(B > 0.) || !(B < (double)FLT_MAX)) continue;
    const double column =
        radiation_packet_line_harmonic_column(A, B, old_alpha, old_b5, 0.);
    if (!(column > 0.)) continue;
    const double shielding_factor =
        b5 > 0. ? radiation_h2_shielding_factor(column, alpha, b5)
                : radiation_h2_shielding_factor_at_zero();
    slot->H2_waiting_energy_over_factor =
        radiation_packet_add_saturated(0.f, A / shielding_factor);
  }
}

/**
 * @brief Start of an active step without a speed limit, for one slot: the
 * the arrived light and the due part of the reservoir become the held packet.
 *
 * The origin is the LW-weighted mean of the arriving origins. The reservoir
 * releases `dt / t_rem`, measured from the last merge, which can lie before the
 * start of the time bin after a cut step. A share with `n dt` to run thus gives
 * `1/n` of itself to each of `n` merges. Without a speed limit every share
 * arrives in bin 0, the arrived light.
 *
 * @param slot The slot.
 * @param ti_current Time of the merge, the end of the particle's last step.
 * @param ti_begin Time of the previous merge, the start of the light held now.
 * @param time_base Physical length of one integer time step. Under cosmology
 * it is a step in `ln a`, so @p cosmo is used instead.
 * @param cosmo The cosmological model, or NULL in a static box.
 * @param salt Salt of the roundings of the slot (#radiation_packet_salt).
 */
static void radiation_packet_merge_slot_unlimited(
    struct feedback_isrf_packet_slot_data *slot, const integertime_t ti_current,
    const integertime_t ti_begin, const double time_base,
    const struct cosmology *cosmo, const uint32_t salt) {

  float release = 1.f;
  if (slot->reservoir_end_ti > ti_current) {
    const integertime_t ti_since_merge = ti_current - ti_begin;
    double t_rem;
    double dt;
    if (cosmo != NULL) {
      t_rem = cosmology_get_delta_time(cosmo, ti_begin, slot->reservoir_end_ti);
      dt = cosmology_get_delta_time(cosmo, ti_begin, ti_current);
    } else {
      t_rem = (double)(slot->reservoir_end_ti - ti_begin) * time_base;
      dt = (double)ti_since_merge * time_base;
    }

    if (t_rem > dt) release = (float)(dt / t_rem);
  }

  /* One decision for every band and the origin sum: a part below the photon
     cutoff releases the whole reservoir, and its origin sum with it. */
  int partial = release < 1.f;
  for (int b = 0; b < ISRF_OPERATOR_COUNT && partial; b++) {
    const float res_photons = slot->band[b].reservoir_photons;
    if (res_photons > 0.f &&
        res_photons * release < RADIATION_PACKET_MIN_PHOTONS)
      partial = 0;
  }

  double released_weight = 0.0;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
    float res_energy = band->reservoir_energy;
    float res_photons = band->reservoir_photons;
    if (partial) {
      res_energy *= release;
      res_photons *= release;
      band->reservoir_energy -= res_energy;
      band->reservoir_photons -= res_photons;
    } else {
      band->reservoir_energy = 0.f;
      band->reservoir_photons = 0.f;
    }

    /* Added, not assigned: a packet still held would otherwise be lost. */
    const float arriving =
        radiation_packet_add_stochastic(band->bin_energy[0], res_energy, salt);
    band->energy =
        radiation_packet_add_stochastic(band->energy, arriving, salt);
    band->photons = radiation_packet_add_stochastic(
        band->photons,
        radiation_packet_add_stochastic(band->bin_photons[0], res_photons,
                                        salt),
        salt);

    band->bin_energy[0] = 0.f;
    band->bin_photons[0] = 0.f;
    released_weight += radiation_packet_origin_weight(b, (double)arriving);
  }

  /* Double: the product of a share near the transmission cutoff with a small
     offset component is below FLT_MIN and would flush to zero. */
  double offset[3];
  for (int k = 0; k < 3; k++) {
    double res_offset = slot->reservoir_origin_offset[k];
    if (partial) {
      res_offset *= (double)release;
      slot->reservoir_origin_offset[k] -= res_offset;
    } else {
      slot->reservoir_origin_offset[k] = 0.0;
    }

    offset[k] = slot->arrived_origin_offset[k] + res_offset;
    slot->arrived_origin_offset[k] = 0.0;
  }

  if (!(released_weight > 0.0)) return;
  radiation_packet_set_origin(slot, offset, released_weight);
}

/**
 * @brief Far cell of a slot at the start of an active step with a speed
 * limit: release the part of its light that has arrived to the held packet.
 *
 * A far cell that holds one share releases the fraction of it that has
 * arrived, as the light arrives evenly. A far cell that holds several shares,
 * or any far cell once the particle has a known step, releases all of it at
 * its stored latest time (#radiation_packet_add_to_far).
 *
 * @param slot The slot.
 * @param budget The budget of the particle, per band.
 * @param c The far cell.
 * @param far_end End of the far cell on the previous lattice.
 * @param old_width Width of the near bins of the previous step.
 * @param now Time of the merge.
 * @param salt Salt of the roundings (#radiation_packet_salt).
 * @param released_weight (in, out) Weight of the light released to the held
 * packet, summed (#radiation_packet_origin_weight).
 */
static void radiation_packet_release_far_cell(
    struct feedback_isrf_packet_slot_data *slot,
    struct feedback_isrf_packet_band_data budget[ISRF_OPERATOR_COUNT],
    const int c, const integertime_t far_end, const integertime_t old_width,
    const double now, const uint32_t salt, double *released_weight) {

  float cell_total = 0.f;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
    cell_total += slot->band[b].far_energy[c];
  if (!(cell_total > 0.f)) return;

  const double end = (double)far_end;
  const float last_below = radiation_packet_far_last_below(slot, c);
  const double last = radiation_packet_time_below_end(end, last_below);
  const int single = radiation_packet_far_has_interval(slot, c);
  const double first = single
                           ? radiation_packet_time_below_end(
                                 end, slot->far_first_below[c].time_below_end)
                           : last;
  if (last_below >= 0.f && now >= end && now < last)
    radiation_packet_diagnostic(radiation_packet_diagnostic_past_end_due,
                                (double)cell_total);

  double elapsed_fraction = 0.;
  if (now >= last)
    elapsed_fraction = 1.;
  else if (single && last > first && now > first)
    elapsed_fraction = (now - first) / (last - first);

  double f_b[ISRF_OPERATOR_COUNT];
  int all = 1;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
    double fb = elapsed_fraction;
    const double cell_photons = (double)band->far_photons[c];
    /* A part below the cutoff waits. A remainder below the cutoff is
       absorbed with the release, as it cannot be kept. The part that
       leaves is rounded down, so that it is never above the part due. */
    if (cell_photons > 0. && fb < 1.) {
      if (cell_photons * fb < (double)RADIATION_PACKET_MIN_PHOTONS)
        fb = 0.;
      else if (cell_photons * (1. - fb) <
               (double)RADIATION_PACKET_MIN_PHOTONS) {
        radiation_packet_budget_absorbed(
            &budget[b], (double)band->far_energy[c] * (1. - fb),
            cell_photons * (1. - fb));
        fb = 1.;
        band->far_energy[c] = radiation_packet_round_down(
            (double)band->far_energy[c] * elapsed_fraction);
        band->far_photons[c] =
            radiation_packet_round_down(cell_photons * elapsed_fraction);
      }
    }

    f_b[b] = fb;
    if (fb < 1.) all = 0;
  }

  double cell_weight = 0.0;
  double cell_energy = 0.0;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
    float re = band->far_energy[c];
    float rp = band->far_photons[c];
    if (f_b[b] < 1.) {
      re = radiation_packet_round_down((double)re * f_b[b]);
      rp = radiation_packet_round_down((double)rp * f_b[b]);
    }

    band->far_energy[c] -= re;
    band->far_photons[c] -= rp;

    const uint32_t cell_salt = radiation_packet_salt_index(
        salt, (uint32_t)(c + RADIATION_PACKET_BINS));
    band->energy = radiation_packet_add_stochastic(band->energy, re, cell_salt);
    band->photons =
        radiation_packet_add_stochastic(band->photons, rp, cell_salt);
    cell_weight += radiation_packet_origin_weight(b, (double)re);
    cell_energy += (double)re;
  }

  if (cell_weight > 0.0) {
    *released_weight += cell_weight;
    if (last_below < 0.f)
      radiation_packet_diagnostic_released(cell_energy, now, end, old_width);
  }

  if (all) {
    slot->far_first_below[c].time_below_end = 0.f;
    slot->far_last_below[c].time_below_end = 0.f;
  } else if (single && elapsed_fraction > 0.) {
    /* What is left arrives evenly from now to the same end. */
    slot->far_first_below[c].time_below_end =
        radiation_packet_round_down(end - now);
  }
}

/**
 * @brief Origin weight of all the light that waits in a slot, in the near bins
 * and the far cells of every band.
 *
 * @param slot The slot.
 */
static double radiation_packet_waiting_weight(
    const struct feedback_isrf_packet_slot_data *slot) {

  double weight = 0.;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    for (int j = 0; j < RADIATION_PACKET_BINS; j++)
      weight += radiation_packet_origin_weight(
          b, (double)slot->band[b].bin_energy[j]);
    for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
      weight += radiation_packet_origin_weight(
          b, (double)slot->band[b].far_energy[c]);
  }
  return weight;
}

/**
 * @brief Start of an active step with a speed limit, for one slot: the near
 * bins that have ended and the part of the far cells that has arrived become
 * the held packet.
 *
 * A bin is released whole at the first merge at or after its end. The held
 * packet leaves at the merge time: a stamp taken from its content would let the
 * light of one source delay that of another in the same slot. Its origin is the
 * mean origin of everything that waited in the slot.
 *
 * @param slot The slot.
 * @param budget The budget of the particle, per band.
 * @param old The lattices of the previous step.
 * @param ti_current Time of the merge, the end of the particle's last step.
 * @param salt Salt of the roundings of the slot (#radiation_packet_salt).
 */
static void radiation_packet_merge_slot_limited(
    struct feedback_isrf_packet_slot_data *slot,
    struct feedback_isrf_packet_band_data budget[ISRF_OPERATOR_COUNT],
    const struct radiation_packet_lattice *old, const integertime_t ti_current,
    const uint32_t salt) {

  const int n = RADIATION_PACKET_BINS;
  const double now = (double)ti_current;

  /* The arrived origin sum holds the weight of all the light that waits, so the
     weight is counted before any of it is absorbed. A band whose whole bin or
     cell is below the cutoff is absorbed before anything else. */
  const double pending_weight = radiation_packet_waiting_weight(slot);
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
    for (int j = 0; j < n; j++)
      radiation_packet_absorb_below_cutoff(&band->bin_energy[j],
                                           &band->bin_photons[j], &budget[b]);
    for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
      radiation_packet_absorb_below_cutoff(&band->far_energy[c],
                                           &band->far_photons[c], &budget[b]);
  }

  double released_weight = 0.0;

  /* The near bins that have ended. */
  for (int j = 0; j < n; j++) {
    const integertime_t end = old->first + (integertime_t)j * old->width;
    if (end > ti_current) continue;

    double weight = 0.0;
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
      const uint32_t bin_salt = radiation_packet_salt_index(salt, (uint32_t)j) ^
                                ((uint32_t)b * RADIATION_PACKET_HASH_MIX_1);
      band->energy = radiation_packet_add_stochastic(
          band->energy, band->bin_energy[j], bin_salt);
      band->photons = radiation_packet_add_stochastic(
          band->photons, band->bin_photons[j], bin_salt);
      weight += radiation_packet_origin_weight(b, (double)band->bin_energy[j]);
      band->bin_energy[j] = 0.f;
      band->bin_photons[j] = 0.f;
    }

    if (weight > 0.0) released_weight += weight;
  }

  /* The far cells. */
  for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
    radiation_packet_release_far_cell(slot, budget, c, old->far_end[c],
                                      old->width, now, salt, &released_weight);

  const double left_weight = radiation_packet_waiting_weight(slot);

  /* Origin: the mean origin of everything that waited. The rest of the sum is
     scaled, not formed by subtraction: when nearly all the light leaves, the
     difference would keep only the rounding of the sum, in any direction. */
  double offset[3] = {0., 0., 0.};
  if (pending_weight > 0.) {
    const double released_fraction = fmin(1., released_weight / pending_weight);
    const double kept_fraction = left_weight / pending_weight;
    for (int k = 0; k < 3; k++) {
      offset[k] = slot->arrived_origin_offset[k] * released_fraction;
      slot->arrived_origin_offset[k] *= kept_fraction;
    }
  }

  if (!(left_weight > 0.))
    for (int k = 0; k < 3; k++) slot->arrived_origin_offset[k] = 0.0;

  if (!(released_weight > 0.0)) return;
  radiation_packet_set_origin(slot, offset, released_weight);
}

#ifdef SWIFT_DEBUG_CHECKS_ISRF
/**
 * @brief Count the light that waits in a particle at its merge, in the near
 * bins, the far cells, and the last far cell without an arrival time.
 *
 * @param packet The packet.
 * @param old_width Width of the near bins before the merge.
 * @param old_scale Far scale before the merge.
 */
static void radiation_packet_diagnostic_waiting(
    const struct feedback_isrf_packet_data *packet,
    const integertime_t old_width, const int old_scale) {
  double far = 0.;
  double near = 0.;
  double overflow_energy = 0.;
  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++)
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      for (int j = 0; j < RADIATION_PACKET_BINS; j++)
        near += (double)packet->slot[s].band[b].bin_energy[j];
      for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++) {
        far += (double)packet->slot[s].band[b].far_energy[c];
        if (radiation_packet_far_last_below(&packet->slot[s], c) < 0.f)
          overflow_energy += (double)packet->slot[s].band[b].far_energy[c];
      }
    }
  if (near > 0.)
    radiation_packet_diagnostic(radiation_packet_diagnostic_near_waiting, near);
  if (far > 0.)
    radiation_packet_diagnostic(radiation_packet_diagnostic_far_waiting, far);
  if (overflow_energy > 0.)
    radiation_packet_diagnostic(radiation_packet_diagnostic_overflow_waiting,
                                overflow_energy);
  if (far > 0. && old_scale >= radiation_packet_far_scale_limit(old_width))
    radiation_packet_diagnostic(radiation_packet_diagnostic_scale_at_limit,
                                far);
}
#else
INLINE static void radiation_packet_diagnostic_waiting(
    const struct feedback_isrf_packet_data *packet,
    const integertime_t old_width, const int old_scale) {}
#endif

/**
 * @brief Start of an active step: in every slot, the arrival bins that have
 * ended and the due part of the far cells or the reservoir become the held
 * packet.
 *
 * Each share was binned into its slot on arrival, so nothing merges across
 * slots. With a speed limit what still waits moves to the lattices of the new
 * step.
 *
 * @param p The particle, active.
 * @param ti_current Time of the merge, the end of the particle's last step.
 * @param ti_step Length of the particle's last step. It stands in for the next
 * step in `step_end_ti`. The release of the reservoir counts from the previous
 * merge, which is earlier than `ti_current - ti_step` after a cut step.
 * @param time_base Physical length of one integer time step. Under cosmology
 * it is a step in `ln a`, so @p cosmo is used instead.
 * @param cosmo The cosmological model, or NULL in a static box.
 * @param constants The #radiation_packet_constants.
 */
void radiation_packet_merge(
    struct part *p, const integertime_t ti_current, const integertime_t ti_step,
    const double time_base, const struct cosmology *cosmo,
    const struct radiation_packet_constants *constants) {

  struct feedback_isrf_packet_data *packet = &p->feedback_data.isrf_packet;
  const uint32_t salt = radiation_packet_salt(p->id, ti_current);

  radiation_packet_check_occupied(packet, p->id);
#ifdef SWIFT_DEBUG_CHECKS
  if (!radiation_packet_is_empty(packet))
    error("Particle %lld still holds a packet at its merge.", p->id);
#endif

  /* The last merge, read before the step fields are overwritten. It lies
     before the start of the time bin when a cut shortened the step. */
  integertime_t ti_last_merge = ti_current - ti_step;
  if (packet->has_merged_step)
    ti_last_merge = min(ti_last_merge, packet->step_end_ti - packet->step_ti);

  if (ti_step > 0) packet->has_merged_step = 1;

  const int with_dissociating =
      feedback_part_tracks_LW_dissociating(&p->feedback_data);

  if (!constants->light_speed_limited) {
    packet->step_end_ti = ti_current + ti_step;
    packet->step_ti = ti_step;

    for (int s = 0; s < RADIATION_PACKET_SLOTS; s++) {
      struct radiation_packet_line_state line;
      if (with_dissociating)
        radiation_packet_line_begin(&packet->slot[s], &p->feedback_data,
                                    constants, &line);

      radiation_packet_merge_slot_unlimited(
          &packet->slot[s], ti_current, ti_last_merge, time_base, cosmo,
          radiation_packet_salt_index(salt, (uint32_t)s));
      radiation_packet_check_slot_direction(&packet->slot[s], s,
                                            constants->octant_frame);

      if (with_dissociating)
        radiation_packet_line_end(&packet->slot[s], &p->feedback_data,
                                  constants, &line);
    }

    radiation_packet_refresh_occupied(packet);
    return;
  }

  const struct radiation_packet_lattice old =
      radiation_packet_lattice_save(packet);

  radiation_packet_diagnostic_waiting(packet, old.width, old.scale);

  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++) {
    struct radiation_packet_line_state line;
    if (with_dissociating)
      radiation_packet_line_begin(&packet->slot[s], &p->feedback_data,
                                  constants, &line);

    radiation_packet_merge_slot_limited(
        &packet->slot[s], packet->band, &old, ti_current,
        radiation_packet_salt_index(salt, (uint32_t)s));
    radiation_packet_check_slot_direction(&packet->slot[s], s,
                                          constants->octant_frame);

    if (with_dissociating)
      radiation_packet_line_end(&packet->slot[s], &p->feedback_data, constants,
                                &line);
  }

  packet->step_end_ti = ti_current + ti_step;
  packet->step_ti = ti_step;
  radiation_packet_regrid(packet, &old, -1., 0., salt);

  radiation_packet_refresh_occupied(packet);
}

/**
 * @brief Give the lattices of its first step to a particle that is inactive
 * before its first merge.
 *
 * Light that arrives before the step is known waits in the far cells of a
 * one-tick lattice until the first merge. It moves to the lattices of the step
 * here instead, at the drift of the first step. Without a speed limit nothing
 * is done.
 *
 * @param p The particle, not active, with its time bin set.
 * @param ti_current Current integer time.
 * @param ti_step Length of the current step of the particle.
 * @param ti_end End of the current step of the particle.
 * @param constants The #radiation_packet_constants.
 */
void radiation_packet_set_first_step(
    struct part *p, const integertime_t ti_current, const integertime_t ti_step,
    const integertime_t ti_end,
    const struct radiation_packet_constants *constants) {

  struct feedback_isrf_packet_data *packet = &p->feedback_data.isrf_packet;
  if (!constants->light_speed_limited || packet->step_ti > 0 || ti_step <= 0)
    return;

  const struct radiation_packet_lattice old =
      radiation_packet_lattice_save(packet);

  packet->step_end_ti = ti_end;
  packet->step_ti = ti_step;
  radiation_packet_regrid(packet, &old, -1., 0.,
                          radiation_packet_salt(p->id, ti_current));
  radiation_packet_refresh_occupied(packet);
}
