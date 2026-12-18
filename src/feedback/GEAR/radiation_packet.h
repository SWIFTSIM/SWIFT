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
#ifndef SWIFT_RADIATION_PACKET_GEAR_H
#define SWIFT_RADIATION_PACKET_GEAR_H

/**
 * @file src/feedback/GEAR/radiation_packet.h
 * @brief Packet transport of the ISRF bands: each active gas particle hands
 * its packet to its downstream neighbours, once per own step.
 *
 * The gradient loop sums the transmission weights `S` of the sender, the force
 * loop books the share `w/S` into each receiver. Both call
 * #radiation_packet_transmission_weight, so the shares sum to 1 up to
 * rounding. The rank that owns the receiver books each share, once.
 */

#include "cosmology.h"
#include "error.h"
#include "hydro.h"
#include "inline.h"
#include "kernel_hydro.h"
#include "part.h"
#include "radiation_h2_shielding.h"
#include "star_gas_weights.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#ifdef SWIFT_DEBUG_CHECKS
#include "atomic.h"
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF

/*! Cosine below which the transmission weight is exactly zero. */
#define RADIATION_PACKET_MU_MIN 1e-3f

/*! Tolerance on the squared norm of the octant frame, which is 3 for a rotation
    matrix. An unset frame (norm 0) is far outside it. */
#define RADIATION_PACKET_FRAME_NORM_TOLERANCE 1e-3f

/*! Largest factor on the arrival delay of a receiver that moves away from the
    sender, see #radiation_packet_arrival_delay_receding. */
#define RADIATION_PACKET_RECEDING_MAX_FACTOR 100.

/*! Optical depth above which a share is fully absorbed. */
#define RADIATION_PACKET_MAX_OPTICAL_DEPTH 80.f

/*! Photon number (as `N E_lo`) below which a share is booked as absorbed:
    near the float minimum 1.2e-38 the number would flush to zero before the
   energy and the mean photon energy would leave the band. */
#define RADIATION_PACKET_MIN_PHOTONS 1e-35f

/*! Clip of the difference of the log H2 transmission of a neighbour from that
    of the particle in the log-mean transmission input
    (#radiation_dissociating_input_log_mean_transmission). A neighbour more
    than a factor exp(3) = 20 away in transmission counts as exactly that far.
 */
#define RADIATION_PACKET_LN_TRANSMISSION_CLIP 3.f

/*! Natural log stored for an H2 transmission of 0 (#LW_ln_transmission). Above
    the log of the smallest normal double, so that its exponential is a double
    that does not flush. */
#define RADIATION_PACKET_LN_TRANSMISSION_FLOOR (-700.)

/*! Relative cut of both radii of the reach of a sender for narrow cell frames
   (#radiation_packet_in_reach). About 100 float ulp of the square distance. A
   wider frame adds the rounding of its positions
   (#radiation_packet_reach_guard). */
#define RADIATION_PACKET_REACH_GUARD 1e-5f

/*! Relative error of `r2` at the radius per unit of `S`, the sum of the two
    frame positions in supports of the radius: `sqrt(3) 2^-23 = 2.07e-7`,
    rounded up. */
#define RADIATION_PACKET_REACH_GUARD_PER_SUPPORT 2.1e-7f

/*! Largest sum of the two frame positions of a pair along an axis, in cell
    widths: at most 2 and 1 widths from the corner of the cell, plus the sum of
    the two drifts since the rebuild, which the rebuild criterion limits to 1
    width minus the radius (`4 W - R` in all). The bound needs a hydro pair task
    to limit the drift of a cell: a gas cell whose 26 neighbours are all empty
    has none, so the bound has no guarantee there (rare). */
#define RADIATION_PACKET_FRAME_WIDTHS 4.f

/*! Parts of the reach of a sender: its own kernel support, the rest of the
    kernel support of an active receiver, or both. */
#define RADIATION_PACKET_REACH_INNER 0
#define RADIATION_PACKET_REACH_OUTER 1
#define RADIATION_PACKET_REACH_ALL 2

/*! Distance over the star's kernel support below which a gas particle
    receives the star's light. */
#define RADIATION_PACKET_EMISSION_EDGE STAR_GAS_WEIGHT_EDGE

/*! Odd multipliers of the integer hashes of the stochastic rounding: the
    golden-ratio constant that spreads an index, two constants that mix the
    bits of the final hash and one that weights the salt. */
#define RADIATION_PACKET_HASH_GOLDEN 0x9e3779b9u
#define RADIATION_PACKET_HASH_MIX_1 0x85ebca6bu
#define RADIATION_PACKET_HASH_MIX_2 0xc2b2ae35u
#define RADIATION_PACKET_HASH_SALT 0x85ebca77u

/**
 * @brief Add to the cumulative absorbed budget of a band. Does nothing without
 * SWIFT_DEBUG_CHECKS_ISRF.
 *
 * @param l The band of the particle's budget.
 * @param energy Absorbed energy.
 * @param photons Absorbed photon number, as `N E_lo`.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_budget_absorbed(struct feedback_isrf_packet_band_data *l,
                                 const double energy, const double photons) {
#ifdef SWIFT_DEBUG_CHECKS_ISRF
  l->absorbed_energy += energy;
  l->absorbed_photons += photons;
#endif
}

/**
 * @brief Add to the cumulative escaped budget of a band, see
 * #radiation_packet_budget_absorbed.
 *
 * @param l The band of the particle's budget.
 * @param energy Escaped energy.
 * @param photons Escaped photon number, as `N E_lo`.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_budget_escaped(struct feedback_isrf_packet_band_data *l,
                                const double energy, const double photons) {
#ifdef SWIFT_DEBUG_CHECKS_ISRF
  l->escaped_energy += energy;
  l->escaped_photons += photons;
#endif
}

/**
 * @brief Add to the cumulative redshifted budget of a band, see
 * #radiation_packet_budget_absorbed.
 *
 * @param l The band of the particle's budget.
 * @param energy Energy removed by the expansion.
 * @param photons Photon number removed by the expansion, as `N E_lo`.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_budget_redshifted(struct feedback_isrf_packet_band_data *l,
                                   const double energy, const double photons) {
#ifdef SWIFT_DEBUG_CHECKS_ISRF
  l->redshifted_energy += energy;
  l->redshifted_photons += photons;
#endif
}

/**
 * @brief A time that is the sum of two doubles, rounded up where the double
 * cannot hold every integer time (from 2^53 on, a rounding to the nearest can
 * make the time several ticks early). Below that, the sum of integers is exact
 * and is returned as it is.
 *
 * @param t The sum.
 */
__attribute__((always_inline)) INLINE static double radiation_packet_time_later(
    const double t) {
  return t >= 0x1p53 ? nextafter(t, DBL_MAX) : t;
}

void radiation_packet_weight_vector(const struct part *sender,
                                    const struct part *receiver,
                                    const float dx[3], float out[3]);
float radiation_packet_transmission_weight(
    const float dx[3], const float h_sender, const float h_receiver,
    const int is_receiver_active, const int want, const float n[3],
    const float power, const float mass, const float rho);
int radiation_packet_emission_cone(const long long star_id,
                                   const integertime_t ti_begin,
                                   const double dx[3]);
int radiation_packet_star_gas_weight(const struct spart *si,
                                     const struct part *pj, const float dx[3],
                                     const integertime_t ti_begin, double d[3],
                                     double *q, double *weight);
void radiation_packet_startup(const struct engine *e);
void radiation_packet_far_share_report(const struct engine *e);
void radiation_packet_far_share_final(const struct engine *e);
void radiation_packet_far_diagnostics(const struct engine *e);
void radiation_packet_set_box(const double dim[3], const int periodic);
void radiation_packet_set_frame_width(const double width);
void radiation_packet_refresh_frame_width(const struct engine *e);
double radiation_packet_origin_delivery_weight(
    const float transmitted_energy[ISRF_OPERATOR_COUNT]);
void radiation_packet_set_redshift(const double speed_of_light,
                                   const double weight_PE,
                                   const double weight_LW,
                                   const double photon_weight_LW);
void radiation_packet_set_light_speed(const double limit_speed,
                                      const double time_base,
                                      const int cosmological);
double radiation_packet_arrival_delay(
    const double path_phys, const double H,
    const struct radiation_packet_constants *constants);
double radiation_packet_arrival_delay_receding(
    const double path_phys, const double H, const double closing_speed,
    const struct radiation_packet_constants *constants);
integertime_t radiation_packet_bin_end(
    const struct feedback_isrf_packet_data *packet, const int j);
integertime_t radiation_packet_far_end(
    const struct feedback_isrf_packet_data *packet, const int c);
int radiation_packet_bin_demand(const double reach, const double q,
                                const int step_ratio);
struct threadpool;
void radiation_packet_far_energy_total(struct threadpool *tp,
                                       const struct part *parts,
                                       size_t nr_parts,
                                       double far_energy_total[2],
                                       long long holders[2]);
#ifdef SWIFT_DEBUG_CHECKS_ISRF
void radiation_packet_step_diagnostics(const struct engine *e);
void radiation_packet_bin_counters(long long *widened, long long *beyond,
                                   long long *clamped);
void radiation_packet_book_gas_left_box(const struct part *p);
void radiation_packet_book_star_left_box(const struct spart *sp);
void radiation_packet_book_sink_left_box(const struct sink *sink);
void radiation_packet_book_gas_swallowed_by_black_hole(const struct part *p);
void radiation_packet_reduce_left_box(const struct engine *e);
void radiation_packet_left_box_total(
    struct feedback_isrf_packet_removed_data *l, double *to_snapshot_units);
void radiation_packet_box_total(struct feedback_isrf_packet_box_data *l);
void radiation_packet_left_box_dump(FILE *stream);
void radiation_packet_left_box_restore(FILE *stream);
#endif
void radiation_packet_deposit(struct feedback_isrf_packet_data *packet,
                              struct feedback_isrf_packet_slot_data *slot,
                              const float energy[ISRF_OPERATOR_COUNT],
                              const float photons[ISRF_OPERATOR_COUNT],
                              const double first, const double last,
                              const uint32_t salt);
void radiation_packet_redshift_share(const double H, const double path_phys,
                                     double energy[ISRF_OPERATOR_COUNT],
                                     double photons[ISRF_OPERATOR_COUNT],
                                     double lost_energy[ISRF_OPERATOR_COUNT],
                                     double lost_photons[ISRF_OPERATOR_COUNT]);
void radiation_packet_merge(struct part *p, const integertime_t ti_current,
                            const integertime_t ti_step, const double time_base,
                            const struct cosmology *cosmo,
                            const struct radiation_packet_constants *constants);
void radiation_packet_set_first_step(
    struct part *p, const integertime_t ti_current, const integertime_t ti_step,
    const integertime_t ti_end,
    const struct radiation_packet_constants *constants);
void radiation_packet_end_gradient(
    struct part *p, const float a, const float speed_of_light, const float dt,
    const float tau, const struct radiation_packet_constants *constants);
void radiation_packet_end_force(struct part *p);
void radiation_packet_gather_ln_transmission(const float w, struct part *pi,
                                             const struct part *pj);
void radiation_packet_line_refit(struct part *p, const float old_alpha,
                                 const float old_b5);
int radiation_packet_octant(const float frame[9], const float direction[3]);
int radiation_packet_slot(const float frame[9], const float direction[3]);
double radiation_packet_slot_border_distance(const float frame[9],
                                             const float direction[3]);
void radiation_packet_couple_field(
    struct part *p, const struct radiation_packet_constants *constants);
void radiation_packet_inject_test_beams(
    struct part *p,
    const float beams[RADIATION_PACKET_TEST_BEAMS]
                     [RADIATION_PACKET_TEST_BEAM_FIELDS],
    const float origin_distance_h, const integertime_t ti_current,
    const struct radiation_packet_constants *constants);

/**
 * @brief Float sum `a + b` with stochastic rounding: the float below or above
 * the exact sum, with the probabilities that make it exact on average.
 *
 * A float running sum rounded to the nearest drops the terms below half a
 * step of the sum. The transmission weights and the shares have a long tail
 * of such terms, so both the weight sum and the arrived light would come out
 * low and create or lose a fixed fraction of the light in flight per step. Here
 * the exact sum is formed in double and a hash of the bits of the two operands
 * and of a salt is added to the 29 bits that the float cannot hold before they
 * are cut. The hash keeps no state. The salt must change from one add to the
 * next: equal terms into a sum that does not move would otherwise round the
 * same way each time. A sum that a float holds is returned exactly.
 *
 * @param a The running sum.
 * @param b The term.
 * @param salt Bits that differ between the adds into one sum.
 */
__attribute__((always_inline)) INLINE static float
radiation_packet_add_stochastic(const float a, const float b,
                                const uint32_t salt) {
  const double sum = (double)a + (double)b;
  uint64_t bits;
  uint32_t ua;
  uint32_t piece_end;
  memcpy(&bits, &sum, sizeof(bits));
  memcpy(&ua, &a, sizeof(ua));
  memcpy(&piece_end, &b, sizeof(piece_end));

  uint32_t h = (ua * RADIATION_PACKET_HASH_GOLDEN) ^ piece_end ^
               (salt * RADIATION_PACKET_HASH_SALT);
  h ^= h >> 16;
  h *= RADIATION_PACKET_HASH_MIX_1;
  h ^= h >> 13;
  h *= RADIATION_PACKET_HASH_MIX_2;
  h ^= h >> 16;

  bits = (bits + (uint64_t)(h >> 3)) & ~((UINT64_C(1) << 29) - 1);
  double rounded;
  memcpy(&rounded, &bits, sizeof(rounded));

  return (float)rounded;
}

/**
 * @brief Salt for #radiation_packet_add_stochastic from a particle ID and a
 * time. The time makes a fixture whose sums repeat each step round differently
 * from one step to the next.
 *
 * @param id ID of the particle.
 * @param ti Integer time, such as the end of the sender's step.
 */
__attribute__((always_inline)) INLINE static uint32_t radiation_packet_salt(
    const long long id, const integertime_t ti) {
  const unsigned long long u = (unsigned long long)id;
  const unsigned long long t = (unsigned long long)ti;

  return ((uint32_t)u ^ (uint32_t)(u >> 32)) * RADIATION_PACKET_HASH_GOLDEN ^
         (uint32_t)t ^ (uint32_t)(t >> 32);
}

/**
 * @brief Salt of the i-th add of a sequence of adds into one sum, from the
 * salt of the sequence.
 *
 * @param salt Salt of the sequence.
 * @param i Index of the add.
 */
__attribute__((always_inline)) INLINE static uint32_t
radiation_packet_salt_index(const uint32_t salt, const uint32_t i) {
  return salt ^ (i * RADIATION_PACKET_HASH_GOLDEN);
}

/**
 * @brief Salt for #radiation_packet_add_stochastic of a share: the receiver,
 * the end of the sender's step and the bits of the share in double, which a
 * float does not hold.
 *
 * Built only from the share, the receiver and the end of the sender's step
 * (the sender enters through its step end only, not its ID), so that a sum
 * gets the same bits whichever way the share reaches it.
 *
 * @param energy Energy of the share per band, in double.
 * @param id ID of the receiver.
 * @param ti End of the sender's step.
 */
__attribute__((always_inline)) INLINE static uint32_t
radiation_packet_share_salt(const double energy[ISRF_OPERATOR_COUNT],
                            const long long id, const integertime_t ti) {
  uint32_t salt = radiation_packet_salt(id, ti);

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    uint64_t bits;
    memcpy(&bits, &energy[b], sizeof(bits));
    salt =
        (salt * RADIATION_PACKET_HASH_GOLDEN) ^ (uint32_t)(bits ^ (bits >> 32));
  }

  return salt;
}

/**
 * @brief Exponential running mean of the own field over the time constant
 * `tau`: `m + (x - m) dt / max(tau, dt)`.
 *
 * Only the field is averaged, never the packet. Explicit branches, not a
 * clamp: under -ffast-math a NaN would not be absorbed and `m + (x - m) * 1`
 * is not bit-exact.
 *
 * @param m Mean at the particle's previous step.
 * @param x Value of this step.
 * @param dt Length of this step.
 * @param tau Time constant. 0 or less is off: the mean is `x`.
 * @return The new mean. A step of length 0 or less keeps `m`.
 */
__attribute__((always_inline)) INLINE static float radiation_packet_read_mean(
    const float m, const float x, const float dt, const float tau) {
  if (!(tau > 0.f) || dt >= tau) return x;
  if (!(dt > 0.f)) return m;
  return m + (x - m) * (dt / tau);
}

/**
 * @brief Does the slot hold no energy in any band?
 *
 * @param slot The slot.
 */
__attribute__((always_inline)) INLINE static int radiation_packet_slot_is_empty(
    const struct feedback_isrf_packet_slot_data *slot) {
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
    if (slot->band[b].energy != 0.f) return 0;
  return 1;
}

/**
 * @brief The mask of the slots that hold energy, by scanning them.
 *
 * @param packet The packet.
 */
__attribute__((always_inline)) INLINE static radiation_packet_mask_t
radiation_packet_scan_occupied(const struct feedback_isrf_packet_data *packet) {
  radiation_packet_mask_t mask = 0;

  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++)
    if (!radiation_packet_slot_is_empty(&packet->slot[s]))
      mask |= (radiation_packet_mask_t)((radiation_packet_mask_t)1u << s);

  return mask;
}

/**
 * @brief Set the mask of occupied slots from the held energies. Every code
 * that writes the held energy of a slot must call this afterwards, or clear
 * the bit of a slot it zeroes.
 *
 * @param packet The packet.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_refresh_occupied(struct feedback_isrf_packet_data *packet) {
  packet->occupied_slots = radiation_packet_scan_occupied(packet);
}

#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_DEBUG_CHECKS_ISRF)
/**
 * @brief Stop if the mask of occupied slots differs from the held energies.
 *
 * @param packet The packet.
 * @param id ID of the particle.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_check_occupied(const struct feedback_isrf_packet_data *packet,
                                const long long id) {
  const radiation_packet_mask_t scanned =
      radiation_packet_scan_occupied(packet);
  if (packet->occupied_slots != scanned)
    error(
        "Particle %lld has the occupied-slot mask %#llx but its held energies "
        "give %#llx.",
        id, (unsigned long long)packet->occupied_slots,
        (unsigned long long)scanned);
}
#else
__attribute__((always_inline)) INLINE static void
radiation_packet_check_occupied(const struct feedback_isrf_packet_data *packet,
                                const long long id) {}
#endif

/**
 * @brief The lowest set bit of a non-zero mask of occupied slots.
 *
 * @param m The mask.
 */
__attribute__((always_inline)) INLINE static int radiation_packet_lowest_slot(
    const radiation_packet_work_mask_t m) {
  return sizeof(m) > 4 ? __builtin_ctzll(m) : __builtin_ctz(m);
}

/**
 * @brief Does the particle hold no energy in any band of any slot?
 *
 * @param packet The packet.
 */
__attribute__((always_inline)) INLINE static int radiation_packet_is_empty(
    const struct feedback_isrf_packet_data *packet) {
  return packet->occupied_slots == 0;
}

/**
 * @brief Transmission weight of a slot of the sender towards a neighbour, with
 * the weight vector formed on first use and kept in @p weight_vector for the
 * next slot
 * (#radiation_packet_weight_vector, #radiation_packet_transmission_weight).
 *
 * @param sender The sender.
 * @param receiver The neighbour.
 * @param dx Comoving vector from the sender to the neighbour.
 * @param weight_vector (in/out) The weight vector, valid once @p
 * have_weight_vector is set.
 * @param have_weight_vector (in/out) Is @p weight_vector set?
 * @param h_sender Comoving smoothing length of the sender.
 * @param h_receiver Comoving smoothing length of the neighbour.
 * @param is_receiver_active Is the neighbour active in this step?
 * @param want The part of the reach (#RADIATION_PACKET_REACH_INNER and so on).
 * @param slot The slot of the sender.
 * @param constants The #radiation_packet_constants.
 * @return The weight.
 */
__attribute__((always_inline)) INLINE static float radiation_packet_slot_weight(
    const struct part *sender, const struct part *receiver, const float dx[3],
    float weight_vector[3], int *have_weight_vector, const float h_sender,
    const float h_receiver, const int is_receiver_active, const int want,
    const struct feedback_isrf_packet_slot_data *slot,
    const struct radiation_packet_constants *constants) {
  if (!*have_weight_vector) {
    radiation_packet_weight_vector(sender, receiver, dx, weight_vector);
    *have_weight_vector = 1;
  }

  return radiation_packet_transmission_weight(
      weight_vector, h_sender, h_receiver, is_receiver_active, want,
      slot->direction, constants->cone_power, hydro_get_mass(receiver),
      receiver->feedback_data.rho_prev);
}

/**
 * @brief Gain in distance from the origin of a slot over one hop.
 *
 * It is `|dx + d n| - d`, with `d` the distance from the origin to the sender
 * and `n` the direction. It tends to `dx . n` when `d` is much larger than
 * the hop. It is evaluated as `(dx . dx + 2 d dx . n) / (|dx + d n| + d)`:
 * the difference of two lengths loses its digits when `d` is much larger than
 * `|dx|`.
 *
 * @param dx Comoving vector from the sender to the neighbour.
 * @param direction Unit direction of the slot.
 * @param origin_distance Comoving distance from the origin of the slot to the
 * sender.
 * @return The gain in distance, negative when the neighbour is closer to the
 * origin than the sender.
 */
__attribute__((always_inline)) INLINE static float radiation_packet_hop_advance(
    const float dx[3], const float direction[3], const float origin_distance) {

  const double d = origin_distance;
  double dx2 = 0.;
  double dx_dot_n = 0.;
  double origin_to_neighbour2 = 0.;
  for (int k = 0; k < 3; k++) {
    const double origin_to_neighbour = dx[k] + d * direction[k];
    dx2 += (double)dx[k] * dx[k];
    dx_dot_n += (double)dx[k] * direction[k];
    origin_to_neighbour2 += origin_to_neighbour * origin_to_neighbour;
  }

  return (float)((dx2 + 2. * d * dx_dot_n) / (sqrt(origin_to_neighbour2) + d));
}

/**
 * @brief Gradient loop: add one downstream neighbour to the weight sum and the
 * advance of each non-empty slot of the sender
 * (#radiation_packet_hop_advance).
 *
 * @param dx Comoving vector from the sender to the neighbour. It gives the
 * advance and selects the periodic image of the transmission weight,
 * which is computed from the positions (#radiation_packet_weight_vector).
 * @param h_sender Comoving smoothing length of the sender.
 * @param h_receiver Comoving smoothing length of the neighbour.
 * @param is_receiver_active Is the neighbour active in this step?
 * @param want The part of the reach to add (#RADIATION_PACKET_REACH_INNER and
 * so on).
 * @param sender The sender.
 * @param receiver The neighbour.
 * @param constants The #radiation_packet_constants.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_gradient_accumulate(
    const float dx[3], const float h_sender, const float h_receiver,
    const int is_receiver_active, const int want, struct part *restrict sender,
    const struct part *restrict receiver,
    const struct radiation_packet_constants *constants) {

  struct feedback_isrf_packet_data *packet = &sender->feedback_data.isrf_packet;
  float weight_vector[3];
  int have_weight_vector = 0;

  radiation_packet_check_occupied(packet, sender->id);

  /* A set-bit walk here changes the rounding of the inlined hydro gradient
   * loop. */
  for (int k = 0; k < RADIATION_PACKET_SLOTS; k++) {
    struct feedback_isrf_packet_slot_data *slot = &packet->slot[k];
    if (!((packet->occupied_slots >> k) & 1u)) continue;

    const float w = radiation_packet_slot_weight(
        sender, receiver, dx, weight_vector, &have_weight_vector, h_sender,
        h_receiver, is_receiver_active, want, slot, constants);
    if (w == 0.f) continue;

    slot->weight_sum = radiation_packet_add_stochastic(
        slot->weight_sum, w,
        radiation_packet_salt(receiver->id, packet->step_end_ti));
    slot->forward_advance +=
        w * radiation_packet_hop_advance(dx, slot->direction,
                                         slot->origin_distance);
  }
}

/**
 * @brief Squared norm of the octant frame, which is 3 for a rotation matrix.
 * An unset frame (norm 0) is far outside
 * #RADIATION_PACKET_FRAME_NORM_TOLERANCE.
 *
 * @param frame Rotation matrix (row-major) from the box to the frame.
 * @return The squared norm.
 */
__attribute__((always_inline)) INLINE static float radiation_packet_frame_norm2(
    const float frame[9]) {
  float frame_norm = 0.f;
  for (int k = 0; k < 9; k++) frame_norm += frame[k] * frame[k];
  return frame_norm;
}

#ifdef SWIFT_DEBUG_CHECKS
/**
 * @brief Stop if a share is booked into a removed particle or with an unset
 * octant frame.
 *
 * @param receiver The receiver.
 * @param frame Octant frame of the share.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_check_deliver(const struct part *restrict receiver,
                               const float frame[9]) {
  if (receiver->time_bin == time_bin_inhibited)
    error("Packet share booked into the removed gas particle %lld.",
          receiver->id);

  const float frame_norm = radiation_packet_frame_norm2(frame);

  if (!(fabsf(frame_norm - 3.f) < RADIATION_PACKET_FRAME_NORM_TOLERANCE))
    error("Packet share booked with an unset octant frame (norm %e).",
          frame_norm);
}
#endif

/**
 * @brief Absorb a share in the dust of the receiver over its path, band by
 * band, and book the absorbed part in the budget.
 *
 * A transmitted photon number below #RADIATION_PACKET_MIN_PHOTONS is
 * absorbed with its energy.
 *
 * @param receiver The receiver.
 * @param energy Energy of the share per band, before absorption.
 * @param photons Photon number of the share per band, before absorption.
 * @param path_phys Physical path length over which the share is absorbed.
 * @param transmitted_energy_b (return) Energy that is left, per band.
 * @param transmitted_photons_b (return) Photon number that is left, per band.
 * @return The energy that is left, summed over the bands.
 */
__attribute__((always_inline)) INLINE static float
radiation_packet_absorb_in_dust(
    struct part *restrict receiver, const double energy[ISRF_OPERATOR_COUNT],
    const double photons[ISRF_OPERATOR_COUNT], const float path_phys,
    float transmitted_energy_b[ISRF_OPERATOR_COUNT],
    float transmitted_photons_b[ISRF_OPERATOR_COUNT]) {

  struct feedback_isrf_packet_data *receiver_packet =
      &receiver->feedback_data.isrf_packet;
  float delivered_energy = 0.f;

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_band_data *budget = &receiver_packet->band[b];

    const float tau =
        receiver->feedback_data.isrf_operator[b].kappa * path_phys;
    double absorbed_fraction = 1.0;
    if (tau < RADIATION_PACKET_MAX_OPTICAL_DEPTH)
      absorbed_fraction = -expm1((double)-tau);

    double absorbed_energy = energy[b] * absorbed_fraction;
    double absorbed_photons = photons[b] * absorbed_fraction;
    float transmitted_energy = (float)(energy[b] - absorbed_energy);
    float transmitted_photons = (float)(photons[b] - absorbed_photons);
    if (transmitted_photons < RADIATION_PACKET_MIN_PHOTONS) {
      absorbed_energy = energy[b];
      absorbed_photons = photons[b];
      transmitted_energy = 0.f;
      transmitted_photons = 0.f;
    }

    transmitted_energy_b[b] = transmitted_energy;
    transmitted_photons_b[b] = transmitted_photons;

    radiation_packet_budget_absorbed(budget, absorbed_energy, absorbed_photons);
    delivered_energy += transmitted_energy;
  }

  return delivered_energy;
}

/**
 * @brief Add a positive term to a float sum in double, and give the largest
 * float if the sum reaches it, so that the cast stays in range.
 *
 * @param sum The sum, at most the largest float.
 * @param x The term.
 * @return The new sum.
 */
__attribute__((always_inline)) INLINE static float
radiation_packet_add_saturated(const float sum, const double x) {
  const double s = (double)sum + x;
  return s < (double)FLT_MAX ? (float)s : FLT_MAX;
}

/**
 * @brief Move the part of the light of a star step that has already arrived to
 * just after the last light.
 *
 * A star books the light of a step at the end of the step. The part due by the
 * end `E` of the receiver's first arrival bin would leave at its next merge all
 * at once, and the field would pulse once per star step. So the window
 * `[first, last]` becomes `[E, E + (last - first)]`. For a steady star the
 * windows of successive steps then tile with no gap and no overlap, up to a
 * star step of 16 receiver steps at a fixed receiver step. From 32 steps the
 * far cells widen at each booking and the field pulses again. Without a speed
 * limit the reservoir releases the light over the next step of the star
 * instead.
 *
 * Nothing changes for a receiver that has no step yet, nor when the light
 * arrives after `E` or all at once.
 *
 * @param packet The packet of the receiver.
 * @param first (in/out) First arrival time of the share.
 * @param last (in/out) Last arrival time of the share.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_spread_past_window(
    const struct feedback_isrf_packet_data *packet, double *first,
    double *last) {
  if (packet->step_ti <= 0 || !(*last > *first)) return;

  const double end = (double)radiation_packet_bin_end(packet, 0);
  if (!(*first < end)) return;

  *last = radiation_packet_time_later(end + (*last - *first));
  *first = end;
}

/**
 * @brief Deliver one share to a receiver: absorb it in dust over the path, then
 * add it to the arrived light (the reservoir, if the source has the coarser
 * step) of the slot that holds the direction from the share's origin.
 *
 * Dust takes the same fraction of energy and photons, so the mean photon energy
 * of a band is unchanged. The share is split in double: a float product near
 * 1e-38 flushes to zero under -ffast-math and would leave an energy without its
 * photon number. For the limit of the arrival time
 * (#radiation_packet_arrival_delay_receding), see
 * theory/GEAR/Radiation/04_isrf_packet_transport.tex (the paragraph on the
 * arrival time, and the speed of the light and the time step).
 *
 * @param receiver The receiver.
 * @param constants The #radiation_packet_constants.
 * @param energy Energy of the share per band, before absorption.
 * @param photons Photon number of the share per band, as `N E_lo`.
 * @param offset Comoving offset from the receiver to the share's origin.
 * @param path_phys Physical path length over which the share is absorbed.
 * @param H Current Hubble rate. 0 or less for a static box.
 * @param to_reservoir Is the source's step coarser than the receiver's?
 * @param source_step_end_ti End of the source's step. Without a speed limit
 * the reservoir is released over it. It also salts the rounding of the sums.
 * @param arrival Integer time at which the first light of the share reaches
 * the receiver. Read only when the speed of the light is limited: the share
 * then waits in its arrival bin (#radiation_packet_deposit) until the
 * receiver's merge at or after the end of the bin.
 * @param arrival_last Integer time at which the last light of the share
 * reaches the receiver. The light arrives evenly in between. The same as
 * @p arrival for a pulse.
 * @param with_dissociating Is the dissociating energy tracked, with the
 * transported H2 column or the population factor
 * (#feedback_part_tracks_LW_dissociating)? It is the switch of the receiver,
 * read once by the caller.
 * @param line_transmission Fraction of the LW light that the H2 lines let
 * through, after the hop, times the dissociation factor of its stars. Read
 * only when @p with_dissociating is set.
 * @param line_shift Velocity shift of the share after the hop. Read only with
 * the transported H2 column.
 * @param line_energy_over_factor @p line_transmission over the shielding
 * factor of the column of the share after the hop, in the fit of the
 * receiver. Read only with the transported H2 column.
 * @param spread_past Is the share the light of a star step? With a speed limit
 * and a coarser source, the part of such a share that arrives by the end of the
 * receiver's bin 0 is then moved to just after the last light
 * (#radiation_packet_spread_past_window).
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_deliver_share(
    struct part *restrict receiver,
    const struct radiation_packet_constants *constants,
    const double energy[ISRF_OPERATOR_COUNT],
    const double photons[ISRF_OPERATOR_COUNT], const float offset[3],
    const float path_phys, const float H, const int to_reservoir,
    const integertime_t source_step_end_ti, const double arrival,
    const double arrival_last, const int with_dissociating,
    const float line_transmission, const float line_shift,
    const double line_energy_over_factor, const int spread_past) {

#ifdef SWIFT_DEBUG_CHECKS
  radiation_packet_check_deliver(receiver, constants->octant_frame);
#endif

  const float from_origin[3] = {-offset[0], -offset[1], -offset[2]};
  struct feedback_isrf_packet_data *receiver_packet =
      &receiver->feedback_data.isrf_packet;
  struct feedback_isrf_packet_slot_data *slot =
      &receiver_packet
           ->slot[radiation_packet_slot(constants->octant_frame, from_origin)];

  /* In a static box the arrays are used as given. */
  const double *share_energy = energy;
  const double *share_photons = photons;
  double expanded_energy[ISRF_OPERATOR_COUNT];
  double expanded_photons[ISRF_OPERATOR_COUNT];
  double lost_energy[ISRF_OPERATOR_COUNT];
  double lost_photons[ISRF_OPERATOR_COUNT];

  if (H > 0.f) {
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      expanded_energy[b] = energy[b];
      expanded_photons[b] = photons[b];
    }

    radiation_packet_redshift_share(H, path_phys, expanded_energy,
                                    expanded_photons, lost_energy,
                                    lost_photons);

    share_energy = expanded_energy;
    share_photons = expanded_photons;

    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      radiation_packet_budget_redshifted(&receiver_packet->band[b],
                                         lost_energy[b], lost_photons[b]);
    }
  }

  float transmitted_energy_b[ISRF_OPERATOR_COUNT];
  float transmitted_photons_b[ISRF_OPERATOR_COUNT];
  const float delivered_energy = radiation_packet_absorb_in_dust(
      receiver, share_energy, share_photons, path_phys, transmitted_energy_b,
      transmitted_photons_b);

  const uint32_t salt = radiation_packet_share_salt(share_energy, receiver->id,
                                                    source_step_end_ti);

  const double origin_weight =
      radiation_packet_origin_delivery_weight(transmitted_energy_b);

  if (with_dissociating && delivered_energy > 0.f) {
    const double lw_energy = (double)transmitted_energy_b[ISRF_OPERATOR_LW];
    const double dissociating = lw_energy * line_transmission;
    slot->H2_waiting_dissociating_energy += dissociating;
    slot->H2_waiting_velocity_sum += dissociating * line_shift;
    slot->H2_waiting_energy_over_factor =
        radiation_packet_add_saturated(slot->H2_waiting_energy_over_factor,
                                       lw_energy * line_energy_over_factor);
  }

  if (constants->light_speed_limited) {
    /* The light waits in its arrival bin until the receiver's merge at or
       after the end of the bin. */
    double first = arrival;
    double last = arrival_last;
    if (spread_past && to_reservoir)
      radiation_packet_spread_past_window(receiver_packet, &first, &last);

    if (delivered_energy > 0.f)
      radiation_packet_deposit(receiver_packet, slot, transmitted_energy_b,
                               transmitted_photons_b, first, last, salt);

    for (int k = 0; k < 3; k++)
      slot->arrived_origin_offset[k] += origin_weight * offset[k];
  } else if (to_reservoir) {
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      slot->band[b].reservoir_energy = radiation_packet_add_stochastic(
          slot->band[b].reservoir_energy, transmitted_energy_b[b], salt);
      slot->band[b].reservoir_photons = radiation_packet_add_stochastic(
          slot->band[b].reservoir_photons, transmitted_photons_b[b], salt);
    }

    for (int k = 0; k < 3; k++)
      slot->reservoir_origin_offset[k] += origin_weight * offset[k];

    if (source_step_end_ti > slot->reservoir_end_ti)
      slot->reservoir_end_ti = source_step_end_ti;
  } else {
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      slot->band[b].bin_energy[0] = radiation_packet_add_stochastic(
          slot->band[b].bin_energy[0], transmitted_energy_b[b], salt);
      slot->band[b].bin_photons[0] = radiation_packet_add_stochastic(
          slot->band[b].bin_photons[0], transmitted_photons_b[b], salt);
    }

    for (int k = 0; k < 3; k++)
      slot->arrived_origin_offset[k] += origin_weight * offset[k];
  }

#ifdef SWIFT_DEBUG_CHECKS
  receiver_packet->shares_received++;
#endif
}

/**
 * @brief Deliver one share that is not the light of a star step: the delivery
 * of #radiation_packet_deliver_share without the move of the past part.
 *
 * @param receiver The receiver.
 * @param constants The #radiation_packet_constants.
 * @param energy Energy of the share per band, before absorption.
 * @param photons Photon number of the share per band, as `N E_lo`.
 * @param offset Comoving offset from the receiver to the share's origin.
 * @param path_phys Physical path length over which the share is absorbed.
 * @param H Current Hubble rate. 0 or less for a static box.
 * @param to_reservoir Is the source's step coarser than the receiver's?
 * @param source_step_end_ti End of the source's step.
 * @param arrival Integer time at which the first light of the share reaches
 * the receiver.
 * @param arrival_last Integer time at which the last light of the share
 * reaches the receiver.
 * @param with_dissociating Is the dissociating energy tracked?
 * @param line_transmission Fraction of the LW light that the H2 lines let
 * through. Read only when @p with_dissociating is set.
 * @param line_shift Velocity shift of the share after the hop. Read only with
 * the transported H2 column.
 * @param line_energy_over_factor @p line_transmission over the shielding
 * factor of the column of the share after the hop. Read only with the
 * transported H2 column.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_deliver_with_dissociating(
    struct part *restrict receiver,
    const struct radiation_packet_constants *constants,
    const double energy[ISRF_OPERATOR_COUNT],
    const double photons[ISRF_OPERATOR_COUNT], const float offset[3],
    const float path_phys, const float H, const int to_reservoir,
    const integertime_t source_step_end_ti, const double arrival,
    const double arrival_last, const int with_dissociating,
    const float line_transmission, const float line_shift,
    const double line_energy_over_factor) {
  radiation_packet_deliver_share(
      receiver, constants, energy, photons, offset, path_phys, H, to_reservoir,
      source_step_end_ti, arrival, arrival_last, with_dissociating,
      line_transmission, line_shift, line_energy_over_factor, 0);
}

/**
 * @brief Deliver one share that has crossed no H2 (see
 * #radiation_packet_deliver_with_dissociating). Without the transported
 * H2 column it is the delivery of every share.
 *
 * @param receiver The receiver.
 * @param constants The #radiation_packet_constants.
 * @param energy Energy of the share per band, before absorption.
 * @param photons Photon number of the share per band, as `N E_lo`.
 * @param offset Comoving offset from the receiver to the share's origin.
 * @param path_phys Physical path length over which the share is absorbed.
 * @param H Current Hubble rate. 0 or less for a static box.
 * @param to_reservoir Is the source's step coarser than the receiver's?
 * @param source_step_end_ti End of the source's step.
 * @param arrival Integer time at which the first light of the share reaches
 * the receiver.
 * @param arrival_last Integer time at which the last light of the share
 * reaches the receiver.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_deliver(
    struct part *restrict receiver,
    const struct radiation_packet_constants *constants,
    const double energy[ISRF_OPERATOR_COUNT],
    const double photons[ISRF_OPERATOR_COUNT], const float offset[3],
    const float path_phys, const float H, const int to_reservoir,
    const integertime_t source_step_end_ti, const double arrival,
    const double arrival_last) {
  radiation_packet_deliver_with_dissociating(
      receiver, constants, energy, photons, offset, path_phys, H, to_reservoir,
      source_step_end_ti, arrival, arrival_last,
      feedback_part_tracks_LW_dissociating(&receiver->feedback_data), 1.f, 0.f,
      1. / radiation_h2_shielding_factor_at_zero());
}

/**
 * @brief Hop of the H2 lines: the line transmission and the velocity shift
 * of a share after it crosses the gas on its path.
 *
 * The column grows by the H2 on the path, the sender's gas on its first half
 * and the receiver's on the second, and the transmission falls by the ratio of
 * the shielding factors after and before, in the fit of the receiver. If the
 * summed shift exceeds the receiver's limit, the share first starts again from
 * no column and a transmission of 1, or of its dissociation factor when the
 * population factor is on, and only the receiver's half counts. A receiver
 * without a line width counts the share as clear light in @p q_out.
 *
 * @param receiver The receiver.
 * @param constants The #radiation_packet_constants.
 * @param sender_column_per_length H2 column per unit of internal length of the
 * sender's gas, in cm^-2. A star carries no H2 and passes that of the gas at
 * its position (#radiation_packet_star_H2_column_per_length).
 * @param transmission Line transmission of the share before the hop, times its
 * dissociation factor.
 * @param column Column in cm^-2 of the share before the hop.
 * @param shift Velocity shift of the share before the hop.
 * @param shift_hop Shift gained over the hop, signed.
 * @param path_phys Physical path length of the hop.
 * @param t_out (return) Line transmission after the hop.
 * @param shift_out (return) Velocity shift after the hop.
 * @param q_out (return) Line transmission after the hop over the shielding
 * factor of the column after it, in the fit of the receiver.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_line_hop(
    const struct part *restrict receiver,
    const struct radiation_packet_constants *constants,
    const float sender_column_per_length, const float transmission,
    const float column, const float shift, const double shift_hop,
    const float path_phys, float *t_out, float *shift_out, double *q_out) {
  const struct feedback_part_data *fd = &receiver->feedback_data;
  double hop_transmission = transmission;
  double hop_column = column;
  double hop_velocity_shift = shift;
  const int restarted =
      constants->LW_population_track
          ? radiation_h2_shielding_shift_keep_factor(
                &hop_transmission, &hop_column, &hop_velocity_shift, shift_hop,
                fd->H2_velocity_limit, fd->H2_shielding_exponent,
                fd->H2_line_width_km_s,
                (double)constants->LW_dissociating_factor_max)
          : radiation_h2_shielding_shift(&hop_transmission, &hop_column,
                                         &hop_velocity_shift, shift_hop,
                                         fd->H2_velocity_limit);
  const double n_sender = restarted ? 0. : (double)sender_column_per_length;
  const double hop_shielding_factor = radiation_h2_shielding_hop_factor(
      &hop_transmission, &hop_column,
      0.5 * (n_sender + (double)fd->H2_column_per_length) * path_phys,
      fd->H2_shielding_exponent, fd->H2_line_width_km_s);
  *t_out = (float)hop_transmission;
  *shift_out = (float)hop_velocity_shift;
  *q_out = (double)*t_out / hop_shielding_factor;
}

/**
 * @brief #radiation_packet_book_share for one value of the population factor
 * switch.
 *
 * @param dx Comoving vector from the sender to the receiver.
 * @param h_sender Comoving smoothing length of the sender.
 * @param h_receiver Comoving smoothing length of the receiver.
 * @param is_receiver_active Is the receiver active in this step?
 * @param want The part of the reach to book.
 * @param sender The sender.
 * @param receiver The receiver.
 * @param a Current scale factor.
 * @param H Current Hubble rate. 0 in a static box.
 * @param constants The #radiation_packet_constants.
 * @param population #radiation_packet_constants.LW_population_track, as a
 * literal.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_book_share_body(
    const float dx[3], const float h_sender, const float h_receiver,
    const int is_receiver_active, const int want,
    const struct part *restrict sender, struct part *restrict receiver,
    const float a, const float H,
    const struct radiation_packet_constants *constants, const int population) {

  const struct feedback_isrf_packet_data *sender_packet =
      &sender->feedback_data.isrf_packet;
  float weight_vector[3];
  int have_weight_vector = 0;

  radiation_packet_check_occupied(sender_packet, sender->id);

  const int with_transported_column =
      feedback_part_has_H2_transported_column(&receiver->feedback_data);
  const int with_dissociating =
      feedback_part_tracks_LW_dissociating(&receiver->feedback_data);

  for (radiation_packet_work_mask_t m = sender_packet->occupied_slots; m != 0;
       m &= m - 1) {
    const int k = radiation_packet_lowest_slot(m);
    const struct feedback_isrf_packet_slot_data *slot = &sender_packet->slot[k];

    const float w = radiation_packet_slot_weight(
        sender, receiver, dx, weight_vector, &have_weight_vector, h_sender,
        h_receiver, is_receiver_active, want, slot, constants);
    if (w == 0.f) continue;

#ifdef SWIFT_DEBUG_CHECKS
    if (!(slot->weight_sum > 0.f))
      error("Particle %lld books a share with weight sum %e in slot %d.",
            sender->id, slot->weight_sum, k);
#endif

    const float fraction = w / slot->weight_sum;

    const float origin_distance = slot->origin_distance;
    const float offset[3] = {-dx[0] - origin_distance * slot->direction[0],
                             -dx[1] - origin_distance * slot->direction[1],
                             -dx[2] - origin_distance * slot->direction[2]};

    float path =
        radiation_packet_hop_advance(dx, slot->direction, origin_distance);
    if (path < 0.f) path = 0.f;

    double energy[ISRF_OPERATOR_COUNT];
    double photons[ISRF_OPERATOR_COUNT];
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      energy[b] = (double)slot->band[b].energy * (double)fraction;
      photons[b] = (double)slot->band[b].photons * (double)fraction;
    }

    /* With a limit, the light of a coarser sender is spread over one step of
       the sender from its first arrival time. The delay is the light time of
       the separation of the two particles: by the triangle inequality the
       light cannot reach the receiver sooner, whatever the mean origin of
       the packet. */
    double arrival = 0.;
    double arrival_last = 0.;
    const integertime_t source_end_ti = sender_packet->step_end_ti;
    const double merge_time = (double)(source_end_ti - sender_packet->step_ti);

    if (constants->light_speed_limited) {
      const double separation =
          sqrt((double)dx[0] * dx[0] + (double)dx[1] * dx[1] +
               (double)dx[2] * dx[2]);

      double closing = 0.;
      if (separation > 0.)
        closing =
            ((double)receiver->v[0] * dx[0] + (double)receiver->v[1] * dx[1] +
             (double)receiver->v[2] * dx[2]) /
            (separation * (double)a);

      arrival = radiation_packet_time_later(
          merge_time + radiation_packet_arrival_delay_receding(
                           a * separation, H, closing, constants));
      arrival_last =
          sender->time_bin > receiver->time_bin
              ? radiation_packet_time_later(
                    arrival + (double)get_integer_timestep(sender->time_bin))
              : arrival;
    }

    float line_transmission = 1.f;
    float line_shift = 0.f;
    double line_energy_over_factor =
        1. / radiation_h2_shielding_factor_at_zero();
    /* Without the transported column the share keeps the transmission of its
     * slot. */
    if (population && !with_transported_column) {
      line_transmission = slot->H2_transmission;
      line_energy_over_factor =
          (double)line_transmission / radiation_h2_shielding_factor_at_zero();
    }
    if (with_transported_column && slot->band[ISRF_OPERATOR_LW].energy > 0.f) {
      const double closing_speed =
          ((double)receiver->v[0] - sender->v[0]) * slot->direction[0] +
          ((double)receiver->v[1] - sender->v[1]) * slot->direction[1] +
          ((double)receiver->v[2] - sender->v[2]) * slot->direction[2];
      const double shift_hop =
          closing_speed / a + (double)H * (double)(a * path);
      radiation_packet_line_hop(
          receiver, constants, sender->feedback_data.H2_column_per_length,
          slot->H2_transmission, slot->H2_column, slot->H2_velocity_shift,
          shift_hop, a * path, &line_transmission, &line_shift,
          &line_energy_over_factor);
    }

    radiation_packet_deliver_with_dissociating(
        receiver, constants, energy, photons, offset, a * path, H,
        sender->time_bin > receiver->time_bin, source_end_ti, arrival,
        arrival_last, with_dissociating, line_transmission, line_shift,
        line_energy_over_factor);
  }
}

/**
 * @brief Force loop: book the shares of each non-empty slot of the sender for
 * one receiver.
 *
 * A share is absorbed over the increase of the distance to the slot's origin,
 * so the paths telescope along a chain of hops.
 *
 * Each value of the population factor switch has its own copy of the body
 * with the switch as a literal. Under -ffast-math the compiler then fuses the
 * float operations of the copy without the factor as in the code without it.
 * This is not guaranteed: an edit nearby can move the fused operations and
 * change the rounding. #radiation_packet_line_hop still reads the switch at
 * run time.
 *
 * @param dx Comoving vector from the sender to the receiver. It gives the
 * path and the arrival delay and selects the periodic image of the
 * transmission weight, which is computed from the positions
 * (#radiation_packet_weight_vector).
 * @param h_sender Comoving smoothing length of the sender.
 * @param h_receiver Comoving smoothing length of the receiver.
 * @param is_receiver_active Is the receiver active in this step?
 * @param want The part of the reach to book (#RADIATION_PACKET_REACH_INNER and
 * so on).
 * @param sender The sender.
 * @param receiver The receiver.
 * @param a Current scale factor.
 * @param H Current Hubble rate. 0 in a static box.
 * @param constants The #radiation_packet_constants.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_book_share(
    const float dx[3], const float h_sender, const float h_receiver,
    const int is_receiver_active, const int want,
    const struct part *restrict sender, struct part *restrict receiver,
    const float a, const float H,
    const struct radiation_packet_constants *constants) {
  if (constants->LW_population_track)
    radiation_packet_book_share_body(dx, h_sender, h_receiver,
                                     is_receiver_active, want, sender, receiver,
                                     a, H, constants, 1);
  else
    radiation_packet_book_share_body(dx, h_sender, h_receiver,
                                     is_receiver_active, want, sender, receiver,
                                     a, H, constants, 0);
}

/**
 * @brief Zero the kernel-mean accumulators of an active particle.
 *
 * @param p The particle.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_reset_field_mean(struct part *p) {
  struct feedback_isrf_packet_data *packet = &p->feedback_data.isrf_packet;
  packet->ngb_field_weight_sum = 0.f;
  packet->ngb_mean_field_dissociating_energy = 0.;
  p->feedback_data.ngb_ln_transmission_sum = 0.f;
  p->feedback_data.ngb_ln_transmission_weight = 0.f;
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    packet->band[b].ngb_mean_field_energy = 0.f;
    packet->band[b].ngb_mean_field_photons = 0.f;
  }
}

/**
 * @brief Force loop: add a neighbour's own field to the kernel mean of the
 * particle updated in this visit.
 *
 * @param r2 Comoving square distance.
 * @param h Comoving smoothing length of the updated particle.
 * @param pi The updated particle.
 * @param pj The neighbour.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_gather_field(
    const float r2, const float h, struct part *restrict pi,
    const struct part *restrict pj) {

  const float u = sqrtf(r2) / h;
  if (!(u < kernel_gamma)) return;

  float w;
  kernel_eval(u, &w);
  w *= hydro_get_mass(pj);

  struct feedback_isrf_packet_data *packet = &pi->feedback_data.isrf_packet;
  packet->ngb_field_weight_sum += w;

  if (feedback_part_tracks_LW_dissociating(&pi->feedback_data))
    packet->ngb_mean_field_dissociating_energy +=
        (double)w *
        (double)pj->feedback_data.isrf_packet.field_dissociating_energy;

  if (pi->feedback_data.ISRF_log_mean_transmission_input)
    radiation_packet_gather_ln_transmission(w, pi, pj);

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    packet->band[b].ngb_mean_field_energy +=
        w * pj->feedback_data.isrf_packet.band[b].field_energy;
    packet->band[b].ngb_mean_field_photons +=
        w * pj->feedback_data.isrf_packet.band[b].field_photons;
  }
}

/**
 * @brief Zero a star's packet emission state and escape budget, once at the
 * star's creation.
 *
 * @param sp The #spart.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_first_init_star(struct spart *sp) {
  memset(&sp->feedback_data.radiation.packet, 0,
         sizeof(sp->feedback_data.radiation.packet));
}

/**
 * @brief Zero a star's emission weights and its estimate of the gas H2 at its
 * position before its density loop.
 *
 * @param sp The #spart.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_init_star_cones(struct spart *sp) {
  for (int c = 0; c < RADIATION_PACKET_EMISSION_CONES; c++)
    sp->feedback_data.radiation.packet.cone_weight[c] = 0.0;
  sp->feedback_data.radiation.packet.H2_column_per_length_sum = 0.0;
  sp->feedback_data.radiation.packet.H2_volume_weight_sum = 0.0;

#ifdef SWIFT_DEBUG_CHECKS
  for (int c = 0; c < RADIATION_PACKET_EMISSION_CONES; c++) {
    sp->feedback_data.radiation.packet.cone_count[c] = 0;
    sp->feedback_data.radiation.packet.cone_edge_count[c] = 0;
    sp->feedback_data.radiation.packet.cone_id_sum[c] = 0;
    sp->feedback_data.radiation.packet.cone_count_delivered[c] = 0;
    sp->feedback_data.radiation.packet.cone_id_sum_delivered[c] = 0;
    sp->feedback_data.radiation.packet.cone_weight_delivered[c] = 0.0;
  }

  sp->feedback_data.radiation.packet.h_density = sp->h;
  sp->feedback_data.radiation.packet.h_feedback = 0.f;
  sp->feedback_data.radiation.packet.cones_booked = 0;
#endif
}

/**
 * @brief Weight sum of one emission cone at which its light is fully
 * delivered.
 *
 * @param sp The #spart.
 */
__attribute__((always_inline)) INLINE static double radiation_packet_cone_floor(
    const struct spart *sp) {
  return star_gas_cone_floor((double)kernel_gamma * (double)sp->h,
                             RADIATION_PACKET_EMISSION_CONES);
}

/**
 * @brief Emission cone and weight of a gas neighbour of a star, at the start
 * of the star's step. The density loop and the feedback loop of the star both
 * call it.
 *
 * @param si The star.
 * @param pj The gas neighbour.
 * @param dx Comoving vector from the gas to the star (si - pj).
 * @param ti_current Current integer time.
 * @param d (return) Comoving vector from the gas to the star, in double.
 * @param q (return) Distance over the star's kernel support.
 * @param weight (return) Tent weight, 0 when the gas is not a receiver.
 * @return The emission cone.
 */
__attribute__((always_inline)) INLINE static int radiation_packet_star_gas_cone(
    const struct spart *si, const struct part *pj, const float dx[3],
    const integertime_t ti_current, double d[3], double *q, double *weight) {
  const integertime_t ti_begin =
      get_integer_time_begin(ti_current, si->time_bin);
  return radiation_packet_star_gas_weight(si, pj, dx, ti_begin, d, q, weight);
}

/**
 * @brief Add a gas neighbour to the SPH estimate of the H2 column per length
 * of the gas at a star's position.
 *
 * @param si The star.
 * @param pj The gas neighbour.
 * @param q Distance over the star's kernel support.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_star_gather_H2(struct spart *si, const struct part *pj,
                                const double q) {
  const double rho = (double)hydro_get_comoving_density(pj);
  if (!(rho > 0.0)) return;

  float w;
  kernel_eval((float)(q * (double)kernel_gamma), &w);
  const double volume_weight = (double)hydro_get_mass(pj) / rho * (double)w;
  si->feedback_data.radiation.packet.H2_volume_weight_sum += volume_weight;
  si->feedback_data.radiation.packet.H2_column_per_length_sum +=
      volume_weight * (double)pj->feedback_data.H2_column_per_length;
}

/**
 * @brief H2 column per length of the gas at a star's position, in cm^-2 per
 * unit of internal length.
 *
 * The estimate is divided by the sum of its weights, so a uniform field comes
 * out exact.
 *
 * @param sp The #spart, after its density loop.
 * @return The column per length, or 0 if the star has no gas neighbour.
 */
__attribute__((always_inline)) INLINE static float
radiation_packet_star_H2_column_per_length(const struct spart *sp) {
  const double weight_sum =
      sp->feedback_data.radiation.packet.H2_volume_weight_sum;
  if (!(weight_sum > 0.0)) return 0.f;
  return (float)(sp->feedback_data.radiation.packet.H2_column_per_length_sum /
                 weight_sum);
}

/**
 * @brief Star density loop: add a gas neighbour's weight to the weight sum of
 * its emission cone, if it is a receiver, and its H2 to the estimate at the
 * star.
 *
 * @param si The star.
 * @param pj The gas neighbour.
 * @param dx Comoving vector from the gas to the star (si - pj).
 * @param ti_current Current integer time.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_star_density(
    struct spart *si, const struct part *pj, const float dx[3],
    const integertime_t ti_current) {
  double d[3];
  double q;
  double weight;
  const int c =
      radiation_packet_star_gas_cone(si, pj, dx, ti_current, d, &q, &weight);

  if (weight > 0.0) si->feedback_data.radiation.packet.cone_weight[c] += weight;
  radiation_packet_star_gather_H2(si, pj, q);

#ifdef SWIFT_DEBUG_CHECKS
  if (weight > 0.0) {
    si->feedback_data.radiation.packet.cone_count[c]++;
    si->feedback_data.radiation.packet.cone_id_sum[c] += pj->id;
  } else if (q < 1.0) {
    si->feedback_data.radiation.packet.cone_edge_count[c]++;
  }
#endif
}

/**
 * @brief #radiation_packet_star_emit for one value of the population factor
 * switch.
 *
 * @param si The star.
 * @param pj The gas neighbour.
 * @param dx Comoving vector from the gas to the star (si - pj).
 * @param Delta_t The star's feedback step.
 * @param a Current scale factor.
 * @param H Current Hubble rate. 0 in a static box.
 * @param ti_current Current integer time.
 * @param constants The #radiation_packet_constants.
 * @param population #radiation_packet_constants.LW_population_track, as a
 * literal.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_star_emit_body(
    const struct spart *si, struct part *pj, const float dx[3],
    const float Delta_t, const float a, const float H,
    const integertime_t ti_current,
    const struct radiation_packet_constants *constants, const int population) {

  const integertime_t ti_step = get_integer_timestep(si->time_bin);

  double d[3];
  double q;
  double weight;
  const int c =
      radiation_packet_star_gas_cone(si, pj, dx, ti_current, d, &q, &weight);
  if (!(weight > 0.0)) return;

  const double cone_weight = si->feedback_data.radiation.packet.cone_weight[c];

#ifdef SWIFT_DEBUG_CHECKS
  /* Several feedback tasks of one star may run at once. */
  struct spart *s_dbg = (struct spart *)si;
  atomic_inc(&s_dbg->feedback_data.radiation.packet.cone_count_delivered[c]);
  atomic_add(&s_dbg->feedback_data.radiation.packet.cone_id_sum_delivered[c],
             pj->id);
  atomic_add_d(&s_dbg->feedback_data.radiation.packet.cone_weight_delivered[c],
               weight);
  atomic_max_f(&s_dbg->feedback_data.radiation.packet.h_feedback, si->h);
#endif

  /* Possible only if this gas was not a receiver in the density loop. */
  if (!(cone_weight > 0.0)) return;

  const double fraction = star_gas_global_share(
      weight, si->feedback_data.radiation.packet.cone_weight,
      radiation_packet_cone_floor(si), RADIATION_PACKET_EMISSION_CONES);

  double energy[ISRF_OPERATOR_COUNT];
  double photons[ISRF_OPERATOR_COUNT];
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    const enum radiation_isrf_moment m = radiation_isrf_operator_owner[b];
    energy[b] =
        si->feedback_data.radiation.L_band[m] * (double)Delta_t * fraction;
    photons[b] =
        energy[b] * si->feedback_data.radiation.packet.photon_fraction[b];
  }

  const float offset[3] = {(float)d[0], (float)d[1], (float)d[2]};
  const float r = (float)sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  const double delay = radiation_packet_arrival_delay(a * r, H, constants);

  const int with_transported_column =
      feedback_part_has_H2_transported_column(&pj->feedback_data);
  const int with_dissociating =
      feedback_part_tracks_LW_dissociating(&pj->feedback_data);
  const float f_star =
      population ? si->feedback_data.radiation.LW_dissociating_factor : 1.f;
  float line_transmission = f_star;
  float line_shift = 0.f;
  double line_energy_over_factor =
      (double)f_star / radiation_h2_shielding_factor_at_zero();
  if (with_transported_column && energy[ISRF_OPERATOR_LW] > 0.)
    radiation_packet_line_hop(pj, constants,
                              radiation_packet_star_H2_column_per_length(si),
                              f_star, 0.f, 0.f, 0., a * r, &line_transmission,
                              &line_shift, &line_energy_over_factor);

  /* Without a limit the reservoir spreads the light over the star's next
     step; with one, the arrival times below are used, and the part that
     arrives too early is moved to just after the last light. */
  radiation_packet_deliver_share(
      pj, constants, energy, photons, offset, a * r, H,
      si->time_bin > pj->time_bin, ti_current + ti_step,
      radiation_packet_time_later((double)(ti_current - ti_step) + delay),
      radiation_packet_time_later((double)ti_current + delay),
      with_dissociating, line_transmission, line_shift, line_energy_over_factor,
      1);
}

/**
 * @brief Feedback loop: give a gas neighbour its share of the star's light.
 *
 * Each cone holds an equal share of `L dt`. A cone with a weight sum below the
 * cone floor lets the rest of its share escape. Receivers share the rest
 * by weight. The body has one copy per value of the population factor switch,
 * as in #radiation_packet_book_share, with the same limit on what the copies
 * guarantee.
 *
 * @param si The star.
 * @param pj The gas neighbour.
 * @param dx Comoving vector from the gas to the star (si - pj).
 * @param Delta_t The star's feedback step. It is the step that has just
 * ended: the feedback of a step is applied at its end, and #compute_time gives
 * the begin of the step that finished at @p ti_current
 * (#feedback_prepare_radiation_feedback caches that step). The light was
 * emitted over `[ti_current - ti_step, ti_current]`, so it reaches a receiver
 * at the distance `r` evenly between `ti_current - ti_step + delay` and
 * `ti_current + delay`, with `delay` the light time of `r`.
 * @param a Current scale factor.
 * @param H Current Hubble rate. 0 in a static box.
 * @param ti_current Current integer time.
 * @param constants The #radiation_packet_constants.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_star_emit(
    const struct spart *si, struct part *pj, const float dx[3],
    const float Delta_t, const float a, const float H,
    const integertime_t ti_current,
    const struct radiation_packet_constants *constants) {
  if (constants->LW_population_track)
    radiation_packet_star_emit_body(si, pj, dx, Delta_t, a, H, ti_current,
                                    constants, 1);
  else
    radiation_packet_star_emit_body(si, pj, dx, Delta_t, a, H, ti_current,
                                    constants, 0);
}

void radiation_packet_star_book_emission(struct spart *sp, const float Delta_t);

/* On several ranks the deliveries to foreign gas land on a copy of the star on
   the gas's rank and never return, so the counts cannot be compared. */
#if defined(SWIFT_DEBUG_CHECKS) && !defined(WITH_MPI)
void radiation_packet_check_star_cones(const struct spart *sp,
                                       const integertime_t ti_current);
#else
__attribute__((always_inline)) INLINE static void
radiation_packet_check_star_cones(const struct spart *sp,
                                  const integertime_t ti_current) {}
#endif

#endif /* GEAR_SUBGRID_RADIATION_ISRF */

#if defined(GEAR_SUBGRID_RADIATION_ISRF) && defined(SWIFT_DEBUG_CHECKS_ISRF)
void radiation_packet_book_removed_gas_to_star(const struct part *p,
                                               struct spart *sp);
void radiation_packet_book_removed_gas_to_sink(const struct part *p,
                                               struct sink *sink);

/**
 * @brief Add the budget of a swallowed sink to the sink that swallows it.
 *
 * @param l The budget of the surviving sink.
 * @param l_swallowed The budget of the swallowed sink.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_add_removed(
    struct feedback_isrf_packet_removed_data *l,
    const struct feedback_isrf_packet_removed_data *l_swallowed) {
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    l->removed_energy[b] += l_swallowed->removed_energy[b];
    l->removed_photons[b] += l_swallowed->removed_photons[b];
    l->inherited_energy[b] += l_swallowed->inherited_energy[b];
    l->inherited_photons[b] += l_swallowed->inherited_photons[b];
  }
}

/**
 * @brief A sink swallows another: the survivor takes its budget.
 *
 * @param si The surviving sink.
 * @param sj The swallowed sink.
 */
__attribute__((always_inline)) INLINE static void radiation_packet_sink_merger(
    struct sink *si, const struct sink *sj) {
  radiation_packet_add_removed(&si->feedback_data.isrf_packet,
                               &sj->feedback_data.isrf_packet);
}

/**
 * @brief Zero a sink's budget, at its creation or first initialisation.
 *
 * @param sink The sink.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_first_init_sink(struct sink *sink) {
  memset(&sink->feedback_data.isrf_packet, 0,
         sizeof(sink->feedback_data.isrf_packet));
}

#else

__attribute__((always_inline)) INLINE static void
radiation_packet_book_removed_gas_to_star(const struct part *p,
                                          struct spart *sp) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_book_removed_gas_to_sink(const struct part *p,
                                          struct sink *sink) {}

__attribute__((always_inline)) INLINE static void radiation_packet_sink_merger(
    struct sink *si, const struct sink *sj) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_first_init_sink(struct sink *sink) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_step_diagnostics(const struct engine *e) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_reduce_left_box(const struct engine *e) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_book_gas_left_box(const struct part *p) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_book_star_left_box(const struct spart *sp) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_book_sink_left_box(const struct sink *sink) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_book_gas_swallowed_by_black_hole(const struct part *p) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_left_box_dump(FILE *stream) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_left_box_restore(FILE *stream) {}

#endif /* GEAR_SUBGRID_RADIATION_ISRF && SWIFT_DEBUG_CHECKS_ISRF */

#ifndef GEAR_SUBGRID_RADIATION_ISRF

__attribute__((always_inline)) INLINE static void
radiation_packet_check_star_cones(const struct spart *sp,
                                  const integertime_t ti_current) {}

__attribute__((always_inline)) INLINE static void radiation_packet_startup(
    const struct engine *e) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_refresh_frame_width(const struct engine *e) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_far_share_report(const struct engine *e) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_far_share_final(const struct engine *e) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_far_diagnostics(const struct engine *e) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_first_init_star(struct spart *sp) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_init_star_cones(struct spart *sp) {}

__attribute__((always_inline)) INLINE static void radiation_packet_star_density(
    struct spart *si, const struct part *pj, const float dx[3],
    const integertime_t ti_current) {}

__attribute__((always_inline)) INLINE static void
radiation_packet_star_book_emission(struct spart *sp, const float Delta_t) {}

#endif /* GEAR_SUBGRID_RADIATION_ISRF */

#endif /* SWIFT_RADIATION_PACKET_GEAR_H */
