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
#include "engine.h"
#include "hydro.h"
#include "kernel_hydro.h"
#include "radiation_packet_internal.h"
#include "random.h"
#include "star_gas_weights.h"

#if defined(HAVE_CHEALPIX)
#include <chealpix.h>
#endif

#include <math.h>
#include <stdint.h>
#include <string.h>

/* State set at start-up. */

/* The periodic box, set at start-up by radiation_packet_set_box(). */
static double radiation_packet_box_dim[3] = {0.0, 0.0, 0.0};
static int radiation_packet_box_periodic = 0;
static int radiation_packet_box_is_set = 0;

float radiation_packet_guard_scale = 0.f;

/* The redshift constants, set at start-up by radiation_packet_set_redshift().
 */
static double radiation_packet_speed_of_light = 0.0;
static double radiation_packet_weight_energy[ISRF_OPERATOR_COUNT] = {1.0, 1.0};
static double radiation_packet_weight_photon_LW = 0.0;
static int radiation_packet_redshift_is_set = 0;

/* Set once at start-up by radiation_packet_set_light_speed(). */
static double radiation_packet_arrival_per_length = 0.0;
double radiation_packet_limit_speed = 0.0;
static int radiation_packet_ticks_are_ln_a = 0;

/**
 * @brief Give the star emission the box, to wrap star-gas vectors.
 *
 * @param dim The box size.
 * @param periodic Is the box periodic?
 */
void radiation_packet_set_box(const double dim[3], const int periodic) {
  for (int k = 0; k < 3; k++) radiation_packet_box_dim[k] = dim[k];
  radiation_packet_box_periodic = periodic;
  radiation_packet_box_is_set = 1;
}

/**
 * @brief The periodic image of a separation that the pair loop selected.
 *
 * @param d The separation along an axis, from the absolute positions.
 * @param dx The loop's separation along that axis, which picks the image.
 * @param k The axis.
 * @return The separation of the image nearest to the loop's.
 */
__attribute__((always_inline)) INLINE static double
radiation_packet_periodic_image(const double d, const float dx, const int k) {
  if (radiation_packet_box_periodic) {
    const double wrap = d - (double)dx;
    if (wrap > 0.5 * radiation_packet_box_dim[k])
      return d - radiation_packet_box_dim[k];
    else if (wrap < -0.5 * radiation_packet_box_dim[k])
      return d + radiation_packet_box_dim[k];
  }
  return d;
}

/**
 * @brief Coordinate of a direction on one axis of the octant frame.
 *
 * @param frame Rotation matrix (row-major) from the box to the frame.
 * @param direction Direction in the box frame.
 * @param k The axis of the frame.
 * @return The coordinate, in double.
 */
__attribute__((always_inline)) INLINE static double
radiation_packet_frame_coordinate(const float frame[9],
                                  const float direction[3], const int k) {
  return (double)frame[3 * k + 0] * (double)direction[0] +
         (double)frame[3 * k + 1] * (double)direction[1] +
         (double)frame[3 * k + 2] * (double)direction[2];
}

/**
 * @brief Rotation matrix of a unit quaternion drawn from three uniform random
 * numbers (Shoemake 1992), a uniform random rotation.
 *
 * @param u1 Uniform random number in [0, 1).
 * @param u2 Uniform random number in [0, 1).
 * @param u3 Uniform random number in [0, 1).
 * @param Q (return) The matrix.
 */
__attribute__((always_inline)) INLINE static void
radiation_packet_random_rotation(const double u1, const double u2,
                                 const double u3, double Q[3][3]) {
  const double a = sqrt(1.0 - u1);
  const double b = sqrt(u1);
  const double qx = a * sin(2.0 * M_PI * u2);
  const double qy = a * cos(2.0 * M_PI * u2);
  const double qz = b * sin(2.0 * M_PI * u3);
  const double qw = b * cos(2.0 * M_PI * u3);

  Q[0][0] = 1.0 - 2.0 * (qy * qy + qz * qz);
  Q[0][1] = 2.0 * (qx * qy - qz * qw);
  Q[0][2] = 2.0 * (qx * qz + qy * qw);
  Q[1][0] = 2.0 * (qx * qy + qz * qw);
  Q[1][1] = 1.0 - 2.0 * (qx * qx + qz * qz);
  Q[1][2] = 2.0 * (qy * qz - qx * qw);
  Q[2][0] = 2.0 * (qx * qz - qy * qw);
  Q[2][1] = 2.0 * (qy * qz + qx * qw);
  Q[2][2] = 1.0 - 2.0 * (qx * qx + qy * qy);
}

/**
 * @brief Give the reach margin the widest cell frame of the pair loops.
 *
 * The loops form `dx` from positions measured from a cell corner, up to `2 W`
 * away for the first particle and `W` for the second, plus the drift. The
 * rebuild criterion limits the sum of the two drifts to `W - R` (cell.h), so
 * `|pi| + |pj|` of an axis is at most `4 W`. This needs a hydro pair task to
 * limit the drift: the rare gas cell with 26 empty neighbours has none
 * (engine_maketasks.c). See #radiation_packet_reach_guard for the resulting
 * rounding error of `r2`. The width changes at every regrid, so it is
 * refreshed at every rebuild.
 *
 * @param width Largest width of a top-level cell, comoving. 0 or less
 * leaves the margin at #RADIATION_PACKET_REACH_GUARD.
 */
void radiation_packet_set_frame_width(const double width) {
  radiation_packet_guard_scale =
      width > 0. ? (float)(RADIATION_PACKET_REACH_GUARD_PER_SUPPORT *
                           RADIATION_PACKET_FRAME_WIDTHS * width / kernel_gamma)
                 : 0.f;
}

/**
 * @brief Give the redshift of a share the speed of light and the band-edge
 * weights.
 *
 * @param speed_of_light The speed of light, internal units.
 * @param weight_PE #feedback_props.band_edge_weight_PE.
 * @param weight_LW #feedback_props.band_edge_weight_LW.
 * @param photon_weight_LW #feedback_props.band_edge_photon_weight_LW.
 */
void radiation_packet_set_redshift(const double speed_of_light,
                                   const double weight_PE,
                                   const double weight_LW,
                                   const double photon_weight_LW) {
  radiation_packet_speed_of_light = speed_of_light;
  radiation_packet_weight_energy[ISRF_OPERATOR_PE] = weight_PE;
  radiation_packet_weight_energy[ISRF_OPERATOR_LW] = weight_LW;
  radiation_packet_weight_photon_LW = photon_weight_LW;
  radiation_packet_redshift_is_set = 1;
}

/**
 * @brief Limit the speed of the light of a share, or lift the limit.
 *
 * A share booked over the physical path `L` arrives `L / limit_speed` after
 * its sender's arrival time. That time is counted in integer times: a tick is
 * `time_base` in a static box and a step of `ln a` in a cosmological one,
 * where the delay is `H L / limit_speed` ticks of `ln a`, the rate of the
 * start of the hop.
 *
 * @param limit_speed The limit speed in internal units. 0 or less lifts the
 * limit.
 * @param time_base Length of one integer time, in time units (static) or in
 * `ln a` (cosmological).
 * @param cosmological Are the integer times steps of `ln a`?
 */
void radiation_packet_set_light_speed(const double limit_speed,
                                      const double time_base,
                                      const int cosmological) {
  radiation_packet_limit_speed = limit_speed > 0.0 ? limit_speed : 0.0;
  radiation_packet_arrival_per_length =
      limit_speed > 0.0 ? 1.0 / (limit_speed * time_base) : 0.0;
  radiation_packet_ticks_are_ln_a = cosmological;
}

/**
 * @brief Time, in integer times, that the light needs for a path at the limit
 * speed.
 *
 * In a cosmological run the delay uses the Hubble rate at the start of the
 * hop. With a falling rate (`q > 0`) the true delay in `ln a` is a little
 * shorter and the share arrives late by a second-order term. In an
 * accelerating phase (`q < 0`) the rate grows, the true delay is longer, and
 * the share arrives early by the term `zeta^2 q / 2` of `ln a`, with
 * `zeta = H path / c`. It is negligible for a hop of a few smoothing lengths
 * (`zeta` of order 1e-4 or less).
 *
 * @param path_phys Physical length of the path.
 * @param H Current Hubble rate. Read only in a cosmological run.
 * @param constants The #radiation_packet_constants.
 * @return The delay, 0 if the speed is not limited.
 */
double radiation_packet_arrival_delay(
    const double path_phys, const double H,
    const struct radiation_packet_constants *constants) {
  if (!constants->light_speed_limited) return 0.0;
  return path_phys * radiation_packet_arrival_per_length *
         (radiation_packet_ticks_are_ln_a ? H : 1.0);
}

/**
 * @brief Light time of a path to a receiver that moves away from the sender.
 *
 * A receiver that moves away at speed `u` is reached by the front at `v - u`,
 * so #radiation_packet_arrival_delay is multiplied by `v / (v - u)`. A
 * receiver that moves towards the sender is treated as at rest. The factor is
 * limited to #RADIATION_PACKET_RECEDING_MAX_FACTOR: a receiver faster than
 * `(1 - 1 / factor) v` gets the light at that delay, earlier than the front
 * reaches it in the frame of the origin. The limit applies in the gas frame.
 * #radiation_packet_step_diagnostics reports each such delivery.
 *
 * @param path_phys Physical length of the path.
 * @param H Current Hubble rate. Read only in a cosmological run.
 * @param closing_speed Physical speed of the receiver away from the sender,
 * along the path. Negative values are taken as 0.
 * @param constants The #radiation_packet_constants.
 * @return The delay, 0 if the speed is not limited.
 */
double radiation_packet_arrival_delay_receding(
    const double path_phys, const double H, const double closing_speed,
    const struct radiation_packet_constants *constants) {
  const double base = radiation_packet_arrival_delay(path_phys, H, constants);
  if (!(closing_speed > 0.0)) return base;

  const double v = radiation_packet_limit_speed;
  if (v - closing_speed < (1. / RADIATION_PACKET_RECEDING_MAX_FACTOR) * v) {
    radiation_packet_count_clamp();
    return base * RADIATION_PACKET_RECEDING_MAX_FACTOR;
  }

  return base * v / (v - closing_speed);
}

/**
 * @brief Give the reach margin the cell width of the current top-level grid.
 * Called at every rebuild, because a regrid changes the width.
 *
 * @param e The #engine.
 */
void radiation_packet_refresh_frame_width(const struct engine *e) {
  const struct space *s = e->s;
  radiation_packet_set_frame_width(
      fmax(s->width[0], fmax(s->width[1], s->width[2])));
}

/**
 * @brief Redshift of a share over its path in an expanding box.
 *
 * With the redshift depth `zeta = H path_phys / c`, the energy of band `b`
 * falls as `exp(-w_b zeta)`, `w_b` the band-edge weight. The LW energy loses `w
 * - 1` of its `w` parts through the 11.2 eV edge into the PE band, as the fluid
 * transport does. The LW photon number falls as `exp(-w_N zeta)` and the
 * photons it loses enter the PE band in units of the PE lower edge. The PE
 * photon number loses photons at the rate `(w_PE - 1) E / (N E_lo)`, from its
 * own mean photon energy, which has no table value. Photons are `N E_lo`.
 *
 * @param H Current Hubble rate. 0 or less changes nothing.
 * @param path_phys Physical path length of the share.
 * @param energy (in/out) Energy of the share per band.
 * @param photons (in/out) Photon number of the share per band, `N E_lo`.
 * @param lost_energy (return) Energy removed from each band, minus the energy
 * it gained from the other band.
 * @param lost_photons (return) Photon number removed, as #lost_energy.
 */
void radiation_packet_redshift_share(const double H, const double path_phys,
                                     double energy[ISRF_OPERATOR_COUNT],
                                     double photons[ISRF_OPERATOR_COUNT],
                                     double lost_energy[ISRF_OPERATOR_COUNT],
                                     double lost_photons[ISRF_OPERATOR_COUNT]) {

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    lost_energy[b] = 0.0;
    lost_photons[b] = 0.0;
  }

  if (!radiation_packet_redshift_is_set)
    error("The packet redshift was not given the speed of light.");

  const double zeta = H * path_phys / radiation_packet_speed_of_light;
  if (!(zeta > 0.0)) return;

  const double w_PE = radiation_packet_weight_energy[ISRF_OPERATOR_PE];
  const double w_LW = radiation_packet_weight_energy[ISRF_OPERATOR_LW];

  /* The PE photon rate is fixed by the energy and photons before the step. */
  double loss_PE_photons = 0.0;
  if (energy[ISRF_OPERATOR_PE] > 0.0 && photons[ISRF_OPERATOR_PE] > 0.0) {
    const double w_n_PE =
        (w_PE - 1.0) * energy[ISRF_OPERATOR_PE] / photons[ISRF_OPERATOR_PE];
    loss_PE_photons = -photons[ISRF_OPERATOR_PE] * expm1(-w_n_PE * zeta);
  }

  const double loss_PE = -energy[ISRF_OPERATOR_PE] * expm1(-w_PE * zeta);
  const double loss_LW = -energy[ISRF_OPERATOR_LW] * expm1(-w_LW * zeta);
  const double loss_LW_photons =
      -photons[ISRF_OPERATOR_LW] *
      expm1(-radiation_packet_weight_photon_LW * zeta);

  /* Gain of the PE band: what the LW band loses through its lower edge. */
  const double gain_PE = loss_LW * (w_LW - 1.0) / w_LW;
  const double gain_PE_photons =
      loss_LW_photons *
      (RADIATION_PE_BAND_LOWER_EDGE_CGS / RADIATION_LW_BAND_LOWER_EDGE_CGS);

  energy[ISRF_OPERATOR_PE] += gain_PE - loss_PE;
  energy[ISRF_OPERATOR_LW] -= loss_LW;
  photons[ISRF_OPERATOR_PE] += gain_PE_photons - loss_PE_photons;
  photons[ISRF_OPERATOR_LW] -= loss_LW_photons;

  lost_energy[ISRF_OPERATOR_PE] = loss_PE - gain_PE;
  lost_energy[ISRF_OPERATOR_LW] = loss_LW;
  lost_photons[ISRF_OPERATOR_PE] = loss_PE_photons - gain_PE_photons;
  lost_photons[ISRF_OPERATOR_LW] = loss_LW_photons;
}

/**
 * @brief Relative cut of the squared radius of a reach with smoothing length
 * `h`.
 *
 * The caller's `dx` is formed from float positions measured from a cell corner,
 * so the relative error of `r2` at the edge is at most
 * `sqrt(3) 2^-23 S` plus the other roundings of the distance, with
 * `S = 4 W / (kernel_gamma h)` (#radiation_packet_set_frame_width). The cut is
 * #RADIATION_PACKET_REACH_GUARD, which holds the other roundings, plus
 * #RADIATION_PACKET_REACH_GUARD_PER_SUPPORT times `S`, and at most 0.5.
 *
 * @param h Comoving smoothing length of the radius.
 * @return The relative cut.
 */
__attribute__((always_inline)) INLINE static float radiation_packet_reach_guard(
    const float h) {

  if (!(radiation_packet_guard_scale > 0.f))
    return RADIATION_PACKET_REACH_GUARD;

  const float g = RADIATION_PACKET_REACH_GUARD +
                  (h > 0.f ? radiation_packet_guard_scale / h : 1.f);
  return g < 0.5f ? g : 0.5f;
}

/**
 * @brief Is a receiver in the reach of a sender, and in which part of it?
 *
 * The inner part is the kernel support of the sender. The outer part is the
 * rest of the kernel support of the receiver, and it counts only for an
 * active receiver: the gradient loop reaches it from the visit of that
 * receiver, which exists only when the receiver is updated. Both radii are
 * cut by #radiation_packet_reach_guard so that every caller's own filter, which
 * may round `r2` differently, contains the reach. The margin grows with the
 * width of the cell frames of the loops.
 *
 * @param r2 Square distance, computed in the caller of this function from the
 * weight vector of #radiation_packet_weight_vector.
 * @param h_sender Comoving smoothing length of the sender.
 * @param h_receiver Comoving smoothing length of the receiver.
 * @param is_receiver_active Is the receiver active in this step?
 * @param want The part asked for: #RADIATION_PACKET_REACH_INNER,
 * #RADIATION_PACKET_REACH_OUTER or #RADIATION_PACKET_REACH_ALL.
 * @return 1 if the receiver is in the part asked for.
 */
__attribute__((always_inline)) INLINE static int radiation_packet_in_reach(
    const float r2, const float h_sender, const float h_receiver,
    const int is_receiver_active, const int want) {

  const float cut_s =
      (1.f - radiation_packet_reach_guard(h_sender)) * kernel_gamma2;
  const int inner = r2 < cut_s * h_sender * h_sender;
  const int outer = !inner && is_receiver_active &&
                    r2 < (1.f - radiation_packet_reach_guard(h_receiver)) *
                             kernel_gamma2 * h_receiver * h_receiver;

  if (want == RADIATION_PACKET_REACH_INNER) return inner;
  if (want == RADIATION_PACKET_REACH_OUTER) return outer;
  return inner || outer;
}

/**
 * @brief Transmission weight `V W(r, H) max(0, mu)^p` of a sender towards
 * one neighbour, with `mu` the cosine between the hop and the packet
 * direction, `V = mass / rho` the comoving volume of the neighbour and
 * `H = max(h_sender, h_receiver)`. The expansion factor of the comoving density
 * is common to all neighbours and cancels in the shares.
 *
 * The sum over the neighbours is the SPH quadrature of the integral of
 * `W mu^p`, so the share to a side follows the solid angle and not the number
 * of neighbours there.
 *
 * Exactly 0 for `mu <= RADIATION_PACKET_MU_MIN`, for `r = 0` and outside the
 * part of the reach asked for (#radiation_packet_in_reach). The kernel does not
 * depend on the activity of the receiver: only the membership of the outer part
 * does. Kept out of line so that the gradient loop and the force loop evaluate
 * the same compiled arithmetic, `mass / rho` and the distance included: a
 * caller's `r2` may be contracted differently at each call site.
 *
 * @param dx Comoving vector from the sender to the neighbour.
 * @param h_sender Comoving smoothing length of the sender.
 * @param h_receiver Comoving smoothing length of the neighbour.
 * @param is_receiver_active Is the neighbour active in this step?
 * @param want The part of the reach asked for.
 * @param n Unit direction of the packet.
 * @param power Power `p` of the cone.
 * @param mass Mass of the neighbour.
 * @param rho Comoving density snapshot `rho_prev` of the neighbour.
 * @return The weight.
 */
__attribute__((noinline)) float radiation_packet_transmission_weight(
    const float dx[3], const float h_sender, const float h_receiver,
    const int is_receiver_active, const int want, const float n[3],
    const float power, const float mass, const float rho) {

  const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

  if (!(r2 > 0.f) || !radiation_packet_in_reach(r2, h_sender, h_receiver,
                                                is_receiver_active, want))
    return 0.f;

  const float r = sqrtf(r2);
  const float mu = (dx[0] * n[0] + dx[1] * n[1] + dx[2] * n[2]) / r;
  if (mu <= RADIATION_PACKET_MU_MIN) return 0.f;

  const float h_inv = 1.f / fmaxf(h_sender, h_receiver);

  float w;
  kernel_eval(r * h_inv, &w);

  return (mass / rho) * w * pow_dimension(h_inv) * powf(mu, power);
}

/**
 * @brief Vector from a sender to a neighbour for the transmission weight,
 * from the absolute positions in double.
 *
 * The gradient and the force loops form their own `dx` in the frames of the
 * cells they run in, and the two can differ by an ulp. The weight is very
 * sensitive to that near the kernel edge. This vector depends only on the two
 * positions, so both loops agree on the weight of every pair they both visit.
 * The loop's `dx` only picks the periodic image. The box comes from
 * #radiation_packet_set_box, called in `engine_config` on every rank; without
 * it the box is not periodic and no image is chosen.
 *
 * @param sender The sender.
 * @param receiver The neighbour.
 * @param dx The loop's comoving vector from the sender to the neighbour.
 * @param out (return) The vector, comoving.
 */
__attribute__((noinline)) void radiation_packet_weight_vector(
    const struct part *sender, const struct part *receiver, const float dx[3],
    float out[3]) {
  for (int k = 0; k < 3; k++) {
    out[k] = (float)radiation_packet_periodic_image(
        receiver->x[k] - sender->x[k], dx[k], k);
  }
}

/**
 * @brief Octant of the fixed frame that holds a direction: the reception slot
 * of the light that travels along it.
 *
 * Bit `k` of the result is set when the component `k` of the direction in the
 * frame is zero or positive, so a direction on a border goes to the positive
 * side whatever the sign of its zero. Directions more than 90 degrees apart are
 * never in one octant; exactly 90 degrees can be. The octant of the opposite
 * direction is `7 - octant`, except on a border. Kept out of line, so that
 * every caller bins with the same compiled arithmetic. The components are
 * formed in double.
 *
 * @param frame Rotation matrix (row-major) from the box to the frame.
 * @param direction Direction in the box frame. Need not be a unit vector.
 * @return The octant, in [0, 8).
 */
__attribute__((noinline)) int radiation_packet_octant(
    const float frame[9], const float direction[3]) {

  int octant = 0;

  for (int k = 0; k < 3; k++) {
    const double q = radiation_packet_frame_coordinate(frame, direction, k);
    if (q >= 0.0) octant |= 1 << k;
  }

  return octant;
}

/**
 * @brief Reception slot that holds a direction: the cell of the partition of
 * the sphere, fixed in the octant frame, that contains it.
 *
 * The cells have equal solid angle and are convex cones, so the mean of
 * directions in one cell is in it. With 8 slots the cells are the octants
 * (#radiation_packet_octant). With 12 they are the faces of a rhombic
 * dodecahedron: slot `4 m + 2 a + b`, `m` the frame axis of smallest absolute
 * coordinate (the lowest on a tie), `a` and `b` 1 for a coordinate that is zero
 * or positive on the other two axes in axis order. With 16 slot `o + 8 h`, `o`
 * the octant and `h` 1 when the absolute second frame coordinate exceeds the
 * absolute first. With 24 they are the faces of a tetrakis hexahedron: slot
 * `4 (2 m + s) + 2 t + b`, `m` the frame axis of largest absolute coordinate
 * (the lowest on a tie), `s` 1 for a zero or positive coordinate on it, `t`
 * 1 when the absolute coordinate on the first of the two other axes in axis
 * order is at least that on the second, `b` 1 for a zero or positive
 * coordinate on the larger of the two. With 48 they are the faces of a
 * disdyakis dodecahedron: slot `8 (2 m + s) + 4 t + 2 b + c`, `c` 1 for a
 * zero or positive coordinate on the smaller of the two. A tie goes to the
 * same side whatever the sign of a zero. Kept out of line, as
 * #radiation_packet_octant.
 *
 * @param frame Rotation matrix (row-major) from the box to the frame.
 * @param direction Direction in the box frame. Need not be a unit vector.
 * @return The slot, in [0, RADIATION_PACKET_SLOTS).
 */
__attribute__((noinline)) int radiation_packet_slot(const float frame[9],
                                                    const float direction[3]) {

#if RADIATION_PACKET_SLOTS == 8
  return radiation_packet_octant(frame, direction);
#else
  double q[3];
  for (int k = 0; k < 3; k++)
    q[k] = radiation_packet_frame_coordinate(frame, direction, k);
#if RADIATION_PACKET_SLOTS == 16
  int slot = 0;
  for (int k = 0; k < 3; k++)
    if (q[k] >= 0.0) slot |= 1 << k;
  if (fabs(q[1]) > fabs(q[0])) slot |= 8;
  return slot;
#elif RADIATION_PACKET_SLOTS == 24 || RADIATION_PACKET_SLOTS == 48
  int m = 0;
  if (fabs(q[1]) > fabs(q[m])) m = 1;
  if (fabs(q[2]) > fabs(q[m])) m = 2;
  const int i = (m == 0) ? 1 : 0;
  const int j = (m == 2) ? 1 : 2;
  const int first_is_larger = fabs(q[i]) >= fabs(q[j]);
  const int big = first_is_larger ? i : j;
#if RADIATION_PACKET_SLOTS == 24
  return 4 * (2 * m + (q[m] >= 0.0)) + 2 * first_is_larger + (q[big] >= 0.0);
#else
  const int small = first_is_larger ? j : i;
  return 8 * (2 * m + (q[m] >= 0.0)) + 4 * first_is_larger +
         2 * (q[big] >= 0.0) + (q[small] >= 0.0);
#endif
#else
  int m = 0;
  if (fabs(q[1]) < fabs(q[m])) m = 1;
  if (fabs(q[2]) < fabs(q[m])) m = 2;
  const int i = (m == 0) ? 1 : 0;
  const int j = (m == 2) ? 1 : 2;
  return 4 * m + 2 * (q[i] >= 0.0) + (q[j] >= 0.0);
#endif
#endif
}

/**
 * @brief Distance of a direction from the nearest border of its slot, as the
 * sine of the angle to the nearest border plane.
 *
 * Used by the debug check of #radiation_packet_check_slot_direction to skip
 * directions that rounding to float can move across a border. For 12, 24 and 48
 * slots it is conservative: it takes the border between every pair of absolute
 * coordinates.
 *
 * @param frame Rotation matrix (row-major) from the box to the frame.
 * @param direction Direction in the box frame.
 * @return The distance, 0 on a border, at most 1.
 */
double radiation_packet_slot_border_distance(const float frame[9],
                                             const float direction[3]) {

  double a[3];
  double norm2 = 0.0;
  for (int k = 0; k < 3; k++) {
    const double q = radiation_packet_frame_coordinate(frame, direction, k);
    a[k] = fabs(q);
    norm2 += q * q;
  }

  const double norm = sqrt(norm2);
  if (!(norm > 0.0)) return 0.0;

  double d = 1.0;
#if RADIATION_PACKET_SLOTS == 8 || RADIATION_PACKET_SLOTS == 16 || \
    RADIATION_PACKET_SLOTS == 48
  for (int k = 0; k < 3; k++) d = fmin(d, a[k]);
#endif
#if RADIATION_PACKET_SLOTS == 16
  d = fmin(d, fabs(a[0] - a[1]) * M_SQRT1_2);
#elif RADIATION_PACKET_SLOTS == 12 || RADIATION_PACKET_SLOTS == 24 || \
    RADIATION_PACKET_SLOTS == 48
  for (int k = 0; k < 3; k++)
    d = fmin(d, fabs(a[k] - a[(k + 1) % 3]) * M_SQRT1_2);
#endif

  return d / norm;
}

/**
 * @brief Build the rotation matrix of the octant frame.
 *
 * The matrix is `Rz(a_z) Ry(a_y) Rx(a_x)`. A positive seed offset composes it
 * with a rotation drawn uniformly from that seed (Shoemake 1992), so that
 * repeats of a run use independent frames.
 *
 * @param angles_deg Rotation angles about x, y and z, in degrees.
 * @param seed_offset Seed of the extra rotation. 0 for none.
 * @param frame (return) The matrix, row-major.
 */
void radiation_packet_build_octant_frame(const float angles_deg[3],
                                         const int seed_offset,
                                         float frame[9]) {

  const double to_rad = M_PI / 180.0;
  const double cx = cos(angles_deg[0] * to_rad);
  const double sx = sin(angles_deg[0] * to_rad);
  const double cy = cos(angles_deg[1] * to_rad);
  const double sy = sin(angles_deg[1] * to_rad);
  const double cz = cos(angles_deg[2] * to_rad);
  const double sz = sin(angles_deg[2] * to_rad);

  const double Rx[3][3] = {{1., 0., 0.}, {0., cx, -sx}, {0., sx, cx}};
  const double Ry[3][3] = {{cy, 0., sy}, {0., 1., 0.}, {-sy, 0., cy}};
  const double Rz[3][3] = {{cz, -sz, 0.}, {sz, cz, 0.}, {0., 0., 1.}};

  double A[3][3];
  double R[3][3];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      A[i][j] = 0.;
      for (int k = 0; k < 3; k++) A[i][j] += Ry[i][k] * Rx[k][j];
    }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      R[i][j] = 0.;
      for (int k = 0; k < 3; k++) R[i][j] += Rz[i][k] * A[k][j];
    }

  if (seed_offset > 0) {
    const double u1 =
        random_unit_interval(seed_offset, 0, random_number_ISRF_octant_frame);
    const double u2 =
        random_unit_interval(seed_offset, 1, random_number_ISRF_octant_frame);
    const double u3 =
        random_unit_interval(seed_offset, 2, random_number_ISRF_octant_frame);
    double Q[3][3];
    radiation_packet_random_rotation(u1, u2, u3, Q);

    double C[3][3];
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        C[i][j] = 0.;
        for (int k = 0; k < 3; k++) C[i][j] += Q[i][k] * R[k][j];
      }

    memcpy(R, C, sizeof(R));
  }

  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) frame[3 * i + j] = (float)R[i][j];
}

/**
 * @brief Emission cone of a gas neighbour of a star: the HEALPix nside 1
 * pixel of the direction from the star to the gas, in a random frame drawn
 * from the star's ID and the start of its step.
 *
 * Kept out of line, so that the density loop and the feedback loop of the star,
 * on any rank, use the same arithmetic.
 *
 * @param star_id ID of the star.
 * @param ti_begin Start of the star's step.
 * @param dx Comoving vector from the gas to the star (star - gas).
 * @return The cone, in [0, RADIATION_PACKET_EMISSION_CONES).
 */
__attribute__((noinline)) int radiation_packet_emission_cone(
    const long long star_id, const integertime_t ti_begin, const double dx[3]) {

#if defined(HAVE_CHEALPIX)
  if (dx[0] == 0.0 && dx[1] == 0.0 && dx[2] == 0.0) return 0;

  const integertime_t ti = 3 * ti_begin;
  const double u1 =
      random_unit_interval(star_id, ti, random_number_ISRF_emission_frame);
  const double u2 =
      random_unit_interval(star_id, ti + 1, random_number_ISRF_emission_frame);
  const double u3 =
      random_unit_interval(star_id, ti + 2, random_number_ISRF_emission_frame);

  double Q[3][3];
  radiation_packet_random_rotation(u1, u2, u3, Q);

  const double d0 = -dx[0];
  const double d1 = -dx[1];
  const double d2 = -dx[2];
  double dir[3];
  for (int i = 0; i < 3; i++)
    dir[i] = Q[i][0] * d0 + Q[i][1] * d1 + Q[i][2] * d2;

  int64_t ipix = 0;
  vec2pix_ring64(1, dir, &ipix);
  return (int)ipix;
#else
  error("The ISRF packet emission needs the HEALPix C library.");
  return 0;
#endif
}

/**
 * @brief Emission cone and weight of a gas neighbour of a star.
 *
 * The star-gas vector is taken in double from the absolute positions; the
 * float @p dx of the runner only picks the periodic image. Both star loops call
 * this out-of-line function on the same positions, so they agree bit for bit on
 * the cone, the weight and the receivers, whatever path the runner took.
 *
 * @param si The star.
 * @param pj The gas neighbour.
 * @param dx The runner's comoving vector from the gas to the star.
 * @param ti_begin Start of the star's step.
 * @param d (return) Comoving vector from the gas to the star, in double.
 * @param q (return) Distance over the star's kernel support.
 * @param weight (return) Tent weight, 0 when the gas is not a receiver:
 * beyond #RADIATION_PACKET_EMISSION_EDGE or with no density.
 * @return The emission cone.
 */
__attribute__((noinline)) int radiation_packet_star_gas_weight(
    const struct spart *si, const struct part *pj, const float dx[3],
    const integertime_t ti_begin, double d[3], double *q, double *weight) {

  if (!radiation_packet_box_is_set)
    error("The packet emission was not given the box size.");

  for (int k = 0; k < 3; k++) {
    d[k] = radiation_packet_periodic_image(si->x[k] - pj->x[k], dx[k], k);
  }

  const double r = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  const double u = r / (double)si->h;
  *q = u * (double)kernel_gamma_inv;
  *weight = 0.0;

  if (*q < RADIATION_PACKET_EMISSION_EDGE)
    *weight = star_gas_tent_weight(*q, (double)hydro_get_mass(pj),
                                   (double)hydro_get_comoving_density(pj));

  return radiation_packet_emission_cone(si->id, ti_begin, d);
}
