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
#ifndef SWIFT_RADIATION_PROPAGATION_IACT_GEAR_H
#define SWIFT_RADIATION_PROPAGATION_IACT_GEAR_H

/**
 * @file src/feedback/GEAR/radiation_propagation_iact.h
 * @brief Gas-gas gradient- and force-loop hooks of the packet transport of the
 * ISRF. See theory/GEAR/Radiation/04_isrf_packet_transport.tex.
 */

#include "radiation.h"
#include "radiation_packet.h"

/**
 * @brief The constants of the packet transport, for the pair loops.
 *
 * @param fp The #feedback_props, or NULL.
 * @return The constants of the packet transport, or NULL.
 */
__attribute__((
    always_inline)) INLINE static const struct radiation_packet_constants *
feedback_get_radiation_packet_constants(const struct feedback_props *fp) {
  return fp == NULL ? NULL : &fp->ISRF_packet_constants;
}

#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV

#ifndef EXTRA_HYDRO_LOOP
#error "The GEAR density gradient needs a hydro scheme with EXTRA_HYDRO_LOOP."
#endif

/**
 * @brief Add the term of neighbour j to the density gradient sum of i.
 *
 * Difference form sum_j m_j (1 - rho_i / rho_j) W'(r / h_i) dx / r, which is
 * zero in uniform gas. #radiation_end_density_gradient applies h_i^-(d+1).
 * Two particles at one position give no term.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param pi Particle whose sum is updated.
 * @param pj Neighbour.
 */
__attribute__((always_inline)) INLINE static void
radiation_density_gradient_accumulate(const float r2, const float dx[3],
                                      const float hi, struct part *restrict pi,
                                      const struct part *restrict pj) {
  if (!(r2 > 0.f)) return;

  const float r = sqrtf(r2);
  float wi, wi_dx;
  kernel_deval(r / hi, &wi, &wi_dx);

  const float rho_i = hydro_get_comoving_density(pi);
  const float rho_j = hydro_get_comoving_density(pj);
  const float term = hydro_get_mass(pj) * (1.f - rho_i / rho_j) * wi_dx / r;
  for (int k = 0; k < 3; k++)
    pi->feedback_data.density_gradient_sum[k] += term * dx[k];
}

/**
 * @brief Gradient-loop density gradient sums of both particles, if the run
 * asks for them.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param constants The #radiation_packet_constants, or NULL.
 */
__attribute__((always_inline)) INLINE static void
radiation_density_gradient_iact(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj,
    const struct radiation_packet_constants *constants) {
  if (constants == NULL || !constants->density_gradient) return;

  const float dx_ij[3] = {-dx[0], -dx[1], -dx[2]};
  radiation_density_gradient_accumulate(r2, dx, hi, pi, pj);
  radiation_density_gradient_accumulate(r2, dx_ij, hj, pj, pi);
}

/**
 * @brief Gradient-loop density gradient sum of i only, if the run asks for
 * it. The visit of j adds its own term.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param pi Particle whose sum is updated.
 * @param pj Neighbour.
 * @param constants The #radiation_packet_constants, or NULL.
 */
__attribute__((always_inline)) INLINE static void
radiation_density_gradient_iact_nonsym(
    const float r2, const float dx[3], const float hi, struct part *restrict pi,
    const struct part *restrict pj,
    const struct radiation_packet_constants *constants) {
  if (constants != NULL && constants->density_gradient)
    radiation_density_gradient_accumulate(r2, dx, hi, pi, pj);
}

#endif /* GEAR_SUBGRID_RADIATION_SOBOLEV */

#ifdef GEAR_SUBGRID_RADIATION_ISRF

/* The reach of a sender is its own kernel support (inner part) and, for an
   active receiver, the rest of the kernel support of the receiver (outer
   part). With a one-sided gradient loop, the gradient loop adds the outer
   part of a sender in the visit of the receiver. With a two-sided gradient
   loop the visit of the sender reaches every receiver, so the activity of the
   receiver plays no role. */
#ifdef EXTRA_HYDRO_LOOP_TYPE2
#ifdef WITH_MPI
/* The packet hop is compiled without its reverse booking here, so the outer
   part of a foreign sender would be lost. */
#error \
    "The ISRF packet transport with a two-sided gradient loop needs a single rank."
#endif
#define RADIATION_PACKET_RECEIVER_ACTIVE(active) 1
#define RADIATION_PACKET_GRADIENT_WANT RADIATION_PACKET_REACH_ALL
#else
#define RADIATION_PACKET_RECEIVER_ACTIVE(active) (active)
#define RADIATION_PACKET_GRADIENT_WANT RADIATION_PACKET_REACH_INNER
#endif

/**
 * @brief Gradient-loop interaction between two particles (symmetric): the
 * gradient accumulators of the packet transport of both are updated, and their
 * density gradient sums if the run asks for them.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param a Current scale factor (unused, kept for interface conformance).
 * @param H Current Hubble parameter (unused, same reason).
 * @param constants The #radiation_packet_constants.
 */
__attribute__((always_inline)) INLINE static void runner_iact_isrf_gradient(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants) {

  radiation_density_gradient_iact(r2, dx, hi, hj, pi, pj, constants);

  /* The flag copies the run-wide switch (radiation_set_part_transport), so it
   * is the same for pj. */
  if (!pi->feedback_data.ISRF_packet_transport) return;

  const float dx_ij[3] = {-dx[0], -dx[1], -dx[2]};
  radiation_packet_gradient_accumulate(
      dx_ij, hi, hj, 1, RADIATION_PACKET_REACH_ALL, pi, pj, constants);
  radiation_packet_gradient_accumulate(
      dx, hj, hi, 1, RADIATION_PACKET_REACH_ALL, pj, pi, constants);
}

/**
 * @brief Gradient-loop interaction between two particles (non-symmetric):
 * particle i is updated and gathers its inner part of the reach. If j is
 * active, its outer part of the reach, which this visit of i is the only one to
 * see, is added to the accumulators of j. The density gradient sum, if the run
 * asks for it, is updated for i only.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle (only its outer part is added, if active).
 * @param a Current scale factor (unused, kept for interface conformance).
 * @param H Current Hubble parameter (unused, same reason).
 * @param constants The #radiation_packet_constants.
 * @param pj_active Is j active in this step?
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_isrf_gradient(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants,
    const int pj_active) {

  radiation_density_gradient_iact_nonsym(r2, dx, hi, pi, pj, constants);

  if (pi->feedback_data.ISRF_packet_transport) {
    const float dx_ij[3] = {-dx[0], -dx[1], -dx[2]};
    radiation_packet_gradient_accumulate(
        dx_ij, hi, hj, RADIATION_PACKET_RECEIVER_ACTIVE(pj_active),
        RADIATION_PACKET_GRADIENT_WANT, pi, pj, constants);
  }

#ifndef EXTRA_HYDRO_LOOP_TYPE2
  if (pj_active && pj->feedback_data.ISRF_packet_transport)
    radiation_packet_gradient_accumulate(
        dx, hj, hi, 1, RADIATION_PACKET_REACH_OUTER, pj, pi, constants);
#endif
}

/**
 * @brief Force-loop packet hop between two particles both updated by this
 * visit: each books its share into the other and gathers the other's field.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 * @param constants The #radiation_packet_constants.
 * @param book_i_to_j Book the share of i into j (j is local).
 * @param book_j_to_i Book the share of j into i (i is local).
 */
__attribute__((always_inline)) INLINE static void runner_iact_isrf_packet_hop(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants,
    const int book_i_to_j, const int book_j_to_i) {

  /* The flag copies the run-wide switch (radiation_set_part_transport), so it
   * is the same for pj. */
  if (!pi->feedback_data.ISRF_packet_transport) return;

  const float dx_ij[3] = {-dx[0], -dx[1], -dx[2]};
  if (book_i_to_j)
    radiation_packet_book_share(dx_ij, hi, hj, 1, RADIATION_PACKET_REACH_ALL,
                                pi, pj, a, H, constants);
  if (book_j_to_i)
    radiation_packet_book_share(dx, hj, hi, 1, RADIATION_PACKET_REACH_ALL, pj,
                                pi, a, H, constants);
  radiation_packet_gather_field(r2, hi, pi, pj);
  radiation_packet_gather_field(r2, hj, pj, pi);
}

/**
 * @brief Force-loop packet hop from the updated particle i into j; j's own
 * field joins the kernel mean of i.
 *
 * Books the same parts as #runner_iact_nonsym_isrf_gradient adds in the same
 * visit: the inner part of the share of i into j and, with @p reverse, the
 * outer part of the share of j into i. The visit of j may not reach i, so
 * the outer part of j is booked here.
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi Sender, active.
 * @param pj Receiver, active or not.
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 * @param constants The #radiation_packet_constants.
 * @param book Book the share (j is local and this is its booking visit).
 * @param reverse Book the outer part of the share of j into i: i is local and
 * j is active.
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_isrf_packet_hop(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants,
    const int book, const int reverse) {

  if (pi->feedback_data.ISRF_packet_transport) {
    radiation_packet_gather_field(r2, hi, pi, pj);
    if (book) {
      const float dx_ij[3] = {-dx[0], -dx[1], -dx[2]};
      radiation_packet_book_share(dx_ij, hi, hj, 1,
                                  RADIATION_PACKET_GRADIENT_WANT, pi, pj, a, H,
                                  constants);
    }
  }

#ifndef EXTRA_HYDRO_LOOP_TYPE2
  if (reverse && pj->feedback_data.ISRF_packet_transport)
    radiation_packet_book_share(dx, hj, hi, 1, RADIATION_PACKET_REACH_OUTER, pj,
                                pi, a, H, constants);
#endif
}

#else /* GEAR_SUBGRID_RADIATION_ISRF */

/* Without the part: the hydro loops keep their calls, which sum at most the
   density gradient. */

__attribute__((always_inline)) INLINE static void runner_iact_isrf_gradient(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants) {
#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV
  radiation_density_gradient_iact(r2, dx, hi, hj, pi, pj, constants);
#endif
}

__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_isrf_gradient(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants,
    const int pj_active) {
#ifdef GEAR_SUBGRID_RADIATION_SOBOLEV
  radiation_density_gradient_iact_nonsym(r2, dx, hi, pi, pj, constants);
#endif
}

__attribute__((always_inline)) INLINE static void runner_iact_isrf_packet_hop(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants,
    const int book_i_to_j, const int book_j_to_i) {}

__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_isrf_packet_hop(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const struct radiation_packet_constants *constants,
    const int book, const int reverse) {}

#endif /* GEAR_SUBGRID_RADIATION_ISRF */

#endif /* SWIFT_RADIATION_PROPAGATION_IACT_GEAR_H */
