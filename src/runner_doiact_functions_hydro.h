/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *               2016 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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

/* Before including this file, define FUNCTION, which is the
   name of the interaction function. This creates the interaction functions
   runner_dopair_FUNCTION, runner_dopair_FUNCTION_naive, runner_doself_FUNCTION,
   and runner_dosub_FUNCTION calling the pairwise interaction function
   runner_iact_FUNCTION. */

#include "engine.h"
#include "runner.h"
#include "runner_doiact_hydro.h"

/**
 * @brief Compute the interactions between a cell pair (non-symmetric case).
 *
 * Inefficient version using a brute-force algorithm.
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_lo Only consider particles with h >= h_lo.
 * @param h_hi Only consider particles with h < h_hi.
 */
void DOPAIR1_NAIVE(struct runner *r, const struct cell *restrict ci,
                   const struct cell *restrict cj, const float h_lo,
                   const float h_hi) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(ci, e) && !CELL_IS_ACTIVE(cj, e)) return;

  /* Cosmological terms */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  const int count_i = ci->hydro.count;
  const int count_j = cj->hydro.count;
  struct part *restrict parts_i = ci->hydro.parts;
  struct part *restrict parts_j = cj->hydro.parts;

#ifdef SWIFT_DEBUG_CHECKS
  if (ci->dmin != cj->dmin) error("Cells of different size!");
#endif

  /* Get the relative distance between the pairs, wrapping. */
  double shift[3] = {0.0, 0.0, 0.0};
  for (int k = 0; k < 3; k++) {
    if (cj->loc[k] - ci->loc[k] < -e->s->dim[k] / 2)
      shift[k] = e->s->dim[k];
    else if (cj->loc[k] - ci->loc[k] > e->s->dim[k] / 2)
      shift[k] = -e->s->dim[k];
  }

  /* Loop over the parts in ci. */
  for (int pid = 0; pid < count_i; pid++) {

    /* Get a hold of the ith part in ci. */
    struct part *restrict pi = &parts_i[pid];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    const int pi_active = PART_IS_ACTIVE(pi, e);
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;
    const float pix[3] = {(float)(pi->x[0] - (cj->loc[0] + shift[0])),
                          (float)(pi->x[1] - (cj->loc[1] + shift[1])),
                          (float)(pi->x[2] - (cj->loc[2] + shift[2]))};

    /* Loop over the parts in cj. */
    for (int pjd = 0; pjd < count_j; pjd++) {

      /* Get a pointer to the jth particle. */
      struct part *restrict pj = &parts_j[pjd];

      /* Skip inhibited particles. */
      if (part_is_inhibited(pj, e)) continue;

      const int pj_active = PART_IS_ACTIVE(pj, e);
      const float hj = pj->h;
      const float hjg2 = hj * hj * kernel_gamma2;

      /* Compute the pairwise distance. */
      const float pjx[3] = {(float)(pj->x[0] - cj->loc[0]),
                            (float)(pj->x[1] - cj->loc[1]),
                            (float)(pj->x[2] - cj->loc[2])};
      float dx[3] = {pix[0] - pjx[0], pix[1] - pjx[1], pix[2] - pjx[2]};
      const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
      /* Check that particles have been drifted to the current time */
      if (pi->ti_drift != e->ti_current)
        error("Particle pi not drifted to current time");
      if (pj->ti_drift != e->ti_current)
        error("Particle pj not drifted to current time");
#endif

      const int doi = pi_active && (r2 < hig2) && (hi >= h_lo) && (hi < h_hi);
      const int doj = pj_active && (r2 < hjg2) && (hj >= h_lo) && (hj < h_hi);

      /* Hit or miss? */
      if (doi) {

#ifdef SWIFT_DEBUG_CHECKS
        if (hi < h_lo || hi >= h_hi) error("Inappropriate h for this level!");
#endif

        IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
        IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
#endif
      }
      if (doj) {

#ifdef SWIFT_DEBUG_CHECKS
        if (hj < h_lo || hj >= h_hi) error("Inappropriate h for this level!");
#endif

        dx[0] = -dx[0];
        dx[1] = -dx[1];
        dx[2] = -dx[2];

        IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
        IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
#endif
      }
    } /* loop over the parts in cj. */
  } /* loop over the parts in ci. */

  TIMER_TOC(TIMER_DOPAIR);
}

/**
 * @brief Compute the interactions between a cell pair (symmetric case).
 *
 * Inefficient version using a brute-force algorithm.
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_lo Only consider pairs with max(h_i, h_j) >= h_lo.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 */
void DOPAIR2_NAIVE(struct runner *r, const struct cell *restrict ci,
                   const struct cell *restrict cj, const float h_lo,
                   const float h_hi) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT) || \
    (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if CHEMISTRY_FLUX_LOOP
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
  const int local_i = ci->nodeID == e->nodeID;
  const int local_j = cj->nodeID == e->nodeID;
#endif

  TIMER_TIC;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(ci, e) && !CELL_IS_ACTIVE(cj, e)) return;

  /* Cosmological terms */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  const int count_i = ci->hydro.count;
  const int count_j = cj->hydro.count;
  struct part *restrict parts_i = ci->hydro.parts;
  struct part *restrict parts_j = cj->hydro.parts;

  /* Get the relative distance between the pairs, wrapping. */
  double shift[3] = {0.0, 0.0, 0.0};
  for (int k = 0; k < 3; k++) {
    if (cj->loc[k] - ci->loc[k] < -e->s->dim[k] / 2)
      shift[k] = e->s->dim[k];
    else if (cj->loc[k] - ci->loc[k] > e->s->dim[k] / 2)
      shift[k] = -e->s->dim[k];
  }

  /* Loop over the parts in ci. */
  for (int pid = 0; pid < count_i; pid++) {

    /* Get a hold of the ith part in ci. */
    struct part *restrict pi = &parts_i[pid];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    const int pi_active = PART_IS_ACTIVE(pi, e);
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;
    const float pix[3] = {(float)(pi->x[0] - (cj->loc[0] + shift[0])),
                          (float)(pi->x[1] - (cj->loc[1] + shift[1])),
                          (float)(pi->x[2] - (cj->loc[2] + shift[2]))};

    /* Loop over the parts in cj. */
    for (int pjd = 0; pjd < count_j; pjd++) {

      /* Get a pointer to the jth particle. */
      struct part *restrict pj = &parts_j[pjd];

      /* Skip inhibited particles. */
      if (part_is_inhibited(pj, e)) continue;

      const int pj_active = PART_IS_ACTIVE(pj, e);
      const float hj = pj->h;
      const float hjg2 = hj * hj * kernel_gamma2;
      const float h_pair = max(hi, hj);

      /* Compute the pairwise distance. */
      const float pjx[3] = {(float)(pj->x[0] - cj->loc[0]),
                            (float)(pj->x[1] - cj->loc[1]),
                            (float)(pj->x[2] - cj->loc[2])};
      float dx[3] = {pix[0] - pjx[0], pix[1] - pjx[1], pix[2] - pjx[2]};
      const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
      /* Check that particles have been drifted to the current time */
      if (pi->ti_drift != e->ti_current)
        error("Particle pi not drifted to current time");
      if (pj->ti_drift != e->ti_current)
        error("Particle pj not drifted to current time");
#endif

      /* A pair is handled once, at the level of the particle with the larger
       * h (the shallower one). This also covers the deeper particle sitting
       * in a sub-cell that does not touch the shallower one's at the next
       * level, which the recursion never visits. */
      const int pair_in_window = (h_pair >= h_lo) && (h_pair < h_hi);

      const int doi =
          pi_active && pair_in_window && ((r2 < hig2) || (r2 < hjg2));
      const int doj =
          pj_active && pair_in_window && ((r2 < hjg2) || (r2 < hig2));

      /* The doj block below negates dx in place, and the chemistry flux
         exchange after both blocks needs the (pi - pj) vector. */
#if CHEMISTRY_FLUX_LOOP
      const float dx0[3] = {dx[0], dx[1], dx[2]};
#endif

      /* Hit or miss? */
      if (doi) {

#ifdef SWIFT_DEBUG_CHECKS
        if (h_pair < h_lo || h_pair >= h_hi)
          error("Inappropriate h for this level!");
#endif

        IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
        IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
        runner_iact_nonsym_isrf_packet_hop(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants, local_j,
                                           local_i && PART_IS_ACTIVE(pj, e));
#endif
      }
      if (doj) {

#ifdef SWIFT_DEBUG_CHECKS
        if (h_pair < h_lo || h_pair >= h_hi)
          error("Inappropriate h for this level!");
#endif

        dx[0] = -dx[0];
        dx[1] = -dx[1];
        dx[2] = -dx[2];

        IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
        IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
        runner_iact_nonsym_isrf_packet_hop(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants, local_i,
                                           local_j && PART_IS_ACTIVE(pi, e));
#endif
      }

#if CHEMISTRY_FLUX_LOOP
      /* Exclusive dispatch: a pair with doi && doj gets one symmetric flux
         exchange, not two. The one-sided updates above fire from both
         blocks. A pair with a foreign active particle starts from the local
         one. */
      if (doi && doj && local_i && local_j) {
        IACT_CHEMISTRY_FLUX(dx0, hi, hj, pi, pj, /*both_updatable_here=*/1,
                            /*local_first=*/local_i, /*local_second=*/local_j);
      } else if (doi && (local_i || !doj)) {
        IACT_CHEMISTRY_FLUX(dx0, hi, hj, pi, pj, /*both_updatable_here=*/0,
                            /*local_first=*/local_i, /*local_second=*/local_j);
      } else if (doj) {
        const float mdx0[3] = {-dx0[0], -dx0[1], -dx0[2]};
        IACT_CHEMISTRY_FLUX(mdx0, hj, hi, pj, pi, /*both_updatable_here=*/0,
                            /*local_first=*/local_j, /*local_second=*/local_i);
      }
#endif
    } /* loop over the parts in cj. */
  } /* loop over the parts in ci. */

  TIMER_TOC(TIMER_DOPAIR);
}

/**
 * @brief Compute the interactions within a cell (non-symmetric case).
 *
 * Inefficient version using a brute-force algorithm.
 *
 * @param r The #runner.
 * @param c The #cell.
 * @param h_lo Only consider particles with h >= h_lo.
 * @param h_hi Only consider particles with h < h_hi.
 */
void DOSELF1_NAIVE(struct runner *r, const struct cell *c, const float h_lo,
                   const float h_hi) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(c, e)) return;

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  const int count = c->hydro.count;
  struct part *parts = c->hydro.parts;

  /* Loop over the parts in ci. */
  for (int pid = 0; pid < count; pid++) {

    /* Get a hold of the ith part in ci. */
    struct part *restrict pi = &parts[pid];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    const int pi_active = PART_IS_ACTIVE(pi, e);
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;
    const float pix[3] = {(float)(pi->x[0] - c->loc[0]),
                          (float)(pi->x[1] - c->loc[1]),
                          (float)(pi->x[2] - c->loc[2])};

    /* Loop over the parts in cj. */
    for (int pjd = pid + 1; pjd < count; pjd++) {

      /* Get a pointer to the jth particle. */
      struct part *restrict pj = &parts[pjd];

      /* Skip inhibited particles. */
      if (part_is_inhibited(pj, e)) continue;

      const float hj = pj->h;
      const float hjg2 = hj * hj * kernel_gamma2;
      const int pj_active = PART_IS_ACTIVE(pj, e);

      /* Compute the pairwise distance. */
      const float pjx[3] = {(float)(pj->x[0] - c->loc[0]),
                            (float)(pj->x[1] - c->loc[1]),
                            (float)(pj->x[2] - c->loc[2])};
      float dx[3] = {pix[0] - pjx[0], pix[1] - pjx[1], pix[2] - pjx[2]};
      const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

      const int doi = pi_active && (r2 < hig2) && (hi >= h_lo) && (hi < h_hi);
      const int doj = pj_active && (r2 < hjg2) && (hj >= h_lo) && (hj < h_hi);

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
      /* Check that particles have been drifted to the current time */
      if (pi->ti_drift != e->ti_current)
        error("Particle pi not drifted to current time");
      if (pj->ti_drift != e->ti_current)
        error("Particle pj not drifted to current time");
#endif

      /* Hit or miss? */
      if (doi && doj) {

#ifdef SWIFT_DEBUG_CHECKS
        if (hi < h_lo || hi >= h_hi) error("Inappropriate h for this level!");
        if (hj < h_lo || hj >= h_hi) error("Inappropriate h for this level!");
#endif

        IACT(r2, dx, hi, hj, pi, pj, a, H);
        IACT_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_chemistry(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_star_formation(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity, cosmo,
                         e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                  packet_constants);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                              t_current, cosmo, with_cosmology,
                              chemistry_properties);
#endif
      } else if (doi) {

#ifdef SWIFT_DEBUG_CHECKS
        if (hi < h_lo || hi >= h_hi) error("Inappropriate h for this level!");
#endif

        IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
        IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
#endif
      } else if (doj) {

#ifdef SWIFT_DEBUG_CHECKS
        if (hj < h_lo || hj >= h_hi) error("Inappropriate h for this level!");
#endif

        dx[0] = -dx[0];
        dx[1] = -dx[1];
        dx[2] = -dx[2];

        IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
        IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
#endif
      }
    } /* loop over the parts in cj. */
  } /* loop over the parts in ci. */

  TIMER_TOC(TIMER_DOSELF);
}

/**
 * @brief Compute the interactions within a cell (symmetric case).
 *
 * Inefficient version using a brute-force algorithm.
 *
 * @param r The #runner.
 * @param c The #cell.
 * @param h_lo Only consider pairs with max(h_i, h_j) >= h_lo.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 */
void DOSELF2_NAIVE(struct runner *r, const struct cell *c, const float h_lo,
                   const float h_hi) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT) || \
    (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if CHEMISTRY_FLUX_LOOP
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(c, e)) return;

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  const int count = c->hydro.count;
  struct part *parts = c->hydro.parts;

  /* Loop over the parts in ci. */
  for (int pid = 0; pid < count; pid++) {

    /* Get a hold of the ith part in ci. */
    struct part *restrict pi = &parts[pid];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    const int pi_active = PART_IS_ACTIVE(pi, e);
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;
    const float pix[3] = {(float)(pi->x[0] - c->loc[0]),
                          (float)(pi->x[1] - c->loc[1]),
                          (float)(pi->x[2] - c->loc[2])};

    /* Loop over the parts in cj. */
    for (int pjd = pid + 1; pjd < count; pjd++) {

      /* Get a pointer to the jth particle. */
      struct part *restrict pj = &parts[pjd];

      /* Skip inhibited particles. */
      if (part_is_inhibited(pj, e)) continue;

      const int pj_active = PART_IS_ACTIVE(pj, e);
      const float hj = pj->h;
      const float hjg2 = hj * hj * kernel_gamma2;
      const float h_pair = max(hi, hj);

      /* Compute the pairwise distance. */
      const float pjx[3] = {(float)(pj->x[0] - c->loc[0]),
                            (float)(pj->x[1] - c->loc[1]),
                            (float)(pj->x[2] - c->loc[2])};
      float dx[3] = {pix[0] - pjx[0], pix[1] - pjx[1], pix[2] - pjx[2]};
      const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

      /* A pair is handled once, at the level of the particle with the larger
       * h. */
      const int pair_in_window = (h_pair >= h_lo) && (h_pair < h_hi);

      const int doi =
          pi_active && pair_in_window && ((r2 < hig2) || (r2 < hjg2));
      const int doj =
          pj_active && pair_in_window && ((r2 < hig2) || (r2 < hjg2));

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
      /* Check that particles have been drifted to the current time */
      if (pi->ti_drift != e->ti_current)
        error("Particle pi not drifted to current time");
      if (pj->ti_drift != e->ti_current)
        error("Particle pj not drifted to current time");
#endif

      /* Hit or miss? */
      if (doi && doj) {

#ifdef SWIFT_DEBUG_CHECKS
        if (h_pair < h_lo || h_pair >= h_hi)
          error("Inappropriate h for this level!");
#endif

        IACT(r2, dx, hi, hj, pi, pj, a, H);
        IACT_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_chemistry(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_star_formation(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity, cosmo,
                         e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                  packet_constants);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                              t_current, cosmo, with_cosmology,
                              chemistry_properties);
        runner_iact_isrf_packet_hop(r2, dx, hi, hj, pi, pj, a, H,
                                    packet_constants, 1, 1);
#endif
#if CHEMISTRY_FLUX_LOOP
        IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj, /*both_updatable_here=*/1,
                            /*local_first=*/1, /*local_second=*/1);
#endif
      } else if (doi) {

#ifdef SWIFT_DEBUG_CHECKS
        if (h_pair < h_lo || h_pair >= h_hi)
          error("Inappropriate h for this level!");
#endif

        IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
        IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
        runner_iact_nonsym_isrf_packet_hop(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants, 1,
                                           PART_IS_ACTIVE(pj, e));
#endif
#if CHEMISTRY_FLUX_LOOP
        IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj, /*both_updatable_here=*/0,
                            /*local_first=*/1, /*local_second=*/1);
#endif
      } else if (doj) {

#ifdef SWIFT_DEBUG_CHECKS
        if (h_pair < h_lo || h_pair >= h_hi)
          error("Inappropriate h for this level!");
#endif

        dx[0] = -dx[0];
        dx[1] = -dx[1];
        dx[2] = -dx[2];

        IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
        IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                         packet_constants,
                                         PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
        runner_iact_nonsym_isrf_packet_hop(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants, 1,
                                           PART_IS_ACTIVE(pi, e));
#endif
#if CHEMISTRY_FLUX_LOOP
        IACT_CHEMISTRY_FLUX(dx, hj, hi, pj, pi, /*both_updatable_here=*/0,
                            /*local_first=*/1, /*local_second=*/1);
#endif
      }
    } /* loop over the parts in cj. */
  } /* loop over the parts in ci. */

  TIMER_TOC(TIMER_DOSELF);
}

/**
 * @brief Compute the interactions between a cell pair, but only for the
 *      given indices in ci.
 *
 * Version using a brute-force algorithm.
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param parts_i The #part to interact with @c cj.
 * @param ind The list of indices of particles in @c ci to interact with.
 * @param count The number of particles in @c ind.
 * @param cj The second #cell.
 * @param shift The shift vector to apply to the particles in ci.
 */
void DOPAIR_SUBSET_NAIVE(struct runner *r, const struct cell *restrict ci,
                         struct part *restrict parts_i, const int *ind,
                         const int count, const struct cell *restrict cj,
                         const double shift[3]) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  const int count_j = cj->hydro.count;
  struct part *restrict parts_j = cj->hydro.parts;

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  /* Loop over the parts_i. */
  for (int pid = 0; pid < count; pid++) {

    /* Get a hold of the ith part in ci. */
    struct part *restrict pi = &parts_i[ind[pid]];
    double pix[3];
    for (int k = 0; k < 3; k++) pix[k] = pi->x[k] - shift[k];
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;

#ifdef SWIFT_DEBUG_CHECKS
    if (!part_is_active(pi, e))
      error("Trying to correct smoothing length of inactive particle !");
#endif

    /* Loop over the parts in cj. */
    for (int pjd = 0; pjd < count_j; pjd++) {

      /* Get a pointer to the jth particle. */
      struct part *restrict pj = &parts_j[pjd];

      /* Skip inhibited particles. */
      if (part_is_inhibited(pj, e)) continue;

      /* Compute the pairwise distance. */
      float r2 = 0.0f;
      float dx[3];
      for (int k = 0; k < 3; k++) {
        dx[k] = pix[k] - pj->x[k];
        r2 += dx[k] * dx[k];
      }

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
      /* Check that particles have been drifted to the current time */
      if (pi->ti_drift != e->ti_current)
        error("Particle pi not drifted to current time");
      if (pj->ti_drift != e->ti_current)
        error("Particle pj not drifted to current time");
#endif

      /* Hit or miss? */
      if (r2 < hig2) {

        IACT_NONSYM(r2, dx, hi, pj->h, pi, pj, a, H);
        IACT_NONSYM_MHD(r2, dx, hi, pj->h, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hi, pj->h, pi, pj, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hi, pj->h, pi, pj, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hi, pj->h, pi, pj, a, H);
        runner_iact_nonsym_sink(r2, dx, hi, pj->h, pi, pj, a, H,
                                with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hi, pj->h, pi, pj, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hi, pj->h, pi, pj, a, H,
                                         packet_constants, 0);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hi, pj->h, pi, pj, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hi, pj->h, pi, pj, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hi, pj->h, pi, pj, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
#endif
      }
    } /* loop over the parts in cj. */
  } /* loop over the parts in ci. */

  TIMER_TOC(timer_dopair_subset_naive);
}

/**
 * @brief Compute the interactions between a cell pair, but only for the
 *      given indices in ci.
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param parts_i The #part to interact with @c cj.
 * @param ind The list of indices of particles in @c ci to interact with.
 * @param count The number of particles in @c ind.
 * @param cj The second #cell.
 * @param sid The direction of the pair.
 * @param flipped Flag to check whether the cells have been flipped or not.
 * @param shift The shift vector to apply to the particles in ci.
 */
void DOPAIR_SUBSET(struct runner *r, const struct cell *restrict ci,
                   struct part *restrict parts_i, const int *ind,
                   const int count, const struct cell *restrict cj,
                   const int sid, const int flipped, const double shift[3]) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  const int count_j = cj->hydro.count;
  struct part *restrict parts_j = cj->hydro.parts;

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  /* Pick-out the sorted lists. */
  const struct sort_entry *sort_j = cell_get_hydro_sorts(cj, sid);
  const float dxj = cj->hydro.dx_max_sort;

  /* Parts are on the left? */
  if (!flipped) {

    /* Loop over the parts_i. */
    for (int pid = 0; pid < count; pid++) {

      /* Get a hold of the ith part in ci. */
      struct part *restrict pi = &parts_i[ind[pid]];
      const double pix = pi->x[0] - (shift[0]);
      const double piy = pi->x[1] - (shift[1]);
      const double piz = pi->x[2] - (shift[2]);
      const float hi = pi->h;
      const float hig2 = hi * hi * kernel_gamma2;
      const double di = hi * kernel_gamma + dxj + pix * runner_shift[sid][0] +
                        piy * runner_shift[sid][1] + piz * runner_shift[sid][2];

      /* Loop over the parts in cj. */
      for (int pjd = 0; pjd < count_j && sort_j[pjd].d < di; pjd++) {

        /* Get a pointer to the jth particle. */
        struct part *restrict pj = &parts_j[sort_j[pjd].i];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pj, e)) continue;

        const float hj = pj->h;
        const double pjx = pj->x[0];
        const double pjy = pj->x[1];
        const double pjz = pj->x[2];

        /* Compute the pairwise distance. */
        float dx[3] = {(float)(pix - pjx), (float)(piy - pjy),
                       (float)(piz - pjz)};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif

        /* Hit or miss? */
        if (r2 < hig2) {

          IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
          IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants, 0);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
#endif
        }
      } /* loop over the parts in cj. */
    } /* loop over the parts in ci. */
  }

  /* Parts are on the right. */
  else {

    /* Loop over the parts_i. */
    for (int pid = 0; pid < count; pid++) {

      /* Get a hold of the ith part in ci. */
      struct part *restrict pi = &parts_i[ind[pid]];
      const double pix = pi->x[0] - (shift[0]);
      const double piy = pi->x[1] - (shift[1]);
      const double piz = pi->x[2] - (shift[2]);
      const float hi = pi->h;
      const float hig2 = hi * hi * kernel_gamma2;
      const double di = -hi * kernel_gamma - dxj + pix * runner_shift[sid][0] +
                        piy * runner_shift[sid][1] + piz * runner_shift[sid][2];

      /* Loop over the parts in cj. */
      for (int pjd = count_j - 1; pjd >= 0 && di < sort_j[pjd].d; pjd--) {

        /* Get a pointer to the jth particle. */
        struct part *restrict pj = &parts_j[sort_j[pjd].i];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pj, e)) continue;

        const float hj = pj->h;
        const double pjx = pj->x[0];
        const double pjy = pj->x[1];
        const double pjz = pj->x[2];

        /* Compute the pairwise distance. */
        float dx[3] = {(float)(pix - pjx), (float)(piy - pjy),
                       (float)(piz - pjz)};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif

        /* Hit or miss? */
        if (r2 < hig2) {

          IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
          IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants, 0);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
#endif
        }
      } /* loop over the parts in cj. */
    } /* loop over the parts in ci. */
  }

  TIMER_TOC(timer_dopair_subset);
}

/**
 * @brief Determine which version of DOPAIR_SUBSET needs to be called depending
 * on the
 * orientation of the cells or whether DOPAIR_SUBSET needs to be called at all.
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param parts_i The #part to interact with @c cj.
 * @param ind The list of indices of particles in @c ci to interact with.
 * @param count The number of particles in @c ind.
 * @param cj The second #cell.
 */
void DOPAIR_SUBSET_BRANCH(struct runner *r, const struct cell *restrict ci,
                          struct part *restrict parts_i, const int *ind,
                          const int count, struct cell *restrict cj) {

  const struct engine *e = r->e;

  /* Anything to do here? */
  if (cj->hydro.count == 0) return;

  /* Get the relative distance between the pairs, wrapping. */
  double shift[3] = {0.0, 0.0, 0.0};
  for (int k = 0; k < 3; k++) {
    if (cj->loc[k] - ci->loc[k] < -e->s->dim[k] / 2)
      shift[k] = e->s->dim[k];
    else if (cj->loc[k] - ci->loc[k] > e->s->dim[k] / 2)
      shift[k] = -e->s->dim[k];
  }

  /* Get the sorting index. */
  int sid = 0;
  for (int k = 0; k < 3; k++)
    sid = 3 * sid + ((cj->loc[k] - ci->loc[k] + shift[k] < 0)   ? 0
                     : (cj->loc[k] - ci->loc[k] + shift[k] > 0) ? 2
                                                                : 1);

  /* Switch the cells around? */
  const int flipped = runner_flip[sid];
  sid = sortlistID[sid];

  /* Let's first lock the cell */
  lock_lock(&cj->hydro.extra_sort_lock);

  runner_count_sort_state_hydro(cj, sid, runner_sort_site_fallback);

  /* Is it sorted, if not we use the naive interactions. */
  const int is_sorted =
      (cj->hydro.sorted & (1 << sid)) &&
      (cj->hydro.dx_max_sort_old <= space_maxreldx * cj->dmin);

#if defined(SWIFT_USE_NAIVE_INTERACTIONS)
  const int force_naive = 1;
#else
  const int force_naive = 0;
#endif

  if (force_naive || !is_sorted) {

    /* Unlock if it wasn't sorted as we will not use the sort array */
    if (lock_unlock(&cj->hydro.extra_sort_lock) != 0)
      error("Impossible to unlock cell!");

    DOPAIR_SUBSET_NAIVE(r, ci, parts_i, ind, count, cj, shift);

  } else {
#if defined(WITH_VECTORIZATION) && defined(GADGET2_SPH)
    if (sort_is_face(sid))
      runner_dopair_subset_density_vec(r, ci, parts_i, ind, count, cj, sid,
                                       flipped, shift);
    else
      DOPAIR_SUBSET(r, ci, parts_i, ind, count, cj, sid, flipped, shift);
#else
    DOPAIR_SUBSET(r, ci, parts_i, ind, count, cj, sid, flipped, shift);
#endif

    /* Unlock now that we are done reading the sort array */
    if (lock_unlock(&cj->hydro.extra_sort_lock) != 0)
      error("Impossible to unlock cell!");
  }
}

/**
 * @brief Compute the interactions between a cell, but only for the
 *      given indices in c.
 *
 * @param r The #runner.
 * @param i The #cell.
 * @param parts The #part to interact.
 * @param ind The list of indices of particles in @c ci to interact with.
 * @param count The number of particles in @c ind.
 */
void DOSELF_SUBSET(struct runner *r, const struct cell *c,
                   struct part *restrict parts, const int *ind,
                   const int count) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  const int count_cell = c->hydro.count;
  struct part *restrict parts_j = c->hydro.parts;
  /* Loop over the parts in ci. */
  for (int pid = 0; pid < count; pid++) {

    /* Get a hold of the ith part in ci. */
    struct part *pi = &parts[ind[pid]];
    const float pix[3] = {(float)(pi->x[0] - c->loc[0]),
                          (float)(pi->x[1] - c->loc[1]),
                          (float)(pi->x[2] - c->loc[2])};
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;

#ifdef SWIFT_DEBUG_CHECKS
    if (!part_is_active(pi, e)) error("Inactive particle in subset function!");
#endif

    /* Loop over the parts in cj. */
    for (int pjd = 0; pjd < count_cell; pjd++) {

      /* Get a pointer to the jth particle. */
      struct part *restrict pj = &parts_j[pjd];

      /* Skip oneself */
      if (pi == pj) continue;

      /* Skip inhibited particles. */
      if (part_is_inhibited(pj, e)) continue;

      const float hj = pj->h;

      /* Compute the pairwise distance. */
      const float pjx[3] = {(float)(pj->x[0] - c->loc[0]),
                            (float)(pj->x[1] - c->loc[1]),
                            (float)(pj->x[2] - c->loc[2])};
      float dx[3] = {pix[0] - pjx[0], pix[1] - pjx[1], pix[2] - pjx[2]};
      const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
      /* Check that particles have been drifted to the current time */
      if (pi->ti_drift != e->ti_current)
        error("Particle pi not drifted to current time");
      if (pj->ti_drift != e->ti_current)
        error("Particle pj not drifted to current time");
#endif

      /* Hit or miss? */
      if (r2 < hig2) {

        IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
        IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
        runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                                cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
        runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                         packet_constants, 0);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
        runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
        runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                     t_current, cosmo, with_cosmology,
                                     chemistry_properties);
#endif
      }
    } /* loop over the parts in cj. */
  } /* loop over the parts in ci. */

  TIMER_TOC(timer_doself_subset);
}

/**
 * @brief Determine which version of DOSELF_SUBSET needs to be called depending
 * on the optimisation level.

 * @param r The #runner.
 * @param ci The first #cell.
 * @param parts The #part to interact.
 * @param ind The list of indices of particles in @c ci to interact with.
 * @param count The number of particles in @c ind.
 */
void DOSELF_SUBSET_BRANCH(struct runner *r, const struct cell *ci,
                          struct part *restrict parts, const int *ind,
                          const int count) {

#if defined(WITH_VECTORIZATION) && defined(GADGET2_SPH)
  runner_doself_subset_density_vec(r, ci, parts, ind, count);
#else
  DOSELF_SUBSET(r, ci, parts, ind, count);
#endif
}

/**
 * @brief Compute the interactions between a cell pair (non-symmetric).
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_lo Only consider particles with h >= h_lo.
 * @param h_hi Only consider particles with h < h_hi.
 * @param sid The direction of the pair.
 * @param shift The shift vector to apply to the particles in ci.
 */
void DOPAIR1(struct runner *r, const struct cell *restrict ci,
             const struct cell *restrict cj, const float h_lo, const float h_hi,
             const int sid, const double shift[3]) {

  const struct engine *restrict e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *restrict cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  /* Get the cut_off shift. */
  double rshift = 0.0;
  for (int k = 0; k < 3; k++) rshift += shift[k] * runner_shift[sid][k];

  /* Pick-out the sorted lists. */
  const struct sort_entry *restrict sort_i = cell_get_hydro_sorts(ci, sid);
  const struct sort_entry *restrict sort_j = cell_get_hydro_sorts(cj, sid);

#ifdef SWIFT_DEBUG_CHECKS
  /* Some constants used to checks that the parts are in the right frame.
   * A foreign cell's dx_max_part is a permanent one-step-stale snapshot
   * from the end-of-step tend exchange; substitute a full cell width on
   * the foreign side (see afcc4326c). */
  const int local_i = ci->nodeID == e->nodeID;
  const int local_j = cj->nodeID == e->nodeID;
  const float ci_dx_max_part_safe =
      local_i ? ci->hydro.dx_max_part : ci->width[0];
  const float cj_dx_max_part_safe =
      local_j ? cj->hydro.dx_max_part : cj->width[0];
  /* Independent per-particle thresholds: pi's bound must come from ci
   * alone and pj's from cj alone, or a foreign side's generous
   * substitute (whichever side that is) swamps the max() and silently
   * loosens the check for the other, genuinely local particle too. */
  const float shift_threshold_x_i =
      2.02 * ci->width[0] + 2.02 * ci_dx_max_part_safe;
  const float shift_threshold_y_i =
      2.02 * ci->width[1] + 2.02 * ci_dx_max_part_safe;
  const float shift_threshold_z_i =
      2.02 * ci->width[2] + 2.02 * ci_dx_max_part_safe;
  const float shift_threshold_x_j =
      2.02 * cj->width[0] + 2.02 * cj_dx_max_part_safe;
  const float shift_threshold_y_j =
      2.02 * cj->width[1] + 2.02 * cj_dx_max_part_safe;
  const float shift_threshold_z_j =
      2.02 * cj->width[2] + 2.02 * cj_dx_max_part_safe;
#endif /* SWIFT_DEBUG_CHECKS */

  /* Get some other useful values. */
  const double hi_max =
      min(h_hi, CELL_H_MAX_SEARCH(ci)) * kernel_gamma - rshift;
  const double hj_max = min(h_hi, CELL_H_MAX_SEARCH(cj)) * kernel_gamma;
  const int count_i = ci->hydro.count;
  const int count_j = cj->hydro.count;
  struct part *restrict parts_i = ci->hydro.parts;
  struct part *restrict parts_j = cj->hydro.parts;
  const double di_max = sort_i[count_i - 1].d - rshift;
  const double dj_min = sort_j[0].d;
  const float dx_max = (ci->hydro.dx_max_sort + cj->hydro.dx_max_sort);

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  if (CELL_IS_ACTIVE(ci, e)) {

    /* Loop over the *active* parts in ci that are within range (on the axis)
       of any particle in cj. */
    for (int pid = count_i - 1;
         pid >= 0 && sort_i[pid].d + hi_max + dx_max > dj_min; pid--) {

      /* Get a hold of the ith part in ci. */
      struct part *restrict pi = &parts_i[sort_i[pid].i];
      const float hi = pi->h;

      /* Skip inactive particles */
      if (!PART_IS_ACTIVE(pi, e)) continue;

#ifdef SWIFT_DEBUG_CHECKS
      if (hi > CELL_H_MAX_SEARCH(ci))
        error("Particle has h larger than the cell's search h_max");
#endif

      /* Skip particles not in the range of h we care about */
      if (hi < h_lo || hi >= h_hi) continue;

      /* Is there anything we need to interact with ? */
      const double di = sort_i[pid].d + hi * kernel_gamma + dx_max - rshift;
      if (di < dj_min) continue;

      /* Get some additional information about pi */
      const float hig2 = hi * hi * kernel_gamma2;
      const float pix = pi->x[0] - (cj->loc[0] + shift[0]);
      const float piy = pi->x[1] - (cj->loc[1] + shift[1]);
      const float piz = pi->x[2] - (cj->loc[2] + shift[2]);

      /* Loop over the parts in cj. */
      for (int pjd = 0; pjd < count_j && sort_j[pjd].d < di; pjd++) {

        /* Recover pj */
        struct part *pj = &parts_j[sort_j[pjd].i];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pj, e)) continue;

        const float hj = pj->h;
        const float pjx = pj->x[0] - cj->loc[0];
        const float pjy = pj->x[1] - cj->loc[1];
        const float pjz = pj->x[2] - cj->loc[2];

        /* Compute the pairwise distance. */
        const float dx[3] = {pix - pjx, piy - pjy, piz - pjz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
        /* Check that particles are in the correct frame after the shifts */
        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i ||
            piy > shift_threshold_y_i || piy < -shift_threshold_y_i ||
            piz > shift_threshold_z_i || piz < -shift_threshold_z_i ||
            pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j ||
            pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j ||
            pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j) {
          /* hydro.xparts is only ever populated for LOCAL cells, never for
           * a foreign cj/ci, so guard on local_i/local_j before
           * dereferencing it. Sentinel clearly distinct from a real
           * x_diff. A received (foreign) part's ->gpart is explicitly
           * NULLed on receipt (runner_recv.c), so guard that the same way. */
          const float x_diff_unavailable[3] = {-999.f, -999.f, -999.f};
          const float *xi_diff = local_i
                                     ? ci->hydro.xparts[sort_i[pid].i].x_diff
                                     : x_diff_unavailable;
          const float *xj_diff = local_j
                                     ? cj->hydro.xparts[sort_j[pjd].i].x_diff
                                     : x_diff_unavailable;
#ifdef SWIFT_DEBUG_CHECKS
          const int pi_n_sf_spawn_events =
              local_i
                  ? ci->hydro.xparts[sort_i[pid].i].sf_data.n_sf_spawn_events
                  : -1;
          const int pj_n_sf_spawn_events =
              local_j
                  ? cj->hydro.xparts[sort_j[pjd].i].sf_data.n_sf_spawn_events
                  : -1;
#else
          const int pi_n_sf_spawn_events = -1;
          const int pj_n_sf_spawn_events = -1;
#endif
          const float grav_unavailable[3] = {-999.f, -999.f, -999.f};
          const float pi_gpart_mass =
              (local_i && pi->gpart) ? pi->gpart->mass : -999.f;
          const float pj_gpart_mass =
              (local_j && pj->gpart) ? pj->gpart->mass : -999.f;
          const float *pi_a_grav =
              (local_i && pi->gpart) ? pi->gpart->a_grav : grav_unavailable;
          const float *pj_a_grav =
              (local_j && pj->gpart) ? pj->gpart->a_grav : grav_unavailable;
          message(
              "OUT_OF_FRAME_PROBE_DOPAIR1 step=%d nodeID=%d ci_cellID=%lld "
              "cj_cellID=%lld ci_local=%d cj_local=%d ci_depth=%d "
              "cj_depth=%d ci_count=%d cj_count=%d ci_dx_max_part=%e "
              "cj_dx_max_part=%e ci_dx_max_sort=%e cj_dx_max_sort=%e "
              "ci_h_max=%e cj_h_max=%e ci_ti_old_part=%lld "
              "cj_ti_old_part=%lld ci_ti_old_part_on_entry=%lld "
              "cj_ti_old_part_on_entry=%lld ci_drift_force_on_entry=%d "
              "cj_drift_force_on_entry=%d ci_is_own_hydro_super=%d "
              "cj_is_own_hydro_super=%d ci_ti_sort=%lld cj_ti_sort=%lld "
              "ci_sf_ran_at_tic=%lld cj_sf_ran_at_tic=%lld ti_current=%lld "
              "sf_mass_stars=%e sf_min_mass_frac_plus_one=%e "
              "pid=%d sort_i_idx=%d pjd=%d sort_j_idx=%d pi_id=%lld "
              "pi_mass=%e pi_gpart_mass=%e pi_n_sf_spawn_events=%d "
              "pi_rho=%e pi_u=%e pi_pressure=%e pi_soundspeed=%e "
              "pi_a_hydro=(%e,%e,%e) pi_a_grav=(%e,%e,%e) "
              "pi_v=(%e,%e,%e) pi_h=%e pi_time_bin=%d "
              "pi_ti_drift=%lld pi_x_diff=(%e,%e,%e) pj_id=%lld pj_mass=%e "
              "pj_gpart_mass=%e pj_n_sf_spawn_events=%d pj_rho=%e pj_u=%e "
              "pj_pressure=%e pj_soundspeed=%e pj_a_hydro=(%e,%e,%e) "
              "pj_a_grav=(%e,%e,%e) "
              "pj_v=(%e,%e,%e) pj_h=%e pj_time_bin=%d pj_ti_drift=%lld "
              "pj_x_diff=(%e,%e,%e)",
              e->step, e->nodeID, ci->cellID, cj->cellID, local_i, local_j,
              ci->depth, cj->depth, ci->hydro.count, cj->hydro.count,
              ci->hydro.dx_max_part, cj->hydro.dx_max_part,
              ci->hydro.dx_max_sort, cj->hydro.dx_max_sort, ci->hydro.h_max,
              cj->hydro.h_max, (long long)ci->hydro.ti_old_part,
              (long long)cj->hydro.ti_old_part,
              (long long)ci->hydro.ti_old_part_on_entry,
              (long long)cj->hydro.ti_old_part_on_entry,
              ci->hydro.drift_force_on_entry, cj->hydro.drift_force_on_entry,
              ci == ci->hydro.super, cj == cj->hydro.super,
              (long long)ci->hydro.ti_sort, (long long)cj->hydro.ti_sort,
              (long long)ci->hydro.sf_ran_at_tic,
              (long long)cj->hydro.sf_ran_at_tic, (long long)e->ti_current,
              e->star_formation ? e->star_formation->mass_stars : -1.f,
              e->star_formation ? e->star_formation->min_mass_frac_plus_one
                                : -1.f,
              pid, sort_i[pid].i, pjd, sort_j[pjd].i, pi->id, pi->mass,
              pi_gpart_mass, pi_n_sf_spawn_events, pi->rho, pi->u,
              pi->force.pressure, pi->force.soundspeed, pi->a_hydro[0],
              pi->a_hydro[1], pi->a_hydro[2], pi_a_grav[0], pi_a_grav[1],
              pi_a_grav[2], pi->v[0], pi->v[1], pi->v[2], pi->h, pi->time_bin,
              (long long)pi->ti_drift, xi_diff[0], xi_diff[1], xi_diff[2],
              pj->id, pj->mass, pj_gpart_mass, pj_n_sf_spawn_events, pj->rho,
              pj->u, pj->force.pressure, pj->force.soundspeed, pj->a_hydro[0],
              pj->a_hydro[1], pj->a_hydro[2], pj_a_grav[0], pj_a_grav[1],
              pj_a_grav[2], pj->v[0], pj->v[1], pj->v[2], pj->h, pj->time_bin,
              (long long)pj->ti_drift, xj_diff[0], xj_diff[1], xj_diff[2]);
        }

        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i)
          error(
              "Invalid particle position in X for pi (pix=%e ci->width[0]=%e)",
              pix, ci->width[0]);
        if (piy > shift_threshold_y_i || piy < -shift_threshold_y_i)
          error(
              "Invalid particle position in Y for pi (piy=%e ci->width[1]=%e)",
              piy, ci->width[1]);
        if (piz > shift_threshold_z_i || piz < -shift_threshold_z_i)
          error(
              "Invalid particle position in Z for pi (piz=%e ci->width[2]=%e)",
              piz, ci->width[2]);
        if (pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j)
          error(
              "Invalid particle position in X for pj (pjx=%e ci->width[0]=%e)",
              pjx, ci->width[0]);
        if (pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j)
          error(
              "Invalid particle position in Y for pj (pjy=%e ci->width[1]=%e)",
              pjy, ci->width[1]);
        if (pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j)
          error(
              "Invalid particle position in Z for pj (pjz=%e ci->width[2]=%e)",
              pjz, ci->width[2]);

#if defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif
#endif

        /* Hit or miss? */
        if (r2 < hig2) {

#ifdef SWIFT_DEBUG_CHECKS
          if (hi < h_lo || hi >= h_hi) error("Inappropriate h for this level!");
#endif

          IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
          IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
#endif
        }
      } /* loop over the parts in cj. */
    } /* loop over the parts in ci. */
  } /* Cell ci is active */

  if (CELL_IS_ACTIVE(cj, e)) {

    /* Loop over the *active* parts in cj that are within range (on the axis)
       of any particle in ci. */
    for (int pjd = 0; pjd < count_j && sort_j[pjd].d - hj_max - dx_max < di_max;
         pjd++) {

      /* Get a hold of the jth part in cj. */
      struct part *pj = &parts_j[sort_j[pjd].i];
      const float hj = pj->h;

      /* Skip inactive particles */
      if (!PART_IS_ACTIVE(pj, e)) continue;

#ifdef SWIFT_DEBUG_CHECKS
      if (hj > CELL_H_MAX_SEARCH(cj))
        error("Particle has h larger than the cell's search h_max");
#endif

      /* Skip particles not in the range of h we care about */
      if (hj < h_lo || hj >= h_hi) continue;

      /* Is there anything we need to interact with ? */
      const double dj = sort_j[pjd].d - hj * kernel_gamma - dx_max + rshift;
      if (dj - rshift > di_max) continue;

      /* Get some additional information about pj */
      const float hjg2 = hj * hj * kernel_gamma2;
      const float pjx = pj->x[0] - cj->loc[0];
      const float pjy = pj->x[1] - cj->loc[1];
      const float pjz = pj->x[2] - cj->loc[2];

      /* Loop over the parts in ci. */
      for (int pid = count_i - 1; pid >= 0 && sort_i[pid].d > dj; pid--) {

        /* Recover pi */
        struct part *pi = &parts_i[sort_i[pid].i];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pi, e)) continue;

        const float hi = pi->h;
        const float pix = pi->x[0] - (cj->loc[0] + shift[0]);
        const float piy = pi->x[1] - (cj->loc[1] + shift[1]);
        const float piz = pi->x[2] - (cj->loc[2] + shift[2]);

        /* Compute the pairwise distance. */
        const float dx[3] = {pjx - pix, pjy - piy, pjz - piz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
        /* Check that particles are in the correct frame after the shifts */
        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i ||
            piy > shift_threshold_y_i || piy < -shift_threshold_y_i ||
            piz > shift_threshold_z_i || piz < -shift_threshold_z_i ||
            pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j ||
            pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j ||
            pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j) {
          /* hydro.xparts is only ever populated for LOCAL cells, never for
           * a foreign cj/ci, so guard on local_i/local_j before
           * dereferencing it. Sentinel clearly distinct from a real
           * x_diff. A received (foreign) part's ->gpart is explicitly
           * NULLed on receipt (runner_recv.c), so guard that the same way. */
          const float x_diff_unavailable[3] = {-999.f, -999.f, -999.f};
          const float *xi_diff = local_i
                                     ? ci->hydro.xparts[sort_i[pid].i].x_diff
                                     : x_diff_unavailable;
          const float *xj_diff = local_j
                                     ? cj->hydro.xparts[sort_j[pjd].i].x_diff
                                     : x_diff_unavailable;
#ifdef SWIFT_DEBUG_CHECKS
          const int pi_n_sf_spawn_events =
              local_i
                  ? ci->hydro.xparts[sort_i[pid].i].sf_data.n_sf_spawn_events
                  : -1;
          const int pj_n_sf_spawn_events =
              local_j
                  ? cj->hydro.xparts[sort_j[pjd].i].sf_data.n_sf_spawn_events
                  : -1;
#else
          const int pi_n_sf_spawn_events = -1;
          const int pj_n_sf_spawn_events = -1;
#endif
          const float grav_unavailable[3] = {-999.f, -999.f, -999.f};
          const float pi_gpart_mass =
              (local_i && pi->gpart) ? pi->gpart->mass : -999.f;
          const float pj_gpart_mass =
              (local_j && pj->gpart) ? pj->gpart->mass : -999.f;
          const float *pi_a_grav =
              (local_i && pi->gpart) ? pi->gpart->a_grav : grav_unavailable;
          const float *pj_a_grav =
              (local_j && pj->gpart) ? pj->gpart->a_grav : grav_unavailable;
          message(
              "OUT_OF_FRAME_PROBE_DOPAIR1 step=%d nodeID=%d ci_cellID=%lld "
              "cj_cellID=%lld ci_local=%d cj_local=%d ci_depth=%d "
              "cj_depth=%d ci_count=%d cj_count=%d ci_dx_max_part=%e "
              "cj_dx_max_part=%e ci_dx_max_sort=%e cj_dx_max_sort=%e "
              "ci_h_max=%e cj_h_max=%e ci_ti_old_part=%lld "
              "cj_ti_old_part=%lld ci_ti_old_part_on_entry=%lld "
              "cj_ti_old_part_on_entry=%lld ci_drift_force_on_entry=%d "
              "cj_drift_force_on_entry=%d ci_is_own_hydro_super=%d "
              "cj_is_own_hydro_super=%d ci_ti_sort=%lld cj_ti_sort=%lld "
              "ci_sf_ran_at_tic=%lld cj_sf_ran_at_tic=%lld ti_current=%lld "
              "sf_mass_stars=%e sf_min_mass_frac_plus_one=%e "
              "pid=%d sort_i_idx=%d pjd=%d sort_j_idx=%d pi_id=%lld "
              "pi_mass=%e pi_gpart_mass=%e pi_n_sf_spawn_events=%d "
              "pi_rho=%e pi_u=%e pi_pressure=%e pi_soundspeed=%e "
              "pi_a_hydro=(%e,%e,%e) pi_a_grav=(%e,%e,%e) "
              "pi_v=(%e,%e,%e) pi_h=%e pi_time_bin=%d "
              "pi_ti_drift=%lld pi_x_diff=(%e,%e,%e) pj_id=%lld pj_mass=%e "
              "pj_gpart_mass=%e pj_n_sf_spawn_events=%d pj_rho=%e pj_u=%e "
              "pj_pressure=%e pj_soundspeed=%e pj_a_hydro=(%e,%e,%e) "
              "pj_a_grav=(%e,%e,%e) "
              "pj_v=(%e,%e,%e) pj_h=%e pj_time_bin=%d pj_ti_drift=%lld "
              "pj_x_diff=(%e,%e,%e)",
              e->step, e->nodeID, ci->cellID, cj->cellID, local_i, local_j,
              ci->depth, cj->depth, ci->hydro.count, cj->hydro.count,
              ci->hydro.dx_max_part, cj->hydro.dx_max_part,
              ci->hydro.dx_max_sort, cj->hydro.dx_max_sort, ci->hydro.h_max,
              cj->hydro.h_max, (long long)ci->hydro.ti_old_part,
              (long long)cj->hydro.ti_old_part,
              (long long)ci->hydro.ti_old_part_on_entry,
              (long long)cj->hydro.ti_old_part_on_entry,
              ci->hydro.drift_force_on_entry, cj->hydro.drift_force_on_entry,
              ci == ci->hydro.super, cj == cj->hydro.super,
              (long long)ci->hydro.ti_sort, (long long)cj->hydro.ti_sort,
              (long long)ci->hydro.sf_ran_at_tic,
              (long long)cj->hydro.sf_ran_at_tic, (long long)e->ti_current,
              e->star_formation ? e->star_formation->mass_stars : -1.f,
              e->star_formation ? e->star_formation->min_mass_frac_plus_one
                                : -1.f,
              pid, sort_i[pid].i, pjd, sort_j[pjd].i, pi->id, pi->mass,
              pi_gpart_mass, pi_n_sf_spawn_events, pi->rho, pi->u,
              pi->force.pressure, pi->force.soundspeed, pi->a_hydro[0],
              pi->a_hydro[1], pi->a_hydro[2], pi_a_grav[0], pi_a_grav[1],
              pi_a_grav[2], pi->v[0], pi->v[1], pi->v[2], pi->h, pi->time_bin,
              (long long)pi->ti_drift, xi_diff[0], xi_diff[1], xi_diff[2],
              pj->id, pj->mass, pj_gpart_mass, pj_n_sf_spawn_events, pj->rho,
              pj->u, pj->force.pressure, pj->force.soundspeed, pj->a_hydro[0],
              pj->a_hydro[1], pj->a_hydro[2], pj_a_grav[0], pj_a_grav[1],
              pj_a_grav[2], pj->v[0], pj->v[1], pj->v[2], pj->h, pj->time_bin,
              (long long)pj->ti_drift, xj_diff[0], xj_diff[1], xj_diff[2]);
        }

        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i)
          error(
              "Invalid particle position in X for pi (pix=%e ci->width[0]=%e)",
              pix, ci->width[0]);
        if (piy > shift_threshold_y_i || piy < -shift_threshold_y_i)
          error(
              "Invalid particle position in Y for pi (piy=%e ci->width[1]=%e)",
              piy, ci->width[1]);
        if (piz > shift_threshold_z_i || piz < -shift_threshold_z_i)
          error(
              "Invalid particle position in Z for pi (piz=%e ci->width[2]=%e)",
              piz, ci->width[2]);
        if (pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j)
          error(
              "Invalid particle position in X for pj (pjx=%e ci->width[0]=%e)",
              pjx, ci->width[0]);
        if (pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j)
          error(
              "Invalid particle position in Y for pj (pjy=%e ci->width[1]=%e)",
              pjy, ci->width[1]);
        if (pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j)
          error(
              "Invalid particle position in Z for pj (pjz=%e ci->width[2]=%e)",
              pjz, ci->width[2]);

#if defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif
#endif

        /* Hit or miss? */
        if (r2 < hjg2) {

#ifdef SWIFT_DEBUG_CHECKS
          if (hj < h_lo || hj >= h_hi) error("Inappropriate h for this level!");
#endif

          IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
          IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
#endif
        }
      } /* loop over the parts in ci. */
    } /* loop over the parts in cj. */
  } /* Cell cj is active */

  TIMER_TOC(TIMER_DOPAIR);
}

/**
 * @brief Determine which version of DOPAIR1 needs to be called depending on the
 * orientation of the cells or whether DOPAIR1 needs to be called at all.
 *
 * @param r #runner
 * @param ci #cell ci
 * @param cj #cell cj
 * @param h_lo Only consider particles with h >= h_lo.
 * @param h_hi Only consider particles with h < h_hi.
 */
void DOPAIR1_BRANCH(struct runner *r, struct cell *ci, struct cell *cj,
                    const float h_lo, const float h_hi) {

  const struct engine *e = r->e;

  /* Anything to do here? */
  if (ci->hydro.count == 0 || cj->hydro.count == 0) return;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(ci, e) && !CELL_IS_ACTIVE(cj, e)) return;

  /* Check that cells are drifted. */
  if (!CELL_ARE_PART_DRIFTED(ci, e) || !CELL_ARE_PART_DRIFTED(cj, e))
    error("Interacting undrifted cells.");

  /* Get the sort ID.
   * Note: this may swap the ci and cj pointers!! */
  double shift[3] = {0.0, 0.0, 0.0};
  const int sid = space_getsid_and_swap_cells(e->s, &ci, &cj, shift);

  /* Have the cells been sorted? */
  if (!(ci->hydro.sorted & (1 << sid)) ||
      ci->hydro.dx_max_sort_old > space_maxreldx * ci->dmin)
    error("Interacting unsorted cells (ci).");

  if (!(cj->hydro.sorted & (1 << sid)) ||
      cj->hydro.dx_max_sort_old > space_maxreldx * cj->dmin)
    error("Interacting unsorted cells (cj).");

#ifdef SWIFT_DEBUG_CHECKS
  /* Check that the dx_max_sort values in the cells are indeed an upper
     bound on particle movement. */
  runner_check_sort_shift_hydro(ci, cj, sid, e);
  runner_check_sort_shift_hydro(cj, ci, sid, e);
#endif /* SWIFT_DEBUG_CHECKS */

#if defined(SWIFT_USE_NAIVE_INTERACTIONS)
  DOPAIR1_NAIVE(r, ci, cj, h_lo, h_hi);
#elif defined(WITH_VECTORIZATION) && defined(GADGET2_SPH) && \
    (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  /* The vector version has no limits in h */
  if (!sort_is_corner(sid) && h_lo == 0.f && h_hi == FLT_MAX)
    runner_dopair1_density_vec(r, ci, cj, sid, shift);
  else
    DOPAIR1(r, ci, cj, h_lo, h_hi, sid, shift);
#else
  DOPAIR1(r, ci, cj, h_lo, h_hi, sid, shift);
#endif
}

/**
 * @brief Compute the interactions between a cell pair (symmetric)
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_lo Only consider pairs with max(h_i, h_j) >= h_lo.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 * @param sid The direction of the pair
 * @param shift The shift vector to apply to the particles in ci.
 */
void DOPAIR2(struct runner *r, const struct cell *restrict ci,
             const struct cell *restrict cj, const float h_lo, const float h_hi,
             const int sid, const double shift[3]) {

  const struct engine *restrict e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT) || \
    (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *restrict cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif

#if CHEMISTRY_FLUX_LOOP
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  /* Get the cut_off shift. */
  double rshift = 0.0;
  for (int k = 0; k < 3; k++) rshift += shift[k] * runner_shift[sid][k];

  /* Pick-out the sorted lists. */
  struct sort_entry *restrict sort_i = cell_get_hydro_sorts(ci, sid);
  struct sort_entry *restrict sort_j = cell_get_hydro_sorts(cj, sid);

  /* Get some other useful values. */
  const int local_i = ci->nodeID == e->nodeID;
  const int local_j = cj->nodeID == e->nodeID;

#ifdef SWIFT_DEBUG_CHECKS
  /* Some constants used to checks that the parts are in the right frame */
  /* TODO MLADEN: coordinate 2. -> 2.02 with Matthieu */
  /* A foreign cell's dx_max_part is a permanent one-step-stale snapshot
   * from the end-of-step tend exchange; right after a rebuild the true
   * value is still tiny, so that lag is a large relative error. Substitute
   * a full cell width on the foreign side. The owning rank runs this
   * same pair task with fresh bookkeeping, so real bugs are still caught. */
  const float ci_dx_max_part_safe =
      local_i ? ci->hydro.dx_max_part : ci->width[0];
  const float cj_dx_max_part_safe =
      local_j ? cj->hydro.dx_max_part : cj->width[0];
  /* Independent per-particle thresholds: pi's bound must come from ci
   * alone and pj's from cj alone, or a foreign side's generous
   * substitute (whichever side that is) swamps the max() and silently
   * loosens the check for the other, genuinely local particle too. */
  const float shift_threshold_x_i =
      2.02 * ci->width[0] + 2.02 * ci_dx_max_part_safe;
  const float shift_threshold_y_i =
      2.02 * ci->width[1] + 2.02 * ci_dx_max_part_safe;
  const float shift_threshold_z_i =
      2.02 * ci->width[2] + 2.02 * ci_dx_max_part_safe;
  const float shift_threshold_x_j =
      2.02 * cj->width[0] + 2.02 * cj_dx_max_part_safe;
  const float shift_threshold_y_j =
      2.02 * cj->width[1] + 2.02 * cj_dx_max_part_safe;
  const float shift_threshold_z_j =
      2.02 * cj->width[2] + 2.02 * cj_dx_max_part_safe;
#endif /* SWIFT_DEBUG_CHECKS */

  const double hi_max = min(h_hi, ci->hydro.h_max);
  const double hj_max = min(h_hi, cj->hydro.h_max);
  const int count_i = ci->hydro.count;
  const int count_j = cj->hydro.count;
  struct part *restrict parts_i = ci->hydro.parts;
  struct part *restrict parts_j = cj->hydro.parts;

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  /* Maximal displacement since last rebuild */
  const double dx_max = (ci->hydro.dx_max_sort + cj->hydro.dx_max_sort);

  /* Position on the axis of the particles closest to the interface */
  const double di_max = sort_i[count_i - 1].d;
  const double dj_min = sort_j[0].d;

  /* Shifts to apply to the particles to be in a good frame */
  const double shift_i[3] = {cj->loc[0] + shift[0], cj->loc[1] + shift[1],
                             cj->loc[2] + shift[2]};
  const double shift_j[3] = {cj->loc[0], cj->loc[1], cj->loc[2]};

  int count_active_i = 0, count_active_j = 0;
  struct sort_entry *restrict sort_active_i = NULL;
  struct sort_entry *restrict sort_active_j = NULL;

  // MATTHIEU: temporary disable this optimization
  if (0 /*&& cell_is_all_active_hydro(ci, e)*/) {
    /* If everybody is active don't bother copying */
    sort_active_i = sort_i;
    count_active_i = count_i;
  } else if (CELL_IS_ACTIVE(ci, e)) {
    if (posix_memalign((void **)&sort_active_i, SWIFT_CACHE_ALIGNMENT,
                       sizeof(struct sort_entry) * count_i) != 0)
      error("Failed to allocate active sortlists.");

    /* Collect the active particles in ci */
    for (int k = 0; k < count_i; k++) {
      const struct part *p = &parts_i[sort_i[k].i];

      /* Note: smaller particles are kept as they may be updated here with a
       * partner from this level. So we don't check (h >= h_lo). */
      if (PART_IS_ACTIVE(p, e) && (p->h < h_hi)) {
        sort_active_i[count_active_i] = sort_i[k];
        count_active_i++;
      }
    }
  }

  // MATTHIEU: temporary disable this optimization
  if (0 /*&& cell_is_all_active_hydro(cj, e)*/) {
    /* If everybody is active don't bother copying */
    sort_active_j = sort_j;
    count_active_j = count_j;
  } else if (CELL_IS_ACTIVE(cj, e)) {
    if (posix_memalign((void **)&sort_active_j, SWIFT_CACHE_ALIGNMENT,
                       sizeof(struct sort_entry) * count_j) != 0)
      error("Failed to allocate active sortlists.");

    /* Collect the active particles in cj */
    for (int k = 0; k < count_j; k++) {
      const struct part *p = &parts_j[sort_j[k].i];

      /* Note: smaller particles are kept as they may be updated here with a
       * partner from this level. So we don't check (h >= h_lo). */
      if (PART_IS_ACTIVE(p, e) && (p->h < h_hi)) {
        sort_active_j[count_active_j] = sort_j[k];
        count_active_j++;
      }
    }
  }

  /* Loop over *all* the parts in ci starting from the centre until
     we are out of range of anything in cj (using the maximal hi). */
  for (int pid = count_i - 1;
       pid >= 0 &&
       sort_i[pid].d + hi_max * kernel_gamma + dx_max - rshift > dj_min;
       pid--) {

    /* Get a hold of the ith part in ci. */
    struct part *pi = &parts_i[sort_i[pid].i];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    const float hi = pi->h;

    /* All the pairs of pi have h above the range of this level */
    if (hi >= h_hi) continue;

    /* Smallest h of pj that puts the pair in the range of this level */
    const float hj_lo = (hi >= h_lo) ? 0.f : h_lo;

    /* Is there anything we need to interact with (for this specific hi) ? */
    const double di = sort_i[pid].d + hi * kernel_gamma + dx_max - rshift;
    if (di < dj_min) continue;

    /* Get some additional information about pi */
    const float hig2 = hi * hi * kernel_gamma2;
    const float pix = pi->x[0] - shift_i[0];
    const float piy = pi->x[1] - shift_i[1];
    const float piz = pi->x[2] - shift_i[2];

    /* Can pi be updated here? It may itself be smaller than this level
     * (hi < h_lo) when its partner sits at this level, so only hi < h_hi is
     * checked; the pair's window is checked below. A foreign active pi loops
     * over all of cj if the loop writes inactive neighbours: an inactive
     * local pj gets the pair term on this rank only. */
    const int update_i = PART_IS_ACTIVE(pi, e) &&
                         (local_i || LOOP_UPDATES_INACTIVE_NEIGHBOURS) &&
                         (hi < h_hi);

#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE) && defined(WITH_MPI) && \
    defined(MPI_SYMMETRIC_FORCE_INTERACTION)
    /* ISRF: a foreign active pi books its packet into every local pj,
     * active or not, for r < h_i, at the level of the pair. */
    if (!local_i && local_j && PART_IS_ACTIVE(pi, e) && (hi < h_hi)) {
      for (int pjd = 0; pjd < count_j && sort_j[pjd].d < di; pjd++) {
        struct part *pj = &parts_j[sort_j[pjd].i];
        if (part_is_inhibited(pj, e)) continue;
        const float hj = pj->h;
        const float h_pair = max(hi, hj);
        if (h_pair < h_lo || h_pair >= h_hi) continue;
        const float pjx = pj->x[0] - shift_j[0];
        const float pjy = pj->x[1] - shift_j[1];
        const float pjz = pj->x[2] - shift_j[2];
        const float dx[3] = {pix - pjx, piy - pjy, piz - pjz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
        if (r2 >= hig2) continue;
        runner_iact_nonsym_isrf_packet_hop(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants,
                                           /*book=*/1,
                                           /*reverse=*/0);
      }
    }
#endif

    /* Do we need to only check active parts in cj
       (i.e. pi does not need updating) ? */
    if (!update_i) {

      /* Loop over the *active* parts in cj within range of pi */
      for (int pjd = 0; pjd < count_active_j && sort_active_j[pjd].d < di;
           pjd++) {

        /* Recover pj */
        struct part *pj = &parts_j[sort_active_j[pjd].i];

        /* Skip inhibited particles.
         * Note we are looping over active particles but in the case where
         * the cell thinks all the particles are active (because of the
         * ti_end_max), particles may have nevertheless been inhibted by BH
         * swallowing in the mean time. */
        if (part_is_inhibited(pj, e)) continue;

        const float hj = pj->h;

        /* Skip pairs outside the range of h of this level */
        if (hj < hj_lo) continue;

        const float h_pair = max(hi, hj);

        /* Get the position of pj in the right frame */
        const float pjx = pj->x[0] - shift_j[0];
        const float pjy = pj->x[1] - shift_j[1];
        const float pjz = pj->x[2] - shift_j[2];

        /* Compute the pairwise distance. */
        const float dx[3] = {pjx - pix, pjy - piy, pjz - piz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
        /* Check that particles are in the correct frame after the shifts */
        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i ||
            piy > shift_threshold_y_i || piy < -shift_threshold_y_i ||
            piz > shift_threshold_z_i || piz < -shift_threshold_z_i ||
            pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j ||
            pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j ||
            pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j) {
          /* hydro.xparts is only ever populated for LOCAL cells (see
           * space_rebuild.c/cell_split.c), never for a foreign cj/ci, so
           * guard on local_i/local_j before dereferencing it. Use a
           * sentinel clearly distinct from a real x_diff (unlike 0.f,
           * which a genuinely-unmoved local particle could also report)
           * so the two cases can never be confused when reading the log. */
          const float x_diff_unavailable[3] = {-999.f, -999.f, -999.f};
          const float *xi_diff = local_i
                                     ? ci->hydro.xparts[sort_i[pid].i].x_diff
                                     : x_diff_unavailable;
          const float *xj_diff =
              local_j ? cj->hydro.xparts[sort_active_j[pjd].i].x_diff
                      : x_diff_unavailable;
#ifdef SWIFT_DEBUG_CHECKS
          const int pi_n_sf_spawn_events =
              local_i
                  ? ci->hydro.xparts[sort_i[pid].i].sf_data.n_sf_spawn_events
                  : -1;
          const int pj_n_sf_spawn_events =
              local_j ? cj->hydro.xparts[sort_active_j[pjd].i]
                            .sf_data.n_sf_spawn_events
                      : -1;
#else
          const int pi_n_sf_spawn_events = -1;
          const int pj_n_sf_spawn_events = -1;
#endif
          const float grav_unavailable[3] = {-999.f, -999.f, -999.f};
          const float pi_gpart_mass =
              (local_i && pi->gpart) ? pi->gpart->mass : -999.f;
          const float pj_gpart_mass =
              (local_j && pj->gpart) ? pj->gpart->mass : -999.f;
          const float *pi_a_grav =
              (local_i && pi->gpart) ? pi->gpart->a_grav : grav_unavailable;
          const float *pj_a_grav =
              (local_j && pj->gpart) ? pj->gpart->a_grav : grav_unavailable;
          message(
              "OUT_OF_FRAME_PROBE_DOPAIR2 step=%d nodeID=%d ci_cellID=%lld "
              "cj_cellID=%lld ci_local=%d cj_local=%d ci_sinks=%d "
              "cj_sinks=%d ci_depth=%d cj_depth=%d ci_count=%d cj_count=%d "
              "ci_dx_max_part=%e cj_dx_max_part=%e ci_dx_max_sort=%e "
              "cj_dx_max_sort=%e ci_h_max=%e cj_h_max=%e "
              "ci_ti_old_part=%lld cj_ti_old_part=%lld "
              "ci_ti_old_part_on_entry=%lld cj_ti_old_part_on_entry=%lld "
              "ci_drift_force_on_entry=%d cj_drift_force_on_entry=%d "
              "ci_is_own_hydro_super=%d cj_is_own_hydro_super=%d "
              "ci_ti_sort=%lld cj_ti_sort=%lld ci_sf_ran_at_tic=%lld "
              "cj_sf_ran_at_tic=%lld ti_current=%lld "
              "sf_mass_stars=%e sf_min_mass_frac_plus_one=%e "
              "pid=%d sort_i_idx=%d "
              "pjd=%d sort_j_idx=%d "
              "pi_id=%lld pi_mass=%e pi_gpart_mass=%e pi_n_sf_spawn_events=%d "
              "pi_rho=%e pi_u=%e pi_pressure=%e pi_soundspeed=%e "
              "pi_a_hydro=(%e,%e,%e) pi_a_grav=(%e,%e,%e) "
              "pi_v=(%e,%e,%e) pi_h=%e pi_time_bin=%d "
              "pi_ti_drift=%lld pi_x_diff=(%e,%e,%e) "
              "pj_id=%lld pj_mass=%e pj_gpart_mass=%e pj_n_sf_spawn_events=%d "
              "pj_rho=%e pj_u=%e pj_pressure=%e pj_soundspeed=%e "
              "pj_a_hydro=(%e,%e,%e) pj_a_grav=(%e,%e,%e) "
              "pj_v=(%e,%e,%e) pj_h=%e pj_time_bin=%d "
              "pj_ti_drift=%lld pj_x_diff=(%e,%e,%e)",
              e->step, e->nodeID, ci->cellID, cj->cellID, local_i, local_j,
              ci->sinks.count, cj->sinks.count, ci->depth, cj->depth,
              ci->hydro.count, cj->hydro.count, ci->hydro.dx_max_part,
              cj->hydro.dx_max_part, ci->hydro.dx_max_sort,
              cj->hydro.dx_max_sort, ci->hydro.h_max, cj->hydro.h_max,
              (long long)ci->hydro.ti_old_part,
              (long long)cj->hydro.ti_old_part,
              (long long)ci->hydro.ti_old_part_on_entry,
              (long long)cj->hydro.ti_old_part_on_entry,
              ci->hydro.drift_force_on_entry, cj->hydro.drift_force_on_entry,
              ci == ci->hydro.super, cj == cj->hydro.super,
              (long long)ci->hydro.ti_sort, (long long)cj->hydro.ti_sort,
              (long long)ci->hydro.sf_ran_at_tic,
              (long long)cj->hydro.sf_ran_at_tic, (long long)e->ti_current,
              e->star_formation ? e->star_formation->mass_stars : -1.f,
              e->star_formation ? e->star_formation->min_mass_frac_plus_one
                                : -1.f,
              pid, sort_i[pid].i, pjd, sort_active_j[pjd].i, pi->id, pi->mass,
              pi_gpart_mass, pi_n_sf_spawn_events, pi->rho, pi->u,
              pi->force.pressure, pi->force.soundspeed, pi->a_hydro[0],
              pi->a_hydro[1], pi->a_hydro[2], pi_a_grav[0], pi_a_grav[1],
              pi_a_grav[2], pi->v[0], pi->v[1], pi->v[2], pi->h, pi->time_bin,
              (long long)pi->ti_drift, xi_diff[0], xi_diff[1], xi_diff[2],
              pj->id, pj->mass, pj_gpart_mass, pj_n_sf_spawn_events, pj->rho,
              pj->u, pj->force.pressure, pj->force.soundspeed, pj->a_hydro[0],
              pj->a_hydro[1], pj->a_hydro[2], pj_a_grav[0], pj_a_grav[1],
              pj_a_grav[2], pj->v[0], pj->v[1], pj->v[2], pj->h, pj->time_bin,
              (long long)pj->ti_drift, xj_diff[0], xj_diff[1], xj_diff[2]);
        }

        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i)
          error(
              "Invalid particle position in X for pi (pix=%e ci->width[0]=%e)",
              pix, ci->width[0]);
        if (piy > shift_threshold_y_i || piy < -shift_threshold_y_i)
          error(
              "Invalid particle position in Y for pi (piy=%e ci->width[1]=%e)",
              piy, ci->width[1]);
        if (piz > shift_threshold_z_i || piz < -shift_threshold_z_i)
          error(
              "Invalid particle position in Z for pi (piz=%e ci->width[2]=%e)",
              piz, ci->width[2]);
        if (pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j)
          error(
              "Invalid particle position in X for pj (pjx=%e ci->width[0]=%e)",
              pjx, ci->width[0]);
        if (pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j)
          error(
              "Invalid particle position in Y for pj (pjy=%e ci->width[1]=%e)",
              pjy, ci->width[1]);
        if (pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j)
          error(
              "Invalid particle position in Z for pj (pjz=%e ci->width[2]=%e)",
              pjz, ci->width[2]);

#if defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");

        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif
#endif

        /* Hit or miss?
           (note that we will do the other condition in the reverse loop) */
        if (r2 < hig2 && (hi < h_hi) && (h_pair >= h_lo)) {

#ifdef SWIFT_DEBUG_CHECKS
          if (h_pair < h_lo || h_pair >= h_hi)
            error("Inappropriate h for this level!");
#endif

          IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
          IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
          runner_iact_nonsym_isrf_packet_hop(
              r2, dx, hj, hi, pj, pi, a, H, packet_constants,
              local_i && local_j, local_j && PART_IS_ACTIVE(pi, e));
#endif
#if CHEMISTRY_FLUX_LOOP
          IACT_CHEMISTRY_FLUX(dx, hj, hi, pj, pi, /*both_updatable_here=*/0,
                              /*local_first=*/local_j,
                              /*local_second=*/local_i);
#endif
        }
      } /* loop over the active parts in cj. */

#if CHEMISTRY_FLUX_LOOP
      /* A foreign active pi that the chemistry flux exchange must still
         visit: an inactive pj only exchanges the flux, as on the rank of pi.
         A separate walk leaves the hydro loop above unchanged. */
      if (LOOP_VISITS_INACTIVE_NEIGHBOURS &&
          !LOOP_UPDATES_INACTIVE_NEIGHBOURS && PART_IS_ACTIVE(pi, e)) {
        for (int pjd = 0; pjd < count_j && sort_j[pjd].d < di; pjd++) {
          struct part *pj = &parts_j[sort_j[pjd].i];
          if (part_is_inhibited(pj, e) || PART_IS_ACTIVE(pj, e)) continue;

          const float hj = pj->h;
          const float h_pair = max(hi, hj);
          if (h_pair < h_lo || h_pair >= h_hi) continue;

          const float pjx = pj->x[0] - shift_j[0];
          const float pjy = pj->x[1] - shift_j[1];
          const float pjz = pj->x[2] - shift_j[2];
          const float dx[3] = {pix - pjx, piy - pjy, piz - pjz};
          const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
          if (fabsf(pix) > shift_threshold_x_i ||
              fabsf(piy) > shift_threshold_y_i ||
              fabsf(piz) > shift_threshold_z_i ||
              fabsf(pjx) > shift_threshold_x_j ||
              fabsf(pjy) > shift_threshold_y_j ||
              fabsf(pjz) > shift_threshold_z_j)
            error("Invalid particle position (pi=%e %e %e, pj=%e %e %e)", pix,
                  piy, piz, pjx, pjy, pjz);
#if defined(DO_DRIFT_DEBUG_CHECKS)
          if (pi->ti_drift != e->ti_current || pj->ti_drift != e->ti_current)
            error("Particle pi or pj not drifted to current time");
#endif
#endif

          if (r2 < hig2)
            IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj, /*both_updatable_here=*/0,
                                /*local_first=*/local_i,
                                /*local_second=*/local_j);
        }
      }
#endif
    }

    else { /* pi is active, we may need to update pi and pj */

      /* Loop over *all* the parts in cj in range of pi. */
      for (int pjd = 0; pjd < count_j && sort_j[pjd].d < di; pjd++) {

        /* Recover pj */
        struct part *pj = &parts_j[sort_j[pjd].i];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pj, e)) continue;

        const float hj = pj->h;

        /* Skip pairs outside the range of h of this level */
        if (hj < hj_lo || hj >= h_hi) continue;

        const float h_pair = max(hi, hj);

        /* Get the position of pj in the right frame */
        const float pjx = pj->x[0] - shift_j[0];
        const float pjy = pj->x[1] - shift_j[1];
        const float pjz = pj->x[2] - shift_j[2];

        /* Compute the pairwise distance. */
        const float dx[3] = {pix - pjx, piy - pjy, piz - pjz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
        /* Check that particles are in the correct frame after the shifts */
        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i ||
            piy > shift_threshold_y_i || piy < -shift_threshold_y_i ||
            piz > shift_threshold_z_i || piz < -shift_threshold_z_i ||
            pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j ||
            pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j ||
            pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j) {
          /* hydro.xparts is only ever populated for LOCAL cells, never for
           * a foreign cj/ci, so guard on local_i/local_j before
           * dereferencing it. Sentinel clearly distinct from a real
           * x_diff. A received (foreign) part's ->gpart is explicitly
           * NULLed on receipt (runner_recv.c), so guard that the same way. */
          const float x_diff_unavailable[3] = {-999.f, -999.f, -999.f};
          const float *xi_diff = local_i
                                     ? ci->hydro.xparts[sort_i[pid].i].x_diff
                                     : x_diff_unavailable;
          const float *xj_diff = local_j
                                     ? cj->hydro.xparts[sort_j[pjd].i].x_diff
                                     : x_diff_unavailable;
#ifdef SWIFT_DEBUG_CHECKS
          const int pi_n_sf_spawn_events =
              local_i
                  ? ci->hydro.xparts[sort_i[pid].i].sf_data.n_sf_spawn_events
                  : -1;
          const int pj_n_sf_spawn_events =
              local_j
                  ? cj->hydro.xparts[sort_j[pjd].i].sf_data.n_sf_spawn_events
                  : -1;
#else
          const int pi_n_sf_spawn_events = -1;
          const int pj_n_sf_spawn_events = -1;
#endif
          const float grav_unavailable[3] = {-999.f, -999.f, -999.f};
          const float pi_gpart_mass =
              (local_i && pi->gpart) ? pi->gpart->mass : -999.f;
          const float pj_gpart_mass =
              (local_j && pj->gpart) ? pj->gpart->mass : -999.f;
          const float *pi_a_grav =
              (local_i && pi->gpart) ? pi->gpart->a_grav : grav_unavailable;
          const float *pj_a_grav =
              (local_j && pj->gpart) ? pj->gpart->a_grav : grav_unavailable;
          message(
              "OUT_OF_FRAME_PROBE_DOPAIR1 step=%d nodeID=%d ci_cellID=%lld "
              "cj_cellID=%lld ci_local=%d cj_local=%d ci_depth=%d "
              "cj_depth=%d ci_count=%d cj_count=%d ci_dx_max_part=%e "
              "cj_dx_max_part=%e ci_dx_max_sort=%e cj_dx_max_sort=%e "
              "ci_h_max=%e cj_h_max=%e ci_ti_old_part=%lld "
              "cj_ti_old_part=%lld ci_ti_old_part_on_entry=%lld "
              "cj_ti_old_part_on_entry=%lld ci_drift_force_on_entry=%d "
              "cj_drift_force_on_entry=%d ci_is_own_hydro_super=%d "
              "cj_is_own_hydro_super=%d ci_ti_sort=%lld cj_ti_sort=%lld "
              "ci_sf_ran_at_tic=%lld cj_sf_ran_at_tic=%lld ti_current=%lld "
              "sf_mass_stars=%e sf_min_mass_frac_plus_one=%e "
              "pid=%d sort_i_idx=%d pjd=%d sort_j_idx=%d pi_id=%lld "
              "pi_mass=%e pi_gpart_mass=%e pi_n_sf_spawn_events=%d "
              "pi_rho=%e pi_u=%e pi_pressure=%e pi_soundspeed=%e "
              "pi_a_hydro=(%e,%e,%e) pi_a_grav=(%e,%e,%e) "
              "pi_v=(%e,%e,%e) pi_h=%e pi_time_bin=%d "
              "pi_ti_drift=%lld pi_x_diff=(%e,%e,%e) pj_id=%lld pj_mass=%e "
              "pj_gpart_mass=%e pj_n_sf_spawn_events=%d pj_rho=%e pj_u=%e "
              "pj_pressure=%e pj_soundspeed=%e pj_a_hydro=(%e,%e,%e) "
              "pj_a_grav=(%e,%e,%e) "
              "pj_v=(%e,%e,%e) pj_h=%e pj_time_bin=%d pj_ti_drift=%lld "
              "pj_x_diff=(%e,%e,%e)",
              e->step, e->nodeID, ci->cellID, cj->cellID, local_i, local_j,
              ci->depth, cj->depth, ci->hydro.count, cj->hydro.count,
              ci->hydro.dx_max_part, cj->hydro.dx_max_part,
              ci->hydro.dx_max_sort, cj->hydro.dx_max_sort, ci->hydro.h_max,
              cj->hydro.h_max, (long long)ci->hydro.ti_old_part,
              (long long)cj->hydro.ti_old_part,
              (long long)ci->hydro.ti_old_part_on_entry,
              (long long)cj->hydro.ti_old_part_on_entry,
              ci->hydro.drift_force_on_entry, cj->hydro.drift_force_on_entry,
              ci == ci->hydro.super, cj == cj->hydro.super,
              (long long)ci->hydro.ti_sort, (long long)cj->hydro.ti_sort,
              (long long)ci->hydro.sf_ran_at_tic,
              (long long)cj->hydro.sf_ran_at_tic, (long long)e->ti_current,
              e->star_formation ? e->star_formation->mass_stars : -1.f,
              e->star_formation ? e->star_formation->min_mass_frac_plus_one
                                : -1.f,
              pid, sort_i[pid].i, pjd, sort_j[pjd].i, pi->id, pi->mass,
              pi_gpart_mass, pi_n_sf_spawn_events, pi->rho, pi->u,
              pi->force.pressure, pi->force.soundspeed, pi->a_hydro[0],
              pi->a_hydro[1], pi->a_hydro[2], pi_a_grav[0], pi_a_grav[1],
              pi_a_grav[2], pi->v[0], pi->v[1], pi->v[2], pi->h, pi->time_bin,
              (long long)pi->ti_drift, xi_diff[0], xi_diff[1], xi_diff[2],
              pj->id, pj->mass, pj_gpart_mass, pj_n_sf_spawn_events, pj->rho,
              pj->u, pj->force.pressure, pj->force.soundspeed, pj->a_hydro[0],
              pj->a_hydro[1], pj->a_hydro[2], pj_a_grav[0], pj_a_grav[1],
              pj_a_grav[2], pj->v[0], pj->v[1], pj->v[2], pj->h, pj->time_bin,
              (long long)pj->ti_drift, xj_diff[0], xj_diff[1], xj_diff[2]);
        }

        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i)
          error(
              "Invalid particle position in X for pi (pix=%e ci->width[0]=%e)",
              pix, ci->width[0]);
        if (piy > shift_threshold_y_i || piy < -shift_threshold_y_i)
          error(
              "Invalid particle position in Y for pi (piy=%e ci->width[1]=%e)",
              piy, ci->width[1]);
        if (piz > shift_threshold_z_i || piz < -shift_threshold_z_i)
          error(
              "Invalid particle position in Z for pi (piz=%e ci->width[2]=%e)",
              piz, ci->width[2]);
        if (pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j)
          error(
              "Invalid particle position in X for pj (pjx=%e ci->width[0]=%e)",
              pjx, ci->width[0]);
        if (pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j)
          error(
              "Invalid particle position in Y for pj (pjy=%e ci->width[1]=%e)",
              pjy, ci->width[1]);
        if (pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j)
          error(
              "Invalid particle position in Z for pj (pjz=%e ci->width[2]=%e)",
              pjz, ci->width[2]);

#if defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");

        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif

#endif

        /* Hit or miss?
           (note that we will do the other condition in the reverse loop) */
        if (r2 < hig2) {

          /* A pair is handled once, at the level of the larger h. */
          const int pair_in_window = (h_pair >= h_lo) && (h_pair < h_hi);

          if (!pair_in_window) continue;

          const int doj = PART_IS_ACTIVE(pj, e) && local_j;

          /* Does pj need to be updated too? */
          if (doj) {

#ifdef SWIFT_DEBUG_CHECKS
            if (h_pair < h_lo || h_pair >= h_hi)
              error("Inappropriate h for this level!");
#endif

            IACT(r2, dx, hi, hj, pi, pj, a, H);
            IACT_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
            runner_iact_chemistry(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_star_formation(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                             cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
            runner_iact_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                      packet_constants);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
            runner_iact_timebin(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                  t_current, cosmo, with_cosmology,
                                  chemistry_properties);
            if (local_i) {
              runner_iact_isrf_packet_hop(r2, dx, hi, hj, pi, pj, a, H,
                                          packet_constants, local_i && local_j,
                                          local_i && local_j);
            } else {
              /* Foreign pi: the inner part came from the booking block */
              const float dx_ji[3] = {-dx[0], -dx[1], -dx[2]};
              runner_iact_nonsym_isrf_packet_hop(r2, dx_ji, hj, hi, pj, pi, a,
                                                 H, packet_constants,
                                                 /*book=*/0,
                                                 /*reverse=*/1);
            }
#endif
#if CHEMISTRY_FLUX_LOOP
            if (local_i) {
              IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj,
                                  /*both_updatable_here=*/1,
                                  /*local_first=*/local_i,
                                  /*local_second=*/local_j);
            } else {
              /* A foreign pi: the exchange starts from the local pj */
              const float mdx[3] = {-dx[0], -dx[1], -dx[2]};
              IACT_CHEMISTRY_FLUX(mdx, hj, hi, pj, pi,
                                  /*both_updatable_here=*/0,
                                  /*local_first=*/local_j,
                                  /*local_second=*/local_i);
            }
#endif
          } else {

#ifdef SWIFT_DEBUG_CHECKS
            if (h_pair < h_lo || h_pair >= h_hi)
              error("Inappropriate h for this level!");
#endif
            IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
            IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
            runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H,
                                    with_self_gravity, cosmo,
                                    e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
            runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                             packet_constants,
                                             PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
            runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
            runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H,
                                         time_base, t_current, cosmo,
                                         with_cosmology, chemistry_properties);
            runner_iact_nonsym_isrf_packet_hop(
                r2, dx, hi, hj, pi, pj, a, H, packet_constants,
                local_i && local_j, local_i && PART_IS_ACTIVE(pj, e));
#endif
#if CHEMISTRY_FLUX_LOOP
            IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj, /*both_updatable_here=*/0,
                                /*local_first=*/local_i,
                                /*local_second=*/local_j);
#endif
          }
        }
      } /* loop over the parts in cj. */
    } /* Is pi active? */
  } /* Loop over all ci */

  /* Loop over *all* the parts in cj starting from the centre until
     we are out of range of anything in ci (using the maximal hj). */
  for (int pjd = 0;
       pjd < count_j &&
       sort_j[pjd].d - hj_max * kernel_gamma - dx_max < di_max - rshift;
       pjd++) {

    /* Get a hold of the jth part in cj. */
    struct part *pj = &parts_j[sort_j[pjd].i];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pj, e)) continue;

    const float hj = pj->h;

    /* Is there anything we need to interact with (for this specific hj) ? */
    const double dj = sort_j[pjd].d - hj * kernel_gamma - dx_max;
    if (dj > di_max - rshift) continue;

    /* Get some additional information about pj */
    const float hjg2 = hj * hj * kernel_gamma2;
    const float pjx = pj->x[0] - shift_j[0];
    const float pjy = pj->x[1] - shift_j[1];
    const float pjz = pj->x[2] - shift_j[2];

    /* Can pj be updated here? It may itself be smaller than this level
     * (hj < h_lo) when its partner sits at this level, so only hj < h_hi is
     * checked; the pair's window is checked below. Same as above for a
     * foreign active pj and an inactive local pi. */
    const int update_j = PART_IS_ACTIVE(pj, e) &&
                         (local_j || LOOP_UPDATES_INACTIVE_NEIGHBOURS) &&
                         (hj < h_hi);

#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE) && defined(WITH_MPI) && \
    defined(MPI_SYMMETRIC_FORCE_INTERACTION)
    /* ISRF: same for a foreign active pj and every local pi with
     * r < h_j. This runs before the h_j window skip below, as it also books
     * pairs whose key is h_i. */
    if (!local_j && local_i && PART_IS_ACTIVE(pj, e) && (hj < h_hi)) {
      for (int pid = count_i - 1; pid >= 0 && sort_i[pid].d - rshift > dj;
           pid--) {
        struct part *pi = &parts_i[sort_i[pid].i];
        if (part_is_inhibited(pi, e)) continue;
        const float hi = pi->h;
        const float h_pair = max(hi, hj);
        if (h_pair < h_lo || h_pair >= h_hi) continue;
        const float pix = pi->x[0] - shift_i[0];
        const float piy = pi->x[1] - shift_i[1];
        const float piz = pi->x[2] - shift_i[2];
        const float dx[3] = {pjx - pix, pjy - piy, pjz - piz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
        if (r2 >= hjg2) continue;
        runner_iact_nonsym_isrf_packet_hop(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants,
                                           /*book=*/1,
                                           /*reverse=*/0);
      }
    }
#endif

    /* The pairs met here have hi < hj, so hj is their key */
    if (hj < h_lo || hj >= h_hi) continue;

    /* Do we need to only check active parts in ci
       (i.e. pj does not need updating) ? */
    if (!update_j) {

      /* Loop over the *active* parts in ci. */
      for (int pid = count_active_i - 1;
           pid >= 0 && sort_active_i[pid].d - rshift > dj; pid--) {

        /* Recover pi */
        struct part *pi = &parts_i[sort_active_i[pid].i];

        /* Skip inhibited particles.
         * Note we are looping over active particles but in the case where
         * the cell thinks all the particles are active (because of the
         * ti_end_max), particles may have nevertheless been inhibted by BH
         * swallowing in the mean time. */
        if (part_is_inhibited(pi, e)) continue;

        const float hi = pi->h;
        const float hig2 = hi * hi * kernel_gamma2;
        const float h_pair = max(hi, hj);

        /* Get the position of pi in the right frame */
        const float pix = pi->x[0] - shift_i[0];
        const float piy = pi->x[1] - shift_i[1];
        const float piz = pi->x[2] - shift_i[2];

        /* Compute the pairwise distance. */
        const float dx[3] = {pix - pjx, piy - pjy, piz - pjz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
        /* Check that particles are in the correct frame after the shifts */
        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i ||
            piy > shift_threshold_y_i || piy < -shift_threshold_y_i ||
            piz > shift_threshold_z_i || piz < -shift_threshold_z_i ||
            pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j ||
            pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j ||
            pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j) {
          /* hydro.xparts is only ever populated for LOCAL cells, never for
           * a foreign cj/ci, so guard on local_i/local_j before
           * dereferencing it. Sentinel clearly distinct from a real
           * x_diff. A received (foreign) part's ->gpart is explicitly
           * NULLed on receipt (runner_recv.c), so guard that the same way. */
          const float x_diff_unavailable[3] = {-999.f, -999.f, -999.f};
          const float *xi_diff = local_i
                                     ? ci->hydro.xparts[sort_i[pid].i].x_diff
                                     : x_diff_unavailable;
          const float *xj_diff = local_j
                                     ? cj->hydro.xparts[sort_j[pjd].i].x_diff
                                     : x_diff_unavailable;
#ifdef SWIFT_DEBUG_CHECKS
          const int pi_n_sf_spawn_events =
              local_i
                  ? ci->hydro.xparts[sort_i[pid].i].sf_data.n_sf_spawn_events
                  : -1;
          const int pj_n_sf_spawn_events =
              local_j
                  ? cj->hydro.xparts[sort_j[pjd].i].sf_data.n_sf_spawn_events
                  : -1;
#else
          const int pi_n_sf_spawn_events = -1;
          const int pj_n_sf_spawn_events = -1;
#endif
          const float grav_unavailable[3] = {-999.f, -999.f, -999.f};
          const float pi_gpart_mass =
              (local_i && pi->gpart) ? pi->gpart->mass : -999.f;
          const float pj_gpart_mass =
              (local_j && pj->gpart) ? pj->gpart->mass : -999.f;
          const float *pi_a_grav =
              (local_i && pi->gpart) ? pi->gpart->a_grav : grav_unavailable;
          const float *pj_a_grav =
              (local_j && pj->gpart) ? pj->gpart->a_grav : grav_unavailable;
          message(
              "OUT_OF_FRAME_PROBE_DOPAIR1 step=%d nodeID=%d ci_cellID=%lld "
              "cj_cellID=%lld ci_local=%d cj_local=%d ci_depth=%d "
              "cj_depth=%d ci_count=%d cj_count=%d ci_dx_max_part=%e "
              "cj_dx_max_part=%e ci_dx_max_sort=%e cj_dx_max_sort=%e "
              "ci_h_max=%e cj_h_max=%e ci_ti_old_part=%lld "
              "cj_ti_old_part=%lld ci_ti_old_part_on_entry=%lld "
              "cj_ti_old_part_on_entry=%lld ci_drift_force_on_entry=%d "
              "cj_drift_force_on_entry=%d ci_is_own_hydro_super=%d "
              "cj_is_own_hydro_super=%d ci_ti_sort=%lld cj_ti_sort=%lld "
              "ci_sf_ran_at_tic=%lld cj_sf_ran_at_tic=%lld ti_current=%lld "
              "sf_mass_stars=%e sf_min_mass_frac_plus_one=%e "
              "pid=%d sort_i_idx=%d pjd=%d sort_j_idx=%d pi_id=%lld "
              "pi_mass=%e pi_gpart_mass=%e pi_n_sf_spawn_events=%d "
              "pi_rho=%e pi_u=%e pi_pressure=%e pi_soundspeed=%e "
              "pi_a_hydro=(%e,%e,%e) pi_a_grav=(%e,%e,%e) "
              "pi_v=(%e,%e,%e) pi_h=%e pi_time_bin=%d "
              "pi_ti_drift=%lld pi_x_diff=(%e,%e,%e) pj_id=%lld pj_mass=%e "
              "pj_gpart_mass=%e pj_n_sf_spawn_events=%d pj_rho=%e pj_u=%e "
              "pj_pressure=%e pj_soundspeed=%e pj_a_hydro=(%e,%e,%e) "
              "pj_a_grav=(%e,%e,%e) "
              "pj_v=(%e,%e,%e) pj_h=%e pj_time_bin=%d pj_ti_drift=%lld "
              "pj_x_diff=(%e,%e,%e)",
              e->step, e->nodeID, ci->cellID, cj->cellID, local_i, local_j,
              ci->depth, cj->depth, ci->hydro.count, cj->hydro.count,
              ci->hydro.dx_max_part, cj->hydro.dx_max_part,
              ci->hydro.dx_max_sort, cj->hydro.dx_max_sort, ci->hydro.h_max,
              cj->hydro.h_max, (long long)ci->hydro.ti_old_part,
              (long long)cj->hydro.ti_old_part,
              (long long)ci->hydro.ti_old_part_on_entry,
              (long long)cj->hydro.ti_old_part_on_entry,
              ci->hydro.drift_force_on_entry, cj->hydro.drift_force_on_entry,
              ci == ci->hydro.super, cj == cj->hydro.super,
              (long long)ci->hydro.ti_sort, (long long)cj->hydro.ti_sort,
              (long long)ci->hydro.sf_ran_at_tic,
              (long long)cj->hydro.sf_ran_at_tic, (long long)e->ti_current,
              e->star_formation ? e->star_formation->mass_stars : -1.f,
              e->star_formation ? e->star_formation->min_mass_frac_plus_one
                                : -1.f,
              pid, sort_i[pid].i, pjd, sort_j[pjd].i, pi->id, pi->mass,
              pi_gpart_mass, pi_n_sf_spawn_events, pi->rho, pi->u,
              pi->force.pressure, pi->force.soundspeed, pi->a_hydro[0],
              pi->a_hydro[1], pi->a_hydro[2], pi_a_grav[0], pi_a_grav[1],
              pi_a_grav[2], pi->v[0], pi->v[1], pi->v[2], pi->h, pi->time_bin,
              (long long)pi->ti_drift, xi_diff[0], xi_diff[1], xi_diff[2],
              pj->id, pj->mass, pj_gpart_mass, pj_n_sf_spawn_events, pj->rho,
              pj->u, pj->force.pressure, pj->force.soundspeed, pj->a_hydro[0],
              pj->a_hydro[1], pj->a_hydro[2], pj_a_grav[0], pj_a_grav[1],
              pj_a_grav[2], pj->v[0], pj->v[1], pj->v[2], pj->h, pj->time_bin,
              (long long)pj->ti_drift, xj_diff[0], xj_diff[1], xj_diff[2]);
        }

        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i)
          error(
              "Invalid particle position in X for pi (pix=%e ci->width[0]=%e)",
              pix, ci->width[0]);
        if (piy > shift_threshold_y_i || piy < -shift_threshold_y_i)
          error(
              "Invalid particle position in Y for pi (piy=%e ci->width[1]=%e)",
              piy, ci->width[1]);
        if (piz > shift_threshold_z_i || piz < -shift_threshold_z_i)
          error(
              "Invalid particle position in Z for pi (piz=%e ci->width[2]=%e)",
              piz, ci->width[2]);
        if (pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j)
          error(
              "Invalid particle position in X for pj (pjx=%e ci->width[0]=%e)",
              pjx, ci->width[0]);
        if (pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j)
          error(
              "Invalid particle position in Y for pj (pjy=%e ci->width[1]=%e)",
              pjy, ci->width[1]);
        if (pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j)
          error(
              "Invalid particle position in Z for pj (pjz=%e ci->width[2]=%e)",
              pjz, ci->width[2]);

#if defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif
#endif

        /* Hit or miss?
           (note that we must avoid the r2 < hig2 cases we already processed) */
        if (r2 < hjg2 && r2 >= hig2 && (hj < h_hi) && (h_pair >= h_lo)) {

#ifdef SWIFT_DEBUG_CHECKS
          if (h_pair < h_lo || h_pair >= h_hi)
            error("Inappropriate h for this level!");
#endif

          IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
          IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
          runner_iact_nonsym_isrf_packet_hop(
              r2, dx, hi, hj, pi, pj, a, H, packet_constants,
              local_i && local_j, local_i && PART_IS_ACTIVE(pj, e));
#endif
#if CHEMISTRY_FLUX_LOOP
          IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj, /*both_updatable_here=*/0,
                              /*local_first=*/local_i,
                              /*local_second=*/local_j);
#endif
        }
      } /* loop over the active parts in ci. */

#if CHEMISTRY_FLUX_LOOP
      /* Same for a foreign active pj and an inactive pi */
      if (LOOP_VISITS_INACTIVE_NEIGHBOURS &&
          !LOOP_UPDATES_INACTIVE_NEIGHBOURS && PART_IS_ACTIVE(pj, e)) {
        for (int pid = count_i - 1; pid >= 0 && sort_i[pid].d - rshift > dj;
             pid--) {
          struct part *pi = &parts_i[sort_i[pid].i];
          if (part_is_inhibited(pi, e) || PART_IS_ACTIVE(pi, e)) continue;

          const float hi = pi->h;
          const float hig2 = hi * hi * kernel_gamma2;
          const float h_pair = max(hi, hj);
          const float pix = pi->x[0] - shift_i[0];
          const float piy = pi->x[1] - shift_i[1];
          const float piz = pi->x[2] - shift_i[2];
          const float dx[3] = {pjx - pix, pjy - piy, pjz - piz};
          const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
          if (fabsf(pix) > shift_threshold_x_i ||
              fabsf(piy) > shift_threshold_y_i ||
              fabsf(piz) > shift_threshold_z_i ||
              fabsf(pjx) > shift_threshold_x_j ||
              fabsf(pjy) > shift_threshold_y_j ||
              fabsf(pjz) > shift_threshold_z_j)
            error("Invalid particle position (pi=%e %e %e, pj=%e %e %e)", pix,
                  piy, piz, pjx, pjy, pjz);
#if defined(DO_DRIFT_DEBUG_CHECKS)
          if (pi->ti_drift != e->ti_current || pj->ti_drift != e->ti_current)
            error("Particle pi or pj not drifted to current time");
#endif
#endif

          if (r2 < hjg2 && r2 >= hig2 && (hj < h_hi) && (h_pair >= h_lo))
            IACT_CHEMISTRY_FLUX(dx, hj, hi, pj, pi, /*both_updatable_here=*/0,
                                /*local_first=*/local_j,
                                /*local_second=*/local_i);
        }
      }
#endif
    }

    else { /* pj is active, we may need to update pj and pi */

      /* Loop over *all* the parts in ci. */
      for (int pid = count_i - 1; pid >= 0 && sort_i[pid].d - rshift > dj;
           pid--) {

        /* Recover pi */
        struct part *pi = &parts_i[sort_i[pid].i];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pi, e)) continue;

        const float hi = pi->h;
        const float hig2 = hi * hi * kernel_gamma2;
        const float h_pair = max(hi, hj);

        /* Get the position of pi in the right frame */
        const float pix = pi->x[0] - shift_i[0];
        const float piy = pi->x[1] - shift_i[1];
        const float piz = pi->x[2] - shift_i[2];

        /* Compute the pairwise distance. */
        const float dx[3] = {pjx - pix, pjy - piy, pjz - piz};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

#ifdef SWIFT_DEBUG_CHECKS
        /* Check that particles are in the correct frame after the shifts */
        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i ||
            piy > shift_threshold_y_i || piy < -shift_threshold_y_i ||
            piz > shift_threshold_z_i || piz < -shift_threshold_z_i ||
            pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j ||
            pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j ||
            pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j) {
          /* hydro.xparts is only ever populated for LOCAL cells, never for
           * a foreign cj/ci, so guard on local_i/local_j before
           * dereferencing it. Sentinel clearly distinct from a real
           * x_diff. A received (foreign) part's ->gpart is explicitly
           * NULLed on receipt (runner_recv.c), so guard that the same way. */
          const float x_diff_unavailable[3] = {-999.f, -999.f, -999.f};
          const float *xi_diff = local_i
                                     ? ci->hydro.xparts[sort_i[pid].i].x_diff
                                     : x_diff_unavailable;
          const float *xj_diff = local_j
                                     ? cj->hydro.xparts[sort_j[pjd].i].x_diff
                                     : x_diff_unavailable;
#ifdef SWIFT_DEBUG_CHECKS
          const int pi_n_sf_spawn_events =
              local_i
                  ? ci->hydro.xparts[sort_i[pid].i].sf_data.n_sf_spawn_events
                  : -1;
          const int pj_n_sf_spawn_events =
              local_j
                  ? cj->hydro.xparts[sort_j[pjd].i].sf_data.n_sf_spawn_events
                  : -1;
#else
          const int pi_n_sf_spawn_events = -1;
          const int pj_n_sf_spawn_events = -1;
#endif
          const float grav_unavailable[3] = {-999.f, -999.f, -999.f};
          const float pi_gpart_mass =
              (local_i && pi->gpart) ? pi->gpart->mass : -999.f;
          const float pj_gpart_mass =
              (local_j && pj->gpart) ? pj->gpart->mass : -999.f;
          const float *pi_a_grav =
              (local_i && pi->gpart) ? pi->gpart->a_grav : grav_unavailable;
          const float *pj_a_grav =
              (local_j && pj->gpart) ? pj->gpart->a_grav : grav_unavailable;
          message(
              "OUT_OF_FRAME_PROBE_DOPAIR1 step=%d nodeID=%d ci_cellID=%lld "
              "cj_cellID=%lld ci_local=%d cj_local=%d ci_depth=%d "
              "cj_depth=%d ci_count=%d cj_count=%d ci_dx_max_part=%e "
              "cj_dx_max_part=%e ci_dx_max_sort=%e cj_dx_max_sort=%e "
              "ci_h_max=%e cj_h_max=%e ci_ti_old_part=%lld "
              "cj_ti_old_part=%lld ci_ti_old_part_on_entry=%lld "
              "cj_ti_old_part_on_entry=%lld ci_drift_force_on_entry=%d "
              "cj_drift_force_on_entry=%d ci_is_own_hydro_super=%d "
              "cj_is_own_hydro_super=%d ci_ti_sort=%lld cj_ti_sort=%lld "
              "ci_sf_ran_at_tic=%lld cj_sf_ran_at_tic=%lld ti_current=%lld "
              "sf_mass_stars=%e sf_min_mass_frac_plus_one=%e "
              "pid=%d sort_i_idx=%d pjd=%d sort_j_idx=%d pi_id=%lld "
              "pi_mass=%e pi_gpart_mass=%e pi_n_sf_spawn_events=%d "
              "pi_rho=%e pi_u=%e pi_pressure=%e pi_soundspeed=%e "
              "pi_a_hydro=(%e,%e,%e) pi_a_grav=(%e,%e,%e) "
              "pi_v=(%e,%e,%e) pi_h=%e pi_time_bin=%d "
              "pi_ti_drift=%lld pi_x_diff=(%e,%e,%e) pj_id=%lld pj_mass=%e "
              "pj_gpart_mass=%e pj_n_sf_spawn_events=%d pj_rho=%e pj_u=%e "
              "pj_pressure=%e pj_soundspeed=%e pj_a_hydro=(%e,%e,%e) "
              "pj_a_grav=(%e,%e,%e) "
              "pj_v=(%e,%e,%e) pj_h=%e pj_time_bin=%d pj_ti_drift=%lld "
              "pj_x_diff=(%e,%e,%e)",
              e->step, e->nodeID, ci->cellID, cj->cellID, local_i, local_j,
              ci->depth, cj->depth, ci->hydro.count, cj->hydro.count,
              ci->hydro.dx_max_part, cj->hydro.dx_max_part,
              ci->hydro.dx_max_sort, cj->hydro.dx_max_sort, ci->hydro.h_max,
              cj->hydro.h_max, (long long)ci->hydro.ti_old_part,
              (long long)cj->hydro.ti_old_part,
              (long long)ci->hydro.ti_old_part_on_entry,
              (long long)cj->hydro.ti_old_part_on_entry,
              ci->hydro.drift_force_on_entry, cj->hydro.drift_force_on_entry,
              ci == ci->hydro.super, cj == cj->hydro.super,
              (long long)ci->hydro.ti_sort, (long long)cj->hydro.ti_sort,
              (long long)ci->hydro.sf_ran_at_tic,
              (long long)cj->hydro.sf_ran_at_tic, (long long)e->ti_current,
              e->star_formation ? e->star_formation->mass_stars : -1.f,
              e->star_formation ? e->star_formation->min_mass_frac_plus_one
                                : -1.f,
              pid, sort_i[pid].i, pjd, sort_j[pjd].i, pi->id, pi->mass,
              pi_gpart_mass, pi_n_sf_spawn_events, pi->rho, pi->u,
              pi->force.pressure, pi->force.soundspeed, pi->a_hydro[0],
              pi->a_hydro[1], pi->a_hydro[2], pi_a_grav[0], pi_a_grav[1],
              pi_a_grav[2], pi->v[0], pi->v[1], pi->v[2], pi->h, pi->time_bin,
              (long long)pi->ti_drift, xi_diff[0], xi_diff[1], xi_diff[2],
              pj->id, pj->mass, pj_gpart_mass, pj_n_sf_spawn_events, pj->rho,
              pj->u, pj->force.pressure, pj->force.soundspeed, pj->a_hydro[0],
              pj->a_hydro[1], pj->a_hydro[2], pj_a_grav[0], pj_a_grav[1],
              pj_a_grav[2], pj->v[0], pj->v[1], pj->v[2], pj->h, pj->time_bin,
              (long long)pj->ti_drift, xj_diff[0], xj_diff[1], xj_diff[2]);
        }

        if (pix > shift_threshold_x_i || pix < -shift_threshold_x_i)
          error(
              "Invalid particle position in X for pi (pix=%e ci->width[0]=%e)",
              pix, ci->width[0]);
        if (piy > shift_threshold_y_i || piy < -shift_threshold_y_i)
          error(
              "Invalid particle position in Y for pi (piy=%e ci->width[1]=%e)",
              piy, ci->width[1]);
        if (piz > shift_threshold_z_i || piz < -shift_threshold_z_i)
          error(
              "Invalid particle position in Z for pi (piz=%e ci->width[2]=%e)",
              piz, ci->width[2]);
        if (pjx > shift_threshold_x_j || pjx < -shift_threshold_x_j)
          error(
              "Invalid particle position in X for pj (pjx=%e ci->width[0]=%e)",
              pjx, ci->width[0]);
        if (pjy > shift_threshold_y_j || pjy < -shift_threshold_y_j)
          error(
              "Invalid particle position in Y for pj (pjy=%e ci->width[1]=%e)",
              pjy, ci->width[1]);
        if (pjz > shift_threshold_z_j || pjz < -shift_threshold_z_j)
          error(
              "Invalid particle position in Z for pj (pjz=%e ci->width[2]=%e)",
              pjz, ci->width[2]);

#if defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif
#endif

        /* Hit or miss?
           (note that we must avoid the r2 < hig2 cases we already processed) */
        if (r2 < hjg2 && r2 >= hig2) {

          /* A pair is handled once, at the level of the larger h. */
          const int pair_in_window = (h_pair >= h_lo) && (h_pair < h_hi);

          if (!pair_in_window) continue;

          const int doi = PART_IS_ACTIVE(pi, e) && local_i;

          /* Does pi need to be updated too? */
          if (doi) {

#ifdef SWIFT_DEBUG_CHECKS
            if (h_pair < h_lo || h_pair >= h_hi)
              error("Inappropriate h for this level!");
#endif

            IACT(r2, dx, hj, hi, pj, pi, a, H);
            IACT_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
            runner_iact_chemistry(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_star_formation(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_sink(r2, dx, hj, hi, pj, pi, a, H, with_self_gravity,
                             cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
            runner_iact_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                      packet_constants);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
            runner_iact_timebin(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                  t_current, cosmo, with_cosmology,
                                  chemistry_properties);
            if (local_j) {
              runner_iact_isrf_packet_hop(r2, dx, hj, hi, pj, pi, a, H,
                                          packet_constants, local_i && local_j,
                                          local_i && local_j);
            } else {
              /* Foreign pj: the inner part came from the booking block */
              const float dx_ij[3] = {-dx[0], -dx[1], -dx[2]};
              runner_iact_nonsym_isrf_packet_hop(r2, dx_ij, hi, hj, pi, pj, a,
                                                 H, packet_constants,
                                                 /*book=*/0,
                                                 /*reverse=*/1);
            }
#endif
#if CHEMISTRY_FLUX_LOOP
            if (local_j) {
              IACT_CHEMISTRY_FLUX(dx, hj, hi, pj, pi,
                                  /*both_updatable_here=*/1,
                                  /*local_first=*/local_j,
                                  /*local_second=*/local_i);
            } else {
              /* A foreign pj: the exchange starts from the local pi */
              const float mdx[3] = {-dx[0], -dx[1], -dx[2]};
              IACT_CHEMISTRY_FLUX(mdx, hi, hj, pi, pj,
                                  /*both_updatable_here=*/0,
                                  /*local_first=*/local_i,
                                  /*local_second=*/local_j);
            }
#endif
          } else {

#ifdef SWIFT_DEBUG_CHECKS
            if (h_pair < h_lo || h_pair >= h_hi)
              error("Inappropriate h for this level!");
#endif

            IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
            IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
            runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H,
                                    with_self_gravity, cosmo,
                                    e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
            runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                             packet_constants,
                                             PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
            runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
            runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H,
                                         time_base, t_current, cosmo,
                                         with_cosmology, chemistry_properties);
            runner_iact_nonsym_isrf_packet_hop(
                r2, dx, hj, hi, pj, pi, a, H, packet_constants,
                local_i && local_j, local_j && PART_IS_ACTIVE(pi, e));
#endif
#if CHEMISTRY_FLUX_LOOP
            IACT_CHEMISTRY_FLUX(dx, hj, hi, pj, pi, /*both_updatable_here=*/0,
                                /*local_first=*/local_j,
                                /*local_second=*/local_i);
#endif
          }
        }
      } /* loop over the parts in ci. */
    } /* Is pj active? */
  } /* Loop over all cj */

  /* Clean-up if necessary */  // MATTHIEU: temporary disable this optimization
  if (CELL_IS_ACTIVE(ci, e))   // && !cell_is_all_active_hydro(ci, e))
    free(sort_active_i);
  if (CELL_IS_ACTIVE(cj, e))  // && !cell_is_all_active_hydro(cj, e))
    free(sort_active_j);

  TIMER_TOC(TIMER_DOPAIR);
}

/**
 * @brief Determine which version of DOPAIR2 needs to be called depending on the
 * orientation of the cells or whether DOPAIR2 needs to be called at all.
 *
 * @param r #runner
 * @param ci #cell ci
 * @param cj #cell cj
 * @param h_lo Only consider pairs with max(h_i, h_j) >= h_lo.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 */
void DOPAIR2_BRANCH(struct runner *r, struct cell *ci, struct cell *cj,
                    const float h_lo, const float h_hi) {

  const struct engine *e = r->e;

  /* Anything to do here? */
  if (ci->hydro.count == 0 || cj->hydro.count == 0) return;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(ci, e) && !CELL_IS_ACTIVE(cj, e)) return;

  /* Check that cells are drifted. */
  if (!CELL_ARE_PART_DRIFTED(ci, e) || !CELL_ARE_PART_DRIFTED(cj, e))
    error("Interacting undrifted cells.");

  /* Get the sort ID. */
  double shift[3] = {0.0, 0.0, 0.0};
  const int sid = space_getsid_and_swap_cells(e->s, &ci, &cj, shift);

  /* Have the cells been sorted? */
  if (!(ci->hydro.sorted & (1 << sid)) ||
      ci->hydro.dx_max_sort_old > space_maxreldx * ci->dmin)
    error("Interacting unsorted cells (ci).");

  if (!(cj->hydro.sorted & (1 << sid)) ||
      cj->hydro.dx_max_sort_old > space_maxreldx * cj->dmin)
    error("Interacting unsorted cells (cj).");

#ifdef SWIFT_DEBUG_CHECKS
  /* Check that the dx_max_sort values in the cells are indeed an upper
     bound on particle movement. */
  runner_check_sort_shift_hydro(ci, cj, sid, e);
  runner_check_sort_shift_hydro(cj, ci, sid, e);
#endif /* SWIFT_DEBUG_CHECKS */

#ifdef SWIFT_USE_NAIVE_INTERACTIONS
  DOPAIR2_NAIVE(r, ci, cj, h_lo, h_hi);
#elif defined(WITH_VECTORIZATION) && defined(GADGET2_SPH) && \
    (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  /* The vector version has no limits in h */
  if (!sort_is_corner(sid) && h_lo == 0.f && h_hi == FLT_MAX)
    runner_dopair2_force_vec(r, ci, cj, sid, shift);
  else
    DOPAIR2(r, ci, cj, h_lo, h_hi, sid, shift);
#else
  DOPAIR2(r, ci, cj, h_lo, h_hi, sid, shift);
#endif
}

/**
 * @brief Compute the cell self-interaction (non-symmetric).
 *
 * @param r The #runner.
 * @param c The #cell.
 * @param h_lo Only consider particles with h >= h_lo.
 * @param h_hi Only consider particles with h < h_hi.
 */
void DOSELF1(struct runner *r, const struct cell *c, const float h_lo,
             const float h_hi) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  struct part *parts = c->hydro.parts;
  const int count = c->hydro.count;

  /* Set up a list of the particles for which we want to compute interactions */
  int *indt = NULL;
  int countdt = 0, firstdt = 0;
  if (posix_memalign((void **)&indt, VEC_SIZE * sizeof(int),
                     count * sizeof(int)) != 0)
    error("Failed to allocate indt.");
  for (int k = 0; k < count; k++) {
    const struct part *p = &parts[k];
    if (PART_IS_ACTIVE(p, e) && (p->h >= h_lo) && (p->h < h_hi)) {
      indt[countdt] = k;
      countdt += 1;
    }
  }

  /* Cosmological terms */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  /* Loop over *all* the particles (i.e. the ones to update and not to update).
   *
   * Note the additional condition to make the loop abort if all the active
   * particles have been processed. */
  for (int pid = 0; pid < count && firstdt < countdt; pid++) {

    /* Get a pointer to the ith particle. */
    struct part *restrict pi = &parts[pid];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    /* Get the particle position and (square of) search radius. */
    const double pix[3] = {pi->x[0], pi->x[1], pi->x[2]};
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;

    /* Is the ith particle active and in the range of h we care about? */
    const int update_i = PART_IS_ACTIVE(pi, e) && (hi >= h_lo) && (hi < h_hi);

    /* If false then it can only act as a neighbour of others */
    if (!update_i) {

      /* Loop over the particles we want to update. */
      for (int pjd = firstdt; pjd < countdt; pjd++) {

        /* Get a pointer to the jth particle. (by construction pi != pj) */
        struct part *restrict pj = &parts[indt[pjd]];

        /* This particle's (square of) search radius. */
        const float hj = pj->h;
        const float hjg2 = hj * hj * kernel_gamma2;

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif

        /* Compute the (square of) pairwise distance. */
        const double pjx[3] = {pj->x[0], pj->x[1], pj->x[2]};
        const float dx[3] = {(float)(pjx[0] - pix[0]), (float)(pjx[1] - pix[1]),
                             (float)(pjx[2] - pix[2])};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

        /* Hit or miss? */
        if (r2 < hjg2) {

#ifdef SWIFT_DEBUG_CHECKS
          if (hj < h_lo || hj >= h_hi) error("Inappropriate h for this level!");
#endif

          IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
          IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
#endif
        }
      } /* loop over all the particles we want to update. */
    }

    /* Otherwise, interact with all candidates. */
    else {

      /* We caught a live one!
       * Move the start of the list of active ones by one slot as it will have
       * been fully processed after the following loop so no need to consider it
       * in the previous loop any more. */
      firstdt += 1;

      /* Loop over *all* the particles (i.e. the ones to update and not to
       * update) but starting from where we are in the overall list. */
      for (int pjd = pid + 1; pjd < count; pjd++) {

        /* Get a pointer to the jth particle (by construction pi != pj). */
        struct part *restrict pj = &parts[pjd];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pj, e)) continue;

        /* This particle's (square of) search radius. */
        const float hj = pj->h;
        const float hjg2 = hj * hj * kernel_gamma2;

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif

        /* Compute the (square of) pairwise distance. */
        const double pjx[3] = {pj->x[0], pj->x[1], pj->x[2]};
        float dx[3] = {(float)(pix[0] - pjx[0]), (float)(pix[1] - pjx[1]),
                       (float)(pix[2] - pjx[2])};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

        /* Decide which of the two particles to update */

        /* We know pi is active and in the right range of h
         * -> Only check the distance to pj */
        const int doi = (r2 < hig2);

        /* We know nothing about pj
         * -> Check whether it is active
         * -> Check whether it is in the right range of h
         * -> Check the distance to pi */
        const int doj = (PART_IS_ACTIVE(pj, e)) && (hj >= h_lo) &&
                        (hj < h_hi) && (r2 < hjg2);

        /* Hit or miss? */
        if (doi && doj) {

#ifdef SWIFT_DEBUG_CHECKS
          if (hi < h_lo || hi >= h_hi) error("Inappropriate h for this level!");
          if (hj < h_lo || hj >= h_hi) error("Inappropriate h for this level!");
#endif
          /* Update both pi and pj */

          IACT(r2, dx, hi, hj, pi, pj, a, H);
          IACT_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                           cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                    packet_constants);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                t_current, cosmo, with_cosmology,
                                chemistry_properties);
#endif
        } else if (doi) {

#ifdef SWIFT_DEBUG_CHECKS
          if (hi < h_lo || hi >= h_hi) error("Inappropriate h for this level!");
#endif
          /* Update only pi */

          IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
          IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
#endif
        } else if (doj) {

#ifdef SWIFT_DEBUG_CHECKS
          if (hj < h_lo || hj >= h_hi) error("Inappropriate h for this level!");
#endif

          /* Update only pj */

          dx[0] = -dx[0];
          dx[1] = -dx[1];
          dx[2] = -dx[2];
          IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
          IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
#endif
        } /* Hit or miss */
      } /* loop over all other particles. */
    } /* pi is active */
  } /* loop over all particles. */

  free(indt);

  TIMER_TOC(TIMER_DOSELF);
}

/**
 * @brief Determine which version of DOSELF1 needs to be called depending on the
 * optimisation level.
 *
 * @param r #runner
 * @param c #cell c
 * @param h_lo Only consider particles with h >= h_lo.
 * @param h_hi Only consider particles with h < h_hi.
 */
void DOSELF1_BRANCH(struct runner *r, const struct cell *c, const float h_lo,
                    const float h_hi) {

  const struct engine *e = r->e;

  /* Anything to do here? */
  if (c->hydro.count == 0) return;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(c, e)) return;

#ifdef SWIFT_DEBUG_CHECKS

  /* Did we mess up the recursion? */
  if (c->hydro.h_max_old * kernel_gamma > c->dmin)
    if (h_hi == FLT_MAX && c->hydro.h_max_active * kernel_gamma > c->dmin)
      error("Cell smaller than smoothing length");

  /* Did we mess up the recursion? */
  if (h_lo >= h_hi) error("Empty range of h in the recursion logic");
  if (h_lo > 0.f &&
      (!c->split || c->hydro.count < space_recurse_size_self_hydro))
    error("Lower limit in h on a leaf in the recursion logic");
  if (h_lo == 0.f && c->split &&
      c->hydro.count >= space_recurse_size_self_hydro)
    error("No lower limit in h on a split cell in the recursion logic");
#endif

  /* Check that cells are drifted. */
  if (!CELL_ARE_PART_DRIFTED(c, e)) error("Interacting undrifted cell.");

#if defined(SWIFT_USE_NAIVE_INTERACTIONS)
  DOSELF1_NAIVE(r, c, h_lo, h_hi);
#elif defined(WITH_VECTORIZATION) && defined(GADGET2_SPH) && \
    (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  /* The vector version has no limits in h */
  if (h_lo == 0.f && h_hi == FLT_MAX)
    runner_doself1_density_vec(r, c);
  else
    DOSELF1(r, c, h_lo, h_hi);
#else
  DOSELF1(r, c, h_lo, h_hi);
#endif
}

/**
 * @brief Compute the cell self-interaction (symmetric).
 *
 * @param r The #runner.
 * @param c The #cell.
 * @param h_lo Only consider pairs with max(h_i, h_j) >= h_lo.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 */
void DOSELF2(struct runner *r, const struct cell *c, const float h_lo,
             const float h_hi) {

  const struct engine *e = r->e;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT) || \
    (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  const struct radiation_packet_constants *packet_constants =
      feedback_get_radiation_packet_constants(e->feedback_props);
#endif
  const struct cosmology *cosmo = e->cosmology;
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);
#endif
#if CHEMISTRY_FLUX_LOOP
  const double time_base = e->time_base;
  const integertime_t t_current = e->ti_current;
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct chemistry_global_data *chemistry_properties = e->chemistry;
#endif

  TIMER_TIC;

  struct part *parts = c->hydro.parts;
  const int count = c->hydro.count;

  /* Set up a list of the particles for which we want to compute interactions */
  int *indt = NULL;
  int countdt = 0, firstdt = 0;
  if (posix_memalign((void **)&indt, VEC_SIZE * sizeof(int),
                     count * sizeof(int)) != 0)
    error("Failed to allocate indt.");
  for (int k = 0; k < count; k++) {
    const struct part *p = &parts[k];
    /* Note: smaller particles are kept as they may be updated here with a
     * partner from this level. So we don't check (h >= h_lo). */
    if (PART_IS_ACTIVE(p, e) && (p->h < h_hi)) {
      indt[countdt] = k;
      countdt += 1;
    }
  }

  /* Cosmological terms and physical constants */
  const float a = cosmo->a;
  const float H = cosmo->H;
  GET_MU0();

  /* Loop over *all* the particles (the ones to update and others!) in the cell.
   *
   * Note the additional condition to make the loop abort if all the active
   * particles have been processed. */
  for (int pid = 0; pid < count && firstdt < countdt; pid++) {

    /* Get a pointer to the ith particle. */
    struct part *restrict pi = &parts[pid];

    /* Skip inhibited particles. */
    if (part_is_inhibited(pi, e)) continue;

    /* Get the particle position and (square of) search radius. */
    const double pix[3] = {pi->x[0], pi->x[1], pi->x[2]};
    const float hi = pi->h;
    const float hig2 = hi * hi * kernel_gamma2;

    /* All the pairs of pi have h above the range of this level */
    if (hi >= h_hi) continue;

    /* Smallest h of pj that puts the pair in the range of this level */
    const float hj_lo = (hi >= h_lo) ? 0.f : h_lo;

    /* Is the ith particle active and in the range of h we care about? */
    const int update_i = PART_IS_ACTIVE(pi, e) && (hi < h_hi);

    /* If false then it can only act as a neighbour of others */
    if (!update_i) {

      /* Loop over the active particles we want to update. */
      for (int pjd = firstdt; pjd < countdt; pjd++) {

        /* Get a pointer to the jth particle. (by construction pi != pj) */
        struct part *restrict pj = &parts[indt[pjd]];

        /* This particle's (square of) search radius. */
        const float hj = pj->h;

        /* Skip pairs outside the range of h of this level */
        if (hj < hj_lo) continue;

        const float hjg2 = hj * hj * kernel_gamma2;
        const float h_pair = max(hi, hj);

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif

        /* Compute the (square of) pairwise distance. */
        const double pjx[3] = {pj->x[0], pj->x[1], pj->x[2]};
        const float dx[3] = {(float)(pjx[0] - pix[0]), (float)(pjx[1] - pix[1]),
                             (float)(pjx[2] - pix[2])};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

        /* Hit or miss?
         * The pair is handled once, at the level of the larger h. */
        if ((r2 < hig2 || r2 < hjg2) && (hi < h_hi) && (h_pair >= h_lo)) {

#ifdef SWIFT_DEBUG_CHECKS
          if (h_pair < h_lo || h_pair >= h_hi)
            error("Inappropriate h for this level!");
#endif

          IACT_NONSYM(r2, dx, hj, hi, pj, pi, a, H);
          IACT_NONSYM_MHD(r2, dx, hj, hi, pj, pi, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_sink(r2, dx, hj, hi, pj, pi, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hj, hi, pj, pi, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pi, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hj, hi, pj, pi, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hj, hi, pj, pi, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
          runner_iact_nonsym_isrf_packet_hop(r2, dx, hj, hi, pj, pi, a, H,
                                             packet_constants, 1,
                                             PART_IS_ACTIVE(pi, e));
#endif
#if CHEMISTRY_FLUX_LOOP
          IACT_CHEMISTRY_FLUX(dx, hj, hi, pj, pi, /*both_updatable_here=*/0,
                              /*local_first=*/1, /*local_second=*/1);
#endif
        }
      } /* loop over all other particles. */
    }

    /* Otherwise, interact with all candidates. */
    else {

      /* We caught a live one!
       * Move the start of the list of active ones by one slot as it will have
       * been fully processed after the following loop so no need to consider it
       * in the previous loop any more. */
      firstdt += 1;

      /* Loop over *all* the particles (i.e. the ones to update and not to
       * update) but starting from where we are in the overall list. */
      for (int pjd = pid + 1; pjd < count; pjd++) {

        /* Get a pointer to the jth particle. */
        struct part *restrict pj = &parts[pjd];

        /* Skip inhibited particles. */
        if (part_is_inhibited(pj, e)) continue;

        /* This particle's (square of) search radius. */
        const float hj = pj->h;

        /* Skip pairs outside the range of h of this level */
        if (hj < hj_lo || hj >= h_hi) continue;

        const float hjg2 = hj * hj * kernel_gamma2;
        const float h_pair = max(hi, hj);

#if defined(SWIFT_DEBUG_CHECKS) && defined(DO_DRIFT_DEBUG_CHECKS)
        /* Check that particles have been drifted to the current time */
        if (pi->ti_drift != e->ti_current)
          error("Particle pi not drifted to current time");
        if (pj->ti_drift != e->ti_current)
          error("Particle pj not drifted to current time");
#endif

        /* Compute the (square of) pairwise distance. */
        const double pjx[3] = {pj->x[0], pj->x[1], pj->x[2]};
        float dx[3] = {(float)(pix[0] - pjx[0]), (float)(pix[1] - pjx[1]),
                       (float)(pix[2] - pjx[2])};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

        /* Decide which of the two particles to update */

        /* A pair is handled once, at the level of the larger h. Both
         * particles are updated there if active. */
        const int pair_in_window = (h_pair >= h_lo) && (h_pair < h_hi);

        /* We know pi is active
         * -> Check the h window and the distance to pj */
        const int doi = pair_in_window && ((r2 < hig2) || (r2 < hjg2));

        /* We know nothing about pj
         * -> Check whether it is active
         * -> Check the h window and the distance to pi */
        const int doj = (PART_IS_ACTIVE(pj, e)) && pair_in_window &&
                        ((r2 < hjg2) || (r2 < hig2));

        /* Hit or miss? */
        if (doi && doj) {

#ifdef SWIFT_DEBUG_CHECKS
          if (h_pair < h_lo || h_pair >= h_hi)
            error("Inappropriate h for this level!");
#endif

          /* Update both pi and pj */

          IACT(r2, dx, hi, hj, pi, pj, a, H);
          IACT_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_sink(r2, dx, hi, hj, pi, pj, a, H, with_self_gravity,
                           cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                    packet_constants);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                t_current, cosmo, with_cosmology,
                                chemistry_properties);
          runner_iact_isrf_packet_hop(r2, dx, hi, hj, pi, pj, a, H,
                                      packet_constants, 1, 1);
#endif
#if CHEMISTRY_FLUX_LOOP
          IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj, /*both_updatable_here=*/1,
                              /*local_first=*/1, /*local_second=*/1);
#endif
        } else if (doi) {

#ifdef SWIFT_DEBUG_CHECKS
          if (h_pair < h_lo || h_pair >= h_hi)
            error("Inappropriate h for this level!");
#endif

          /* Update only pi */

          IACT_NONSYM(r2, dx, hi, hj, pi, pj, a, H);
          IACT_NONSYM_MHD(r2, dx, hi, hj, pi, pj, mu_0, a, H);
#if (FUNCTION_TASK_LOOP == TASK_LOOP_DENSITY)
          runner_iact_nonsym_chemistry(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_pressure_floor(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_star_formation(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_sink(r2, dx, hi, hj, pi, pj, a, H,
                                  with_self_gravity, cosmo, e->sink_properties);
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_GRADIENT)
          runner_iact_nonsym_gradient_diffusion(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_isrf_gradient(r2, dx, hi, hj, pi, pj, a, H,
                                           packet_constants,
                                           PART_IS_ACTIVE(pj, e));
#endif
#if (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
          runner_iact_nonsym_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_rt_timebin(r2, dx, hi, hj, pi, pj, a, H);
          runner_iact_nonsym_diffusion(r2, dx, hi, hj, pi, pj, a, H, time_base,
                                       t_current, cosmo, with_cosmology,
                                       chemistry_properties);
          runner_iact_nonsym_isrf_packet_hop(r2, dx, hi, hj, pi, pj, a, H,
                                             packet_constants, 1,
                                             PART_IS_ACTIVE(pj, e));
#endif
#if CHEMISTRY_FLUX_LOOP
          IACT_CHEMISTRY_FLUX(dx, hi, hj, pi, pj, /*both_updatable_here=*/0,
                              /*local_first=*/1, /*local_second=*/1);
#endif
        } else if (doj) {

          /* Update only doj
           *
           * Note: This is impossible since if doj==True so does doi */

#ifdef SWIFT_DEBUG_CHECKS
          error("Impossible problem in the logic!!!");
#endif
        } /* Hit or miss */
      } /* loop over all other particles. */
    } /* pi is active */
  } /* loop over all particles. */

  free(indt);

  TIMER_TOC(TIMER_DOSELF);
}

/**
 * @brief Determine which version of DOSELF2 needs to be called depending on the
 * optimisation level.
 *
 * @param r #runner
 * @param c #cell c
 * @param h_lo Only consider pairs with max(h_i, h_j) >= h_lo.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 */
void DOSELF2_BRANCH(struct runner *r, const struct cell *c, const float h_lo,
                    const float h_hi) {

  const struct engine *e = r->e;

  /* Anything to do here? */
  if (c->hydro.count == 0) return;

  /* Anything to do here? */
  if (!CELL_IS_ACTIVE(c, e)) return;

#ifdef SWIFT_DEBUG_CHECKS

  /* Did we mess up the recursion? */
  if (c->hydro.h_max_old * kernel_gamma > c->dmin)
    if (h_hi == FLT_MAX && c->hydro.h_max_active * kernel_gamma > c->dmin)
      error("Cell smaller than smoothing length");

  /* Did we mess up the recursion? */
  if (h_lo >= h_hi) error("Empty range of h in the recursion logic");
  if (h_lo > 0.f &&
      (!c->split || c->hydro.count < space_recurse_size_self_hydro))
    error("Lower limit in h on a leaf in the recursion logic");
  if (h_lo == 0.f && c->split &&
      c->hydro.count >= space_recurse_size_self_hydro)
    error("No lower limit in h on a split cell in the recursion logic");

#endif

  /* Check that cells are drifted. */
  if (!CELL_ARE_PART_DRIFTED(c, e)) error("Interacting undrifted cell.");

#if defined(SWIFT_USE_NAIVE_INTERACTIONS)
  DOSELF2_NAIVE(r, c, h_lo, h_hi);
#elif defined(WITH_VECTORIZATION) && defined(GADGET2_SPH) && \
    (FUNCTION_TASK_LOOP == TASK_LOOP_FORCE)
  /* The vector version has no limits in h */
  if (h_lo == 0.f && h_hi == FLT_MAX)
    runner_doself2_force_vec(r, c);
  else
    DOSELF2(r, c, h_lo, h_hi);
#else
  DOSELF2(r, c, h_lo, h_hi);
#endif
}

/**
 * @brief Compute grouped sub-cell interactions for pairs
 *
 * The particles with h >= h_hi have been handled at a higher level.
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_hi Only consider particles with h < h_hi.
 * @param gettimer Do we have a timer ?
 */
void DOSUB_PAIR1(struct runner *r, struct cell *ci, struct cell *cj,
                 const float h_hi, const int gettimer) {

  struct space *s = r->e->s;
  const struct engine *e = r->e;

#if (FUNCTION_TASK_LOOP == TASK_LOOP_RT_GRADIENT) || \
    (FUNCTION_TASK_LOOP == TASK_LOOP_RT_TRANSPORT)
  const int rt_request = 1;
#else
  const int rt_request = 0;
#endif

  TIMER_TIC;

  /* Should we even bother? */
  if (!CELL_IS_ACTIVE(ci, e) && !CELL_IS_ACTIVE(cj, e)) return;
  if (ci->hydro.count == 0 || cj->hydro.count == 0) return;

#ifdef SWIFT_DEBUG_CHECKS
  /* The drift margin of the recursion relies on these bounds. */
  if (gettimer) {
    cell_check_hydro_dx_outside_max(ci);
    cell_check_hydro_dx_outside_max(cj);
  }
#endif

  /* Get the type of pair and flip ci/cj if needed. */
  double shift[3];
  const int sid = space_getsid_and_swap_cells(s, &ci, &cj, shift);

  /* We reached a leaf OR a cell small enough to be processed quickly */
  if (!ci->split || ci->hydro.count < space_recurse_size_pair_hydro ||
      !cj->split || cj->hydro.count < space_recurse_size_pair_hydro) {

    runner_count_sort_state_hydro(ci, sid, runner_sort_site_pair_leaf);
    runner_count_sort_state_hydro(cj, sid, runner_sort_site_pair_leaf);

    /* Do any of the cells need to be sorted first?
     * Since h_max might have changed, we may not have sorted at this level */
    if (!(ci->hydro.sorted & (1 << sid)) ||
        ci->hydro.dx_max_sort_old > ci->dmin * space_maxreldx) {
      runner_do_hydro_sort(r, ci, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                           rt_request, /*clock=*/0);
    }
    if (!(cj->hydro.sorted & (1 << sid)) ||
        cj->hydro.dx_max_sort_old > cj->dmin * space_maxreldx) {
      runner_do_hydro_sort(r, cj, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                           rt_request, /*clock=*/0);
    }

    /* We interact all the particles not handled above */
    DOPAIR1_BRANCH(r, ci, cj, /*h_lo=*/0.f, h_hi);

  } else {

    /* Both ci and cj are split */

    /* The particles with h >= h_lo can have neighbours in progeny pairs that
       do not touch: they are handled at this level. */
    const float h_lo = cell_pair_hydro_h_split(ci, cj);

    if (h_lo < h_hi &&
        ((CELL_IS_ACTIVE(ci, e) && CELL_H_MAX_SEARCH(ci) >= h_lo) ||
         (CELL_IS_ACTIVE(cj, e) && CELL_H_MAX_SEARCH(cj) >= h_lo))) {

      runner_count_sort_state_hydro(ci, sid, runner_sort_site_pair_leaf);
      runner_count_sort_state_hydro(cj, sid, runner_sort_site_pair_leaf);

      /* Do any of the cells need to be sorted first?
       * Since h_max might have changed, we may not have sorted at this level */
      if (!(ci->hydro.sorted & (1 << sid)) ||
          ci->hydro.dx_max_sort_old > ci->dmin * space_maxreldx) {
        runner_do_hydro_sort(r, ci, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                             rt_request, /*clock=*/0);
      }
      if (!(cj->hydro.sorted & (1 << sid)) ||
          cj->hydro.dx_max_sort_old > cj->dmin * space_maxreldx) {
        runner_do_hydro_sort(r, cj, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                             rt_request, /*clock=*/0);
      }

      DOPAIR1_BRANCH(r, ci, cj, h_lo, h_hi);
    }

    /* Recurse to the lower levels, if anything is left there. */
    const float h_hi_progeny = min(h_hi, h_lo);
    if (h_hi_progeny > 0.f) {
      const struct cell_split_pair *const csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL) {
          DOSUB_PAIR1(r, ci->progeny[pid], cj->progeny[pjd], h_hi_progeny,
                      /*gettimer=*/0);
        }
      }
    }
  }

  if (gettimer) TIMER_TOC(TIMER_DOSUB_PAIR);
}

/**
 * @brief Compute grouped sub-cell interactions for self tasks
 *
 * The particles with h >= h_hi have been handled at a higher level.
 *
 * @param r The #runner.
 * @param c The #cell.
 * @param h_hi Only consider particles with h < h_hi.
 * @param gettimer Do we have a timer ?
 */
void DOSUB_SELF1(struct runner *r, struct cell *c, const float h_hi,
                 const int gettimer) {

  TIMER_TIC;

  /* Should we even bother? */
  if (c->hydro.count == 0 || !CELL_IS_ACTIVE(c, r->e)) return;

  /* We reached a leaf OR a cell small enough to process quickly */
  if (!c->split || c->hydro.count < space_recurse_size_self_hydro) {

    /* We interact all the particles not handled above */
    DOSELF1_BRANCH(r, c, /*h_lo=*/0.f, h_hi);

  } else {

    /* The particles with h >= h_lo are handled at this level. */
    const float h_lo = min(h_hi, cell_self_h_split(c));

    if (h_lo < h_hi && CELL_H_MAX_SEARCH(c) >= h_lo)
      DOSELF1_BRANCH(r, c, h_lo, h_hi);

    /* Recurse to the lower levels. */
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        DOSUB_SELF1(r, c->progeny[k], h_lo, /*gettimer=*/0);
        for (int j = k + 1; j < 8; j++) {
          if (c->progeny[j] != NULL) {
            DOSUB_PAIR1(r, c->progeny[k], c->progeny[j], h_lo,
                        /*gettimer=*/0);
          }
        }
      }
    }
  }

  if (gettimer) TIMER_TOC(TIMER_DOSUB_SELF);
}

/**
 * @brief Compute grouped sub-cell interactions for pairs (symmetric case)
 *
 * The pairs with max(h_i, h_j) >= h_hi have been handled at a higher level.
 *
 * @param r The #runner.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 * @param gettimer Do we have a timer ?
 *
 * @todo Hard-code the sid on the recursive calls to avoid the
 * redundant computations to find the sid on-the-fly.
 */
void DOSUB_PAIR2(struct runner *r, struct cell *ci, struct cell *cj,
                 const float h_hi, const int gettimer) {

  const struct engine *e = r->e;
  struct space *s = e->s;

#if (FUNCTION_TASK_LOOP == TASK_LOOP_RT_GRADIENT) || \
    (FUNCTION_TASK_LOOP == TASK_LOOP_RT_TRANSPORT)
  const int rt_request = 1;
#else
  const int rt_request = 0;
#endif

  TIMER_TIC;

  /* Should we even bother? */
  if (!CELL_IS_ACTIVE(ci, e) && !CELL_IS_ACTIVE(cj, e)) return;
  if (ci->hydro.count == 0 || cj->hydro.count == 0) return;

#ifdef SWIFT_DEBUG_CHECKS
  /* The drift margin of the recursion relies on these bounds. */
  if (gettimer) {
    cell_check_hydro_dx_outside_max(ci);
    cell_check_hydro_dx_outside_max(cj);
  }
#endif

  /* Get the type of pair and flip ci/cj if needed. */
  double shift[3];
  const int sid = space_getsid_and_swap_cells(s, &ci, &cj, shift);

  /* We reached a leaf OR a cell small enough to be processed quickly */
  if (!ci->split || ci->hydro.count < space_recurse_size_pair_hydro ||
      !cj->split || cj->hydro.count < space_recurse_size_pair_hydro) {

    runner_count_sort_state_hydro(ci, sid, runner_sort_site_pair_leaf);
    runner_count_sort_state_hydro(cj, sid, runner_sort_site_pair_leaf);

    /* Do any of the cells need to be sorted first?
     * Since h_max might have changed, we may not have sorted at this level */
    if (!(ci->hydro.sorted & (1 << sid)) ||
        ci->hydro.dx_max_sort_old > ci->dmin * space_maxreldx) {
      runner_do_hydro_sort(r, ci, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                           rt_request, /*clock=*/0);
    }
    if (!(cj->hydro.sorted & (1 << sid)) ||
        cj->hydro.dx_max_sort_old > cj->dmin * space_maxreldx) {
      runner_do_hydro_sort(r, cj, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                           rt_request, /*clock=*/0);
    }

    /* We interact all the pairs not handled above */
    DOPAIR2_BRANCH(r, ci, cj, /*h_lo=*/0.f, h_hi);

  } else {

    /* Both ci and cj are split */

    /* The pairs with max(h_i, h_j) >= h_lo can be in progeny pairs that do
       not touch: they are handled at this level. An inactive particle sets
       the level of its pairs too, hence h_max. */
    const float h_lo = cell_pair_hydro_h_split(ci, cj);

    if (h_lo < h_hi && max(ci->hydro.h_max, cj->hydro.h_max) >= h_lo) {

      runner_count_sort_state_hydro(ci, sid, runner_sort_site_pair_leaf);
      runner_count_sort_state_hydro(cj, sid, runner_sort_site_pair_leaf);

      /* Do any of the cells need to be sorted first?
       * Since h_max might have changed, we may not have sorted at this level */
      if (!(ci->hydro.sorted & (1 << sid)) ||
          ci->hydro.dx_max_sort_old > ci->dmin * space_maxreldx) {
        runner_do_hydro_sort(r, ci, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                             rt_request, /*clock=*/0);
      }
      if (!(cj->hydro.sorted & (1 << sid)) ||
          cj->hydro.dx_max_sort_old > cj->dmin * space_maxreldx) {
        runner_do_hydro_sort(r, cj, (1 << sid), /*cleanup=*/0, /*lock=*/1,
                             rt_request, /*clock=*/0);
      }

      DOPAIR2_BRANCH(r, ci, cj, h_lo, h_hi);
    }

    /* Recurse to the lower levels, if anything is left there. */
    const float h_hi_progeny = min(h_hi, h_lo);
    if (h_hi_progeny > 0.f) {
      const struct cell_split_pair *const csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL) {
          DOSUB_PAIR2(r, ci->progeny[pid], cj->progeny[pjd], h_hi_progeny,
                      /*gettimer=*/0);
        }
      }
    }
  }

  if (gettimer) TIMER_TOC(TIMER_DOSUB_PAIR);
}

/**
 * @brief Compute grouped sub-cell interactions for self tasks (symmetric case)
 *
 * The pairs with max(h_i, h_j) >= h_hi have been handled at a higher level.
 *
 * @param r The #runner.
 * @param c The #cell.
 * @param h_hi Only consider pairs with max(h_i, h_j) < h_hi.
 * @param gettimer Do we have a timer ?
 */
void DOSUB_SELF2(struct runner *r, struct cell *c, const float h_hi,
                 const int gettimer) {

  TIMER_TIC;

  /* Should we even bother? */
  if (c->hydro.count == 0 || !CELL_IS_ACTIVE(c, r->e)) return;

  /* We reached a leaf OR a cell small enough to process quickly */
  if (!c->split || c->hydro.count < space_recurse_size_self_hydro) {

    /* We interact all the pairs not handled above */
    DOSELF2_BRANCH(r, c, /*h_lo=*/0.f, h_hi);

  } else {

    /* The pairs with max(h_i, h_j) >= h_lo are handled at this level. */
    const float h_lo = min(h_hi, cell_self_h_split(c));

    if (h_lo < h_hi && c->hydro.h_max >= h_lo) DOSELF2_BRANCH(r, c, h_lo, h_hi);

    /* Recurse to the lower levels. */
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        DOSUB_SELF2(r, c->progeny[k], h_lo, /*gettimer=*/0);
        for (int j = k + 1; j < 8; j++) {
          if (c->progeny[j] != NULL) {
            DOSUB_PAIR2(r, c->progeny[k], c->progeny[j], h_lo,
                        /*gettimer=*/0);
          }
        }
      }
    }
  }

  if (gettimer) TIMER_TOC(TIMER_DOSUB_SELF);
}

/**
 * @brief Find which sub-cell of a cell contain the subset of particles given
 * by the list of indices.
 *
 * Will throw an error if the sub-cell can't be found.
 *
 * @param c The #cell
 * @param parts An array of #part.
 * @param ind Index of the #part's in the particle array to find in the subs.
 */
struct cell *FIND_SUB(const struct cell *const c,
                      const struct part *const parts, const int *const ind) {

#ifdef SWIFT_DEBUG_CHECKS
  if (!c->split) error("Can't search for subs in a non-split cell");
#endif

  /* Find out in which sub-cell of ci the parts are.
   *
   * Note: We only need to check the first particle in the list */
  for (int k = 0; k < 8; k++) {
    if (c->progeny[k] != NULL) {
      if (&parts[ind[0]] >= &c->progeny[k]->hydro.parts[0] &&
          &parts[ind[0]] <
              &c->progeny[k]->hydro.parts[c->progeny[k]->hydro.count]) {
        return c->progeny[k];
      }
    }
  }
  error("Invalid sub!");
  return NULL;
}

/**
 * @brief Redo the density loop of a subset of the gas of ci against cj.
 *
 * @param r The #runner.
 * @param ci The #cell holding the subset.
 * @param parts The #part array of ci.
 * @param ind The indices of the subset in parts.
 * @param count The number of particles in the subset.
 * @param h_max_redo The largest h of the particles in the subset.
 * @param cj The other #cell.
 * @param gettimer Do we have a timer ?
 */
void DOSUB_PAIR_SUBSET(struct runner *r, struct cell *ci, struct part *parts,
                       const int *ind, const int count, const float h_max_redo,
                       struct cell *cj, const int gettimer) {

  const struct engine *e = r->e;
  struct space *s = e->s;

  TIMER_TIC;

  /* Should we even bother? */
  if (ci->hydro.count == 0 || cj->hydro.count == 0) return;
  if (!cell_is_active_hydro(ci, e)) return;

  /* Recurse? */
  if (cell_can_recurse_in_pair_hydro_task(ci, cj,
                                          max(h_max_redo, ci->hydro.h_max))) {

    /* Find in which sub-cell of ci the particles are */
    struct cell *const sub = FIND_SUB(ci, parts, ind);

    /* Get the type of pair and flip ci/cj if needed. */
    double shift[3];
    const int sid = space_getsid_and_swap_cells(s, &ci, &cj, shift);

    struct cell_split_pair *csp = &cell_split_pairs[sid];
    for (int k = 0; k < csp->count; k++) {
      const int pid = csp->pairs[k].pid;
      const int pjd = csp->pairs[k].pjd;
      if (ci->progeny[pid] == sub && cj->progeny[pjd] != NULL)
        DOSUB_PAIR_SUBSET(r, ci->progeny[pid], parts, ind, count, h_max_redo,
                          cj->progeny[pjd],
                          /*gettimer=*/0);
      if (ci->progeny[pid] != NULL && cj->progeny[pjd] == sub)
        DOSUB_PAIR_SUBSET(r, cj->progeny[pjd], parts, ind, count, h_max_redo,
                          ci->progeny[pid],
                          /*gettimer=*/0);
    }

  }
  /* Otherwise, compute the pair directly. */
  else if (cell_is_active_hydro(ci, e)) {

    /* Do any of the cells need to be drifted first? */
    if (!cell_are_part_drifted(cj, e)) error("Cell should be drifted!");

    DOPAIR_SUBSET_BRANCH(r, ci, parts, ind, count, cj);
  }

  if (gettimer) TIMER_TOC(timer_dosub_subset);
}

/**
 * @brief Redo the density loop of a subset of the gas of ci against ci.
 *
 * @param r The #runner.
 * @param ci The #cell holding the subset.
 * @param parts The #part array of ci.
 * @param ind The indices of the subset in parts.
 * @param count The number of particles in the subset.
 * @param h_max_redo The largest h of the particles in the subset.
 * @param gettimer Do we have a timer ?
 */
void DOSUB_SELF_SUBSET(struct runner *r, struct cell *ci, struct part *parts,
                       const int *ind, const int count, const float h_max_redo,
                       const int gettimer) {

  const struct engine *e = r->e;

  /* Should we even bother? */
  if (ci->hydro.count == 0) return;
  if (!cell_is_active_hydro(ci, e)) return;

  /* Recurse? */
  if (ci->split && cell_can_recurse_in_self_hydro_task(ci)) {

    /* Find in which sub-cell of ci the particles are */
    struct cell *const sub = FIND_SUB(ci, parts, ind);

    /* Loop over all progeny. */
    DOSUB_SELF_SUBSET(r, sub, parts, ind, count, h_max_redo, /*gettimer=*/0);
    for (int j = 0; j < 8; j++)
      if (ci->progeny[j] != sub && ci->progeny[j] != NULL)
        DOSUB_PAIR_SUBSET(r, sub, parts, ind, count, h_max_redo, ci->progeny[j],
                          /*gettimer=*/0);
  }

  /* Otherwise, compute self-interaction. */
  else
    DOSELF_SUBSET_BRANCH(r, ci, parts, ind, count);
}
