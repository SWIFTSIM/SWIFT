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
#include "parser.h"
#include "radiation_packet_internal.h"
#include "star_gas_weights.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/*! Fraction of the light of a hop that the near arrival bins must hold: the
    bulk of a hop. */
#define RADIATION_PACKET_BULK_FRACTION 0.97

/**
 * @brief Report the widest cell frame over the smallest kernel support, and
 * warn on rank 0 if the reach margin is capped.
 *
 * The ratio is printed only when the engine is verbose. The reduction runs on
 * every rank.
 *
 * @param e The #engine.
 */
static void radiation_packet_report_frame_width(const struct engine *e) {
  const struct space *s = e->s;

  float h_min = FLT_MAX;
  for (size_t i = 0; i < s->nr_parts; i++) {
    const struct part *p = &s->parts[i];
    if (p->time_bin != time_bin_inhibited && p->h > 0.f && p->h < h_min)
      h_min = p->h;
  }

#ifdef WITH_MPI
  MPI_Allreduce(MPI_IN_PLACE, &h_min, 1, MPI_FLOAT, MPI_MIN, MPI_COMM_WORLD);
#endif

  if (h_min == FLT_MAX || e->nodeID != 0) return;

  const double width = fmax(s->width[0], fmax(s->width[1], s->width[2]));
  const double ratio = width / (kernel_gamma * h_min);
  const float margin =
      RADIATION_PACKET_REACH_GUARD + radiation_packet_guard_scale / h_min;

  if (e->verbose)
    message(
        "Widest cell frame over the smallest kernel support: %.3g. Reach "
        "margin there: %.3g.",
        ratio, (double)fminf(0.5f, margin));

  if (margin >= 0.5f)
    message(
        "WARNING: the reach margin is capped at 0.5 for the smallest kernel "
        "support. Its float rounding is no longer covered.");
}

/**
 * @brief Number of near arrival bins that light needs on a hop.
 *
 * The light of a hop arrives `r / (v dt_r) + s` receiver steps after the
 * departure of the sender: the hop of length `r h_r` takes `r / q` receiver
 * steps, and a sender `s` times coarser than the receiver spreads its light
 * over `s` more, `s` being @p step_ratio.
 *
 * @param reach Length of the hop over the smoothing length of the receiver.
 * @param q Distance that the light covers in one receiver step, over the
 * smoothing length of the receiver.
 * @param step_ratio Step ratio of the sender to the receiver, at least 1.
 * @return The number of bins.
 */
int radiation_packet_bin_demand(const double reach, const double q,
                                const int step_ratio) {
  return (int)ceil(reach / q) + step_ratio;
}

/**
 * @brief Report the near arrival bins that the configured light speed needs.
 *
 * Only the `fixed` mode bounds `q`, by its time step margin `f_dt`, so the
 * bound is the one case known before the run: a receiver at its step bound
 * has `q = f_dt`, and a shorter step has a smaller `q` and a larger demand.
 * The line is printed with verbose on rank 0, the warning always, both once
 * even if the start-up is called twice. No collective operation.
 *
 * @param e The #engine.
 */
static void radiation_packet_report_bin_demand(const struct engine *e) {
  const struct feedback_props *fp = e->feedback_props;
  static int reported = 0;
  if (e->nodeID != 0 ||
      fp->ISRF_packet_light_speed != isrf_packet_light_speed_fixed || reported)
    return;
  reported = 1;

  const double q = fp->ISRF_packet_light_speed_time_step_margin;
  if (!(q > 0.)) return;

  const int s_max = 1 << time_bin_neighbour_max_delta_bin;
  const int bulk =
      radiation_packet_bin_demand(RADIATION_PACKET_BULK_FRACTION, q, 1);
  const int bulk_coarse =
      radiation_packet_bin_demand(RADIATION_PACKET_BULK_FRACTION, q, s_max);

  if (e->verbose)
    message(
        "ISRF packet near arrival bins: %d configured. A receiver at its step "
        "bound (q = %.3g) needs %d for the bulk of the light and %d for the "
        "kernel edge from a sender of the same step, %d and %d from a sender "
        "%d times coarser; a shorter step needs more.",
        RADIATION_PACKET_BINS, q, bulk,
        radiation_packet_bin_demand(kernel_gamma, q, 1), bulk_coarse,
        radiation_packet_bin_demand(kernel_gamma, q, s_max), s_max);

  if (bulk_coarse > RADIATION_PACKET_BINS)
    message(
        "WARNING: the bulk of the light of a sender %d times coarser than the "
        "receiver needs %d near arrival bins at the step bound, but %d are "
        "configured (RADIATION_PACKET_BINS). The surplus waits in the far "
        "cells and leaves late.",
        s_max, bulk_coarse, RADIATION_PACKET_BINS);
}

/**
 * @brief Start-up of the packet emission, from engine_config().
 *
 * @param e The #engine.
 */
void radiation_packet_startup(const struct engine *e) {
  if (e->feedback_props == NULL) return;

  radiation_packet_set_box(e->s->dim, e->s->periodic);
  radiation_packet_refresh_frame_width(e);
  radiation_packet_report_frame_width(e);
  radiation_packet_report_bin_demand(e);

  const struct feedback_props *fp = e->feedback_props;
  if (fp->ISRF_packet_light_speed == isrf_packet_light_speed_unlimited)
    radiation_packet_set_light_speed(0.0, e->time_base, 0);
  else
    radiation_packet_set_light_speed(
        (double)fp->ISRF_packet_light_speed_fraction_of_c *
            e->physical_constants->const_speed_light_c,
        e->time_base, e->policy & engine_policy_cosmology);

  radiation_packet_set_redshift(e->physical_constants->const_speed_light_c,
                                e->feedback_props->band_edge_weight_PE,
                                e->feedback_props->band_edge_weight_LW,
                                e->feedback_props->band_edge_photon_weight_LW);
}

/**
 * @brief Read the test beams of the packet transport.
 *
 * A beam is #RADIATION_PACKET_TEST_BEAM_FIELDS numbers in internal units, in
 * the order of the RADIATION_PACKET_TEST_BEAM_* offsets. Absent or with zero
 * energy, a beam is off. The direction is normalised. Finiteness is tested on
 * the bit pattern, which -ffinite-math-only cannot fold away.
 *
 * @param params The parameter file.
 * @param beams (return) The beams.
 * @return The number of active beams.
 */
int radiation_packet_read_test_beams(
    struct swift_params *params,
    float beams[RADIATION_PACKET_TEST_BEAMS]
               [RADIATION_PACKET_TEST_BEAM_FIELDS]) {

  int n_active = 0;
  memset(beams, 0,
         sizeof(float) * RADIATION_PACKET_TEST_BEAM_FIELDS *
             RADIATION_PACKET_TEST_BEAMS);

  for (int i = 0; i < RADIATION_PACKET_TEST_BEAMS; i++) {
    char key[64];
    snprintf(key, sizeof(key), "GEARFeedback:ISRF_packet_test_beam_%d", i + 1);
    parser_get_opt_param_float_array(
        params, key, RADIATION_PACKET_TEST_BEAM_FIELDS, beams[i]);
  }

  for (int i = 0; i < RADIATION_PACKET_TEST_BEAMS; i++) {
    float *bm = beams[i];
    float *lower = &bm[RADIATION_PACKET_TEST_BEAM_LOWER];
    float *upper = &bm[RADIATION_PACKET_TEST_BEAM_UPPER];
    float *direction = &bm[RADIATION_PACKET_TEST_BEAM_DIRECTION];
    const float energy_PE = bm[RADIATION_PACKET_TEST_BEAM_ENERGY_PE];
    const float energy_LW = bm[RADIATION_PACKET_TEST_BEAM_ENERGY_LW];

    for (int k = 0; k < RADIATION_PACKET_TEST_BEAM_FIELDS; k++) {
      uint32_t bits;
      memcpy(&bits, &bm[k], sizeof(bits));
      volatile uint32_t opaque = bits;
      if (((opaque >> 23) & 0xFFu) == 0xFFu)
        error("GEARFeedback:ISRF_packet_test_beam_%d: non-finite entry %d.",
              i + 1, k);
    }

    if (energy_PE < 0.f || energy_LW < 0.f)
      error("GEARFeedback:ISRF_packet_test_beam_%d: negative energy.", i + 1);
    if (energy_PE == 0.f && energy_LW == 0.f) continue;

    const float norm =
        sqrtf(direction[0] * direction[0] + direction[1] * direction[1] +
              direction[2] * direction[2]);

    if (!(norm > 0.f))
      error("GEARFeedback:ISRF_packet_test_beam_%d: zero direction.", i + 1);
    for (int k = 0; k < 3; k++) direction[k] /= norm;

    for (int k = 0; k < 3; k++)
      if (!(upper[k] > lower[k]))
        error(
            "GEARFeedback:ISRF_packet_test_beam_%d: the box has upper corner "
            "%g not above lower corner %g on axis %d.",
            i + 1, upper[k], lower[k], k);

    n_active++;
    message(
        "ISRF packet test beam %d is ACTIVE: energy %g (PE) and %g (LW) per "
        "particle in the box, injected once at each particle's first merge, "
        "in no budget.",
        i + 1, energy_PE, energy_LW);
  }

  return n_active;
}

/**
 * @brief Give the particles inside a test beam box their beam pulse, once.
 *
 * The pulse goes into the arrived light of the slot of the beam direction, as a
 * share whose origin lies @a origin_distance_h smoothing lengths behind the
 * particle. Its photon number is its energy (mean photon energy at the band
 * lower edge). The energy is in no budget: a test adds it up from the
 * parameters. Called before the first merge of the particle.
 *
 * @param p The particle.
 * @param beams The beams, see #radiation_packet_read_test_beams.
 * @param origin_distance_h Distance of the origin behind the particle, in
 * smoothing lengths. Large is a collimated beam.
 * @param ti_current Current integer time, the arrival time of the pulse.
 * @param constants The #radiation_packet_constants.
 */
void radiation_packet_inject_test_beams(
    struct part *p,
    const float beams[RADIATION_PACKET_TEST_BEAMS]
                     [RADIATION_PACKET_TEST_BEAM_FIELDS],
    const float origin_distance_h, const integertime_t ti_current,
    const struct radiation_packet_constants *constants) {

  for (int i = 0; i < RADIATION_PACKET_TEST_BEAMS; i++) {
    const float *bm = beams[i];
    const float *lower = &bm[RADIATION_PACKET_TEST_BEAM_LOWER];
    const float *upper = &bm[RADIATION_PACKET_TEST_BEAM_UPPER];
    const float *direction = &bm[RADIATION_PACKET_TEST_BEAM_DIRECTION];
    const double energy[ISRF_OPERATOR_COUNT] = {
        bm[RADIATION_PACKET_TEST_BEAM_ENERGY_PE],
        bm[RADIATION_PACKET_TEST_BEAM_ENERGY_LW]};
    if (energy[0] == 0. && energy[1] == 0.) continue;

    int inside = 1;
    for (int k = 0; k < 3; k++)
      if (!(p->x[k] >= (double)lower[k] && p->x[k] < (double)upper[k]))
        inside = 0;
    if (!inside) continue;

    const float back = origin_distance_h * p->h;
    const float offset[3] = {-back * direction[0], -back * direction[1],
                             -back * direction[2]};
    radiation_packet_deliver(p, constants, energy, energy, offset, 0.f, 0.f, 0,
                             0, (double)ti_current, (double)ti_current);
  }
}

/**
 * @brief Store the natural log of the H2 transmission of the own light of this
 * step: the dissociating over the LW energy, from the double sums.
 *
 * The double sums do not read the stored single-precision dissociating energy,
 * whose flush to zero depends on the units. The LW sum adds float products,
 * which can flush in a slot where the double dissociating product does not.
 * A transmission of 0 is stored as #RADIATION_PACKET_LN_TRANSMISSION_FLOOR.
 * The two logs are subtracted, so that the ratio is never formed. A particle
 * with no LW light stores the floor too.
 *
 * Kept out of line so that the code of the default kernel mean is the one
 * compiled without the log-mean transmission input.
 *
 * @param p The particle.
 * @param dissociating Dissociating energy of the own light, double sum.
 * @param lw LW energy of the own light, double sum.
 */
__attribute__((noinline)) static void radiation_packet_set_ln_transmission(
    struct part *p, const double dissociating, const double lw) {

  double ln_transmission = RADIATION_PACKET_LN_TRANSMISSION_FLOOR;
  if (dissociating > 0. && lw > 0.) {
    ln_transmission = log(dissociating) - log(lw);
    if (ln_transmission < RADIATION_PACKET_LN_TRANSMISSION_FLOOR)
      ln_transmission = RADIATION_PACKET_LN_TRANSMISSION_FLOOR;
  }
  p->feedback_data.LW_ln_transmission = (float)ln_transmission;
}

/**
 * @brief Force loop, log-mean transmission input: add a neighbour with own LW
 * light to the weighted sum of the clipped difference of its log transmission
 * from that of the particle updated in this visit.
 *
 * The difference is clipped to +-#RADIATION_PACKET_LN_TRANSMISSION_CLIP, so
 * that a neighbour in the shadow or with almost no light cannot move the mean
 * by more than its weight times the clip.
 *
 * Out of line for the reason given at #radiation_packet_set_ln_transmission.
 *
 * @param w Kernel weight times neighbour mass.
 * @param pi The updated particle.
 * @param pj The neighbour.
 */
__attribute__((noinline)) void radiation_packet_gather_ln_transmission(
    const float w, struct part *pi, const struct part *pj) {

  if (pj->feedback_data.isrf_packet.band[ISRF_OPERATOR_LW].field_energy > 0.f) {
    float difference = pj->feedback_data.LW_ln_transmission -
                       pi->feedback_data.LW_ln_transmission;
    if (difference > RADIATION_PACKET_LN_TRANSMISSION_CLIP)
      difference = RADIATION_PACKET_LN_TRANSMISSION_CLIP;
    else if (difference < -RADIATION_PACKET_LN_TRANSMISSION_CLIP)
      difference = -RADIATION_PACKET_LN_TRANSMISSION_CLIP;
    pi->feedback_data.ngb_ln_transmission_sum += w * difference;
    pi->feedback_data.ngb_ln_transmission_weight += w;
  }
}

/**
 * @brief End of the gradient loop: normalise the forward advance of each slot
 * and read the own field off the held packets, or let a slot with no
 * downstream neighbour escape into the budget.
 *
 * The held packet of a slot is the light that crosses the particle in one
 * step, over the forward advance of the slot, so its specific energy density is
 * `(E / m) l_par / (c dt)`. The own field is the sum over the slots, then its
 * running mean over `tau` (#radiation_packet_read_mean). With the
 * transported H2 column, the column of the particle is the mean of the slot
 * columns weighted by the dissociating energy of the slot, not averaged over
 * time.
 *
 * @param p The particle.
 * @param a Current scale factor.
 * @param speed_of_light Speed of light.
 * @param dt Physical time since the last merge of the particle.
 * @param tau Time constant of the running mean. 0 or less is off.
 * @param constants The #radiation_packet_constants.
 */
void radiation_packet_end_gradient(
    struct part *p, const float a, const float speed_of_light, const float dt,
    const float tau, const struct radiation_packet_constants *constants) {

  struct feedback_isrf_packet_data *packet = &p->feedback_data.isrf_packet;
  const float m = hydro_get_mass(p);

  /* An unset frame would send every share to one slot. Checked once per
   * particle and step. */
  const float frame_norm =
      radiation_packet_frame_norm2(constants->octant_frame);

  if (!(fabsf(frame_norm - 3.f) < RADIATION_PACKET_FRAME_NORM_TOLERANCE))
    error("The octant frame is unset (norm %e) at the step of particle %lld.",
          frame_norm, p->id);

  radiation_packet_check_occupied(packet, p->id);

  double field_energy[ISRF_OPERATOR_COUNT];
  double field_photons[ISRF_OPERATOR_COUNT];
  double field_dissociating = 0.;
  double field_column_sum = 0.;
  const int with_dissociating =
      feedback_part_tracks_LW_dissociating(&p->feedback_data);
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    field_energy[b] = 0.;
    field_photons[b] = 0.;
  }

  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++) {
    struct feedback_isrf_packet_slot_data *slot = &packet->slot[s];
    if (slot->weight_sum > 0.f) {
      slot->forward_advance /= slot->weight_sum;

      float factor = 0.f;
      if (dt > 0.f && m > 0.f)
        factor = a * slot->forward_advance / (m * speed_of_light * dt);

      for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
        field_energy[b] += (double)(slot->band[b].energy * factor);
        field_photons[b] += (double)(slot->band[b].photons * factor);
      }
      if (with_dissociating) {
        const double dissociating =
            (double)slot->band[ISRF_OPERATOR_LW].energy *
            (double)slot->H2_transmission * (double)factor;
        field_dissociating += dissociating;
        field_column_sum += dissociating * (double)slot->H2_column;
      }
      continue;
    }

    slot->forward_advance = 0.f;
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      struct feedback_isrf_packet_slot_band_data *band = &slot->band[b];
      radiation_packet_budget_escaped(&packet->band[b], (double)band->energy,
                                      (double)band->photons);
      band->energy = 0.f;
      band->photons = 0.f;
    }

    packet->occupied_slots &=
        (radiation_packet_mask_t) ~((radiation_packet_mask_t)1u << s);
  }

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    packet->band[b].field_energy = radiation_packet_read_mean(
        packet->band[b].field_energy, (float)field_energy[b], dt, tau);
    packet->band[b].field_photons = radiation_packet_read_mean(
        packet->band[b].field_photons, (float)field_photons[b], dt, tau);
  }
  if (with_dissociating) {
    packet->field_dissociating_energy = radiation_packet_read_mean(
        packet->field_dissociating_energy, (float)field_dissociating, dt, tau);
    p->feedback_data.LW_line_H2_column =
        field_dissociating > 0. ? (float)(field_column_sum / field_dissociating)
                                : 0.f;
    if (p->feedback_data.ISRF_log_mean_transmission_input)
      radiation_packet_set_ln_transmission(p, field_dissociating,
                                           field_energy[ISRF_OPERATOR_LW]);
  }
}

/**
 * @brief End of the force loop: the held packets have left in shares, and the
 * kernel mean of the own fields is completed with the particle's own term.
 *
 * @param p The particle.
 */
void radiation_packet_end_force(struct part *p) {

  struct feedback_isrf_packet_data *packet = &p->feedback_data.isrf_packet;
  float w_self;
  kernel_eval(0.f, &w_self);
  const float mw = hydro_get_mass(p) * w_self;
  const float norm = 1.f / (packet->ngb_field_weight_sum + mw);

  radiation_packet_check_occupied(packet, p->id);

  packet->occupied_slots = 0;
  for (int s = 0; s < RADIATION_PACKET_SLOTS; s++)
    for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
      packet->slot[s].band[b].energy = 0.f;
      packet->slot[s].band[b].photons = 0.f;
    }

  packet->ngb_mean_field_dissociating_energy =
      (packet->ngb_mean_field_dissociating_energy +
       (double)mw * (double)packet->field_dissociating_energy) *
      (double)norm;

  if (p->feedback_data.ISRF_log_mean_transmission_input)
    radiation_packet_gather_ln_transmission(mw, p, p);

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    struct feedback_isrf_packet_band_data *band = &packet->band[b];
    band->ngb_mean_field_energy =
        (band->ngb_mean_field_energy + mw * band->field_energy) * norm;
    band->ngb_mean_field_photons =
        (band->ngb_mean_field_photons + mw * band->field_photons) * norm;
  }
}

/**
 * @brief The H2-dissociating energy of the two inputs that multiply the kernel
 * mean of the LW energy with a transmission. Out of line, like
 * #radiation_packet_set_ln_transmission.
 *
 * With #radiation_dissociating_input_own_transmission the transmission is
 * that of the particle's own light. With
 * #radiation_dissociating_input_log_mean_transmission it is the clipped log
 * mean over the neighbours and the particle with own LW light. With either, a
 * particle with no own LW light keeps the kernel mean of the dissociating
 * energy.
 *
 * @param p The particle, after the force loop and #radiation_packet_end_force.
 * @param input The #radiation_dissociating_input.
 * @param lw_mean Kernel mean of the LW energy.
 * @param kernel_mean Kernel mean of the dissociating energy.
 * @return The dissociating energy, before the cap.
 */
__attribute__((noinline)) static double
radiation_packet_dissociating_from_transmission(const struct part *p,
                                                const int input,
                                                const double lw_mean,
                                                const double kernel_mean) {

  const struct feedback_part_data *fd = &p->feedback_data;
  const float lw_own = fd->isrf_packet.band[ISRF_OPERATOR_LW].field_energy;
  if (!(lw_own > 0.f)) return kernel_mean;

  if (input == radiation_dissociating_input_own_transmission)
    return lw_mean *
           ((double)fd->isrf_packet.field_dissociating_energy / (double)lw_own);

  if (!(fd->ngb_ln_transmission_weight > 0.f)) return kernel_mean;
  return lw_mean * exp((double)fd->LW_ln_transmission +
                       (double)fd->ngb_ln_transmission_sum /
                           (double)fd->ngb_ln_transmission_weight);
}

/**
 * @brief Write the kernel mean of the own field into the band moments: PE to
 * PE and LW to LW, which the cooling reads, and the LW photon number
 * (`N E_lo`) to LW_PHOTON, which only the snapshot output reads. Also set the
 * LW energy that dissociates H2. With
 * #radiation_packet_constants.cooling_reads_own_field the particle's own field
 * replaces the kernel mean in all of them.
 *
 * Overwrites the moments, including any value from the initial conditions. Call
 * after #radiation_packet_end_force.
 *
 * @param p The particle.
 * @param constants The #radiation_packet_constants.
 */
void radiation_packet_couple_field(
    struct part *p, const struct radiation_packet_constants *constants) {

  const struct feedback_isrf_packet_data *packet =
      &p->feedback_data.isrf_packet;
  const int own = constants->cooling_reads_own_field;

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
    p->feedback_data.isrf_moment[radiation_isrf_operator_owner[b]].u =
        own ? (double)packet->band[b].field_energy
            : (double)packet->band[b].ngb_mean_field_energy;

  p->feedback_data.isrf_moment[ISRF_MOMENT_LW_PHOTON].u =
      own ? (double)packet->band[ISRF_OPERATOR_LW].field_photons
          : (double)packet->band[ISRF_OPERATOR_LW].ngb_mean_field_photons;

  /* The LW sum is in float and can flush to 0 where the double sum does not:
     the lines remove light, they never add it, and no star has a factor above
     the bound. */
  const double lw =
      own ? (double)packet->band[ISRF_OPERATOR_LW].field_energy
          : (double)packet->band[ISRF_OPERATOR_LW].ngb_mean_field_energy;
  const double dissociating_max =
      (double)constants->LW_dissociating_factor_max * lw;
  double dissociating = own ? (double)packet->field_dissociating_energy
                            : packet->ngb_mean_field_dissociating_energy;
  if (constants->cooling_dissociating_input !=
      radiation_dissociating_input_kernel_mean)
    dissociating = radiation_packet_dissociating_from_transmission(
        p, constants->cooling_dissociating_input, lw, dissociating);
  if (dissociating > dissociating_max) dissociating = dissociating_max;
  p->feedback_data.LW_dissociating_u = dissociating;
}

/**
 * @brief Book the emission of a star for this feedback step, and as escaped the
 * light that its receivers do not take, once per step on the rank of the star.
 * Only the budget is booked, so this does nothing without
 * SWIFT_DEBUG_CHECKS_ISRF.
 *
 * An empty cone loses all of its share.
 *
 * @param sp The star, after its density loop.
 * @param Delta_t The star's feedback step.
 */
void radiation_packet_star_book_emission(struct spart *sp,
                                         const float Delta_t) {
#ifdef SWIFT_DEBUG_CHECKS
  sp->feedback_data.radiation.packet.cones_booked = 1;
#endif

#ifdef SWIFT_DEBUG_CHECKS_ISRF
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    const enum radiation_isrf_moment m = radiation_isrf_operator_owner[b];
    const double E = sp->feedback_data.radiation.L_band[m] * (double)Delta_t;
    sp->feedback_data.radiation.packet.emitted_energy[b] += E;
    sp->feedback_data.radiation.packet.emitted_photons[b] +=
        E * sp->feedback_data.radiation.packet.photon_fraction[b];
    radiation_packet_diagnostic(radiation_packet_diagnostic_emitted, E);
  }

  const double floor = radiation_packet_cone_floor(sp);
  const double fraction =
      star_gas_escape_fraction(sp->feedback_data.radiation.packet.cone_weight,
                               floor, RADIATION_PACKET_EMISSION_CONES);
  if (fraction == 0.0) return;

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    const enum radiation_isrf_moment m = radiation_isrf_operator_owner[b];
    const double E =
        sp->feedback_data.radiation.L_band[m] * (double)Delta_t * fraction;
    sp->feedback_data.radiation.packet.escaped_energy[b] += E;
    sp->feedback_data.radiation.packet.escaped_photons[b] +=
        E * sp->feedback_data.radiation.packet.photon_fraction[b];
  }
#endif
}

#if defined(SWIFT_DEBUG_CHECKS) && !defined(WITH_MPI)
/**
 * @brief Debugging checks: report whether the feedback loop delivered to the
 * same receivers as the density loop that summed the cone weights.
 *
 * Both loops take each weight from radiation_packet_star_gas_weight() on the
 * same positions, so the cone weight sums can differ only by summation order.
 * One line per star step reports the receivers, the empty cones (and those
 * with gas beyond #RADIATION_PACKET_EMISSION_EDGE only), the largest relative
 * difference of a cone weight sum, the worst membership difference (density
 * minus feedback loop), the PE energy of the step and the delivered plus
 * escaped fraction of the light, minus one.
 *
 * @param sp The star, after its feedback loop.
 * @param ti_current Current integer time, for the message.
 */
void radiation_packet_check_star_cones(const struct spart *sp,
                                       const integertime_t ti_current) {
  if (!sp->feedback_data.radiation.packet.cones_booked) return;

  const double floor = radiation_packet_cone_floor(sp);
  int n_receivers = 0;
  int n_empty = 0;
  int n_edge_only = 0;
  int n_diff = 0;
  long long id_diff = 0;
  double max_relative_weight_difference = 0.0;
  double cone_weight_delivered_sum = 0.0;

  for (int c = 0; c < RADIATION_PACKET_EMISSION_CONES; c++) {
    const int n = sp->feedback_data.radiation.packet.cone_count[c];
    const int n_d = sp->feedback_data.radiation.packet.cone_count_delivered[c];
    const long long id = sp->feedback_data.radiation.packet.cone_id_sum[c];
    const long long id_d =
        sp->feedback_data.radiation.packet.cone_id_sum_delivered[c];
    const double cone_weight =
        sp->feedback_data.radiation.packet.cone_weight[c];
    const double cone_weight_delivered =
        sp->feedback_data.radiation.packet.cone_weight_delivered[c];

    n_receivers += n;

    if (!(cone_weight > 0.0)) {
      n_empty++;
      if (sp->feedback_data.radiation.packet.cone_edge_count[c] > 0)
        n_edge_only++;
    } else {
      max_relative_weight_difference =
          fmax(max_relative_weight_difference,
               fabs(cone_weight_delivered - cone_weight) / cone_weight);
    }

    cone_weight_delivered_sum += cone_weight_delivered;
    /* The worst membership difference: the largest count difference, else
       a swap at the same count. */
    if (abs(n - n_d) > abs(n_diff) ||
        (n_diff == 0 && id_diff == 0 && id != id_d)) {
      n_diff = n - n_d;
      id_diff = id - id_d;
    }
  }

  /* The delivered shares are those of the feedback loop's weight sum. */
  const double accounted =
      star_gas_global_share(cone_weight_delivered_sum,
                            sp->feedback_data.radiation.packet.cone_weight,
                            floor, RADIATION_PACKET_EMISSION_CONES) +
      star_gas_escape_fraction(sp->feedback_data.radiation.packet.cone_weight,
                               floor, RADIATION_PACKET_EMISSION_CONES);

  const double E_PE = sp->feedback_data.radiation.L_band[ISRF_MOMENT_PE] *
                      (double)sp->feedback_data.radiation.Delta_t;

  message(
      "Packet emission of star %lld at ti_current %lld: %d receivers, %d "
      "empty cones (%d with edge gas only), cone weight sum largest relative "
      "difference %e, h %e and %e, membership difference %d gas (ID sum %lld, "
      "density minus feedback loop), PE energy %e, delivered fraction minus "
      "one %e.",
      sp->id, ti_current, n_receivers, n_empty, n_edge_only,
      max_relative_weight_difference,
      sp->feedback_data.radiation.packet.h_density,
      sp->feedback_data.radiation.packet.h_feedback, n_diff, id_diff, E_PE,
      accounted - 1.0);
}
#endif
