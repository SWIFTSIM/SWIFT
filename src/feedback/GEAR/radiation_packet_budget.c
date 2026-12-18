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
#include "radiation_packet_internal.h"
#include "restart.h"
#include "threadpool.h"

#include <math.h>
#include <string.h>

#ifdef SWIFT_DEBUG_CHECKS_ISRF
/*! The rare events counted on this rank since the start of this run segment
    (reset at a restart): the far cells of a particle became wider, a piece of
    light fell beyond the widest far cells, a delivery went to a receiver that
    moves away faster than the clamp allows. One atomic operation each. */
enum radiation_packet_event {
  radiation_packet_event_coarsening,
  radiation_packet_event_overflow,
  radiation_packet_event_clamp,
  radiation_packet_event_count
};
static long long radiation_packet_event_totals[radiation_packet_event_count] = {
    0, 0, 0};

/*! Count one widening of the far cells of a particle. */
void radiation_packet_count_coarsening(void) {
  __sync_fetch_and_add(
      &radiation_packet_event_totals[radiation_packet_event_coarsening], 1);
}

/*! Count one piece of light that fell beyond the widest far cells. */
void radiation_packet_count_overflow(void) {
  __sync_fetch_and_add(
      &radiation_packet_event_totals[radiation_packet_event_overflow], 1);
}

/*! Count one delivery to a receiver that moves away faster than the clamp
    allows. */
void radiation_packet_count_clamp(void) {
  __sync_fetch_and_add(
      &radiation_packet_event_totals[radiation_packet_event_clamp], 1);
}

/*! Number of particles per chunk of the far energy total. Fixed, so that the
 * partial sums and their order do not depend on the number of threads. */
#define RADIATION_PACKET_FAR_ENERGY_CHUNK 8192

/*! Largest share of the placed light that may land in the far cells before
    #radiation_packet_far_share_report warns. Light in the far cells leaves
    late, by up to `W - 1 = 2^RADIATION_PACKET_FAR_SCALE - 1` receiver steps and
    by half of that on average, so a far share `f` slows the light by about `f
    (W - 1) / (2 R)`, `R` the number of receiver steps of a hop. `R` is a
    property of the run, not of the code: the limit is chosen for `R` between 2
    and 3 (3 is the bulk of a hop at the step bound of the `fixed` mode), where
    `f = 0.03` and `W = 8` slow the light by 0.035 to 0.053. */
#define RADIATION_PACKET_FAR_SHARE_LIMIT 0.03

/*! Smallest number of placements before the cumulative far share can warn.
    A share `f` measured from `n` placements has a relative error of about `1 /
    sqrt(f n)`; `n = 9 / f` makes it a third. The share is weighted by energy,
    so a few large placements can dominate it: 300 is a floor on the noise,
    not an effective sample size. */
#define RADIATION_PACKET_FAR_SHARE_MIN_PLACEMENTS \
  ((int)(9. / RADIATION_PACKET_FAR_SHARE_LIMIT))

/*! Sums of #radiation_packet_placed: for the receivers with a known step, the
    light placed in all, the light placed in the far cells and the number of
    placements; then the same three for the receivers without one. */
enum radiation_packet_placed_sum {
  radiation_packet_placed_sum_all,
  radiation_packet_placed_sum_far,
  radiation_packet_placed_sum_placements,
  radiation_packet_placed_sum_unknown_all,
  radiation_packet_placed_sum_unknown_far,
  radiation_packet_placed_sum_unknown_placements,
  radiation_packet_placed_sum_count
};
#define RADIATION_PACKET_PLACED_SUMS radiation_packet_placed_sum_count

/*! Largest number of threads that place packet light. */
#define RADIATION_PACKET_MAX_THREADS 1024

/**
 * @brief Sum the event counts over the ranks. The result is valid on rank 0
 * only. Collective.
 *
 * @param e The #engine.
 * @param counts (in, out) The counts of this rank, indexed by
 * #radiation_packet_event.
 */
static void radiation_packet_reduce_event_counts(
    const struct engine *e, long long counts[radiation_packet_event_count]) {
#ifdef WITH_MPI
  long long total[radiation_packet_event_count];
  MPI_Reduce(counts, total, radiation_packet_event_count, MPI_LONG_LONG,
             MPI_SUM, 0, MPI_COMM_WORLD);
  if (e->nodeID == 0)
    for (int k = 0; k < radiation_packet_event_count; k++) counts[k] = total[k];
#endif
}

/*! Energy of the new light placed in the arrival bins and cells, in all and in
    the far cells, and the number of placements, since the last
    #radiation_packet_far_share_report. One record per thread, on its own cache
    line, so that the placement takes no atomic operation. Only the light of a
    new share counts. The light of a receiver with a known step is the first
    triple. The light of a receiver without a known step is placed again when
    its step is set: it is the second triple, apart, so that it does not enter
    the first share. The light that a change of the lattice places again is not
    new and is in neither. */
struct radiation_packet_placed {
  double all;
  double far;
  double count;
  double unknown_all;
  double unknown_far;
  double unknown_count;
  char pad[16];
} __attribute__((aligned(64)));

static struct radiation_packet_placed
    radiation_packet_placed_threads[RADIATION_PACKET_MAX_THREADS];
static int radiation_packet_placed_registered = 0;
static _Thread_local struct radiation_packet_placed
    *radiation_packet_placed_mine = NULL;

/*! The same summed over the steps on rank 0, and whether the warning was
    printed. The sums start with the run or with its last restart: they are
    not in the restart file. */
static double radiation_packet_placed_total[RADIATION_PACKET_PLACED_SUMS];
static double radiation_packet_placed_window[RADIATION_PACKET_PLACED_SUMS];
static int radiation_packet_far_share_warned = 0;

/*! The record of the calling thread, registered at its first use. */
static struct radiation_packet_placed *radiation_packet_placed_record(void) {
  if (radiation_packet_placed_mine == NULL) {
    const int k = __atomic_fetch_add(&radiation_packet_placed_registered, 1,
                                     __ATOMIC_RELAXED);
    if (k >= RADIATION_PACKET_MAX_THREADS)
      error("More than %d threads place packet light.",
            RADIATION_PACKET_MAX_THREADS);
    radiation_packet_placed_mine = &radiation_packet_placed_threads[k];
  }
  return radiation_packet_placed_mine;
}

/*! Add the energy of one piece of a share to the energy placed so far, in all
    and in the far cells (piece `j` of the lattice). */
void radiation_packet_placed_add_piece(
    const float piece_energy[ISRF_OPERATOR_COUNT], const int j, double *placed,
    double *placed_far) {
  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    *placed += fabs((double)piece_energy[b]);
    if (j >= RADIATION_PACKET_BINS)
      *placed_far += fabs((double)piece_energy[b]);
  }
}

/*! Book the energy of a placed share in the record of the calling thread. */
void radiation_packet_placed_add_share(
    const enum radiation_packet_placing placing, const double placed,
    const double placed_far) {
  if (placing == radiation_packet_placing_again || !(placed > 0.)) return;

  struct radiation_packet_placed *mine = radiation_packet_placed_record();
  if (placing == radiation_packet_placing_known_step) {
    mine->all += placed;
    mine->far += placed_far;
    mine->count += 1.;
  } else {
    mine->unknown_all += placed;
    mine->unknown_far += placed_far;
    mine->unknown_count += 1.;
  }
}

static const char
    *radiation_packet_diagnostic_name[radiation_packet_diagnostic_count] = {
        "placed_new",
        "placed_again",
        "overflow_inside_new",
        "overflow_inside_again",
        "overflow_after_end_new",
        "overflow_after_end_again",
        "overflow_before_end_new",
        "overflow_before_end_again",
        "past_end_taken",
        "past_end_due",
        "overflow_released",
        "scale_at_limit",
        "overflow_waiting",
        "far_waiting",
        "near_waiting",
        "emitted"};
static long long
    radiation_packet_diagnostic_n[2][radiation_packet_diagnostic_count];
static double radiation_packet_diagnostic_e[2]
                                           [radiation_packet_diagnostic_count];
static double radiation_packet_diagnostic_delay[2];

/**
 * @brief Add to a double with an atomic operation.
 *
 * @param x The sum.
 * @param v The term.
 */
static void radiation_packet_diagnostic_add_double(double *x, const double v) {
  double old;
  double sum;
  __atomic_load(x, &old, __ATOMIC_RELAXED);
  do {
    sum = old + v;
  } while (!__atomic_compare_exchange(x, &old, &sum, 0, __ATOMIC_RELAXED,
                                      __ATOMIC_RELAXED));
}

/**
 * @brief Count one event of a kind and add its energy.
 *
 * @param k The kind of event.
 * @param energy The energy of the event.
 */
void radiation_packet_diagnostic(const enum radiation_packet_diagnostic k,
                                 const double energy) {
  __sync_fetch_and_add(&radiation_packet_diagnostic_n[0][k], 1);
  radiation_packet_diagnostic_add_double(&radiation_packet_diagnostic_e[0][k],
                                         energy);
}

/**
 * @brief Count the release of light that had no arrival time, and its delay.
 *
 * @param energy Energy released.
 * @param now Time of the release.
 * @param end End of the cell.
 * @param old_width Width of the near bins of the previous step.
 */
void radiation_packet_diagnostic_released(const double energy, const double now,
                                          const double end,
                                          const integertime_t old_width) {
  radiation_packet_diagnostic(radiation_packet_diagnostic_overflow_released,
                              energy);
  radiation_packet_diagnostic_add_double(
      &radiation_packet_diagnostic_delay[0],
      energy * (now - end) / (double)old_width);
}

/**
 * @brief Sum the placed light of the last step over the threads and the ranks.
 *
 * Collective. The result is valid on rank 0 only.
 *
 * @param e The #engine.
 * @param step (out) Light placed in all, light placed in the far cells, number
 * of placements, then the same three for the receivers without a known step.
 */
static void radiation_packet_placed_collect(
    const struct engine *e, double step[RADIATION_PACKET_PLACED_SUMS]) {
  for (int k = 0; k < RADIATION_PACKET_PLACED_SUMS; k++) step[k] = 0.;

  const int n = radiation_packet_placed_registered;
  for (int k = 0; k < n; k++) {
    struct radiation_packet_placed *thread_placed =
        &radiation_packet_placed_threads[k];
    step[radiation_packet_placed_sum_all] += thread_placed->all;
    step[radiation_packet_placed_sum_far] += thread_placed->far;
    step[radiation_packet_placed_sum_placements] += thread_placed->count;
    step[radiation_packet_placed_sum_unknown_all] += thread_placed->unknown_all;
    step[radiation_packet_placed_sum_unknown_far] += thread_placed->unknown_far;
    step[radiation_packet_placed_sum_unknown_placements] +=
        thread_placed->unknown_count;
    thread_placed->all = 0.;
    thread_placed->far = 0.;
    thread_placed->count = 0.;
    thread_placed->unknown_all = 0.;
    thread_placed->unknown_far = 0.;
    thread_placed->unknown_count = 0.;
  }

#ifdef WITH_MPI
  double sum[RADIATION_PACKET_PLACED_SUMS];
  MPI_Reduce(step, sum, RADIATION_PACKET_PLACED_SUMS, MPI_DOUBLE, MPI_SUM, 0,
             MPI_COMM_WORLD);
  if (e->nodeID == 0)
    for (int k = 0; k < RADIATION_PACKET_PLACED_SUMS; k++) step[k] = sum[k];
#endif
}

/**
 * @brief Is the speed of the light of a share limited in this run?
 *
 * @param e The #engine.
 * @return 1 if the light speed is limited, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int
radiation_packet_engine_light_speed_limited(const struct engine *e) {
  return e->feedback_props != NULL &&
         e->feedback_props->ISRF_packet_constants.light_speed_limited;
}

/**
 * @brief Warn once if too much of the packet light lands in the far cells.
 *
 * Adds the new light placed in the arrival bins and cells during the last step
 * to the sums of the run, and warns once when the share of the sums that went
 * to the far cells exceeds #RADIATION_PACKET_FAR_SHARE_LIMIT after at least
 * #RADIATION_PACKET_FAR_SHARE_MIN_PLACEMENTS placements. The sums start with
 * the run or with its last restart. Collective: called by every rank from
 * engine_step(), when no task runs. Does nothing without a light speed limit,
 * on every rank alike.
 *
 * @param e The #engine.
 */
void radiation_packet_far_share_report(const struct engine *e) {
  if (!radiation_packet_engine_light_speed_limited(e)) return;

  double step[RADIATION_PACKET_PLACED_SUMS];
  radiation_packet_placed_collect(e, step);
  if (e->nodeID != 0) return;

  for (int k = 0; k < RADIATION_PACKET_PLACED_SUMS; k++) {
    radiation_packet_placed_total[k] += step[k];
    radiation_packet_placed_window[k] += step[k];
  }

  const double *total = radiation_packet_placed_total;
  if (!radiation_packet_far_share_warned &&
      total[radiation_packet_placed_sum_placements] >=
          RADIATION_PACKET_FAR_SHARE_MIN_PLACEMENTS &&
      total[radiation_packet_placed_sum_far] >
          RADIATION_PACKET_FAR_SHARE_LIMIT *
              total[radiation_packet_placed_sum_all]) {
    radiation_packet_far_share_warned = 1;
    message(
        "WARNING: after step %d, %.3g of the new ISRF packet light since the "
        "start (%.0f placements) went to the far arrival cells, above %.3g. "
        "That light leaves late and slows the light. Raise "
        "RADIATION_PACKET_BINS (now %d) or read the start-up demand of the "
        "near bins.",
        e->step,
        total[radiation_packet_placed_sum_far] /
            total[radiation_packet_placed_sum_all],
        total[radiation_packet_placed_sum_placements],
        RADIATION_PACKET_FAR_SHARE_LIMIT, RADIATION_PACKET_BINS);
  }
}

/**
 * @brief Print the far share of this run segment, at its end.
 *
 * Collective: called by every rank from engine_clean(). Does nothing without
 * a light speed limit, without placed light, or when no step ran (a dry run,
 * where MPI is already finalized; e->step is the same on every rank).
 *
 * @param e The #engine.
 */
void radiation_packet_far_share_final(const struct engine *e) {
  if (!radiation_packet_engine_light_speed_limited(e) || e->step == 0) return;

  double step[RADIATION_PACKET_PLACED_SUMS];
  radiation_packet_placed_collect(e, step);

  long long counts[radiation_packet_event_count];
  memcpy(counts, radiation_packet_event_totals, sizeof(counts));
  radiation_packet_reduce_event_counts(e, counts);

  if (e->nodeID != 0) return;

  for (int k = 0; k < RADIATION_PACKET_PLACED_SUMS; k++)
    radiation_packet_placed_total[k] += step[k];

  const double *total = radiation_packet_placed_total;

  if (total[radiation_packet_placed_sum_all] > 0.)
    message(
        "ISRF packet light in the far arrival cells over the run: %.3g of the "
        "new light (%.0f placements), limit %.3g.",
        total[radiation_packet_placed_sum_far] /
            total[radiation_packet_placed_sum_all],
        total[radiation_packet_placed_sum_placements],
        RADIATION_PACKET_FAR_SHARE_LIMIT);

  if (total[radiation_packet_placed_sum_unknown_all] > 0.)
    message(
        "ISRF packet light placed in receivers without a known step over the "
        "run: %.3g of the new light (%.0f placements), %.3g of it in the far "
        "arrival cells.",
        total[radiation_packet_placed_sum_unknown_all] /
            (total[radiation_packet_placed_sum_all] +
             total[radiation_packet_placed_sum_unknown_all]),
        total[radiation_packet_placed_sum_unknown_placements],
        total[radiation_packet_placed_sum_unknown_far] /
            total[radiation_packet_placed_sum_unknown_all]);

  message(
      "ISRF packet arrival cells over the run: far cells widened %lld times, "
      "%lld pieces of light beyond the widest far cells, %lld deliveries to a "
      "receiver that moves away faster than %g of the limit speed.",
      counts[radiation_packet_event_coarsening],
      counts[radiation_packet_event_overflow],
      counts[radiation_packet_event_clamp],
      1. - 1. / RADIATION_PACKET_RECEDING_MAX_FACTOR);
}

/*! Partial far energy total of one chunk of particles. */
struct far_energy_chunk {
  double far_energy_total[2];
  long long holders[2];
};

/*! Extra data of #radiation_packet_far_energy_total_mapper. */
struct far_energy_data {
  const struct part *parts;
  size_t nr_parts;
  struct far_energy_chunk *chunks;
};

/**
 * @brief Threadpool mapper summing the far cell energy of the gas, over the
 * chunks of the partial sums.
 *
 * Each chunk sums only its own particles, so it has one writer and the caller
 * can add the chunks in a fixed order.
 *
 * @param map_data The first #far_energy_chunk of the range.
 * @param num_elements The number of chunks in the range.
 * @param extra_data The #far_energy_data.
 */
static void radiation_packet_far_energy_total_mapper(void *map_data,
                                                     int num_elements,
                                                     void *extra_data) {
  struct far_energy_data *data = (struct far_energy_data *)extra_data;
  struct far_energy_chunk *first = (struct far_energy_chunk *)map_data;

  const size_t first_chunk = first - data->chunks;

  for (int j = 0; j < num_elements; j++) {
    struct far_energy_chunk *out = &first[j];
    const size_t begin = (first_chunk + j) * RADIATION_PACKET_FAR_ENERGY_CHUNK;
    size_t end = begin + RADIATION_PACKET_FAR_ENERGY_CHUNK;
    if (end > data->nr_parts) end = data->nr_parts;

    for (size_t i = begin; i < end; i++) {
      const struct part *p = &data->parts[i];
      if (p->time_bin == time_bin_inhibited ||
          p->time_bin == time_bin_not_created)
        continue;

      const struct feedback_isrf_packet_data *packet =
          &p->feedback_data.isrf_packet;
      double held = 0.;
      for (int k = 0; k < RADIATION_PACKET_SLOTS; k++)
        for (int b = 0; b < ISRF_OPERATOR_COUNT; b++)
          for (int c = 0; c < RADIATION_PACKET_FAR_CELLS; c++)
            held += (double)packet->slot[k].band[b].far_energy[c];

      if (held == 0.) continue;
      out->far_energy_total[0] += held;
      out->holders[0]++;

      if (packet->step_ti == 0) {
        out->far_energy_total[1] += held;
        out->holders[1]++;
      }
    }
  }
}

/**
 * @brief Sum the far cell energy over the gas, with the threadpool.
 *
 * The particles are grouped in fixed blocks and the block sums are added in
 * block order, so the result is the same for any number of threads.
 *
 * @param tp The #threadpool.
 * @param parts The #part array.
 * @param nr_parts The number of #part.
 * @param far_energy_total (out) The energy in all holders and in those without
 * a known step.
 * @param holders (out) The number of those holders.
 */
void radiation_packet_far_energy_total(struct threadpool *tp,
                                       const struct part *parts,
                                       size_t nr_parts,
                                       double far_energy_total[2],
                                       long long holders[2]) {

  far_energy_total[0] = 0.;
  far_energy_total[1] = 0.;
  holders[0] = 0;
  holders[1] = 0;
  if (nr_parts == 0) return;

  const size_t n_chunks = (nr_parts + RADIATION_PACKET_FAR_ENERGY_CHUNK - 1) /
                          RADIATION_PACKET_FAR_ENERGY_CHUNK;
  struct far_energy_chunk *chunks =
      (struct far_energy_chunk *)calloc(n_chunks, sizeof(*chunks));
  if (chunks == NULL)
    error("Failed to allocate the partial sums of the far energy total.");

  struct far_energy_data data = {parts, nr_parts, chunks};

  threadpool_map(tp, radiation_packet_far_energy_total_mapper, chunks, n_chunks,
                 sizeof(struct far_energy_chunk), threadpool_auto_chunk_size,
                 &data);

  for (size_t c = 0; c < n_chunks; c++) {
    for (int k = 0; k < 2; k++) {
      far_energy_total[k] += chunks[c].far_energy_total[k];
      holders[k] += chunks[c].holders[k];
    }
  }

  free(chunks);
}

/**
 * @brief Print the far light of the packet transport at the statistics
 * cadence: the far share of the new light in the window since the last call
 * and over this run segment, the share placed in receivers without a known
 * step, the total energy of light that waits in the far cells now, and the
 * counters of the far cells.
 *
 * The total is the sum of the far cell energy over the local gas: it holds the
 * light parked in receivers that have not merged since it arrived, which
 * neither the placement counters nor #radiation_packet_far_share_report see.
 * The placed light is that of the steps before the current one. Collective:
 * called by every rank from engine_print_stats(). Prints once per step, even if
 * the statistics are written several times in it. Does nothing without a light
 * speed limit, on every rank alike.
 *
 * @param e The #engine.
 */
void radiation_packet_far_diagnostics(const struct engine *e) {
  if (!radiation_packet_engine_light_speed_limited(e)) return;

  static int last_step = -1;
  if (e->step == last_step) return;
  last_step = e->step;

  const struct space *s = e->s;
  double far_energy_total[2] = {0., 0.};
  long long holders[2] = {0, 0};

  radiation_packet_far_energy_total(&s->e->threadpool, s->parts, s->nr_parts,
                                    far_energy_total, holders);

  long long counts[radiation_packet_event_count];
  memcpy(counts, radiation_packet_event_totals, sizeof(counts));

#ifdef WITH_MPI
  double far_energy_total_sum[2];
  long long holders_sum[2];
  MPI_Reduce(far_energy_total, far_energy_total_sum, 2, MPI_DOUBLE, MPI_SUM, 0,
             MPI_COMM_WORLD);
  MPI_Reduce(holders, holders_sum, 2, MPI_LONG_LONG, MPI_SUM, 0,
             MPI_COMM_WORLD);
  if (e->nodeID == 0) {
    for (int k = 0; k < 2; k++) {
      far_energy_total[k] = far_energy_total_sum[k];
      holders[k] = holders_sum[k];
    }
  }
#endif
  radiation_packet_reduce_event_counts(e, counts);

  if (e->nodeID != 0) return;

  const double *w = radiation_packet_placed_window;
  const double *total = radiation_packet_placed_total;
  const double window_all = w[radiation_packet_placed_sum_all] +
                            w[radiation_packet_placed_sum_unknown_all];
  const double run_all = total[radiation_packet_placed_sum_all] +
                         total[radiation_packet_placed_sum_unknown_all];

  message(
      "ISRF packet far light, step %d: in the far arrival cells %.3g of the "
      "new "
      "light since the last statistics (%.0f placements) and %.3g over the run "
      "(%.0f placements), of which placed in receivers without a known step "
      "%.3g and %.3g of the new light (%.0f and %.0f placements). Waiting now "
      "in the far cells: %.3g energy units in %lld particles (%.3g of the new "
      "light of the run), %.3g in %lld particles without a known step. Far "
      "cells widened %lld times, %lld pieces beyond the widest far cells, "
      "%lld clamped deliveries over the run.",
      e->step,
      window_all > 0. ? (w[radiation_packet_placed_sum_far] +
                         w[radiation_packet_placed_sum_unknown_far]) /
                            window_all
                      : 0.,
      w[radiation_packet_placed_sum_placements] +
          w[radiation_packet_placed_sum_unknown_placements],
      run_all > 0. ? (total[radiation_packet_placed_sum_far] +
                      total[radiation_packet_placed_sum_unknown_far]) /
                         run_all
                   : 0.,
      total[radiation_packet_placed_sum_placements] +
          total[radiation_packet_placed_sum_unknown_placements],
      window_all > 0. ? w[radiation_packet_placed_sum_unknown_all] / window_all
                      : 0.,
      run_all > 0. ? total[radiation_packet_placed_sum_unknown_all] / run_all
                   : 0.,
      w[radiation_packet_placed_sum_unknown_placements],
      total[radiation_packet_placed_sum_unknown_placements],
      far_energy_total[0], holders[0],
      run_all > 0. ? far_energy_total[0] / run_all : 0., far_energy_total[1],
      holders[1], counts[radiation_packet_event_coarsening],
      counts[radiation_packet_event_overflow],
      counts[radiation_packet_event_clamp]);

  for (int k = 0; k < RADIATION_PACKET_PLACED_SUMS; k++)
    radiation_packet_placed_window[k] = 0.;
}

/**
 * @brief Counters of the arrival bins on this rank since the start of this run
 * segment, for tests.
 *
 * @param widened (return) Times the far cells of a particle became wider.
 * @param beyond (return) Pieces of light beyond the widest far cells.
 * @param clamped (return) Deliveries where the clamp of the delay of a
 * receding receiver acted (#radiation_packet_arrival_delay_receding).
 */
void radiation_packet_bin_counters(long long *widened, long long *beyond,
                                   long long *clamped) {
  *widened = radiation_packet_event_totals[radiation_packet_event_coarsening];
  *beyond = radiation_packet_event_totals[radiation_packet_event_overflow];
  *clamped = radiation_packet_event_totals[radiation_packet_event_clamp];
}

/*! Packet budget of the gas that left a non-periodic box on this rank, since
    the start: the light in flight at the exit, which escapes, and the
    absorbed, escaped and redshifted budgets of the gas. Written under
    `e->s->lock`. */
static struct feedback_isrf_packet_removed_data radiation_packet_left_box;

/*! #radiation_packet_left_box summed over the ranks at the last
    #radiation_packet_reduce_left_box, and the factor from internal to
    snapshot energy units. */
static struct feedback_isrf_packet_removed_data radiation_packet_left_box_sum;
static double radiation_packet_left_box_to_snapshot = 1.0;

/*! Box budget of the stars and sinks that left a non-periodic box and of the
    gas swallowed by black holes on this rank, since the start. Written under
    `e->s->lock`. */
static struct feedback_isrf_packet_box_data radiation_packet_box;

/*! #radiation_packet_box summed over the ranks at the last
    #radiation_packet_reduce_left_box. */
static struct feedback_isrf_packet_box_data radiation_packet_box_sum;

#define RADIATION_PACKET_LEFT_BOX_DOUBLES \
  (sizeof(struct feedback_isrf_packet_removed_data) / sizeof(double))
#define RADIATION_PACKET_BOX_DOUBLES \
  (sizeof(struct feedback_isrf_packet_box_data) / sizeof(double))

_Static_assert(sizeof(struct feedback_isrf_packet_removed_data) ==
                   RADIATION_PACKET_LEFT_BOX_DOUBLES * sizeof(double),
               "The left-box budget is reduced as an array of doubles.");
_Static_assert(sizeof(struct feedback_isrf_packet_box_data) ==
                   RADIATION_PACKET_BOX_DOUBLES * sizeof(double),
               "The box budget is reduced as an array of doubles.");

/**
 * @brief Book the packet of a gas particle that leaves the gas, converted
 * into or swallowed by another particle or removed at the edge of a
 * non-periodic box, into that particle's budget or the box budget.
 *
 * The light in flight (held, arrived and reservoir, in every slot) is booked as
 * removed. The absorbed, escaped and redshifted budgets of the gas are carried
 * over.
 *
 * @param p The gas particle.
 * @param l The budget of the star, the sink or the box.
 */
static void radiation_packet_book_removed_gas(
    const struct part *p, struct feedback_isrf_packet_removed_data *l) {
  const struct feedback_isrf_packet_data *packet =
      &p->feedback_data.isrf_packet;
  const int light_speed_limited = radiation_packet_limit_speed > 0.0;

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    const struct feedback_isrf_packet_band_data *d = &packet->band[b];

    for (int k = 0; k < RADIATION_PACKET_SLOTS; k++) {
      const struct feedback_isrf_packet_slot_band_data *slot_band =
          &packet->slot[k].band[b];

      double waiting_energy = 0.;
      double waiting_photons = 0.;
      for (int i = 0; i < RADIATION_PACKET_BINS; i++) {
        waiting_energy += (double)slot_band->bin_energy[i];
        waiting_photons += (double)slot_band->bin_photons[i];
      }

      if (light_speed_limited) {
        for (int i = 0; i < RADIATION_PACKET_FAR_CELLS; i++) {
          waiting_energy += (double)slot_band->far_energy[i];
          waiting_photons += (double)slot_band->far_photons[i];
        }
      } else {
        waiting_energy += (double)slot_band->reservoir_energy;
        waiting_photons += (double)slot_band->reservoir_photons;
      }

      l->removed_energy[b] += (double)slot_band->energy + waiting_energy;
      l->removed_photons[b] += (double)slot_band->photons + waiting_photons;
    }

    l->inherited_energy[b] +=
        d->absorbed_energy + d->escaped_energy + d->redshifted_energy;
    l->inherited_photons[b] +=
        d->absorbed_photons + d->escaped_photons + d->redshifted_photons;
  }
}

/**
 * @brief Gas converted into a star: book its packet to the star, after the
 * star's #radiation_packet_first_init_star.
 *
 * @param p The gas particle.
 * @param sp The new star.
 */
void radiation_packet_book_removed_gas_to_star(const struct part *p,
                                               struct spart *sp) {
  radiation_packet_book_removed_gas(
      p, &sp->feedback_data.radiation.packet.removed);
}

/**
 * @brief Gas converted into or swallowed by a sink: book its packet to the
 * sink.
 *
 * @param p The gas particle.
 * @param sink The sink.
 */
void radiation_packet_book_removed_gas_to_sink(const struct part *p,
                                               struct sink *sink) {
  radiation_packet_book_removed_gas(p, &sink->feedback_data.isrf_packet);
}

/**
 * @brief A gas particle leaves a non-periodic box: book its packet to the
 * budget of the gas that left the box. Called with `e->s->lock` held.
 *
 * @param p The gas particle.
 */
void radiation_packet_book_gas_left_box(const struct part *p) {
  radiation_packet_book_removed_gas(p, &radiation_packet_left_box);
}

/**
 * @brief A star leaves a non-periodic box: add its emitted, escaped and
 * inherited budgets to the box budget. Called with `e->s->lock` held.
 *
 * @param sp The star particle.
 */
void radiation_packet_book_star_left_box(const struct spart *sp) {
  struct feedback_isrf_packet_star_budget_data *l =
      &radiation_packet_box.stars_left_box;
  const struct feedback_isrf_packet_removed_data *removed =
      &sp->feedback_data.radiation.packet.removed;

  for (int b = 0; b < ISRF_OPERATOR_COUNT; b++) {
    l->emitted_energy[b] +=
        sp->feedback_data.radiation.packet.emitted_energy[b];
    l->emitted_photons[b] +=
        sp->feedback_data.radiation.packet.emitted_photons[b];
    l->escaped_energy[b] +=
        sp->feedback_data.radiation.packet.escaped_energy[b];
    l->escaped_photons[b] +=
        sp->feedback_data.radiation.packet.escaped_photons[b];
  }

  radiation_packet_add_removed(&l->removed, removed);
}

/**
 * @brief A sink leaves a non-periodic box: add its budget to the box budget.
 * Called with `e->s->lock` held.
 *
 * @param sink The sink particle.
 */
void radiation_packet_book_sink_left_box(const struct sink *sink) {
  radiation_packet_add_removed(&radiation_packet_box.sinks_left_box,
                               &sink->feedback_data.isrf_packet);
}

/**
 * @brief A black hole swallows a gas particle: book the gas's packet to the
 * box budget, on the rank of the gas. Called with `e->s->lock` held.
 *
 * @param p The gas particle.
 */
void radiation_packet_book_gas_swallowed_by_black_hole(const struct part *p) {
  radiation_packet_book_removed_gas(
      p, &radiation_packet_box.gas_swallowed_by_black_holes);
}

/**
 * @brief Sum the budget of the gas that left the box and the box budget over
 * the ranks. Collective.
 *
 * @param e The #engine.
 */
void radiation_packet_reduce_left_box(const struct engine *e) {
#ifdef WITH_MPI
  double send[RADIATION_PACKET_LEFT_BOX_DOUBLES + RADIATION_PACKET_BOX_DOUBLES];
  double recv[RADIATION_PACKET_LEFT_BOX_DOUBLES + RADIATION_PACKET_BOX_DOUBLES];
  memcpy(send, &radiation_packet_left_box, sizeof(radiation_packet_left_box));
  memcpy(send + RADIATION_PACKET_LEFT_BOX_DOUBLES, &radiation_packet_box,
         sizeof(radiation_packet_box));

  MPI_Allreduce(
      send, recv,
      RADIATION_PACKET_LEFT_BOX_DOUBLES + RADIATION_PACKET_BOX_DOUBLES,
      MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

  memcpy(&radiation_packet_left_box_sum, recv,
         sizeof(radiation_packet_left_box_sum));
  memcpy(&radiation_packet_box_sum, recv + RADIATION_PACKET_LEFT_BOX_DOUBLES,
         sizeof(radiation_packet_box_sum));
#else
  radiation_packet_left_box_sum = radiation_packet_left_box;
  radiation_packet_box_sum = radiation_packet_box;
#endif

  radiation_packet_left_box_to_snapshot = units_conversion_factor(
      e->internal_units, e->snapshot_units, UNIT_CONV_ENERGY);
}

/**
 * @brief Budget of the gas that left the box, summed over the ranks at the
 * last #radiation_packet_reduce_left_box, in internal units.
 *
 * @param l (return) The budget.
 * @param to_snapshot_units (return) Factor from internal to snapshot energy
 * units.
 */
void radiation_packet_left_box_total(
    struct feedback_isrf_packet_removed_data *l, double *to_snapshot_units) {
  *l = radiation_packet_left_box_sum;
  *to_snapshot_units = radiation_packet_left_box_to_snapshot;
}

/**
 * @brief Box budget of the stars and sinks that left the box and of the gas
 * swallowed by black holes, summed over the ranks at the last
 * #radiation_packet_reduce_left_box, in internal units. The factor to snapshot
 * units is the one of #radiation_packet_left_box_total.
 *
 * @param l (return) The budget.
 */
void radiation_packet_box_total(struct feedback_isrf_packet_box_data *l) {
  *l = radiation_packet_box_sum;
}

/**
 * @brief Write this rank's budget of the gas that left the box and its box
 * budget to a restart file.
 *
 * @param stream The restart file.
 */
void radiation_packet_left_box_dump(FILE *stream) {
  restart_write_blocks(&radiation_packet_left_box,
                       sizeof(radiation_packet_left_box), 1, stream,
                       "isrf_left_box", "ISRF budget of the gas that left");
  restart_write_blocks(&radiation_packet_box, sizeof(radiation_packet_box), 1,
                       stream, "isrf_box", "ISRF box budget");
}

/**
 * @brief Read this rank's budget of the gas that left the box and its box
 * budget from a restart file.
 *
 * @param stream The restart file.
 */
void radiation_packet_left_box_restore(FILE *stream) {
  restart_read_blocks(&radiation_packet_left_box,
                      sizeof(radiation_packet_left_box), 1, stream, NULL,
                      "ISRF budget of the gas that left");
  restart_read_blocks(&radiation_packet_box, sizeof(radiation_packet_box), 1,
                      stream, NULL, "ISRF box budget");
}

/**
 * @brief Print the budget of the gas that left the box and the box budget,
 * when they changed. Collective.
 *
 * @param e The #engine.
 */
static void radiation_packet_print_left_box_budgets(const struct engine *e) {
  static struct feedback_isrf_packet_removed_data printed;
  radiation_packet_reduce_left_box(e);

  const struct feedback_isrf_packet_removed_data *l =
      &radiation_packet_left_box_sum;
  if (e->nodeID == 0 && memcmp(l, &printed, sizeof(printed)) != 0)
    message(
        "ISRF packet light of the gas that left the box, step %d: in flight at "
        "the exit (escaped) %.9e %.9e, inherited budgets %.9e %.9e (energy, PE "
        "then LW, internal units).",
        e->step, l->removed_energy[0], l->removed_energy[1],
        l->inherited_energy[0], l->inherited_energy[1]);

  printed = *l;

  static struct feedback_isrf_packet_box_data printed_box;
  const struct feedback_isrf_packet_box_data *x = &radiation_packet_box_sum;
  if (e->nodeID == 0 && memcmp(x, &printed_box, sizeof(printed_box)) != 0)
    message(
        "ISRF packet light of the box budget, step %d: stars that left emitted "
        "%.9e %.9e; sinks that left %.9e %.9e; gas swallowed by black holes "
        "%.9e %.9e (energy, PE then LW, internal units; sinks and black holes: "
        "in flight plus inherited).",
        e->step, x->stars_left_box.emitted_energy[0],
        x->stars_left_box.emitted_energy[1],
        x->sinks_left_box.removed_energy[0] +
            x->sinks_left_box.inherited_energy[0],
        x->sinks_left_box.removed_energy[1] +
            x->sinks_left_box.inherited_energy[1],
        x->gas_swallowed_by_black_holes.removed_energy[0] +
            x->gas_swallowed_by_black_holes.inherited_energy[0],
        x->gas_swallowed_by_black_holes.removed_energy[1] +
            x->gas_swallowed_by_black_holes.inherited_energy[1]);

  printed_box = *x;
}

/**
 * @brief Print the event counts of the last step, summed over the ranks, when
 * one is not zero. Collective.
 *
 * @param e The #engine.
 */
static void radiation_packet_print_event_counts(const struct engine *e) {
  static long long counted[radiation_packet_event_count];
  long long counts[radiation_packet_event_count];
  for (int k = 0; k < radiation_packet_event_count; k++) {
    counts[k] = radiation_packet_event_totals[k] - counted[k];
    counted[k] = radiation_packet_event_totals[k];
  }

  radiation_packet_reduce_event_counts(e, counts);

  if (e->nodeID == 0 && (counts[radiation_packet_event_coarsening] > 0 ||
                         counts[radiation_packet_event_overflow] > 0 ||
                         counts[radiation_packet_event_clamp] > 0))
    message(
        "ISRF packet arrival, step %d: far cells widened %lld times, %lld "
        "pieces of light beyond the widest far cells, %lld deliveries to a "
        "receiver that moves away faster than %g of the limit speed (the "
        "light is delivered early).",
        e->step, counts[radiation_packet_event_coarsening],
        counts[radiation_packet_event_overflow],
        counts[radiation_packet_event_clamp],
        1. - 1. / RADIATION_PACKET_RECEDING_MAX_FACTOR);
}

/**
 * @brief Print, per rank, the counters of the arrival containers of the step
 * before the current one and since the start, and reset the step counters.
 *
 * @param e The #engine.
 */
static void radiation_packet_print_diagnostic_table(const struct engine *e) {
  /* Per rank, the step before e->step. */
  for (int k = 0; k < radiation_packet_diagnostic_count; k++) {
    radiation_packet_diagnostic_n[1][k] += radiation_packet_diagnostic_n[0][k];
    radiation_packet_diagnostic_e[1][k] += radiation_packet_diagnostic_e[0][k];
  }

  radiation_packet_diagnostic_delay[1] += radiation_packet_diagnostic_delay[0];

  for (int period = 0; period < 2; period++) {
    char line[2048];
    int len = snprintf(
        line, sizeof(line), "diagnostic %s rank %d step %d time %.9e",
        period == 0 ? "step" : "total", e->nodeID, e->step - 1, e->time);

    for (int k = 0;
         k < radiation_packet_diagnostic_count && len < (int)sizeof(line); k++)
      len += snprintf(line + len, sizeof(line) - len, " %s %lld %.6e",
                      radiation_packet_diagnostic_name[k],
                      radiation_packet_diagnostic_n[period][k],
                      radiation_packet_diagnostic_e[period][k]);

    if (len < (int)sizeof(line))
      snprintf(line + len, sizeof(line) - len, " overflow_delay_e_steps %.6e",
               radiation_packet_diagnostic_delay[period]);
    message("%s", line);
  }

  for (int k = 0; k < radiation_packet_diagnostic_count; k++) {
    radiation_packet_diagnostic_n[0][k] = 0;
    radiation_packet_diagnostic_e[0][k] = 0.;
  }

  radiation_packet_diagnostic_delay[0] = 0.;
}

/**
 * @brief Print, once per step, how many times the far arrival cells had to
 * widen, how many pieces of light were beyond the widest far cells and how
 * many deliveries went to a receiver that moved away faster than the clamp of
 * the delay allows since the last step, summed over the ranks. Prints nothing
 * if all are zero. Also prints the budget of the gas that
 * left the box and the box budget when they changed. Collective: called by
 * every rank from engine_step().
 *
 * @param e The #engine.
 */
void radiation_packet_step_diagnostics(const struct engine *e) {
  radiation_packet_print_left_box_budgets(e);

  if (!radiation_packet_engine_light_speed_limited(e)) return;

  radiation_packet_print_event_counts(e);
  radiation_packet_print_diagnostic_table(e);
}
#endif /* SWIFT_DEBUG_CHECKS_ISRF */
