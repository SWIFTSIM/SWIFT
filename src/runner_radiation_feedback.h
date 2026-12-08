/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Darwin Roduit (darwin.roduit@epfl.ch)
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
#ifndef SWIFT_RUNNER_RADIATION_FEEDBACK_H
#define SWIFT_RUNNER_RADIATION_FEEDBACK_H

/* Config parameters. */
#include <config.h>
#include <math.h>

#if defined(HAVE_CHEALPIX)
#include <chealpix.h>
#endif

/* Local headers. */
#include "cell_stars.h"
#include "error.h"
#include "feedback.h"
#include "hydro.h"
#include "minmax.h"
#include "random.h"
#include "stars.h"

/* Avoid cyclic inclusions. */
struct runner;
struct cell;
struct engine;

/* radiation_search_radius_factor lives in cell_stars.h: cell.h's rebuild
 * and split predicates need the same value and cannot depend on this
 * feedback-scheme header. */

/**
 * @brief Does this engine policy need the radiation subgrid task layer
 * (the per-region hii_ionization_feedback task and its super pointer)?
 *
 * True only when GEAR ionization feedback is compiled in, both the stars
 * and feedback policies are active, and the feedback module asks for it
 * (#feedback_props_radiation_tasks_needed).
 *
 * @param with_stars Is engine_policy_stars set?
 * @param with_feedback Is engine_policy_feedback set?
 * @param fp The #feedback_props.
 */
#ifdef IONIZATION_FEEDBACK_LOOP
__attribute__((always_inline)) INLINE static int
feedback_radiation_subgrid_needed(int with_stars, int with_feedback,
                                  const struct feedback_props *fp) {
  return with_stars && with_feedback &&
         feedback_props_radiation_tasks_needed(fp);
}
#else
__attribute__((always_inline)) INLINE static int
feedback_radiation_subgrid_needed(int with_stars, int with_feedback,
                                  const struct feedback_props *fp) {
  return 0;
}
#endif

/**
 * @brief Does this engine policy need the radiation gather task layer
 * (radiation_in/radiation_out self and pair tasks)?
 *
 * True only when GEAR ionization feedback is compiled in and both the
 * hydro and stars policies are active and the feedback module asks for it
 * (#feedback_props_radiation_tasks_needed). The feedback policy is not tested
 * here: the start-up check #feedback_radiation_needs_feedback_option refuses
 * a run with hydro and stars but no feedback, so it is always set.
 *
 * @param with_hydro Is engine_policy_hydro set?
 * @param with_stars Is engine_policy_stars set?
 * @param fp The #feedback_props.
 */
#ifdef IONIZATION_FEEDBACK_LOOP
__attribute__((always_inline)) INLINE static int
feedback_radiation_gather_tasks_needed(int with_hydro, int with_stars,
                                       const struct feedback_props *fp) {
  return with_hydro && with_stars && feedback_props_radiation_tasks_needed(fp);
}
#else
__attribute__((always_inline)) INLINE static int
feedback_radiation_gather_tasks_needed(int with_hydro, int with_stars,
                                       const struct feedback_props *fp) {
  return 0;
}
#endif

/**
 * @brief Do these run-time options create the radiation gather tasks without
 * the ionization task and super pointer they act on?
 *
 * The gather tasks dereference the super pointer when they are activated, so
 * a run with gas and stars but no feedback cannot start. Always false when
 * GEAR ionization feedback is compiled out. The feedback properties are not
 * read yet when this runs, so the request of the feedback module is not used.
 *
 * @param with_hydro Is the run using hydrodynamics?
 * @param with_stars Is the run using stars?
 * @param with_feedback Is the run using stellar feedback?
 */
__attribute__((always_inline)) INLINE static int
feedback_radiation_needs_feedback_option(int with_hydro, int with_stars,
                                         int with_feedback) {
#ifdef IONIZATION_FEEDBACK_LOOP
  return with_hydro && with_stars && !with_feedback;
#else
  return 0;
#endif
}

/**
 * @brief Limit that ends the radius growth of an HII pass.
 */
enum hii_search_stop {

  /*! No limit binds: the radius grows again. */
  hii_search_grow = 0,

  /*! Stars:HII_max_radius_expansion_tries is used up. */
  hii_search_stop_tries = 1,

  /*! The radius is at Stars:HII_max_search_radius. */
  hii_search_stop_ceiling = 2,

  /*! The radius is at the edge of the gas the tree covers, and neither the
      try count nor the ceiling binds. */
  hii_search_stop_covered_radius = 3,

  /*! A star that holds gas has had its one empty probe inside the covered
      radius. */
  hii_search_stop_one_probe = 4,
};

/**
 * @brief Decide whether an HII pass whose search found no more candidates
 * grows its radius, and if not, which limit stops it.
 *
 * A star already holding an equilibrium region gets one empty probe past it
 * and no more: a pixel left with a sliver of budget never ends the pass, so
 * it would otherwise spend every expansion on ever larger empty volumes. A
 * probe that meets gas other stars hold is not empty: the front of the star
 * lies past their regions. A star holding nothing keeps its full configured
 * reach, the case the expansion exists for (a fresh star, or one in a cavity
 * whose nearest gas is several expansions away). The covered radius is tested
 * before the one probe: a walk at the covered radius cannot grow whatever gas
 * lies beyond, so the cell layout, not the empty probe, stops it.
 *
 * @param radius The radius just searched.
 * @param max_search_radius Stars:HII_max_search_radius.
 * @param covered_radius The radius inside which the pass visits every cell
 * that held gas at the last rebuild (cell_radiation_covered_radius()).
 * @param num_expansions Expansions done so far in this pass.
 * @param max_expansions Stars:HII_max_radius_expansion_tries.
 * @param count_met Gas the search at @p radius met that the star does not
 * hold (runner_hii_probe_count_met()).
 * @param count_held Gas the star already held at the start of the pass.
 * @param num_empty_expansions Consecutive empty probes of a star holding gas.
 */
__attribute__((always_inline)) INLINE static enum hii_search_stop
runner_hii_search_stop(const float radius, const float max_search_radius,
                       const float covered_radius, const int num_expansions,
                       const int max_expansions, const int count_met,
                       const int count_held, const int num_empty_expansions) {

  if (num_expansions >= max_expansions) return hii_search_stop_tries;
  if (radius >= max_search_radius) return hii_search_stop_ceiling;
  if (radius >= covered_radius) return hii_search_stop_covered_radius;
  const int probe_used =
      count_met == 0 && count_held > 0 && num_empty_expansions >= 1;
  if (probe_used) return hii_search_stop_one_probe;
  return hii_search_grow;
}

/**
 * @brief Consecutive empty probes of a star after one more search.
 *
 * @param count_met Gas the search met that the star does not hold
 * (runner_hii_probe_count_met()).
 * @param count_held Gas the star already held at the start of the pass.
 * @param num_empty_expansions Consecutive empty probes before this search.
 */
__attribute__((always_inline)) INLINE static int runner_hii_next_empty_probes(
    const int count_met, const int count_held, const int num_empty_expansions) {
  return (count_met == 0 && count_held > 0) ? num_empty_expansions + 1 : 0;
}

/**
 * @brief Radius out to which an HII pass gathers the gas its star holds.
 *
 * The covered radius, not the start radius: held gas that flowed beyond the
 * start radius is still charged and still sets the extent. The ceiling also
 * bounds the region; held gas beyond it lapses.
 *
 * @param covered_radius The radius inside which the pass visits every cell
 * that held gas at the last rebuild (cell_radiation_covered_radius()).
 * @param max_search_radius Stars:HII_max_search_radius.
 */
__attribute__((always_inline)) INLINE static float
runner_hii_held_search_radius(const float covered_radius,
                              const float max_search_radius) {
  return min(covered_radius, max_search_radius);
}

/**
 * @brief Radius at which the claim walk of an HII pass starts, before the
 * cut to the covered radius.
 *
 * The walk starts beyond all the gas the star holds. Held gas is tagged and
 * so is no candidate: a walk that starts inside the region finds nothing new
 * there, and a star holding gas then stops after its one empty probe.
 *
 * @param interaction_limit The start radius of the working-level cell.
 * @param held_radius Distance to the star of the farthest gas it holds, 0 if
 * it holds none.
 * @param max_search_radius Stars:HII_max_search_radius.
 */
__attribute__((always_inline)) INLINE static float
runner_hii_claim_start_radius(const float interaction_limit,
                              const float held_radius,
                              const float max_search_radius) {
  const float beyond_held = radiation_search_radius_factor * held_radius;
  const float start = max(interaction_limit, beyond_held);
  return min(start, max_search_radius);
}

/**
 * @brief Is a one-probe stop a stall: does the walk leave a candidate it
 * could have reached?
 *
 * The reach of any walk is the covered radius cut at the ceiling
 * (runner_hii_held_search_radius()). The covered radius alone can exceed the
 * ceiling, and has no bound at all in a box with walls on every side.
 *
 * @param stop_radius The radius the walk stopped at.
 * @param nearest_candidate Distance of the nearest candidate the walk did not
 * claim.
 * @param covered_radius The covered radius of the pass.
 * @param max_search_radius Stars:HII_max_search_radius.
 */
__attribute__((always_inline)) INLINE static int runner_hii_is_stall(
    const float stop_radius, const float nearest_candidate,
    const float covered_radius, const float max_search_radius) {
  const float reach =
      runner_hii_held_search_radius(covered_radius, max_search_radius);
  return stop_radius < reach && nearest_candidate < reach;
}

/**
 * @brief Search radius a pass stopped at the covered radius asks for:
 * the next radius it would have tried.
 *
 * @param radius The radius just searched.
 * @param expansion_factor Stars:HII_radius_expansion_factor.
 * @param max_search_radius Stars:HII_max_search_radius.
 */
__attribute__((always_inline)) INLINE static float runner_hii_requested_radius(
    const float radius, const float expansion_factor,
    const float max_search_radius) {
  const float next = radius * expansion_factor;
  return next < max_search_radius ? next : max_search_radius;
}

/* Capacity of the HII neighbour buffer, a stack array in
 * runner_hii_claim_and_retry(). A star with more candidates at one radius
 * claims them over several retries (Stars:HII_max_retry_full_buffer). */
#define max_ngbs 1024

/**
 * @brief Temporary structure to store gas particles found within the HII
 * interaction radius of a star.
 *
 * This is used to gather and sort potential ionization candidates before
 * performing the feedback.
 */
struct hii_neighbor {

  /*! Squared distance between the star and the gas particle. */
  float r2;

  /*! Pointer to the gas particle data. */
  struct part *p;

  /*! Pointer to the gas particle extra data. */
  struct xpart *xp;

  /*! Angular pixel this particle was assigned to (always 0 while angular
      splitting is disabled). */
  int pixel;

#ifdef SWIFT_DEBUG_CHECKS
  /*! Pointer to the cell this particle belongs to */
  struct cell *c;
#endif
};

/**
 * @brief Which gas particles a neighbour traversal is looking for.
 *
 * The two phases of a rebuild pass share one spatial search but want
 * disjoint particle sets, so the traversal is parameterised rather than
 * duplicated.
 */
enum hii_gather_mode {

  /*! Not-yet-ionized gas, buffered and sorted by distance so the nearest
      candidates get first claim on the star's photons. */
  hii_gather_new_candidates,

  /*! Gas this star already ionized, processed as it is found: an unbounded
      set that must be visited in full, so it cannot go through the
      fixed-capacity buffer. */
  hii_gather_already_ionized,
};

/**
 * @brief Everything feedback_iact_HII_maintain_ionized_part() needs, carried
 * down the traversal to the point where already-ionized gas is found.
 *
 * Only populated for #hii_gather_already_ionized; NULL otherwise.
 */
struct hii_maintenance_context {
  const struct phys_const *phys_const;
  const struct hydro_props *hydro_props;
  const struct unit_system *us;
  const struct cosmology *cosmo;
  const struct cooling_function_data *cooling;

  /*! Current simulation time. */
  double time;

  /*! Time elapsed since this star's previous HII rebuild pass. */
  double dt_back;

  /*! (return) Largest squared distance at which this star still holds gas,
      the region's extent this pass. It does not depend on what the budget
      can pay for, nor on traversal order. */
  float r2_max_maintained;

  /*! (return) Photons charged to balance recombination this pass. The caller
      fills it in after the traversal, once the buffered gas is charged in
      (r2, id) order. */
  double photons_charged;

  /*! Runner performing this pass. Held gas goes to
      r->hii_maintenance_buffer, to be sorted by (r2, id) before it is
      charged. */
  struct runner *r;

  /*! Number of candidates appended to r->hii_maintenance_buffer so far this
      pass. */
  int buffer_count;
};

/**
 * @brief State of one neighbour traversal of a star, shared by every function
 * of the traversal.
 *
 * Both phases of a rebuild pass (gas the star already holds, new candidates)
 * walk the same cells and differ only in @a mode.
 */
struct hii_gather_state {

  /*! Runner performing the traversal. */
  struct runner *r;

  /*! The star performing the feedback. */
  struct spart *si;

  /*! Distance out to which gas is considered. */
  float search_radius;

  /*! Array receiving the candidates (unused for already-ionized gas). */
  struct hii_neighbor *buffer;

  /*! Capacity of @a buffer. */
  int max_size;

  /*! (return) Number of particles gathered or processed. */
  int count_found;

  /*! Which set of gas particles the traversal is after. */
  enum hii_gather_mode mode;

  /*! Maintenance context, non-NULL only for #hii_gather_already_ionized. */
  struct hii_maintenance_context *ctx;

  /*! Rotation of the cone frame (row-major 3x3), or NULL for the box axes. */
  const double *frame;

  /*! Squared distance beyond which gas other stars hold counts in
      @a count_held_by_others. */
  float r2_others_min;

  /*! (return) Gas held by other stars between @a r2_others_min and the search
      radius, in a pixel with photons left. Counted for new candidates only. */
  int count_held_by_others;
};

/**
 * @brief Gas a search of the claim walk met that its star does not hold:
 * the candidates, and the gas other stars hold that the search reached first.
 *
 * @param gather The #hii_gather_state after the traversal.
 */
__attribute__((always_inline)) INLINE static int runner_hii_probe_count_met(
    const struct hii_gather_state *gather) {
  return gather->count_found + gather->count_held_by_others;
}

int runner_hii_check_cell_can_be_reached(const struct cell *ci,
                                         const struct cell *cj, const int sid,
                                         const int flipped,
                                         const double shift[3],
                                         const struct spart *si,
                                         const float search_radius);

/**
 * @brief Run the HII ionization feedback of a cell, called from the task
 * dispatch (runner_main.c).
 *
 * A no-op when GEAR ionization feedback is compiled out: the task is then
 * never created (#feedback_radiation_gather_tasks_needed).
 *
 * @param r The #runner thread.
 * @param c The #cell to process.
 * @param timer Record the timing of this call?
 */
#ifdef IONIZATION_FEEDBACK_LOOP
void runner_do_stars_hii_ionization_feedback(struct runner *r, struct cell *c,
                                             int timer);
#else
__attribute__((always_inline)) INLINE static void
runner_do_stars_hii_ionization_feedback(struct runner *r, struct cell *c,
                                        int timer) {}
#endif

/**
 * @brief Warn at start-up about HII search radii that the box size makes
 * unreachable. Called from engine_config() in a stars run.
 *
 * A no-op when the HII loop is not compiled.
 *
 * @param e The #engine.
 */
#ifdef IONIZATION_FEEDBACK_LOOP
void feedback_radiation_startup_diagnostics(const struct engine *e);
#else
__attribute__((always_inline)) INLINE static void
feedback_radiation_startup_diagnostics(const struct engine *e) {}
#endif

#ifdef IONIZATION_FEEDBACK_LOOP
/**
 * @brief Counts of the HII passes stopped at the edge of the gas the tree
 * covers, by the one empty probe, or by the tries or the ceiling. Doubles
 * only, so that the ranks sum them in one reduction.
 */
struct radiation_hii_coverage_stats {

  /*! Passes that kept their unspent photons for the next pass. */
  double carried_passes;

  /*! Passes that released their unspent photons as escaped. */
  double released_passes;

  /*! Photons released by those passes. Only coverage stops count here:
      photons left at a one-probe stop count in one_probe_photons, at a tries
      or ceiling stop in growth_limit_photons; at any other stop, the two
      full-buffer breaks included, they escape uncounted, carried ones
      included, and so does a carry cleared at death or at the end of the age
      window. */
  double released_photons;

  /*! Claim walks whose start radius was cut to the covered radius. */
  double start_radius_cuts;

  /*! Passes of a star holding gas that ended on its one empty probe with
      photons left. */
  double one_probe_stops;

  /*! Photons left, and escaped, at those stops. */
  double one_probe_photons;

  /*! Passes stopped by Stars:HII_max_radius_expansion_tries or
      Stars:HII_max_search_radius with photons left. */
  double growth_limit_stops;

  /*! Photons left, and escaped, at those stops. */
  double growth_limit_photons;
};

double runner_hii_carry_at_coverage_stop(
    const struct cell *c, struct spart *si,
    const struct feedback_props *feedback_props, const float last_tree_reach,
    struct radiation_hii_coverage_stats *stats);
#endif

/**
 * @brief Sum the HII coverage stops of all the ranks for the step report.
 * Collective: called on every rank from engine_collect_end_of_step().
 *
 * A no-op when the HII loop is not compiled.
 */
#ifdef IONIZATION_FEEDBACK_LOOP
void feedback_radiation_hii_coverage_reduce(void);
#else
__attribute__((always_inline)) INLINE static void
feedback_radiation_hii_coverage_reduce(void) {}
#endif

/**
 * @brief Print the HII coverage stops of the run when a step added some.
 * Called on rank 0 only, after the step line, from engine_step().
 *
 * A no-op when the HII loop is not compiled.
 */
#ifdef IONIZATION_FEEDBACK_LOOP
void feedback_radiation_hii_coverage_report(void);
#else
__attribute__((always_inline)) INLINE static void
feedback_radiation_hii_coverage_report(void) {}
#endif

/**
 * @brief Time of the next HII pass of a star.
 *
 * @param sp The #spart.
 * @param e The #engine.
 * @param ti_end End of the current step of the star, where a pass runs.
 * @return @p ti_end if the star runs a pass then, max_nr_timesteps otherwise.
 */
__attribute__((always_inline)) INLINE static integertime_t
runner_hii_star_pass_time(const struct spart *sp, const struct engine *e,
                          const integertime_t ti_end) {
#ifdef IONIZATION_FEEDBACK_LOOP
  return feedback_is_HII_ionization_active(sp, e) ? ti_end : max_nr_timesteps;
#else
  return max_nr_timesteps;
#endif
}

/**
 * @brief Set the time of the next HII pass of any star on any rank from the
 * local top-level cells. Collective: called on every rank from
 * engine_collect_end_of_step().
 *
 * A no-op when the HII loop is not compiled.
 *
 * @param e The #engine.
 */
#ifdef IONIZATION_FEEDBACK_LOOP
void runner_hii_collect_next_pass(struct engine *e);
#else
__attribute__((always_inline)) INLINE static void runner_hii_collect_next_pass(
    struct engine *e) {}
#endif

/**
 * @brief Stop if a local star runs an HII pass in this step while the HII
 * tasks are skipped. Debug checks only.
 *
 * @param e The #engine, at the start of the step.
 */
#if defined(IONIZATION_FEEDBACK_LOOP) && defined(SWIFT_DEBUG_CHECKS)
void runner_hii_check_pass_step(const struct engine *e);
#else
__attribute__((always_inline)) INLINE static void runner_hii_check_pass_step(
    const struct engine *e) {}
#endif

void runner_dosub_stars_hii_ionization_feedback(struct runner *r,
                                                struct cell *c,
                                                const float interaction_limit);
void runner_do_stars_hii_ionization_feedback_branch(
    struct cell *ci, struct cell *cj, const int sid, const int flipped,
    const double shift[3], struct hii_gather_state *gather);

void runner_doself_stars_hii_ionization_feedback(
    struct cell *c, struct hii_gather_state *gather);
void runner_dopair_naive_stars_hii_ionization_feedback(
    struct cell *ci, struct cell *cj, const double shift[3],
    struct hii_gather_state *gather);
void runner_dopair_stars_hii_ionization_feedback(
    struct cell *ci, struct cell *cj, const int sid, const int flipped,
    const double shift[3], struct hii_gather_state *gather);

/**
 * @brief Shift that brings the neighbour cell next to the star's cell.
 *
 * @param dim The size of the simulation box.
 * @param periodic Is the box periodic?
 * @param loc_c Lower corner of the star's cell.
 * @param loc_cj Lower corner of the neighbour cell.
 * @param shift (return) Vector to add to the neighbour's coordinates.
 */
__attribute__((always_inline)) INLINE static void runner_hii_get_pair_shift(
    const double dim[3], const int periodic, const double loc_c[3],
    const double loc_cj[3], double shift[3]) {

  for (int k = 0; k < 3; k++) {
    const double dx = loc_cj[k] - loc_c[k];
    if (periodic && dx < -dim[k] / 2)
      shift[k] = dim[k];
    else if (periodic && dx > dim[k] / 2)
      shift[k] = -dim[k];
    else
      shift[k] = 0.0;
  }
}

/**
 * @brief (r2, id) < (r2, id): is @p a_r2/@p a_id strictly before
 * @p b_r2/@p b_id in the buffer's sort order?
 *
 * id is the tiebreak: r2 alone is not a total order (distinct particles can
 * sit at the identical squared distance, e.g. a symmetric IC), and the
 * insertion order must be reproducible across runs and threads.
 */
__attribute__((always_inline)) INLINE static int runner_hii_r2_id_before(
    float a_r2, long long a_id, float b_r2, long long b_id) {
  return (a_r2 < b_r2) || (a_r2 == b_r2 && a_id < b_id);
}

/**
 * @brief Insert a neighbour into a buffer sorted by ascending (r2, id).
 *
 * A full buffer drops its furthest element if the new one sorts before it.
 *
 * @param buffer The sorted buffer.
 * @param max_size Capacity of @p buffer.
 * @param count_found (in, out) Number of entries in @p buffer.
 * @param r2 Squared distance between the star and the particle.
 * @param p The gas particle.
 * @param xp The particle's extended data, or NULL for a foreign cell.
 * @param c The #cell holding the particle (kept for SWIFT_DEBUG_CHECKS).
 * @param pixel Angular pixel of the particle.
 */
__attribute__((always_inline)) INLINE static void runner_hii_buffer_insert(
    struct hii_neighbor *buffer, int max_size, int *count_found, float r2,
    struct part *p, struct xpart *xp, struct cell *c, int pixel) {

  /* A full buffer drops its furthest element, and only if the new one sorts
     before it. */
  const int is_full = *count_found >= max_size;
  if (is_full && !runner_hii_r2_id_before(r2, p->id, buffer[max_size - 1].r2,
                                          buffer[max_size - 1].p->id))
    return;

  /* Shift elements to make room (standard insertion). */
  int i = is_full ? max_size - 2 : *count_found - 1;
  while (i >= 0 &&
         runner_hii_r2_id_before(r2, p->id, buffer[i].r2, buffer[i].p->id)) {
    buffer[i + 1] = buffer[i];
    i--;
  }
  buffer[i + 1].r2 = r2;
  buffer[i + 1].p = p;
  buffer[i + 1].xp = xp;
  buffer[i + 1].pixel = pixel;
#ifdef SWIFT_DEBUG_CHECKS
  buffer[i + 1].c = c;
#endif
  if (!is_full) (*count_found)++;
}

/**
 * @brief Check, under SWIFT_DEBUG_CHECKS, that the HII neighbour buffer is
 * sorted by ascending (r2, id) as #runner_hii_buffer_insert keeps it.
 *
 * @param ngb_buffer The array of gathered #hii_neighbor structures.
 * @param count_found The number of valid neighbors stored in the buffer.
 */
__attribute__((always_inline)) INLINE static void
runner_do_stars_hii_ionization_feedback_check_sort(
    const struct hii_neighbor *ngb_buffer, const int count_found) {
#ifdef SWIFT_DEBUG_CHECKS
  for (int k = 0; k < count_found - 1; k++) {
    /* Strict: (r2, id) is a total order over unique ids, so a failure means
       an ordering bug or a duplicate particle. */
    if (!runner_hii_r2_id_before(ngb_buffer[k].r2, ngb_buffer[k].p->id,
                                 ngb_buffer[k + 1].r2,
                                 ngb_buffer[k + 1].p->id)) {
      error(
          "HII neighbor buffer not properly (r2, id)-sorted! "
          "Index %d (r2=%e, id=%lld) does not sort before index %d "
          "(r2=%e, id=%lld).",
          k, ngb_buffer[k].r2, ngb_buffer[k].p->id, k + 1, ngb_buffer[k + 1].r2,
          ngb_buffer[k + 1].p->id);
    }
  }
#endif
}
#endif /* SWIFT_RUNNER_RADIATION_FEEDBACK_H */
