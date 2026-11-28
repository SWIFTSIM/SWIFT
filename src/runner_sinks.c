/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2022 Yves Revaz (yves.revaz@epfl.ch)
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

/* Config parameters. */
#include <config.h>

/* This object's header. */
#include "physical_constants.h"
#include "runner.h"

/* Local headers. */
#include "active.h"
#include "cell.h"
#include "engine.h"
#include "sink.h"
#include "sink_iact.h"
#include "sink_properties.h"
#include "space_getsid.h"
#include "stars.h"
#include "timers.h"

#ifdef SWIFT_DEBUG_CHECKS
/**
 * @brief Error out if a star under @c c already converged its density this
 * step and a neighbouring gas particle it may have read is about to be
 * swallowed. No scheduler dependency currently stops this from happening;
 * this check exists to find out, on a real run, whether it ever does.
 *
 * @param c The #cell to recurse into (pass the swallowed part's hydro.super).
 * @param p The gas #part about to be swallowed.
 * @param sink_id The id of the sink swallowing it.
 * @param e The #engine.
 */
static void runner_check_sink_swallow_locks_in_converged_star(
    struct cell *c, const struct part *p, long long sink_id,
    const struct engine *e) {

  if (c->split) {
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        runner_check_sink_swallow_locks_in_converged_star(c->progeny[k], p,
                                                          sink_id, e);
    return;
  }

  for (int i = 0; i < c->stars.count; i++) {
    const struct spart *si = &c->stars.parts[i];
    if (si->debug_density_converged_at_tic == e->ti_current)
      error(
          "Sink %lld swallowed gas particle %lld after star %lld had "
          "already finished converging its smoothing length this step "
          "(wcount=%.6e, h=%.6e). step=%d",
          sink_id, p->id, si->id, si->density.wcount, si->h, e->step);
  }
}
#endif

/**
 * @brief Process all the gas particles in a cell that have been flagged for
 * swallowing by a sink.
 *
 * This is done by recursing down to the leaf-level and skipping the sub-cells
 * that have not been drifted as they would not have any particles with
 * swallowing flag. We then loop over the particles with a flag and look into
 * the space-wide list of sink for the particle with the corresponding
 * ID. If found, the sink swallows the gas particle and the gas particle is
 * removed. If the cell is local, we may be looking for a foreign sink, in which
 * case, we do not update the sink (that will be done on its node) but just
 * remove the gas particle.
 *
 * @param r The thread #runner.
 * @param c The #cell.
 * @param timer Are we timing this?
 */
void runner_do_sinks_gas_swallow(struct runner *r, struct cell *c, int timer) {

  struct engine *e = r->e;
  struct space *s = e->s;

  struct sink *sinks = s->sinks;
  const size_t nr_sink = s->nr_sinks;
#ifdef WITH_MPI
  struct sink *sinks_foreign = s->sinks_foreign;
  const size_t nr_sinks_foreign = s->nr_sinks_foreign;
#endif

  struct part *parts = c->hydro.parts;
  struct xpart *xparts = c->hydro.xparts;

  integertime_t ti_current = e->ti_current;
  integertime_t ti_beg_max = 0;

  /* Early abort?
   * (We only want cells for which we drifted the gas as these are
   * the only ones that could have gas particles that have been flagged
   * for swallowing) */
  if (c->hydro.count == 0 || c->hydro.ti_old_part != e->ti_current) {
    return;
  }

  /* Loop over the progeny ? */
  if (c->split) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        struct cell *restrict cp = c->progeny[k];

        runner_do_sinks_gas_swallow(r, cp, 0);

        /* Propagate the ti_beg_max from the leaves to the roots.
         * See bug fix below. */
        ti_beg_max = max(cp->hydro.ti_beg_max, ti_beg_max);
      }
    }
  } else {

    /* Loop over all the gas particles in the cell
     * Note that the cell (and hence the parts) may be local or foreign. */
    const size_t nr_parts = c->hydro.count;
    for (size_t k = 0; k < nr_parts; k++) {

      /* Get a handle on the part. */
      struct part *const p = &parts[k];
      struct xpart *const xp = &xparts[k];

      /* Ignore inhibited particles (they have already been removed!) */
      if (part_is_inhibited(p, e)) continue;

      /* Get the ID of the sink that will swallow this part */
      const long long swallow_id = sink_get_part_swallow_id(&p->sink_data);

      /* Has this particle been flagged for swallowing? */
      if (swallow_id >= 0) {

#ifdef SWIFT_DEBUG_CHECKS
        if (p->ti_drift != e->ti_current)
          error("Trying to swallow an un-drifted particle.");
#endif

        /* ID of the sink swallowing this particle */
        const long long sink_id = swallow_id;

        /* Have we found this particle's sink already? */
        int found = 0;

        /* Let's look for the hungry sink in the local list */
        for (size_t i = 0; i < nr_sink; ++i) {

          /* Get a handle on the bpart. */
          struct sink *sp = &sinks[i];

          if (sp->id == sink_id) {

            /* Lock the space as we are going to work directly on the spart list
             */
            lock_lock(&s->lock);

            /* Swallow the gas particle (i.e. update the sink properties) */
            sink_swallow_part(sp, p, xp, e->cosmology);

            /* Release the space as we are done updating the spart */
            if (lock_unlock(&s->lock) != 0)
              error("Failed to unlock the space.");

#ifdef SWIFT_DEBUG_CHECKS
            message(
                "sink %lld (node %d) swallowing gas particle %lld (node %d, "
                "cellID=%lld, local case) at step %d",
                sp->id, e->nodeID, p->id, c->nodeID, c->cellID, e->step);
#endif

            /* If the gas particle is local, remove it */
            if (c->nodeID == e->nodeID) {

              lock_lock(&e->s->lock);

              /* Re-check that the particle has not been removed
               * by another thread before we do the deed. */
              if (!part_is_inhibited(p, e)) {

#ifdef SWIFT_DEBUG_CHECKS
                runner_check_sink_swallow_locks_in_converged_star(
                    c->hydro.super, p, sp->id, e);
#endif

                /* Finally, remove the gas particle from the system
                 * Recall that the gpart associated with it is also removed
                 * at the same time. */
                cell_remove_part(e, c, p, xp);
              }

              if (lock_unlock(&e->s->lock) != 0)
                error("Failed to unlock the space!");
            }

            /* In any case, prevent the particle from being re-swallowed */
            sink_mark_part_as_swallowed(&p->sink_data);

            found = 1;
            break;
          }

        } /* Loop over local sinks */

#ifdef WITH_MPI
        /* We could also be in the case of a local gas particle being
         * swallowed by a foreign sink. In this case, we won't update the
         * sink but just remove the particle from the local list. */
        if (c->nodeID == e->nodeID && !found) {

          /* Let's look for the foreign hungry black hole */
          for (size_t i = 0; i < nr_sinks_foreign; ++i) {

            /* Get a handle on the sink. */
            struct sink *sink = &sinks_foreign[i];

            if (sink->id == sink_id) {
#ifdef SWIFT_DEBUG_CHECKS
              message(
                  "Sink %lld removing gas particle %lld (foreign sink case)",
                  sink->id, p->id);
#endif /* SWIFT_DEBUG_CHECKS */

              lock_lock(&e->s->lock);

              /* Re-check that the particle has not been removed
               * by another thread before we do the deed. */
              if (!part_is_inhibited(p, e)) {

#ifdef SWIFT_DEBUG_CHECKS
                runner_check_sink_swallow_locks_in_converged_star(
                    c->hydro.super, p, sink->id, e);
#endif

                /* Finally, remove the gas particle from the system */
                cell_remove_part(e, c, p, xp);
              }

              if (lock_unlock(&e->s->lock) != 0)
                error("Failed to unlock the space!");

              found = 1;
              break;
            }
          } /* Loop over foreign sinks */
        } /* Is the cell local? */
#endif

        /* If we have a local particle, we must have found the sink in one
         * of our list of sinks. */
        if (c->nodeID == e->nodeID && !found) {
          error("Gas particle %lld could not find sink %lld to be swallowed",
                p->id, swallow_id);
        }
      } /* Part was flagged for swallowing */

      /* Bug fix : Change the hydro.ti_beg_max when a sink eats the last gas
       * particle possessing the ti_beg_max of the cell. We set hydro.ti_beg_max
       * to the max ti_beg of the remaining gas particle. Why this fix ?
       * Otherwise, we fail the check from cell_check_timesteps. This bug is
       * rare because it needs that the swallowed gas is the last part with the
       * ti_beg_max of the cell.
       * The same is not done for ti_end_min since it may inactivate cells that
       * need to perform sinks tasks.
       */

      if (part_is_inhibited(p, e)) continue;

      integertime_t ti_beg =
          get_integer_time_begin(ti_current + 1, p->time_bin);
      ti_beg_max = max(ti_beg, ti_beg_max);
    } /* Loop over the parts */
  } /* Cell is not split */

  /* Update ti_beg_max. See bug fix above. */
  if (ti_beg_max != c->hydro.ti_beg_max) {
    c->hydro.ti_beg_max = ti_beg_max;
  }
}

/**
 * @brief Processing of gas particles to swallow - self task case.
 *
 * @param r The thread #runner.
 * @param c The #cell.
 * @param timer Are we timing this?
 */
void runner_do_sinks_gas_swallow_self(struct runner *r, struct cell *c,
                                      int timer) {
#ifdef SWIFT_DEBUG_CHECKS_MPI_DOMAIN_DECOMPOSITION
  return;
#endif

#ifdef SWIFT_DEBUG_CHECKS
  if (c->nodeID != r->e->nodeID) error("Running self task on foreign node");
  if (!cell_is_active_sinks(c, r->e) && !cell_is_active_hydro(c, r->e))
    error("Running self task on inactive cell");
#endif

  runner_do_sinks_gas_swallow(r, c, timer);
}

/**
 * @brief Processing of gas particles to swallow - pair task case.
 *
 * @param r The thread #runner.
 * @param ci First #cell.
 * @param cj Second #cell.
 * @param timer Are we timing this?
 */
void runner_do_sinks_gas_swallow_pair(struct runner *r, struct cell *ci,
                                      struct cell *cj, int timer) {
#ifdef SWIFT_DEBUG_CHECKS_MPI_DOMAIN_DECOMPOSITION
  return;
#endif

  const struct engine *e = r->e;

#ifdef SWIFT_DEBUG_CHECKS
  if (ci->nodeID != e->nodeID && cj->nodeID != e->nodeID)
    error("Running pair task on foreign node");
#endif

  /* Run the swallowing loop only in the cell that is the neighbour of the
   * active sink */
  if (cell_is_active_sinks(cj, e)) runner_do_sinks_gas_swallow(r, ci, timer);
  if (cell_is_active_sinks(ci, e)) runner_do_sinks_gas_swallow(r, cj, timer);
}

/**
 * @brief Process all the sink particles in a cell that have been flagged for
 * swallowing by a sink.
 *
 * This is done by recursing down to the leaf-level and skipping the sub-cells
 * that have not been drifted as they would not have any particles with
 * swallowing flag. We then loop over the particles with a flag and look into
 * the space-wide list of sinks for the particle with the corresponding
 * ID. If found, the sink swallows the sink particle and the sink particle is
 * removed. If the cell is local, we may be looking for a foreign sink, in which
 * case, we do not update the sink (that will be done on its node) but just
 * remove the sink particle.
 *
 * @param r The thread #runner.
 * @param c The #cell.
 * @param timer Are we timing this?
 */
void runner_do_sinks_sink_swallow(struct runner *r, struct cell *c, int timer) {

  struct engine *e = r->e;
  struct space *s = e->s;

  struct sink *sinks = s->sinks;
  const size_t nr_sink = s->nr_sinks;
#ifdef WITH_MPI
  struct sink *sinks_foreign = s->sinks_foreign;
  const size_t nr_sinks_foreign = s->nr_sinks_foreign;
#endif

  struct sink *cell_sinks = c->sinks.parts;

  /* Early abort?
   * (We only want cells for which we drifted the sink as these are
   * the only ones that could have sink particles that have been flagged
   * for swallowing) */
  if (c->sinks.count == 0 || c->sinks.ti_old_part != e->ti_current) {
    return;
  }

  /* Loop over the progeny ? */
  if (c->split) {
    for (int k = 0; k < 8; k++) {
      if (c->progeny[k] != NULL) {
        struct cell *restrict cp = c->progeny[k];

        runner_do_sinks_sink_swallow(r, cp, 0);
      }
    }
  } else {

    /* Loop over all the sinks particles in the cell
     * Note that the cell (and hence the sinks) may be local or foreign. */
    const size_t nr_cell_sinks = c->sinks.count;

    for (size_t k = 0; k < nr_cell_sinks; k++) {

      /* Get a handle on the part. */
      struct sink *const cell_sp = &cell_sinks[k];

      /* Ignore inhibited particles (they have already been removed!) */
      if (sink_is_inhibited(cell_sp, e)) continue;

      /* Get the ID of the sink that will swallow this sink */
      const long long swallow_id =
          sink_get_sink_swallow_id(&cell_sp->merger_data);

      /* Has this particle been flagged for swallowing? */
      if (swallow_id >= 0) {

#ifdef SWIFT_DEBUG_CHECKS
        if (cell_sp->ti_drift != e->ti_current)
          error("Trying to swallow an un-drifted particle.");
#endif

        /* ID of the sink swallowing this particle */
        const long long sink_id = swallow_id;

        /* Have we found this particle's sink already? */
        int found = 0;

        /* Let's look for the hungry sink in the local list */
        for (size_t i = 0; i < nr_sink; ++i) {

          /* Get a handle on the bpart. */
          struct sink *sp = &sinks[i];

          if (sp->id == sink_id) {

            /* Is the swallowing sink itself flagged for swallowing by
               another sink? */
            if (sink_get_sink_swallow_id(&sp->merger_data) != -1) {

              /* Pretend it was found and abort */
              sink_mark_sink_as_not_swallowed(&cell_sp->merger_data);
              found = 1;
              break;
            }

            /* Lock the space as we are going to work directly on the
             * space's bpart list */
            lock_lock(&s->lock);

            /* Swallow the sink particle (i.e. update the swallowing sink
             * properties with the properties of cell_sp) */
            sink_swallow_sink(sp, cell_sp, e->cosmology);

            /* Release the space as we are done updating the spart */
            if (lock_unlock(&s->lock) != 0)
              error("Failed to unlock the space.");

#ifdef SWIFT_DEBUG_CHECKS
            message(
                "sink %lld (node %d) swallowing sink particle %lld (node %d, "
                "cellID=%lld, local case) at step %d",
                sp->id, e->nodeID, cell_sp->id, c->nodeID, c->cellID, e->step);
#endif

            /* If the sink particle is local, remove it */
            if (c->nodeID == e->nodeID) {

              /* Finally, remove the sink particle from the system
               * Recall that the gpart associated with it is also removed
               * at the same time. */
              cell_remove_sink(e, c, cell_sp);
            }

            /* In any case, prevent the particle from being re-swallowed */
            sink_mark_sink_as_merged(&cell_sp->merger_data);

            found = 1;
            break;
          }

        } /* Loop over local sinks */

#ifdef WITH_MPI
        /* We could also be in the case of a local sink particle being
         * swallowed by a foreign sink. In this case, we won't update the
         * foreign sink but just remove the particle from the local list. */
        if (c->nodeID == e->nodeID && !found) {

          /* Let's look for the foreign hungry sink */
          for (size_t i = 0; i < nr_sinks_foreign; ++i) {

            /* Get a handle on the sink. */
            struct sink *sink = &sinks_foreign[i];

            if (sink->id == sink_id) {

              /* Is the swallowing sink itself flagged for swallowing by
                 another sink? */
              if (sink_get_sink_swallow_id(&sink->merger_data) != -1) {

                /* Pretend it was found and abort */
                sink_mark_sink_as_not_swallowed(&cell_sp->merger_data);
                found = 1;
                break;
              }

#ifdef SWIFT_DEBUG_CHECKS
              message(
                  "Sink %lld (foreign) swallowing sink particle %lld "
                  "(node %d, cellID=%lld, foreign sink case) at step %d",
                  sink->id, cell_sp->id, c->nodeID, c->cellID, e->step);
#endif /* SWIFT_DEBUG_CHECKS */

              /* Finally, remove the gas particle from the system */
              cell_remove_sink(e, c, cell_sp);

              found = 1;
              break;
            }
          } /* Loop over foreign sinks */
        } /* Is the cell local? */
#endif

        /* If we have a local particle, we must have found the sink in one
         * of our list of sinks. */
        if (c->nodeID == e->nodeID && !found) {
          error("sink particle %lld could not find sink %lld to be swallowed",
                cell_sp->id, swallow_id);
        }

      } /* Part was flagged for swallowing */
    } /* Loop over the parts */
  } /* Cell is not split */
}

/**
 * @brief Processing of sink particles to swallow - self task case.
 *
 * @param r The thread #runner.
 * @param c The #cell.
 * @param timer Are we timing this?
 */
void runner_do_sinks_sink_swallow_self(struct runner *r, struct cell *c,
                                       int timer) {
#ifdef SWIFT_DEBUG_CHECKS_MPI_DOMAIN_DECOMPOSITION
  return;
#endif

#ifdef SWIFT_DEBUG_CHECKS
  if (c->nodeID != r->e->nodeID) error("Running self task on foreign node");
  if (!cell_is_active_sinks(c, r->e) && !cell_is_active_hydro(c, r->e))
    error("Running self task on inactive cell");
#endif

  runner_do_sinks_sink_swallow(r, c, timer);
}

/**
 * @brief Processing of sink particles to swallow - pair task case.
 *
 * @param r The thread #runner.
 * @param ci First #cell.
 * @param cj Second #cell.
 * @param timer Are we timing this?
 */
void runner_do_sinks_sink_swallow_pair(struct runner *r, struct cell *ci,
                                       struct cell *cj, int timer) {
#ifdef SWIFT_DEBUG_CHECKS_MPI_DOMAIN_DECOMPOSITION
  return;
#endif

  const struct engine *e = r->e;

#ifdef SWIFT_DEBUG_CHECKS
  if (ci->nodeID != e->nodeID && cj->nodeID != e->nodeID)
    error("Running pair task on foreign node");
#endif

  /* Run the swallowing loop only in the cell that is the neighbour of the
   * active sink */
  if (cell_is_active_sinks(cj, e)) runner_do_sinks_sink_swallow(r, ci, timer);
  if (cell_is_active_sinks(ci, e)) runner_do_sinks_sink_swallow(r, cj, timer);
}

/**
 * @brief Compute the energies (kinetic, potential, etc ) of the gas particle
 * p and all quantities required for the formation of a sink.
 *
 * Note: This function iterates over gas particles and sink particles.
 *
 * @param e The #engine.
 * @param c The #cell.
 * @param p The #part.
 * @param xp The #xpart data of the particle p.
 */
#ifdef SWIFT_SINK_FORMATION_OVERLAP_CHECKS
/**
 * @brief Compare the overlap flag from the gas-sink loop with a scan over all
 * the sinks of the space. Print a warning if they differ.
 *
 * Sinks formed in this step are not in the loop, so the scan ignores them.
 * Their age is not exactly 0, because the birth time is stored as a float. We
 * ignore all sinks that are younger than 1e-6 of the current time.
 *
 * @param e The #engine.
 * @param c The #cell of the gas particle.
 * @param pi The gas particle.
 * @param xpi Its #xpart.
 */
static void runner_check_sink_overlap_brute_force(struct engine *e,
                                                  const struct cell *c,
                                                  struct part *restrict pi,
                                                  struct xpart *restrict xpi) {
  static int n_checked = 0;
  static int n_missed = 0;
  static int n_extra = 0;

  const struct space *s = e->s;
  const struct cosmology *cosmo = e->cosmology;
  const int with_cosmology = e->policy & engine_policy_cosmology;
  const struct sink_props *sink_props = e->sink_properties;

  const float r_acc_p = sink_props->cut_off_radius * cosmo->a;
  const double dim[3] = {s->periodic ? s->dim[0] : 0.,
                         s->periodic ? s->dim[1] : 0.,
                         s->periodic ? s->dim[2] : 0.};

  /* Keep the result of the loop and scan again with a clean flag */
  const char loop_flag = pi->sink_data.is_overlapping_sink;
  pi->sink_data.is_overlapping_sink = 0;

  /* The first sink that makes the scan report an overlap */
  const struct sink *culprit = NULL;

  for (size_t j = 0; j < s->nr_sinks; j++) {
    struct sink *restrict sj = &s->sinks[j];
    if (sink_is_inhibited(sj, e) || sj->time_bin == time_bin_not_created)
      continue;
    if (sink_get_sink_age(sj, with_cosmology, cosmo, e->time) < 1e-6 * e->time)
      continue;
    sink_prepare_part_sink_formation_sink_criteria(
        e, pi, xpi, sj, with_cosmology, cosmo, sink_props, e->time, r_acc_p,
        dim);
    if (culprit == NULL && pi->sink_data.is_overlapping_sink) culprit = sj;
  }

  const char scan_flag = pi->sink_data.is_overlapping_sink;
  pi->sink_data.is_overlapping_sink = loop_flag;

  const int checked = atomic_inc(&n_checked) + 1;
  if (scan_flag && !loop_flag) {
    const int missed = atomic_inc(&n_missed) + 1;
    double dx[3] = {pi->x[0] - culprit->x[0], pi->x[1] - culprit->x[1],
                    pi->x[2] - culprit->x[2]};
    for (int k = 0; k < 3; k++)
      if (dim[k] > 0.) dx[k] = nearest(dx[k], dim[k]);
    const double dist = sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
    warning(
        "Gas-sink loop missed an overlapping sink for gas particle %lld "
        "(%d missed in %d checked). Distance to the sink: %e = %.3f r_cut. "
        "Gas cell: depth %d, dmin %e, dx_max_part_old %e. Sink dx_max_part_old "
        "of that cell: %e.",
        pi->id, missed, checked, dist, dist / sink_props->cut_off_radius,
        c->depth, c->dmin, c->hydro.dx_max_part_old, c->sinks.dx_max_part_old);
  } else if (!scan_flag && loop_flag) {
    const int extra = atomic_inc(&n_extra) + 1;
    warning(
        "Gas-sink loop found an overlap that the scan does not find for gas "
        "particle %lld (%d in %d checked).",
        pi->id, extra, checked);
  }
}
#endif /* SWIFT_SINK_FORMATION_OVERLAP_CHECKS */

void runner_do_prepare_part_sink_formation(struct runner *r, struct cell *c,
                                           struct part *restrict pi,
                                           struct xpart *restrict xpi) {
  struct engine *e = r->e;
  struct space *s = e->s;

  const struct cosmology *cosmo = e->cosmology;
  const int with_cosmology = e->policy & engine_policy_cosmology;
  const struct sink_props *sink_props = e->sink_properties;
  const int with_self_gravity = (e->policy & engine_policy_self_gravity);

  /* The neighbouring gas particles within r_acc have already been
     accumulated onto pi->sink_data by the fixed-aperture sink-formation gas
     loop (runner_do{self,pair}1_hydro_aperture_prep_sink_formation), which
     runs earlier in the task graph and correctly searches across cell
     boundaries. That loop only visits genuine neighbour pairs, so it never
     folds in pi's own mass, internal energy and self-potential. Do that
     here. */
  sink_prepare_part_sink_formation(with_self_gravity, pi, cosmo);

  /* Check that we are not forming a sink in the accretion radius of another
     one. The new sink may be swallowed by the older one.) */

  /* The fixed-aperture gas-vs-existing-sink loop (task subtype
     sink_formation_sink, runner_do{self,pair}1_hydro_sink_aperture_prep_
     sink_formation_sink) is the sole authority for pi->sink_data.
     is_overlapping_sink when it is active, mirroring runner_iact_sink()'s
     own use_fixed_r_cut guard. */
  if (sink_formation_gas_loop_is_active(sink_props)) {
#ifdef SWIFT_SINK_FORMATION_OVERLAP_CHECKS
    if (pi->id % SWIFT_SINK_FORMATION_OVERLAP_CHECKS == 0)
      runner_check_sink_overlap_brute_force(e, c, pi, xpi);
#endif
    return;
  }

  /* For the sinks, we can loop over all sinks in the space. This is an
     O(N_part_eligible*N_sink) search. We assume that N_sink < N_part, which
     make this brute force search feasible.
   *
   * TODO: In the future, we can optimise by adding a self/pair tasks */

  /* s->nr_sinks also counts inhibited and reserved-but-unformed slots, so
     skip the O(N) scan below when no real sink exists yet anywhere, using
     the same real-sink-count formula the I/O backends already rely on. */
  const size_t real_sink_count =
      s->nr_sinks - s->nr_inhibited_sinks - s->nr_extra_sinks;
  if (real_sink_count == 0) return;

  const int scount = s->nr_sinks;
  struct sink *restrict sinks = s->sinks;

  /* Accretion radius of pi if it forms a sink. It does not depend on sj,
     so compute it once here and not for each sj. */
  const float r_acc_p = kernel_gamma * pi->h * cosmo->a;

  /* Box size, or 0 if the box is not periodic */
  const double dim[3] = {s->periodic ? s->dim[0] : 0.,
                         s->periodic ? s->dim[1] : 0.,
                         s->periodic ? s->dim[2] : 0.};

  for (int j = 0; j < scount; j++) {

    /* Get a hold of the ith sinks in ci. */
    struct sink *restrict sj = &sinks[j];

    /* Ignore inhibited and reserved-but-unformed particles */
    if (sink_is_inhibited(sj, e) || sj->time_bin == time_bin_not_created)
      continue;

    /* Compute the quantities required to later decide to form a sink or not. */
    sink_prepare_part_sink_formation_sink_criteria(
        e, pi, xpi, sj, with_cosmology, cosmo, sink_props, e->time, r_acc_p,
        dim);

  } /* End of sink neighbour loop */
}
