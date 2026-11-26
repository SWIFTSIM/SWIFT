/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2015 Peter W. Draper (p.w.draper@durham.ac.uk)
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
#include "space.h"

/* Local headers. */
#include "cell.h"
#include "engine.h"
#include "scheduler.h"
#include "zoom_region/zoom.h"

/**
 * @brief Upper bound applied to a star's radiation term (the larger of its
 * HII search radius and its ordinary smoothing length) before it
 * contributes to the top-level grid sizing.
 *
 * Exposed (rather than kept local to space_regrid()) so that the rebuild
 * criterion's own regression test can ask the real function what grid a
 * given radiation term produces, instead of re-deriving the expression and
 * drifting from it.
 *
 * @param cell_max_width The coarsest top-level cell width the run allows.
 */
float space_regrid_radiation_cap_for(const double cell_max_width) {

  return 0.99f * (float)cell_max_width /
         (kernel_gamma * space_stretch * radiation_search_radius_factor);
}

/**
 * @brief Largest value of @p reach over each top-level cell and its
 * neighbours (the 27-cell stencil, wrapped when periodic).
 *
 * @param reach Per top-level cell value, indexed as cell_getid().
 * @param cdim Number of top-level cells along each axis.
 * @param periodic Is the box periodic?
 * @param reach_neighbours (return) Per top-level cell stencil maximum.
 */
void space_radiation_neighbour_reach_for(const float *reach, const int cdim[3],
                                         const int periodic,
                                         float *reach_neighbours) {

  for (int i = 0; i < cdim[0]; i++) {
    for (int j = 0; j < cdim[1]; j++) {
      for (int k = 0; k < cdim[2]; k++) {
        float r = 0.f;
        for (int ii = -1; ii < 2; ii++) {
          int iii = i + ii;
          if (!periodic && (iii < 0 || iii >= cdim[0])) continue;
          iii = (iii + cdim[0]) % cdim[0];
          for (int jj = -1; jj < 2; jj++) {
            int jjj = j + jj;
            if (!periodic && (jjj < 0 || jjj >= cdim[1])) continue;
            jjj = (jjj + cdim[1]) % cdim[1];
            for (int kk = -1; kk < 2; kk++) {
              int kkk = k + kk;
              if (!periodic && (kkk < 0 || kkk >= cdim[2])) continue;
              kkk = (kkk + cdim[2]) % cdim[2];
              r = fmaxf(r, reach[cell_getid(cdim, iii, jjj, kkk)]);
            }
          }
        }
        reach_neighbours[cell_getid(cdim, i, j, k)] = r;
      }
    }
  }
}

/**
 * @brief Set #cell_stars::h_reach_max_neighbours on every top-level cell.
 *
 * Every rank computes the value for every top-level cell from the same
 * reduced input, so all ranks split a boundary radiation pair alike.
 *
 * @param s The #space.
 */
void space_radiation_set_neighbour_reach(struct space *s) {

  const int nr_cells = s->nr_cells;
  float *reach = (float *)malloc(2 * nr_cells * sizeof(float));
  if (reach == NULL) error("Failed to allocate the radiation reach buffer.");
  float *reach_neighbours = reach + nr_cells;

  for (int k = 0; k < nr_cells; k++) {
    const struct cell *c = &s->cells_top[k];
    reach[k] = (c->nodeID == engine_rank)
                   ? fmaxf(c->stars.h_hii_max, c->stars.h_max)
                   : 0.f;
  }

#ifdef WITH_MPI
  if (MPI_Allreduce(MPI_IN_PLACE, reach, nr_cells, MPI_FLOAT, MPI_MAX,
                    MPI_COMM_WORLD) != MPI_SUCCESS)
    error("Failed to reduce the radiation reach of the top-level cells.");
#endif

  space_radiation_neighbour_reach_for(reach, s->cdim, s->periodic,
                                      reach_neighbours);

  for (int k = 0; k < nr_cells; k++)
    s->cells_top[k].stars.h_reach_max_neighbours = reach_neighbours[k];

  free(reach);
}

/**
 * @brief A star's contribution to the top-level grid's radiation term:
 * the larger of its HII search radius and its own smoothing length,
 * capped by space_regrid_radiation_cap_for().
 *
 * Exposed so that every accumulation site in space_regrid() below, and
 * the rebuild criterion's own regression test, share this one routing
 * decision instead of each re-deriving max(h_hii_max, h_max) locally and
 * risking one site silently drifting from the others. This function feeds
 * ONLY h_max_radiation (for cell_need_rebuild_for_radiation_pair()); the
 * same raw h_max is separately and additionally folded into h_max_no_hii
 * by the caller (for cell_need_rebuild_for_stars_pair(), which bounds a
 * star's reach without this function's cap or factor) -- the two
 * accumulators serve two different criteria, so a star's h_max belongs in
 * both, not routed through only one of them.
 *
 * @param h_hii_max A star's (or a cell's max over its stars') HII search
 * radius.
 * @param h_max A star's (or a cell's max over its stars') ordinary
 * smoothing length.
 * @param cell_max_width The coarsest top-level cell width the run allows.
 */
float space_regrid_star_radiation_term_for(const float h_hii_max,
                                           const float h_max,
                                           const double cell_max_width) {

  const float star_reach = fmaxf(h_hii_max, h_max);
  return fminf(star_reach, space_regrid_radiation_cap_for(cell_max_width));
}

/**
 * @brief A star's contribution to the top-level grid's UNCAPPED,
 * unfactored h_max_no_hii accumulator: its own smoothing length, with no
 * cap and no radiation_search_radius_factor, folded into the running
 * maximum so far.
 *
 * Exposed alongside space_regrid_star_radiation_term_for() so the
 * regression test can exercise both of a star's routing decisions
 * directly instead of only the capped/factored one; this is the
 * counterpart that keeps cell_need_rebuild_for_stars_pair() (unfactored,
 * unexempted) correctly served.
 *
 * @param h_max_no_hii_so_far The running accumulator before this star.
 * @param h_max A star's (or a cell's max over its stars') ordinary
 * smoothing length.
 */
float space_regrid_star_h_max_no_hii_term_for(const float h_max_no_hii_so_far,
                                              const float h_max) {

  return fmaxf(h_max_no_hii_so_far, h_max);
}

/**
 * @brief Search radius the top-level grid must be sized for.
 *
 * @param h_max_no_hii Largest ordinary hydro/black-hole/sink smoothing
 * length (already passed through space::h_max_no_hii_hwm's ratchet).
 * @param h_max_radiation Largest star radiation term (max of h_hii and the
 * star's own smoothing length, per star, then maxed over stars), already
 * capped by space_regrid_radiation_cap_for().
 */
double space_regrid_search_radius_for(const float h_max_no_hii,
                                      const float h_max_radiation) {

  /* The radiation runner (runner_do_stars_hii_ionization_feedback()), the
     rebuild criterion (cell_need_rebuild_for_radiation_pair()) and the split
     predicates (cell_can_split_{pair,self}_radiation_subgrid_task()) all
     size a star's radiation reach as radiation_search_radius_factor *
     kernel_gamma * max(h_hii_max, h_max) -- the split predicates express
     this as two independent bounds on h_hii_max and h_max rather than a
     literal max(), but bounding both terms against the same threshold is
     equivalent to bounding their max. The top-level grid must be sized the
     same way. Sizing it on the unfactored kernel_gamma * h_max_radiation
     instead let cell_need_rebuild_for_radiation_pair() demand a coarsening
     the regrid would not perform, which engine_rebuild() reports as
     "engine_unskip failed after a rebuild!". The factor applies ONLY to the
     star radiation term: hydro/black-hole/sink smoothing lengths keep their
     historical sizing. */
  const float radius_no_hii = h_max_no_hii * kernel_gamma * space_stretch;
  const float radius_radiation = h_max_radiation * kernel_gamma *
                                 space_stretch * radiation_search_radius_factor;
  return fmaxf(radius_no_hii, radius_radiation);
}

/**
 * @brief Effective top-level cell width for a given pair of maxima.
 *
 * @param h_max_no_hii As in space_regrid_search_radius_for().
 * @param h_max_radiation As in space_regrid_search_radius_for().
 * @param cell_min The finest top-level cell width the run allows.
 * @param cell_max_width The coarsest top-level cell width the run allows.
 */
double space_regrid_cell_width_for(const float h_max_no_hii,
                                   const float h_max_radiation,
                                   const double cell_min,
                                   const double cell_max_width) {

  const double search_radius =
      space_regrid_search_radius_for(h_max_no_hii, h_max_radiation);
  return fmin(fmax(search_radius, cell_min), cell_max_width);
}

/**
 * @brief Get the current h_max.
 *
 * If local_cells_with_particles_top is not NULL, then we use the list of local
 * non-empty top-level cells. If local_cells_with_particles_top is NULL, then we
 * use all the top-level cells. If the top-level cells are not allocated, then
 * we run through the particles.
 *
 * The ordinary smoothing length maximum is folded into the one-way ratchet
 * space::h_max_no_hii_hwm. The star radiation term is returned separately.
 *
 * @param s The #space.
 * @param local_cells_with_particles_top Indices of local non-empty TL cells.
 * @param nr_local_cells_with_particles Number of local non-empty TL cells.
 * @param nr_cells Number of TL cells to run over.
 * @param cell_min The minimum cell size.
 * @param radiation_cell_max_width The coarsest cell width the star radiation
 * term may ask for (see space_radiation_cell_max_width()).
 * @param h_max_radiation_out (return) The largest star radiation term.
 * @param verbose Are we talking?
 *
 * @return The current h_max.
 */
static float space_get_current_hmax(
    struct space *s, const int *const local_cells_with_particles_top,
    const int nr_local_cells_with_particles, const int nr_cells,
    const double cell_min, const double radiation_cell_max_width,
    float *h_max_radiation_out, const int verbose) {

  const size_t nr_parts = s->nr_parts;
  const size_t nr_sparts = s->nr_sparts;
  const size_t nr_bparts = s->nr_bparts;
  const size_t nr_sinks = s->nr_sinks;

  /* Run through the cells and get the current h_max, tracked separately for
     ordinary hydro/black-hole/sink smoothing lengths (h_max_no_hii) and for
     the star radiation term -- max(h_hii, h) per star, then maxed over
     stars (h_max_radiation). They are combined further down via
     space::h_max_no_hii_hwm's ratchet -- see the comment there for why the
     star radiation term must stay independent of the ordinary quantities
     instead of folding into one combined running value.

     A star's ordinary smoothing length h feeds BOTH accumulators, not
     either/or: h_max_no_hii, alongside hydro/black_holes/sinks, because
     cell_need_rebuild_for_stars_pair() bounds a star-hydro pair by the
     unfactored kernel_gamma * max(stars.h_max, hydro.h_max) with no
     exemption, so a star's h must keep driving the same uncapped
     ratchet/abort those quantities always have; and h_max_radiation, via
     space_regrid_star_radiation_term_for(), because
     cell_need_rebuild_for_radiation_pair() separately bounds a star's
     reach by radiation_search_radius_factor * kernel_gamma *
     max(h_hii_max, h_max), not h_hii_max alone -- a star resting at its
     own h with no active HII region is the same growing-search-radius
     hazard h_hii was fixed for, in a sparse top-level cell where h binds.
     Routing stars.h_max through only the capped/factored term (dropping it
     from h_max_no_hii) silently caps the grid's response to
     cell_need_rebuild_for_stars_pair's own uncapped, unexempted bound,
     reproducing the "engine_unskip failed after a rebuild!" deadlock this
     fix line exists to close, via a criterion it was never meant to
     touch. */
  // tic = getticks();
  const float h_max_floor = cell_min / kernel_gamma / space_stretch;
  float h_max_no_hii = h_max_floor;
  /* Starts at zero, not at h_max_floor: the radiation term carries an extra
     radiation_search_radius_factor (see space_regrid_search_radius_for()),
     so seeding it with the floor would size a star-free grid as
     radiation_search_radius_factor * cell_min and silently coarsen every
     run in the tree. The floor is preserved by the cell_min clamp below,
     which is where it belongs. */
  float h_max_radiation = 0.f;

  /* A star's radiation term (max(h_hii, h)) is allowed to grow far beyond
     the box's characteristic cell size. Once cdim is already at the
     coarsest grid the run allows (Scheduler:min_top_level_cells, at least 3
     when periodic), the 27-cell radiation stencil wraps around and already
     covers the entire box, so the radiation term cannot miss any gas no
     matter how large it grows from there. In a zoom run all the gas sits on
     the zoom grid, which never wraps and is covered at 2 cells/axis, see
     space_radiation_cell_max_width(). Cap its own contribution to
     h_max at the value that would size cells down to exactly that minimum:
     it can still widen cells toward full coverage at finer configurations,
     just never push cdim to the floor for a quantity that buys nothing once
     coverage is already total. Ordinary hydro/black-hole/sink h_max
     growth, and a star's own h_max as it separately feeds h_max_no_hii
     below, is NOT capped -- that remains a genuine problem worth the "too
     few cells" error below. Only the copy of stars.h_max routed through
     space_regrid_star_radiation_term_for() into h_max_radiation is
     capped; the same value's other copy in h_max_no_hii is not. */
  if (nr_parts > 0) {

    /* Can we use the list of local non-empty top-level cells? */
    if (local_cells_with_particles_top != NULL) {
      for (int k = 0; k < nr_local_cells_with_particles; ++k) {
        const struct cell *c =
            &s->cells_top[local_cells_with_particles_top[k]];
        if (c->hydro.h_max > h_max_no_hii) {
          h_max_no_hii = c->hydro.h_max;
        }
        h_max_no_hii = space_regrid_star_h_max_no_hii_term_for(h_max_no_hii,
                                                               c->stars.h_max);
        const float star_radiation_term = space_regrid_star_radiation_term_for(
            c->stars.h_hii_max, c->stars.h_max, radiation_cell_max_width);
        if (star_radiation_term > h_max_radiation) {
          h_max_radiation = star_radiation_term;
        }
        if (c->black_holes.h_max > h_max_no_hii) {
          h_max_no_hii = c->black_holes.h_max;
        }
        if (c->sinks.h_max > h_max_no_hii) {
          h_max_no_hii = c->sinks.h_max;
        }
      }

      /* Can we instead use all the top-level cells? */
    } else if (s->cells_top != NULL) {
      for (int k = 0; k < nr_cells; k++) {
        const struct cell *c = &s->cells_top[k];
        if (c->nodeID == engine_rank && c->hydro.h_max > h_max_no_hii) {
          h_max_no_hii = c->hydro.h_max;
        }
        if (c->nodeID == engine_rank) {
          h_max_no_hii = space_regrid_star_h_max_no_hii_term_for(
              h_max_no_hii, c->stars.h_max);
          const float star_radiation_term =
              space_regrid_star_radiation_term_for(
                  c->stars.h_hii_max, c->stars.h_max, radiation_cell_max_width);
          if (star_radiation_term > h_max_radiation) {
            h_max_radiation = star_radiation_term;
          }
        }
        if (c->nodeID == engine_rank && c->black_holes.h_max > h_max_no_hii) {
          h_max_no_hii = c->black_holes.h_max;
        }
        if (c->nodeID == engine_rank && c->sinks.h_max > h_max_no_hii) {
          h_max_no_hii = c->sinks.h_max;
        }
      }

      /* Last option: run through the particles */
    } else {
      for (size_t k = 0; k < nr_parts; k++) {
        if (s->parts[k].h > h_max_no_hii) h_max_no_hii = s->parts[k].h;
      }
      for (size_t k = 0; k < nr_sparts; k++) {
        h_max_no_hii = space_regrid_star_h_max_no_hii_term_for(h_max_no_hii,
                                                               s->sparts[k].h);
        const float star_radiation_term = space_regrid_star_radiation_term_for(
            stars_get_hii_search_length(&s->sparts[k]), s->sparts[k].h,
            radiation_cell_max_width);
        if (star_radiation_term > h_max_radiation)
          h_max_radiation = star_radiation_term;
      }
      for (size_t k = 0; k < nr_bparts; k++) {
        if (s->bparts[k].h > h_max_no_hii) h_max_no_hii = s->bparts[k].h;
      }
      for (size_t k = 0; k < nr_sinks; k++) {
        if (s->sinks[k].h > h_max_no_hii) h_max_no_hii = s->sinks[k].h;
      }
    }
  }

/* If we are running in parallel, make sure everybody agrees on
   how large the largest cell should be. Reduce both quantities
   independently -- max() distributes over independent reductions, so this
   gives the same global h_max_no_hii/h_max_radiation as reducing one
   combined value would, while keeping them separable for the ratchet
   below. */
#ifdef WITH_MPI
  {
    float buff_in[2] = {h_max_no_hii, h_max_radiation};
    float buff_out[2];
    if (MPI_Allreduce(buff_in, buff_out, 2, MPI_FLOAT, MPI_MAX,
                      MPI_COMM_WORLD) != MPI_SUCCESS)
      error("Failed to aggregate the rebuild flag across nodes.");
    h_max_no_hii = buff_out[0];
    h_max_radiation = buff_out[1];
  }
#endif

  /* space::h_max_no_hii_hwm is a one-way ratchet that exactly reproduces
     this function's historical behaviour for ordinary hydro/black-hole/
     sink/star smoothing lengths: once the grid has coarsened for one of
     these (including a star's own h_max, folded into this accumulator
     above alongside hydro/black_holes/sinks), it stays coarse even if
     that h later shrinks (previously an implicit effect of the
     cdim-can-only-shrink trigger below; now made explicit so it can be
     kept separate from the star radiation term). This is what keeps
     cell_need_rebuild_for_stars_pair() correctly served: that criterion's
     own bound on stars.h_max is unfactored and unexempted, so the grid
     must never un-coarsen for it, same as for hydro/black_holes/sinks.

     The star radiation term (h_max_radiation) is a SEPARATE accumulator,
     partly built from the same stars.h_max values, and is deliberately
     NOT folded into this ratchet: h_hii is a transient, per-star quantity
     (reset to 0 when a star dies or ages out of HII eligibility, see
     feedback_common.c) that should stop requiring a coarse grid the
     moment no star's search radius needs it any more, and
     cell_need_rebuild_for_radiation_pair() -- the only criterion
     h_max_radiation serves -- is itself exempted once
     space_radiation_top_stencil_covers_box() holds, so un-coarsening this
     term cannot reopen a demand that criterion still enforces. A star's
     own h_max is therefore ratcheted once (via h_max_no_hii, for
     cell_need_rebuild_for_stars_pair) and separately re-evaluated fresh
     every regrid (via h_max_radiation, for
     cell_need_rebuild_for_radiation_pair): two accumulators serving two
     different criteria, not one unified quantity. */
  s->h_max_no_hii_hwm = fmaxf(s->h_max_no_hii_hwm, h_max_no_hii);
  const float h_max = fmaxf(s->h_max_no_hii_hwm, h_max_radiation);

  if (verbose) message("h_max is %.3e (cell_min=%.3e).", h_max, cell_min);

  *h_max_radiation_out = h_max_radiation;
  return h_max;
}

/**
 * @brief Compute the new putative cell dimensions from the current h_max.
 *
 * Without a zoom region the effective cell width is clamped between cell_min
 * and cell_max_width (the complement of Scheduler:min_top_level_cells), so
 * cdim never drops below that minimum. With a zoom region the zoom cell
 * size is not bounded from above here: zoom_need_regrid() decides what to do.
 * It only ever coarsens the zoom grid, so a zoom grid coarsened for a large
 * star radiation term stays coarse after that term shrinks.
 *
 * @param s The #space.
 * @param h_max The current h_max.
 * @param h_max_radiation The largest star radiation term.
 * @param cdim The new putative cell dimensions to populate.
 */
static void space_new_cdim_from_hmax(const struct space *s, const float h_max,
                                     const float h_max_radiation, int *cdim) {

  /* Get the right minimum cell size. */
  double cell_min;
  double dim[3];
  if (!s->with_zoom_region) {
    cell_min = s->cell_min;
    dim[0] = s->dim[0];
    dim[1] = s->dim[1];
    dim[2] = s->dim[2];
  } else {
    cell_min = s->zoom_props->cell_min;
    dim[0] = s->zoom_props->dim[0];
    dim[1] = s->zoom_props->dim[1];
    dim[2] = s->zoom_props->dim[2];
  }

  /* Compute the new putative cell dimensions. */
  const float h_max_floor = cell_min / kernel_gamma / space_stretch;
  const double search_radius =
      space_regrid_search_radius_for(s->h_max_no_hii_hwm, h_max_radiation);
  double cell_width;
  if (!s->with_zoom_region) {
    cell_width = space_regrid_cell_width_for(
        s->h_max_no_hii_hwm, h_max_radiation, cell_min, s->cell_max_width);
  } else {
    cell_width = fmax(search_radius, cell_min);
  }
  cdim[0] = (int)floor(dim[0] / cell_width);
  cdim[1] = (int)floor(dim[1] / cell_width);
  cdim[2] = (int)floor(dim[2] / cell_width);

  /* Check that we have at least 1 cell in each dimension */
  if (cdim[0] == 0 || cdim[1] == 0 || cdim[2] == 0) {
    error(
        "Top level cell dimension of size 0 detected (cdim = [%i %i "
        "%i])!\nThis usually indicates a problem with the initial smoothing "
        "lengths of the particles, e.g. a smoothing length that is comparable "
        "in size to the box size.",
        cdim[0], cdim[1], cdim[2]);
  }

  /* Check if we have enough cells for periodicity. The clamp above bounds
     the grid at cell_max_width, so cdim can no longer report this: test the
     search radius directly instead. The h_max > h_max_floor term keeps the
     test on real particle reach. h_max is floored at cell_min, which on a
     non-cubic box can exceed cell_max_width (cell_min derives from dmax,
     cell_max_width from dmin), and that floor alone must not be reported as
     a smoothing length too large for the box. Comparing against the float
     that seeded h_max is exact, where comparing the reconstructed width
     against cell_min is not. In the zoom case we check the background cdim
     instead. */
  if (s->periodic && !s->with_zoom_region && h_max > h_max_floor &&
      search_radius > s->cell_max_width) {
    error(
        "Must have at least Scheduler:min_top_level_cells cells in each "
        "spatial dimension when periodicity is switched on (h_max = %g, from "
        "an ordinary smoothing length of %g and a star radiation term "
        "(max of h_hii and a star's own h) of %g, gives a search radius of "
        "%g, but the coarsest top-level cell allowed is %g).\nThe bound is "
        "the shortest box side divided by Scheduler:min_top_level_cells, so "
        "raising Scheduler:max_top_level_cells does not help. This error is "
        "often caused by any of the followings:\n"
        " - too few particles to generate a sensible grid,\n"
        " - 'Scheduler:min_top_level_cells' is too large (it cannot go below "
        "3 when periodicity is switched on, in which case the box itself is "
        "too small for these smoothing lengths),\n"
        " - the (minimal) time-step is too large leading to particles with "
        "predicted smoothing lengths too large for the box size,\n"
        " - particles with velocities so large that they move by more than two "
        "box sizes per time-step.\n",
        h_max, s->h_max_no_hii_hwm, h_max_radiation, search_radius,
        s->cell_max_width);
  }
  if (s->periodic && s->with_zoom_region &&
      (s->cdim[0] < 3 || s->cdim[1] < 3 || s->cdim[2] < 3)) {
    error(
        "Must have at least 3 background cells in each spatial dimension "
        "when periodicity is switched on.\nThis error is often caused by "
        "any of the followings:\n"
        " - too few particles to generate a sensible grid,\n"
        " - the initial value of 'Scheduler:max_top_level_cells' is too "
        "small,\n"
        " - the (minimal) time-step is too large leading to particles with "
        "predicted smoothing lengths too large for the box size,\n"
        " - particles with velocities so large that they move by more than two "
        "box sizes per time-step.\n");
  }
}

/**
 * @brief Test whether we need a regrid.
 *
 * @param s The #space.
 * @param new_cdim The new putative cell dimensions.
 *
 * @return 1 if we need a regrid, 0 otherwise.
 */
static int space_need_regrid(const struct space *s, const int new_cdim[3]) {

  /* Any change triggers a regrid, not just a decrease: h_max_no_hii_hwm's
     ratchet guarantees that cdim can only come out larger (finer) than
     s->cdim because the star radiation term shrank, never because an
     ordinary smoothing length did. */
  return (new_cdim[0] != s->cdim[0] || new_cdim[1] != s->cdim[1] ||
          new_cdim[2] != s->cdim[2]);
}

#ifdef WITH_MPI
/**
 * @brief Prepare the new partition.
 *
 * Populates the old cdim, width and nodeIDs of the cells if we are about to
 * modify an existing cell grid.
 *
 * @param s The #space.
 * @param cdim The new putative cell dimensions.
 * @param oldwidth The old cell width.
 * @param oldcdim The old cell dimensions.
 * @param old_zoom_width The old zoom cell width.
 * @param old_zoom_cdim The old zoom cell dimensions.
 * @param old_zoom_lower The old zoom grid lower bounds.
 * @param oldnodeIDs The old node IDs.
 *
 * @return 1 if we are about to allocate new top-level cells without an existing
 *         one, 0 otherwise.
 */
static int space_prepare_new_partition(const struct space *s, const int cdim[3],
                                       double oldwidth[3], double oldcdim[3],
                                       double old_zoom_width[3],
                                       int old_zoom_cdim[3],
                                       double old_zoom_lower[3],
                                       int **oldnodeIDs) {
  /* Are we regridding? (We only want to trigger this code when we already
   * have cells defined: on the first call and on restart s->cells_top is
   * NULL and there is no live grid to capture.) */
  if (s->cells_top != NULL &&
      ((!s->with_zoom_region && space_need_regrid(s, cdim)) ||
       (s->with_zoom_region && zoom_need_regrid(s, cdim)))) {

    /* Capture state of current space. */
    oldcdim[0] = s->cdim[0];
    oldcdim[1] = s->cdim[1];
    oldcdim[2] = s->cdim[2];
    oldwidth[0] = s->width[0];
    oldwidth[1] = s->width[1];
    oldwidth[2] = s->width[2];

    if (s->with_zoom_region) {
      for (int k = 0; k < 3; k++) {
        old_zoom_width[k] = s->zoom_props->width[k];
        old_zoom_cdim[k] = s->zoom_props->cdim[k];
        old_zoom_lower[k] = s->zoom_props->region_lower_bounds[k];
      }
    }

    if ((*oldnodeIDs =
             (int *)swift_malloc("nodeIDs", sizeof(int) * s->nr_cells)) == NULL)
      error("Failed to allocate temporary nodeIDs.");

    for (int cid = 0; cid < s->nr_cells; cid++)
      (*oldnodeIDs)[cid] = s->cells_top[cid].nodeID;
  }

  /* Are we about to allocate new top level cells without a regrid?
   * Can happen when restarting the application. */
  return (s->cells_top == NULL && *oldnodeIDs == NULL);
}
#endif  // WITH_MPI

/**
 * @brief Prepare and allocate the top-level cell and pointer arrays.
 *
 * This function also frees the task arrays, sets the new cell dimensions and
 * cell counts on the space, and allocates the top level cells, multipoles and
 * indices of local cells.
 *
 * @param s The #space.
 * @param cdim The new cell dimensions.
 */
static void space_prepare_cells(struct space *s, const int cdim[3]) {
  /* Free the old cells, if they were allocated. */
  if (s->cells_top != NULL) {
    space_free_cells(s);
    swift_free("local_cells_with_tasks_top", s->local_cells_with_tasks_top);
    swift_free("local_cells_top", s->local_cells_top);
    swift_free("cells_with_particles_top", s->cells_with_particles_top);
    swift_free("local_cells_with_particles_top",
               s->local_cells_with_particles_top);
    swift_free("cells_top", s->cells_top);
    swift_free("cells_top_updated", s->cells_top_updated);
    swift_free("multipoles_top", s->multipoles_top);
  }

  /* Also free the task arrays, these will be regenerated and we can use the
   * memory while copying the particle arrays. */
  if (s->e != NULL) scheduler_free_tasks(&s->e->sched);

  /* When running a zoom we need to avoid overwriting what zoom_region_init has
   * already done. */
  if (!s->with_zoom_region) {

    /* Set the new cell dimensions. (In the zoom case this is done in
     * zoom_region_init) */
    for (int k = 0; k < 3; k++) {
      s->cdim[k] = cdim[k];
      s->width[k] = s->dim[k] / cdim[k];
      s->iwidth[k] = 1.0 / s->width[k];
    }

    /* Count the number of top level cells. (In the zoom case this is
     * calculated in zoom_prepare_cells)*/
    s->tot_cells = s->nr_cells = cdim[0] * cdim[1] * cdim[2];
  }
}

/**
 * @brief Allocate the top-level cells.
 *
 * This function also allocates the top-level cells, their multipoles, the
 * indices of local cells, the indices of local cells with tasks, the indices of
 * cells with particles, and the indices of local cells with particles. It also
 * sets the cells' locks after allocation.
 *
 * @param s The #space.
 */
void space_allocate_cells(struct space *s) {

  /* Allocate the top level cells array. */
  if (swift_memalign("cells_top", (void **)&s->cells_top, cell_align,
                     s->nr_cells * sizeof(struct cell)) != 0)
    error("Failed to allocate top-level cells.");
  bzero(s->cells_top, s->nr_cells * sizeof(struct cell));

  /* Allocate the multipoles for the top-level cells. */
  if (s->with_self_gravity) {
    if (swift_memalign("multipoles_top", (void **)&s->multipoles_top,
                       multipole_align,
                       s->nr_cells * sizeof(struct gravity_tensors)) != 0)
      error("Failed to allocate top-level multipoles.");
    bzero(s->multipoles_top, s->nr_cells * sizeof(struct gravity_tensors));
  }

  if (swift_memalign("cells_top_updated", (void **)&s->cells_top_updated,
                     cell_align, s->nr_cells * sizeof(char)) != 0)
    error("Failed to allocate top-level cells.");
  bzero(s->cells_top_updated, s->nr_cells * sizeof(char));

  /* Allocate the indices of local cells */
  if (swift_memalign("local_cells_top", (void **)&s->local_cells_top,
                     SWIFT_STRUCT_ALIGNMENT, s->nr_cells * sizeof(int)) != 0)
    error("Failed to allocate indices of local top-level cells.");
  bzero(s->local_cells_top, s->nr_cells * sizeof(int));

  /* Allocate the indices of local cells with tasks */
  if (swift_memalign("local_cells_with_tasks_top",
                     (void **)&s->local_cells_with_tasks_top,
                     SWIFT_STRUCT_ALIGNMENT, s->nr_cells * sizeof(int)) != 0)
    error("Failed to allocate indices of local top-level cells with tasks.");
  bzero(s->local_cells_with_tasks_top, s->nr_cells * sizeof(int));

  /* Allocate the indices of cells with particles */
  if (swift_memalign("cells_with_particles_top",
                     (void **)&s->cells_with_particles_top,
                     SWIFT_STRUCT_ALIGNMENT, s->nr_cells * sizeof(int)) != 0)
    error("Failed to allocate indices of top-level cells with particles.");
  bzero(s->cells_with_particles_top, s->nr_cells * sizeof(int));

  /* Allocate the indices of local cells with particles */
  if (swift_memalign("local_cells_with_particles_top",
                     (void **)&s->local_cells_with_particles_top,
                     SWIFT_STRUCT_ALIGNMENT, s->nr_cells * sizeof(int)) != 0)
    error(
        "Failed to allocate indices of local top-level cells with "
        "particles.");
  bzero(s->local_cells_with_particles_top, s->nr_cells * sizeof(int));

  /* Set the cells' locks */
  for (int k = 0; k < s->nr_cells; k++) {
    if (lock_init(&s->cells_top[k].hydro.lock) != 0)
      error("Failed to init spinlock for hydro.");
    if (lock_init(&s->cells_top[k].hydro.extra_sort_lock) != 0)
      error("Failed to init spinlock for hydro extra sort.");
    if (lock_init(&s->cells_top[k].grav.plock) != 0)
      error("Failed to init spinlock for gravity.");
    if (lock_init(&s->cells_top[k].grav.mlock) != 0)
      error("Failed to init spinlock for multipoles.");
    if (lock_init(&s->cells_top[k].grav.star_formation_lock) != 0)
      error("Failed to init spinlock for star formation (gpart).");
    if (lock_init(&s->cells_top[k].stars.lock) != 0)
      error("Failed to init spinlock for stars.");
    if (lock_init(&s->cells_top[k].sinks.lock) != 0)
      error("Failed to init spinlock for sinks.");
    if (lock_init(&s->cells_top[k].sinks.sink_formation_lock) != 0)
      error("Failed to init spinlock for sink formation.");
    if (lock_init(&s->cells_top[k].black_holes.lock) != 0)
      error("Failed to init spinlock for black holes.");
    if (lock_init(&s->cells_top[k].stars.star_formation_lock) != 0)
      error("Failed to init spinlock for star formation (spart).");
  }
}

/**
 * @brief Construct the top-level cells for a uniform box.
 *
 * @param s The #space.
 * @param ti_current The current time.
 * @param verbose Are we talking?
 */
static void uniform_construct_tl_cells(struct space *s,
                                       const integertime_t ti_current,
                                       const int verbose) {
  /* Get the minimum cell size. */
  const float dmin = min3(s->width[0], s->width[1], s->width[2]);

  /* Set the cell location and sizes. */
  for (int i = 0; i < s->cdim[0]; i++) {
    for (int j = 0; j < s->cdim[1]; j++) {
      for (int k = 0; k < s->cdim[2]; k++) {
        const size_t cid = cell_getid(s->cdim, i, j, k);
        struct cell *restrict c = &s->cells_top[cid];
        c->loc[0] = i * s->width[0];
        c->loc[1] = j * s->width[1];
        c->loc[2] = k * s->width[2];
        c->width[0] = s->width[0];
        c->width[1] = s->width[1];
        c->width[2] = s->width[2];
        c->dmin = dmin;
        c->h_min_allowed = c->dmin * 0.5 * (1. / kernel_gamma);
        c->h_max_allowed = c->dmin * (1. / kernel_gamma);
        c->depth = 0;
        c->split = 0;
        c->hydro.count = 0;
        c->grav.count = 0;
        c->stars.count = 0;
        c->sinks.count = 0;
        c->top = c;
        c->super = c;
        c->void_super = NULL;
        c->hydro.super = c;
        c->grav.super = c;
        c->hydro.ti_old_part = ti_current;
        c->grav.ti_old_part = ti_current;
        c->stars.ti_old_part = ti_current;
        c->sinks.ti_old_part = ti_current;
        c->black_holes.ti_old_part = ti_current;
        c->grav.ti_old_multipole = ti_current;

#ifdef WITH_MPI
        c->mpi.tag = -1;
        c->mpi.recv = NULL;
        c->mpi.send = NULL;
        c->mpi.pack = NULL;
        c->mpi.unpack = NULL;
#endif  // WITH_MPI
        if (s->with_self_gravity) c->grav.multipole = &s->multipoles_top[cid];
#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
        cell_assign_top_level_cell_index(c, s);
#endif
      }
    }
  }
}

#ifdef WITH_MPI
/**
 * @brief Partition the cells over the nodes.
 *
 * We either need to modify the existing partition or create one.
 *
 * NOTE: this will eventually house the logic to also call the zoom equivalent
 * of the partitioning functions.
 *
 * @param s The #space.
 * @param oldnodeIDs The old node IDs.
 * @param oldwidth The old cell width.
 * @param oldcdim The old cell dimensions.
 * @param old_zoom_width The old zoom cell width.
 * @param old_zoom_cdim The old zoom cell dimensions.
 * @param old_zoom_lower The old zoom grid lower bounds.
 * @param no_regrid Are we about to allocate new top-level cells without an
 *                  existing one?
 */
static void space_partition_cells(struct space *s, int *oldnodeIDs,
                                  double oldwidth[3], double oldcdim[3],
                                  const double old_zoom_width[3],
                                  const int old_zoom_cdim[3],
                                  const double old_zoom_lower[3],
                                  const int no_regrid) {
  if (oldnodeIDs != NULL) {
    /* We have changed the top-level cell dimension, so need to redistribute
     * cells around the nodes. We repartition using the old space node
     * positions as a grid to resample. */
    if (s->e->nodeID == 0)
      message(
          "Basic cell dimensions have increased - recalculating the "
          "global partition.");

    int partitioned;
    if (!s->with_zoom_region) {

      /* Resample the old uniform grid onto the new uniform grid. */
      partitioned = partition_space_to_space(oldwidth, oldcdim, oldnodeIDs, s);

    } else {

      /* Resample the old zoom and background grids onto their new grids. */
      const int old_bkg_cdim[3] = {oldcdim[0], oldcdim[1], oldcdim[2]};
      partitioned = zoom_partition_space_to_space(
          oldwidth, old_bkg_cdim, old_zoom_width, old_zoom_cdim, old_zoom_lower,
          oldnodeIDs, s);
    }

    if (!partitioned) {

      message("Failed to resample the old partition, using a fresh partition");
      struct partition initial_partition = {0};
#if defined(HAVE_PARMETIS) || defined(HAVE_METIS)
      initial_partition.type =
          s->with_zoom_region ? INITPART_VECTORIZE : INITPART_METIS_NOWEIGHT;
#else
      initial_partition.type = INITPART_VECTORIZE;
#endif
      partition_initial_partition(&initial_partition, s->e->nodeID,
                                  s->e->nr_nodes, s);
    }

    /* Void cells must be local on every rank. */
    if (s->with_zoom_region) zoom_partition_voids(s, s->e->nodeID);

    /* Re-distribute the particles to their new nodes. */
    engine_redistribute(s->e);

    /* Make the proxies. */
    engine_makeproxies(s->e);

    /* Finished with these. */
    swift_free("nodeIDs", oldnodeIDs);

  } else if (no_regrid && s->e != NULL) {
    /* If we have created the top-levels cells and not done an initial
     * partition (can happen when restarting), then the top-level cells
     * are not assigned to a node, we must do that and then associate the
     * particles with the cells. Note requires that
     * partition_store_celllist() was called once before, or just before
     * dumping the restart files.*/
    partition_restore_celllist(s, s->e->reparttype);

    /* Void cells must be local on every rank. */
    if (s->with_zoom_region) zoom_partition_voids(s, s->e->nodeID);

    /* Now re-distribute the particles, should just add to cells? */
    engine_redistribute(s->e);

    /* Make the proxies. */
    engine_makeproxies(s->e);
  }
}
#endif  // WITH_MPI

/**
 * @brief Re-build the top-level cell grid in a uniform box.
 *
 * @param s The #space.
 * @param verbose Print messages to stdout or not.
 */
void space_regrid(struct space *s, int verbose) {
  const ticks tic = getticks();
  const integertime_t ti_current = (s->e != NULL) ? s->e->ti_current : 0;

  /* When running a zoom region if this is our first regrid then we need to get
   * the zoom region geometry before moving on. Note that this is always
   * verbose regardless of global verbosity (but only on rank 0 in MPI land).
   * The geometry must exist before h_max is computed: the zoom cell_min and
   * the cap on the star radiation term both derive from it. */
  if (s->with_zoom_region && s->cells_top == NULL) {
    zoom_region_init(s, /*regridding=*/0, /*verbose=*/engine_rank == 0);
  }

  else if (s->with_zoom_region) {

    /* Otherwise, if we are running a zoom simulation but this is not our first
     * rodeo we need to update the extent of the zoom region and any shift we
     * might need to keep the zoom region centred on the same location. */
    /* NOTE: we could instead update the CoM and shift in drift tasks and
     * avoid this extra loop over all gparts but for now this is simpler
     * and **probably** not a big overhead. */
    zoom_get_region_dim_and_shift(s, verbose);
  }

  /* Get the current h_max. (In zoom land we only care about zoom cells.) */
  float h_max, h_max_radiation;
  if (!s->with_zoom_region) {
    h_max = space_get_current_hmax(
        s, s->local_cells_with_particles_top, s->nr_local_cells_with_particles,
        s->nr_cells, s->cell_min, space_radiation_cell_max_width(s),
        &h_max_radiation, verbose);
  } else {
    h_max = space_get_current_hmax(
        s, s->zoom_props->local_zoom_cells_with_particles_top,
        s->zoom_props->nr_local_zoom_cells_with_particles,
        s->zoom_props->nr_zoom_cells, s->zoom_props->cell_min,
        space_radiation_cell_max_width(s), &h_max_radiation, verbose);
  }

  /* Get the new putative cell dimensions. */
  int cdim[3];
  space_new_cdim_from_hmax(s, h_max, h_max_radiation, cdim);

#ifdef WITH_MPI
  /* In MPI-Land, changing the top-level cell size requires that the
   * global partition is recomputed and the particles redistributed.
   * Be prepared to do that. */
  double oldwidth[3] = {0., 0., 0.};
  double oldcdim[3] = {0., 0., 0.};
  double old_zoom_width[3] = {0., 0., 0.};
  int old_zoom_cdim[3] = {0, 0, 0};
  double old_zoom_lower[3] = {0., 0., 0.};
  int *oldnodeIDs = NULL;
  const int no_regrid =
      space_prepare_new_partition(s, cdim, oldwidth, oldcdim, old_zoom_width,
                                  old_zoom_cdim, old_zoom_lower, &oldnodeIDs);
#endif

  /* Do we need to re-build the upper-level cells? */
  if (s->cells_top == NULL ||
      (!s->with_zoom_region && space_need_regrid(s, cdim)) ||
      (s->with_zoom_region && zoom_need_regrid(s, cdim))) {

#ifdef SWIFT_DEBUG_CHECKS
    /* Be verbose about this. */
    if (!s->with_zoom_region) {
      message("(re)griding space cdim=(%d %d %d)", cdim[0], cdim[1], cdim[2]);
    } else {
      message("(re)griding space zoom_cdim=(%d %d %d)", cdim[0], cdim[1],
              cdim[2]);
    }
    fflush(stdout);
#endif

    /* Prepare the cell and pointer arrays. This will also free tasks and set
     * the cdim, width, iwidth and cell counts on the space. */
    space_prepare_cells(s, cdim);

    /* If running a zoom reigon we need to prepare the zoom region and
     * all the cell grids beyond the unform case. */
    if (s->with_zoom_region) {
      zoom_prepare_cells(s, cdim, verbose);
    }

    /* Allocate the cells. */
    space_allocate_cells(s);

    /* If running a zoom region we need to allocate the zoom specific arrays
     * too. */
    if (s->with_zoom_region) {
      zoom_allocate_cells(s);
    }

    /* Construct the top-level cells using the appropriate function. */
    if (!s->with_zoom_region) {
      uniform_construct_tl_cells(s, ti_current, verbose);
    } else {
      zoom_construct_tl_cells(s, ti_current, verbose);
    }

    /* Be verbose about the change. */
    if (verbose && !s->with_zoom_region)
      message("Set cell dimensions to [ %i %i %i ].", cdim[0], cdim[1],
              cdim[2]);

#ifdef WITH_MPI
    /* Partition the cells. */
    space_partition_cells(s, oldnodeIDs, oldwidth, oldcdim, old_zoom_width,
                          old_zoom_cdim, old_zoom_lower, no_regrid);
#endif

    /* When running a zoom we can regrid and change the zoom region geometry but
     * leave the number of cells the same. In this case the extras get left in
     * their old locations and we need to shift them to their new locations. */
    if (s->with_zoom_region && s->e != NULL) zoom_space_shift_extras(s);

  } /* re-build upper-level cells? */
  else { /* Otherwise, just clean up the cells. */

    /* Free the old sub-cells, if they were allocated, and reinitialise the top
     * level cells.  */
    space_free_cells(s);

#ifdef SWIFT_DEBUG_CHECKS
    /* Check the cell types counts against what we have now. */
    int nr_zoom_cells = 0;
    int nr_bkg_cells = 0;
    for (int k = 0; k < s->nr_cells; k++) {
      if (s->cells_top[k].type == cell_type_zoom) {
        nr_zoom_cells++;
      } else if (s->cells_top[k].type == cell_type_bkg) {
        nr_bkg_cells++;
      }
    }
    if (s->with_zoom_region && (nr_zoom_cells != s->zoom_props->nr_zoom_cells ||
                                nr_bkg_cells != s->zoom_props->nr_bkg_cells)) {
      error(
          "The number of zoom cells (%d) or background cells (%d) does not "
          "match the expected values (%d, %d).",
          nr_zoom_cells, nr_bkg_cells, s->zoom_props->nr_zoom_cells,
          s->zoom_props->nr_bkg_cells);
    }

#endif
  }

  /* When running with a zoom region we need to check we have a big enough mesh
   * for the zoom cells, both initially and if the cells have been modified.
   * NOTE: Sadly we have to wait to do this until the engine is attached to the
   * space before we can make this check without breaking the initialisation
   * order, or passing around extra information. Although annoying this just
   * means this error could be triggered after everything is set up instead of
   * during set up at the beginning of a run. */
  if (s->periodic && s->with_zoom_region && s->e != NULL &&
      s->dim[0] / s->e->gravity_properties->mesh_size >
          s->zoom_props->width[0]) {
    error(
        "Mesh too small given the size of top-level zoom cells (width= "
        "%.2f). Should be at least %d cells wide (Currently: %d).",
        s->zoom_props->width[0], (int)(s->dim[0] / s->zoom_props->width[0]),
        s->e->gravity_properties->mesh_size);
  }

  if (verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}
