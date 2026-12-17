/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2019 Stuart McAlpine (stuart.mcalpine@helsinki.fi)
 *               2024 Will J. Roper (w.roper@sussex.ac.uk)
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

/* Config header */
#include <config.h>

/* Standard includes */
#include <float.h>
#include <math.h>
#include <stdlib.h>

/* MPI headers */
#ifdef WITH_MPI
#include <mpi.h>
#endif

/* Local includes */
#include "active.h"
#include "cell.h"
#include "engine.h"
#include "multipole.h"
#include "multipole_accept.h"
#include "space.h"
#include "zoom.h"

#ifdef WITH_CSDS
#include "csds.h"
#endif

/**
 * @brief Find which background cells contain the zoom region.
 *
 * A void cell is a low resolution cell above the zoom region (or part
 * of it).
 *
 * A void cell is always in the cell grid directly above the zoom cells, i.e.
 * the background cell grid.
 *
 * @param s The space.
 * @param verbose Are we talking?
 */
void zoom_find_void_cells(struct space *s, const int verbose) {

  /* Get the zoom properties */
  struct zoom_region_properties *zoom_props = s->zoom_props;

  /* Get the cell pointers. */
  struct cell *cells = s->cells_top;

  /* Zero the void cell count. */
  zoom_props->nr_void_cells = 0;

  /* Get the offset and the number of cells we're dealing with. */
  int offset = zoom_props->bkg_cell_offset;
  int ncells = zoom_props->nr_bkg_cells;

  /* Allocate the indices of void cells */
  if (swift_memalign("void_cell_indices",
                     (void **)&s->zoom_props->void_cell_indices,
                     SWIFT_STRUCT_ALIGNMENT, ncells * sizeof(int)) != 0)
    error("Failed to allocate indices of local top-level background cells.");
  bzero(s->zoom_props->void_cell_indices, ncells * sizeof(int));

  /* Loop over the background cells and find cells containing
   * the void region. */
  for (int cid = offset; cid < offset + ncells; cid++) {

    /* Get the cell */
    struct cell *c = &cells[cid];

    /* Label this cell if it contains the zoom region. */
    if (zoom_cell_overlaps_zoom_region(c, s)) {
      c->subtype = cell_subtype_void;
      zoom_props->void_cell_indices[zoom_props->nr_void_cells++] = cid;
    }
  }

  if (verbose) message("Found %d void cells", zoom_props->nr_void_cells);

#ifdef SWIFT_DEBUG_CHECKS
  /* Check the void cells are in the right place. */
  for (int i = 0; i < zoom_props->nr_void_cells; i++) {
    const int cid = zoom_props->void_cell_indices[i];
    if (cid < offset || cid >= offset + ncells)
      error("Void cell index is out of range (cid=%d, offset=%d, ncells=%d)",
            cid, offset, ncells);
    if (zoom_cell_overlaps_zoom_region(&cells[cid], s) == 0)
      error("Void cell is not inside the zoom region (cid=%d)", cid);
  }

#ifdef WITH_MPI
  /* Check all ranks identify the same void cells. */

  int *void_flags = (int *)malloc(ncells * sizeof(int));
  int *void_flags_min = (int *)malloc(ncells * sizeof(int));
  int *void_flags_max = (int *)malloc(ncells * sizeof(int));
  if (void_flags == NULL || void_flags_min == NULL || void_flags_max == NULL)
    error("Failed to allocate void flag buffers.");

  /* Get the local void cells. */
  for (int i = 0; i < ncells; i++) {
    const struct cell *c = &cells[offset + i];
    void_flags[i] = (c->subtype == cell_subtype_void);
  }

  /* Collect the minimum flag value on each cell over all ranks. */
  int res = MPI_Allreduce(void_flags, void_flags_min, ncells, MPI_INT, MPI_MIN,
                          MPI_COMM_WORLD);
  if (res != MPI_SUCCESS) error("Failed to allreduce void flags (MIN).");

  /* Collect the maximum flag value on each cell over all ranks. */
  res = MPI_Allreduce(void_flags, void_flags_max, ncells, MPI_INT, MPI_MAX,
                      MPI_COMM_WORLD);
  if (res != MPI_SUCCESS) error("Failed to allreduce void flags (MAX).");

  /* Any difference between the minima and maxima means at least one rank has
   * classified the cell differently. */
  for (int i = 0; i < ncells; i++) {
    if (void_flags_min[i] != void_flags_max[i]) {
      error(
          "Disagreement on void-cell classification for background cell "
          "(cid=%d, local=%d, min=%d, max=%d)",
          offset + i, void_flags[i], void_flags_min[i], void_flags_max[i]);
    }
  }

  free(void_flags);
  free(void_flags_min);
  free(void_flags_max);
#endif
#endif
}

/**
 * @brief Find what background cells surround the zoom region.
 *
 * When interacting background cells and zoom TL cells, it helps to know
 * which background cells are within the mesh distance of the zoom region.
 * These cells are the cells which will interact via pair/grav or long_range
 * gravity tasks, and get tagged as "neighbour" cells.
 *
 * @param s The space.
 * @param verbose Are we talking?
 */
void zoom_find_neighbouring_cells(struct space *s, const int verbose) {

  /* Get the zoom properties */
  struct zoom_region_properties *zoom_props = s->zoom_props;

  /* Get the right cell cdim. */
  const int cdim[3] = {s->cdim[0], s->cdim[1], s->cdim[2]};
  const double iwidth[3] = {s->iwidth[0], s->iwidth[1], s->iwidth[2]};

  /* Get the cell pointers. */
  struct cell *cells = s->cells_top;

  /* Get the right offset and the number of cells we're dealing with. */
  const int offset = zoom_props->bkg_cell_offset;
  const int ncells = zoom_props->nr_bkg_cells;

  /* At this point we can only define neighbour cells by cell properties,
   * leaving the fancy gravity distance criterion for task creation later.
   * Here we just make sure all possible neighbour cells are flagged
   * as such. */

  /* Maximal distance any interaction can take place
   * before the mesh kicks in, rounded up to the next integer */
  const int delta_cells = ceil(zoom_props->neighbour_distance *
                               max3(iwidth[0], iwidth[1], iwidth[2])) +
                          1;

  /* Turn this into upper and lower bounds for loops */
  int delta_m = delta_cells;
  int delta_p = delta_cells;

  /* Special case where every cell is in range of every other one */
  if (delta_cells > cdim[0]) {
    delta_m = cdim[0];
    delta_p = cdim[0];
  }

  /* Let's be verbose about this choice */
  if (verbose)
    message(
        "Looking for neighbouring background cells up to %d background "
        "top-level "
        "cells away from the zoom region (delta_m=%d "
        "delta_p=%d)",
        delta_cells, delta_m, delta_p);

  /* Reset the count before rebuilding the neighbour-cell array. */
  zoom_props->nr_neighbour_cells = 0;

  /* Allocate the indices of neighbour background cells. */
  /* We don't know how many we will need at this point so have
   * to allocate assuming we will have all cells in range. */
  if (swift_memalign("neighbour_cells_top",
                     (void **)&s->zoom_props->neighbour_cells_top,
                     SWIFT_STRUCT_ALIGNMENT, ncells * sizeof(int)) != 0)
    error("Failed to allocate indices of local top-level background cells.");
  bzero(s->zoom_props->neighbour_cells_top, ncells * sizeof(int));

  /* Get a pointer to the neighbour cells index array. */
  int *neighbour_cells_top = s->zoom_props->neighbour_cells_top;

  /* Loop over background cells. We'll talk out delta_cells cells from any void
   * cells. */
  for (int i = 0; i < cdim[0]; i++) {
    for (int j = 0; j < cdim[1]; j++) {
      for (int k = 0; k < cdim[2]; k++) {

        /* Get this cell. */
        const size_t cid = cell_getid_offset(cdim, offset, i, j, k);
        struct cell *ci = &cells[cid];

        /* Skip non-void cells, we only want to walk out. */
        if (ci->subtype != cell_subtype_void) continue;

        /* Loop over every other cell within (Manhattan) range delta */
        for (int ii = i - delta_m; ii <= i + delta_p; ii++) {

          /* Escape beyond range */
          if (ii < 0 || ii >= cdim[0]) continue;

          for (int jj = j - delta_m; jj <= j + delta_p; jj++) {

            /* Escape beyond range */
            if (jj < 0 || jj >= cdim[1]) continue;

            for (int kk = k - delta_m; kk <= k + delta_p; kk++) {

              /* Escape beyond range */
              if (kk < 0 || kk >= cdim[2]) continue;

              /* Get this cell. */
              const int cjd = cell_getid_offset(cdim, offset, ii, jj, kk);
              struct cell *cj = &cells[cjd];

              /* Ensure this neighbour isn't a void cell or an already
               * counted neighbour. */
              if (cj->subtype != cell_subtype_void &&
                  cj->subtype != cell_subtype_neighbour) {

                /* Record that we've found a neighbour. */
                cj->subtype = cell_subtype_neighbour;
                neighbour_cells_top[zoom_props->nr_neighbour_cells++] = cjd;
              }
            } /* neighbour k loop */
          } /* neighbour j loop */
        } /* neighbour i loop */
      } /* k loop */
    } /* j loop */
  } /* i loop */

  if (verbose)
    message("%i cells neighbour the zoom region",
            zoom_props->nr_neighbour_cells);

#ifdef SWIFT_DEBUG_CHECKS
#ifdef WITH_MPI
  /* Check all ranks identify the same neighbouring cells. */

  int *neighbour_flags = (int *)malloc(ncells * sizeof(int));
  int *neighbour_flags_min = (int *)malloc(ncells * sizeof(int));
  int *neighbour_flags_max = (int *)malloc(ncells * sizeof(int));
  if (neighbour_flags == NULL || neighbour_flags_min == NULL ||
      neighbour_flags_max == NULL)
    error("Failed to allocate neighbour flag buffers.");

  /* Get the local neighbour cells. */
  for (int i = 0; i < ncells; i++) {
    const struct cell *c = &cells[offset + i];
    neighbour_flags[i] = (c->subtype == cell_subtype_neighbour);
  }

  /* Collect the minimum flag value on each cell over all ranks. */
  int res = MPI_Allreduce(neighbour_flags, neighbour_flags_min, ncells, MPI_INT,
                          MPI_MIN, MPI_COMM_WORLD);
  if (res != MPI_SUCCESS) error("Failed to allreduce neighbour flags (MIN).");

  /* Collect the maximum flag value on each cell over all ranks. */
  res = MPI_Allreduce(neighbour_flags, neighbour_flags_max, ncells, MPI_INT,
                      MPI_MAX, MPI_COMM_WORLD);
  if (res != MPI_SUCCESS) error("Failed to allreduce neighbour flags (MAX).");

  /* Any difference between the minima and maxima means at least one rank has
   * classified the cell differently. */
  for (int i = 0; i < ncells; i++) {
    if (neighbour_flags_min[i] != neighbour_flags_max[i]) {
      error(
          "Disagreement on neighbouring-cell classification for background "
          "cell (cid=%d, local=%d, min=%d, max=%d)",
          offset + i, neighbour_flags[i], neighbour_flags_min[i],
          neighbour_flags_max[i]);
    }
  }

  free(neighbour_flags);
  free(neighbour_flags_min);
  free(neighbour_flags_max);
#endif
#endif
}

/**
 * @brief Run through all cells and ensure they have the correct cell type and
 * width for their position in s->cells_top.
 *
 * @param s The space.
 */
void zoom_verify_cell_type(struct space *s) {
#ifdef SWIFT_DEBUG_CHECKS

  /* Get the cells array and cell properties */
  struct cell *cells = s->cells_top;
  const int bkg_cell_offset = s->zoom_props->bkg_cell_offset;
  const double *zoom_width = s->zoom_props->width;
  const double *width = s->width;

  /* Loop over all cells */
  for (int cid = 0; cid < s->nr_cells; cid++) {

    /* Check cell type */
    if (cid < bkg_cell_offset && cells[cid].type != cell_type_zoom)
      error(
          "Cell has the wrong cell type for it's array position (cid=%d, "
          "c->type=%s, "
          "s->zoom_props->bkg_cell_offset=%d)",
          cid, cellID_names[cells[cid].type], bkg_cell_offset);
    if (cid >= bkg_cell_offset && cells[cid].type == cell_type_zoom)
      error(
          "Cell has the wrong cell type for it's array position (cid=%d, "
          "c->type=%s, "
          "s->zoom_props->bkg_cell_offset=%d)",
          cid, cellID_names[cells[cid].type], bkg_cell_offset);

    /* Check cell widths */
    for (int i = 0; i < 3; i++) {
      if (cid < bkg_cell_offset && cells[cid].width[i] != zoom_width[i])
        error(
            "Cell has the wrong cell width for it's array position (cid=%d, "
            "c->type=%s, "
            "s->zoom_props->bkg_cell_offset=%d, c->width=[%f %f %f], "
            "s->zoom_props->width=[%f %f %f])",
            cid, cellID_names[cells[cid].type], bkg_cell_offset,
            cells[cid].width[0], cells[cid].width[1], cells[cid].width[2],
            s->zoom_props->width[0], s->zoom_props->width[1],
            s->zoom_props->width[2]);
      if (cid >= bkg_cell_offset && cells[cid].width[i] != width[i])
        error(
            "Cell has the wrong cell width for it's array position (cid=%d, "
            "c->type=%s, "
            "s->zoom_props->bkg_cell_offset=%d, c->width=[%f %f %f], "
            "s->zoom_props->width=[%f %f %f])",
            cid, cellID_names[cells[cid].type], bkg_cell_offset,
            cells[cid].width[0], cells[cid].width[1], cells[cid].width[2],
            s->zoom_props->width[0], s->zoom_props->width[1],
            s->zoom_props->width[2]);
    }
  }

  /* Check the background and zoom cells align. */
  int found_bkg_zoomi_low = 0;
  int found_bkg_zoomj_low = 0;
  int found_bkg_zoomk_low = 0;
  int found_bkg_zoomi_up = 0;
  int found_bkg_zoomj_up = 0;
  int found_bkg_zoomk_up = 0;
  const double tol = 0.001 * s->width[0];
  for (int i = 0; i < s->cdim[0]; i++) {
    for (int j = 0; j < s->cdim[1]; j++) {
      for (int k = 0; k < s->cdim[2]; k++) {

        /* Define the cell position. */
        const double pos[3] = {s->width[0] * i, s->width[1] * j,
                               s->width[2] * k};

        /* Test the lower boundary. */
        if (fabs(pos[0] - s->zoom_props->region_lower_bounds[0]) < tol)
          found_bkg_zoomi_low = 1;
        if (fabs(pos[1] - s->zoom_props->region_lower_bounds[1]) < tol)
          found_bkg_zoomj_low = 1;
        if (fabs(pos[2] - s->zoom_props->region_lower_bounds[2]) < tol)
          found_bkg_zoomk_low = 1;

        /* Test the upper boundary. */
        if (fabs(pos[0] - s->zoom_props->region_upper_bounds[0]) < tol)
          found_bkg_zoomi_up = 1;
        if (fabs(pos[1] - s->zoom_props->region_upper_bounds[1]) < tol)
          found_bkg_zoomj_up = 1;
        if (fabs(pos[2] - s->zoom_props->region_upper_bounds[2]) < tol)
          found_bkg_zoomk_up = 1;
      }
    }
  }
  /* Did we find the boundaries?. */
  if (!found_bkg_zoomi_low || !found_bkg_zoomj_low || !found_bkg_zoomk_low ||
      !found_bkg_zoomi_up || !found_bkg_zoomj_up || !found_bkg_zoomk_up)
    error("The background cell and zoom region edges don't match!");
#else
  error("zoom_verify_cell_type() called without SWIFT_DEBUG_CHECKS defined");
#endif
}

/**
 * @brief Build the TL cells, with a zoom region.
 *
 * This replaces the loop in space_regrid when running with a zoom region. It
 * constructs all zoom and background cells and sets their initial values.
 *
 * Zoom cells occupy the first cells in the cells array, followed by background
 * cells.
 *
 * @param s The space.
 * @param ti_current The current time.
 * @param verbose Are we talking?
 */
void zoom_construct_tl_cells(struct space *s, const integertime_t ti_current,
                             int verbose) {

  const ticks tic = getticks();

  /* Get the zoom properties */
  struct zoom_region_properties *zoom_props = s->zoom_props;

  /* Get some zoom region properties */
  const float dmin_zoom =
      min3(zoom_props->width[0], zoom_props->width[1], zoom_props->width[2]);
  const int bkg_cell_offset = zoom_props->bkg_cell_offset;
  const double zoom_bounds[3] = {zoom_props->region_lower_bounds[0],
                                 zoom_props->region_lower_bounds[1],
                                 zoom_props->region_lower_bounds[2]};

  /* Loop over zoom cells and set locations and initial values */
  for (int i = 0; i < zoom_props->cdim[0]; i++) {
    for (int j = 0; j < zoom_props->cdim[1]; j++) {
      for (int k = 0; k < zoom_props->cdim[2]; k++) {
        const size_t cid = cell_getid(zoom_props->cdim, i, j, k);

        /* Create the zoom cell and it's multipoles */
        struct cell *c = &s->cells_top[cid];
        c->loc[0] = (i * zoom_props->width[0]) + zoom_bounds[0];
        c->loc[1] = (j * zoom_props->width[1]) + zoom_bounds[1];
        c->loc[2] = (k * zoom_props->width[2]) + zoom_bounds[2];
        c->width[0] = zoom_props->width[0];
        c->width[1] = zoom_props->width[1];
        c->width[2] = zoom_props->width[2];
        if (s->with_self_gravity) c->grav.multipole = &s->multipoles_top[cid];
        c->type = cell_type_zoom;
        c->subtype = cell_subtype_regular;
        c->dmin = dmin_zoom;
        c->h_min_allowed =
            c->dmin * 0.5 * (1. / kernel_gamma); /* Only zoom cells do hydro */
        c->h_max_allowed =
            c->dmin * (1. / kernel_gamma); /* Only zoom cells do hydro */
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
#endif
#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
        cell_assign_top_level_cell_index(c, s);
#endif
      }
    }
  }

  /* Attach zoom cells to their cell array (they are the first cells in
   * cells_top so nothing fancy needed here). */
  zoom_props->zoom_cells_top = s->cells_top;

  if (verbose)
    message("Set zoom cell dimensions to [ %i %i %i ].", zoom_props->cdim[0],
            zoom_props->cdim[1], zoom_props->cdim[2]);

  /* Get the minimum cell size. */
  const double dmin = min3(s->width[0], s->width[1], s->width[2]);

  /* Loop over background cells and set locations and initial values */
  for (int i = 0; i < s->cdim[0]; i++) {
    for (int j = 0; j < s->cdim[1]; j++) {
      for (int k = 0; k < s->cdim[2]; k++) {
        const size_t cid = cell_getid_offset(s->cdim, bkg_cell_offset, i, j, k);

        /* Background top level cells. */
        struct cell *c = &s->cells_top[cid];
        c->loc[0] = i * s->width[0];
        c->loc[1] = j * s->width[1];
        c->loc[2] = k * s->width[2];
        c->width[0] = s->width[0];
        c->width[1] = s->width[1];
        c->width[2] = s->width[2];
        c->dmin = dmin;
        if (s->with_self_gravity) c->grav.multipole = &s->multipoles_top[cid];
        c->type = cell_type_bkg;
        c->subtype = cell_subtype_regular;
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
#endif
#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
        cell_assign_top_level_cell_index(c, s);
#endif
      }
    }
  }

  /* Attach background cells to their cell array. */
  zoom_props->bkg_cells_top = &s->cells_top[bkg_cell_offset];

  if (verbose)
    message("Set background cell dimensions to [ %i %i %i ].", s->cdim[0],
            s->cdim[1], s->cdim[2]);

  /* Now find and label what cells contain the zoom region. */
  zoom_find_void_cells(s, verbose);

  /* Find neighbours of the zoom region (cells within the distance past which
   * the gravity mesh takes over). */
  zoom_find_neighbouring_cells(s, verbose);

#ifdef SWIFT_DEBUG_CHECKS
  /* Lets check all the cells are in the right place with the correct widths */
  zoom_verify_cell_type(s);
#endif

  if (verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}

/**
 * @brief Collect the timestep from the zoom region to the void level.
 *
 * This will recurse to the void leaves and grab the timestep from the zoom
 * cells, populating the void cell tree as it goes.
 *
 * @param c The #cell.
 */
static void zoom_void_timestep_collect_recursive(struct cell *c) {

  /* Define the timestep info we'll be collecting. */
  integertime_t ti_hydro_end_min = max_nr_timesteps, ti_hydro_beg_max = 0;
  integertime_t ti_rt_end_min = max_nr_timesteps, ti_rt_beg_max = 0;
  integertime_t ti_grav_end_min = max_nr_timesteps, ti_grav_beg_max = 0;
  integertime_t ti_stars_end_min = max_nr_timesteps, ti_stars_beg_max = 0;
  integertime_t ti_black_holes_end_min = max_nr_timesteps,
                ti_black_holes_beg_max = 0;
  integertime_t ti_sinks_end_min = max_nr_timesteps, ti_sinks_beg_max = 0;

#ifdef SWIFT_DEBUG_CHECKS
  /* Ensure we have the right kind of cell. */
  if (c->subtype != cell_subtype_void) {
    error(
        "Trying to update timesteps on cell which isn't a void cell! "
        "(c->type=%s, c->subtype=%s)",
        cellID_names[c->type], subcellID_names[c->subtype]);
  }
#endif

  /* Collect the values from the progeny. */
  for (int k = 0; k < 8; k++) {
    struct cell *cp = c->progeny[k];
    if (cp != NULL) {

      /* Recurse, if we're still in the void cell tree. */
      if (cp->subtype == cell_subtype_void) {
        zoom_void_timestep_collect_recursive(cp);
      }

      /* Foreign and empty zoom cells have no local timestep information. */
      else if (cp->nodeID != engine_rank || cell_is_empty(cp)) {
        continue;
      }

      /* And update */
      ti_hydro_end_min = min(ti_hydro_end_min, cp->hydro.ti_end_min);
      ti_hydro_beg_max = max(ti_hydro_beg_max, cp->hydro.ti_beg_max);
      ti_rt_end_min = min(cp->rt.ti_rt_end_min, ti_rt_end_min);
      ti_rt_beg_max = max(cp->rt.ti_rt_beg_max, ti_rt_beg_max);
      ti_grav_end_min = min(ti_grav_end_min, cp->grav.ti_end_min);
      ti_grav_beg_max = max(ti_grav_beg_max, cp->grav.ti_beg_max);
      ti_stars_end_min = min(ti_stars_end_min, cp->stars.ti_end_min);
      ti_stars_beg_max = max(ti_stars_beg_max, cp->stars.ti_beg_max);
      ti_black_holes_end_min =
          min(ti_black_holes_end_min, cp->black_holes.ti_end_min);
      ti_black_holes_beg_max =
          max(ti_black_holes_beg_max, cp->black_holes.ti_beg_max);
      ti_sinks_end_min = min(ti_sinks_end_min, cp->sinks.ti_end_min);
      ti_sinks_beg_max = max(ti_sinks_beg_max, cp->sinks.ti_beg_max);
    }
  }

  /* Store the collected values in the cell. */
  c->hydro.ti_end_min = ti_hydro_end_min;
  c->hydro.ti_beg_max = ti_hydro_beg_max;
  c->rt.ti_rt_end_min = ti_rt_end_min;
  c->rt.ti_rt_beg_max = ti_rt_beg_max;
  c->grav.ti_end_min = ti_grav_end_min;
  c->grav.ti_beg_max = ti_grav_beg_max;
  c->stars.ti_end_min = ti_stars_end_min;
  c->stars.ti_beg_max = ti_stars_beg_max;
  c->black_holes.ti_end_min = ti_black_holes_end_min;
  c->black_holes.ti_beg_max = ti_black_holes_beg_max;
  c->sinks.ti_end_min = ti_sinks_end_min;
  c->sinks.ti_beg_max = ti_sinks_beg_max;
}

/**
 * @brief Collect the timestep from the zoom region to the void level.
 *
 * @param e The engine.
 */
void zoom_void_timestep_collect(struct engine *e) {

  ticks tic = getticks();

  /* Get the space and void cells. */
  struct space *s = e->s;
  struct zoom_region_properties *zoom_props = s->zoom_props;
  const int nr_void_cells = zoom_props->nr_void_cells;
  const int *void_cell_indices = zoom_props->void_cell_indices;

  /* Loop over all void cells and collect the timesteps. */
  for (int i = 0; i < nr_void_cells; i++) {
    struct cell *c = &s->cells_top[void_cell_indices[i]];
    zoom_void_timestep_collect_recursive(c);
  }

  if (e->verbose)
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
}

/**
 * @brief Set the void_super pointer for all zoom cells.
 *
 * This function will also identify any zoom cells with no super level
 * because the gravity is handled in the void cells/mesh, and make the top
 * level cell the super for these cells (assuming they have particles).
 *
 * @param c The cell to set the void super for.
 * @param super The super level cell, if we've found it yet.
 */
static void zoom_cell_set_void_super(struct cell *c) {

  /* Extract the void super. */
  struct cell *void_super = c->top->void_parent->super;

  /* No void super? No problem, we're done. */
  if (void_super == NULL) {
    return;
  }

  /* Set the void super. */
  c->void_super = void_super;

  /* Recurse to progeny. */
  for (int k = 0; k < 8; k++) {
    if (c->progeny[k] != NULL) {
      zoom_cell_set_void_super(c->progeny[k]);
    }
  }
}

/**
 * @brief Set the void_super pointer for all zoom cells.
 *
 * This function will also identify any zoom cells with no super level
 * because the gravity is handled in the void cells/mesh, and make the top
 * level cell the super for these cells (assuming they have particles).
 *
 * @param c The cell to set the void super for.
 * @param super The super level cell, if we've found it yet.
 */
void zoom_cell_set_void_super_mapper(void *map_data, int num_elements,
                                     void *extra_data) {
  const struct engine *e = (const struct engine *)extra_data;

  /* Nothing to do without gravity. */
  if (!(e->policy & engine_policy_self_gravity) ||
      (e->policy & engine_policy_external_gravity)) {
    return;
  }

  /* Loop over the zoom cells we have been handed and set the void super. */
  for (int ind = 0; ind < num_elements; ind++) {
    struct cell *zoom_c = &((struct cell *)map_data)[ind];

    /* Skip parentless zoom cells (these are truly empty). */
    if (zoom_c->void_parent == NULL) continue;

    /* If we aren't doing gravity we have nothing to do. */
    zoom_cell_set_void_super(zoom_c);
  }
}

/**
 * @brief Recursively check mesh interactions for zoom pair interactions.
 *
 * This function mirrors the logic in
 * zoom_scheduler_splittask_gravity_void_pair, recursing through the void cell
 * hierarchy and then using the normal pair recursive function once we reach
 * non-void cells.
 *
 * @param ci The current #cell from the hierarchy being processed.
 * @param cj The current #cell being paired with.
 * @param e The #engine.
 * @return 1 if a rebuild is needed, 0 otherwise.
 */
static int zoom_cell_check_grav_mesh_pairs_pair_recursive(struct cell *ci,
                                                          struct cell *cj,
                                                          struct engine *e) {

#ifdef SWIFT_DEBUG_CHECKS
  if (!e->s->with_zoom_region) {
    error(
        "This function should only be called when running a zoom simulation.");
  }
#endif

  /* If neither cell is a void cell, use the normal pair recursive function */
  if (ci->subtype != cell_subtype_void && cj->subtype != cell_subtype_void) {
    return cell_check_grav_mesh_pairs_recursive(ci, cj, e);
  }

  struct space *s = e->s;

  /* Loop over progeny pairs, mirroring
   * zoom_scheduler_splittask_gravity_void_pair */
  for (int i = 0; i < 8; i++) {
    struct cell *cpi = ci->progeny[i];

    /* Skip NULL progeny */
    if (cpi == NULL) continue;

    /* Skip void progeny that do not contain any zoom cells. This mirrors
     * zoom_scheduler_splittask_gravity_void_pair(). */
    if (cpi->subtype == cell_subtype_void && !cpi->contains_zoom_cells)
      continue;

    /* Skip empty progeny */
    if (cell_is_empty_mpole(cpi)) continue;

    for (int j = 0; j < 8; j++) {
      struct cell *cpj = cj->progeny[j];

      /* Skip NULL progeny */
      if (cpj == NULL) continue;

      /* Skip void progeny that do not contain any zoom cells. This mirrors
       * zoom_scheduler_splittask_gravity_void_pair(). */
      if (cpj->subtype == cell_subtype_void && !cpj->contains_zoom_cells)
        continue;

      /* Skip leaf neighbours interacting with non-useful void cells. */
      if (!ci->split && cpj->subtype == cell_subtype_void) continue;

      /* Skip empty progeny */
      if (cell_is_empty_mpole(cpj)) continue;

      /* Skip entirely foreign pairs. */
      if (cpi->nodeID != engine_rank && cpj->nodeID != engine_rank) continue;

      /* Zoom <-> zoom pairs are checked by the zoom cells themselves. */
      if (cpi->type == cell_type_zoom && cpj->type == cell_type_zoom) continue;

      /* Can we use the mesh for this pair? */
      if (cell_can_use_mesh(e, cpi, cpj)) {

        /* Atomically drift the multipole in ci if needs be. */
        lock_lock(&cpi->grav.mlock);
        if (cpi->grav.ti_old_multipole < e->ti_current)
          cell_drift_multipole(cpi, e);
        if (lock_unlock(&cpi->grav.mlock) != 0)
          error("Impossible to unlock m-pole");

        /* Atomically drift the multipole in cj if needs be. */
        lock_lock(&cpj->grav.mlock);
        if (cpj->grav.ti_old_multipole < e->ti_current)
          cell_drift_multipole(cpj, e);
        if (lock_unlock(&cpj->grav.mlock) != 0)
          error("Impossible to unlock m-pole");

        /* Check if we can no longer use the mesh */
        if (cell_cant_use_mesh_anymore(e, cpi, cpj)) {
          atomic_inc(&e->forcerebuild);
          return 1;
        }
        /* Mesh still valid, continue */
        continue;
      }

      /* Can we use M-M for this pair? */
      if (cell_can_use_pair_mm(cpi, cpj, e, s, /*use_rebuild_data=*/1,
                               /*is_tree_walk=*/1,
                               /*periodic boundaries*/ s->periodic,
                               /*use_mesh*/ s->periodic)) {
        /* M-M task handles this, skip */
        continue;
      }

      /* Recurse to find more mesh interactions */
      if (zoom_cell_check_grav_mesh_pairs_pair_recursive(cpi, cpj, e)) {
        return 1;
      }
    }
  }

  return 0;
}

/**
 * @brief Recursively check mesh interactions for zoom self interactions.
 *
 * This function mirrors the logic in
 * zoom_scheduler_splittask_gravity_void_self, recursing through the void cell
 * hierarchy and then using the normal self recursive function once we reach
 * non-void cells.
 *
 * @param ci The current #cell from the hierarchy being processed.
 * @param e The #engine.
 * @return 1 if a rebuild is needed, 0 otherwise.
 */
static int zoom_cell_check_grav_mesh_pairs_self_recursive(struct cell *ci,
                                                          struct engine *e) {

#ifdef SWIFT_DEBUG_CHECKS
  if (!e->s->with_zoom_region) {
    error(
        "This function should only be called when running a zoom simulation.");
  }
#endif

  /* If not a void cell, use the normal self recursive function */
  if (ci->subtype != cell_subtype_void) {
    return cell_check_grav_mesh_pairs_recursive(ci, NULL, e);
  }

  /* Loop over progeny for self interactions */
  for (int k = 0; k < 8; k++) {
    if (ci->progeny[k] == NULL) continue;

    struct cell *cp = ci->progeny[k];

    /* Skip void progeny that do not contain any zoom cells. */
    if (cp->subtype == cell_subtype_void && !cp->contains_zoom_cells) continue;

    /* Skip empty progeny */
    if (cell_is_empty_mpole(cp)) continue;

    /* Zoom cells check their own self interactions. */
    if (cp->type == cell_type_zoom) continue;

    if (zoom_cell_check_grav_mesh_pairs_self_recursive(cp, e)) {
      return 1;
    }
  }

  /* Now handle pair interactions between progeny */
  for (int j = 0; j < 8; j++) {
    if (ci->progeny[j] == NULL) continue;

    /* Skip void progeny that do not contain any zoom cells. */
    if (ci->progeny[j]->subtype == cell_subtype_void &&
        !ci->progeny[j]->contains_zoom_cells)
      continue;

    /* Skip empty non-void progeny. */
    if (ci->progeny[j]->subtype != cell_subtype_void &&
        ci->progeny[j]->grav.count == 0)
      continue;

    struct cell *cpj = ci->progeny[j];

    for (int k = j + 1; k < 8; k++) {
      if (ci->progeny[k] == NULL) continue;

      /* Skip void progeny that do not contain any zoom cells. */
      if (ci->progeny[k]->subtype == cell_subtype_void &&
          !ci->progeny[k]->contains_zoom_cells)
        continue;

      /* Skip empty progeny */
      if (cell_is_empty_mpole(ci->progeny[k])) continue;

      struct cell *cpk = ci->progeny[k];

      /* Zoom <-> zoom pairs are checked by the zoom cells themselves. */
      if (cpj->type == cell_type_zoom && cpk->type == cell_type_zoom) continue;

      /* Can we use the mesh for this pair? */
      if (cell_can_use_mesh(e, cpj, cpk)) {

        /* Atomically drift the multipole in cj if needs be. */
        lock_lock(&cpj->grav.mlock);
        if (cpj->grav.ti_old_multipole < e->ti_current)
          cell_drift_multipole(cpj, e);
        if (lock_unlock(&cpj->grav.mlock) != 0)
          error("Impossible to unlock m-pole");

        /* Atomically drift the multipole in cj if needs be. */
        lock_lock(&cpk->grav.mlock);
        if (cpk->grav.ti_old_multipole < e->ti_current)
          cell_drift_multipole(cpk, e);
        if (lock_unlock(&cpk->grav.mlock) != 0)
          error("Impossible to unlock m-pole");

        /* Check if we can no longer use the mesh */
        if (cell_cant_use_mesh_anymore(e, cpj, cpk)) {
          atomic_inc(&e->forcerebuild);
          return 1;
        }
        /* Mesh still valid, continue */
        continue;
      }

      /* Otherwise recurse as a pair interaction */
      if (zoom_cell_check_grav_mesh_pairs_pair_recursive(cpj, cpk, e)) {
        return 1;
      }
    }
  }

  return 0;
}

/**
 * @brief Check all gravity pairs that would use mesh gravity in zoom
 * simulations.
 *
 * This function mirrors the zoom task creation and splitting logic to check
 * if any mesh gravity interactions can no longer use the mesh due to particle
 * motion. This version handles void cells and the zoom cell hierarchy.
 *
 * @param c The top-level #cell (void or background cell).
 * @param e The #engine.
 */
void zoom_cell_check_grav_mesh_pairs(struct cell *c, struct engine *e) {

#ifdef SWIFT_DEBUG_CHECKS
  if (!e->s->with_zoom_region) {
    error(
        "This function should only be called when running a zoom simulation.");
  }
#endif

  struct space *s = e->s;
  struct cell *bkg_cells = s->zoom_props->bkg_cells_top;

  /* Skip cells without gravity particles */
  if (cell_is_empty_mpole(c)) return;

  /* Skip void cells that do not contain any zoom cells. */
  if (c->subtype == cell_subtype_void && !c->contains_zoom_cells) return;

  /* Early exit if not using mesh */
  if (!s->periodic) {
    return;
  }

  /* Early exit if forcerebuild already set */
  if (e->forcerebuild) {
    return;
  }

  /* Zoom cells check their own self and zoom <-> zoom pairs on the zoom grid
   * (the void cells stop at the zoom cells). */
  if (c->type == cell_type_zoom) {
    const struct zoom_region_properties *zoom_props = s->zoom_props;

    /* Same search range as engine_gravity_get_P2P_search_delta() but in zoom
     * cells, clamped so that each zoom cell is visited once. */
    const float distance = min(
        gravity_M2L_min_accept_distance(
            e->gravity_properties, sqrtf(3) * zoom_props->width[0],
            s->max_softening, s->min_a_grav, s->max_mpole_power, s->periodic),
        (float)e->mesh->r_cut_max);
    const int delta =
        max((int)(sqrt(3) * distance / zoom_props->width[0]) + 1, 2);
    const int zcdim = zoom_props->cdim[0];
    const int delta_m = delta >= zcdim / 2 ? zcdim / 2 : delta;
    const int delta_p = delta >= zcdim / 2 ? (zcdim - 1) / 2 : delta;

    cell_check_grav_mesh_pairs_grid(c, e, zoom_props->zoom_cells_top,
                                    zoom_props->cdim, delta_m, delta_p);
    return;
  }

  /* Check self-interaction. If it returns true (forcerebuild set), we don't
   * need to check any pairs. */
  if (zoom_cell_check_grav_mesh_pairs_self_recursive(c, e)) {
    message("Self interaction triggers a rebuild due to mesh pair failure.");
    return;
  }

  const int cdim[3] = {s->cdim[0], s->cdim[1], s->cdim[2]};

  /* Check the same range used to create the gravity pair tasks. */
#ifdef SWIFT_DEBUG_CHECKS
  if (s->grav_P2P_search_delta_m == 0)
    error("Gravity pair search range has not been set");
#endif
  const int delta_m = s->grav_P2P_search_delta_m;
  const int delta_p = s->grav_P2P_search_delta_p;

  /* Get this cell's position in the background grid. */
  const int cid = c - bkg_cells;
  const int i = cid / (cdim[1] * cdim[2]);
  const int j = (cid / cdim[2]) % cdim[1];
  const int k = cid % cdim[2];

  /* Loop over background cells that could have had a gravity pair task. */
  for (int ii = i - delta_m; ii <= i + delta_p; ii++) {
    for (int jj = j - delta_m; jj <= j + delta_p; jj++) {
      for (int kk = k - delta_m; kk <= k + delta_p; kk++) {

        /* Apply periodic boundary conditions. */
        const int iii = (ii + cdim[0]) % cdim[0];
        const int jjj = (jj + cdim[1]) % cdim[1];
        const int kkk = (kk + cdim[2]) % cdim[2];

        struct cell *cj = &bkg_cells[cell_getid(cdim, iii, jjj, kkk)];

        /* Avoid self contributions (already handled above). */
        if (c == cj) continue;

        /* Skip pairs that would not have been created on this rank. */
        if (c->nodeID != engine_rank && cj->nodeID != engine_rank) continue;

        /* Skip void cells that do not contain any zoom cells. */
        if (cj->subtype == cell_subtype_void && !cj->contains_zoom_cells)
          continue;

        /* Skip empty cells. */
        if (cell_is_empty_mpole(cj)) continue;

        /* Can we use the mesh for this top-level pair? */
        if (cell_can_use_mesh(e, c, cj)) {

          /* Atomically drift the multipole in c if needs be. */
          lock_lock(&c->grav.mlock);
          if (c->grav.ti_old_multipole < e->ti_current)
            cell_drift_multipole(c, e);
          if (lock_unlock(&c->grav.mlock) != 0)
            error("Impossible to unlock m-pole");

          /* Atomically drift the multipole in cj if needs be. */
          lock_lock(&cj->grav.mlock);
          if (cj->grav.ti_old_multipole < e->ti_current)
            cell_drift_multipole(cj, e);
          if (lock_unlock(&cj->grav.mlock) != 0)
            error("Impossible to unlock m-pole");

          /* Check if we can no longer use the mesh. */
          if (cell_cant_use_mesh_anymore(e, c, cj)) {
            atomic_inc(&e->forcerebuild);
            message(
                "Top-level pair interaction triggers a rebuild due to mesh "
                "pair failure");
            return;
          }
          continue;
        }

        /* Can we use M-M for this top-level pair? */
        if (cell_can_use_pair_mm(c, cj, e, s, /*use_rebuild_data=*/1,
                                 /*is_tree_walk=*/0,
                                 /*periodic boundaries*/ s->periodic,
                                 /*use_mesh*/ s->periodic)) {
          continue;
        }

        /* Check mesh interactions introduced by splitting the void task. */
        if (zoom_cell_check_grav_mesh_pairs_pair_recursive(c, cj, e)) {
          message(
              "Pair interaction triggers a rebuild due to mesh pair failure");
          return;
        }
      }
    }
  }
}

/**
 * @brief Has a particle wandered out of the zoom region?
 *
 * @param s The #space.
 * @param x The position of the particle.
 *
 * @return 1 if the particle is outside the zoom region, 0 otherwise.
 */
static int zoom_is_wanderer(const struct space *s, const double x[3]) {

  /* Get the zoom region bounds. */
  const double *lower = s->zoom_props->region_lower_bounds;
  const double *upper = s->zoom_props->region_upper_bounds;

  /* Outside along any axis? */
  for (int i = 0; i < 3; i++) {
    if (x[i] < lower[i] || x[i] > upper[i]) return 1;
  }

  return 0;
}

/**
 * @brief Turn the #gpart left behind by a wanderer into background dark
 * matter.
 *
 * Wanderers are outside the zoom region so they are background particles now.
 * Crucially this also means they no longer count towards the extent of the
 * high resolution particles, otherwise a few fast moving escapees would drag
 * the zoom region out with them every time we regrid.
 *
 * Note that once converted to background their softening will be updated at
 * the next drift to follow the usual background convention, i.e.
 * Gravity:softening_ratio_background times the mean inter-particle separation
 * for their mass, (m / rho_mean)^(1/3).
 *
 * @param s The #space.
 * @param gp The #gpart the wanderer has become.
 * @param type_name The name of the particle type we converted (for the
 * warning).
 */
static void zoom_wanderer_to_background(struct space *s, struct gpart *gp,
                                        const char *type_name) {

  /* It's background dark matter now. */
  gp->type = swift_type_dark_matter_background;

  /* Increment the number of wanderers */
  atomic_inc(&s->zoom_props->nr_wanderers);

  /* Count it so the engine can update the global background count */
  atomic_inc(&s->zoom_props->bkg_converted_since_rebuild);

  warning(
      "%s %lld converted to background dark matter after leaving the zoom "
      "region.",
      type_name, gp->id_or_neg_offset);
}

/**
 * @brief Convert a high resolution dark matter #gpart to background dark
 * matter if it has left the zoom region.
 *
 * Unlike the baryons there is nothing to convert, the particle just changes
 * type. Only the thread drifting the particle's cell touches it so no lock is
 * needed.
 *
 * @param e The #engine.
 * @param gp The #gpart to check.
 */
void zoom_check_gpart_wanderer(const struct engine *e, struct gpart *gp) {

  /* Only high resolution dark matter, baryon gparts are handled with their
   * baryon. */
  if (gp->type != swift_type_dark_matter) return;

  /* Still in the zoom region? Then nothing to do. */
  if (!zoom_is_wanderer(e->s, gp->x)) return;

  zoom_wanderer_to_background(e->s, gp, "gpart");
}

/**
 * @brief Convert a #part to background dark matter if it has left the zoom
 * region.
 *
 * @param e The #engine.
 * @param c The #cell the particle is in.
 * @param p The #part to check.
 * @param xp The #xpart of the particle.
 *
 * @return 1 if the particle was a wanderer (and is now gone), 0 otherwise.
 */
int zoom_check_part_wanderer(const struct engine *e, struct cell *c,
                             struct part *p, struct xpart *xp) {

  /* Still in the zoom region? Then nothing to do. */
  if (!zoom_is_wanderer(e->s, p->x)) return 0;

  lock_lock(&e->s->lock);

  /* Re-check that the particle has not been removed
   * by another thread before we do the deed. */
  if (!part_is_inhibited(p, e)) {

#ifdef WITH_CSDS
    if (e->policy & engine_policy_csds) {
      /* Log the particle one last time. */
      csds_log_part(e->csds, p, xp, e, /* log_all */ 1, csds_flag_delete,
                    /* data */ 0);
    }
#endif

    /* Convert the particle to background dark matter */
    struct gpart *gp = cell_convert_part_to_gpart(e, c, p, xp);
    zoom_wanderer_to_background(e->s, gp, "part");
  }

  if (lock_unlock(&e->s->lock) != 0) error("Failed to unlock the space!");

  return 1;
}

/**
 * @brief Convert a #spart to background dark matter if it has left the zoom
 * region.
 *
 * @param e The #engine.
 * @param c The #cell the particle is in.
 * @param sp The #spart to check.
 *
 * @return 1 if the particle was a wanderer (and is now gone), 0 otherwise.
 */
int zoom_check_spart_wanderer(const struct engine *e, struct cell *c,
                              struct spart *sp) {

  /* Still in the zoom region? Then nothing to do. */
  if (!zoom_is_wanderer(e->s, sp->x)) return 0;

  lock_lock(&e->s->lock);

  /* Re-check that the particle has not been removed
   * by another thread before we do the deed. */
  if (!spart_is_inhibited(sp, e)) {

#ifdef WITH_CSDS
    if (e->policy & engine_policy_csds) {
      /* Log the particle one last time. */
      csds_log_spart(e->csds, sp, e, /* log_all */ 1, csds_flag_delete,
                     /* data */ 0);
    }
#endif

    /* Convert the particle to background dark matter */
    struct gpart *gp = cell_convert_spart_to_gpart(e, c, sp);
    zoom_wanderer_to_background(e->s, gp, "spart");
  }

  if (lock_unlock(&e->s->lock) != 0) error("Failed to unlock the space!");

  return 1;
}

/**
 * @brief Convert a #bpart to background dark matter if it has left the zoom
 * region.
 *
 * @param e The #engine.
 * @param c The #cell the particle is in.
 * @param bp The #bpart to check.
 *
 * @return 1 if the particle was a wanderer (and is now gone), 0 otherwise.
 */
int zoom_check_bpart_wanderer(const struct engine *e, struct cell *c,
                              struct bpart *bp) {

  /* Still in the zoom region? Then nothing to do. */
  if (!zoom_is_wanderer(e->s, bp->x)) return 0;

  lock_lock(&e->s->lock);

  /* Re-check that the particle has not been removed
   * by another thread before we do the deed. */
  if (!bpart_is_inhibited(bp, e)) {

#ifdef WITH_CSDS
    if (e->policy & engine_policy_csds) {
      error("Logging of black hole particles is not yet implemented.");
    }
#endif

    /* Convert the particle to background dark matter */
    struct gpart *gp = cell_convert_bpart_to_gpart(e, c, bp);
    zoom_wanderer_to_background(e->s, gp, "bpart");
  }

  if (lock_unlock(&e->s->lock) != 0) error("Failed to unlock the space!");

  return 1;
}

/**
 * @brief Remove a #sink if it has left the zoom region.
 *
 * Unlike the other baryons, sinks are removed entirely rather than converted
 * to dark matter.
 *
 * @param e The #engine.
 * @param c The #cell the particle is in.
 * @param sink The #sink to check.
 *
 * @return 1 if the particle was a wanderer (and is now gone), 0 otherwise.
 */
int zoom_check_sink_wanderer(const struct engine *e, struct cell *c,
                             struct sink *sink) {

  /* Still in the zoom region? Then nothing to do. */
  if (!zoom_is_wanderer(e->s, sink->x)) return 0;

  lock_lock(&e->s->lock);

  /* Re-check that the particle has not been removed
   * by another thread before we do the deed. */
  if (!sink_is_inhibited(sink, e)) {

#ifdef WITH_CSDS
    if (e->policy & engine_policy_csds) {
      error("Logging of sink particles is not yet implemented.");
    }
#endif

    /* Remove the particle entirely */
    cell_remove_sink(e, c, sink);

    /* Increment the number of wanderers */
    atomic_inc(&e->s->zoom_props->nr_wanderers);

    warning("sink %lld removed after leaving the zoom region.", sink->id);
  }

  if (lock_unlock(&e->s->lock) != 0) error("Failed to unlock the space!");

  return 1;
}
