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

/* Config */
#include <config.h>

/* Standard includes */
#include <float.h>
#include <stdio.h>

/* Local includes */
#include "cell.h"
#include "engine.h"
#include "gravity_properties.h"
#include "part.h"
#include "space.h"
#include "timers.h"
#include "zoom.h"

/* mpi headers. */
#ifdef WITH_MPI
#include <mpi.h>
#endif

/* Declare the task diff grav constant. */
int zoom_bkg_subdepth_diff_grav = zoom_bkg_subdepth_diff_grav_default;

/**
 * @brief Read parameter file for "ZoomRegion" properties.
 *
 * @param params Swift parameter structure.
 * @param props The zoom properties struct.
 */
void zoom_parse_params(struct swift_params *params,
                       struct zoom_region_properties *props) {

  /* Do we have a zoom cell depth provided? */
  const int has_zoom_cell_depth =
      parser_does_param_exist(params, "ZoomRegion:zoom_top_level_depth");

  /* Set the zoom cell depth. */
  props->zoom_cell_depth =
      parser_get_opt_param_int(params, "ZoomRegion:zoom_top_level_depth", 2);

  /* Ensure we have a non-zero positive zoom cell depth if provided. */
  if (has_zoom_cell_depth && props->zoom_cell_depth <= 0) {
    error(
        "ZoomRegion:zoom_top_level_depth must be positive if provided, not %d",
        props->zoom_cell_depth);
  }

  /* Warn if we are provided a suspicious zoom cell depth. */
  if (props->zoom_cell_depth > 10) {
    warning(
        "ZoomRegion:zoom_top_level_depth is set to %d, that is suspiciously "
        "deep. Are you sure this is what you want? There will be a lot of sub "
        "cells.",
        props->zoom_cell_depth);
  }

  /* Set the minimum zoom cdim. If provided, this overrides the depth. */
  props->zoom_cell_min_cdim = parser_get_opt_param_int(
      params, "ZoomRegion:zoom_min_top_level_cells", -1);

  /* Check the provided zoom cdim is valid. */
  if (props->zoom_cell_min_cdim == 0 || props->zoom_cell_min_cdim < -1) {
    error("ZoomRegion:zoom_min_top_level_cells must be positive if provided.");
  }

  /* Warn if we are provided a suspicious zoom cdim. */
  if (props->zoom_cell_min_cdim > 100) {
    warning(
        "ZoomRegion:zoom_min_top_level_cells is set to %d, that is "
        "suspiciously high. Are you sure this is what you want? There will be "
        "a lot of top-level cells.",
        props->zoom_cell_min_cdim);
  }

  /* Be clear if both the depth and cdim are provided, the cdim will override
   * the depth. */
  if (props->zoom_cell_min_cdim > 0 && has_zoom_cell_depth) {
    warning(
        "Both ZoomRegion:zoom_min_top_level_cells and "
        "ZoomRegion:zoom_top_level_depth are set. The requested zoom cdim "
        "will override the depth.");
  }

  /* Set the target background cdim. Default -1 means we auto-optimize to find
   * the value that minimizes the padding around the zoom region. */
  int bkg_cdim =
      parser_get_opt_param_int(params, "ZoomRegion:bkg_top_level_cells", -1);
  for (int i = 0; i < 3; i++) {
    props->bkg_cdim[i] = bkg_cdim;
  }

  /* Extract the zoom width boost factor (used to define the buffer around the
   * zoom region). */
  props->user_region_pad_factor =
      parser_get_opt_param_float(params, "ZoomRegion:region_pad_factor", 1.1);

  /* Extract the depth we'll split neighbour cells to. */
  props->neighbour_max_tree_depth = parser_get_opt_param_int(
      params, "ZoomRegion:neighbour_max_tree_depth", -1);

  /* Extract the minimum difference between the task level and the leaves
   * for background cells. */
  zoom_bkg_subdepth_diff_grav =
      parser_get_opt_param_int(params, "ZoomRegion:bkg_subdepth_diff_grav",
                               zoom_bkg_subdepth_diff_grav_default);
  if (zoom_bkg_subdepth_diff_grav < 0)
    error("ZoomRegion:bkg_subdepth_diff_grav must be non-negative.");

  /* Extract the maximum shift of the zoom region we will allow in units of
   * the zoom region extent. */
  props->max_com_dx =
      parser_get_opt_param_float(params, "ZoomRegion:max_com_dx", 0.1);

  /* Set the initial scale factor we last shifted to the starting scale factor
   * (not dangerous if not running a cosmological sim, just won't be used). */
  props->scale_factor_at_last_shift =
      parser_get_opt_param_float(params, "Cosmology:a_begin", -1.0);
}

struct region_dim_data {
  double min_bounds[3];
  double max_bounds[3];
  double com[3];
  double mtot;
  struct space *s;
};

/**
 * @brief Mapper to calculate the CoM and boundaries of the high resolution
 * particle distribution.
 *
 * @param map_data The #gpart array.
 * @param num_elements The number of g-particles.
 * @param extra_data  The #region_dim_data struct to store the results in.
 */
void zoom_get_region_dim_and_shift_mapper(void *map_data, int num_elements,
                                          void *extra_data) {

  /* Unpack the mapper data. */
  struct gpart *gparts = (struct gpart *)map_data;
  struct region_dim_data *data = (struct region_dim_data *)extra_data;
  struct space *s = data->s;

  /* Set up local values to update. */
  double min_bounds[3] = {FLT_MAX, FLT_MAX, FLT_MAX};
  double max_bounds[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
  double com[3] = {0.0, 0.0, 0.0};
  double mtot = 0.0;

  /* Loop over the particles. */
  for (int k = 0; k < num_elements; k++) {
    /* Skip background particles. */
    if (gparts[k].type == swift_type_dark_matter_background) {
      continue;
    }

    /* Ignore non-existing particles */
    if (gparts[k].time_bin == time_bin_inhibited ||
        gparts[k].time_bin == time_bin_not_created)
      continue;

    /* Unpack the particle properties. */
    /* NOTE: these will have already been shifted by the user requested amount
     * in space_init if shift in the parameter file is non-zero. */
    double x = gparts[k].x[0];
    double y = gparts[k].x[1];
    double z = gparts[k].x[2];
    const double mass = gparts[k].mass;

    /* Wrap if periodic. */
    if (s->periodic) {
      x = box_wrap(x, 0.0, s->dim[0]);
      y = box_wrap(y, 0.0, s->dim[1]);
      z = box_wrap(z, 0.0, s->dim[2]);
    }

    /* Ammend boundaries for this particle. */
    if (x > max_bounds[0]) max_bounds[0] = x;
    if (y > max_bounds[1]) max_bounds[1] = y;
    if (z > max_bounds[2]) max_bounds[2] = z;
    if (x < min_bounds[0]) min_bounds[0] = x;
    if (y < min_bounds[1]) min_bounds[1] = y;
    if (z < min_bounds[2]) min_bounds[2] = z;

    /* Total up mass and position for COM. */
    mtot += mass;
    com[0] += x * mass;
    com[1] += y * mass;
    com[2] += z * mass;
  }

  /* Atomically update the results. */
  atomic_add_d(&data->mtot, mtot);
  atomic_add_d(&data->com[0], com[0]);
  atomic_add_d(&data->com[1], com[1]);
  atomic_add_d(&data->com[2], com[2]);
  atomic_min_d(&data->min_bounds[0], min_bounds[0]);
  atomic_min_d(&data->min_bounds[1], min_bounds[1]);
  atomic_min_d(&data->min_bounds[2], min_bounds[2]);
  atomic_max_d(&data->max_bounds[0], max_bounds[0]);
  atomic_max_d(&data->max_bounds[1], max_bounds[1]);
  atomic_max_d(&data->max_bounds[2], max_bounds[2]);
}

/**
 * @brief Compute the zoom region centre and boundaries.
 *
 * Finds the dimensions of the high resolution particle distribution and
 * computes the necessary shift to shift the zoom region to the centre of the
 * box. This shift is stored to be applied in
 * zoom_apply_zoom_shift_to_particles and for transformation when writing out.
 *
 * @param s The space
 */
void zoom_get_region_dim_and_shift(struct space *s, const int verbose) {

  const ticks tic = getticks();

  /* Initialise values we will need. */
  const size_t nr_gparts = s->nr_gparts;
  double midpoint[3] = {0.0, 0.0, 0.0};
  double ini_dims[3] = {0.0, 0.0, 0.0};
  const double box_mid[3] = {s->dim[0] / 2.0, s->dim[1] / 2.0, s->dim[2] / 2.0};

  /* Allocate the mapper data. */
  struct region_dim_data *reg_data =
      (struct region_dim_data *)malloc(sizeof(struct region_dim_data));
  if (reg_data == NULL) {
    error("Failed to allocate memory for zoom region dimension data.");
  }

  /* Initialise the mapper data. */
  reg_data->mtot = 0.0;
  for (int i = 0; i < 3; i++) {
    reg_data->min_bounds[i] = FLT_MAX;
    reg_data->max_bounds[i] = -FLT_MAX;
    reg_data->com[i] = 0.0;
  }
  reg_data->s = s;

  /* Find the min/max location in each dimension for each
   * high resolution gravity particle (non-background), and their COM. */
  /* If we don't have the engine yet we have to call the mapper in serial. */
  if (s->e == NULL) {
    zoom_get_region_dim_and_shift_mapper(s->gparts, nr_gparts, reg_data);
  } else {
    struct engine *e = s->e;
    threadpool_map(&e->threadpool, zoom_get_region_dim_and_shift_mapper,
                   s->gparts, nr_gparts, sizeof(struct gpart),
                   threadpool_auto_chunk_size, reg_data);
  }

  /* Unpack the results. */
  double *min_bounds = reg_data->min_bounds;
  double *max_bounds = reg_data->max_bounds;
  double *com = reg_data->com;
  double mtot = reg_data->mtot;

#ifdef WITH_MPI
  /* Share answers amoungst nodes. */

  /* Boundary. */
  MPI_Allreduce(MPI_IN_PLACE, min_bounds, 3, MPI_DOUBLE, MPI_MIN,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, max_bounds, 3, MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);

  /* CoM */
  MPI_Allreduce(MPI_IN_PLACE, com, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &mtot, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif

  /* Finalize CoM calcuation. */
  const double imass = 1.0 / mtot;
  com[0] *= imass;
  com[1] *= imass;
  com[2] *= imass;

  /* Store the CoM in the zoom properties. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->com[i] = com[i];
  }

  /* Get the initial dimensions and midpoint. */
  for (int i = 0; i < 3; i++) {
    ini_dims[i] = max_bounds[i] - min_bounds[i];
    midpoint[i] = min_bounds[i] + (ini_dims[i] / 2.0);
  }

  /* Calculate the shift needed to place the mid point of the high res
   * particles at the centre of the box. This shift is applied to the
   * particles in space_init in space.c */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->zoom_shift[i] = box_mid[i] - midpoint[i];
  }

  /* If the volume isn't periodic then we can't shift. */
  if (!s->periodic) {
    for (int i = 0; i < 3; i++) {
      if (fabs(s->zoom_props->zoom_shift[i]) > 0.01 * s->dim[i]) {
        error(
            "Cannot shift the zoom region to the centre of the box "
            "when the box is not periodic. Centre the CoM of the high "
            "resolution particles in the box. (shift=[%f, %f, %f], dim=[%f, "
            "%f, %f])",
            s->zoom_props->zoom_shift[0], s->zoom_props->zoom_shift[1],
            s->zoom_props->zoom_shift[2], s->dim[0], s->dim[1], s->dim[2]);
      }
    }
  }

  /* Store the particle extent in the zoom properties. */
  for (int i = 0; i < 3; i++) s->zoom_props->part_dim[i] = ini_dims[i];

  if (verbose) {
    message("Computing high resolution particle dim and shift took %f %s",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
    message("Current high resolution particle extent is [%f, %f, %f]",
            ini_dims[0], ini_dims[1], ini_dims[2]);
    message("Current high resolution particle CoM is [%f, %f, %f]",
            s->zoom_props->com[0], s->zoom_props->com[1],
            s->zoom_props->com[2]);
    message("Particle shift to box centre is [%f, %f, %f] (not yet applied)",
            s->zoom_props->zoom_shift[0], s->zoom_props->zoom_shift[1],
            s->zoom_props->zoom_shift[2]);
  }

  free(reg_data);
}

/**
 * @brief Mapper function to apply the zoom shift to parts.
 *
 * @param map_data The #part array.
 * @param num_elements The number of particles.
 * @param extra_data The zoom properties struct.
 */
void zoom_apply_zoom_shift_to_part_mapper(void *map_data, int num_elements,
                                          void *extra_data) {

  struct part *parts = (struct part *)map_data;
  struct zoom_region_properties *zp =
      (struct zoom_region_properties *)extra_data;

  for (int k = 0; k < num_elements; k++) {
    parts[k].x[0] += zp->zoom_shift[0];
    parts[k].x[1] += zp->zoom_shift[1];
    parts[k].x[2] += zp->zoom_shift[2];
  }
}

/**
 * @brief Mapper function to apply the zoom shift to gparts.
 *
 * @param map_data The #gpart array.
 * @param num_elements The number of particles.
 * @param extra_data The zoom properties struct.
 */
void zoom_apply_zoom_shift_to_gpart_mapper(void *map_data, int num_elements,
                                           void *extra_data) {
  struct gpart *gparts = (struct gpart *)map_data;
  struct zoom_region_properties *zp =
      (struct zoom_region_properties *)extra_data;

  for (int k = 0; k < num_elements; k++) {
    gparts[k].x[0] += zp->zoom_shift[0];
    gparts[k].x[1] += zp->zoom_shift[1];
    gparts[k].x[2] += zp->zoom_shift[2];
  }
}

/**
 * @brief Mapper function to apply the zoom shift to sparts.
 *
 * @param map_data The #spart array.
 * @param num_elements The number of particles.
 * @param extra_data The zoom properties struct.
 */
void zoom_apply_zoom_shift_to_spart_mapper(void *map_data, int num_elements,
                                           void *extra_data) {
  struct spart *sparts = (struct spart *)map_data;
  struct zoom_region_properties *zp =
      (struct zoom_region_properties *)extra_data;

  for (int k = 0; k < num_elements; k++) {
    sparts[k].x[0] += zp->zoom_shift[0];
    sparts[k].x[1] += zp->zoom_shift[1];
    sparts[k].x[2] += zp->zoom_shift[2];
  }
}

/**
 * @brief Mapper function to apply the zoom shift to bparts.
 *
 * @param map_data The #bpart array.
 * @param num_elements The number of particles.
 * @param extra_data The zoom properties struct.
 */
void zoom_apply_zoom_shift_to_bpart_mapper(void *map_data, int num_elements,
                                           void *extra_data) {
  struct bpart *bparts = (struct bpart *)map_data;
  struct zoom_region_properties *zp =
      (struct zoom_region_properties *)extra_data;

  for (int k = 0; k < num_elements; k++) {
    bparts[k].x[0] += zp->zoom_shift[0];
    bparts[k].x[1] += zp->zoom_shift[1];
    bparts[k].x[2] += zp->zoom_shift[2];
  }
}

/**
 * @brief Mapper function to apply the zoom shift to sinks.
 *
 * @param map_data The #sink array.
 * @param num_elements The number of particles.
 * @param extra_data The zoom properties struct.
 */
void zoom_apply_zoom_shift_to_sink_mapper(void *map_data, int num_elements,
                                          void *extra_data) {
  struct sink *sinks = (struct sink *)map_data;
  struct zoom_region_properties *zp =
      (struct zoom_region_properties *)extra_data;

  for (int k = 0; k < num_elements; k++) {
    sinks[k].x[0] += zp->zoom_shift[0];
    sinks[k].x[1] += zp->zoom_shift[1];
    sinks[k].x[2] += zp->zoom_shift[2];
  }
}

/**
 * @brief Apply the zoom shift to all particles in the space.
 *
 * @param s The space
 */
void zoom_apply_zoom_shift_to_particles(struct space *s, const int verbose) {

  const ticks tic = getticks();

  /* If no shift is needed, return. */
  if (s->zoom_props->zoom_shift[0] == 0.0 &&
      s->zoom_props->zoom_shift[1] == 0.0 &&
      s->zoom_props->zoom_shift[2] == 0.0) {
    return;
  }

  /* Apply the shift to the particles (if we don't have the engine yet we
   * have to loop over in serial). */
  if (s->e == NULL) {
    for (size_t i = 0; i < s->nr_parts; i++) {
      s->parts[i].x[0] += s->zoom_props->zoom_shift[0];
      s->parts[i].x[1] += s->zoom_props->zoom_shift[1];
      s->parts[i].x[2] += s->zoom_props->zoom_shift[2];
    }
    for (size_t i = 0; i < s->nr_gparts; i++) {
      s->gparts[i].x[0] += s->zoom_props->zoom_shift[0];
      s->gparts[i].x[1] += s->zoom_props->zoom_shift[1];
      s->gparts[i].x[2] += s->zoom_props->zoom_shift[2];
    }
    for (size_t i = 0; i < s->nr_sparts; i++) {
      s->sparts[i].x[0] += s->zoom_props->zoom_shift[0];
      s->sparts[i].x[1] += s->zoom_props->zoom_shift[1];
      s->sparts[i].x[2] += s->zoom_props->zoom_shift[2];
    }
    for (size_t i = 0; i < s->nr_bparts; i++) {
      s->bparts[i].x[0] += s->zoom_props->zoom_shift[0];
      s->bparts[i].x[1] += s->zoom_props->zoom_shift[1];
      s->bparts[i].x[2] += s->zoom_props->zoom_shift[2];
    }
    for (size_t i = 0; i < s->nr_sinks; i++) {
      s->sinks[i].x[0] += s->zoom_props->zoom_shift[0];
      s->sinks[i].x[1] += s->zoom_props->zoom_shift[1];
      s->sinks[i].x[2] += s->zoom_props->zoom_shift[2];
    }
  } else {
    struct engine *e = s->e;
    if (s->nr_parts > 0)
      threadpool_map(&e->threadpool, zoom_apply_zoom_shift_to_part_mapper,
                     s->parts, s->nr_parts, sizeof(struct part),
                     threadpool_auto_chunk_size, s->zoom_props);
    if (s->nr_gparts > 0)
      threadpool_map(&e->threadpool, zoom_apply_zoom_shift_to_gpart_mapper,
                     s->gparts, s->nr_gparts, sizeof(struct gpart),
                     threadpool_auto_chunk_size, s->zoom_props);
    if (s->nr_sparts > 0)
      threadpool_map(&e->threadpool, zoom_apply_zoom_shift_to_spart_mapper,
                     s->sparts, s->nr_sparts, sizeof(struct spart),
                     threadpool_auto_chunk_size, s->zoom_props);
    if (s->nr_bparts > 0)
      threadpool_map(&e->threadpool, zoom_apply_zoom_shift_to_bpart_mapper,
                     s->bparts, s->nr_bparts, sizeof(struct bpart),
                     threadpool_auto_chunk_size, s->zoom_props);
    if (s->nr_sinks > 0)
      threadpool_map(&e->threadpool, zoom_apply_zoom_shift_to_sink_mapper,
                     s->sinks, s->nr_sinks, sizeof(struct sink),
                     threadpool_auto_chunk_size, s->zoom_props);
  }

  /* Shift the CoM. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->com[i] += s->zoom_props->zoom_shift[i];
  }

  /* Store what we applied to write out later and zero the shift to avoid
   * pointless reapplication. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->applied_zoom_shift[i] += s->zoom_props->zoom_shift[i];
    s->zoom_props->zoom_shift[i] = 0.0;
  }

  if (verbose)
    message("Shifting particles positions by [%f, %f, %f]",
            s->zoom_props->applied_zoom_shift[0],
            s->zoom_props->applied_zoom_shift[1],
            s->zoom_props->applied_zoom_shift[2]);

  /* Store the scale factor at which we applied the shift (if we don't yet
   * have the engine then we are starting up and will set this in
   * engine_init). */
  if (s->e != NULL) {
    /* Are we doing cosmology? */
    if (s->e->policy & engine_policy_cosmology) {
      s->zoom_props->scale_factor_at_last_shift = s->e->cosmology->a;
    } else {
      s->zoom_props->scale_factor_at_last_shift = 1.0;
    }
  } else {
    s->zoom_props->scale_factor_at_last_shift = -1.0;
  }

  if (verbose) {
    message("Applying zoom region shift took %f %s",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }
}

/**
 * @brief Compute the void region geometry.
 *
 * The void region is the region covered by background cells above the zoom
 * region. If the void region is sufficiently close to the zoom region size
 * then the two will be made equivalent later on. Otherwide the void region is
 * equivalent to the buffer region.
 *
 * This function will derive the bounds of the void region and return how many
 * zoom regions tesselate the void region.
 *
 * The region is handled independently along each axis, so the void region
 * need not be cubic.
 *
 * @param s The space
 * @param region_dim The dim of the zoom region along each axis before
 * tesselating the volume.
 *
 * @return The number of zoom regions that tesselate the void region along the
 * longest axis of the zoom region.
 */
int zoom_get_void_geometry(struct space *s, const double region_dim[3]) {

  /* Get the lower and upper bounds of the zoom region based on the initial
   * dimensions and the padding factor. */
  double lower_bounds[3];
  double upper_bounds[3];
  for (int i = 0; i < 3; i++) {
    lower_bounds[i] = (s->dim[i] / 2) - (region_dim[i] / 2.0);
    upper_bounds[i] = (s->dim[i] / 2) + (region_dim[i] / 2.0);
  }

  /* Assign these temporary bounds to the zoom region bounds, we'll overwrite
   * these later but useful to have them for now. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->region_lower_bounds[i] = lower_bounds[i];
    s->zoom_props->region_upper_bounds[i] = upper_bounds[i];
  }

  /* Find the background cell edges that contain these bounds. */
  double void_lower_bounds[3];
  double void_upper_bounds[3];
  for (int i = 0; i < 3; i++) {
    int lower = (int)floor(lower_bounds[i] * s->iwidth[i]);
    int upper = (int)floor(upper_bounds[i] * s->iwidth[i]);

    /* The zoom region can never extend beyond the box because of padding. */
    if (lower < 0 || upper >= s->cdim[i]) {
      error(
          "The zoom region would larger than the box along axis %d (region "
          "bounds: [%f, %f], box size: %f). Decrease "
          "ZoomRegion:region_pad_factor.",
          i, lower_bounds[i], upper_bounds[i], s->dim[i]);
    }

    /* Nor can it reach the edge of a periodic box (for now). The zoom cell grid
     * is not considered periodic anywhere in the code so we always need at
     * least one set of background cells around the zoom region */
    /* TODO: Relax this... shouldn't be too hard! */
    if (s->periodic && (lower == 0 || upper == s->cdim[i] - 1)) {
      error(
          "The zoom region spans the box along axis %d (region bounds: [%f, "
          "%f], box size: %f). This is not supported (for now) since the zoom "
          "cell grid is not periodic. Decrease ZoomRegion:region_pad_factor or "
          "increase ZoomRegion:bkg_top_level_cells.",
          i, lower_bounds[i], upper_bounds[i], s->dim[i]);
    }
    void_lower_bounds[i] = lower * s->width[i];
    void_upper_bounds[i] = (upper + 1) * s->width[i];
  }

  /* Assign the void bounds. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->void_lower_bounds[i] = void_lower_bounds[i];
    s->zoom_props->void_upper_bounds[i] = void_upper_bounds[i];
  }

  /* Compute the void region dimensions. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->void_dim[i] = void_upper_bounds[i] - void_lower_bounds[i];
  }

  /* Compute the number of zoom regions that tessellate the longest axis of the
   * void region.  */
  int longest = 0;
  for (int i = 1; i < 3; i++) {
    if (region_dim[i] > region_dim[longest]) longest = i;
  }
  int nr_zoom_regions =
      ceil(s->zoom_props->void_dim[longest] / region_dim[longest]);

  return nr_zoom_regions;
}

/**
 * @brief Compute the number of void cells along one axis of the region.
 *
 * @param region_dim The dimension of the region.
 * @param parent_void The width of the void cell.
 *
 * @return The number of void cells along one axis of the region.
 */
static int zoom_get_void_cdim(const double region_dim,
                              const double void_width) {

  /* How many void_widths are in the region? (ensure correct rounding) */
  return floor((region_dim + (0.1 * void_width)) / void_width);
}

/**
 * @brief Compute the zoom cdim obtained by splitting parent cells to a depth.
 *
 * @param region_dim The dimension of the region.
 * @param parent_width The width of the parent cell.
 * @param child_depth The depth of the child cells within each parent cell.
 *
 * @return The number of zoom cells along one axis of the region.
 */
static int zoom_get_cdim_at_depth(const double region_dim,
                                  const double parent_width,
                                  const int child_depth) {

  /* Get the number of background void cells along an axis of the region. */
  const int void_cdim = zoom_get_void_cdim(region_dim, parent_width);

  /* We now know how many parent cells we have in the region, use this and the
   * depth of the zoom region to calculate the cdim (the number of parents times
   * the number of children in a parent. */
  return void_cdim * integer_pow(2, child_depth);
}

/**
 * @brief Compute the depth required to reach a target zoom cdim.
 *
 * The exact target may not be reachable because zoom cells are produced by
 * splitting background parent cells by powers of two. In that case we return
 * the smallest depth that does not undershoot the requested cdim.
 *
 * @param region_dim The dimension of the region.
 * @param parent_width The width of the parent cell.
 * @param target_cdim The requested number of top level zoom cells.
 * @param resolved_cdim The actual cdim reached at the returned depth.
 *
 * @return The depth required to reach the target cdim.
 */
static int zoom_get_depth_for_cdim(const double region_dim,
                                   const double parent_width,
                                   const int target_cdim, int *resolved_cdim) {

  /* Get the number of background void cells along an axis of the region. */
  const int void_cdim = zoom_get_void_cdim(region_dim, parent_width);

  /* Ensure the void cdim is valid. */
  if (void_cdim <= 0) {
    error("Cannot derive zoom cell depth for a region with no parent cells.");
  }

  /* Iterate until we have a depth that gives us at least the target cdim. */
  int depth = 0;
  int cdim = void_cdim;
  while (cdim < target_cdim) {
    depth++;
    cdim = void_cdim * integer_pow(2, depth);
  }

  /* If the caller wants to know the actual cdim we reached, return it. */
  if (resolved_cdim != NULL) *resolved_cdim = cdim;

  /* Warn if we couldn't match the target cdim exactly. */
  if (cdim != target_cdim) {
    warning(
        "Requested ZoomRegion:zoom_min_top_level_cells=%d cannot be matched "
        "exactly. Using zoom_top_level_depth=%d, giving Zoom cdim=%d.",
        target_cdim, depth, cdim);
  }

  return depth;
}

/**
 * @brief Compute the zoom region geometry.
 *
 * This copies the void-region bounds into the zoom-region bounds, computes the
 * zoom dimensions, resolves the zoom cell depth from a requested target cdim if
 * one was provided, and sets the final zoom cdim and cell widths.
 *
 * @param s The #space.
 */
static void zoom_get_geometry(struct space *s) {

  /* Match the zoom region bounds to the void region bounds. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->region_lower_bounds[i] = s->zoom_props->void_lower_bounds[i];
    s->zoom_props->region_upper_bounds[i] = s->zoom_props->void_upper_bounds[i];
  }

  /* Compute the zoom region dimensions. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->dim[i] = s->zoom_props->region_upper_bounds[i] -
                            s->zoom_props->region_lower_bounds[i];
  }

  /* Derive the zoom depth from the requested cdim (if supplied). The depth is
   * shared by all axes, so the axis spanning the fewest background cells sets
   * it to ensure every axis reaches the requested minimum. */
  if (s->zoom_props->zoom_cell_min_cdim > 0) {
    int shortest = 0;
    for (int i = 1; i < 3; i++) {
      if (zoom_get_void_cdim(s->zoom_props->dim[i], s->width[i]) <
          zoom_get_void_cdim(s->zoom_props->dim[shortest],
                             s->width[shortest])) {
        shortest = i;
      }
    }
    s->zoom_props->zoom_cell_depth = zoom_get_depth_for_cdim(
        s->zoom_props->dim[shortest], s->width[shortest],
        s->zoom_props->zoom_cell_min_cdim, NULL);
  }

  /* Compute the zoom cdim and cell width. */
  for (int i = 0; i < 3; i++) {
    s->zoom_props->cdim[i] = zoom_get_cdim_at_depth(
        s->zoom_props->dim[i], s->width[i], s->zoom_props->zoom_cell_depth);
    s->zoom_props->width[i] =
        s->dim[i] /
        (s->cdim[i] * integer_pow(2, s->zoom_props->zoom_cell_depth));
    s->zoom_props->iwidth[i] = 1.0 / s->zoom_props->width[i];
  }
}

/**
 * @brief Report Zoom Region Properties
 *
 * This function prints out a table containing the properties of the
 * zoom region, if it is enabled. The table includes information such as
 * dimensions, center, CDIM, background CDIM, zoom boost factor, minimum zoom
 * cell width, background cell width, and the number of wanderers.
 *
 * @param s The space
 */
void zoom_report_cell_properties(const struct space *s) {

  struct zoom_region_properties *zoom_props = s->zoom_props;

  /* Cdims */
  message("%28s = [%d, %d, %d]", "Background cdim", s->cdim[0], s->cdim[1],
          s->cdim[2]);
  message("%28s = [%d, %d, %d]", "Zoom cdim", zoom_props->cdim[0],
          zoom_props->cdim[1], zoom_props->cdim[2]);

  /* Dimensions */
  message("%28s = [%f, %f, %f]", "Background Dimensions", s->dim[0], s->dim[1],
          s->dim[2]);
  message("%28s = [%f, %f, %f]", "Zoom Region Dimensions", zoom_props->dim[0],
          zoom_props->dim[1], zoom_props->dim[2]);
  message("%28s = [%f, %f, %f]", "Void Region Dimensions",
          s->zoom_props->void_dim[0], s->zoom_props->void_dim[1],
          s->zoom_props->void_dim[2]);

  /* Cell Widths */
  message("%28s = [%f, %f, %f]", "Background Cell Width", s->width[0],
          s->width[1], s->width[2]);
  message("%28s = [%f, %f, %f]", "Zoom Cell Width", zoom_props->width[0],
          zoom_props->width[1], zoom_props->width[2]);

  /* Number of Cells */
  message("%28s = %d", "Number of Background Cells", zoom_props->nr_bkg_cells);
  message("%28s = %d", "Number of Zoom Cells", zoom_props->nr_zoom_cells);

  /* Bounds */
  message(
      "%28s = [%f-%f, %f-%f, %f-%f]", "Zoom Region Bounds",
      zoom_props->region_lower_bounds[0], zoom_props->region_upper_bounds[0],
      zoom_props->region_lower_bounds[1], zoom_props->region_upper_bounds[1],
      zoom_props->region_lower_bounds[2], zoom_props->region_upper_bounds[2]);

  /* Depths */
  message("%28s = %d", "Zoom Top Level Depth", zoom_props->zoom_cell_depth);
  if (zoom_props->zoom_cell_min_cdim > 0) {
    message("%28s = %d", "Requested Minimum Zoom cdim",
            zoom_props->zoom_cell_min_cdim);
  }
  message("%28s = %d", "Neighbour Max Tree Depth",
          zoom_props->neighbour_max_tree_depth);

  /* Assorted extra zoom properties */
  message("%28s = %f", "Zoom Region Pad Factor", zoom_props->region_pad_factor);
  message("%28s = [%f, %f, %f]", "Zoom Region Shift",
          zoom_props->applied_zoom_shift[0], zoom_props->applied_zoom_shift[1],
          zoom_props->applied_zoom_shift[2]);
  message("%28s = [%f, %f, %f]", "Zoom Region Center",
          zoom_props->region_lower_bounds[0] + (zoom_props->dim[0] / 2.0),
          zoom_props->region_lower_bounds[1] + (zoom_props->dim[1] / 2.0),
          zoom_props->region_lower_bounds[2] + (zoom_props->dim[2] / 2.0));
  message("%28s = [%f, %f, %f]", "Zoom Region CoM", zoom_props->com[0],
          zoom_props->com[1], zoom_props->com[2]);
}

/**
 * @brief Parse and set the zoom region properties.
 *
 * This function allocates the zoom region properties struct and populates it.
 *
 * If we're not running a zoom this function will do nothing.
 *
 * @param params Swift parameter structure.
 * @param s The space
 * @param verbose Are we talking?
 */
void zoom_props_init(struct swift_params *params, struct space *s,
                     const int verbose) {

  const ticks tic = getticks();

  /* If not, we're done here */
  if (!s->with_zoom_region) {
    return;
  }

  /* Zoom region properties are stored in a structure. */
  s->zoom_props = (struct zoom_region_properties *)malloc(
      sizeof(struct zoom_region_properties));
  if (s->zoom_props == NULL)
    error("Error allocating memory for the zoom parameters.");
  bzero(s->zoom_props, sizeof(struct zoom_region_properties));

  /* Calculate the gravity mesh distance, we need this for neighbour cell
   * labbeling later on. */
  /* NOTE: when this is first called we don't have the gravity properties (and
   * the engine isn't attached to the space) yet so we need to read directly
   * from the params. */
  /* Get the mesh size */
  int mesh_size = parser_get_param_int(params, "Gravity:mesh_side_length");

  /* Calculate the maximum distance at which we have a gravity task based
   * on the . */
  float a_smooth = parser_get_opt_param_float(params, "Gravity:a_smooth", 1.25);
  float r_cut_max_ratio =
      parser_get_opt_param_float(params, "Gravity:r_cut_max", 4.5);
  float r_s = a_smooth * s->dim[0] / mesh_size;
  s->zoom_props->neighbour_distance = r_s * r_cut_max_ratio;

  /* Parse the parameter file and populate the properties struct. */
  zoom_parse_params(params, s->zoom_props);

  if (verbose) {
    message("Initialising zoom region properties took %f %s",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }
}

/**
 * @brief Find the largest background cdim for which the zoom region fits
 * strictly within a given number of void cells.
 *
 * The cdim returned has the same parity as the number of void cells, since
 * the zoom region is centred in the box.
 *
 * @param box The box size.
 * @param max_dim The user-padded dimension of the zoom region.
 * @param k The number of void cells along an axis.
 *
 * @return The background cdim.
 */
static int zoom_get_bkg_cdim_for_void_cells(const double box,
                                            const double max_dim, const int k) {

  /* The largest cdim with the parity of k whose k cells are at least
   * max_dim wide in total. */
  int cdim = (int)floor(k * box / max_dim);
  if (cdim % 2 != k % 2) cdim--;

  /* An exact ratio places the zoom bounds on background-cell edges. For
   * example, a box size of 100 and max_dim of 4 gives a cdim of 25 for one
   * cell, a cell width of 4, and zoom bounds of 48 and 52. Since
   * zoom_get_void_geometry assigns the upper edge to the next cell, reduce
   * the cdim by two so the region fits strictly within its k cells, the
   * highest of which has index (cdim + k) / 2 - 1. */
  if (floor((box / 2. + max_dim / 2.) * cdim / box) != (cdim + k) / 2 - 1) {
    cdim -= 2;
  }

  return cdim;
}

/**
 * @brief Find the background cdim that minimises any extra padding around the
 * zoom region.
 *
 * This is only used when the user wants us to automatically optimise the
 * background cdim. The user can always set their own value for the background
 * cdim explicitly.
 *
 * The zoom region is centred in the box, so with an odd cdim it sits in the
 * middle of a cell and with an even cdim it sits on a cell edge. The void
 * region (the background cells it overlaps) therefore spans an odd number of
 * cells for an odd cdim and an even number for an even cdim. For each number
 * of void cells k we take the largest cdim of the same parity whose k cells
 * still contain the region, and keep the k that pads the region least. More
 * void cells pad less but need narrower background cells, so we stop once the
 * cells would be narrower than the background mesh's tree cut-off, below
 * which they only add tasks.
 *
 * @param s The space (contains zoom properties and box size)
 * @param ini_dim The initial dimension of the zoom region (particle extent)
 * @param max_dim The user-padded dimension of the zoom region
 */
static void zoom_optimise_bkg_cells(struct space *s, const double ini_dim,
                                    const double max_dim) {

  const double box = s->dim[0];
  const double min_width = s->zoom_props->neighbour_distance;
  if (min_width <= 0.) error("The background mesh cut-off must be positive.");

  int best_cdim = 0;
  double best_void_dim = 0.;

  /* Loop over the number of void cells until the background cells are
   * narrower than the cut-off (always keeping the single-cell solution). */
  int k = 1;
  int cdim = zoom_get_bkg_cdim_for_void_cells(box, max_dim, k);
  while (k == 1 || box / cdim >= min_width) {

    /* Keep the smallest void region, preferring fewer cells on a tie. */
    const double void_dim = k * box / cdim;
    if (best_cdim == 0 || void_dim < best_void_dim) {
      best_cdim = cdim;
      best_void_dim = void_dim;
    }

    /* Move on to the next number of void cells. */
    k++;
    cdim = zoom_get_bkg_cdim_for_void_cells(box, max_dim, k);
  }

  /* Always keep a sane background grid with at least 8 cells per axis. */
  if (best_cdim < 8) best_cdim = 8;

  /* Attach the "optimal" background cdim to the zoom properties. */
  for (int i = 0; i < 3; i++) s->zoom_props->bkg_cdim[i] = best_cdim;

  message(
      "Found an optimal bkg_cdim of %d, giving %d background cells. Set "
      "ZoomRegion:bkg_top_level_cells explicitly to trade padding for fewer "
      "background cells.",
      best_cdim, best_cdim * best_cdim * best_cdim);
}

/**
 * @brief Initialise the zoom region geometry.
 *
 * This will compute the cell grid properties ready for cell
 * construction when zoom_construct_tl_cells.
 *
 * @param s The space.
 * @param regridding Are we regridding? If so we don't need to compute the
 *   extent or shift (though we do need to apply the shift to the particles).
 * @param verbose Are we talking?
 */
void zoom_region_init(struct space *s, const int regridding,
                      const int verbose) {

  const ticks tic = getticks();

  /* Nothing to do if we are restarting, just report geometry and move on. */
  if (s->e != NULL && s->e->restarting) {
    if (verbose) zoom_report_cell_properties(s);
    return;
  }

  /* Update the neighbour distance in case the gravity props have changed. */
  if (s->e != NULL) {
    s->zoom_props->neighbour_distance =
        s->e->gravity_properties->r_s *
        s->e->gravity_properties->r_cut_max_ratio;
  }

  /* Compute the extent of the zoom region. This also calculates the shift
   * necessary to move the zoom region to the centre of the box and stores it in
   * s->zoom_props.
   * NOTE: If we are regridding this has already been done in zoom_need_regrid
   * to check if we need to regrid so we skip it here. */
  if (!regridding) zoom_get_region_dim_and_shift(s, verbose);

  /* Apply the zoom shift to the particles. */
  zoom_apply_zoom_shift_to_particles(s, verbose);

  /* Which axis of the particle distribution is the longest? */
  int longest = 0;
  for (int i = 1; i < 3; i++) {
    if (s->zoom_props->part_dim[i] > s->zoom_props->part_dim[longest]) {
      longest = i;
    }
  }

  /* The particle extent along each axis is the initial dimensions of the zoom
   * region, to which we add the requested padding around the high resolution
   * particles. Each axis is treated independently, so the zoom region is only
   * as large as it needs to be along each one. */
  double max_dim[3];
  for (int i = 0; i < 3; i++) {
    max_dim[i] =
        s->zoom_props->part_dim[i] * s->zoom_props->user_region_pad_factor;
  }

  /* If bkg_cdim is -1, auto-optimize to find the best value. This uses the
   * longest axis, the shorter axes then cover as many of the resulting
   * background cells as they need. */
  if (s->zoom_props->bkg_cdim[0] == -1) {
    zoom_optimise_bkg_cells(s, s->zoom_props->part_dim[longest],
                            max_dim[longest]);
  }

  /* Define the background grid (we'll treat this as gospel). */
  for (int i = 0; i < 3; i++) {
    s->cdim[i] = s->zoom_props->bkg_cdim[i];
    s->width[i] = s->dim[i] / s->cdim[i];
    s->iwidth[i] = 1.0 / s->width[i];
  }

  /* Compute the void region bounds and number of zoom regions that tesselate
   * it. */
  int nr_zoom_regions = zoom_get_void_geometry(s, max_dim);

  /* Check the user gave a sensible background cdim. */
  if (nr_zoom_regions >= 64) {
    error(
        "Background cell size is too large relative to the zoom region! "
        "Increase ZoomRegion:bkg_top_level_cells (would have had %d zoom "
        "regions in the void region).",
        nr_zoom_regions);
  }

  /* If its alot but not silly just warn the user. */
  if (nr_zoom_regions >= 16) {
    warning(
        "Background cell size is large relative to the zoom region! "
        "(would have had %d zoom regions in the void region). ",
        nr_zoom_regions);
  }

  if (verbose) {
    message(
        "Initial geometry gives %d zoom regions in the void region "
        "(void_dim=[%f, %f, %f], initial_zoom_dim=[%f, %f, %f])",
        nr_zoom_regions, s->zoom_props->void_dim[0], s->zoom_props->void_dim[1],
        s->zoom_props->void_dim[2], max_dim[0], max_dim[1], max_dim[2]);
  }

  /* Construct the zoom region geometry. */
  zoom_get_geometry(s);

  /* The hydro, star and radiation stencils on the zoom grid never wrap. That
   * is only correct if the zoom region does not span the periodic box. */
  if (s->periodic && (s->zoom_props->dim[0] >= 0.999 * s->dim[0] ||
                      s->zoom_props->dim[1] >= 0.999 * s->dim[1] ||
                      s->zoom_props->dim[2] >= 0.999 * s->dim[2])) {
    error(
        "The zoom region (dim=[%f, %f, %f]) spans the whole periodic box "
        "(dim=[%f, %f, %f]), but the zoom grid neighbour stencils do not "
        "wrap. Increase ZoomRegion:bkg_top_level_cells or run without a "
        "zoom region.",
        s->zoom_props->dim[0], s->zoom_props->dim[1], s->zoom_props->dim[2],
        s->dim[0], s->dim[1], s->dim[2]);
  }

  /* Store what the true boost factor ended up being. This is measured along
   * the longest axis of the particle distribution, the shorter axes can be
   * padded by more since each axis is rounded up to whole background cells. */
  s->zoom_props->region_pad_factor =
      s->zoom_props->dim[longest] / s->zoom_props->part_dim[longest];

  /* Ensure we haven't got a zoom region smaller than the high resolution
   * particle distribution along any axis. */
  for (int i = 0; i < 3; i++) {
    if (s->zoom_props->dim[i] < s->zoom_props->part_dim[i]) {
      error(
          "Found a zoom region smaller than the high resolution particle "
          "distribution! Adjust the cell structure "
          "(ZoomRegion:bkg_top_level_cells, ZoomRegion:zoom_top_level_depth, "
          "ZoomRegion:zoom_min_top_level_cells)");
    }
  }

  /* Let's be safe and warn if we have drastically changed the size of the
   * requested padding region. */
  if ((s->zoom_props->region_pad_factor /
       s->zoom_props->user_region_pad_factor) >= 2)
    warning(
        "The pad region has to be %d times larger than requested. "
        "Either increase ZoomRegion:region_pad_factor, increase the "
        "number of background cells, or increase the depths of the zoom cells.",
        (int)(s->zoom_props->region_pad_factor /
              s->zoom_props->user_region_pad_factor));

  /* If we didn't get an explicit neighbour cell depth we'll match the zoom
   * depth. */
  s->zoom_props->neighbour_max_tree_depth =
      (s->zoom_props->neighbour_max_tree_depth < 0)
          ? s->zoom_props->zoom_cell_depth
          : s->zoom_props->neighbour_max_tree_depth;

  /* The neighbour depth must be less the zoom depth or higher if given. */
  if (s->zoom_props->neighbour_max_tree_depth <
      s->zoom_props->zoom_cell_depth) {
    error(
        "Zoom neighbour cell depth (%d) must be greater than or equal to the "
        "zoom cell depth (%d).",
        s->zoom_props->neighbour_max_tree_depth,
        s->zoom_props->zoom_cell_depth);
  }

  /* Set the minimum allowed zoom cell width. */
  s->zoom_props->cell_min =
      0.99 * min3(s->zoom_props->width[0], s->zoom_props->width[1],
                  s->zoom_props->width[2]);

  /* The zoom cells must be at least as wide as the fixed interaction radii,
   * as space_init() requires of the top-level cells of a run without a zoom
   * region. The zoom geometry is set by the ZoomRegion parameters and a regrid
   * only ever widens it, so a violation here is a configuration error. */
  const double zoom_dmin =
      min3(s->zoom_props->width[0], s->zoom_props->width[1],
           s->zoom_props->width[2]);
  if (zoom_dmin < s->zoom_props->cell_min_fixed_radius) {
    error(
        "The top-level zoom cells (width %e) are narrower than the "
        "sink-formation gas loop aperture times the space stretch factor "
        "(%e). Widen the zoom cells: lower ZoomRegion:zoom_top_level_depth "
        "(or ZoomRegion:zoom_min_top_level_cells), or lower "
        "ZoomRegion:bkg_top_level_cells. Otherwise lower "
        "GEARSink:cut_off_radius.",
        zoom_dmin, s->zoom_props->cell_min_fixed_radius);
  }

  /* Set the minimum background cell size. */
  const double dmax = max3(s->dim[0], s->dim[1], s->dim[2]);
  s->cell_min = 0.99 * dmax / s->cdim[0];

  /* Store cell numbers and offsets. */
  s->zoom_props->bkg_cell_offset =
      s->zoom_props->cdim[0] * s->zoom_props->cdim[1] * s->zoom_props->cdim[2];
  s->zoom_props->nr_zoom_cells = s->zoom_props->bkg_cell_offset;
  s->zoom_props->nr_bkg_cells = s->cdim[0] * s->cdim[1] * s->cdim[2];

  /* Report what we have done */
  if (verbose) {
    zoom_report_cell_properties(s);
  }

  /* Report how long it took. */
  if (verbose) {
    message("Zoom region initialisation took %f %s",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }
}

/**
 * @brief Dump the zoom region geometry and per-cell particle occupancy to
 *        diagnostic files.
 *
 * This function is called when SWIFT is invoked with --dump-zoom-geometry. It
 * writes two files:
 *   - zoom_metadata.yml: Global zoom geometry metadata (box size, cell grid
 *     dimensions, zoom region bounds, shifts, etc.).
 *   - zoom_cell_data.dat: A table with one row per top-level cell containing
 *     the cell location, width, type, subtype, owning MPI rank, and per-type
 *     particle counts.
 *
 * Particle counts are computed locally on each rank by looping over the
 * particle arrays and mapping each particle to its top-level cell. (If needed)
 * An MPI reduction then aggregates these counts onto rank 0, which writes the
 * files.
 *
 * @param e The #engine.
 */
void zoom_dump_geometry(const struct engine *e) {

  const struct space *s = e->s;
  const int nr_cells = s->nr_cells;

  /* Allocate an array to hold the local particle counts for each cell */
  long long *local_counts =
      calloc(nr_cells * swift_type_count, sizeof(long long));
  if (local_counts == NULL)
    error("Failed to allocate local particle count array (%d cells).",
          nr_cells);

  /* Can we just check all the gparts? */
  if (e->policy & engine_policy_self_gravity) {

    /* With self-gravity every particle has a gpart companion, so we can
     * classify all particles (gas, DM, DM_bkg, stars, BH, sinks, neutrinos)
     * in a single pass over the gpart array. */
    for (size_t k = 0; k < s->nr_gparts; k++) {
      const struct gpart *gp = &s->gparts[k];

      /* Safety check: skip any unknown particle types. */
      const int type = gp->type;
      if (type < 0 || type >= swift_type_count) continue;

      const int cid = cell_getid_from_pos(s, gp->x[0], gp->x[1], gp->x[2]);
      local_counts[cid * swift_type_count + type]++;
    }

  } else {

    /* Without self-gravity there is no gpart array for DM particles, so
     * we loop over each particle array independently. DM and DM_background
     * counts will remain zero. */

    /* Gas particles */
    for (size_t k = 0; k < s->nr_parts; k++) {
      const int cid = cell_getid_from_pos(s, s->parts[k].x[0], s->parts[k].x[1],
                                          s->parts[k].x[2]);
      local_counts[cid * swift_type_count + swift_type_gas]++;
    }

    /* Star particles */
    for (size_t k = 0; k < s->nr_sparts; k++) {
      const int cid = cell_getid_from_pos(s, s->sparts[k].x[0],
                                          s->sparts[k].x[1], s->sparts[k].x[2]);
      local_counts[cid * swift_type_count + swift_type_stars]++;
    }

    /* Black hole particles */
    for (size_t k = 0; k < s->nr_bparts; k++) {
      const int cid = cell_getid_from_pos(s, s->bparts[k].x[0],
                                          s->bparts[k].x[1], s->bparts[k].x[2]);
      local_counts[cid * swift_type_count + swift_type_black_hole]++;
    }

    /* Sink particles */
    for (size_t k = 0; k < s->nr_sinks; k++) {
      const int cid = cell_getid_from_pos(s, s->sinks[k].x[0], s->sinks[k].x[1],
                                          s->sinks[k].x[2]);
      local_counts[cid * swift_type_count + swift_type_sink]++;
    }
  }

#ifdef WITH_MPI
  /* Reduce the local counts to rank 0. */
  long long *global_counts = NULL;
  if (e->nodeID == 0) {
    global_counts = calloc(nr_cells * swift_type_count, sizeof(long long));
    if (global_counts == NULL)
      error("Failed to allocate global particle count array (%d cells).",
            nr_cells);
  }
  MPI_Reduce(local_counts, global_counts, nr_cells * swift_type_count,
             MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
#else
  long long *global_counts = local_counts;
#endif

  if (e->nodeID == 0) {

    /* Write the zoom geometry metadata file. */
    const struct zoom_region_properties *z = s->zoom_props;

    FILE *f_meta = fopen("zoom_metadata.yml", "w");
    if (f_meta == NULL) error("Failed to open zoom_metadata.yml for writing.");

    fprintf(f_meta, "# Zoom Geometry Diagnostic Output\n");
    fprintf(f_meta, "# Generated by SWIFT --dump-zoom-geometry\n");
    fprintf(f_meta, "BoxSize: [%.15e, %.15e, %.15e]\n", s->dim[0], s->dim[1],
            s->dim[2]);
    fprintf(f_meta, "BackgroundCdim: [%d, %d, %d]\n", s->cdim[0], s->cdim[1],
            s->cdim[2]);
    fprintf(f_meta, "BackgroundCellWidth: [%.15e, %.15e, %.15e]\n", s->width[0],
            s->width[1], s->width[2]);
    fprintf(f_meta, "ZoomCdim: [%d, %d, %d]\n", z->cdim[0], z->cdim[1],
            z->cdim[2]);
    fprintf(f_meta, "ZoomCellWidth: [%.15e, %.15e, %.15e]\n", z->width[0],
            z->width[1], z->width[2]);
    fprintf(f_meta, "ZoomRegionDim: [%.15e, %.15e, %.15e]\n", z->dim[0],
            z->dim[1], z->dim[2]);
    fprintf(f_meta, "ZoomRegionLowerBounds: [%.15e, %.15e, %.15e]\n",
            z->region_lower_bounds[0], z->region_lower_bounds[1],
            z->region_lower_bounds[2]);
    fprintf(f_meta, "ZoomRegionUpperBounds: [%.15e, %.15e, %.15e]\n",
            z->region_upper_bounds[0], z->region_upper_bounds[1],
            z->region_upper_bounds[2]);
    fprintf(f_meta, "VoidDim: [%.15e, %.15e, %.15e]\n", z->void_dim[0],
            z->void_dim[1], z->void_dim[2]);
    fprintf(f_meta, "VoidLowerBounds: [%.15e, %.15e, %.15e]\n",
            z->void_lower_bounds[0], z->void_lower_bounds[1],
            z->void_lower_bounds[2]);
    fprintf(f_meta, "VoidUpperBounds: [%.15e, %.15e, %.15e]\n",
            z->void_upper_bounds[0], z->void_upper_bounds[1],
            z->void_upper_bounds[2]);
    fprintf(f_meta, "ZoomCellDepth: %d\n", z->zoom_cell_depth);
    if (z->zoom_cell_min_cdim > 0)
      fprintf(f_meta, "RequestedMinimumZoomCdim: %d\n", z->zoom_cell_min_cdim);
    fprintf(f_meta, "NeighbourMaxTreeDepth: %d\n", z->neighbour_max_tree_depth);
    fprintf(f_meta, "RegionPadFactor: %.15e\n", z->region_pad_factor);
    fprintf(f_meta, "AppliedZoomShift: [%.15e, %.15e, %.15e]\n",
            z->applied_zoom_shift[0], z->applied_zoom_shift[1],
            z->applied_zoom_shift[2]);
    fprintf(f_meta, "ZoomRegionCoM: [%.15e, %.15e, %.15e]\n", z->com[0],
            z->com[1], z->com[2]);
    fprintf(f_meta, "NrZoomCells: %d\n", z->nr_zoom_cells);
    fprintf(f_meta, "NrBkgCells: %d\n", z->nr_bkg_cells);
    fprintf(f_meta, "BkgCellOffset: %d\n", z->bkg_cell_offset);
    fprintf(f_meta, "TotalCells: %d\n", nr_cells);
    fprintf(f_meta, "ParticleDim: [%.15e, %.15e, %.15e]\n", z->part_dim[0],
            z->part_dim[1], z->part_dim[2]);
    fprintf(f_meta, "UserRegionPadFactor: %.15e\n", z->user_region_pad_factor);
    fprintf(f_meta, "NrVoidCells: %d\n", z->nr_void_cells);
    fprintf(f_meta, "NrNeighbourCells: %d\n", z->nr_neighbour_cells);
    fclose(f_meta);

    message("Wrote zoom_metadata.yml");

    /* Write the per-cell data file. */
    FILE *f_data = fopen("zoom_cell_data.dat", "w");
    if (f_data == NULL) error("Failed to open zoom_cell_data.dat for writing.");

    fprintf(f_data,
            "# Zoom Cell Diagnostic Data\n"
            "# Generated by SWIFT --dump-zoom-geometry\n"
            "# Columns:\n"
            "# CellID Type Subtype Rank LocX LocY LocZ WidthX WidthY WidthZ "
            "MaxDepth Gas DM DM_Bkg Sink Stars BH Neutrino\n"
            "# Note: MaxDepth is 0 at this exit point since the sub-cell tree "
            "has not been constructed.\n");

    for (int i = 0; i < nr_cells; i++) {
      const struct cell *c = &s->cells_top[i];
      fprintf(f_data,
              "%d %d %d %d %.15e %.15e %.15e %.15e %.15e %.15e %d "
              "%lld %lld %lld %lld %lld %lld %lld\n",
              i, (int)c->type, (int)c->subtype, c->nodeID, c->loc[0], c->loc[1],
              c->loc[2], c->width[0], c->width[1], c->width[2],
              (int)c->maxdepth,
              global_counts[i * swift_type_count + swift_type_gas],
              global_counts[i * swift_type_count + swift_type_dark_matter],
              global_counts[i * swift_type_count +
                            swift_type_dark_matter_background],
              global_counts[i * swift_type_count + swift_type_sink],
              global_counts[i * swift_type_count + swift_type_stars],
              global_counts[i * swift_type_count + swift_type_black_hole],
              global_counts[i * swift_type_count + swift_type_neutrino]);
    }
    fclose(f_data);

    message("Wrote zoom_cell_data.dat (%d cells)", nr_cells);
  }

  free(local_counts);

#ifdef WITH_MPI
  if (e->nodeID == 0) free(global_counts);
#endif
}
