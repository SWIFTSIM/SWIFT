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
#include "active.h"
#include "cell.h"
#include "debug.h"
#include "engine.h"
#include "multipole.h"
#include "runner_radiation_feedback.h"
#include "star_formation_logger.h"
#include "threadpool.h"
#include "zoom_region/zoom.h"

/**
 * @brief Allocate the particle buffers ready for populating during splitting.
 *
 * @param c The #cell to be split.
 * @param buff The buffer for the hydro particles to be allocated and returned.
 * @param sbuff The buffer for the star particles to be allocated and returned.
 * @param bbuff The buffer for the black hole particles to be allocated and
 *              returned.
 * @param gbuff The buffer for the gravity particles to be allocated and
 *              returned.
 * @param sink_buff The buffer for the sink particles to be allocated and
 *                  returned.
 */
void space_split_allocate_and_fill_buffers(
    const struct cell *c, struct cell_buff *restrict *buff,
    struct cell_buff *restrict *sbuff, struct cell_buff *restrict *bbuff,
    struct cell_buff *restrict *gbuff, struct cell_buff *restrict *sink_buff) {

  /* Unpack particle information we need for the buffers. */
  const int count = c->hydro.count;
  const int gcount = c->grav.count;
  const int scount = c->stars.count;
  const int bcount = c->black_holes.count;
  const int sink_count = c->sinks.count;
  struct part *parts = c->hydro.parts;
  struct gpart *gparts = c->grav.parts;
  struct spart *sparts = c->stars.parts;
  struct bpart *bparts = c->black_holes.parts;
  struct sink *sinks = c->sinks.parts;

  /* Allocate the buffers. */
  if (count > 0) {
    if (swift_memalign("tempbuff", (void **)buff, SWIFT_STRUCT_ALIGNMENT,
                       sizeof(struct cell_buff) * count) != 0)
      error("Failed to allocate temporary indices.");

    struct cell_buff *restrict local_buff = *buff;

    for (int k = 0; k < count; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (parts[k].time_bin == time_bin_inhibited)
        error("Inhibited particle present in space_split()");
      if (parts[k].time_bin == time_bin_not_created)
        error("Extra particle present in space_split()");
#endif
      local_buff[k].x[0] = parts[k].x[0];
      local_buff[k].x[1] = parts[k].x[1];
      local_buff[k].x[2] = parts[k].x[2];
    }
  }
  if (gcount > 0) {
    if (swift_memalign("tempgbuff", (void **)gbuff, SWIFT_STRUCT_ALIGNMENT,
                       sizeof(struct cell_buff) * gcount) != 0)
      error("Failed to allocate temporary indices.");

    struct cell_buff *restrict local_gbuff = *gbuff;

    for (int k = 0; k < gcount; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (gparts[k].time_bin == time_bin_inhibited)
        error("Inhibited particle present in space_split()");
      if (gparts[k].time_bin == time_bin_not_created)
        error("Extra particle present in space_split()");
#endif
      local_gbuff[k].x[0] = gparts[k].x[0];
      local_gbuff[k].x[1] = gparts[k].x[1];
      local_gbuff[k].x[2] = gparts[k].x[2];
    }
  }
  if (scount > 0) {
    if (swift_memalign("tempsbuff", (void **)sbuff, SWIFT_STRUCT_ALIGNMENT,
                       sizeof(struct cell_buff) * scount) != 0)
      error("Failed to allocate temporary indices.");

    struct cell_buff *restrict local_sbuff = *sbuff;

    for (int k = 0; k < scount; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (sparts[k].time_bin == time_bin_inhibited)
        error("Inhibited particle present in space_split()");
      if (sparts[k].time_bin == time_bin_not_created)
        error("Extra particle present in space_split()");
#endif
      local_sbuff[k].x[0] = sparts[k].x[0];
      local_sbuff[k].x[1] = sparts[k].x[1];
      local_sbuff[k].x[2] = sparts[k].x[2];
    }
  }

  if (bcount > 0) {
    if (swift_memalign("tempbbuff", (void **)bbuff, SWIFT_STRUCT_ALIGNMENT,
                       sizeof(struct cell_buff) * bcount) != 0)
      error("Failed to allocate temporary indices.");

    struct cell_buff *restrict local_bbuff = *bbuff;

    for (int k = 0; k < bcount; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (bparts[k].time_bin == time_bin_inhibited)
        error("Inhibited particle present in space_split()");
      if (bparts[k].time_bin == time_bin_not_created)
        error("Extra particle present in space_split()");
#endif
      local_bbuff[k].x[0] = bparts[k].x[0];
      local_bbuff[k].x[1] = bparts[k].x[1];
      local_bbuff[k].x[2] = bparts[k].x[2];
    }
  }

  if (sink_count > 0) {
    if (swift_memalign("temp_sink_buff", (void **)sink_buff,
                       SWIFT_STRUCT_ALIGNMENT,
                       sizeof(struct cell_buff) * sink_count) != 0)
      error("Failed to allocate temporary indices.");

    struct cell_buff *restrict local_sink_buff = *sink_buff;

    for (int k = 0; k < sink_count; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (sinks[k].time_bin == time_bin_inhibited)
        error("Inhibited particle present in space_split()");
      if (sinks[k].time_bin == time_bin_not_created)
        error("Extra particle present in space_split()");
#endif
      local_sink_buff[k].x[0] = sinks[k].x[0];
      local_sink_buff[k].x[1] = sinks[k].x[1];
      local_sink_buff[k].x[2] = sinks[k].x[2];
    }
  }
}

/**
 * @brief Shall a cell be split into progenies?
 *
 * Note: We ignore BHs and sinks as they are sub-dominant.
 *
 * When running a zoom, cells neighbouring the zoom region are also split down
 * to a fixed depth regardless of their particle content.
 *
 * @param s The #space.
 * @param c The #cell.
 */
static int space_split_cell_needs_split(const struct space *s,
                                        const struct cell *c) {

  if (s->with_zoom_region && c->subtype == cell_subtype_neighbour &&
      c->depth < s->zoom_props->neighbour_max_tree_depth) {
    return 1;
  }

  if (s->with_self_gravity) {
    return c->grav.count > space_splitsize;
  } else {
    return (c->hydro.count > space_splitsize) ||
           (c->stars.count > space_splitsize);
  }
}

/**
 * @brief Create the progeny of a cell and set their properties.
 *
 * No particles are distributed here. This is also used to build the void cell
 * tree when running a zoom.
 *
 * @param s The #space in which the cell lives.
 * @param c The #cell to split.
 * @param tpid The ID of the threadpool thread whose cell buffer is used.
 */
void space_construct_progeny(struct space *s, struct cell *c,
                             const short int tpid) {

  /* No longer just a leaf. */
  c->split = 1;

  /* Create the cell's progeny. */
  space_getcells(s, 8, c->progeny, tpid);
  for (int k = 0; k < 8; k++) {
    struct cell *cp = c->progeny[k];
    cp->hydro.count = 0;
    cp->grav.count = 0;
    cp->stars.count = 0;
    cp->sinks.count = 0;
    cp->black_holes.count = 0;
    cp->hydro.count_total = 0;
    cp->grav.count_total = 0;
    cp->sinks.count_total = 0;
    cp->stars.count_total = 0;
    cp->black_holes.count_total = 0;
    cp->hydro.ti_old_part = c->hydro.ti_old_part;
    cp->grav.ti_old_part = c->grav.ti_old_part;
    cp->grav.ti_old_multipole = c->grav.ti_old_multipole;
    cp->stars.ti_old_part = c->stars.ti_old_part;
    cp->sinks.ti_old_part = c->sinks.ti_old_part;
    cp->black_holes.ti_old_part = c->black_holes.ti_old_part;
    cp->loc[0] = c->loc[0];
    cp->loc[1] = c->loc[1];
    cp->loc[2] = c->loc[2];
    cp->width[0] = c->width[0] / 2;
    cp->width[1] = c->width[1] / 2;
    cp->width[2] = c->width[2] / 2;
    cp->dmin = c->dmin / 2;
    cp->h_min_allowed = cp->dmin * 0.5 * (1. / kernel_gamma);
    cp->h_max_allowed = cp->dmin * (1. / kernel_gamma);
    if (k & 4) cp->loc[0] += cp->width[0];
    if (k & 2) cp->loc[1] += cp->width[1];
    if (k & 1) cp->loc[2] += cp->width[2];
    cp->depth = c->depth + 1;
    cp->split = 0;
    cp->hydro.h_max = 0.f;
    cp->hydro.h_max_active = 0.f;
    cp->hydro.dx_max_part = 0.f;
    cp->hydro.dx_outside_max = 0.f;
    cp->hydro.dx_max_sort = 0.f;
    cp->hydro.dx_max_sort_offset = 0.f;
    cp->stars.h_max = 0.f;
    cp->stars.h_max_active = 0.f;
    cp->stars.h_hii_max = 0.f;
    cp->stars.h_hii_max_active = 0.f;
    cp->stars.dx_max_part = 0.f;
    cp->stars.dx_outside_max = 0.f;
    cp->stars.dx_max_sort = 0.f;
    cp->stars.dx_max_sort_offset = 0.f;
    cp->sinks.h_max = 0.f;
    cp->sinks.h_max_active = 0.f;
    cp->sinks.dx_max_part = 0.f;
    cp->black_holes.h_max = 0.f;
    cp->black_holes.h_max_active = 0.f;
    cp->black_holes.dx_max_part = 0.f;
    cp->black_holes.dx_outside_max = 0.f;
    cp->nodeID = c->nodeID;
    cp->parent = c;
    cp->top = c->top;
    cp->super = NULL;
    cp->void_super = NULL;
    cp->hydro.super = NULL;
    cp->grav.super = NULL;
    cp->flags = 0;
    cp->type = c->type;
    cp->subtype = c->subtype;
    star_formation_logger_init(&cp->stars.sfh);
#ifdef WITH_MPI
    cp->mpi.tag = -1;
#endif  // WITH_MPI
#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
    cell_assign_cell_index(cp, c);
#endif
  }
}

/**
 * @brief Create the progeny of a cell and distribute its particles among
 * them. Progeny without any particle are recycled straight away.
 *
 * @param s The #space in which the cell lives.
 * @param c The #cell to split.
 * @param buff A buffer for particle sorting, of size at least c->hydro.count
 * (or @c NULL if there are no gas particles).
 * @param sbuff A buffer for particle sorting, of size at least c->stars.count.
 * @param bbuff A buffer for particle sorting, of size at least
 *        c->black_holes.count.
 * @param gbuff A buffer for particle sorting, of size at least c->grav.count.
 * @param sink_buff A buffer for particle sorting, of size at least
 *        c->sinks.count.
 * @param tpid The ID of the threadpool thread whose cell buffer is used.
 */
static void space_split_make_progeny(struct space *s, struct cell *c,
                                     struct cell_buff *restrict buff,
                                     struct cell_buff *restrict sbuff,
                                     struct cell_buff *restrict bbuff,
                                     struct cell_buff *restrict gbuff,
                                     struct cell_buff *restrict sink_buff,
                                     const short int tpid) {

  /* Create the cell's progeny. */
  space_construct_progeny(s, c, tpid);

  /* Split the cell's particle data. */
  cell_split(c, c->hydro.parts - s->parts, c->stars.parts - s->sparts,
             c->black_holes.parts - s->bparts, c->sinks.parts - s->sinks, buff,
             sbuff, bbuff, gbuff, sink_buff);

  /* Remove any progeny with zero particles. */
  for (int k = 0; k < 8; k++) {
    struct cell *cp = c->progeny[k];
    if (cp->hydro.count == 0 && cp->grav.count == 0 && cp->stars.count == 0 &&
        cp->black_holes.count == 0 && cp->sinks.count == 0) {
      space_recycle(s, cp);
      c->progeny[k] = NULL;
    }
  }
}

/**
 * @brief Collect the multipole information of a given #cell from its
 * progenies.
 *
 * @param c The #cell.
 */
void space_split_collect_progeny_multipole(struct cell *c) {

  /* Reset everything */
  gravity_reset(c->grav.multipole);

  /* Compute CoM and bulk velocity from all progenies */
  double CoM[3] = {0., 0., 0.};
  double vel[3] = {0., 0., 0.};
  float max_delta_vel[3] = {0.f, 0.f, 0.f};
  float min_delta_vel[3] = {0.f, 0.f, 0.f};
  double mass = 0.;

  for (int k = 0; k < 8; ++k) {
    if (c->progeny[k] != NULL) {
      const struct gravity_tensors *m = c->progeny[k]->grav.multipole;

      mass += m->m_pole.M_000;

      CoM[0] += m->CoM[0] * m->m_pole.M_000;
      CoM[1] += m->CoM[1] * m->m_pole.M_000;
      CoM[2] += m->CoM[2] * m->m_pole.M_000;

      vel[0] += m->m_pole.vel[0] * m->m_pole.M_000;
      vel[1] += m->m_pole.vel[1] * m->m_pole.M_000;
      vel[2] += m->m_pole.vel[2] * m->m_pole.M_000;

      max_delta_vel[0] = max(m->m_pole.max_delta_vel[0], max_delta_vel[0]);
      max_delta_vel[1] = max(m->m_pole.max_delta_vel[1], max_delta_vel[1]);
      max_delta_vel[2] = max(m->m_pole.max_delta_vel[2], max_delta_vel[2]);

      min_delta_vel[0] = min(m->m_pole.min_delta_vel[0], min_delta_vel[0]);
      min_delta_vel[1] = min(m->m_pole.min_delta_vel[1], min_delta_vel[1]);
      min_delta_vel[2] = min(m->m_pole.min_delta_vel[2], min_delta_vel[2]);
    }
  }

  /* Final operation on the CoM and bulk velocity */
  const double inv_mass = 1. / mass;
  c->grav.multipole->CoM[0] = CoM[0] * inv_mass;
  c->grav.multipole->CoM[1] = CoM[1] * inv_mass;
  c->grav.multipole->CoM[2] = CoM[2] * inv_mass;
  c->grav.multipole->m_pole.vel[0] = vel[0] * inv_mass;
  c->grav.multipole->m_pole.vel[1] = vel[1] * inv_mass;
  c->grav.multipole->m_pole.vel[2] = vel[2] * inv_mass;

  /* Min max velocity along each axis */
  c->grav.multipole->m_pole.max_delta_vel[0] = max_delta_vel[0];
  c->grav.multipole->m_pole.max_delta_vel[1] = max_delta_vel[1];
  c->grav.multipole->m_pole.max_delta_vel[2] = max_delta_vel[2];
  c->grav.multipole->m_pole.min_delta_vel[0] = min_delta_vel[0];
  c->grav.multipole->m_pole.min_delta_vel[1] = min_delta_vel[1];
  c->grav.multipole->m_pole.min_delta_vel[2] = min_delta_vel[2];

  /* Now shift progeny multipoles and add them up */
  struct multipole temp;
  double r_max = 0.;
  for (int k = 0; k < 8; ++k) {
    if (c->progeny[k] != NULL) {
      const struct cell *cp = c->progeny[k];
      const struct multipole *m = &cp->grav.multipole->m_pole;

      /* Contribution to multipole */
      gravity_M2M(&temp, m, c->grav.multipole->CoM, cp->grav.multipole->CoM);
      gravity_multipole_add(&c->grav.multipole->m_pole, &temp);

      /* Upper limit of max CoM<->gpart distance */
      const double dx = c->grav.multipole->CoM[0] - cp->grav.multipole->CoM[0];
      const double dy = c->grav.multipole->CoM[1] - cp->grav.multipole->CoM[1];
      const double dz = c->grav.multipole->CoM[2] - cp->grav.multipole->CoM[2];
      const double r2 = dx * dx + dy * dy + dz * dz;
      r_max = max(r_max, cp->grav.multipole->r_max + sqrt(r2));
    }
  }

  /* Alternative upper limit of max CoM<->gpart distance */
  const double dx = c->grav.multipole->CoM[0] > c->loc[0] + c->width[0] / 2.
                        ? c->grav.multipole->CoM[0] - c->loc[0]
                        : c->loc[0] + c->width[0] - c->grav.multipole->CoM[0];
  const double dy = c->grav.multipole->CoM[1] > c->loc[1] + c->width[1] / 2.
                        ? c->grav.multipole->CoM[1] - c->loc[1]
                        : c->loc[1] + c->width[1] - c->grav.multipole->CoM[1];
  const double dz = c->grav.multipole->CoM[2] > c->loc[2] + c->width[2] / 2.
                        ? c->grav.multipole->CoM[2] - c->loc[2]
                        : c->loc[2] + c->width[2] - c->grav.multipole->CoM[2];

  /* Take minimum of both limits */
  c->grav.multipole->r_max = min(r_max, sqrt(dx * dx + dy * dy + dz * dz));

  /* Store the value at rebuild time */
  c->grav.multipole->r_max_rebuild = c->grav.multipole->r_max;
  c->grav.multipole->CoM_rebuild[0] = c->grav.multipole->CoM[0];
  c->grav.multipole->CoM_rebuild[1] = c->grav.multipole->CoM[1];
  c->grav.multipole->CoM_rebuild[2] = c->grav.multipole->CoM[2];
  c->grav.multipole->dx_max[0] = 0.f;
  c->grav.multipole->dx_max[1] = 0.f;
  c->grav.multipole->dx_max[2] = 0.f;

  /* Compute the multipole power */
  gravity_multipole_compute_power(&c->grav.multipole->m_pole);
}

/**
 * @brief Set the properties of a split cell (smoothing lengths, time-steps,
 * star formation history, depth and multipole) from those of its progeny,
 * which must all have been split already.
 *
 * @param s The #space in which the cell lives.
 * @param c The split #cell.
 */
static void space_split_collect_progeny(struct space *s, struct cell *c) {

  int maxdepth = 0;
  float h_max = 0.0f;
  float h_max_active = 0.0f;
  float stars_h_max = 0.f;
  float stars_h_max_active = 0.f;
  float stars_h_hii_max = 0.f;
  float stars_h_hii_max_active = 0.f;
  float black_holes_h_max = 0.f;
  float black_holes_h_max_active = 0.f;
  float sinks_h_max = 0.f;
  float sinks_h_max_active = 0.f;
  integertime_t ti_hydro_end_min = max_nr_timesteps, ti_hydro_beg_max = 0;
  integertime_t ti_rt_end_min = max_nr_timesteps, ti_rt_beg_max = 0;
  integertime_t ti_rt_min_step_size = max_nr_timesteps;
  integertime_t ti_gravity_end_min = max_nr_timesteps, ti_gravity_beg_max = 0;
  integertime_t ti_stars_end_min = max_nr_timesteps, ti_stars_beg_max = 0;
  integertime_t ti_sinks_end_min = max_nr_timesteps, ti_sinks_beg_max = 0;
  integertime_t ti_black_holes_end_min = max_nr_timesteps,
                ti_black_holes_beg_max = 0;
  integertime_t ti_hii_pass_min = max_nr_timesteps;

  for (int k = 0; k < 8; k++) {

    /* Get the progenitor */
    const struct cell *cp = c->progeny[k];
    if (cp == NULL) continue;

    /* Update the cell-wide properties */
    h_max = max(h_max, cp->hydro.h_max);
    h_max_active = max(h_max_active, cp->hydro.h_max_active);
    stars_h_max = max(stars_h_max, cp->stars.h_max);
    stars_h_max_active = max(stars_h_max_active, cp->stars.h_max_active);
    stars_h_hii_max = max(stars_h_hii_max, cp->stars.h_hii_max);
    stars_h_hii_max_active =
        max(stars_h_hii_max_active, cp->stars.h_hii_max_active);
    black_holes_h_max = max(black_holes_h_max, cp->black_holes.h_max);
    black_holes_h_max_active =
        max(black_holes_h_max_active, cp->black_holes.h_max_active);
    sinks_h_max = max(sinks_h_max, cp->sinks.h_max);
    sinks_h_max_active = max(sinks_h_max_active, cp->sinks.h_max_active);

    ti_hydro_end_min = min(ti_hydro_end_min, cp->hydro.ti_end_min);
    ti_hydro_beg_max = max(ti_hydro_beg_max, cp->hydro.ti_beg_max);
    ti_rt_end_min = min(ti_rt_end_min, cp->rt.ti_rt_end_min);
    ti_rt_beg_max = max(ti_rt_beg_max, cp->rt.ti_rt_beg_max);
    ti_rt_min_step_size = min(ti_rt_min_step_size, cp->rt.ti_rt_min_step_size);
    ti_gravity_end_min = min(ti_gravity_end_min, cp->grav.ti_end_min);
    ti_gravity_beg_max = max(ti_gravity_beg_max, cp->grav.ti_beg_max);
    ti_stars_end_min = min(ti_stars_end_min, cp->stars.ti_end_min);
    ti_stars_beg_max = max(ti_stars_beg_max, cp->stars.ti_beg_max);
    ti_hii_pass_min = min(ti_hii_pass_min, cp->stars.ti_hii_pass_min);
    ti_sinks_end_min = min(ti_sinks_end_min, cp->sinks.ti_end_min);
    ti_sinks_beg_max = max(ti_sinks_beg_max, cp->sinks.ti_beg_max);
    ti_black_holes_end_min =
        min(ti_black_holes_end_min, cp->black_holes.ti_end_min);
    ti_black_holes_beg_max =
        max(ti_black_holes_beg_max, cp->black_holes.ti_beg_max);

    star_formation_logger_add(&c->stars.sfh, &cp->stars.sfh);

    /* Increase the depth */
    maxdepth = max(maxdepth, cp->maxdepth);
  }

  /* Deal with the multipole */
  if (s->with_self_gravity) {
    space_split_collect_progeny_multipole(c);
  }

  /* Set the values for this cell. */
  c->hydro.h_max = h_max;
  c->hydro.h_max_active = h_max_active;
  c->hydro.ti_end_min = ti_hydro_end_min;
  c->hydro.ti_beg_max = ti_hydro_beg_max;
  c->rt.ti_rt_end_min = ti_rt_end_min;
  c->rt.ti_rt_beg_max = ti_rt_beg_max;
  c->rt.ti_rt_min_step_size = ti_rt_min_step_size;
  c->grav.ti_end_min = ti_gravity_end_min;
  c->grav.ti_beg_max = ti_gravity_beg_max;
  c->stars.ti_end_min = ti_stars_end_min;
  c->stars.ti_beg_max = ti_stars_beg_max;
  c->stars.ti_hii_pass_min = ti_hii_pass_min;
  c->stars.h_max = stars_h_max;
  c->stars.h_max_active = stars_h_max_active;
  c->stars.h_hii_max = stars_h_hii_max;
  c->stars.h_hii_max_active = stars_h_hii_max_active;
  c->sinks.ti_end_min = ti_sinks_end_min;
  c->sinks.ti_beg_max = ti_sinks_beg_max;
  c->sinks.h_max = sinks_h_max;
  c->sinks.h_max_active = sinks_h_max_active;
  c->black_holes.ti_end_min = ti_black_holes_end_min;
  c->black_holes.ti_beg_max = ti_black_holes_beg_max;
  c->black_holes.h_max = black_holes_h_max;
  c->black_holes.h_max_active = black_holes_h_max_active;
  c->maxdepth = maxdepth;

  /* No runner owns this cell yet. We assign those during scheduling. */
  c->owner = -1;
}

/**
 * @brief Recursively split a cell.
 *
 * @param s The #space in which the cell lives.
 * @param c The #cell to split recursively.
 * @param buff A buffer for particle sorting, should be of size at least
 *        c->hydro.count or @c NULL.
 * @param sbuff A buffer for particle sorting, should be of size at least
 *        c->stars.count or @c NULL.
 * @param bbuff A buffer for particle sorting, should be of size at least
 *        c->black_holes.count or @c NULL.
 * @param gbuff A buffer for particle sorting, should be of size at least
 *        c->grav.count or @c NULL.
 * @param sink_buff A buffer for particle sorting, should be of size at least
 *        c->sinks.count or @c NULL.
 */
void space_split_recursive(struct space *s, struct cell *c,
                           struct cell_buff *restrict buff,
                           struct cell_buff *restrict sbuff,
                           struct cell_buff *restrict bbuff,
                           struct cell_buff *restrict gbuff,
                           struct cell_buff *restrict sink_buff,
                           const short int tpid) {

#ifdef SWIFT_DEBUG_CHECKS
  /* Void cells are handled by zoom_void_split_recursive. */
  if (c->subtype == cell_subtype_void) {
    error("Void cell in space_split_recursive()");
  }
#endif

  const int count = c->hydro.count;
  const int gcount = c->grav.count;
  const int scount = c->stars.count;
  const int bcount = c->black_holes.count;
  const int sink_count = c->sinks.count;
  const int depth = c->depth;
  int maxdepth = 0;
  float h_max = 0.0f;
  float h_max_active = 0.0f;
  float stars_h_max = 0.f;
  float stars_h_max_active = 0.f;
  float stars_h_hii_max = 0.f;
  float stars_h_hii_max_active = 0.f;
  float black_holes_h_max = 0.f;
  float black_holes_h_max_active = 0.f;
  float sinks_h_max = 0.f;
  float sinks_h_max_active = 0.f;
  integertime_t ti_hydro_end_min = max_nr_timesteps, ti_hydro_beg_max = 0;
  integertime_t ti_rt_end_min = max_nr_timesteps, ti_rt_beg_max = 0;
  integertime_t ti_rt_min_step_size = max_nr_timesteps;
  integertime_t ti_gravity_end_min = max_nr_timesteps, ti_gravity_beg_max = 0;
  integertime_t ti_stars_end_min = max_nr_timesteps, ti_stars_beg_max = 0;
  integertime_t ti_sinks_end_min = max_nr_timesteps, ti_sinks_beg_max = 0;
  integertime_t ti_black_holes_end_min = max_nr_timesteps,
                ti_black_holes_beg_max = 0;
  integertime_t ti_hii_pass_min = max_nr_timesteps;
  struct part *parts = c->hydro.parts;
  struct gpart *gparts = c->grav.parts;
  struct spart *sparts = c->stars.parts;
  struct bpart *bparts = c->black_holes.parts;
  struct xpart *xparts = c->hydro.xparts;
  struct sink *sinks = c->sinks.parts;
  struct engine *e = s->e;
  const integertime_t ti_current = e->ti_current;
  const int with_rt = e->policy & engine_policy_rt;

  /* Record the id of the thread splitting a top-level cell. Top-level cells
   * are never returned to a cell buffer, so this is informative only. */
  if (depth == 0) c->tpid = tpid;

  /* If the buff is NULL, allocate it, and remember to free it. */
  const int allocate_buffer = (buff == NULL && gbuff == NULL && sbuff == NULL &&
                               bbuff == NULL && sink_buff == NULL);
  if (allocate_buffer && space_split_cell_needs_split(s, c)) {
    space_split_allocate_and_fill_buffers(c, &buff, &sbuff, &bbuff, &gbuff,
                                          &sink_buff);
  }

  /* If the depth is too large, we have a problem and should stop. */
  if (depth > space_cell_maxdepth) {
    error(
        "Exceeded maximum depth (%d) when splitting cells, aborting. This is "
        "most likely due to having too many particles at the exact same "
        "position, making the construction of a tree impossible.",
        space_cell_maxdepth);
  }

  /* Split or let it be? */
  if (space_split_cell_needs_split(s, c)) {

    /* Create the progeny and distribute the particles among them */
    space_split_make_progeny(s, c, buff, sbuff, bbuff, gbuff, sink_buff, tpid);

    /* Buffers for the progenitors */
    struct cell_buff *progeny_buff = buff, *progeny_gbuff = gbuff,
                     *progeny_sbuff = sbuff, *progeny_bbuff = bbuff,
                     *progeny_sink_buff = sink_buff;

    for (int k = 0; k < 8; k++) {

      /* Get the progenitor */
      struct cell *cp = c->progeny[k];
      if (cp == NULL) continue;

      /* Recurse */
      space_split_recursive(s, cp, progeny_buff, progeny_sbuff, progeny_bbuff,
                            progeny_gbuff, progeny_sink_buff, tpid);

      /* Update the pointers in the buffers */
      progeny_buff += cp->hydro.count;
      progeny_gbuff += cp->grav.count;
      progeny_sbuff += cp->stars.count;
      progeny_bbuff += cp->black_holes.count;
      progeny_sink_buff += cp->sinks.count;
    }

    /* Collect the properties of the progeny */
    space_split_collect_progeny(s, c);

  } /* Split or let it be? */

  /* Otherwise, collect the data from the particles this cell. */
  else {

    /* Clear the progeny. */
    bzero(c->progeny, sizeof(struct cell *) * 8);
    c->split = 0;
    maxdepth = c->depth;

    ti_hydro_end_min = max_nr_timesteps;
    ti_hydro_beg_max = 0;

    ti_gravity_end_min = max_nr_timesteps;
    ti_gravity_beg_max = 0;

    ti_stars_end_min = max_nr_timesteps;
    ti_stars_beg_max = 0;
    ti_hii_pass_min = max_nr_timesteps;

    ti_black_holes_end_min = max_nr_timesteps;
    ti_black_holes_beg_max = 0;

    ti_rt_end_min = max_nr_timesteps;
    ti_rt_beg_max = 0;
    ti_rt_min_step_size = max_nr_timesteps;

    /* parts: Get dt_min/dt_max and h_max. */
    for (int k = 0; k < count; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (parts[k].time_bin == time_bin_not_created)
        error("Extra particle present in space_split()");
      if (parts[k].time_bin == time_bin_inhibited)
        error("Inhibited particle present in space_split()");
#endif

      /* When does this particle's time-step start and end? */
      const timebin_t time_bin = parts[k].time_bin;
      const timebin_t time_bin_rt = parts[k].rt_time_data.time_bin;
      const integertime_t ti_end = get_integer_time_end(ti_current, time_bin);
      const integertime_t ti_beg = get_integer_time_begin(ti_current, time_bin);

      ti_hydro_end_min = min(ti_hydro_end_min, ti_end);
      ti_hydro_beg_max = max(ti_hydro_beg_max, ti_beg);

      if (with_rt) {
        /* Contrary to other physics, RT doesn't have its own particle type.
         * So collect time step data from particles only when we're running
         * with RT. Otherwise, we may find cells which are active or in
         * impossible timezones. Skipping this check results in cells having
         * RT times = max_nr_timesteps or zero, respecively. */
        const integertime_t ti_rt_end =
            get_integer_time_end(ti_current, time_bin_rt);
        const integertime_t ti_rt_beg =
            get_integer_time_begin(ti_current, time_bin_rt);
        const integertime_t ti_rt_step = get_integer_timestep(time_bin_rt);
        ti_rt_end_min = min(ti_rt_end_min, ti_rt_end);
        ti_rt_beg_max = max(ti_rt_beg_max, ti_rt_beg);
        ti_rt_min_step_size = min(ti_rt_min_step_size, ti_rt_step);
      }

      h_max = max(h_max, parts[k].h);

      if (part_is_active(&parts[k], e))
        h_max_active = max(h_max_active, parts[k].h);

      cell_set_part_h_depth(&parts[k], c);

      /* Collect SFR from the particles after rebuilt */
      star_formation_logger_log_inactive_part(&parts[k], &xparts[k],
                                              &c->stars.sfh);
    }

    /* xparts: Reset x_diff */
    for (int k = 0; k < count; k++) {
      xparts[k].x_diff[0] = 0.f;
      xparts[k].x_diff[1] = 0.f;
      xparts[k].x_diff[2] = 0.f;
    }

    /* gparts: Get dt_min/dt_max. */
    for (int k = 0; k < gcount; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (gparts[k].time_bin == time_bin_not_created)
        error("Extra g-particle present in space_split()");
      if (gparts[k].time_bin == time_bin_inhibited)
        error("Inhibited g-particle present in space_split()");
#endif

      /* When does this particle's time-step start and end? */
      const timebin_t time_bin = gparts[k].time_bin;
      const integertime_t ti_end = get_integer_time_end(ti_current, time_bin);
      const integertime_t ti_beg = get_integer_time_begin(ti_current, time_bin);

      ti_gravity_end_min = min(ti_gravity_end_min, ti_end);
      ti_gravity_beg_max = max(ti_gravity_beg_max, ti_beg);
    }

    /* sparts: Get dt_min/dt_max */
    for (int k = 0; k < scount; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (sparts[k].time_bin == time_bin_not_created)
        error("Extra s-particle present in space_split()");
      if (sparts[k].time_bin == time_bin_inhibited)
        error("Inhibited s-particle present in space_split()");
#endif

      /* When does this particle's time-step start and end? */
      const timebin_t time_bin = sparts[k].time_bin;
      const integertime_t ti_end = get_integer_time_end(ti_current, time_bin);
      const integertime_t ti_beg = get_integer_time_begin(ti_current, time_bin);

      ti_stars_end_min = min(ti_stars_end_min, ti_end);
      ti_stars_beg_max = max(ti_stars_beg_max, ti_beg);
      ti_hii_pass_min = min(ti_hii_pass_min,
                            runner_hii_star_pass_time(&sparts[k], e, ti_end));

      stars_h_max = max(stars_h_max, sparts[k].h);
      stars_h_hii_max =
          max(stars_h_hii_max, stars_get_hii_search_length(&sparts[k]));

      if (spart_is_active(&sparts[k], e)) {
        stars_h_max_active = max(stars_h_max_active, sparts[k].h);
        stars_h_hii_max_active = max(stars_h_hii_max_active,
                                     stars_get_hii_search_length(&sparts[k]));
      }

      cell_set_spart_h_depth(&sparts[k], c);

      /* Reset x_diff */
      sparts[k].x_diff[0] = 0.f;
      sparts[k].x_diff[1] = 0.f;
      sparts[k].x_diff[2] = 0.f;
    }

    /* sinks: Get dt_min/dt_max */
    for (int k = 0; k < sink_count; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (sinks[k].time_bin == time_bin_not_created)
        error("Extra sink-particle present in space_split()");
      if (sinks[k].time_bin == time_bin_inhibited)
        error("Inhibited sink-particle present in space_split()");
#endif

      /* When does this particle's time-step start and end? */
      const timebin_t time_bin = sinks[k].time_bin;
      const integertime_t ti_end = get_integer_time_end(ti_current, time_bin);
      const integertime_t ti_beg = get_integer_time_begin(ti_current, time_bin);

      ti_sinks_end_min = min(ti_sinks_end_min, ti_end);
      ti_sinks_beg_max = max(ti_sinks_beg_max, ti_beg);

      sinks_h_max = max(sinks_h_max, sinks[k].h);

      if (sink_is_active(&sinks[k], e))
        sinks_h_max_active = max(sinks_h_max_active, sinks[k].h);

      cell_set_sink_h_depth(&sinks[k], c);

      /* Collect SFR from the particles after rebuilt */
      star_formation_logger_log_inactive_sink(&sinks[k], &c->stars.sfh);

      /* Reset x_diff */
      sinks[k].x_diff[0] = 0.f;
      sinks[k].x_diff[1] = 0.f;
      sinks[k].x_diff[2] = 0.f;
    }

    /* bparts: Get dt_min/dt_max */
    for (int k = 0; k < bcount; k++) {
#ifdef SWIFT_DEBUG_CHECKS
      if (bparts[k].time_bin == time_bin_not_created)
        error("Extra b-particle present in space_split()");
      if (bparts[k].time_bin == time_bin_inhibited)
        error("Inhibited b-particle present in space_split()");
#endif

      /* When does this particle's time-step start and end? */
      const timebin_t time_bin = bparts[k].time_bin;
      const integertime_t ti_end = get_integer_time_end(ti_current, time_bin);
      const integertime_t ti_beg = get_integer_time_begin(ti_current, time_bin);

      ti_black_holes_end_min = min(ti_black_holes_end_min, ti_end);
      ti_black_holes_beg_max = max(ti_black_holes_beg_max, ti_beg);

      black_holes_h_max = max(black_holes_h_max, bparts[k].h);

      if (bpart_is_active(&bparts[k], e))
        black_holes_h_max_active = max(black_holes_h_max_active, bparts[k].h);

      cell_set_bpart_h_depth(&bparts[k], c);

      /* Reset x_diff */
      bparts[k].x_diff[0] = 0.f;
      bparts[k].x_diff[1] = 0.f;
      bparts[k].x_diff[2] = 0.f;
    }

    /* Construct the multipole and the centre of mass*/
    if (s->with_self_gravity) {
      if (gcount > 0) {

        gravity_P2M(c->grav.multipole, c->grav.parts, c->grav.count,
                    e->gravity_properties);

        /* Compute the multipole power */
        gravity_multipole_compute_power(&c->grav.multipole->m_pole);

      } else {

        /* No gparts in that leaf cell */

        /* Set the values to something sensible */
        gravity_multipole_init(&c->grav.multipole->m_pole);
        if (c->nodeID == engine_rank) {
          c->grav.multipole->CoM[0] = c->loc[0] + c->width[0] / 2.;
          c->grav.multipole->CoM[1] = c->loc[1] + c->width[1] / 2.;
          c->grav.multipole->CoM[2] = c->loc[2] + c->width[2] / 2.;
          c->grav.multipole->r_max = 0.;
        }
      }

      /* Store the value at rebuild time */
      c->grav.multipole->r_max_rebuild = c->grav.multipole->r_max;
      c->grav.multipole->CoM_rebuild[0] = c->grav.multipole->CoM[0];
      c->grav.multipole->CoM_rebuild[1] = c->grav.multipole->CoM[1];
      c->grav.multipole->CoM_rebuild[2] = c->grav.multipole->CoM[2];
      c->grav.multipole->dx_max[0] = 0.f;
      c->grav.multipole->dx_max[1] = 0.f;
      c->grav.multipole->dx_max[2] = 0.f;
    }

    /* Set the values for this cell. */
    c->hydro.h_max = h_max;
    c->hydro.h_max_active = h_max_active;
    c->hydro.ti_end_min = ti_hydro_end_min;
    c->hydro.ti_beg_max = ti_hydro_beg_max;
    c->rt.ti_rt_end_min = ti_rt_end_min;
    c->rt.ti_rt_beg_max = ti_rt_beg_max;
    c->rt.ti_rt_min_step_size = ti_rt_min_step_size;
    c->grav.ti_end_min = ti_gravity_end_min;
    c->grav.ti_beg_max = ti_gravity_beg_max;
    c->stars.ti_end_min = ti_stars_end_min;
    c->stars.ti_beg_max = ti_stars_beg_max;
    c->stars.ti_hii_pass_min = ti_hii_pass_min;
    c->stars.h_max = stars_h_max;
    c->stars.h_max_active = stars_h_max_active;
    c->stars.h_hii_max = stars_h_hii_max;
    c->stars.h_hii_max_active = stars_h_hii_max_active;
    c->sinks.ti_end_min = ti_sinks_end_min;
    c->sinks.ti_beg_max = ti_sinks_beg_max;
    c->sinks.h_max = sinks_h_max;
    c->sinks.h_max_active = sinks_h_max_active;
    c->black_holes.ti_end_min = ti_black_holes_end_min;
    c->black_holes.ti_beg_max = ti_black_holes_beg_max;
    c->black_holes.h_max = black_holes_h_max;
    c->black_holes.h_max_active = black_holes_h_max_active;
    c->maxdepth = maxdepth;

    /* No runner owns this cell yet. We assign those during scheduling. */
    c->owner = -1;
  }

  /* Store the global max depth */
  if (c->depth == 0) atomic_max(&s->maxdepth, c->maxdepth);
  if (c->depth == 0 && c->type == cell_type_zoom) {
    atomic_max(&s->zoom_props->zoom_maxdepth, c->maxdepth);
  }
  if (c->depth == 0 && c->type == cell_type_bkg) {
    atomic_max(&s->zoom_props->bkg_maxdepth, c->maxdepth);
  }

  /* Clean up. */
  if (allocate_buffer) {
    if (buff != NULL) swift_free("tempbuff", buff);
    if (gbuff != NULL) swift_free("tempgbuff", gbuff);
    if (sbuff != NULL) swift_free("tempsbuff", sbuff);
    if (bbuff != NULL) swift_free("tempbbuff", bbuff);
    if (sink_buff != NULL) swift_free("temp_sink_buff", sink_buff);
  }
}

/**
 * @brief Check the trees of some split top-level cells and collect the
 * global information about their multipoles.
 *
 * @param s The #space.
 * @param cell_indices The indices of the top-level cells.
 * @param num_cells The number of cells.
 */
static void space_split_collect_top_info(struct space *s,
                                         const int *cell_indices,
                                         const int num_cells) {

  const struct cell *cells_top = s->cells_top;

  /* Collect some global information about the top-level m-poles */
  float min_a_grav = FLT_MAX;
  float max_softening = 0.f;
  float max_mpole_power[SELF_GRAVITY_MULTIPOLE_ORDER + 1] = {0.f};

  for (int ind = 0; ind < num_cells; ind++) {
    const struct cell *c = &cells_top[cell_indices[ind]];

#ifdef SWIFT_DEBUG_CHECKS
    /* All cells and particles should have consistent h_max values. */
    int depth = 0;
    if (!checkCellhdxmax(c, &depth)) message("    at cell depth %d", depth);
#endif

    if (s->with_self_gravity) {
      min_a_grav =
          min(min_a_grav, c->grav.multipole->m_pole.min_old_a_grav_norm);
      max_softening =
          max(max_softening, c->grav.multipole->m_pole.max_softening);
      for (int n = 0; n < SELF_GRAVITY_MULTIPOLE_ORDER + 1; ++n)
        max_mpole_power[n] =
            max(max_mpole_power[n], c->grav.multipole->m_pole.power[n]);
    }
  }

  atomic_min_f(&s->min_a_grav, min_a_grav);
  atomic_max_f(&s->max_softening, max_softening);
  for (int n = 0; n < SELF_GRAVITY_MULTIPOLE_ORDER + 1; ++n)
    atomic_max_f(&s->max_mpole_power[n], max_mpole_power[n]);
}

/**
 * @brief #threadpool mapper function to split cells if they contain
 *        too many particles.
 *
 * @param map_data Pointer towards the top-cells.
 * @param num_cells The number of cells to treat.
 * @param extra_data Pointers to the #space.
 */
void space_split_mapper(void *map_data, int num_cells, void *extra_data) {

  /* Unpack the inputs. */
  struct space *s = (struct space *)extra_data;
  const int *local_cells_with_particles = (int *)map_data;

  /* Threadpool id of current thread. */
  const short int tpid = threadpool_gettid();

  /* Split the non-empty cells */
  for (int ind = 0; ind < num_cells; ind++) {
    struct cell *c = &s->cells_top[local_cells_with_particles[ind]];
    space_split_recursive(s, c, NULL, NULL, NULL, NULL, NULL, tpid);
  }

  /* Check them and collect their global information */
  space_split_collect_top_info(s, local_cells_with_particles, num_cells);
}

/*! Number of independent sub-trees per thread into which the top-level
 * cells too large for a single thread are cut (see space_split_large_cells()).
 */
#define space_split_subtrees_per_thread 8

/*! A top-level cell is split by all the threads together only if its
 * estimated cost exceeds this factor times one thread's share of the total
 * cost. */
#define space_split_large_cell_factor 2.

/**
 * @brief A cell being split by space_split_large_cells(), the parts of the
 * sorting buffers holding its particles, and its number of particles.
 */
struct space_split_item {
  struct cell *c;
  struct cell_buff *buff, *sbuff, *bbuff, *gbuff, *sink_buff;
  long long load;

  /*! Is this a top-level cell split whole by one thread (no buffers)? */
  int whole_cell_in_one_thread;
};

/**
 * @brief An estimate of the amount of work in a cell for the split.
 *
 * With self-gravity, the number of #gpart. Otherwise, the total number of
 * gas, star, black hole and sink particles. Unlike
 * space_split_cell_needs_split(), this counts all the particles that will be
 * sorted, not only those deciding whether the cell is split.
 *
 * @param s The #space.
 * @param c The #cell.
 */
static long long space_split_cell_load(const struct space *s,
                                       const struct cell *c) {

  if (s->with_self_gravity) {
    return c->grav.count;
  } else {
    return (long long)c->hydro.count + c->stars.count + c->black_holes.count +
           c->sinks.count;
  }
}

/**
 * @brief An estimate of the cost of splitting a whole cell on one thread.
 *
 * Every level of the tree sorts all the particles of the cell once, so the
 * cost is the load times the number of levels the tree will have.
 *
 * @param s The #space.
 * @param c The #cell.
 */
static double space_split_cell_cost(const struct space *s,
                                    const struct cell *c) {

  const double load = (double)space_split_cell_load(s, c);
  const double levels = load > space_splitsize
                            ? 1. + ceil(log(load / space_splitsize) / log(8.))
                            : 1.;
  return load * levels;
}

/**
 * @brief Append an item to a list of #space_split_item, growing it if needed.
 *
 * @param list The list.
 * @param count The number of items in the list.
 * @param size The allocated size of the list.
 * @param item The item to append.
 */
static void space_split_item_push(struct space_split_item **list, int *count,
                                  int *size,
                                  const struct space_split_item *item) {

  if (*count == *size) {
    *size = *size > 0 ? 2 * *size : 64;
    *list = (struct space_split_item *)realloc(
        *list, *size * sizeof(struct space_split_item));
    if (*list == NULL) error("Failed to allocate the split work list.");
  }
  (*list)[(*count)++] = *item;
}

/**
 * @brief Sort #space_split_item by decreasing load.
 */
static int space_split_item_cmp(const void *a, const void *b) {
  const long long la = ((const struct space_split_item *)a)->load;
  const long long lb = ((const struct space_split_item *)b)->load;
  return (la < lb) - (la > lb);
}

/**
 * @brief The particles whose positions are copied into a sorting buffer by
 * the mappers below.
 */
struct space_split_copy_data {
  const void *particles;
  const struct cell_buff *buff;
};

/* Mappers copying the positions of the particles of one type into a sorting
 * buffer, as space_split_recursive() does for a top-level cell. */
#ifdef SWIFT_DEBUG_CHECKS
#define SPACE_SPLIT_CHECK_TIME_BIN(p)                     \
  if ((p)->time_bin == time_bin_inhibited)                \
    error("Inhibited particle present in space_split()"); \
  if ((p)->time_bin == time_bin_not_created)              \
    error("Extra particle present in space_split()");
#else
#define SPACE_SPLIT_CHECK_TIME_BIN(p)
#endif
#define SPACE_SPLIT_COPY_MAPPER(NAME, TYPE)                                \
  static void NAME(void *map_data, int num_elements, void *extra_data) {   \
    const struct space_split_copy_data *d =                                \
        (const struct space_split_copy_data *)extra_data;                  \
    struct cell_buff *buff = (struct cell_buff *)map_data;                 \
    const TYPE *particles = (const TYPE *)d->particles + (buff - d->buff); \
    for (int k = 0; k < num_elements; k++) {                               \
      SPACE_SPLIT_CHECK_TIME_BIN(&particles[k])                            \
      buff[k].x[0] = particles[k].x[0];                                    \
      buff[k].x[1] = particles[k].x[1];                                    \
      buff[k].x[2] = particles[k].x[2];                                    \
    }                                                                      \
  }
SPACE_SPLIT_COPY_MAPPER(space_split_copy_parts_mapper, struct part)
SPACE_SPLIT_COPY_MAPPER(space_split_copy_gparts_mapper, struct gpart)
SPACE_SPLIT_COPY_MAPPER(space_split_copy_sparts_mapper, struct spart)
SPACE_SPLIT_COPY_MAPPER(space_split_copy_bparts_mapper, struct bpart)
SPACE_SPLIT_COPY_MAPPER(space_split_copy_sinks_mapper, struct sink)

/**
 * @brief Allocate a sorting buffer and copy the positions of the particles
 * into it using all the threads.
 *
 * @param s The #space.
 * @param label The label of the allocation.
 * @param particles The particles.
 * @param count The number of particles.
 * @param mapper The mapper copying the positions of this type of particles.
 *
 * @return The buffer, or @c NULL if there are no particles.
 */
static struct cell_buff *space_split_copy_positions(
    struct space *s, const char *label, const void *particles, const int count,
    threadpool_map_function mapper) {

  if (count == 0) return NULL;

  struct cell_buff *buff = NULL;
  if (swift_memalign(label, (void **)&buff, SWIFT_STRUCT_ALIGNMENT,
                     sizeof(struct cell_buff) * count) != 0)
    error("Failed to allocate temporary indices.");

  struct space_split_copy_data data = {particles, buff};
  threadpool_map(&s->e->threadpool, mapper, buff, count,
                 sizeof(struct cell_buff), threadpool_auto_chunk_size, &data);
  return buff;
}

/**
 * @brief #threadpool mapper function creating the progeny of a list of cells
 * and distributing their particles among them (one level of the tree).
 *
 * @param map_data Pointer towards the #space_split_item of the cells.
 * @param num_elements The number of cells to treat.
 * @param extra_data Pointer to the #space.
 */
static void space_split_level_mapper(void *map_data, int num_elements,
                                     void *extra_data) {

  struct space *s = (struct space *)extra_data;
  struct space_split_item *items = (struct space_split_item *)map_data;

  /* Threadpool id of current thread. */
  const short int tpid = threadpool_gettid();

  for (int k = 0; k < num_elements; k++) {
    struct space_split_item *item = &items[k];

    /* A small top-level cell: split it all here, as space_split_mapper()
     * does. */
    if (item->whole_cell_in_one_thread) {
      space_split_recursive(s, item->c, NULL, NULL, NULL, NULL, NULL, tpid);
      continue;
    }

    if (item->c->depth > space_cell_maxdepth)
      error(
          "Exceeded maximum depth (%d) when splitting cells, aborting. This "
          "is most likely due to having too many particles at the exact same "
          "position, making the construction of a tree impossible.",
          space_cell_maxdepth);

    space_split_make_progeny(s, item->c, item->buff, item->sbuff, item->bbuff,
                             item->gbuff, item->sink_buff, tpid);
  }
}

/**
 * @brief #threadpool mapper function splitting a list of cells recursively.
 *
 * @param map_data Pointer towards the #space_split_item of the cells.
 * @param num_elements The number of cells to treat.
 * @param extra_data Pointer to the #space.
 */
static void space_split_subtrees_mapper(void *map_data, int num_elements,
                                        void *extra_data) {

  struct space *s = (struct space *)extra_data;
  struct space_split_item *items = (struct space_split_item *)map_data;

  /* Threadpool id of current thread. */
  const short int tpid = threadpool_gettid();

  for (int k = 0; k < num_elements; k++) {
    struct space_split_item *item = &items[k];
    space_split_recursive(s, item->c, item->buff, item->sbuff, item->bbuff,
                          item->gbuff, item->sink_buff, tpid);
  }
}

/**
 * @brief Split the top-level cells holding too many particles to be split by
 * a single thread, all together and using all the threads, along with the
 * other top-level cells.
 *
 * Produces the same trees and the same order of the particles as
 * space_split_recursive(). The positions of the particles of the large cells
 * are copied into sorting buffers in parallel. The tops of the trees of all
 * the large cells are then split level by level, all the cells of a level in
 * parallel. The first level also holds the small cells, which are split whole
 * by one thread each while the large cells are cut, largest first. The large
 * cells are cut until every remaining cell either does not need splitting or
 * has a load (see space_split_cell_load()) of at most max(L /
 * (space_split_subtrees_per_thread x number of threads), space_splitsize),
 * with L the total load of the large cells. These independent sub-trees are
 * split recursively in
 * parallel, largest first. Finally, the properties of the cells of the tops of
 * the trees are collected from their progeny, deepest first.
 *
 * Must not be called from within a threadpool mapper.
 *
 * @param s The #space.
 * @param large_cells The indices of the large top-level cells, which must all
 * need to be split.
 * @param nr_large The number of large cells. It may be 0, in which case the
 * small cells are only split whole, largest first.
 * @param small_cells The indices of the other top-level cells.
 * @param nr_small The number of other cells.
 */
static void space_split_large_cells(struct space *s, const int *large_cells,
                                    const int nr_large, const int *small_cells,
                                    const int nr_small) {

  const int nr_threads = s->e->threadpool.num_threads;

  struct space_split_item *level = NULL, *next = NULL, *subtrees = NULL;
  struct cell **top_cells = NULL;
  int level_count = 0, level_size = 0, next_count = 0, next_size = 0;
  int subtrees_count = 0, subtrees_size = 0, top_cells_count = 0;

  /* The large cells, with sorting buffers holding the positions of their
   * particles, start the first level */
  long long large_load = 0;
  for (int k = 0; k < nr_large; k++) {
    struct cell *c = &s->cells_top[large_cells[k]];

    /* Set the top level cell tpid. space_split_recursive() records the id of
     * the thread splitting the cell, but this function runs on the main
     * thread outside any threadpool mapper, where threadpool_gettid() must
     * not be called: it would read the id stored by the last
     * threadpool_map() call, a local variable of a function that has
     * returned. Top-level cells are never returned to a cell buffer, so any
     * valid id will do. */
    c->tpid = 0;

    struct space_split_item top;
    top.c = c;
    top.whole_cell_in_one_thread = 0;
    top.load = space_split_cell_load(s, c);
    top.buff = space_split_copy_positions(s, "tempbuff", c->hydro.parts,
                                          c->hydro.count,
                                          space_split_copy_parts_mapper);
    top.gbuff =
        space_split_copy_positions(s, "tempgbuff", c->grav.parts, c->grav.count,
                                   space_split_copy_gparts_mapper);
    top.sbuff = space_split_copy_positions(s, "tempsbuff", c->stars.parts,
                                           c->stars.count,
                                           space_split_copy_sparts_mapper);
    top.bbuff = space_split_copy_positions(s, "tempbbuff", c->black_holes.parts,
                                           c->black_holes.count,
                                           space_split_copy_bparts_mapper);
    top.sink_buff = space_split_copy_positions(s, "temp_sink_buff",
                                               c->sinks.parts, c->sinks.count,
                                               space_split_copy_sinks_mapper);
    space_split_item_push(&level, &level_count, &level_size, &top);
    large_load += top.load;
  }

  /* Keep the buffers of the large cells to free them at the end */
  struct space_split_item *tops = NULL;
  if (nr_large > 0) {
    tops = (struct space_split_item *)malloc(nr_large *
                                             sizeof(struct space_split_item));
    if (tops == NULL) error("Failed to allocate the split work list.");
    memcpy(tops, level, nr_large * sizeof(struct space_split_item));

    /* Largest first */
    qsort(level, nr_large, sizeof(struct space_split_item),
          space_split_item_cmp);
  }

  /* Then the small cells, largest first, split whole */
  for (int k = 0; k < nr_small; k++) {
    struct space_split_item item;
    bzero(&item, sizeof(item));
    item.c = &s->cells_top[small_cells[k]];
    item.whole_cell_in_one_thread = 1;
    item.load = space_split_cell_load(s, item.c);
    space_split_item_push(&level, &level_count, &level_size, &item);
  }
  qsort(level + nr_large, nr_small, sizeof(struct space_split_item),
        space_split_item_cmp);

  /* Largest number of particles in an independent sub-tree */
  const long long max_subtree_load =
      max(large_load / (space_split_subtrees_per_thread * nr_threads),
          (long long)space_splitsize);

  /* Split the tops of the trees level by level */
  while (level_count > 0) {

    /* Create the progeny of all the cells of this level */
    threadpool_map(&s->e->threadpool, space_split_level_mapper, level,
                   level_count, sizeof(struct space_split_item),
                   /*chunk=*/1, s);

    /* Remember the cells of the tops of the trees */
    top_cells = (struct cell **)realloc(
        top_cells, (top_cells_count + level_count) * sizeof(struct cell *));
    if (top_cells == NULL) error("Failed to allocate the split work list.");

    next_count = 0;
    for (int i = 0; i < level_count; i++) {
      const struct space_split_item *item = &level[i];

      /* Small cells are done */
      if (item->whole_cell_in_one_thread) continue;

      top_cells[top_cells_count++] = item->c;

      /* Buffers for the progenitors */
      struct space_split_item progeny = *item;
      for (int k = 0; k < 8; k++) {

        struct cell *cp = item->c->progeny[k];
        if (cp == NULL) continue;
        progeny.c = cp;
        progeny.load = space_split_cell_load(s, cp);

        /* Split it further here or as an independent sub-tree? */
        if (space_split_cell_needs_split(s, cp) &&
            progeny.load > max_subtree_load)
          space_split_item_push(&next, &next_count, &next_size, &progeny);
        else
          space_split_item_push(&subtrees, &subtrees_count, &subtrees_size,
                                &progeny);

        /* Update the pointers in the buffers */
        progeny.buff += cp->hydro.count;
        progeny.gbuff += cp->grav.count;
        progeny.sbuff += cp->stars.count;
        progeny.bbuff += cp->black_holes.count;
        progeny.sink_buff += cp->sinks.count;
      }
    }

    /* Move to the next level */
    struct space_split_item *temp = level;
    level = next;
    next = temp;
    level_count = next_count;
    const int temp_size = level_size;
    level_size = next_size;
    next_size = temp_size;
  }

  /* Split the independent sub-trees, largest first */
  qsort(subtrees, subtrees_count, sizeof(struct space_split_item),
        space_split_item_cmp);
  threadpool_map(&s->e->threadpool, space_split_subtrees_mapper, subtrees,
                 subtrees_count, sizeof(struct space_split_item),
                 /*chunk=*/1, s);

  /* Collect the properties of the tops of the trees, deepest cells first
   * (the progeny of a cell are always further down the list) */
  for (int i = top_cells_count - 1; i >= 0; i--)
    space_split_collect_progeny(s, top_cells[i]);

  /* Store the global max depth */
  for (int k = 0; k < nr_large; k++) {
    const struct cell *c = &s->cells_top[large_cells[k]];
    atomic_max(&s->maxdepth, c->maxdepth);
    if (c->type == cell_type_zoom) {
      atomic_max(&s->zoom_props->zoom_maxdepth, c->maxdepth);
    }
    if (c->type == cell_type_bkg) {
      atomic_max(&s->zoom_props->bkg_maxdepth, c->maxdepth);
    }
  }

  /* Clean up. */
  free(level);
  free(next);
  free(subtrees);
  free(top_cells);
  for (int k = 0; k < nr_large; k++) {
    if (tops[k].buff != NULL) swift_free("tempbuff", tops[k].buff);
    if (tops[k].gbuff != NULL) swift_free("tempgbuff", tops[k].gbuff);
    if (tops[k].sbuff != NULL) swift_free("tempsbuff", tops[k].sbuff);
    if (tops[k].bbuff != NULL) swift_free("tempbbuff", tops[k].bbuff);
    if (tops[k].sink_buff != NULL)
      swift_free("temp_sink_buff", tops[k].sink_buff);
  }
  free(tops);
}

/**
 * @brief Split the particles of a list of top-level cells between the cells
 * of their hierarchies.
 *
 * The cells that need splitting and whose cost (see space_split_cell_cost())
 * exceeds space_split_large_cell_factor times a thread's share of the total
 * cost are split together by all the threads in space_split_large_cells().
 * All the other cells are split whole, each by a single thread, largest first.
 *
 * @param s The #space.
 * @param cell_indices The indices of the top-level cells to split.
 * @param nr_cells The number of top-level cells to split.
 * @param verbose Are we talkative ?
 */
static void space_split_top_cells(struct space *s, const int *cell_indices,
                                  const int nr_cells, int verbose) {

  /* Find the top-level cells costing clearly more than a thread's share of
   * the work: they are split together using all the threads. */
  const int nr_threads = s->e->threadpool.num_threads;
  double total_cost = 0., max_cost = 0.;
  for (int k = 0; k < nr_cells; k++) {
    const double cost =
        space_split_cell_cost(s, &s->cells_top[cell_indices[k]]);
    total_cost += cost;
    max_cost = max(max_cost, cost);
  }
  const double thread_share = total_cost / nr_threads;

  int *small_cells = (int *)malloc(nr_cells * sizeof(int));
  int *large_cells = (int *)malloc(nr_cells * sizeof(int));
  if (small_cells == NULL || large_cells == NULL)
    error("Failed to allocate the lists of top-level cells.");

  /* Now populate both lists of top-level cells */
  int nr_small = 0, nr_large = 0;
  for (int k = 0; k < nr_cells; k++) {
    const int ind = cell_indices[k];
    const struct cell *c = &s->cells_top[ind];

    /* Cells which need splitting and cost clearly more than a thread's share
     * go in the large cells list. */
    if (nr_threads > 1 && space_split_cell_needs_split(s, c) &&
        space_split_cell_cost(s, c) >
            space_split_large_cell_factor * thread_share) {
      large_cells[nr_large++] = ind;
    } else {
      small_cells[nr_small++] = ind;
    }
  }

  if (nr_threads == 1 || nr_cells == 0) {

    /* All the cells are split in turn */
    threadpool_map(&s->e->threadpool, space_split_mapper, small_cells, nr_small,
                   sizeof(int), threadpool_auto_chunk_size, s);

  } else {

    /* The large cells (if any) are split together using all the threads, the
     * small ones alongside, whole and largest first */
    space_split_large_cells(s, large_cells, nr_large, small_cells, nr_small);

    /* Check the trees and collect their global information */
    space_split_collect_top_info(s, cell_indices, nr_cells);
  }

  free(small_cells);
  free(large_cells);

  if (verbose) {
    message(
        "%d of %d top-level cells split by all the threads (largest cell cost: "
        "%.2f x a thread's share, threshold: %.2f).",
        nr_large, nr_cells, thread_share > 0. ? max_cost / thread_share : 0.,
        space_split_large_cell_factor);
  }
}

/**
 * @brief Split particles between cells of a hierarchy.
 *
 * Only do this for the local non-empty top-level cells, in parallel using
 * the threads in the #threadpool (see space_split_top_cells()). When running
 * with a zoom region the zoom and background cell grids are split one after
 * the other.
 *
 * @param s The #space.
 * @param verbose Are we talkative ?
 */
void space_split(struct space *s, int verbose) {

  const ticks tic = getticks();

  s->min_a_grav = FLT_MAX;
  s->max_softening = 0.f;
  bzero(s->max_mpole_power, (SELF_GRAVITY_MULTIPOLE_ORDER + 1) * sizeof(float));

  if (!s->with_zoom_region) {

    space_split_top_cells(s, s->local_cells_with_particles_top,
                          s->nr_local_cells_with_particles, verbose);

  }

  /* When running with a zoom region we do each cell grid individually. */
  else {

    const ticks zoom_tic = getticks();

    /* Create the cell tree for zoom cells and populate their multipoles. */
    space_split_top_cells(s, s->zoom_props->local_zoom_cells_with_particles_top,
                          s->zoom_props->nr_local_zoom_cells_with_particles,
                          verbose);

    if (verbose)
      message("Zoom cell tree and multipole construction took %.3f %s.",
              clocks_from_ticks(getticks() - zoom_tic), clocks_getunit());

    const ticks bkg_tic = getticks();

    /* Create the background cell trees and populate their multipoles. */
    space_split_top_cells(s, s->zoom_props->local_bkg_cells_with_particles_top,
                          s->zoom_props->nr_local_bkg_cells_with_particles,
                          verbose);

    if (verbose)
      message("Background cell tree and multipole construction took %.3f %s.",
              clocks_from_ticks(getticks() - bkg_tic), clocks_getunit());
  }

  if (verbose) {
    if (!s->with_zoom_region) {
      message("Max tree depth after split: %d", s->maxdepth);
    } else {
      message("Max zoom tree depth after split (from zoom top level): %d",
              s->zoom_props->zoom_maxdepth);
      message(
          "Max zoom tree depth after split (from void top level): %d",
          s->zoom_props->zoom_maxdepth + s->zoom_props->zoom_cell_depth + 1);
      message("Max background tree depth after split: %d",
              s->zoom_props->bkg_maxdepth);
    }
    message("Have %d cells including subcells (cell footprint: %zd MB)",
            s->tot_cells, s->tot_cells * sizeof(struct cell) / (1024 * 1024));
    message("took %.3f %s.", clocks_from_ticks(getticks() - tic),
            clocks_getunit());
  }
}
