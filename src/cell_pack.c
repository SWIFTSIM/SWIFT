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
#include "cell.h"

/* Local headers */
#include "atomic.h"
#include "error.h"
#include "feedback.h"
#include "gravity.h"

#if defined(SWIFT_DEBUG_CHECKS) && defined(WITH_MPI)
/*! Rate-limiters for the debug checks below. They should never fire; if
 * they do, cell_link_sparts()/cell_link_sinks() started skipping sub-cells
 * like cell_link_foreign_gparts() does. */
static int cell_sf_layout_divergence_reported = 0;
static int cell_sink_formation_layout_divergence_reported = 0;
#endif

/**
 * @brief Pack the data of the given cell and all it's sub-cells.
 *
 * @param c The #cell.
 * @param pc Pointer to an array of packed cells in which the
 *      cells will be packed.
 * @param with_gravity Are we running with gravity and hence need
 *      to exchange multipoles?
 *
 * @return The number of packed cells.
 */
int cell_pack(struct cell *restrict c, struct pcell *restrict pc,
              const int with_gravity) {
#ifdef WITH_MPI

#ifdef SWIFT_DEBUG_CHECKS
  if (c->subtype == cell_subtype_void) {
    error("Packing a void cell shouldn't happen!");
  }

  /* Verify cell has valid data before packing */
  if (c->depth < 0) {
    error("Packing cell with negative depth=%d (type=%s subtype=%s nodeID=%d)",
          c->depth, cellID_names[c->type], subcellID_names[c->subtype],
          c->nodeID);
  }
#endif

  /* Start by packing the data of the current cell. */
  pc->hydro.h_max = c->hydro.h_max;
  pc->stars.h_max = c->stars.h_max;
  pc->stars.h_hii_max = c->stars.h_hii_max;
  pc->black_holes.h_max = c->black_holes.h_max;
  pc->sinks.h_max = c->sinks.h_max;

  pc->hydro.ti_end_min = c->hydro.ti_end_min;
  pc->grav.ti_end_min = c->grav.ti_end_min;
  pc->stars.ti_end_min = c->stars.ti_end_min;
  pc->sinks.ti_end_min = c->sinks.ti_end_min;
  pc->black_holes.ti_end_min = c->black_holes.ti_end_min;
  pc->rt.ti_rt_end_min = c->rt.ti_rt_end_min;
  pc->rt.ti_rt_min_step_size = c->rt.ti_rt_min_step_size;

  pc->hydro.ti_old_part = c->hydro.ti_old_part;
  pc->grav.ti_old_part = c->grav.ti_old_part;
  pc->grav.ti_old_multipole = c->grav.ti_old_multipole;
  pc->stars.ti_old_part = c->stars.ti_old_part;
  pc->black_holes.ti_old_part = c->black_holes.ti_old_part;
  pc->sinks.ti_old_part = c->sinks.ti_old_part;

  pc->hydro.count = c->hydro.count;
  pc->grav.count = c->grav.count;
  pc->stars.count = c->stars.count;
  pc->sinks.count = c->sinks.count;
  pc->black_holes.count = c->black_holes.count;
  pc->maxdepth = c->maxdepth;
  pc->type = c->type;
  pc->subtype = c->subtype;

  pc->grid.self_completeness = c->grid.self_completeness;

  /* Copy the Multipole related information */
  if (with_gravity) {
    const struct gravity_tensors *mp = c->grav.multipole;

    pc->grav.m_pole = mp->m_pole;
    pc->grav.CoM[0] = mp->CoM[0];
    pc->grav.CoM[1] = mp->CoM[1];
    pc->grav.CoM[2] = mp->CoM[2];
    pc->grav.CoM_rebuild[0] = mp->CoM_rebuild[0];
    pc->grav.CoM_rebuild[1] = mp->CoM_rebuild[1];
    pc->grav.CoM_rebuild[2] = mp->CoM_rebuild[2];
    pc->grav.r_max = mp->r_max;
    pc->grav.r_max_rebuild = mp->r_max_rebuild;
    pc->grav.dx_max[0] = mp->dx_max[0];
    pc->grav.dx_max[1] = mp->dx_max[1];
    pc->grav.dx_max[2] = mp->dx_max[2];
  }

#ifdef SWIFT_DEBUG_CHECKS
  pc->cellID = c->cellID;
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      pc->progeny[k] = count;
      count += cell_pack(c->progeny[k], &pc[count], with_gravity);
    } else {
      pc->progeny[k] = -1;
    }

  /* Return the number of packed cells used. */
  c->mpi.pcell_size = count;
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Pack cell_flag_hydro_task_attached for the given cell and all its
 * sub-cells.
 *
 * The stamp records where a split hydro density task came to rest, i.e. where
 * hydro.super will end up, and the radiation split predicate
 * (cell_can_split_pair/self_radiation_subgrid_task) reads it as its stop
 * condition. A rank only stamps from the tasks IT creates, and its task set
 * over a cell it does not own is a subset of the owner's, so an owner and a
 * foreign copy of the same cell disagree unless the stamp is exchanged.
 *
 * @param c The #cell.
 * @param flags Pointer to an array of packed flags.
 *
 * @return The number of packed flags.
 */
int cell_pack_hydro_attach(const struct cell *c, int *flags) {
#ifdef WITH_MPI

  flags[0] = cell_get_flag(c, cell_flag_hydro_task_attached) ? 1 : 0;

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      count += cell_pack_hydro_attach(c->progeny[k], &flags[count]);

#ifdef SWIFT_DEBUG_CHECKS
  if (c->mpi.pcell_size != count)
    error("Inconsistent hydro-attach flag and pcell count!");
#endif

  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Merge a packed cell_flag_hydro_task_attached array into a given cell
 * and its sub-cells.
 *
 * The flags are OR-ed in rather than assigned. The owner's stamp is the
 * authoritative one, being drawn from the complete task set, but OR is also
 * the safe direction on its own terms: more cells stamped means the radiation
 * split stops higher, and a coarser radiation_level is always valid.
 *
 * @param flags Pointer to an array of packed flags.
 * @param c The #cell.
 *
 * @return The number of unpacked flags.
 */
int cell_unpack_hydro_attach(const int *flags, struct cell *restrict c) {
#ifdef WITH_MPI

  if (flags[0]) cell_set_flag(c, cell_flag_hydro_task_attached);

  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      count += cell_unpack_hydro_attach(&flags[count], c->progeny[k]);

#ifdef SWIFT_DEBUG_CHECKS
  if (c->mpi.pcell_size != count)
    error("Inconsistent hydro-attach flag and pcell count!");
#endif

  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Pack the tag of the given cell and all it's sub-cells.
 *
 * @param c The #cell.
 * @param tags Pointer to an array of packed tags.
 *
 * @return The number of packed tags.
 */
int cell_pack_tags(const struct cell *c, int *tags) {
#ifdef WITH_MPI

  /* Start by packing the data of the current cell. */
  tags[0] = c->mpi.tag;

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      count += cell_pack_tags(c->progeny[k], &tags[count]);

#ifdef SWIFT_DEBUG_CHECKS
  if (c->mpi.pcell_size != count) error("Inconsistent tag and pcell count!");
#endif  // SWIFT_DEBUG_CHECKS

  /* Return the number of packed tags used. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Pack the extra grid info of the given cell and all it's sub-cells.
 *
 * @param c The #cell.
 * @param info Pointer to an array of packed extra grid info (construction
 * levels).
 *
 * @return The number of packed tags.
 */
int cell_pack_grid_extra(const struct cell *c,
                         enum grid_construction_level *info) {
#ifdef WITH_MPI

  /* Start by packing the construction level of the current cell. */
  if (c->grid.construction_level == NULL) {
    info[0] = grid_above_construction_level;
  } else if (c->grid.construction_level == c) {
    info[0] = grid_on_construction_level;
  } else {
    info[0] = grid_below_construction_level;
  }

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      count += cell_pack_grid_extra(c->progeny[k], &info[count]);

#ifdef SWIFT_DEBUG_CHECKS
  if (c->mpi.pcell_size != count) error("Inconsistent info and pcell count!");
#endif  // SWIFT_DEBUG_CHECKS

  /* Return the number of packed tags used. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/* TODO: Add doxygen documentation to the functions below */
void cell_pack_part_swallow(const struct cell *c,
                            struct black_holes_part_data *data) {

  const size_t count = c->hydro.count;
  const struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    data[i] = parts[i].black_holes_data;
  }
}

void cell_unpack_part_swallow(struct cell *c,
                              const struct black_holes_part_data *data) {

  const size_t count = c->hydro.count;
  struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    parts[i].black_holes_data = data[i];
  }
}

void cell_pack_bpart_swallow(const struct cell *c,
                             struct black_holes_bpart_data *data) {

  const size_t count = c->black_holes.count;
  const struct bpart *bparts = c->black_holes.parts;

  for (size_t i = 0; i < count; ++i) {
    data[i] = bparts[i].merger_data;
  }
}

void cell_unpack_bpart_swallow(struct cell *c,
                               const struct black_holes_bpart_data *data) {

  const size_t count = c->black_holes.count;
  struct bpart *bparts = c->black_holes.parts;

  for (size_t i = 0; i < count; ++i) {
    bparts[i].merger_data = data[i];
  }
}

void cell_pack_sink_gas_swallow(const struct cell *c,
                                struct sink_part_data *data) {

  const size_t count = c->hydro.count;
  const struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    data[i] = parts[i].sink_data;
  }
}

void cell_unpack_sink_gas_swallow(struct cell *c,
                                  const struct sink_part_data *data) {

  const size_t count = c->hydro.count;
  struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    parts[i].sink_data = data[i];
  }
}

void cell_pack_sink_swallow(const struct cell *c, struct sink_sink_data *data) {

  const size_t count = c->sinks.count;
  const struct sink *sinks = c->sinks.parts;

  for (size_t i = 0; i < count; ++i) {
    data[i] = sinks[i].merger_data;
  }
}

void cell_unpack_sink_swallow(struct cell *c,
                              const struct sink_sink_data *data) {

  const size_t count = c->sinks.count;
  struct sink *sinks = c->sinks.parts;

  for (size_t i = 0; i < count; ++i) {
    sinks[i].merger_data = data[i];
  }
}

/**
 * @brief Pack the HII tag report-back payload for a cell's #part array
 * (task_subtype_part_hii_tag).
 *
 * Runs on the computing (star-owning) rank, over its (possibly foreign)
 * copy of the covered cell: @p c is the cell whose gas the local HII pass
 * gathered over, so its tag state may include claims made this pass. The
 * per-field copy is flavour-specific and lives in
 * feedback_pack_hii_tag_report() (feedback.h of the active module): this
 * function stays module-agnostic so it links against every feedback
 * flavour, not just GEAR_thermal. @p c is mutable: the pack drains each
 * particle's this-pass claim stamp so a later pack without a fresh
 * claim does not re-report a stale one.
 *
 * @param c The #cell to pack (local or a foreign copy).
 * @param data The destination buffer, one entry per particle of @p c.
 */
void cell_pack_part_hii_tag(struct cell *c, struct hii_tag_report *data) {

  const size_t count = c->hydro.count;
  struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    feedback_pack_hii_tag_report(&parts[i], &data[i]);
  }
}

/**
 * @brief Unpack the HII tag report-back payload into a cell's #part array
 * (task_subtype_part_hii_tag).
 *
 * Runs on the owner rank, over its local copy of the covered cell. The
 * stamped-entries-only merge rule and the (r2, star_id) cross-rank
 * tiebreak are flavour-specific and live in
 * feedback_unpack_hii_tag_report() (feedback.h of the active module).
 *
 * @param c The owner's local #cell.
 * @param data The source buffer, one entry per particle of @p c.
 * @param collision_count (return) Incremented once per particle whose
 * merge competed against an existing claim (debug counter).
 * @param forfeited_budget (return) Summed photon cost of every losing
 * claim across this cell's merge (debug counter).
 */
void cell_unpack_part_hii_tag(struct cell *c, const struct hii_tag_report *data,
                              long long *collision_count,
                              double *forfeited_budget) {

  const size_t count = c->hydro.count;
  struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    char collision = 0;
    double forfeited_cost = 0.0;
    feedback_unpack_hii_tag_report(&parts[i], &data[i], &collision,
                                   &forfeited_cost);
    if (collision) {
      (*collision_count)++;
      *forfeited_budget += forfeited_cost;
    }
  }
}

/**
 * @brief Pack the post-cooling gas state update payload for a cell's #part
 * array (task_subtype_part_hii_state).
 *
 * Runs on the gas owner rank, in the normal send direction: @p c is a
 * local cell whose post-cooling state is being shipped to every rank
 * holding a foreign copy of it. The per-field copy is flavour-specific and
 * lives in feedback_pack_hii_state_update() (feedback.h of the active
 * module).
 *
 * @param c The owner's local #cell.
 * @param data The destination buffer, one entry per particle of @p c.
 */
void cell_pack_part_hii_state(const struct cell *c,
                              struct hii_state_update *data) {

  const size_t count = c->hydro.count;
  const struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    feedback_pack_hii_state_update(&parts[i], &data[i]);
  }
}

/**
 * @brief Unpack the post-cooling gas state update payload into a cell's
 * #part array (task_subtype_part_hii_state).
 *
 * Runs on the computing rank, over its foreign copy of the covered cell.
 * Writes only the state-channel fields, never u/rho/v: the hydro force
 * pipeline on this rank must not see any change from this unpack. The
 * per-field copy is flavour-specific and lives in
 * feedback_unpack_hii_state_update() (feedback.h of the active module).
 *
 * @param c The computing rank's (foreign) #cell copy.
 * @param data The source buffer, one entry per particle of @p c.
 */
void cell_unpack_part_hii_state(struct cell *c,
                                const struct hii_state_update *data) {

  const size_t count = c->hydro.count;
  struct part *parts = c->hydro.parts;

  for (size_t i = 0; i < count; ++i) {
    feedback_unpack_hii_state_update(&parts[i], &data[i]);
  }
}

/**
 * @brief Unpack the data of a given cell and its sub-cells.
 *
 * @param pc An array of packed #pcell.
 * @param c The #cell in which to unpack the #pcell.
 * @param s The #space in which the cells are created.
 * @param with_gravity Are we running with gravity and hence need
 *      to exchange multipoles?
 *
 * @return The number of cells created.
 */
int cell_unpack(struct pcell *restrict pc, struct cell *restrict c,
                struct space *restrict s, const int with_gravity) {
#ifdef WITH_MPI

#ifdef SWIFT_DEBUG_CHECKS
  if (c->subtype == cell_subtype_void) {
    error("Unpacking into a void cell shouldn't happen!");
  }

  /* Verify the pcell has valid data before unpacking */
  if (pc->maxdepth < 0) {
    error(
        "Unpacking pcell with negative maxdepth=%d (type=%s subtype=%s counts: "
        "hydro=%d grav=%d stars=%d)",
        pc->maxdepth, cellID_names[pc->type], subcellID_names[pc->subtype],
        pc->hydro.count, pc->grav.count, pc->stars.count);
  }

  /* Verify the receiving cell has valid depth */
  if (c->depth < 0) {
    error(
        "Unpacking into cell with negative depth=%d (type=%s subtype=%s "
        "nodeID=%d)",
        c->depth, cellID_names[c->type], subcellID_names[c->subtype],
        c->nodeID);
  }

  /* Warn about suspiciously deep cells (should never exceed 64) */
  if (c->depth > 64) {
    error(
        "Unpacking into cell with excessive depth=%d (should never exceed 64!) "
        "pc->maxdepth=%d type=%s subtype=%s nodeID=%d - possible recursion "
        "bug!",
        c->depth, pc->maxdepth, cellID_names[c->type],
        subcellID_names[c->subtype], c->nodeID);
  }
#endif

  /* Unpack the current pcell. */
  c->hydro.h_max = pc->hydro.h_max;
  c->stars.h_max = pc->stars.h_max;
  c->stars.h_hii_max = pc->stars.h_hii_max;
  c->black_holes.h_max = pc->black_holes.h_max;
  c->sinks.h_max = pc->sinks.h_max;

  c->hydro.ti_end_min = pc->hydro.ti_end_min;
  c->grav.ti_end_min = pc->grav.ti_end_min;
  c->stars.ti_end_min = pc->stars.ti_end_min;
  c->black_holes.ti_end_min = pc->black_holes.ti_end_min;
  c->sinks.ti_end_min = pc->sinks.ti_end_min;
  c->rt.ti_rt_end_min = pc->rt.ti_rt_end_min;
  c->rt.ti_rt_min_step_size = pc->rt.ti_rt_min_step_size;

  c->hydro.ti_old_part = pc->hydro.ti_old_part;
  c->grav.ti_old_part = pc->grav.ti_old_part;
  c->grav.ti_old_multipole = pc->grav.ti_old_multipole;
  c->stars.ti_old_part = pc->stars.ti_old_part;
  c->black_holes.ti_old_part = pc->black_holes.ti_old_part;
  c->sinks.ti_old_part = pc->sinks.ti_old_part;

  c->hydro.count = pc->hydro.count;
  c->grav.count = pc->grav.count;
  c->stars.count = pc->stars.count;
  c->sinks.count = pc->sinks.count;
  c->black_holes.count = pc->black_holes.count;
  c->maxdepth = pc->maxdepth;
  c->type = pc->type;
  c->subtype = pc->subtype;

  c->grid.self_completeness = pc->grid.self_completeness;

#ifdef SWIFT_DEBUG_CHECKS
  c->cellID = pc->cellID;
#endif

  /* Copy the Multipole related information */
  if (with_gravity) {
    struct gravity_tensors *mp = c->grav.multipole;

    mp->m_pole = pc->grav.m_pole;
    mp->CoM[0] = pc->grav.CoM[0];
    mp->CoM[1] = pc->grav.CoM[1];
    mp->CoM[2] = pc->grav.CoM[2];
    mp->CoM_rebuild[0] = pc->grav.CoM_rebuild[0];
    mp->CoM_rebuild[1] = pc->grav.CoM_rebuild[1];
    mp->CoM_rebuild[2] = pc->grav.CoM_rebuild[2];
    mp->r_max = pc->grav.r_max;
    mp->r_max_rebuild = pc->grav.r_max_rebuild;
    mp->dx_max[0] = pc->grav.dx_max[0];
    mp->dx_max[1] = pc->grav.dx_max[1];
    mp->dx_max[2] = pc->grav.dx_max[2];
  }

  /* Number of new cells created. */
  int count = 1;

  /* Fill the progeny recursively, depth-first. */
  c->split = 0;
  for (int k = 0; k < 8; k++)
    if (pc->progeny[k] >= 0) {
#ifdef SWIFT_DEBUG_CHECKS
      /* Check if recursion would overflow the depth field */
      if (c->depth + 1 < 0) {
        error(
            "Depth overflow detected creating progeny %d! c->depth=%d, "
            "c->depth+1=%d would be negative (type=%s subtype=%s nodeID=%d "
            "pc->maxdepth=%d)",
            k, c->depth, c->depth + 1, cellID_names[c->type],
            subcellID_names[c->subtype], c->nodeID, pc->maxdepth);
      }
#endif

      struct cell *temp;
      space_getcells(s, 1, &temp, 0);
      temp->hydro.count = 0;
      temp->grav.count = 0;
      temp->stars.count = 0;
      temp->sinks.count = 0;
      temp->loc[0] = c->loc[0];
      temp->loc[1] = c->loc[1];
      temp->loc[2] = c->loc[2];
      temp->width[0] = c->width[0] / 2;
      temp->width[1] = c->width[1] / 2;
      temp->width[2] = c->width[2] / 2;
      temp->dmin = c->dmin / 2;
      temp->h_min_allowed = temp->dmin * 0.5 * (1. / kernel_gamma);
      temp->h_max_allowed = temp->dmin * (1. / kernel_gamma);
      if (k & 4) temp->loc[0] += temp->width[0];
      if (k & 2) temp->loc[1] += temp->width[1];
      if (k & 1) temp->loc[2] += temp->width[2];
      temp->depth = c->depth + 1;
      temp->split = 0;
      temp->hydro.dx_max_part = 0.f;
      temp->hydro.dx_outside_max = 0.f;
      temp->hydro.dx_max_sort = 0.f;
      temp->hydro.dx_max_sort_offset = 0.f;
      temp->stars.dx_max_part = 0.f;
      temp->stars.dx_outside_max = 0.f;
      temp->stars.dx_max_sort = 0.f;
      temp->stars.dx_max_sort_offset = 0.f;
      temp->sinks.dx_max_part = 0.f;
      temp->black_holes.dx_max_part = 0.f;
      temp->black_holes.dx_outside_max = 0.f;
      temp->nodeID = c->nodeID;
      temp->parent = c;
      temp->top = c->top;
      c->progeny[k] = temp;
      c->split = 1;
      count += cell_unpack(&pc[pc->progeny[k]], temp, s, with_gravity);
    }

  /* Return the total number of unpacked cells. */
  c->mpi.pcell_size = count;
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Unpack the tags of a given cell and its sub-cells.
 *
 * @param tags An array of tags.
 * @param c The #cell in which to unpack the tags.
 *
 * @return The number of tags created.
 */
int cell_unpack_tags(const int *tags, struct cell *restrict c) {
#ifdef WITH_MPI

  /* Unpack the current pcell. */
  c->mpi.tag = tags[0];

  /* Number of new cells created. */
  int count = 1;

  /* Fill the progeny recursively, depth-first. */
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_unpack_tags(&tags[count], c->progeny[k]);
    }

#ifdef SWIFT_DEBUG_CHECKS
  if (c->mpi.pcell_size != count) error("Inconsistent tag and pcell count!");
#endif  // SWIFT_DEBUG_CHECKS

  /* Return the total number of unpacked tags. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Unpack the extra grid info of a given cell and its sub-cells.
 *
 * @param tags An array of extra grid info (construction levels).
 * @param c The #cell in which to unpack the tags.
 *
 * @return The number of tags created.
 */
int cell_unpack_grid_extra(const enum grid_construction_level *info,
                           struct cell *c, struct cell *construction_level) {
#ifdef WITH_MPI

  /* Unpack the current pcell. */
  if (info[0] == grid_on_construction_level) {
    construction_level = c;
  } else if (info[0] == grid_above_construction_level) {
#ifdef SWIFT_DEBUG_CHECKS
    if (construction_level != NULL)
      error(
          "Above construction level, but construction level cell pointer is "
          "not NULL!");
#endif
  } else {
#ifdef SWIFT_DEBUG_CHECKS
    if (info[0] != grid_below_construction_level)
      error("Invalid construction level!");
    if (construction_level == NULL || construction_level == c)
      error("Invalid construction level cell pointer!");
#endif
  }

  c->grid.construction_level = construction_level;

  /* Number of new cells created. */
  int count = 1;

  /* Fill the progeny recursively, depth-first. */
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_unpack_grid_extra(&info[count], c->progeny[k],
                                      construction_level);
    }

#ifdef SWIFT_DEBUG_CHECKS
  if (c->mpi.pcell_size != count) error("Inconsistent info and pcell count!");
#endif  // SWIFT_DEBUG_CHECKS

  /* Return the total number of unpacked tags. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Pack the cell information about time-step sizes and displacements
 * of a cell hierarchy.
 *
 * @param c The #cell's to pack.
 * @param pcells the packed cell structures to pack into.
 *
 * @return The number of cells that were packed.
 */
int cell_pack_end_step(const struct cell *c, struct pcell_step *pcells) {

#ifdef WITH_MPI

  /* Pack this cell's data. */
#ifndef NONE_SPH
  pcells[0].ti_end_min.hydro = c->hydro.ti_end_min;
  pcells[0].dx_max_part.hydro = c->hydro.dx_max_part;
#endif

  pcells[0].ti_end_min.grav = c->grav.ti_end_min;

#ifndef STARS_NONE
  pcells[0].ti_end_min.stars = c->stars.ti_end_min;
  pcells[0].dx_max_part.stars = c->stars.dx_max_part;
#endif

#ifndef BLACK_HOLES_NONE
  pcells[0].ti_end_min.black_holes = c->black_holes.ti_end_min;
  pcells[0].dx_max_part.black_holes = c->black_holes.dx_max_part;
#endif

#ifndef SINK_NONE
  pcells[0].ti_end_min.sinks = c->sinks.ti_end_min;
  pcells[0].dx_max_part.sinks = c->sinks.dx_max_part;
#endif

#ifndef RT_NONE
  pcells[0].rt.ti_rt_end_min = c->rt.ti_rt_end_min;
  pcells[0].rt.ti_rt_min_step_size = c->rt.ti_rt_min_step_size;
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_pack_end_step(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Unpack the cell information about time-step sizes and displacements
 * of a cell hierarchy.
 *
 * @param c The #cell's to unpack into.
 * @param pcells the packed cell structures to unpack from.
 *
 * @return The number of cells that were packed.
 */
int cell_unpack_end_step(struct cell *c, const struct pcell_step *pcells) {

#ifdef WITH_MPI

  /* Unpack this cell's data. */
#ifndef NONE_SPH
  c->hydro.ti_end_min = pcells[0].ti_end_min.hydro;
  c->hydro.dx_max_part = pcells[0].dx_max_part.hydro;
#endif

  c->grav.ti_end_min = pcells[0].ti_end_min.grav;

#ifndef STARS_NONE
  c->stars.ti_end_min = pcells[0].ti_end_min.stars;
  c->stars.dx_max_part = pcells[0].dx_max_part.stars;
#endif

#ifndef BLACK_HOLES_NONE
  c->black_holes.ti_end_min = pcells[0].ti_end_min.black_holes;
  c->black_holes.dx_max_part = pcells[0].dx_max_part.black_holes;
#endif

#ifndef SINK_NONE
  c->sinks.ti_end_min = pcells[0].ti_end_min.sinks;
  c->sinks.dx_max_part = pcells[0].dx_max_part.sinks;
#endif

#ifndef RT_NONE
  c->rt.ti_rt_end_min = pcells[0].rt.ti_rt_end_min;
  c->rt.ti_rt_min_step_size = pcells[0].rt.ti_rt_min_step_size;
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_unpack_end_step(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Pack the hydro timebin information of the given cell.
 *
 * t needs to be aligned on SWIFT_CACHE_ALIGNMENT.
 *
 * @param c The #cell.
 * @param t (output) The array of timebins we pack into.
 */
void cell_pack_timebin(const struct cell *const c, timebin_t *const t) {

#ifdef WITH_MPI

  swift_declare_aligned_ptr(timebin_t, t_align, t, SWIFT_CACHE_ALIGNMENT);

  for (int i = 0; i < c->hydro.count; ++i)
    t_align[i] = c->hydro.parts[i].time_bin;

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Unpack the hydro timebin information of a given cell.
 *
 * t needs to be aligned on SWIFT_CACHE_ALIGNMENT.
 *
 * @param c The #cell
 * @param t The array of timebins we unpack from.
 */
void cell_unpack_timebin(struct cell *const c, timebin_t *const t) {

#ifdef WITH_MPI

  swift_declare_aligned_ptr(timebin_t, t_align, t, SWIFT_CACHE_ALIGNMENT);

  for (int i = 0; i < c->hydro.count; ++i)
    c->hydro.parts[i].time_bin = t_align[i];

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Pack the gpart information of the given cell.
 *
 * b needs to be aligned on SWIFT_CACHE_ALIGNMENT.
 *
 * @param c The #cell.
 * @param b (output) The array of #gpart_foreign we pack into.
 */
void cell_pack_gpart(const struct cell *const c,
                     struct gpart_foreign *const b) {

#ifdef WITH_MPI

  swift_declare_aligned_ptr(struct gpart_foreign, b_align, b,
                            SWIFT_CACHE_ALIGNMENT);

  for (int i = 0; i < c->grav.count; ++i) {
    gravity_foreign_copy(&b_align[i], &c->grav.parts[i]);
  }

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Pack the gpart FOF information of the given cell.
 *
 * b needs to be aligned on SWIFT_CACHE_ALIGNMENT.
 *
 * @param c The #cell.
 * @param b (output) The array of #gpart_fof_foreign we pack into.
 */
void cell_pack_fof_gpart(const struct cell *const c,
                         struct gpart_fof_foreign *const b) {

#ifdef WITH_MPI

  swift_declare_aligned_ptr(struct gpart_fof_foreign, b_align, b,
                            SWIFT_CACHE_ALIGNMENT);

  for (int i = 0; i < c->grav.count; ++i)
    gravity_foreign_fof_copy(&b_align[i], &c->grav.parts[i]);

#else
  error("SWIFT was not compiled with MPI support.");
#endif
}

/**
 * @brief Pack the multipole information of the given cell and all it's
 * sub-cells.
 *
 * @param c The #cell.
 * @param pcells (output) The multipole information we pack into
 *
 * @return The number of packed cells.
 */
int cell_pack_multipoles(struct cell *restrict c,
                         struct gravity_tensors *restrict pcells) {
#ifdef WITH_MPI

  /* Pack this cell's data. */
  pcells[0] = *c->grav.multipole;

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_pack_multipoles(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Unpack the multipole information of a given cell and its sub-cells.
 *
 * @param c The #cell
 * @param pcells The multipole information to unpack
 *
 * @return The number of cells created.
 */
int cell_unpack_multipoles(struct cell *restrict c,
                           struct gravity_tensors *restrict pcells) {
#ifdef WITH_MPI

  /* Unpack this cell's data. */
  *c->grav.multipole = pcells[0];

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_unpack_multipoles(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Pack the counts for star formation of the given cell and all it's
 * sub-cells.
 *
 * @param c The #cell.
 * @param pcells (output) The multipole information we pack into
 *
 * @return The number of packed cells.
 */
int cell_pack_sf_counts(struct cell *c, struct pcell_sf_stars *pcells) {

#ifdef WITH_MPI

  /* Pack this cell's data. delta_from_rebuild is an absolute, always-fresh
   * offset from c->top->stars.parts. See cell_pack_grav_counts for why. */
  pcells[0].delta_from_rebuild = c->stars.parts - c->top->stars.parts;
  pcells[0].count = c->stars.count;
  pcells[0].dx_max_part = c->stars.dx_max_part;

#ifdef SWIFT_DEBUG_CHECKS
  /* Stars */
  if (c->stars.parts_rebuild == NULL)
    error("Star particles array at rebuild is NULL! c->depth=%d", c->depth);

  if (pcells[0].delta_from_rebuild < 0)
    error("Stars part pointer precedes its top-level ancestor's array!");

  if (pcells[0].delta_from_rebuild > 0 && c->depth == 0)
    error("Shifting the top-level pointer is not allowed!");
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_pack_sf_counts(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Unpack the counts for star formation of a given cell and its
 * sub-cells.
 *
 * @param c The #cell
 * @param pcells The multipole information to unpack
 *
 * @return The number of cells created.
 */
int cell_unpack_sf_counts(struct cell *c, struct pcell_sf_stars *pcells) {

#ifdef WITH_MPI

#ifdef SWIFT_DEBUG_CHECKS
  if (c->stars.parts_rebuild == NULL)
    error("Star particles array at rebuild is NULL!");
#endif

  /* Unpack this cell's data. Reconstructing against our own top->stars.parts
   * is only valid because cell_link_sparts() links the whole tree, so the two
   * ranks share one layout. Compacting it here would need the gpart treatment
   * (cell_relink_foreign_gparts) instead. */
  c->stars.count = pcells[0].count;
  c->stars.parts = c->top->stars.parts + pcells[0].delta_from_rebuild;
  c->stars.dx_max_part = pcells[0].dx_max_part;

#ifdef SWIFT_DEBUG_CHECKS
  /* Only fires if cell_link_sparts() ever stops linking the whole tree,
   * breaking the shared-layout assumption above. */
  if (c->depth == 0 && c->stars.count > c->stars.count_total &&
      atomic_inc(&cell_sf_layout_divergence_reported) < 20)
    message(
        "SF_COUNTS_LAYOUT_DIVERGENCE cellID=%lld stars.count=%d "
        "stars.count_total=%d delta_from_rebuild=%td",
        c->cellID, c->stars.count, c->stars.count_total,
        (ptrdiff_t)pcells[0].delta_from_rebuild);
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_unpack_sf_counts(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

#ifdef SWIFT_DEBUG_CHECKS
/**
 * @brief Debug-only: stamp when an sf_counts delivery touched this cell
 * and its sub-cells, for the stars h_max_active staleness investigation.
 *
 * @param c The #cell.
 * @param ti_current The current integer time.
 */
void cell_debug_stamp_sf_counts_recv(struct cell *c, integertime_t ti_current) {
  c->stars.sf_counts_recv_at_tic = ti_current;
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        cell_debug_stamp_sf_counts_recv(c->progeny[k], ti_current);
}
#endif

/**
 * @brief Pack the counts for star formation of the given cell and all it's
 * sub-cells.
 *
 * @param c The #cell.
 * @param pcells (output) The multipole information we pack into
 *
 * @return The number of packed cells.
 */
int cell_pack_grav_counts(struct cell *c, struct pcell_sf_grav *pcells) {

#ifdef WITH_MPI

  /* Pack this cell's data. delta_from_rebuild is an offset into the sender's
   * own layout: the receiver's is compacted, so it rebuilds its pointers from
   * the counts instead and only reads this back as a diagnostic. */
  pcells[0].delta_from_rebuild = c->grav.parts - c->top->grav.parts;
  pcells[0].count = c->grav.count;

#ifdef SWIFT_DEBUG_CHECKS
  /* Grav */
  if (c->grav.parts_rebuild == NULL)
    error("Grav. particles array at rebuild is NULL! c->depth=%d", c->depth);

  if (pcells[0].delta_from_rebuild < 0)
    error("Grav part pointer precedes its top-level ancestor's array!");

  if (pcells[0].delta_from_rebuild > 0 && c->depth == 0)
    error("Shifting the top-level pointer is not allowed!");

  /* Localizes a layout bug to the sender vs the receiver's reconstruction. */
  {
    const ptrdiff_t rel_end =
        (c->grav.parts + c->grav.count) - c->top->grav.parts;
    if (rel_end > c->top->grav.count)
      error(
          "PACK: cell's local range exceeds its top-level ancestor's count! "
          "c->cellID=%lld c->depth=%d c->grav.count=%d rel_end=%td "
          "top->cellID=%lld top->grav.count=%d",
          c->cellID, c->depth, c->grav.count, rel_end, c->top->cellID,
          c->top->grav.count);
  }
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
#ifdef SWIFT_DEBUG_CHECKS
  int progeny_count_sum = 0;
#endif
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_pack_grav_counts(c->progeny[k], &pcells[count]);
#ifdef SWIFT_DEBUG_CHECKS
      progeny_count_sum += c->progeny[k]->grav.count;
#endif
    }

#ifdef SWIFT_DEBUG_CHECKS
  if (c->split && progeny_count_sum != c->grav.count)
    error(
        "Split cell's grav.count=%d does not match the sum of its progeny's "
        "counts=%d at pack time (c->cellID=%lld c->depth=%d)",
        c->grav.count, progeny_count_sum, c->cellID, c->depth);
#endif

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Unpack the counts for star formation of a given cell and its
 * sub-cells.
 *
 * Counts only. The matching #gpart_foreign pointers are re-derived from them
 * by cell_relink_foreign_gparts(), which knows the receiver's layout.
 *
 * @param c The #cell
 * @param pcells The multipole information to unpack
 *
 * @return The number of cells created.
 */
int cell_unpack_grav_counts(struct cell *c, struct pcell_sf_grav *pcells) {

#ifdef WITH_MPI

#ifdef SWIFT_DEBUG_CHECKS
  if (c->grav.parts_rebuild == NULL)
    error("Grav. particles array at rebuild is NULL!");
#endif

  /* Unpack this cell's data. The pointers are not reconstructed from
   * delta_from_rebuild: the sender's layout is not compacted the way the
   * receiver's is. cell_relink_foreign_gparts() re-derives them from these
   * counts instead, in the receiver's own layout. */
  c->grav.count = pcells[0].count;

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_unpack_grav_counts(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

#ifdef SWIFT_DEBUG_CHECKS
/**
 * @brief Debug-only: stamp when a grav_counts delivery touched this cell
 * and its sub-cells, for the foreign gpart staleness investigation.
 *
 * @param c The #cell.
 * @param ti_current The current integer time.
 */
void cell_debug_stamp_grav_counts_recv(struct cell *c,
                                       integertime_t ti_current) {
  c->grav.counts_recv_at_tic = ti_current;
  if (c->split)
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        cell_debug_stamp_grav_counts_recv(c->progeny[k], ti_current);
}
#endif

/**
 * @brief Pack the counts for sink formation of the given cell and all it's
 * sub-cells.
 *
 * @param c The #cell.
 * @param pcells (output) The multipole information we pack into
 *
 * @return The number of packed cells.
 */
int cell_pack_sink_formation_counts(struct cell *c,
                                    struct pcell_sink_formation_sinks *pcells) {

#ifdef WITH_MPI

  /* Pack this cell's data. delta_from_rebuild is an absolute, always-fresh
   * offset from c->top->sinks.parts. See cell_pack_grav_counts for why. */
  pcells[0].delta_from_rebuild = c->sinks.parts - c->top->sinks.parts;
  pcells[0].count = c->sinks.count;
  pcells[0].dx_max_part = c->sinks.dx_max_part;

#ifdef SWIFT_DEBUG_CHECKS
  /* Stars */
  if (c->sinks.parts_rebuild == NULL)
    error("Sink particles array at rebuild is NULL! c->depth=%d", c->depth);

  if (pcells[0].delta_from_rebuild < 0)
    error("Sinks part pointer precedes its top-level ancestor's array!");

  if (pcells[0].delta_from_rebuild > 0 && c->depth == 0)
    error("Shifting the top-level pointer is not allowed!");
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_pack_sink_formation_counts(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}

/**
 * @brief Unpack the counts for sink formation of a given cell and its
 * sub-cells.
 *
 * @param c The #cell
 * @param pcells The multipole information to unpack
 *
 * @return The number of cells created.
 */
int cell_unpack_sink_formation_counts(
    struct cell *c, struct pcell_sink_formation_sinks *pcells) {

#ifdef WITH_MPI

#ifdef SWIFT_DEBUG_CHECKS
  if (c->sinks.parts_rebuild == NULL)
    error("Sink particles array at rebuild is NULL!");
#endif

  /* Unpack this cell's data. Reconstructing against our own top->sinks.parts
   * is only valid because cell_link_sinks() links the whole tree, so the two
   * ranks share one layout. Compacting it here would need the gpart treatment
   * (cell_relink_foreign_gparts) instead. */
  c->sinks.count = pcells[0].count;
  c->sinks.parts = c->top->sinks.parts + pcells[0].delta_from_rebuild;
  c->sinks.dx_max_part = pcells[0].dx_max_part;

#ifdef SWIFT_DEBUG_CHECKS
  /* Only fires if cell_link_sinks() ever stops linking the whole tree,
   * breaking the shared-layout assumption above. */
  if (c->depth == 0 && c->sinks.count > c->sinks.count_total &&
      atomic_inc(&cell_sink_formation_layout_divergence_reported) < 20)
    message(
        "SINK_FORMATION_COUNTS_LAYOUT_DIVERGENCE cellID=%lld sinks.count=%d "
        "sinks.count_total=%d delta_from_rebuild=%td",
        c->cellID, c->sinks.count, c->sinks.count_total,
        (ptrdiff_t)pcells[0].delta_from_rebuild);
#endif

  /* Fill in the progeny, depth-first recursion. */
  int count = 1;
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL) {
      count += cell_unpack_sink_formation_counts(c->progeny[k], &pcells[count]);
    }

  /* Return the number of packed values. */
  return count;

#else
  error("SWIFT was not compiled with MPI support.");
  return 0;
#endif
}
