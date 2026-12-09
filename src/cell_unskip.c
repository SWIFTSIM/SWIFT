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

/* Local headers. */
#include "active.h"
#include "chemistry.h"
#include "engine.h"
#include "feedback.h"
#include "scheduler.h"
#include "sink_properties.h"
#include "space_getsid.h"

/**
 * @brief Has there been too much motion in a pair of cells for the stars of
 * ci to find their gas neighbours in cj, considering only the stars that
 * interact with their neighbours (via feedback_is_active) in this step?
 *
 * @param e The #engine.
 * @param ci The #cell holding the stars.
 * @param cj The #cell holding the gas.
 */
static int cell_need_rebuild_for_stars_pair_feedback(const struct engine *e,
                                                     const struct cell *ci,
                                                     const struct cell *cj) {

  /* Conservative test using all the stars */
  if (!cell_need_rebuild_for_stars_pair(ci, cj)) return 0;

  /* cell_need_rebuild_for_stars_pair() uses the largest smoothing length of
   * all the stars of ci. Only the active stars doing feedback (or all the
   * active stars when running with RT) take part in the stars loops of the
   * step, so the motion part of the test only needs to hold for them. Stars
   * with a large smoothing length that are inactive for feedback don't
   * trigger rebuilds. */

  /* Are the smoothing lengths alone too large? */
  if (kernel_gamma * max(ci->stars.h_max, cj->hydro.h_max) > cj->dmin) return 1;

  /* No active star in ci: only the gas smoothing lengths matter */
  if (!cell_is_active_stars(ci, e))
    return kernel_gamma * cj->hydro.h_max + ci->stars.dx_max_part +
               cj->hydro.dx_max_part >
           cj->dmin;

  /* We do not know which stars of a foreign cell are active */
  if (ci->nodeID != e->nodeID) return 1;

  /* With RT, all the active stars interact */
  if (e->policy & engine_policy_rt) return 1;

  /* Largest smoothing length of the stars interacting in this step */
  float h_max = 0.f;
  for (int k = 0; k < ci->stars.count; k++) {
    const struct spart *sp = &ci->stars.parts[k];
    if (spart_is_inhibited(sp, e) || !spart_is_active(sp, e)) continue;
    if (!feedback_is_active(sp, e)) continue;
    h_max = max(h_max, sp->h);
  }

  /* Same test as the test above but now also considering the max active h in ci
   */
  return kernel_gamma * max(h_max, cj->hydro.h_max) + ci->stars.dx_max_part +
             cj->hydro.dx_max_part >
         cj->dmin;
}

extern int engine_star_resort_task_depth;

/**
 * @brief Recursively clear the stars_resort flag in a cell hierarchy.
 *
 * @param c The #cell to act on.
 */
void cell_set_star_resort_flag(struct cell *c) {

  cell_set_flag(c, cell_flag_do_stars_resort);

  /* Abort if we reched the level where the resorting task lives */
  if (c->depth == engine_star_resort_task_depth || c->hydro.super == c) return;

  if (c->split) {
    for (int k = 0; k < 8; ++k)
      if (c->progeny[k] != NULL) cell_set_star_resort_flag(c->progeny[k]);
  }
}

/**
 * @brief Recurses in a cell hierarchy down to the level where the
 * star resort tasks are and activates them.
 *
 * The function will fail if called *below* the super-level
 *
 * @param c The #cell to recurse into.
 * @param s The #scheduler.
 */
void cell_activate_star_resort_tasks(struct cell *c, struct scheduler *s) {

#ifdef SWIFT_DEBUG_CHECKS
  if (c->hydro.super != NULL && c->hydro.super != c)
    error("Function called below the super level!");
#endif

  /* The resort tasks are at either the chosen depth or the super level,
   * whichever comes first. Stop descending here unconditionally: whether
   * there is anything to activate must not gate the recursion itself. */
  if (c->depth == engine_star_resort_task_depth || c->hydro.super == c) {

    /* Mirror engine_make_hierarchical_tasks_hydro()'s creation criterion
     * exactly, so we only activate a task that was actually created. */
    const int with_stars = (s->space->e->policy & engine_policy_stars);
    const int with_sinks = (s->space->e->policy & engine_policy_sinks);
    const int with_star_formation =
        (s->space->e->policy & engine_policy_star_formation);
    const int with_star_formation_sink = with_sinks && with_stars;

    const int resort_for_star_formation =
        with_star_formation && (c->hydro.count > 0);
    const int resort_for_star_formation_sink =
        with_star_formation_sink && (c->hydro.count > 0 || c->sinks.count > 0);

    if (resort_for_star_formation || resort_for_star_formation_sink) {
      scheduler_activate(s, c->hydro.stars_resort);
    }
  } else {
    for (int k = 0; k < 8; ++k) {
      if (c->progeny[k] != NULL) {
        cell_activate_star_resort_tasks(c->progeny[k], s);
      }
    }
  }
}

/**
 * @brief Activate the star formation task as well as the resorting of stars
 *
 * Must be called at the top-level in the tree (where the SF task is...)
 *
 * @param c The (top-level) #cell.
 * @param s The #scheduler.
 * @param with_feedback Are we running with feedback?
 */
void cell_activate_star_formation_tasks(struct cell *c, struct scheduler *s,
                                        const int with_feedback) {

#ifdef SWIFT_DEBUG_CHECKS
  if (c->depth != 0) error("Function should be called at the top-level only");
#endif

  /* Have we already unskipped that task? */
  if (c->hydro.star_formation->skip == 0) return;

  /* Activate the star formation task */
  scheduler_activate(s, c->hydro.star_formation);

  /* Activate the star resort tasks at whatever level they are */
  if (with_feedback) {
    cell_activate_star_resort_tasks(c, s);
  }
}

/**
 * @brief Activate the star formation task from the sink as well as the
 * resorting of stars
 *
 * Must be called at the top-level in the tree (where the SF task is...)
 *
 * @param c The (top-level) #cell.
 * @param s The #scheduler.
 * @param with_feedback Are we running with feedback?
 */
void cell_activate_star_formation_sink_tasks(struct cell *c,
                                             struct scheduler *s,
                                             const int with_feedback) {

#ifdef SWIFT_DEBUG_CHECKS
  if (c->depth != 0) error("Function should be called at the top-level only");
#endif

  /* Have we already unskipped that task? */
  if (c->sinks.star_formation_sink->skip == 0) return;

  /* Activate the star formation task */
  scheduler_activate(s, c->sinks.star_formation_sink);

  /* Activate the star resort tasks at whatever level they are */
  if (with_feedback) {
    cell_activate_star_resort_tasks(c, s);
  }
}

/**
 * @brief Activate the sink formation task.
 *
 * Must be called at the top-level in the tree (where the SF task is...)
 *
 * @param c The (top-level) #cell.
 * @param s The #scheduler.
 */
void cell_activate_sink_formation_tasks(struct cell *c, struct scheduler *s) {

#ifdef SWIFT_DEBUG_CHECKS
  if (c->depth != 0) error("Function should be called at the top-level only");
#endif

  /* Have we already unskipped that task? */
  if (c->sinks.sink_formation->skip == 0) return;

  /* Activate the star formation task */
  scheduler_activate(s, c->sinks.sink_formation);
}

/**
 * @brief Recursively activate the hydro ghosts (and implicit links) in a cell
 * hierarchy.
 *
 * @param c The #cell.
 * @param s The #scheduler.
 * @param e The #engine.
 */
void cell_recursively_activate_hydro_ghosts(struct cell *c, struct scheduler *s,
                                            const struct engine *e) {
  /* Early abort? */
  if ((c->hydro.count == 0) || !cell_is_active_hydro(c, e)) return;

  /* Is the ghost at this level? */
  if (c->hydro.ghost[0] != NULL) {
    for (int i = 0; i < HYDRO_GHOST_NTASK; i++) {
      scheduler_activate(s, c->hydro.ghost[i]);
    }
  } else {

#ifdef SWIFT_DEBUG_CHECKS
    if (!c->split)
      error("Reached the leaf level without finding a hydro ghost!");
#endif

    /* Keep recursing */
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        cell_recursively_activate_hydro_ghosts(c->progeny[k], s, e);
  }
}

/**
 * @brief Activate the hydro ghosts (and implicit links) in a cell hierarchy.
 *
 * @param c The #cell.
 * @param s The #scheduler.
 * @param e The #engine.
 */
void cell_activate_hydro_ghosts(struct cell *c, struct scheduler *s,
                                const struct engine *e) {
  scheduler_activate(s, c->hydro.ghost_in);
  scheduler_activate(s, c->hydro.ghost_out);
  cell_recursively_activate_hydro_ghosts(c, s, e);
}

/**
 * @brief Recursively activate the stars ghosts (and implicit links) in a cell
 * hierarchy.
 *
 * @param c The #cell.
 * @param s The #scheduler.
 * @param e The #engine.
 * @param with_star_formation Are we running with star formation?
 * @param with_star_formation_sink Are we running with star formation from
 * sinks?
 */
void cell_recursively_activate_stars_ghosts(
    struct cell *c, struct scheduler *s, const struct engine *e,
    const int with_star_formation, const int with_star_formation_sink) {

  /* Early abort? */
  if (!cell_need_activating_stars(c, e, with_star_formation,
                                  with_star_formation_sink)) {
    return;
  }

  /* Is the ghost at this level? */
  if (c->stars.density_ghost[0] != NULL) {
    for (int i = 0; i < STARS_GHOST_NTASK; i++) {
      scheduler_activate(s, c->stars.density_ghost[i]);
    }
  } else {

#ifdef SWIFT_DEBUG_CHECKS
    if (!c->split)
      error("Reached the leaf level without finding a stars ghost!");
#endif

    /* Keep recursing */
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        cell_recursively_activate_stars_ghosts(
            c->progeny[k], s, e, with_star_formation, with_star_formation_sink);
  }
}

/**
 * @brief Activate the stars ghosts (and implicit links) in a cell hierarchy.
 *
 * @param c The #cell.
 * @param s The #scheduler.
 * @param e The #engine.
 * @param with_star_formation Are we running with star formation?
 * @param with_star_formation_sink Are we running with star formation from
 * sinks?
 */
void cell_activate_stars_ghosts(struct cell *c, struct scheduler *s,
                                const struct engine *e,
                                const int with_star_formation,
                                const int with_star_formation_sink) {
  scheduler_activate(s, c->stars.ghost_in);
  scheduler_activate(s, c->stars.ghost_out);
  cell_recursively_activate_stars_ghosts(c, s, e, with_star_formation,
                                         with_star_formation_sink);
}

/**
 * @brief Recursively activate the cooling (and implicit links) in a cell
 * hierarchy.
 *
 * @param c The #cell.
 * @param s The #scheduler.
 * @param e The #engine.
 */
void cell_recursively_activate_cooling(struct cell *c, struct scheduler *s,
                                       const struct engine *e) {
  /* Early abort? */
  if ((c->hydro.count == 0) || !cell_is_active_hydro(c, e)) return;

  /* Is the cooling at this level? */
  if (c->hydro.cooling[0] != NULL) {
    for (int i = 0; i < HYDRO_COOLING_NTASK; i++) {
      scheduler_activate(s, c->hydro.cooling[i]);
    }
  } else {

#ifdef SWIFT_DEBUG_CHECKS
    if (!c->split)
      error("Reached the leaf level without finding a cooling task!");
#endif

    /* Keep recursing */
    for (int k = 0; k < 8; k++)
      if (c->progeny[k] != NULL)
        cell_recursively_activate_cooling(c->progeny[k], s, e);
  }
}

/**
 * @brief Activate the cooling tasks (and implicit links) in a cell hierarchy.
 *
 * @param c The #cell.
 * @param s The #scheduler.
 * @param e The #engine.
 */
void cell_activate_cooling(struct cell *c, struct scheduler *s,
                           const struct engine *e) {
  scheduler_activate(s, c->hydro.cooling_in);
  scheduler_activate(s, c->hydro.cooling_out);
  cell_recursively_activate_cooling(c, s, e);
}

/**
 * @brief Recurse down in a cell hierarchy until the hydro.super level is
 * reached and activate the spart drift at that level.
 *
 * @param c The #cell to recurse into.
 * @param s The #scheduler.
 */
void cell_activate_super_spart_drifts(struct cell *c, struct scheduler *s) {

  /* Early abort?
   * We can stop if there is no gas as none of it will turn into stars */
  if (c->hydro.count == 0) return;

  if (c == c->hydro.super) {
    cell_activate_drift_spart(c, s);
    cell_set_flag(c, cell_flag_do_stars_drift);
  } else {
    if (c->split) {
      for (int k = 0; k < 8; ++k) {
        if (c->progeny[k] != NULL) {
          cell_activate_super_spart_drifts(c->progeny[k], s);
        }
      }
    } else {
#ifdef SWIFT_DEBUG_CHECKS
      error("Reached a leaf cell without finding a hydro.super!!");
#endif
    }
  }
}

/**
 * @brief Recurse down in a cell hierarchy until the hydro.super level is
 * reached and activate the sink drift at that level.
 *
 * @param c The #cell to recurse into.
 * @param s The #scheduler.
 */
void cell_activate_super_sink_drifts(struct cell *c, struct scheduler *s) {

  /* Early abort? */
  if (c->hydro.count == 0) return;

  if (c == c->hydro.super) {
    cell_activate_drift_sink(c, s);
    cell_set_flag(c, cell_flag_do_sink_drift);
  } else {
    if (c->split) {
      for (int k = 0; k < 8; ++k) {
        if (c->progeny[k] != NULL) {
          cell_activate_super_sink_drifts(c->progeny[k], s);
        }
      }
    } else {
#ifdef SWIFT_DEBUG_CHECKS
      error("Reached a leaf cell without finding a hydro.super!!");
#endif
    }
  }
}

/**
 * @brief Activate the #part drifts on the given cell.
 */
void cell_activate_drift_part(struct cell *c, struct scheduler *s) {
  /* If this cell is already marked for drift, quit early. */
  if (cell_get_flag(c, cell_flag_do_hydro_drift)) return;

  /* Mark this cell for drifting. */
  cell_set_flag(c, cell_flag_do_hydro_drift);

  /* Set the do_sub_drifts all the way up and activate the super drift
     if this has not yet been done. */
  if (c == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->hydro.drift == NULL)
      error("Trying to activate un-existing c->hydro.drift");
#endif
    scheduler_activate(s, c->hydro.drift);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_hydro_sub_drift);
         parent = parent->parent) {
      /* Mark this cell for drifting */
      cell_set_flag(parent, cell_flag_do_hydro_sub_drift);

      if (parent == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->hydro.drift == NULL)
          error("Trying to activate un-existing parent->hydro.drift");
#endif
        scheduler_activate(s, parent->hydro.drift);
        break;
      }
    }
  }
}

/**
 * @brief Activate the #part sync tasks on the given cell.
 */
void cell_activate_sync_part(struct cell *c, struct scheduler *s) {

  /* If this cell is already marked for sync, quit early. */
  if (cell_get_flag(c, cell_flag_do_hydro_sync)) return;

  /* Mark this cell for synchronization. */
  cell_set_flag(c, cell_flag_do_hydro_sync);

  /* Set the do_sub_sync all the way up and activate the super sync
     if this has not yet been done. */
  if (c == c->super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->timestep_sync == NULL)
      error("Trying to activate un-existing c->timestep_sync");
#endif
    scheduler_activate(s, c->timestep_sync);
    scheduler_activate(s, c->top->timestep_collect);
    scheduler_activate(s, c->kick1);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_hydro_sub_sync);
         parent = parent->parent) {
      /* Mark this cell for drifting */
      cell_set_flag(parent, cell_flag_do_hydro_sub_sync);

      if (parent == c->super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->timestep_sync == NULL)
          error("Trying to activate un-existing parent->timestep_sync");
#endif
        scheduler_activate(s, parent->timestep_sync);
        scheduler_activate(s, parent->top->timestep_collect);
        scheduler_activate(s, parent->kick1);
        break;
      }
    }
  }
}

/**
 * @brief Activate the #gpart drifts on the given cell.
 */
void cell_activate_drift_gpart(struct cell *c, struct scheduler *s) {
  /* If this cell is already marked for drift, quit early. */
  if (cell_get_flag(c, cell_flag_do_grav_drift)) return;

  /* Mark this cell for drifting. */
  cell_set_flag(c, cell_flag_do_grav_drift);

  if (c->grav.drift_out != NULL) scheduler_activate(s, c->grav.drift_out);

  /* Set the do_grav_sub_drifts all the way up and activate the super drift
     if this has not yet been done. */
  if (c == c->grav.super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->grav.drift == NULL)
      error("Trying to activate un-existing c->grav.drift");
#endif
    scheduler_activate(s, c->grav.drift);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_grav_sub_drift);
         parent = parent->parent) {
      cell_set_flag(parent, cell_flag_do_grav_sub_drift);

      if (parent->grav.drift_out) {
        scheduler_activate(s, parent->grav.drift_out);
      }

      if (parent == c->grav.super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->grav.drift == NULL)
          error("Trying to activate un-existing parent->grav.drift");
#endif
        scheduler_activate(s, parent->grav.drift);
        break;
      }
    }
  }
}

/**
 * @brief Activate the #spart drifts on the given cell.
 */
void cell_activate_drift_spart(struct cell *c, struct scheduler *s) {
  /* If this cell is already marked for drift, quit early. */
  if (cell_get_flag(c, cell_flag_do_stars_drift)) return;

  /* Mark this cell for drifting. */
  cell_set_flag(c, cell_flag_do_stars_drift);

  /* Set the do_stars_sub_drifts all the way up and activate the super drift
     if this has not yet been done. */
  if (c == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->stars.drift == NULL)
      error("Trying to activate un-existing c->stars.drift");
#endif
    scheduler_activate(s, c->stars.drift);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_stars_sub_drift);
         parent = parent->parent) {
      /* Mark this cell for drifting */
      cell_set_flag(parent, cell_flag_do_stars_sub_drift);

      if (parent == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->stars.drift == NULL)
          error("Trying to activate un-existing parent->stars.drift");
#endif
        scheduler_activate(s, parent->stars.drift);
        break;
      }
    }
  }
}

/**
 * @brief Activate the #bpart drifts on the given cell.
 */
void cell_activate_drift_bpart(struct cell *c, struct scheduler *s) {

  /* If this cell is already marked for drift, quit early. */
  if (cell_get_flag(c, cell_flag_do_bh_drift)) return;

  /* Mark this cell for drifting. */
  cell_set_flag(c, cell_flag_do_bh_drift);

  /* Set the do_black_holes_sub_drifts all the way up and activate the super
     drift if this has not yet been done. */
  if (c == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->black_holes.drift == NULL)
      error("Trying to activate un-existing c->black_holes.drift");
#endif
    scheduler_activate(s, c->black_holes.drift);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_bh_sub_drift);
         parent = parent->parent) {
      /* Mark this cell for drifting */
      cell_set_flag(parent, cell_flag_do_bh_sub_drift);

      if (parent == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->black_holes.drift == NULL)
          error("Trying to activate un-existing parent->black_holes.drift");
#endif
        scheduler_activate(s, parent->black_holes.drift);
        break;
      }
    }
  }
}

/**
 * @brief Activate the #sink drifts on the given cell.
 */
void cell_activate_drift_sink(struct cell *c, struct scheduler *s) {

  /* If this cell is already marked for drift, quit early. */
  if (cell_get_flag(c, cell_flag_do_sink_drift)) return;

  /* Mark this cell for drifting. */
  cell_set_flag(c, cell_flag_do_sink_drift);

  /* Set the do_sink_sub_drifts all the way up and activate the super
     drift if this has not yet been done. */
  if (c == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->sinks.drift == NULL)
      error("Trying to activate un-existing c->sinks.drift");
#endif
    scheduler_activate(s, c->sinks.drift);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_sink_sub_drift);
         parent = parent->parent) {
      /* Mark this cell for drifting */
      cell_set_flag(parent, cell_flag_do_sink_sub_drift);

      if (parent == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->sinks.drift == NULL)
          error("Trying to activate un-existing parent->sinks.drift");
#endif
        scheduler_activate(s, parent->sinks.drift);
        break;
      }
    }
  }
}

/**
 * @brief Activate the drifts on the given cell.
 */
void cell_activate_limiter(struct cell *c, struct scheduler *s) {
  /* If this cell is already marked for limiting, quit early. */
  if (cell_get_flag(c, cell_flag_do_hydro_limiter)) return;

  /* Mark this cell for limiting. */
  cell_set_flag(c, cell_flag_do_hydro_limiter);

  /* Set the do_sub_limiter all the way up and activate the super limiter
     if this has not yet been done. */
  if (c == c->super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->timestep_limiter == NULL)
      error("Trying to activate un-existing c->timestep_limiter");
#endif
    scheduler_activate(s, c->timestep_limiter);
    scheduler_activate(s, c->top->timestep_collect);
    scheduler_activate(s, c->kick1);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL &&
         !cell_get_flag(parent, cell_flag_do_hydro_sub_limiter);
         parent = parent->parent) {
      /* Mark this cell for limiting */
      cell_set_flag(parent, cell_flag_do_hydro_sub_limiter);

      if (parent == c->super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->timestep_limiter == NULL)
          error("Trying to activate un-existing parent->timestep_limiter");
#endif
        scheduler_activate(s, parent->timestep_limiter);
        scheduler_activate(s, parent->top->timestep_collect);
        scheduler_activate(s, parent->kick1);
        break;
      }
    }
  }
}

/**
 * @brief Activate the sorts up a cell hierarchy.
 */
void cell_activate_hydro_sorts_up(struct cell *c, struct scheduler *s) {
  if (c == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->hydro.sorts == NULL)
      error("Trying to activate un-existing c->hydro.sorts");
#endif
    scheduler_activate(s, c->hydro.sorts);
    cell_set_flag(c, cell_flag_skip_rt_sort);
    if (c->nodeID == engine_rank) cell_activate_drift_part(c, s);
  } else {
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_hydro_sub_sort);
         parent = parent->parent) {
      cell_set_flag(parent, cell_flag_do_hydro_sub_sort);
      if (parent == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
        if (parent->hydro.sorts == NULL)
          error("Trying to activate un-existing parents->hydro.sorts");
#endif
        scheduler_activate(s, parent->hydro.sorts);
        cell_set_flag(parent, cell_flag_skip_rt_sort);
        if (parent->nodeID == engine_rank) cell_activate_drift_part(parent, s);
        break;
      }
    }
  }
}

/**
 * @brief Activate the sorts on a given cell, if needed.
 */
void cell_activate_hydro_sorts(struct cell *c, int sid, struct scheduler *s) {
  /* Do we need to re-sort? */
  if (c->hydro.dx_max_sort > space_maxreldx * c->dmin) {
    /* Climb up the tree to active the sorts in that direction */
    for (struct cell *finger = c; finger != NULL; finger = finger->parent) {
      if (finger->hydro.requires_sorts) {
        atomic_or(&finger->hydro.do_sort, finger->hydro.requires_sorts);
        cell_activate_hydro_sorts_up(finger, s);
      }
      finger->hydro.sorted = 0;
    }
  }

  /* Has this cell been sorted at all for the given sid? */
  if (!(c->hydro.sorted & (1 << sid)) || c->nodeID != engine_rank) {
    atomic_or(&c->hydro.do_sort, (1 << sid));
    cell_activate_hydro_sorts_up(c, s);
  }
}

/**
 * @brief Activate the sorts up a cell hierarchy. Activate drifts
 * and hydro sorts on local cells, and rt_sorts on foreign cells.
 */
void cell_activate_rt_sorts_up(struct cell *c, struct scheduler *s) {

  cell_set_flag(c, cell_flag_rt_requests_sort);

  if (c == c->hydro.super) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->nodeID == engine_rank && c->hydro.sorts == NULL)
      error("Trying to activate non-existing c->hydro.sorts");
    if (c->nodeID != engine_rank && c->rt.rt_sorts == NULL)
      error("Trying to activate non-existing c->rt.rt_sorts");
#endif
    if (c->nodeID == engine_rank) {
      cell_set_flag(c, cell_flag_skip_rt_sort);
      scheduler_activate(s, c->hydro.sorts);
    } else {
      scheduler_activate(s, c->rt.rt_sorts);
    }
  } else {

    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_rt_sub_sort);
         parent = parent->parent) {

      /* Need a separate flag for RT sub sorts because RT sorts don't
       * necessarily activate the hydro sorts tasks, yet the do_hydro_sub_sort
       * flag is used as an early exit while climbing up the tree. */
      cell_set_flag(parent, cell_flag_do_rt_sub_sort);
      cell_set_flag(parent, cell_flag_rt_requests_sort);

      if (parent == c->hydro.super) {

#ifdef SWIFT_DEBUG_CHECKS
        if (parent->nodeID == engine_rank && parent->hydro.sorts == NULL)
          error("Trying to activate non-existing parents->hydro.sorts");
        if (parent->nodeID != engine_rank && parent->rt.rt_sorts == NULL)
          error("Trying to activate non-existing parents->rt.rt_sorts");
#endif

        if (parent->nodeID == engine_rank) {
          /* Mark the progeny to skip the RT sort as well */
          cell_set_flag(c, cell_flag_skip_rt_sort);
          scheduler_activate(s, parent->hydro.sorts);
        } else {
          scheduler_activate(s, parent->rt.rt_sorts);
        }
        break;
      }
    }
  }
}

/**
 * @brief Activate the sorts on a given cell, if needed. Activate
 * hydro sorts on local cells, and rt_sorts on foreign cells.
 */
void cell_activate_rt_sorts(struct cell *c, int sid, struct scheduler *s) {
  /* Do we need to re-sort? */
  if (c->hydro.dx_max_sort > space_maxreldx * c->dmin) {
    /* Climb up the tree to active the sorts in that direction */
    for (struct cell *finger = c; finger != NULL; finger = finger->parent) {
      if (finger->hydro.requires_sorts) {
        atomic_or(&finger->hydro.do_sort, finger->hydro.requires_sorts);
        cell_activate_rt_sorts_up(finger, s);
      }
      finger->hydro.sorted = 0;
    }
  }

  /* Has this cell been sorted at all for the given sid? */
  if (!(c->hydro.sorted & (1 << sid)) || c->nodeID != engine_rank) {
    atomic_or(&c->hydro.do_sort, (1 << sid));
    cell_activate_rt_sorts_up(c, s);
  }
}

/**
 * @brief Mark cells up a hierarchy to not run RT sorts.
 * */
void cell_set_skip_rt_sort_flag_up(struct cell *c) {

  for (struct cell *finger = c; finger != NULL; finger = finger->parent) {
    cell_set_flag(finger, cell_flag_skip_rt_sort);
  }
}

/**
 * @brief Activate the sorts up a cell hierarchy.
 */
void cell_activate_stars_sorts_up(struct cell *c, struct scheduler *s) {

  if (c == c->hydro.super) {

#ifdef SWIFT_DEBUG_CHECKS
    if (c->stars.sorts == NULL)
      error("Trying to activate un-existing c->stars.sorts");
#endif
    scheduler_activate(s, c->stars.sorts);
    if (c->nodeID == engine_rank) {
      cell_activate_drift_spart(c, s);
    }
  } else {

    /* Climb up the tree and set the flags */
    for (struct cell *parent = c->parent;
         parent != NULL && !cell_get_flag(parent, cell_flag_do_stars_sub_sort);
         parent = parent->parent) {

      cell_set_flag(parent, cell_flag_do_stars_sub_sort);

      /* Reached the super-level? Activate the task and abort */
      if (parent == c->hydro.super) {

#ifdef SWIFT_DEBUG_CHECKS
        if (parent->stars.sorts == NULL)
          error("Trying to activate un-existing parents->stars.sorts");
#endif
        scheduler_activate(s, parent->stars.sorts);
        if (parent->nodeID == engine_rank) cell_activate_drift_spart(parent, s);
        break;
      }
    }
  }
}

/**
 * @brief Activate the sorts on a given cell, if needed.
 */
void cell_activate_stars_sorts(struct cell *c, int sid, struct scheduler *s) {

  /* Do we need to re-sort? */
  if (c->stars.dx_max_sort > space_maxreldx * c->dmin) {

    /* Climb up the tree to active the sorts in that direction */
    for (struct cell *finger = c; finger != NULL; finger = finger->parent) {
      if (finger->stars.requires_sorts) {
        atomic_or(&finger->stars.do_sort, finger->stars.requires_sorts);
        cell_activate_stars_sorts_up(finger, s);
      }
      finger->stars.sorted = 0;
    }
  }

  /* Has this cell been sorted at all for the given sid? */
  if (!(c->stars.sorted & (1 << sid)) || c->nodeID != engine_rank) {
    atomic_or(&c->stars.do_sort, (1 << sid));
    cell_activate_stars_sorts_up(c, s);
  }
}

/**
 * @brief Traverse a sub-cell task and activate the hydro drift tasks that are
 * required by a hydro task
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in.
 * @param s The task #scheduler.
 * @param with_timestep_limiter Are we running with time-step limiting on?
 */
void cell_activate_subcell_hydro_tasks(struct cell *ci, struct cell *cj,
                                       struct scheduler *s,
                                       const int with_timestep_limiter) {
  const struct engine *e = s->space->e;

  /* Store the current dx_max and h_max values. */
  ci->hydro.dx_max_part_old = ci->hydro.dx_max_part;
  ci->hydro.h_max_old = ci->hydro.h_max;

  if (cj != NULL) {
    cj->hydro.dx_max_part_old = cj->hydro.dx_max_part;
    cj->hydro.h_max_old = cj->hydro.h_max;
  }

  /* Self interaction? */
  if (cj == NULL) {
    /* Do anything? */
    if (ci->hydro.count == 0 || !cell_is_active_hydro(ci, e)) return;

    /* Recurse? */
    if (cell_can_recurse_in_self_hydro_task(ci)) {
      /* Loop over all progenies and pairs of progenies */
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_hydro_tasks(ci->progeny[j], NULL, s,
                                            with_timestep_limiter);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_hydro_tasks(ci->progeny[j], ci->progeny[k],
                                                s, with_timestep_limiter);
        }
      }
    } else {
      /* We have reached the bottom of the tree: activate drift */
      cell_activate_drift_part(ci, s);
      if (with_timestep_limiter) cell_activate_limiter(ci, s);
    }
  }

  /* Otherwise, pair interation */
  else {
    /* Should we even bother? */
    if (!cell_is_active_hydro(ci, e) && !cell_is_active_hydro(cj, e)) return;
    if (ci->hydro.count == 0 || cj->hydro.count == 0) return;

    /* Get the orientation of the pair. */
    double shift[3];
    const int sid = space_getsid_and_swap_cells(s->space, &ci, &cj, shift);

    /* recurse? */
    if (cell_can_recurse_in_pair_hydro_task(
            ci, cj, max(ci->hydro.h_max, cj->hydro.h_max))) {
      const struct cell_split_pair *csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
          cell_activate_subcell_hydro_tasks(ci->progeny[pid], cj->progeny[pjd],
                                            s, with_timestep_limiter);
      }
    }

    /* Otherwise, activate the sorts and drifts. */
    else if (cell_is_active_hydro(ci, e) || cell_is_active_hydro(cj, e)) {
      /* We are going to interact this pair, so store some values. */
      atomic_or(&ci->hydro.requires_sorts, 1 << sid);
      atomic_or(&cj->hydro.requires_sorts, 1 << sid);
      ci->hydro.dx_max_sort_old = ci->hydro.dx_max_sort;
      cj->hydro.dx_max_sort_old = cj->hydro.dx_max_sort;

      /* Activate the drifts if the cells are local. */
      if (ci->nodeID == engine_rank) cell_activate_drift_part(ci, s);
      if (cj->nodeID == engine_rank) cell_activate_drift_part(cj, s);

      /* Also activate the time-step limiter */
      if (ci->nodeID == engine_rank && with_timestep_limiter)
        cell_activate_limiter(ci, s);
      if (cj->nodeID == engine_rank && with_timestep_limiter)
        cell_activate_limiter(cj, s);

      /* Do we need to sort the cells? */
      cell_activate_hydro_sorts(ci, sid, s);
      cell_activate_hydro_sorts(cj, sid, s);
    }
  } /* Otherwise, pair interation */
}

/**
 * @brief Traverse a sub-cell task and activate the stars drift tasks that are
 * required by a stars task
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in.
 * @param s The task #scheduler.
 * @param with_star_formation Are we running with star formation switched on?
 * @param with_star_formation Are we running with star formation from the sinks
 * switched on?
 * @param with_timestep_sync Are we running with time-step synchronization on?
 */
void cell_activate_subcell_stars_tasks(struct cell *ci, struct cell *cj,
                                       struct scheduler *s,
                                       const int with_star_formation,
                                       const int with_star_formation_sink,
                                       const int with_timestep_sync) {
  const struct engine *e = s->space->e;

  /* Store the current dx_max and h_max values. */
  ci->stars.dx_max_part_old = ci->stars.dx_max_part;
  ci->stars.h_max_old = ci->stars.h_max;
  ci->stars.h_hii_max_old = ci->stars.h_hii_max;
  ci->hydro.dx_max_part_old = ci->hydro.dx_max_part;
  ci->hydro.h_max_old = ci->hydro.h_max;

  if (cj != NULL) {
    cj->stars.dx_max_part_old = cj->stars.dx_max_part;
    cj->stars.h_max_old = cj->stars.h_max;
    cj->stars.h_hii_max_old = cj->stars.h_hii_max;
    cj->hydro.dx_max_part_old = cj->hydro.dx_max_part;
    cj->hydro.h_max_old = cj->hydro.h_max;
  }

  /* Self interaction? */
  if (cj == NULL) {

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);

    /* Do anything? */
    if (!ci_active || ci->hydro.count == 0 ||
        (!with_star_formation && !with_star_formation_sink &&
         ci->stars.count == 0))
      return;

    /* Recurse? */
    if (cell_can_recurse_in_self_stars_task(ci)) {
      /* Loop over all progenies and pairs of progenies */
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_stars_tasks(
              ci->progeny[j], NULL, s, with_star_formation,
              with_star_formation_sink, with_timestep_sync);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_stars_tasks(
                  ci->progeny[j], ci->progeny[k], s, with_star_formation,
                  with_star_formation_sink, with_timestep_sync);
        }
      }
    } else {
      /* We have reached the bottom of the tree: activate drift */
      cell_activate_drift_spart(ci, s);
      cell_activate_drift_part(ci, s);
      if (with_timestep_sync) cell_activate_sync_part(ci, s);
    }
  }

  /* Otherwise, pair interaction */
  else {

    /* Get the orientation of the pair. */
    double shift[3];
    const int sid = space_getsid_and_swap_cells(s->space, &ci, &cj, shift);

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);
    const int cj_active = cell_need_activating_stars(cj, e, with_star_formation,
                                                     with_star_formation_sink);

    /* Should we even bother? */
    if (!ci_active && !cj_active) return;

    /* recurse? */
    if (cell_can_recurse_in_pair_stars_task(ci, cj, ci->stars.h_max) &&
        cell_can_recurse_in_pair_stars_task(cj, ci, cj->stars.h_max)) {

      const struct cell_split_pair *csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
          cell_activate_subcell_stars_tasks(
              ci->progeny[pid], cj->progeny[pjd], s, with_star_formation,
              with_star_formation_sink, with_timestep_sync);
      }
    }

    /* Otherwise, activate the sorts and drifts. */
    else {

      if (ci_active) {

        /* We are going to interact this pair, so store some values. */
        atomic_or(&cj->hydro.requires_sorts, 1 << sid);
        atomic_or(&ci->stars.requires_sorts, 1 << sid);

        cj->hydro.dx_max_sort_old = cj->hydro.dx_max_sort;
        ci->stars.dx_max_sort_old = ci->stars.dx_max_sort;

        /* Activate the drifts if the cells are local. */
        if (ci->nodeID == engine_rank) cell_activate_drift_spart(ci, s);
        if (cj->nodeID == engine_rank) cell_activate_drift_part(cj, s);
        if (cj->nodeID == engine_rank && with_timestep_sync)
          cell_activate_sync_part(cj, s);

        /* Do we need to sort the cells? */
        cell_activate_hydro_sorts(cj, sid, s);
        cell_activate_stars_sorts(ci, sid, s);
      }

      if (cj_active) {

        /* We are going to interact this pair, so store some values. */
        atomic_or(&cj->stars.requires_sorts, 1 << sid);
        atomic_or(&ci->hydro.requires_sorts, 1 << sid);

        ci->hydro.dx_max_sort_old = ci->hydro.dx_max_sort;
        cj->stars.dx_max_sort_old = cj->stars.dx_max_sort;

        /* Activate the drifts if the cells are local. */
        if (ci->nodeID == engine_rank) cell_activate_drift_part(ci, s);
        if (cj->nodeID == engine_rank) cell_activate_drift_spart(cj, s);
        if (ci->nodeID == engine_rank && with_timestep_sync)
          cell_activate_sync_part(ci, s);

        /* Do we need to sort the cells? */
        cell_activate_hydro_sorts(ci, sid, s);
        cell_activate_stars_sorts(cj, sid, s);
      }
    }
  } /* Otherwise, pair interation */
}

/**
 * @brief Traverse a sub-cell task and activate the black_holes drift tasks that
 * are required by a black_holes task
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in.
 * @param s The task #scheduler.
 * @param with_timestep_sync Are we running with time-step synchronization on?
 */
void cell_activate_subcell_black_holes_tasks(struct cell *ci, struct cell *cj,
                                             struct scheduler *s,
                                             const int with_timestep_sync) {
  const struct engine *e = s->space->e;

  /* Store the current dx_max and h_max values. */
  ci->black_holes.dx_max_part_old = ci->black_holes.dx_max_part;
  ci->black_holes.h_max_old = ci->black_holes.h_max;
  ci->hydro.dx_max_part_old = ci->hydro.dx_max_part;
  ci->hydro.h_max_old = ci->hydro.h_max;

  if (cj != NULL) {
    cj->black_holes.dx_max_part_old = cj->black_holes.dx_max_part;
    cj->black_holes.h_max_old = cj->black_holes.h_max;
    cj->hydro.dx_max_part_old = cj->hydro.dx_max_part;
    cj->hydro.h_max_old = cj->hydro.h_max;
  }

  /* Self interaction? */
  if (cj == NULL) {
    /* Do anything? */
    if (!cell_is_active_black_holes(ci, e) || ci->hydro.count == 0 ||
        ci->black_holes.count == 0)
      return;

    /* Recurse? */
    if (cell_can_recurse_in_self_black_holes_task(ci)) {
      /* Loop over all progenies and pairs of progenies */
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_black_holes_tasks(ci->progeny[j], NULL, s,
                                                  with_timestep_sync);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_black_holes_tasks(
                  ci->progeny[j], ci->progeny[k], s, with_timestep_sync);
        }
      }
    } else {
      /* We have reached the bottom of the tree: activate drift */
      cell_activate_drift_bpart(ci, s);
      cell_activate_drift_part(ci, s);
      if (with_timestep_sync) cell_activate_sync_part(ci, s);
    }
  }

  /* Otherwise, pair interation */
  else {

    /* Get the orientation of the pair. */
    double shift[3];
    const int sid = space_getsid_and_swap_cells(s->space, &ci, &cj, shift);

    const int ci_active = cell_is_active_black_holes(ci, e);
    const int cj_active = cell_is_active_black_holes(cj, e);

    /* Should we even bother? */
    if (!ci_active && !cj_active) return;

    /* recurse? */
    if (cell_can_recurse_in_pair_black_holes_task(ci, cj,
                                                  ci->black_holes.h_max)) {
      const struct cell_split_pair *csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
          cell_activate_subcell_black_holes_tasks(
              ci->progeny[pid], cj->progeny[pjd], s, with_timestep_sync);
      }
    }

    /* Otherwise, activate the drifts. */
    else if (ci_active || cj_active) {

      /* Note we need to drift *both* BH cells to deal with BH<->BH swallows
       * But we only need to drift the gas cell if the *other* cell has an
       * active BH */

      /* Activate the drifts if the cells are local. */
      if (ci->nodeID == engine_rank) cell_activate_drift_bpart(ci, s);
      if (cj->nodeID == engine_rank && ci_active)
        cell_activate_drift_part(cj, s);
      if (cj->nodeID == engine_rank && ci_active && with_timestep_sync)
        cell_activate_sync_part(cj, s);

      /* Activate the drifts if the cells are local. */
      if (ci->nodeID == engine_rank && cj_active)
        cell_activate_drift_part(ci, s);
      if (cj->nodeID == engine_rank) cell_activate_drift_bpart(cj, s);
      if (ci->nodeID == engine_rank && cj_active && with_timestep_sync)
        cell_activate_sync_part(ci, s);
    }
  } /* Otherwise, pair interation */
}

/**
 * @brief Traverse a sub-cell task and activate the sinks drift tasks that
 * are required by a sinks task
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in.
 * @param s The task #scheduler.
 * @param with_timestep_sync Are we running with time-step synchronization on?
 */
void cell_activate_subcell_sinks_tasks(struct cell *ci, struct cell *cj,
                                       struct scheduler *s,
                                       const int with_timestep_sync) {
  const struct engine *e = s->space->e;

  /* Store the current dx_max and h_max values. */
  ci->sinks.dx_max_part_old = ci->sinks.dx_max_part;
  ci->sinks.h_max_old = ci->sinks.h_max;
  ci->hydro.dx_max_part_old = ci->hydro.dx_max_part;
  ci->hydro.h_max_old = ci->hydro.h_max;

  if (cj != NULL) {
    cj->sinks.dx_max_part_old = cj->sinks.dx_max_part;
    cj->sinks.h_max_old = cj->sinks.h_max;
    cj->hydro.dx_max_part_old = cj->hydro.dx_max_part;
    cj->hydro.h_max_old = cj->hydro.h_max;
  }

  /* Self interaction? */
  if (cj == NULL) {

    const int ci_active =
        cell_is_active_sinks(ci, e) || cell_is_active_hydro(ci, e);

    /* Do anything? */
    if (!ci_active || (ci->hydro.count == 0 && ci->sinks.count == 0)) return;

    /* Recurse? */
    if (cell_can_recurse_in_self_sinks_task(ci)) {
      /* Loop over all progenies and pairs of progenies */
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_sinks_tasks(ci->progeny[j], NULL, s,
                                            with_timestep_sync);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_sinks_tasks(ci->progeny[j], ci->progeny[k],
                                                s, with_timestep_sync);
        }
      }
    } else {
      /* We have reached the bottom of the tree: activate drift */
      cell_activate_drift_sink(ci, s);
      cell_activate_drift_part(ci, s);
    }
  }

  /* Otherwise, pair interation */
  else {
    /* Get the orientation of the pair. */
    double shift[3];
    const int sid = space_getsid_and_swap_cells(s->space, &ci, &cj, shift);

    const int ci_active =
        cell_is_active_sinks(ci, e) || cell_is_active_hydro(ci, e);
    const int cj_active =
        cell_is_active_sinks(cj, e) || cell_is_active_hydro(cj, e);

    /* Should we even bother? */
    if (!ci_active && !cj_active) return;

    /* recurse? */
    if (cell_can_recurse_in_pair_sinks_task(ci, cj, ci->sinks.h_max)) {

      const struct cell_split_pair *csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
          cell_activate_subcell_sinks_tasks(ci->progeny[pid], cj->progeny[pjd],
                                            s, with_timestep_sync);
      }
    }

    /* Otherwise, activate the sorts and drifts. */
    else {
      /* Note we need to drift *both* sink cells to deal with sink<->sink
       * swallows But we only need to drift the gas cell if the *other* cell has
       * an active sink */

      if (ci_active || cj_active) {
        /* Activate the drifts if the cells are local. */
        if (ci->nodeID == engine_rank) cell_activate_drift_sink(ci, s);
        if (cj->nodeID == engine_rank && ci_active)
          cell_activate_drift_part(cj, s);

        /* Activate the drifts if the cells are local. */
        if (ci->nodeID == engine_rank && cj_active)
          cell_activate_drift_part(ci, s);
        if (cj->nodeID == engine_rank) cell_activate_drift_sink(cj, s);
      }
    }
  } /* Otherwise, pair interation */
}

/**
 * @brief The cells on which cell_activate_subcell_grav_tasks() set an unskip
 * flag during the current unskip, so that the flags can be cleared at its end
 * without walking the trees.
 */
struct cell_grav_unskip_list {

  /*! The cells */
  struct cell **cells;

  /*! Number of cells that fit in the list */
  long long size;

  /*! Number of cells in the list */
  long long count;
};

/**
 * @brief Allocate an empty list of cells with a gravity unskip flag.
 */
struct cell_grav_unskip_list *cell_grav_unskip_list_new(void) {

  struct cell_grav_unskip_list *list = (struct cell_grav_unskip_list *)calloc(
      1, sizeof(struct cell_grav_unskip_list));

  if (list == NULL) {
    error("Failed to allocate the list of cells with unskip flags.");
  }

  return list;
}

/**
 * @brief Free a list of cells with a gravity unskip flag.
 *
 * @param list The list.
 */
void cell_grav_unskip_list_free(struct cell_grav_unskip_list *list) {

  if (list == NULL) return;

  free(list->cells);
  free(list);
}

/**
 * @brief Make sure the list of cells with a gravity unskip flag can hold all
 * the cells of the space.
 *
 * Must be called before the unskip, when the list is empty.
 *
 * @param s The #space.
 */
void cell_grav_unskip_list_reserve(struct space *s) {

  struct cell_grav_unskip_list *list = s->grav_unskip_flagged;

#ifdef SWIFT_DEBUG_CHECKS
  if (list->count != 0)
    error("The list of cells with unskip flags is not empty.");
#endif

  if (list->size >= s->tot_cells) return;

  /* Leave some room for the growth of the number of cells */
  const long long new_size = 1.2 * s->tot_cells;

  free(list->cells);
  list->cells = (struct cell **)malloc(new_size * sizeof(struct cell *));
  if (list->cells == NULL) {
    error("Failed to allocate the list of cells with unskip flags.");
  }
  list->size = new_size;
}

/**
 * @brief Set one of the gravity unskip flags of a cell and record the cell
 * the first time one of these flags is set on it.
 *
 * @param c The #cell.
 * @param flag The flag (cell_flag_unskip_self_grav_processed or
 * cell_flag_unskip_pair_grav_processed).
 * @param list The list of cells with a gravity unskip flag.
 */
static void cell_set_grav_unskip_flag(struct cell *c, const uint32_t flag,
                                      struct cell_grav_unskip_list *list) {

  const uint32_t both = cell_flag_unskip_self_grav_processed |
                        cell_flag_unskip_pair_grav_processed;

  /* Was one of the flags already set (i.e. is the cell already listed)? */
  const uint32_t old = atomic_or(&c->flags, flag);
  if (old & both) return;

  /* Get a slot in the list */
  const long long ind = atomic_inc(&list->count);

  if (ind >= list->size) {
    error("Too many cells with a gravity unskip flag (%lld, list size %lld).",
          ind + 1, list->size);
  }

  /* Add the cell with flags to the list */
  list->cells[ind] = c;
}

/**
 * @brief Clear the gravity unskip flags of a range of the list of flagged
 * cells (threadpool mapper).
 */
static void cell_clear_grav_unskip_flags_mapper(void *map_data,
                                                int num_elements,
                                                void *extra_data) {

  struct cell **cells = (struct cell **)map_data;

  for (int k = 0; k < num_elements; k++) {
    cell_clear_flag(cells[k], cell_flag_unskip_self_grav_processed |
                                  cell_flag_unskip_pair_grav_processed);
  }
}

/**
 * @brief Clear the gravity unskip flags set by
 * cell_activate_subcell_grav_tasks() during the unskip that just ended.
 *
 * Must be called after all the threads are done with the unskip.
 *
 * @param s The #space.
 * @param tp The #threadpool to use.
 */
void cell_clear_grav_unskip_flags(struct space *s, struct threadpool *tp) {

  struct cell_grav_unskip_list *list = s->grav_unskip_flagged;
  const long long count = list->count;
  if (count == 0) return;

  /* Only use the threads when there is enough work */
  if (count > 10000)
    threadpool_map(tp, cell_clear_grav_unskip_flags_mapper, list->cells,
                   (int)count, sizeof(struct cell *),
                   threadpool_auto_chunk_size, NULL);
  else
    cell_clear_grav_unskip_flags_mapper(list->cells, (int)count, NULL);

  list->count = 0;
}

/**
 * @brief Traverse a sub-cell task and activate the gravity drift tasks that
 * are required by a self gravity task.
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in.
 * @param s The task #scheduler.
 *
 * @return 1 if the cell and its progeny have fully been treated.
 */
int cell_activate_subcell_grav_tasks(struct cell *restrict ci,
                                     struct cell *restrict cj,
                                     struct scheduler *s) {

  /* Some constants */
  const struct space *sp = s->space;
  const struct engine *e = sp->e;
  const int nodeID = e->nodeID;

  /* Self interaction? */
  if (cj == NULL) {

    /* Do anything? */
    if (ci->grav.count == 0 || !cell_is_active_gravity(ci, e)) return 1;

    /* Has it already been processed? */
    if (cell_get_flag(ci, cell_flag_unskip_self_grav_processed)) return 1;

    /* Recurse? */
    if (ci->split) {

      /* Loop over all progenies and pairs of progenies */
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_grav_tasks(ci->progeny[j], NULL, s);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_grav_tasks(ci->progeny[j], ci->progeny[k],
                                               s);
        }
      }
    } else {

      /* We have reached the bottom of the tree: activate gpart drift */
      cell_activate_drift_gpart(ci, s);
    }

    /* Flag the cell has having been treated */
    cell_set_grav_unskip_flag(ci, cell_flag_unskip_self_grav_processed,
                              sp->grav_unskip_flagged);

    /* And also return that information */
    return 1;
  }

  /* Pair interaction */
  else {

    /* Has it already been processed? */
    if (cell_get_flag(ci, cell_flag_unskip_pair_grav_processed) &&
        cell_get_flag(cj, cell_flag_unskip_pair_grav_processed))
      return 1;

    /* Anything to do here?
     * Note that Here we return 0 as another pair direction for either of
     * the two cells could pass the tests. */
    const int do_ci = cell_is_active_gravity(ci, e) && ci->nodeID == nodeID;
    const int do_cj = cell_is_active_gravity(cj, e) && cj->nodeID == nodeID;
    if (!do_ci && !do_cj) return 0;

    /* Return 0 for empty pairs. */
    /* Not for void cells though. These need to be considered regardless of the
     * fact they are "empty" in terms of particles because they contain the zoom
     * region when running a zoom simulation). */
    if (cell_is_empty_mpole(ci) || cell_is_empty_mpole(cj)) return 0;

    /* Atomically drift the multipoles in ci and cj if needs be */
    cell_drift_multipole_if_needed(ci, e);
    cell_drift_multipole_if_needed(cj, e);

    /* Can we use multipoles ? */
    /* NOTE: If we are consider 2 zoom cells then the periodicity is wrong (zoom
     * cells are not periodic at the zoom region boundary), but we don't care
     * because wrapping will have no effect in this context. */
    if (cell_can_use_pair_mm(ci, cj, e, sp, /*use_rebuild_data=*/0,
                             /*is_tree_walk=*/1,
                             /*periodic boundaries*/ sp->periodic,
                             /*use_mesh*/ sp->periodic)) {

      /* Ok, no need to drift anything */
      return 0;
    }

    /* Otherwise, if we are at the bottom, activate the gpart drifts. */
    else if (!ci->split && !cj->split) {

      /* Activate the drifts if the cells are local. */
      if (cell_is_active_gravity(ci, e) || cell_is_active_gravity(cj, e)) {

        cell_set_grav_unskip_flag(ci, cell_flag_unskip_pair_grav_processed,
                                  sp->grav_unskip_flagged);
        cell_set_grav_unskip_flag(cj, cell_flag_unskip_pair_grav_processed,
                                  sp->grav_unskip_flagged);

        if (ci->nodeID == nodeID) cell_activate_drift_gpart(ci, s);
        if (cj->nodeID == nodeID) cell_activate_drift_gpart(cj, s);
      }

      /* And return that information */
      return 1;

    }

    /* Ok, we can still recurse at least on one side. */
    else {

      /* Recover the multipole information */
      const struct gravity_tensors *const multi_i = ci->grav.multipole;
      const struct gravity_tensors *const multi_j = cj->grav.multipole;
      const double ri_max = multi_i->r_max;
      const double rj_max = multi_j->r_max;

      int ci_number_children = 0, cj_number_children = 0;
      int progenies_all_processed = 0;

      /* Let's open up the largest of the two cells,
       * provided it is split into smaller cells. */

      if (ri_max > rj_max) {

        if (ci->split) {

          /* Loop over ci's children, activate what is needed and
           * collect the number of cells that have been fully processed */
          for (int k = 0; k < 8; k++) {
            if (ci->progeny[k] != NULL) {
              ci_number_children++;
              progenies_all_processed +=
                  cell_activate_subcell_grav_tasks(ci->progeny[k], cj, s);
            }
          }

          const int cell_done = (progenies_all_processed == ci_number_children);

          /* Flag the cells as being fully processed. */
          if (cell_done) {
            cell_set_grav_unskip_flag(ci, cell_flag_unskip_pair_grav_processed,
                                      sp->grav_unskip_flagged);
          }

          return cell_done;

        } else if (cj->split) {

          /* Loop over cj's children, activate what is needed and
           * collect the number of cells that have been fully processed */
          for (int k = 0; k < 8; k++) {
            if (cj->progeny[k] != NULL) {
              cj_number_children++;
              progenies_all_processed +=
                  cell_activate_subcell_grav_tasks(ci, cj->progeny[k], s);
            }
          }

          const int cell_done = (progenies_all_processed == cj_number_children);

          /* Flag the cells as being fully processed. */
          if (cell_done) {
            cell_set_grav_unskip_flag(cj, cell_flag_unskip_pair_grav_processed,
                                      sp->grav_unskip_flagged);
          }

          return cell_done;

        } else {

#ifdef SWIFT_DEBUG_CHECKS
          error("Fundamental error in the logic");
#endif
        }

      } else if (rj_max >= ri_max) {

        if (cj->split) {

          /* Loop over cj's children, activate what is needed and
           * collect the number of cells that have been fully processed */
          for (int k = 0; k < 8; k++) {
            if (cj->progeny[k] != NULL) {
              cj_number_children++;
              progenies_all_processed +=
                  cell_activate_subcell_grav_tasks(ci, cj->progeny[k], s);
            }
          }

          const int cell_done = (progenies_all_processed == cj_number_children);

          /* Flag the cells as being fully processed. */
          if (cell_done) {
            cell_set_grav_unskip_flag(cj, cell_flag_unskip_pair_grav_processed,
                                      sp->grav_unskip_flagged);
          }

          return cell_done;

        } else if (ci->split) {

          /* Loop over ci's children, activate what is needed and
           * collect the number of cells that have been fully processed */
          for (int k = 0; k < 8; k++) {
            if (ci->progeny[k] != NULL) {
              ci_number_children++;
              progenies_all_processed +=
                  cell_activate_subcell_grav_tasks(ci->progeny[k], cj, s);
            }
          }

          const int cell_done = (progenies_all_processed == ci_number_children);

          /* Flag the cells as being done. */
          if (cell_done) {
            cell_set_grav_unskip_flag(ci, cell_flag_unskip_pair_grav_processed,
                                      sp->grav_unskip_flagged);
          }

          return cell_done;

        } else {
#ifdef SWIFT_DEBUG_CHECKS
          error("Fundamental error in the logic");
#endif
        }
      }
    }
  }
#ifdef SWIFT_DEBUG_CHECKS
  error("Fundamental error in the logic");
#endif
  return -1;
}

/**
 * @brief Traverse a sub-cell task and activate the gravity drift tasks that
 * are required by an external gravity task.
 *
 * @param ci The #cell we recurse in.
 * @param s The task #scheduler.
 */
void cell_activate_subcell_external_grav_tasks(struct cell *ci,
                                               struct scheduler *s) {
  /* Some constants */
  const struct space *sp = s->space;
  const struct engine *e = sp->e;

  /* Do anything? */
  if (!cell_is_active_gravity(ci, e)) return;

  /* Recurse? */
  if (ci->split) {
    /* Loop over all progenies (no need for pairs for self-gravity) */
    for (int j = 0; j < 8; j++) {
      if (ci->progeny[j] != NULL) {
        cell_activate_subcell_external_grav_tasks(ci->progeny[j], s);
      }
    }
  } else {
    /* We have reached the bottom of the tree: activate gpart drift */
    cell_activate_drift_gpart(ci, s);
  }
}

/**
 * @brief Traverse a sub-cell task and activate the sort tasks that are
 * required by a RT task
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in.
 * @param s The task #scheduler.
 * @param sub_cycle Are we in a subcycle or not?
 */
void cell_activate_subcell_rt_tasks(struct cell *ci, struct cell *cj,
                                    struct scheduler *s, const int sub_cycle) {

  /* Only do this during real time steps, not during subcycling. */
  if (sub_cycle) return;
  const struct engine *e = s->space->e;

  /* Store the current dx_max and h_max values. */
  ci->hydro.dx_max_part_old = ci->hydro.dx_max_part;
  ci->hydro.h_max_old = ci->hydro.h_max;

  if (cj != NULL) {
    cj->hydro.dx_max_part_old = cj->hydro.dx_max_part;
    cj->hydro.h_max_old = cj->hydro.h_max;
  }

  const int ci_active = cell_is_rt_active(ci, e);
  const int cj_active = ((cj != NULL) && cell_is_rt_active(cj, e));

  /* Self interaction? */
  if (cj == NULL) {
    /* Do anything? */
    if (ci->hydro.count == 0 || !ci_active) return;

    /* Recurse? */
    if (cell_can_recurse_in_self_hydro_task(ci)) {
      /* Loop over all progenies and pairs of progenies */
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_rt_tasks(ci->progeny[j], NULL, s, sub_cycle);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_rt_tasks(ci->progeny[j], ci->progeny[k], s,
                                             sub_cycle);
        }
      }
    }
  }

  /* Otherwise, pair interation */
  else {

    /* Should we even bother? */
    if (!ci_active && !cj_active) return;
    if (ci->hydro.count == 0 || cj->hydro.count == 0) return;

    /* Get the orientation of the pair. */
    double shift[3];
    const int sid = space_getsid_and_swap_cells(s->space, &ci, &cj, shift);

    /* recurse? */
    if (cell_can_recurse_in_pair_hydro_task(
            ci, cj, max(ci->hydro.h_max, cj->hydro.h_max))) {
      const struct cell_split_pair *csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
          cell_activate_subcell_rt_tasks(ci->progeny[pid], cj->progeny[pjd], s,
                                         sub_cycle);
      }
    }

    /* Otherwise, activate the sorts and drifts. */
    else if (ci_active || cj_active) {

      /* We are going to interact this pair, so store some values. */
      atomic_or(&ci->hydro.requires_sorts, 1 << sid);
      atomic_or(&cj->hydro.requires_sorts, 1 << sid);
      ci->hydro.dx_max_sort_old = ci->hydro.dx_max_sort;
      cj->hydro.dx_max_sort_old = cj->hydro.dx_max_sort;

      /* Do we need to sort the cells? */
      cell_activate_rt_sorts(ci, sid, s);
      cell_activate_rt_sorts(cj, sid, s);
    }
  }
}

/**
 * @brief Activate a chemistry flux prep task and the chemistry flux ghosts of
 * the supers of its cells.
 *
 * The ghost of an inactive cell is activated too: it finalises the
 * per-particle state of the prep loop, and the force loop reads it on both
 * sides of a pair.
 *
 * @param t The chemistry flux prep task.
 * @param s The #scheduler.
 */
static void cell_activate_chemistry_flux_prep(struct task *t,
                                              struct scheduler *s) {
  scheduler_activate(s, t);

  const struct cell *ci = t->ci;
  const struct cell *cj = t->cj;
  if (ci->hydro.super->hydro.chemistry_flux_ghost != NULL)
    scheduler_activate(s, ci->hydro.super->hydro.chemistry_flux_ghost);
  if (cj != NULL && cj->hydro.super->hydro.chemistry_flux_ghost != NULL)
    scheduler_activate(s, cj->hydro.super->hydro.chemistry_flux_ghost);
}

#ifdef WITH_MPI
/**
 * @brief Activate the receive of the xv data of a foreign cell, and of its
 * chemistry flux prep data.
 *
 * Both ranks activate the flux prep messages with the xv messages, so each
 * send has its receive.
 *
 * @param c The foreign #cell.
 * @param s The #scheduler.
 */
static void cell_activate_recv_xv(struct cell *c, struct scheduler *s) {
  scheduler_activate_recv(s, c->mpi.recv, task_subtype_xv);
#ifdef EXTRA_HYDRO_LOOP
  if (chemistry_need_flux_prep_loop(s->space->e->chemistry)) {
    scheduler_activate_recv(s, c->mpi.recv, task_subtype_chemistry_flux_prep);
    scheduler_activate_unpack(s, c->mpi.unpack,
                              task_subtype_chemistry_flux_prep);
  }
#endif
}

/**
 * @brief Activate the send of the xv data of a local cell, and of its
 * chemistry flux prep data.
 *
 * @param c The local #cell.
 * @param s The #scheduler.
 * @param nodeID The rank to send to.
 */
static void cell_activate_send_xv(struct cell *c, struct scheduler *s,
                                  const int nodeID) {
  scheduler_activate_send(s, c->mpi.send, task_subtype_xv, nodeID);
#ifdef EXTRA_HYDRO_LOOP
  if (chemistry_need_flux_prep_loop(s->space->e->chemistry)) {
    scheduler_activate_send(s, c->mpi.send, task_subtype_chemistry_flux_prep,
                            nodeID);
    scheduler_activate_pack(s, c->mpi.pack, task_subtype_chemistry_flux_prep,
                            nodeID);
  }
#endif
}
#endif

#if defined(MPI_SYMMETRIC_FORCE_INTERACTION) && defined(WITH_MPI)
/**
 * @brief Is this a pair task between an inactive local cell and an active
 * foreign cell?
 *
 * @param t The #task.
 * @param e The #engine.
 */
static int cell_pair_is_local_inactive_foreign_active(const struct task *t,
                                                      const struct engine *e) {
  if (t->type != task_type_pair) return 0;

  const struct cell *ci = t->ci;
  const struct cell *cj = t->cj;
  const int nodeID = e->nodeID;
  const int ci_active = cell_is_active_hydro(ci, e);
  const int cj_active = cell_is_active_hydro(cj, e);
  return (!ci_active && ci->nodeID == nodeID && cj_active &&
          cj->nodeID != nodeID) ||
         (!cj_active && cj->nodeID == nodeID && ci_active &&
          ci->nodeID != nodeID);
}
#endif

/**
 * @brief Un-skips all the hydro tasks associated with a given cell and checks
 * if the space needs to be rebuilt.
 *
 * @param c the #cell.
 * @param s the #scheduler.
 *
 * @return 1 If the space needs rebuilding. 0 otherwise.
 */
int cell_unskip_hydro_tasks(struct cell *c, struct scheduler *s) {
  struct engine *e = s->space->e;
  const int nodeID = e->nodeID;
  const int with_feedback = e->policy & engine_policy_feedback;
  const int with_timestep_limiter =
      (e->policy & engine_policy_timestep_limiter);

#ifdef WITH_MPI
  const int with_star_formation = e->policy & engine_policy_star_formation;
#endif
  int rebuild = 0;

  /* Un-skip the density tasks involved with this cell. */
  for (struct link *l = c->hydro.density; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active = cell_is_active_hydro(ci, e);
    const int cj_active = (cj != NULL) ? cell_is_active_hydro(cj, e) : 0;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active && ci_nodeID == nodeID) ||
        (cj_active && cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      /* Store current values of dx_max and h_max. */
      if (t->type == task_type_self) {
        cell_activate_subcell_hydro_tasks(ci, NULL, s, with_timestep_limiter);

        if (ci_nodeID == nodeID) cell_activate_drift_part(ci, s);
        if (ci_nodeID == nodeID && with_timestep_limiter)
          cell_activate_limiter(ci, s);
      }

      /* Store current values of dx_max and h_max. */
      else if (t->type == task_type_pair) {
        cell_activate_subcell_hydro_tasks(ci, cj, s, with_timestep_limiter);

        /* Activate the drift tasks. */
        if (ci_nodeID == nodeID) cell_activate_drift_part(ci, s);
        if (cj_nodeID == nodeID) cell_activate_drift_part(cj, s);

        /* Activate the limiter tasks. */
        if (ci_nodeID == nodeID && with_timestep_limiter)
          cell_activate_limiter(ci, s);
        if (cj_nodeID == nodeID && with_timestep_limiter)
          cell_activate_limiter(cj, s);
      }
    }

    /* Only interested in pair interactions as of here. */
    if (t->type == task_type_pair) {
      /* Check whether there was too much particle motion, i.e. the
         cell neighbour conditions were violated. */
      if (cell_need_rebuild_for_hydro_pair(ci, cj)) rebuild = 1;

#ifdef WITH_MPI
      /* Activate the send/recv tasks. */
      if (ci_nodeID != nodeID) {
        /* If the local cell is active, receive data from the foreign cell. */
        if (cj_active) {
          cell_activate_recv_xv(ci, s);
          if (ci_active) {
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rho);

#ifdef EXTRA_HYDRO_LOOP
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_gradient);
#endif
          }
        }
        /* If the local cell is inactive and the remote cell is active, we
         * still need to receive stuff to be able to do the force interaction
         * on this node as well. */
        else if (ci_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION
          /* NOTE: (yuyttenh, 09/2022) Since the particle communications send
           * over whole particles currently, just activating the gradient
           * send/recieve should be enough for now. The remote active
           * particles are only needed for the sorts and the flux exchange on
           * the node of the inactive cell, so sending over the xv and
           * gradient suffices. If at any point the commutications change, we
           * should probably also send over the rho separately. */
          cell_activate_recv_xv(ci, s);
#ifndef EXTRA_HYDRO_LOOP
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rho);
#else
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_gradient);
#endif
#endif
        }

        /* If the foreign cell is active, we want its particles for the limiter
         */
        if (ci_active && with_timestep_limiter) {
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_limiter);
          scheduler_activate_unpack(s, ci->mpi.unpack, task_subtype_limiter);
        }

        /* Is the foreign cell active and will need stuff from us? */
        if (ci_active) {

          cell_activate_send_xv(cj, s, ci_nodeID);

          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          cell_activate_drift_part(cj, s);
          if (with_timestep_limiter) cell_activate_limiter(cj, s);

          /* If the local cell is also active, more stuff will be needed. */
          if (cj_active) {
            scheduler_activate_send(s, cj->mpi.send, task_subtype_rho,
                                    ci_nodeID);

#ifdef EXTRA_HYDRO_LOOP
            scheduler_activate_send(s, cj->mpi.send, task_subtype_gradient,
                                    ci_nodeID);
#endif
          }
        }
        /* If the foreign cell is inactive, but the local cell is active,
         * we still need to send stuff to be able to do the force interaction
         * on both nodes */
        else if (cj_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION
          /* See NOTE on line 1542 */
          cell_activate_send_xv(cj, s, ci_nodeID);
          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          cell_activate_drift_part(cj, s);
#ifndef EXTRA_HYDRO_LOOP
          scheduler_activate_send(s, cj->mpi.send, task_subtype_rho, ci_nodeID);
#else
          scheduler_activate_send(s, cj->mpi.send, task_subtype_gradient,
                                  ci_nodeID);
#endif
#endif
        }

        /* If the local cell is active, send its particles for the limiting. */
        if (cj_active && with_timestep_limiter) {
          scheduler_activate_send(s, cj->mpi.send, task_subtype_limiter,
                                  ci_nodeID);
          scheduler_activate_pack(s, cj->mpi.pack, task_subtype_limiter,
                                  ci_nodeID);
        }

        /* Propagating new star counts? */
        if (with_star_formation && with_feedback) {
          if (ci_active && ci->hydro.count > 0) {
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_sf_counts);
          }
          if (cj_active && cj->hydro.count > 0) {
            scheduler_activate_send(s, cj->mpi.send, task_subtype_sf_counts,
                                    ci_nodeID);
          }
        }

      } else if (cj_nodeID != nodeID) {
        /* If the local cell is active, receive data from the foreign cell. */
        if (ci_active) {
          cell_activate_recv_xv(cj, s);
          if (cj_active) {
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rho);

#ifdef EXTRA_HYDRO_LOOP
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_gradient);
#endif
          }
        }
        /* If the local cell is inactive and the remote cell is active, we
         * still need to receive stuff to be able to do the force interaction
         * on this node as well. */
        else if (cj_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION
          /* See NOTE on line 1542. */
          cell_activate_recv_xv(cj, s);
#ifndef EXTRA_HYDRO_LOOP
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rho);
#else
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_gradient);
#endif
#endif
        }

        /* If the foreign cell is active, we want its particles for the limiter
         */
        if (cj_active && with_timestep_limiter) {
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_limiter);
          scheduler_activate_unpack(s, cj->mpi.unpack, task_subtype_limiter);
        }

        /* Is the foreign cell active and will need stuff from us? */
        if (cj_active) {

          cell_activate_send_xv(ci, s, cj_nodeID);

          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          cell_activate_drift_part(ci, s);
          if (with_timestep_limiter) cell_activate_limiter(ci, s);

          /* If the local cell is also active, more stuff will be needed. */
          if (ci_active) {

            scheduler_activate_send(s, ci->mpi.send, task_subtype_rho,
                                    cj_nodeID);

#ifdef EXTRA_HYDRO_LOOP
            scheduler_activate_send(s, ci->mpi.send, task_subtype_gradient,
                                    cj_nodeID);
#endif
          }
        }
        /* If the foreign cell is inactive, but the local cell is active,
         * we still need to send stuff to be able to do the force interaction
         * on both nodes */
        else if (ci_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION
          /* See NOTE on line 1542. */
          cell_activate_send_xv(ci, s, cj_nodeID);
          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          cell_activate_drift_part(ci, s);
#ifndef EXTRA_HYDRO_LOOP
          scheduler_activate_send(s, ci->mpi.send, task_subtype_rho, cj_nodeID);
#else
          scheduler_activate_send(s, ci->mpi.send, task_subtype_gradient,
                                  cj_nodeID);
#endif
#endif
        }

        /* If the local cell is active, send its particles for the limiting. */
        if (ci_active && with_timestep_limiter) {
          scheduler_activate_send(s, ci->mpi.send, task_subtype_limiter,
                                  cj_nodeID);
          scheduler_activate_pack(s, ci->mpi.pack, task_subtype_limiter,
                                  cj_nodeID);
        }

        /* Propagating new star counts? */
        if (with_star_formation && with_feedback) {
          if (cj_active && cj->hydro.count > 0) {
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_sf_counts);
          }
          if (ci_active && ci->hydro.count > 0) {
            scheduler_activate_send(s, ci->mpi.send, task_subtype_sf_counts,
                                    cj_nodeID);
          }
        }
      }
#endif
    }
  }

  /* Unskip all the other task types. */
  int c_active = cell_is_active_hydro(c, e);
  if (c->nodeID == nodeID && c_active) {
    for (struct link *l = c->hydro.gradient; l != NULL; l = l->next) {
      scheduler_activate(s, l->t);
    }
    for (struct link *l = c->hydro.force; l != NULL; l = l->next) {
      scheduler_activate(s, l->t);
    }
    for (struct link *l = c->hydro.chemistry_flux_prep; l != NULL; l = l->next)
      cell_activate_chemistry_flux_prep(l->t, s);

    for (struct link *l = c->hydro.limiter; l != NULL; l = l->next)
      scheduler_activate(s, l->t);

    if (c->hydro.extra_ghost != NULL)
      scheduler_activate(s, c->hydro.extra_ghost);
    if (c->hydro.ghost_in != NULL) cell_activate_hydro_ghosts(c, s, e);
    if (c->kick1 != NULL) scheduler_activate(s, c->kick1);
    if (c->kick2 != NULL) scheduler_activate(s, c->kick2);
    if (c->timestep != NULL) scheduler_activate(s, c->timestep);
    if (c->top->timestep_collect != NULL)
      scheduler_activate(s, c->top->timestep_collect);
    if (c->hydro.end_force != NULL) scheduler_activate(s, c->hydro.end_force);
    if (c->hydro.cooling_in != NULL) cell_activate_cooling(c, s, e);
#ifdef WITH_CSDS
    if (c->csds != NULL) scheduler_activate(s, c->csds);
#endif

    /* Activate the star formation task of the top-level cell and the drifts
     * of its stars.
     * Note: since this involves a tree walk, we only do it once. */
    if (c->top->hydro.star_formation != NULL &&
        !task_is_activated(c->top->hydro.star_formation)) {
      cell_activate_star_formation_tasks(c->top, s, with_feedback);
      cell_activate_super_spart_drifts(c->top, s);
    }
  }
  /* Additionally unskip force interactions between inactive local cell and
   * active remote cell. (The cell unskip will only be called for active cells,
   * so, we have to do this now, from the active remote cell). */
  else if (c->nodeID != nodeID && c_active) {
#if defined(MPI_SYMMETRIC_FORCE_INTERACTION) && defined(WITH_MPI)
    for (struct link *l = c->hydro.force; l != NULL; l = l->next) {
      struct task *t = l->t;
      if (!cell_pair_is_local_inactive_foreign_active(t, e)) continue;

      scheduler_activate(s, t);

      /* Store current values of dx_max and h_max. */
      cell_activate_subcell_hydro_tasks(t->ci, t->cj, s, with_timestep_limiter);
    }

    /* The flux ghost of the inactive local cell must also run, so that the
       force pair waits for the outflow of this prep pair, and so that its
       flux prep message carries the data of this step. */
    for (struct link *l = c->hydro.chemistry_flux_prep; l != NULL;
         l = l->next) {
      if (cell_pair_is_local_inactive_foreign_active(l->t, e))
        cell_activate_chemistry_flux_prep(l->t, s);
    }
#endif
  }

  return rebuild;
}

/**
 * @brief Un-skips all the gravity tasks associated with a given cell and checks
 * if the space needs to be rebuilt.
 *
 * @param c the #cell.
 * @param s the #scheduler.
 *
 * @return 1 If the space needs rebuilding. 0 otherwise.
 */
int cell_unskip_gravity_tasks(struct cell *c, struct scheduler *s) {
  struct engine *e = s->space->e;
  const int nodeID = e->nodeID;
  int rebuild = 0;

  /* Un-skip the gravity tasks involved with this cell. */
  for (struct link *l = c->grav.grav; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active = cell_is_active_gravity(ci, e);
    const int cj_active = (cj != NULL) ? cell_is_active_gravity(cj, e) : 0;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active && ci_nodeID == nodeID) ||
        (cj_active && cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      /* Set the drifting flags */
      if (t->type == task_type_self &&
          t->subtype == task_subtype_external_grav) {
        cell_activate_subcell_external_grav_tasks(ci, s);
      } else if (t->type == task_type_self && t->subtype == task_subtype_grav) {
        cell_activate_subcell_grav_tasks(ci, NULL, s);
      } else if (t->type == task_type_pair) {
        cell_activate_subcell_grav_tasks(ci, cj, s);
      } else if (t->type == task_type_grav_mm) {
#ifdef SWIFT_DEBUG_CHECKS
        error("Incorrectly linked M-M task!");
#endif
      }
    }

    if (t->type == task_type_pair) {
#ifdef WITH_MPI
      /* Activate the send/recv tasks. */
      if (ci_nodeID != nodeID) {
        /* If the local cell is active, receive data from the foreign cell.
         * grav_counts must be co-activated with the data, gated on whether
         * the task exists at all (not a re-derived local count), so the
         * count and data channels always share the same pre-SF snapshot. */
        if (cj_active) {
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_gpart);
          if (cell_get_recv(ci, task_subtype_grav_counts) != NULL)
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_grav_counts);
        }

        /* Is the foreign cell active and will need stuff from us? */
        if (ci_active) {

          scheduler_activate_pack(s, cj->mpi.pack, task_subtype_gpart,
                                  ci_nodeID);

          struct link *l_send = scheduler_activate_send(
              s, cj->mpi.send, task_subtype_gpart, ci_nodeID);

          /* Drift the cell which will be sent at the level at which it is
             sent, i.e. drift the cell specified in the send task (l->t)
             itself. cj can be a deeper cell than the send task's own ci
             when the two share the same MPI send/pack task (created once,
             linked onto every descendant that also targets this node). */
          cell_activate_drift_gpart(l_send->t->ci, s);

          if (cell_get_send_task(cj, task_subtype_grav_counts, ci_nodeID) !=
              NULL)
            scheduler_activate_send(s, cj->mpi.send, task_subtype_grav_counts,
                                    ci_nodeID);
        }

      } else if (cj_nodeID != nodeID) {
        /* If the local cell is active, receive data from the foreign cell. */
        if (ci_active) {
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_gpart);
          if (cell_get_recv(cj, task_subtype_grav_counts) != NULL)
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_grav_counts);
        }

        /* Is the foreign cell active and will need stuff from us? */
        if (cj_active) {

          scheduler_activate_pack(s, ci->mpi.pack, task_subtype_gpart,
                                  cj_nodeID);

          struct link *l_send = scheduler_activate_send(
              s, ci->mpi.send, task_subtype_gpart, cj_nodeID);

          /* Drift the cell which will be sent at the level at which it is
             sent, i.e. drift the cell specified in the send task (l->t)
             itself. ci can be a deeper cell than the send task's own ci
             when the two share the same MPI send/pack task (created once,
             linked onto every descendant that also targets this node). */
          cell_activate_drift_gpart(l_send->t->ci, s);

          if (cell_get_send_task(ci, task_subtype_grav_counts, cj_nodeID) !=
              NULL)
            scheduler_activate_send(s, ci->mpi.send, task_subtype_grav_counts,
                                    cj_nodeID);
        }
      } /* cj_nodeID != nodeID */
#endif
    }
  }

  for (struct link *l = c->grav.mm; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active = cell_is_active_gravity_mm(ci, e);
    const int cj_active = cell_is_active_gravity_mm(cj, e);
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

#ifdef SWIFT_DEBUG_CHECKS
    if (t->type != task_type_grav_mm) error("Incorrectly linked gravity task!");
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active && ci_nodeID == nodeID) ||
        (cj_active && cj_nodeID == nodeID)) {
      scheduler_activate(s, t);
    }
  }

  /* Unskip all the other task types. */
  if (c->nodeID == nodeID && cell_is_active_gravity(c, e)) {
    if (c->grav.init != NULL) scheduler_activate(s, c->grav.init);
    if (c->grav.init_out != NULL) scheduler_activate(s, c->grav.init_out);
    if (c->kick1 != NULL) scheduler_activate(s, c->kick1);
    if (c->kick2 != NULL) scheduler_activate(s, c->kick2);
    if (c->timestep != NULL) scheduler_activate(s, c->timestep);
    if (c->top->timestep_collect != NULL)
      scheduler_activate(s, c->top->timestep_collect);
    if (c->grav.down != NULL) scheduler_activate(s, c->grav.down);
    if (c->grav.down_in != NULL) scheduler_activate(s, c->grav.down_in);
    if (c->grav.long_range != NULL) scheduler_activate(s, c->grav.long_range);
    if (c->grav.end_force != NULL) scheduler_activate(s, c->grav.end_force);
    if (c->grav.neutrino_weight != NULL)
      scheduler_activate(s, c->grav.neutrino_weight);
#ifdef WITH_CSDS
    if (c->csds != NULL) scheduler_activate(s, c->csds);
#endif
  }

  return rebuild;
}

/**
 * @brief Un-skips all the stars tasks associated with a given cell and checks
 * if the space needs to be rebuilt.
 *
 * @param c the #cell.
 * @param s the #scheduler.
 * @param with_star_formation Are we running with star formation switched on?
 * @param with_star_formation_sink Are we running with star formation based on
 * sink switched on?
 *
 * @return 1 If the space needs rebuilding. 0 otherwise.
 */
/**
 * @brief Activate drift/sync + stars_in + hydro sorts over every hydro.super
 * beneath a (possibly coarse) radiation cell.
 *
 * The subgrid HII ionization search reads and writes gas across the whole
 * subtree of a radiation_level cell and each of its neighbours. When
 * radiation_level sits ABOVE its hydro.super(s) (c->hydro.super == NULL),
 * several hydro.super cells lie beneath @p c, each with its own drift /
 * stars_in tasks; every one must be activated (this is the unskip mirror of
 * engine_radiation_wire_super_deps, which wires the matching dependencies).
 * Activating drift on the coarse cell itself would drift nothing (it has no
 * hydro.drift task) and dereferencing its NULL hydro.super would crash.
 *
 * Also requests a hydro sort at each covered super. This replaces the old
 * cell_activate_subcell_stars_tasks() walk (which recursed via the
 * equal-size cell_split_pairs tables and is therefore wrong for asymmetric
 * radiation pairs -- see the removed calls in cell_unskip_radiation_tasks()):
 * the gather's sorted dopair (runner_radiation_feedback.c) accepts a sort
 * along ANY of the 13 sids as a conservative pre-filter, so requesting one
 * canonical direction here is enough to make the sorted path available at
 * every leaf beneath the super; the naive dopair remains correct if no sort
 * is available at all (e.g. the request hasn't propagated down yet).
 *
 * Also activates the super's stars.feedback_ghost. radiation_in's barrier
 * waits on it (engine_radiation_wire_super_deps) so
 * SN feedback writes happen-before the HII gather reads. On a star-inactive
 * super, engine_do_unskip_stars() never visits the cell, so without this
 * call feedback_ghost stays skipped and that wait silently has no effect.
 * Activating it here is safe: on such a super feedback_ghost is Implicit
 * with no active upstream, so it clears immediately and cascades to
 * stars_out (already activated below).
 */
static void cell_radiation_activate_supers_in(struct cell *c,
                                              struct scheduler *s,
                                              const int with_timestep_sync) {
  if (c->hydro.super != NULL) {
    struct cell *super = c->hydro.super;
    cell_activate_drift_part(super, s);
    cell_activate_drift_spart(super, s);
    if (with_timestep_sync) cell_activate_sync_part(super, s);
#ifdef SWIFT_DEBUG_CHECKS
    if (super->stars.stars_in == NULL)
      error("Radiation search touches a hydro.super with no stars_in task.");
    if (super->stars.feedback_ghost == NULL)
      error(
          "Radiation search touches a hydro.super with no feedback_ghost "
          "task.");
#endif
    scheduler_activate(s, super->stars.stars_in);
    scheduler_activate(s, super->stars.feedback_ghost);

    /* Request a sort along one canonical direction; see the docstring. */
    const int sid = 0;
    atomic_or(&super->hydro.requires_sorts, 1 << sid);
    super->hydro.dx_max_sort_old = super->hydro.dx_max_sort;
    cell_activate_hydro_sorts(super, sid, s);
    return;
  }
  /* c is a strict ancestor of several supers: recurse to each. */
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      cell_radiation_activate_supers_in(c->progeny[k], s, with_timestep_sync);
}

/**
 * @brief Activate stars_out over every hydro.super beneath a (possibly coarse)
 * radiation cell. Counterpart of cell_radiation_activate_supers_in for the
 * radiation_out barrier.
 */
static void cell_radiation_activate_supers_out(struct cell *c,
                                               struct scheduler *s) {
  if (c->hydro.super != NULL) {
#ifdef SWIFT_DEBUG_CHECKS
    if (c->hydro.super->stars.stars_out == NULL)
      error("Radiation search touches a hydro.super with no stars_out task.");
#endif
    scheduler_activate(s, c->hydro.super->stars.stars_out);
    return;
  }
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      cell_radiation_activate_supers_out(c->progeny[k], s);
}

#ifdef WITH_MPI
/**
 * @brief Activate hydro.sorts over every hydro.super beneath a (possibly
 * coarse) FOREIGN radiation cell.
 *
 * Mirrors cell_radiation_activate_supers_in for the recv-side gas channel:
 * once xv/rho for the foreign subtree has been received, the local copy
 * must be re-sorted before the gather can search it, and the recv_xv ->
 * hydro.sorts -> recv_rho ordering wired at task creation
 * (engine_addtasks_recv_hydro) needs hydro.sorts activated or the chain
 * stalls. NULL-safe like cell_radiation_activate_supers_in: a foreign
 * radiation_level cell can sit above every hydro.super in its subtree, in
 * which case this recurses into progeny instead of dereferencing NULL; a
 * subtree with no hydro.super anywhere (no density task ever reaches it,
 * local or foreign) is a silent no-op, matching
 * engine_radiation_wire_super_sorts_only's own NULL handling at task
 * creation.
 */
static void cell_radiation_activate_foreign_sorts(struct cell *c,
                                                  struct scheduler *s) {
  if (c->hydro.super != NULL) {
    const int sid = 0;
    cell_activate_hydro_sorts(c->hydro.super, sid, s);
    return;
  }
  for (int k = 0; k < 8; k++)
    if (c->progeny[k] != NULL)
      cell_radiation_activate_foreign_sorts(c->progeny[k], s);
}
#endif

/**
 * @brief Activate the HII ionization feedback task owned by @p c's
 * radiation_level region, if it exists.
 *
 * Must track the region's radiation_in activation, not its own
 * cell_need_activating_stars(): a starless neighbour region searched into by
 * another region's active star otherwise never joins the active-task list,
 * so its wait, bumped as an unlock target by scheduler_rewait_mapper() but
 * never drained (scheduler_done() skips wait-decrements on skipped tasks),
 * leaves it and every stars_radiation_out depending on it stuck forever.
 *
 * @param s The #scheduler.
 * @param c The #cell whose radiation_level's HII task to activate.
 */
static void cell_radiation_activate_hii(struct scheduler *s, struct cell *c) {
  struct task *t_hii = c->stars.radiation_level->stars.hii_ionization_feedback;
  if (t_hii != NULL) scheduler_activate(s, t_hii);
}

/**
 * @brief Record which cell's radiation criterion demanded a rebuild.
 *
 * Read only by engine_rebuild() when a demand survives the rebuild it asked
 * for, which is fatal; the unsynchronised write is safe there because any
 * one of the demanding cells identifies the problem equally well.
 *
 * @param e The #engine.
 * @param c The #cell whose criterion fired.
 */
static void cell_record_radiation_rebuild_demand(struct engine *e,
                                                 const struct cell *c) {
  e->rebuild_demand_criterion = "cell_need_rebuild_for_radiation_pair";
  e->rebuild_demand_loc[0] = c->loc[0];
  e->rebuild_demand_loc[1] = c->loc[1];
  e->rebuild_demand_loc[2] = c->loc[2];
  e->rebuild_demand_width = c->width[0];
  e->rebuild_demand_depth = c->depth;
}

/**
 * @brief Un-skip the subgrid radiation (HII ionization) tasks for a cell.
 *
 * @param c The #cell.
 * @param s The #scheduler.
 * @param with_star_formation Are we running with star formation?
 * @param with_star_formation_sink Are we running with sink star formation?
 * @return 1 if a tree rebuild is required, 0 otherwise.
 */
int cell_unskip_radiation_tasks(struct cell *c, struct scheduler *s,
                                const int with_star_formation,
                                const int with_star_formation_sink) {

  struct engine *e = s->space->e;
  const int with_timestep_sync = (e->policy & engine_policy_timestep_sync);
  const int nodeID = e->nodeID;
  int rebuild = 0;

  /* The radiation tasks and all they activate only serve the HII passes. */
  const int hii_pass_step = engine_is_hii_pass_step(e);

  /* Un-skip the radiation_in tasks involved with this cell. */
  for (struct link *l = c->stars.radiation_in; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active =
        hii_pass_step && cell_need_activating_stars(ci, e, with_star_formation,
                                                    with_star_formation_sink);

    const int cj_active = hii_pass_step && (cj != NULL) &&
                          cell_need_activating_stars(cj, e, with_star_formation,
                                                     with_star_formation_sink);

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      /* Match engine_make_extra_radiationloop_tasks_mapper(): every local
       * side got its own hii_ionization_feedback unlock edge from t, so
       * every local side's HII task must join this step's active set too. */
      if (ci_nodeID == nodeID) cell_radiation_activate_hii(s, ci);
      if (cj != NULL && cj_nodeID == nodeID) cell_radiation_activate_hii(s, cj);

      if (t->type == task_type_self) {
        /* Drift/sync + stars_in + sorts over every hydro.super beneath ci.
         * No subcell walk here: cell_activate_subcell_stars_tasks() recurses
         * via the equal-size cell_split_pairs tables and calls
         * cell_activate_drift_part() on the coarse cell, which walks UP to
         * hydro.super -- below a coarse radiation cell that search finds
         * nothing, silently skipping the drift. cell_radiation_activate_
         * supers_in() is depth-agnostic and covers the same ground. */
        cell_radiation_activate_supers_in(ci, s, with_timestep_sync);
      }

      else if (t->type == task_type_pair) {
        /* Drift/sync + stars_in + sorts over every hydro.super beneath ci
         * and cj. This covers the full search footprint (all progeny of
         * both cells) and is robust to radiation_level sitting above
         * hydro.super or ci/cj resting at different depths (asymmetric
         * pairs) -- see the self-branch comment above for why the subcell
         * walk it replaces cannot handle either case. */
        if (ci_nodeID == nodeID)
          cell_radiation_activate_supers_in(ci, s, with_timestep_sync);
        if (cj_nodeID == nodeID)
          cell_radiation_activate_supers_in(cj, s, with_timestep_sync);
      }
    }

    /* h_hii-aware rebuild check, exempted per direction: cell_need_rebuild_
       for_radiation_pair(ci, cj) reads only ci's own reach, so it is skipped
       only when ci itself is pinned at its own top level and the top-level
       grid is at the periodic floor of 3 cells/axis -- there ci is wired to
       every top-level neighbour's full subtree regardless of cj's depth, so
       ci's coverage is already complete and permanently unsplittable, and
       re-testing it would demand a rebuild no future rebuild can satisfy.
       Requiring BOTH sides at top (the pre-asymmetric-pairs invariant) is
       too strict under G3: a top-pinned ci can legitimately pair against a
       cj that split deeper for its own, unrelated reasons. A split ci
       (ci->top != ci) has no such fallback and must keep being watched. */
    if (t->type == task_type_pair) {
      const int top_stencil_ok = space_radiation_top_stencil_covers_box(e->s);
      if (!(top_stencil_ok && ci->top == ci) &&
          cell_need_rebuild_for_radiation_pair(ci, cj)) {
        rebuild = 1;
        cell_record_radiation_rebuild_demand(e, ci);
      }
      if (!(top_stencil_ok && cj->top == cj) &&
          cell_need_rebuild_for_radiation_pair(cj, ci)) {
        rebuild = 1;
        cell_record_radiation_rebuild_demand(e, cj);
      }

#ifdef WITH_MPI
      /* Activate the foreign side's gas channel and the HII tag and state
       * report-back channels for a boundary radiation pair. Exactly one of
       * ci/cj is foreign here (a both-foreign pair is never created, see
       * engine_make_radiationloop_tasks_mapper). Tag exchange is gated on
       * the local (computing) side's own activity: nothing to report if
       * the local pass does not run this step. State exchange is
       * unconditional for any active pair (bpart_rho precedent): whichever
       * side turns out to compute, the owner's freshest gas state must
       * already be in flight. */
      if (ci_nodeID != nodeID) {
        /* ci is foreign (owner elsewhere), cj is local. */
        if (cj_active) {
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_xv);
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rho);
          cell_radiation_activate_foreign_sorts(ci, s);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_part_hii_tag,
                                  ci_nodeID);
        }
        if (ci_active) {
          /* The owner of ci runs its own gather over our gas this step, so
           * feed it: counterpart of the recv two clauses above, which the
           * peer activates under the same ci_active. The gas we send is
           * drifted by cell_radiation_activate_supers_in(cj), called above
           * under the weaker (ci_active || cj_active) gate; a plain
           * cell_activate_drift_part(cj) cannot serve here because a
           * radiation_level cell may sit above every hydro.super it
           * covers. */
          scheduler_activate_send(s, cj->mpi.send, task_subtype_xv, ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_rho, ci_nodeID);
        }
        if (ci_active || cj_active) {
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_part_hii_state);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_part_hii_state,
                                  ci_nodeID);
        }
        if (ci_active) {
          scheduler_activate_recv_by_node(s, cj->mpi.recv,
                                          task_subtype_part_hii_tag, ci_nodeID);
        }

      } else if (cj_nodeID != nodeID) {
        /* cj is foreign (owner elsewhere), ci is local. */
        if (ci_active) {
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_xv);
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rho);
          cell_radiation_activate_foreign_sorts(cj, s);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_part_hii_tag,
                                  cj_nodeID);
        }
        if (cj_active) {
          /* Mirror of the ci_active clause in the branch above. */
          scheduler_activate_send(s, ci->mpi.send, task_subtype_xv, cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_rho, cj_nodeID);
        }
        if (ci_active || cj_active) {
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_part_hii_state);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_part_hii_state,
                                  cj_nodeID);
        }
        if (cj_active) {
          scheduler_activate_recv_by_node(s, ci->mpi.recv,
                                          task_subtype_part_hii_tag, cj_nodeID);
        }
      }
#endif
    }
    /* Nothing more to do here, all drifts and sorts activated above */
  }

  /* Un-skip the radiation_out tasks involved with this cell. */
  for (struct link *l = c->stars.radiation_out; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active =
        hii_pass_step && cell_need_activating_stars(ci, e, with_star_formation,
                                                    with_star_formation_sink);

    const int cj_active = hii_pass_step && (cj != NULL) &&
                          cell_need_activating_stars(cj, e, with_star_formation,
                                                     with_star_formation_sink);

    if (t->type == task_type_self && ci_active) {
      scheduler_activate(s, t);

      /* stars_out over every hydro.super beneath ci. */
      if (ci_nodeID == nodeID) cell_radiation_activate_supers_out(ci, s);
    }

    else if (t->type == task_type_pair) {

      if (ci_active || cj_active) {
        /* stars_out over every hydro.super beneath ci and cj. */
        if (ci_nodeID == nodeID) cell_radiation_activate_supers_out(ci, s);
        if (cj_nodeID == nodeID) cell_radiation_activate_supers_out(cj, s);
      }

      /* The rank that owns the star computes, so the HII task of a local side
         runs whenever either side is active (the radiation_in rule) and
         also unlocks stars_out through this task. */
      if ((ci_active || cj_active) &&
          (ci_nodeID == nodeID || cj_nodeID == nodeID)) {
        scheduler_activate(s, t);
      }
    }
    /* Nothing more to do here, all drifts and sorts activated above */
  }

  return rebuild;
}

int cell_unskip_stars_tasks(struct cell *c, struct scheduler *s,
                            const int with_star_formation,
                            const int with_star_formation_sink) {

  struct engine *e = s->space->e;
  const int with_timestep_sync = (e->policy & engine_policy_timestep_sync);
  const int nodeID = e->nodeID;
  int rebuild = 0;

  if (c->stars.drift != NULL) {
    if (cell_need_activating_stars(c, e, with_star_formation,
                                   with_star_formation_sink)) {

      cell_activate_drift_spart(c, s);
    }
  }

  /* Un-skip the density tasks involved with this cell. */
  for (struct link *l = c->stars.density; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);

    const int cj_active =
        (cj != NULL) && cell_need_activating_stars(cj, e, with_star_formation,
                                                   with_star_formation_sink);

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      if (t->type == task_type_self) {
        cell_activate_subcell_stars_tasks(ci, NULL, s, with_star_formation,
                                          with_star_formation_sink,
                                          with_timestep_sync);

        cell_activate_drift_spart(ci, s);
        cell_activate_drift_part(ci, s);
        if (with_timestep_sync) cell_activate_sync_part(ci, s);
      }

      else if (t->type == task_type_pair) {
        cell_activate_subcell_stars_tasks(ci, cj, s, with_star_formation,
                                          with_star_formation_sink,
                                          with_timestep_sync);

        /* Activate the drift tasks. */
        if (ci_nodeID == nodeID) cell_activate_drift_spart(ci, s);
        if (cj_nodeID == nodeID) cell_activate_drift_part(cj, s);
        if (cj_nodeID == nodeID && with_timestep_sync)
          cell_activate_sync_part(cj, s);

        /* Activate the drift tasks. */
        if (cj_nodeID == nodeID) cell_activate_drift_spart(cj, s);
        if (ci_nodeID == nodeID) cell_activate_drift_part(ci, s);
        if (ci_nodeID == nodeID && with_timestep_sync)
          cell_activate_sync_part(ci, s);

        /* Activate stars_in for each cell that is part of
         * a pair task as to not miss any dependencies */
        if (ci_nodeID == nodeID)
          scheduler_activate(s, ci->hydro.super->stars.stars_in);
        if (cj_nodeID == nodeID)
          scheduler_activate(s, cj->hydro.super->stars.stars_in);
      }
    }

    /* Only interested in pair interactions as of here. */
    if (t->type == task_type_pair) {
      /* Check whether there was too much particle motion, i.e. the
         cell neighbour conditions were violated. */
      if (cell_need_rebuild_for_stars_pair_feedback(e, ci, cj)) rebuild = 1;
      if (cell_need_rebuild_for_stars_pair_feedback(e, cj, ci)) rebuild = 1;

#ifdef WITH_MPI
      /* Activate the send/recv tasks. */
      if (ci_nodeID != nodeID) {
        if (cj_active) {
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_xv);
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rho);
#ifdef EXTRA_STAR_LOOPS_1
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_part_prep1);
#endif
          /* If the local cell is active, more stuff will be needed. */
          struct link *l_send_spart = scheduler_activate_send(
              s, cj->mpi.send, task_subtype_spart_density, ci_nodeID);
#ifdef EXTRA_STAR_LOOPS_2
          scheduler_activate_send(s, cj->mpi.send, task_subtype_spart_prep2,
                                  ci_nodeID);
#endif
#ifdef EXTRA_STAR_LOOPS_3
          scheduler_activate_send(s, cj->mpi.send, task_subtype_spart_prep3,
                                  ci_nodeID);
#endif
#ifdef EXTRA_STAR_LOOPS_4
          scheduler_activate_send(s, cj->mpi.send, task_subtype_spart_prep4,
                                  ci_nodeID);
#endif
          /* Drift the cell actually named by the send task, not cj: they
             can differ when the send task is shared across depths. */
          cell_activate_drift_spart(l_send_spart->t->ci, s);
        }

        if (ci_active) {
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_spart_density);
#ifdef EXTRA_STAR_LOOPS_2
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_spart_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_spart_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_spart_prep4);
#endif
          /* Is the foreign cell active and will need stuff from us? */
          scheduler_activate_send(s, cj->mpi.send, task_subtype_xv, ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_rho, ci_nodeID);
#ifdef EXTRA_STAR_LOOPS_1
          scheduler_activate_send(s, cj->mpi.send, task_subtype_part_prep1,
                                  ci_nodeID);
#endif
          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          cell_activate_drift_part(cj, s);
        }

      } else if (cj_nodeID != nodeID) {
        /* If the local cell is active, receive data from the foreign cell. */
        if (ci_active) {
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_xv);
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rho);
#ifdef EXTRA_STAR_LOOPS_1
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_part_prep1);
#endif
          /* If the local cell is active, more stuff will be needed. */
          struct link *l_send_spart = scheduler_activate_send(
              s, ci->mpi.send, task_subtype_spart_density, cj_nodeID);
#ifdef EXTRA_STAR_LOOPS_2
          scheduler_activate_send(s, ci->mpi.send, task_subtype_spart_prep2,
                                  cj_nodeID);
#endif
#ifdef EXTRA_STAR_LOOPS_3
          scheduler_activate_send(s, ci->mpi.send, task_subtype_spart_prep3,
                                  cj_nodeID);
#endif
#ifdef EXTRA_STAR_LOOPS_4
          scheduler_activate_send(s, ci->mpi.send, task_subtype_spart_prep4,
                                  cj_nodeID);
#endif
          /* Drift the cell actually named by the send task, not ci: they
             can differ when the send task is shared across depths. */
          cell_activate_drift_spart(l_send_spart->t->ci, s);
        }

        if (cj_active) {
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_spart_density);
#ifdef EXTRA_STAR_LOOPS_2
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_spart_prep2);
#endif
#ifdef EXTRA_STAR_LOOPS_3
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_spart_prep3);
#endif
#ifdef EXTRA_STAR_LOOPS_4
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_spart_prep4);
#endif

          /* Is the foreign cell active and will need stuff from us? */
          scheduler_activate_send(s, ci->mpi.send, task_subtype_xv, cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_rho, cj_nodeID);
#ifdef EXTRA_STAR_LOOPS_1
          scheduler_activate_send(s, ci->mpi.send, task_subtype_part_prep1,
                                  cj_nodeID);
#endif

          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          cell_activate_drift_part(ci, s);
        }
      }
#endif
    }
  }

  for (struct link *l = c->stars.prepare1; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);

    const int cj_active =
        (cj != NULL) && cell_need_activating_stars(cj, e, with_star_formation,
                                                   with_star_formation_sink);

    if (t->type == task_type_self && ci_active) {
      scheduler_activate(s, t);
    }

    else if (t->type == task_type_pair) {
      /* We only want to activate the task if the cell is active and is
         going to update some gas on the *local* node */
      if ((ci_nodeID == nodeID && cj_nodeID == nodeID) &&
          (ci_active || cj_active)) {
        scheduler_activate(s, t);

        /* If there are active sparts in cj, activate hydro ghost in ci */
        if (cj_active) {
          scheduler_activate(s, ci->hydro.super->hydro.prep1_ghost);
        }
        /* If there are active sparts in ci, activate hydro ghost in cj */
        else {
          scheduler_activate(s, cj->hydro.super->hydro.prep1_ghost);
        }
      }
      /* Cells ci and cj are from different MPI domains */
      else if ((ci_nodeID == nodeID && cj_nodeID != nodeID) && (cj_active)) {
        /* In task prepare1, we update gas so sparts must be on foreign node */
        scheduler_activate(s, t);
        /* If there are active sparts in cj, activate hydro ghost in ci */
        scheduler_activate(s, ci->hydro.super->hydro.prep1_ghost);
      } else if ((ci_nodeID != nodeID && cj_nodeID == nodeID) && (ci_active)) {
        /* In task prepare1, we update gas so sparts must be on foreign node */
        scheduler_activate(s, t);
        /* If there are active sparts in ci, activate hydro ghost in cj */
        scheduler_activate(s, cj->hydro.super->hydro.prep1_ghost);
      }
    }
  }

  for (struct link *l = c->stars.prepare2; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);

    const int cj_active =
        (cj != NULL) && cell_need_activating_stars(cj, e, with_star_formation,
                                                   with_star_formation_sink);

    if (t->type == task_type_self && ci_active) {
      scheduler_activate(s, t);
    }

    else if (t->type == task_type_pair) {
      /* We only want to activate the task if the cell is active and is
         going to update some gas on the *local* node */
      if ((ci_nodeID == nodeID && cj_nodeID == nodeID) &&
          (ci_active || cj_active)) {
        scheduler_activate(s, t);
      }
      /* Cells ci and cj are from different MPI domains */
      else if ((ci_nodeID == nodeID && cj_nodeID != nodeID) && (ci_active)) {
        /* In task prep2, we update stars so sparts must be on the local node */
        scheduler_activate(s, t);
      } else if ((ci_nodeID != nodeID && cj_nodeID == nodeID) && (cj_active)) {
        /* In task prep2, we update stars so sparts must be on the local node */
        scheduler_activate(s, t);
      }
    }
  }

  for (struct link *l = c->stars.prepare3; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);

    const int cj_active =
        (cj != NULL) && cell_need_activating_stars(cj, e, with_star_formation,
                                                   with_star_formation_sink);

    if (t->type == task_type_self && ci_active) {
      scheduler_activate(s, t);
    }

    else if (t->type == task_type_pair) {
      /* We only want to activate the task if the cell is active and is
         going to update some gas on the *local* node */
      if ((ci_nodeID == nodeID && cj_nodeID == nodeID) &&
          (ci_active || cj_active)) {
        scheduler_activate(s, t);
      }
      /* Cells ci and cj are from different MPI domains */
      else if ((ci_nodeID == nodeID && cj_nodeID != nodeID) && (ci_active)) {
        /* In task prep3, we update stars so sparts must be on the local node */
        scheduler_activate(s, t);
      } else if ((ci_nodeID != nodeID && cj_nodeID == nodeID) && (cj_active)) {
        /* In task prep3, we update stars so sparts must be on the local node */
        scheduler_activate(s, t);
      }
    }
  }

  for (struct link *l = c->stars.prepare4; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);

    const int cj_active =
        (cj != NULL) && cell_need_activating_stars(cj, e, with_star_formation,
                                                   with_star_formation_sink);

    if (t->type == task_type_self && ci_active) {
      scheduler_activate(s, t);
    }

    else if (t->type == task_type_pair) {
      /* We only want to activate the task if the cell is active and is
         going to update some gas on the *local* node */
      if ((ci_nodeID == nodeID && cj_nodeID == nodeID) &&
          (ci_active || cj_active)) {
        scheduler_activate(s, t);
      }
      /* Cells ci and cj are from different MPI domains */
      else if ((ci_nodeID == nodeID && cj_nodeID != nodeID) && (ci_active)) {
        /* In task prep4, we update stars so sparts must be on the local node */
        scheduler_activate(s, t);
      } else if ((ci_nodeID != nodeID && cj_nodeID == nodeID) && (cj_active)) {
        /* In task prep4, we update stars so sparts must be on the local node */
        scheduler_activate(s, t);
      }
    }
  }

  /* Un-skip the feedback tasks involved with this cell. */
  for (struct link *l = c->stars.feedback; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active = cell_need_activating_stars(ci, e, with_star_formation,
                                                     with_star_formation_sink);

    const int cj_active =
        (cj != NULL) && cell_need_activating_stars(cj, e, with_star_formation,
                                                   with_star_formation_sink);

    if (t->type == task_type_self && ci_active) {
      scheduler_activate(s, t);
    }

    else if (t->type == task_type_pair) {

      if (ci_active || cj_active) {
        /* Gate the ghost chain on pair activity, not per-side activity, or
         * the passive side's ghost never activates (engine_do_unskip_stars
         * only recurses into active cells) and the stars_ghost_out ->
         * pair_stars_feedback edge is silently severed for that side. */
        if (ci_nodeID == nodeID && ci->hydro.super->stars.ghost_in != NULL)
          cell_activate_stars_ghosts(ci->hydro.super, s, e, with_star_formation,
                                     with_star_formation_sink);
        if (cj_nodeID == nodeID && cj->hydro.super->stars.ghost_in != NULL)
          cell_activate_stars_ghosts(cj->hydro.super, s, e, with_star_formation,
                                     with_star_formation_sink);
      }

      /* We only want to activate the task if the cell is active and is
         going to update some gas on the *local* node */
      if ((ci_nodeID == nodeID && cj_nodeID == nodeID) &&
          (ci_active || cj_active)) {
        scheduler_activate(s, t);

      } else if ((ci_nodeID == nodeID && cj_nodeID != nodeID) && (cj_active)) {
        scheduler_activate(s, t);

      } else if ((ci_nodeID != nodeID && cj_nodeID == nodeID) && (ci_active)) {
        scheduler_activate(s, t);
      }
    }

    /* Nothing more to do here, all drifts and sorts activated above */
  }

  /* Un-skip the subgrid radiation (HII ionization) tasks. Factored into its
   * own routine: unlike the stars density loop above, radiation_level can sit
   * ABOVE hydro.super, so the drift/sort/sync/stars_in activation must walk
   * down to every covered hydro.super rather than dereference a single (and
   * possibly NULL) c->hydro.super. */
  if (cell_unskip_radiation_tasks(c, s, with_star_formation,
                                  with_star_formation_sink))
    rebuild = 1;

  /* Unskip all the other task types. */
  if (c->nodeID == nodeID) {
    if (cell_need_activating_stars(c, e, with_star_formation,
                                   with_star_formation_sink)) {

      if (c->stars.ghost_in != NULL)
        cell_activate_stars_ghosts(c, s, e, with_star_formation,
                                   with_star_formation_sink);
      if (c->stars.prep1_ghost != NULL)
        scheduler_activate(s, c->stars.prep1_ghost);
      if (c->hydro.prep1_ghost != NULL)
        scheduler_activate(s, c->hydro.prep1_ghost);
      if (c->stars.prep2_ghost != NULL)
        scheduler_activate(s, c->stars.prep2_ghost);
      if (c->stars.prep3_ghost != NULL)
        scheduler_activate(s, c->stars.prep3_ghost);
      if (c->stars.prep4_ghost != NULL)
        scheduler_activate(s, c->stars.prep4_ghost);
      if (c->stars.feedback_ghost != NULL)
        scheduler_activate(s, c->stars.feedback_ghost);
      /* If we don't have pair tasks, then the stars_in and stars_out still
       * need reactivation. */
      if (c->stars.stars_in != NULL) scheduler_activate(s, c->stars.stars_in);
      if (c->stars.stars_out != NULL) scheduler_activate(s, c->stars.stars_out);
      if (c->kick1 != NULL) scheduler_activate(s, c->kick1);
      if (c->kick2 != NULL) scheduler_activate(s, c->kick2);
      if (c->timestep != NULL) scheduler_activate(s, c->timestep);
      if (c->top->timestep_collect != NULL)
        scheduler_activate(s, c->top->timestep_collect);
      /* hii_ionization_feedback is activated in cell_unskip_radiation_tasks()
       * alongside the radiation_in task(s) that unlock it, not here: gating
       * it on this cell's own star/gas activity misses a starless region
       * searched into by a neighbour's active star. See
       * cell_radiation_activate_hii()'s docstring. */
#ifdef WITH_CSDS
      if (c->csds != NULL) scheduler_activate(s, c->csds);
#endif
    }
  }

  return rebuild;
}

/**
 * @brief Un-skips all the black hole tasks associated with a given cell and
 * checks if the space needs to be rebuilt.
 *
 * @param c the #cell.
 * @param s the #scheduler.
 *
 * @return 1 If the space needs rebuilding. 0 otherwise.
 */
int cell_unskip_black_holes_tasks(struct cell *c, struct scheduler *s) {

  struct engine *e = s->space->e;
  const int with_timestep_sync = (e->policy & engine_policy_timestep_sync);
  const int nodeID = e->nodeID;
  int rebuild = 0;

  if (c->black_holes.drift != NULL && c->black_holes.count > 0 &&
      cell_is_active_black_holes(c, e)) {
    cell_activate_drift_bpart(c, s);
  }

  /* Un-skip the density tasks involved with this cell. */
  for (struct link *l = c->black_holes.density; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active =
        ci->black_holes.count > 0 && cell_is_active_black_holes(ci, e);
    const int cj_active = (cj != NULL) ? (cj->black_holes.count > 0 &&
                                          cell_is_active_black_holes(cj, e))
                                       : 0;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {

      scheduler_activate(s, t);

      /* Store current values of dx_max and h_max. */
      if (t->type == task_type_self) {
        cell_activate_subcell_black_holes_tasks(ci, NULL, s,
                                                with_timestep_sync);

        /* The density reruns can read all the gas of the task cells. */
        if (ci->hydro.count > 0) cell_activate_drift_part(ci, s);

        /* The recursion reads the drift of all the black holes. */
        if (ci->black_holes.count > 0) cell_activate_drift_bpart(ci, s);
      }

      /* Store current values of dx_max and h_max. */
      else if (t->type == task_type_pair) {
        cell_activate_subcell_black_holes_tasks(ci, cj, s, with_timestep_sync);

        /* The density reruns can read all the gas of the task cells. */
        if (ci_nodeID == nodeID && cj_active && ci->hydro.count > 0)
          cell_activate_drift_part(ci, s);
        if (cj_nodeID == nodeID && ci_active && cj->hydro.count > 0)
          cell_activate_drift_part(cj, s);

        /* The recursion reads the drift of all the black holes. */
        if (ci_nodeID == nodeID && ci->black_holes.count > 0)
          cell_activate_drift_bpart(ci, s);
        if (cj_nodeID == nodeID && cj->black_holes.count > 0)
          cell_activate_drift_bpart(cj, s);

        /* Activate bh_in for each cell that is part of
         * a pair task as to not miss any dependencies */
        if (ci_nodeID == nodeID)
          scheduler_activate(s, ci->hydro.super->black_holes.black_holes_in);
        if (cj_nodeID == nodeID)
          scheduler_activate(s, cj->hydro.super->black_holes.black_holes_in);
      }
    }

    /* Only interested in pair interactions as of here. */
    if (t->type == task_type_pair) {

      /* Check whether there was too much particle motion, i.e. the
         cell neighbour conditions were violated. */
      if (cell_need_rebuild_for_black_holes_pair(ci, cj)) rebuild = 1;
      if (cell_need_rebuild_for_black_holes_pair(cj, ci)) rebuild = 1;

      /* TODO(sink_mpi_physics): same per-side-active gating bug fixed for
       * sinks in a722fbb14 and for stars alongside this comment. Gate on
       * (ci_active || cj_active) instead, mirroring bh_in/bh_out above.
       * Left as-is: black holes aren't compiled in this checkout
       * (BLACK_HOLES_NONE), so the fix can't be tested here. */
      if (ci->hydro.super->black_holes.count > 0 && ci_active)
        scheduler_activate(s, ci->hydro.super->black_holes.swallow_ghost_1);
      if (cj->hydro.super->black_holes.count > 0 && cj_active)
        scheduler_activate(s, cj->hydro.super->black_holes.swallow_ghost_1);

#ifdef WITH_MPI
      /* Activate the send/recv tasks. */
      if (ci_nodeID != nodeID) {

        if (ci_active || cj_active) {
          /* We must exchange the foreign BHs no matter the activity status */
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_bpart_rho);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_bpart_rho,
                                  ci_nodeID);

          /* Drift before you send */
          if (cj->black_holes.count > 0) cell_activate_drift_bpart(cj, s);
        }

        if (cj_active) {

          /* Receive the foreign parts to compute BH accretion rates and do the
           * swallowing */
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rho);
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_part_swallow);
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_bpart_merger);

          /* Send the local BHs to do feedback */
          scheduler_activate_send(s, cj->mpi.send, task_subtype_bpart_feedback,
                                  ci_nodeID);

          /* Drift before you send */
          cell_activate_drift_bpart(cj, s);
        }

        if (ci_active) {

          /* Receive the foreign BHs for feedback */
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_bpart_feedback);

          /* Send the local part information */
          scheduler_activate_send(s, cj->mpi.send, task_subtype_rho, ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_part_swallow,
                                  ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_bpart_merger,
                                  ci_nodeID);

          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          if (cj->hydro.count > 0) cell_activate_drift_part(cj, s);
        }

      } else if (cj_nodeID != nodeID) {

        if (ci_active || cj_active) {
          /* We must exchange the foreign BHs no matter the activity status */
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_bpart_rho);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_bpart_rho,
                                  cj_nodeID);

          /* Drift before you send */
          if (ci->black_holes.count > 0) cell_activate_drift_bpart(ci, s);
        }

        if (ci_active) {

          /* Receive the foreign parts to compute BH accretion rates and do the
           * swallowing */
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rho);
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_part_swallow);
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_bpart_merger);

          /* Send the local BHs to do feedback */
          scheduler_activate_send(s, ci->mpi.send, task_subtype_bpart_feedback,
                                  cj_nodeID);

          /* Drift before you send */
          cell_activate_drift_bpart(ci, s);
        }

        if (cj_active) {

          /* Receive the foreign BHs for feedback */
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_bpart_feedback);

          /* Send the local part information */
          scheduler_activate_send(s, ci->mpi.send, task_subtype_rho, cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_part_swallow,
                                  cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_bpart_merger,
                                  cj_nodeID);

          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          if (ci->hydro.count > 0) cell_activate_drift_part(ci, s);
        }
      }
#endif
    }
  }

  /* Un-skip the swallow tasks involved with this cell. */
  for (struct link *l = c->black_holes.swallow; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active = cell_is_active_black_holes(ci, e);
    const int cj_active = (cj != NULL) ? cell_is_active_black_holes(cj, e) : 0;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {

      scheduler_activate(s, t);
    }
  }

  /* Un-skip the swallow tasks involved with this cell. */
  for (struct link *l = c->black_holes.do_gas_swallow; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active = cell_is_active_black_holes(ci, e);
    const int cj_active = (cj != NULL) ? cell_is_active_black_holes(cj, e) : 0;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {

      scheduler_activate(s, t);
    }
  }

  /* Un-skip the swallow tasks involved with this cell. */
  for (struct link *l = c->black_holes.do_bh_swallow; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active = cell_is_active_black_holes(ci, e);
    const int cj_active = (cj != NULL) ? cell_is_active_black_holes(cj, e) : 0;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {

      scheduler_activate(s, t);
    }
  }

  /* Un-skip the feedback tasks involved with this cell. */
  for (struct link *l = c->black_holes.feedback; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
    const int ci_active = cell_is_active_black_holes(ci, e);
    const int cj_active = (cj != NULL) ? cell_is_active_black_holes(cj, e) : 0;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {

      scheduler_activate(s, t);

      if (t->type == task_type_pair) {
        /* Activate bh_out for each cell that is part of
         * a pair task as to not miss any dependencies */
        if (ci_nodeID == nodeID)
          scheduler_activate(s, ci->hydro.super->black_holes.black_holes_out);
        if (cj_nodeID == nodeID)
          scheduler_activate(s, cj->hydro.super->black_holes.black_holes_out);
      }
    }
  }

  /* Unskip all the other task types. */
  if (cell_is_active_black_holes(c, e)) {
    if (c->black_holes.density_ghost != NULL)
      scheduler_activate(s, c->black_holes.density_ghost);
    if (c->black_holes.swallow_ghost_1 != NULL)
      scheduler_activate(s, c->black_holes.swallow_ghost_1);
    if (c->black_holes.swallow_ghost_2 != NULL)
      scheduler_activate(s, c->black_holes.swallow_ghost_2);
    if (c->black_holes.swallow_ghost_3 != NULL)
      scheduler_activate(s, c->black_holes.swallow_ghost_3);
  }
  if (c->nodeID == nodeID && cell_is_active_black_holes(c, e)) {
    if (c->black_holes.black_holes_in != NULL)
      scheduler_activate(s, c->black_holes.black_holes_in);
    if (c->black_holes.black_holes_out != NULL)
      scheduler_activate(s, c->black_holes.black_holes_out);
  }
  if (c->nodeID == nodeID && c->black_holes.count > 0 &&
      cell_is_active_black_holes(c, e)) {

    /* If the cell doesn't have any pair type tasks,
     * then we haven't unskipped all the implicit tasks yet. */
    if (c->kick1 != NULL) scheduler_activate(s, c->kick1);
    if (c->kick2 != NULL) scheduler_activate(s, c->kick2);
    if (c->timestep != NULL) scheduler_activate(s, c->timestep);
    if (c->top->timestep_collect != NULL)
      scheduler_activate(s, c->top->timestep_collect);
#ifdef WITH_CSDS
    if (c->csds != NULL) scheduler_activate(s, c->csds);
#endif
  }

  return rebuild;
}

/**
 * @brief Traverse a sub-cell task and activate the gas drift/sort tasks
 * required by the fixed-aperture gas-gas sink formation preparation loop.
 *
 * Unlike the h-based sink recursion, this function uses r_cut (a fixed global
 * aperture) as the recursion threshold, mirroring DOSUB_{SELF,PAIR}1_HYDRO_
 * APERTURE (runner_doiact_functions_hydro_aperture.h): recurse while the
 * cell is split, has enough particles to be worth recursing into, and
 * r_cut < 0.5 * dmin. At the leaf, this is the exact analogue of
 * cell_activate_subcell_hydro_tasks() for the density loop: the pair branch
 * uses sorted interactions, so it must activate the sorts (not just the
 * drifts) on both cells, while the self branch is naive and only needs the
 * drift.
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in (NULL for self).
 * @param s The task #scheduler.
 * @param r_cut The fixed aperture radius used by the formation loop.
 */
void cell_activate_subcell_hydro_aperture_sink_formation_tasks(
    struct cell *ci, struct cell *cj, struct scheduler *s, const float r_cut) {
  const struct engine *e = s->space->e;

  /* Self interaction? */
  if (cj == NULL) {
    const int ci_active = cell_is_active_hydro(ci, e);
    if (!ci_active || ci->hydro.count == 0) return;

    /* Recurse while split, large enough, and r_cut < 0.5 * dmin (matches
       DOSUB_SELF1_HYDRO_APERTURE). */
    if (ci->split && (ci->hydro.count >= space_recurse_size_self_hydro) &&
        (r_cut < 0.5f * ci->dmin)) {
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_hydro_aperture_sink_formation_tasks(
              ci->progeny[j], NULL, s, r_cut);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_hydro_aperture_sink_formation_tasks(
                  ci->progeny[j], ci->progeny[k], s, r_cut);
        }
      }
    } else {
      /* Leaf: naive self loop, no sort needed. Activate gas drift. */
      cell_activate_drift_part(ci, s);
    }
  }

  /* Pair interaction. */
  else {
    const int ci_active = cell_is_active_hydro(ci, e);
    const int cj_active = cell_is_active_hydro(cj, e);
    if (!ci_active && !cj_active) return;

    /* Get the orientation of the pair, as the branch/leaf below needs the
       sid regardless of whether we recurse further. */
    double shift[3];
    const int sid = space_getsid_and_swap_cells(s->space, &ci, &cj, shift);

    /* Go down while both cells are split, large enough, and the radius plus
       the gas movement fits in a sub-cell (same test as
       DOSUB_PAIR1_HYDRO_APERTURE). */
    if (ci->split && (ci->hydro.count >= space_recurse_size_pair_hydro) &&
        cj->split && (cj->hydro.count >= space_recurse_size_pair_hydro) &&
        cell_can_recurse_in_pair_aperture_task(ci, cj, r_cut)) {
      const struct cell_split_pair *csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
          cell_activate_subcell_hydro_aperture_sink_formation_tasks(
              ci->progeny[pid], cj->progeny[pjd], s, r_cut);
      }
    } else {
      /* Leaf: sorted pair loop. Store the sid we interact in, activate the
         drifts, and activate the sorts, exactly as the density loop's
         cell_activate_subcell_hydro_tasks() does for its own leaf. */
      atomic_or(&ci->hydro.requires_sorts, 1 << sid);
      atomic_or(&cj->hydro.requires_sorts, 1 << sid);
      ci->hydro.dx_max_sort_old = ci->hydro.dx_max_sort;
      cj->hydro.dx_max_sort_old = cj->hydro.dx_max_sort;

      if (ci->nodeID == engine_rank) cell_activate_drift_part(ci, s);
      if (cj->nodeID == engine_rank) cell_activate_drift_part(cj, s);

      cell_activate_hydro_sorts(ci, sid, s);
      cell_activate_hydro_sorts(cj, sid, s);
    }
  }
}

/**
 * @brief Traverse a sub-cell task and activate the gas/sink drift and sort
 * tasks required by the fixed-aperture gas-vs-existing-sink overlap
 * preparation loop.
 *
 * Structurally similar to cell_activate_subcell_hydro_aperture_sink_
 * formation_tasks(), but the recursion threshold is 2 * r_cut < 0.5 * dmin,
 * not r_cut < 0.5 * dmin: this search's true reach is a SUM of two radii
 * (see runner_doiact_hydro_sink_aperture.h), so recursing on the
 * single-radius threshold could stop before a sub-cell pair still within
 * the true reach. It also additionally drifts the sink particles read by
 * the inner loop, since unlike the gas-gas loop this search reads a second
 * particle type.
 *
 * @param ci The first #cell we recurse in.
 * @param cj The second #cell we recurse in (NULL for self).
 * @param s The task #scheduler.
 * @param r_cut The fixed aperture radius used by the formation loop.
 */
void cell_activate_subcell_hydro_sink_aperture_sink_formation_tasks(
    struct cell *ci, struct cell *cj, struct scheduler *s, const float r_cut) {
  const struct engine *e = s->space->e;

  /* Store the current dx_max and h_max values, which the recursion test of
     the runner reads. */
  ci->sinks.dx_max_part_old = ci->sinks.dx_max_part;
  ci->sinks.h_max_old = ci->sinks.h_max;
  ci->hydro.dx_max_part_old = ci->hydro.dx_max_part;
  ci->hydro.h_max_old = ci->hydro.h_max;

  if (cj != NULL) {
    cj->sinks.dx_max_part_old = cj->sinks.dx_max_part;
    cj->sinks.h_max_old = cj->sinks.h_max;
    cj->hydro.dx_max_part_old = cj->hydro.dx_max_part;
    cj->hydro.h_max_old = cj->hydro.h_max;
  }

  /* Self interaction? */
  if (cj == NULL) {
    const int ci_active = cell_is_active_hydro(ci, e);
    if (!ci_active || ci->hydro.count == 0 || ci->sinks.count == 0) return;

    if (ci->split && (ci->hydro.count >= space_recurse_size_self_hydro) &&
        (2.f * r_cut < 0.5f * ci->dmin)) {
      for (int j = 0; j < 8; j++) {
        if (ci->progeny[j] != NULL) {
          cell_activate_subcell_hydro_sink_aperture_sink_formation_tasks(
              ci->progeny[j], NULL, s, r_cut);
          for (int k = j + 1; k < 8; k++)
            if (ci->progeny[k] != NULL)
              cell_activate_subcell_hydro_sink_aperture_sink_formation_tasks(
                  ci->progeny[j], ci->progeny[k], s, r_cut);
        }
      }
    } else {
      /* Leaf: naive loop, no sort needed. Activate gas and sink drift. */
      cell_activate_drift_part(ci, s);
      cell_activate_drift_sink(ci, s);
    }
  }

  /* Pair interaction. */
  else {
    const int ci_active = cell_is_active_hydro(ci, e);
    const int cj_active = cell_is_active_hydro(cj, e);
    if (!ci_active && !cj_active) return;
    if ((ci->hydro.count == 0 || cj->sinks.count == 0) &&
        (cj->hydro.count == 0 || ci->sinks.count == 0))
      return;

    double shift[3];
    const int sid = space_getsid_and_swap_cells(s->space, &ci, &cj, shift);

    if (ci->split && (ci->hydro.count >= space_recurse_size_pair_hydro) &&
        cj->split && (cj->hydro.count >= space_recurse_size_pair_hydro) &&
        cell_can_recurse_in_pair_sink_aperture_task(ci, cj, r_cut)) {
      const struct cell_split_pair *csp = &cell_split_pairs[sid];
      for (int k = 0; k < csp->count; k++) {
        const int pid = csp->pairs[k].pid;
        const int pjd = csp->pairs[k].pjd;
        if (ci->progeny[pid] != NULL && cj->progeny[pjd] != NULL)
          cell_activate_subcell_hydro_sink_aperture_sink_formation_tasks(
              ci->progeny[pid], cj->progeny[pjd], s, r_cut);
      }
    } else {
      /* Leaf: naive loop (sink counts per cell are small, so unlike the
         gas-gas loop there is no benefit from sorted scan bounds). Activate
         gas and sink drift on both cells; no sort needed. */
      if (ci->nodeID == engine_rank) {
        cell_activate_drift_part(ci, s);
        cell_activate_drift_sink(ci, s);
      }
      if (cj->nodeID == engine_rank) {
        cell_activate_drift_part(cj, s);
        cell_activate_drift_sink(cj, s);
      }
    }
  }
}

#ifdef WITH_MPI
/**
 * @brief Activate the message of the gas data that the fixed-aperture sink
 * formation loop reads after the kick, from a local to a foreign cell.
 *
 * @param local The local #cell, which sends.
 * @param foreign The foreign #cell, which is received.
 * @param s The #scheduler.
 */
static void cell_activate_sink_formation_gas_comm(struct cell *local,
                                                  struct cell *foreign,
                                                  struct scheduler *s) {
  const int foreign_nodeID = foreign->nodeID;
  scheduler_activate_send(s, local->mpi.send, task_subtype_part_sink_formation,
                          foreign_nodeID);
  scheduler_activate_pack(s, local->mpi.pack, task_subtype_part_sink_formation,
                          foreign_nodeID);
  scheduler_activate_recv(s, foreign->mpi.recv,
                          task_subtype_part_sink_formation);
  scheduler_activate_unpack(s, foreign->mpi.unpack,
                            task_subtype_part_sink_formation);
}
#endif

/**
 * @brief Un-skips all the sinks tasks associated with a given cell and
 * checks if the space needs to be rebuilt.
 *
 * @param c the #cell.
 * @param s the #scheduler.
 *
 * @return 1 If the space needs rebuilding. 0 otherwise.
 */
int cell_unskip_sinks_tasks(struct cell *c, struct scheduler *s) {

  struct engine *e = s->space->e;
#ifdef WITH_MPI
  const int with_sinks = (e->policy & engine_policy_sinks);
  const int with_stars = (e->policy & engine_policy_stars);
  const int with_star_formation_sink = with_sinks && with_stars;
#endif
  const int with_timestep_sync = (e->policy & engine_policy_timestep_sync);
  const int with_feedback = e->policy & engine_policy_feedback;
  const int nodeID = e->nodeID;
  int rebuild = 0;

  if (c->sinks.drift != NULL) {
    if (cell_is_active_sinks(c, e) || cell_is_active_hydro(c, e)) {
      cell_activate_drift_sink(c, s);
    }
  }

  /* Un-skip the density tasks involved with this cell. */
  for (struct link *l = c->sinks.density; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active =
        cell_is_active_sinks(ci, e) || cell_is_active_hydro(ci, e);
    const int cj_active = (cj != NULL) && (cell_is_active_sinks(cj, e) ||
                                           cell_is_active_hydro(cj, e));

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      /* Store current values of dx_max and h_max. */
      if (t->type == task_type_self) {
        cell_activate_subcell_sinks_tasks(ci, NULL, s, with_timestep_sync);

        /* Particle creation requires requires particles in thise cell to be
           drifted. So drift them all! */
        cell_activate_drift_sink(ci, s);
        cell_activate_drift_part(ci, s);
      }

      /* Store current values of dx_max and h_max. */
      else if (t->type == task_type_pair) {
        cell_activate_subcell_sinks_tasks(ci, cj, s, with_timestep_sync);

        /* Particle creation requires requires particles in thise cell to be
           drifted. So drift them all! */
        if (ci_nodeID == nodeID) cell_activate_drift_sink(ci, s);
        if (cj_nodeID == nodeID) cell_activate_drift_part(cj, s);

        if (cj_nodeID == nodeID) cell_activate_drift_sink(cj, s);
        if (ci_nodeID == nodeID) cell_activate_drift_part(ci, s);

        /* Activate sinks_in for each cell that is part of
         * a pair task as to not miss any dependencies */
        if (ci_nodeID == nodeID)
          scheduler_activate(s, ci->hydro.super->sinks.sink_in);
        if (cj_nodeID == nodeID)
          scheduler_activate(s, cj->hydro.super->sinks.sink_in);
      }
    }

    /* Only interested in pair interactions as of here. */
    if (t->type == task_type_pair) {

      /* Check whether there was too much particle motion, i.e. the
         cell neighbour conditions were violated. */
      if (cell_need_rebuild_for_sinks_pair(ci, cj)) rebuild = 1;
      if (cell_need_rebuild_for_sinks_pair(cj, ci)) rebuild = 1;

      /* Mirror sink_in/sink_out: gate on pair activity, not per-side, or an
       * inactive side's ghosts silently sever ordering. */
      if (ci_active || cj_active) {
        if (ci_nodeID == nodeID) {
          if (ci->hydro.super->sinks.density_ghost != NULL)
            scheduler_activate(s, ci->hydro.super->sinks.density_ghost);
          if (ci->hydro.super->sinks.sink_ghost1 != NULL)
            scheduler_activate(s, ci->hydro.super->sinks.sink_ghost1);
          if (ci->hydro.super->sinks.sink_ghost2 != NULL)
            scheduler_activate(s, ci->hydro.super->sinks.sink_ghost2);
        }
        if (cj_nodeID == nodeID) {
          if (cj->hydro.super->sinks.density_ghost != NULL)
            scheduler_activate(s, cj->hydro.super->sinks.density_ghost);
          if (cj->hydro.super->sinks.sink_ghost1 != NULL)
            scheduler_activate(s, cj->hydro.super->sinks.sink_ghost1);
          if (cj->hydro.super->sinks.sink_ghost2 != NULL)
            scheduler_activate(s, cj->hydro.super->sinks.sink_ghost2);
        }
      }

#ifdef WITH_MPI
      /* Activate the send/recv tasks. */
      if (ci_nodeID != nodeID) {
        if ((ci_active || cj_active)) {
          /* We must exchange the foreign sinks no matter the activity status */
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_sink_rho);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_sink_rho,
                                  ci_nodeID);

          /* Drift before you send */
          if (cj->sinks.count > 0) cell_activate_drift_sink(cj, s);
        }

        if (cj_active) {
          /* Receive the foreign parts to compute sink properties and do
           * the swallowing */
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_xv);
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rho);
          scheduler_activate_recv(s, ci->mpi.recv,
                                  task_subtype_sink_gas_swallow);
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_sink_merger);
        }

        if (ci_active) {
          /* Send the local sink information so that on the other rank, ci can
             compute the sink properties and do the swallowing. */
          scheduler_activate_send(s, cj->mpi.send, task_subtype_xv, ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_rho, ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send,
                                  task_subtype_sink_gas_swallow, ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_sink_merger,
                                  ci_nodeID);

          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          if (cj->hydro.count > 0) cell_activate_drift_part(cj, s);
        }

        /* Propagating new sink counts? */
        if (ci_active && ci->hydro.count > 0) {
          scheduler_activate_recv(s, ci->mpi.recv,
                                  task_subtype_sink_formation_counts);
        }
        if (cj_active && cj->hydro.count > 0) {
          scheduler_activate_send(
              s, cj->mpi.send, task_subtype_sink_formation_counts, ci_nodeID);
        }

        /* Propagating new star counts? */
        if (with_star_formation_sink) {
          if (ci_active && (ci->hydro.count > 0 || ci->sinks.count > 0)) {
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_sf_counts);
          }
          if (cj_active && (cj->hydro.count > 0 || cj->sinks.count > 0)) {
            scheduler_activate_send(s, cj->mpi.send, task_subtype_sf_counts,
                                    ci_nodeID);
          }
        }

      } else if (cj_nodeID != nodeID) {

        if ((ci_active || cj_active)) {
          /* We must exchange the foreign sinks no matter the activity status */
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_sink_rho);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_sink_rho,
                                  cj_nodeID);

          /* Drift before you send */
          if (ci->sinks.count > 0) cell_activate_drift_sink(ci, s);
        }

        if (cj_active) {
          /* Send the local sink information so that on the other rank, ci can
             compute the sink properties and do the swallowing. */
          scheduler_activate_send(s, ci->mpi.send, task_subtype_xv, cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_rho, cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send,
                                  task_subtype_sink_gas_swallow, cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_sink_merger,
                                  cj_nodeID);

          /* Drift the cell which will be sent; note that not all sent
             particles will be drifted, only those that are needed. */
          if (ci->hydro.count > 0) cell_activate_drift_part(ci, s);
        }

        if (ci_active) {
          /* Receive the foreign parts to compute sink properties and do
           * the swallowing */
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_xv);
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rho);
          scheduler_activate_recv(s, cj->mpi.recv,
                                  task_subtype_sink_gas_swallow);
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_sink_merger);
        }

        /* Propagating new sink counts? */
        if (cj_active && cj->hydro.count > 0) {
          scheduler_activate_recv(s, cj->mpi.recv,
                                  task_subtype_sink_formation_counts);
        }
        if (ci_active && ci->hydro.count > 0) {
          scheduler_activate_send(
              s, ci->mpi.send, task_subtype_sink_formation_counts, cj_nodeID);
        }

        /* Propagating new star counts? */
        if (with_star_formation_sink) {
          if (cj_active && (cj->hydro.count > 0 || cj->sinks.count > 0)) {
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_sf_counts);
          }
          if (ci_active && (ci->hydro.count > 0 || ci->sinks.count > 0)) {
            scheduler_activate_send(s, ci->mpi.send, task_subtype_sf_counts,
                                    cj_nodeID);
          }
        }
      }
#endif /* WITH_MPI */
    }
  }

  /* Note: Have a look at parts. They activate the tasks for the foreign cell
   * if the local cell is active to not miss any dependencies:
   * "Additionally unskip force interactions between inactive local cell and
   * active remote cell. (The cell unskip will only be called for active cells,
   * so, we have to do this now, from the active remote cell)."
   */

  /* Un-skip the swallow tasks involved with this cell. */
  for (struct link *l = c->sinks.swallow; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active =
        cell_is_active_sinks(ci, e) || cell_is_active_hydro(ci, e);
    const int cj_active = (cj != NULL) && (cell_is_active_sinks(cj, e) ||
                                           cell_is_active_hydro(cj, e));

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {
      scheduler_activate(s, t);
    }
  }

  /* Un-skip the do_gas_swallow tasks involved with this cell. */
  for (struct link *l = c->sinks.do_gas_swallow; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active =
        cell_is_active_sinks(ci, e) || cell_is_active_hydro(ci, e);
    const int cj_active = (cj != NULL) && (cell_is_active_sinks(cj, e) ||
                                           cell_is_active_hydro(cj, e));

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {
      scheduler_activate(s, t);
    }
  }

  /* Un-skip the do_sink_swallow tasks involved with this cell. */
  for (struct link *l = c->sinks.do_sink_swallow; l != NULL; l = l->next) {
    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active =
        cell_is_active_sinks(ci, e) || cell_is_active_hydro(ci, e);
    const int cj_active = (cj != NULL) && (cell_is_active_sinks(cj, e) ||
                                           cell_is_active_hydro(cj, e));

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active || cj_active) &&
        (ci_nodeID == nodeID || cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      if (t->type == task_type_pair) {
        /* Activate sinks_out for each cell that is part of
         * a pair/pair task as to not miss any dependencies */
        if (ci_nodeID == nodeID)
          scheduler_activate(s, ci->hydro.super->sinks.sink_out);
        if (cj_nodeID == nodeID)
          scheduler_activate(s, cj->hydro.super->sinks.sink_out);
      }
    }
  }

  /* Un-skip the formation_gas tasks (gas-gas fixed-aperture loop). */
  {
    const float r_cut = sink_formation_gas_loop_r_cut(e->sink_properties);
    for (struct link *l = c->sinks.formation_gas; l != NULL; l = l->next) {
      struct task *t = l->t;
      struct cell *ci = t->ci;
      struct cell *cj = t->cj;

#ifdef WITH_MPI
      const int ci_nodeID = ci->nodeID;
      const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
      const int ci_nodeID = nodeID;
      const int cj_nodeID = nodeID;
#endif

      const int ci_active = cell_is_active_hydro(ci, e);
      const int cj_active = (cj != NULL) && cell_is_active_hydro(cj, e);

      /* Only activate tasks that involve a local active cell. */
      if ((ci_active && ci_nodeID == nodeID) ||
          (cj_active && cj_nodeID == nodeID)) {
        scheduler_activate(s, t);

        if (t->type == task_type_self) {
          cell_activate_subcell_hydro_aperture_sink_formation_tasks(ci, NULL, s,
                                                                    r_cut);
          cell_activate_drift_part(ci, s);
        } else if (t->type == task_type_pair) {
          cell_activate_subcell_hydro_aperture_sink_formation_tasks(ci, cj, s,
                                                                    r_cut);
          if (ci_nodeID == nodeID) cell_activate_drift_part(ci, s);
          if (cj_nodeID == nodeID) cell_activate_drift_part(cj, s);

          /* Activate prep_ghost_in/out for each super-cell in the pair. */
          if (ci_nodeID == nodeID) {
            scheduler_activate(s, ci->hydro.super->sinks.prep_ghost_in);
            scheduler_activate(s, ci->hydro.super->sinks.prep_ghost_out);
          }
          if (cj_nodeID == nodeID) {
            scheduler_activate(s, cj->hydro.super->sinks.prep_ghost_in);
            scheduler_activate(s, cj->hydro.super->sinks.prep_ghost_out);
          }

          /* Check whether there was too much particle motion, i.e. the
             cell neighbour conditions required by the fixed aperture were
             violated (Fix C). */
          if (cell_need_rebuild_for_hydro_aperture_pair(ci, cj, r_cut))
            rebuild = 1;
          if (cell_need_rebuild_for_hydro_aperture_pair(cj, ci, r_cut))
            rebuild = 1;
        }
      }

#ifdef WITH_MPI
      /* Each rank updates its active gas from the active foreign gas after
         its kick: the rule of the rho message. */
      if (t->type == task_type_pair && ci_active && cj_active) {
        if (ci_nodeID != nodeID)
          cell_activate_sink_formation_gas_comm(cj, ci, s);
        else if (cj_nodeID != nodeID)
          cell_activate_sink_formation_gas_comm(ci, cj, s);
      }
#endif
    }
  }

  /* Un-skip the formation_sink tasks (gas-vs-existing-sink overlap loop). */
  {
    const float r_cut = sink_formation_gas_loop_r_cut(e->sink_properties);
    for (struct link *l = c->sinks.formation_sink; l != NULL; l = l->next) {
      struct task *t = l->t;
      struct cell *ci = t->ci;
      struct cell *cj = t->cj;

#ifdef WITH_MPI
      const int ci_nodeID = ci->nodeID;
      const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
      const int ci_nodeID = nodeID;
      const int cj_nodeID = nodeID;
#endif

      const int ci_active = cell_is_active_hydro(ci, e);
      const int cj_active = (cj != NULL) && cell_is_active_hydro(cj, e);

#ifdef WITH_MPI
      /* Active local gas reads the drifted foreign sinks. The rule does not
         use the sink counts, so that both ranks always agree on it. */
      if (t->type == task_type_pair) {
        if (ci_nodeID != nodeID) {
          if (cj_active)
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_sink_xv);
          if (ci_active) {
            scheduler_activate_send(s, cj->mpi.send, task_subtype_sink_xv,
                                    ci_nodeID);
            if (cj->sinks.count > 0) cell_activate_drift_sink(cj, s);
          }
        } else if (cj_nodeID != nodeID) {
          if (ci_active)
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_sink_xv);
          if (cj_active) {
            scheduler_activate_send(s, ci->mpi.send, task_subtype_sink_xv,
                                    cj_nodeID);
            if (ci->sinks.count > 0) cell_activate_drift_sink(ci, s);
          }
        }
      }
#endif

      /* No gas-sink pair to test here: do not run the task. Same test as in
         the runner. */
      if (t->type == task_type_self) {
        if (ci->hydro.count == 0 || ci->sinks.count == 0) continue;
      } else if ((ci->hydro.count == 0 || cj->sinks.count == 0) &&
                 (cj->hydro.count == 0 || ci->sinks.count == 0)) {
        continue;
      }

      /* Only activate tasks that involve a local active cell. */
      if ((ci_active && ci_nodeID == nodeID) ||
          (cj_active && cj_nodeID == nodeID)) {
        scheduler_activate(s, t);

        if (t->type == task_type_self) {
          cell_activate_subcell_hydro_sink_aperture_sink_formation_tasks(
              ci, NULL, s, r_cut);
          cell_activate_drift_part(ci, s);
          cell_activate_drift_sink(ci, s);
        } else if (t->type == task_type_pair) {
          cell_activate_subcell_hydro_sink_aperture_sink_formation_tasks(
              ci, cj, s, r_cut);
          if (ci_nodeID == nodeID) {
            cell_activate_drift_part(ci, s);
            cell_activate_drift_sink(ci, s);
          }
          if (cj_nodeID == nodeID) {
            cell_activate_drift_part(cj, s);
            cell_activate_drift_sink(cj, s);
          }

          /* Activate the ghost tasks of this loop for each super-cell in the
             pair. They are not the ghost tasks of the gas-gas loop. */
          if (ci_nodeID == nodeID) {
            scheduler_activate(s, ci->hydro.super->sinks.prep_ghost_in_sink);
            scheduler_activate(s, ci->hydro.super->sinks.prep_ghost_out_sink);
          }
          if (cj_nodeID == nodeID) {
            scheduler_activate(s, cj->hydro.super->sinks.prep_ghost_in_sink);
            scheduler_activate(s, cj->hydro.super->sinks.prep_ghost_out_sink);
          }

          /* Check whether there was too much particle motion, i.e. the
             cell neighbour conditions required by the fixed aperture were
             violated. Reuses the gas-gas loop's own r_cut criterion, not
             the larger true overlap distance (see
             runner_doiact_hydro_sink_aperture.h: widening this needs
             scheduler_splittasks.c to fold in the larger radius, which
             applies to every hydro/stars/sink task sharing that split
             criterion, not just this one). This check tracks gas motion
             only; sink motion on the same pair is separately covered by
             the sink_density loop's cell_need_rebuild_for_sinks_pair()
             just above, created on the identical (ci, cj) whenever
             with_sink is set. */
          if (cell_need_rebuild_for_hydro_aperture_pair(ci, cj, r_cut))
            rebuild = 1;
          if (cell_need_rebuild_for_hydro_aperture_pair(cj, ci, r_cut))
            rebuild = 1;
        }
      }
    }
  }

  /* Unskip all the other task types. */
  if (cell_is_active_sinks(c, e) || cell_is_active_hydro(c, e)) {
    /* Activate the ghosts */
    if (c->sinks.density_ghost != NULL)
      scheduler_activate(s, c->sinks.density_ghost);
    if (c->sinks.sink_ghost1 != NULL)
      scheduler_activate(s, c->sinks.sink_ghost1);
    if (c->sinks.sink_ghost2 != NULL)
      scheduler_activate(s, c->sinks.sink_ghost2);
    /* Activate prep_ghost barriers. */
    if (c->sinks.prep_ghost_in != NULL)
      scheduler_activate(s, c->sinks.prep_ghost_in);
    if (c->sinks.prep_ghost_out != NULL)
      scheduler_activate(s, c->sinks.prep_ghost_out);
    if (c->sinks.prep_ghost_in_sink != NULL)
      scheduler_activate(s, c->sinks.prep_ghost_in_sink);
    if (c->sinks.prep_ghost_out_sink != NULL)
      scheduler_activate(s, c->sinks.prep_ghost_out_sink);
  }
  if (c->nodeID == nodeID &&
      (cell_is_active_sinks(c, e) || cell_is_active_hydro(c, e))) {

    /* Activate sink formation and star formation */
    if (c->top->sinks.sink_formation != NULL) {
      cell_activate_sink_formation_tasks(c->top, s);
      cell_activate_super_sink_drifts(c->top, s);
    }
    if (c->top->sinks.star_formation_sink != NULL) {
      cell_activate_star_formation_sink_tasks(c->top, s, with_feedback);
      cell_activate_super_spart_drifts(c->top, s);
    }

    /* If we don't have pair tasks, then the sink_in and sink_out still
     * need reactivation. */
    if (c->sinks.sink_in != NULL) scheduler_activate(s, c->sinks.sink_in);
    if (c->sinks.sink_out != NULL) scheduler_activate(s, c->sinks.sink_out);
    if (c->kick1 != NULL) scheduler_activate(s, c->kick1);
    if (c->kick2 != NULL) scheduler_activate(s, c->kick2);
    if (c->timestep != NULL) scheduler_activate(s, c->timestep);
    if (c->top->timestep_collect != NULL)
      scheduler_activate(s, c->top->timestep_collect);
#ifdef WITH_CSDS
    if (c->csds != NULL) scheduler_activate(s, c->csds);
#endif
  }
  return rebuild;
}

/**
 * @brief Un-skips all the RT tasks associated with a given cell and checks
 * if the space needs to be rebuilt.
 *
 * @param c the #cell.
 * @param s the #scheduler.
 * @param sub_cycle 1 if this is unskipping during an RT subcycle, 0 if normal
 * unskip
 *
 * @return 1 If the space needs rebuilding. 0 otherwise.
 */
int cell_unskip_rt_tasks(struct cell *c, struct scheduler *s,
                         const int sub_cycle) {

  /* Do we have work here? */
  if (c->hydro.count == 0) return 0;

  struct engine *e = s->space->e;
  const int nodeID = e->nodeID;
  int rebuild = 0; /* TODO: implement rebuild conditions? */

  /* Note: we only get this far if engine_policy_rt is flagged. */
  if (!(e->policy & engine_policy_rt)) error("Unskipping RT tasks without RT");

  for (struct link *l = c->rt.rt_gradient; l != NULL; l = l->next) {

    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif
    const int ci_active = cell_is_rt_active(ci, e);
    const int cj_active = (cj != NULL) && cell_is_rt_active(cj, e);

    /* Only activate tasks that involve a local active cell. */
    if ((ci_active && ci_nodeID == nodeID) ||
        (cj_active && cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      if (!sub_cycle) {

        /* Store current values of dx_max and h_max. */
        if (t->type == task_type_self) {
          cell_activate_subcell_rt_tasks(ci, NULL, s, sub_cycle);
        }

        /* Store current values of dx_max and h_max. */
        else if (t->type == task_type_pair) {
          cell_activate_subcell_rt_tasks(ci, cj, s, sub_cycle);
        }
      }
    }

    /* Only interested in pair interactions as of here. */
    if (t->type == task_type_pair) {

#ifdef WITH_MPI

      /* Activate the send/recv tasks. */
      if (ci_nodeID != nodeID) {
        /* If the local cell is active, receive data from the foreign cell. */
        if (cj_active) {
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rt_gradient);
          if (sub_cycle) {
            /* If we're in a sub-cycle, then there should be no sorts. But since
             * hydro sorts won't be active then, the RT sorts would run. Make
             * sure the cells are also marked to skip the RT sorts, otherwise
             * the 'sorted' flags will be wrongly set after a recv rt_gradient.
             * The recv tasks might also run on a higher level than the current
             * cell, so walk all the way up. */
            cell_set_skip_rt_sort_flag_up(ci);
          }

          /* We only need updates later on if the other cell is active too */
          if (ci_active) {
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rt_transport);
          }
        } else if (ci_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION_RT
          /* If the local cell is inactive and the remote cell is active, we
           * still need to receive stuff to be able to do the force interaction
           * on this node as well.
           * The gradient recv is only necessary in normal steps in case we need
           * to sort, not during sub-cycles. */
          if (!sub_cycle)
            scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rt_gradient);
          scheduler_activate_recv(s, ci->mpi.recv, task_subtype_rt_transport);
          if (sub_cycle) cell_set_skip_rt_sort_flag_up(ci);
#endif
        }

        /* Is the foreign cell active and will need stuff from us? */
        if (ci_active) {

          scheduler_activate_send(s, cj->mpi.send, task_subtype_rt_gradient,
                                  ci_nodeID);

          if (cj_active) {
            scheduler_activate_send(s, cj->mpi.send, task_subtype_rt_transport,
                                    ci_nodeID);
          }
        } else if (cj_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION_RT
          /* If the foreign cell is inactive, but the local cell is active,
           * we still need to send stuff to be able to do the force interaction
           * on both nodes.
           * The gradient send is only necessary in normal steps in case we need
           * to sort, not during sub-cycles. */
          if (!sub_cycle)
            scheduler_activate_send(s, cj->mpi.send, task_subtype_rt_gradient,
                                    ci_nodeID);
          scheduler_activate_send(s, cj->mpi.send, task_subtype_rt_transport,
                                  ci_nodeID);
#endif
        }

      } else if (cj_nodeID != nodeID) {

        /* If the local cell is active, receive data from the foreign cell. */
        if (ci_active) {
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rt_gradient);
          if (sub_cycle) {
            /* No RT sorts during sub-cycling */
            cell_set_skip_rt_sort_flag_up(cj);
          }

          /* We only need updates later on if the other cell is active too */
          if (cj_active) {
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rt_transport);
          }
        } else if (cj_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION_RT
          /* If the local cell is inactive and the remote cell is active, we
           * still need to receive stuff to be able to do the force interaction
           * on this node as well.
           * The gradient recv is only necessary in normal steps in case we need
           * to sort, not during sub-cycles. */
          if (!sub_cycle)
            scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rt_gradient);
          scheduler_activate_recv(s, cj->mpi.recv, task_subtype_rt_transport);
          if (sub_cycle) cell_set_skip_rt_sort_flag_up(cj);
#endif
        }

        /* Is the foreign cell active and will need stuff from us? */
        if (cj_active) {

          scheduler_activate_send(s, ci->mpi.send, task_subtype_rt_gradient,
                                  cj_nodeID);

          if (ci_active) {
            scheduler_activate_send(s, ci->mpi.send, task_subtype_rt_transport,
                                    cj_nodeID);
          }
        } else if (ci_active) {
#ifdef MPI_SYMMETRIC_FORCE_INTERACTION_RT
          /* If the foreign cell is inactive, but the local cell is active,
           * we still need to send stuff to be able to do the force interaction
           * on both nodes
           * The gradient send is only necessary in normal steps in case we need
           * to sort, not during sub-cycles. */
          if (!sub_cycle)
            scheduler_activate_send(s, ci->mpi.send, task_subtype_rt_gradient,
                                    cj_nodeID);
          scheduler_activate_send(s, ci->mpi.send, task_subtype_rt_transport,
                                  cj_nodeID);
#endif
        }
      }
#endif
    }
  }

  for (struct link *l = c->rt.rt_transport; l != NULL; l = l->next) {

    struct task *t = l->t;
    struct cell *ci = t->ci;
    struct cell *cj = t->cj;
#ifdef WITH_MPI
    const int ci_nodeID = ci->nodeID;
    const int cj_nodeID = (cj != NULL) ? cj->nodeID : -1;
#else
    const int ci_nodeID = nodeID;
    const int cj_nodeID = nodeID;
#endif

    const int ci_active = cell_is_rt_active(ci, e);
    const int cj_active = ((cj != NULL) && cell_is_rt_active(cj, e));

    if ((ci_active && ci_nodeID == nodeID) ||
        (cj_active && cj_nodeID == nodeID)) {
      scheduler_activate(s, t);

      if (t->type == task_type_pair) {

        /* Activate transport_out for each cell that is part of
         * a pair task as to not miss any dependencies */
        if (ci_nodeID == nodeID)
          scheduler_activate(s, ci->hydro.super->rt.rt_transport_out);
        if (cj_nodeID == nodeID)
          scheduler_activate(s, cj->hydro.super->rt.rt_transport_out);
      }
    }
  }

  /* Unskip all the other task types */
  if (cell_is_rt_active(c, e)) {
    if (c->nodeID == nodeID) {
      if (c->rt.rt_in != NULL) scheduler_activate(s, c->rt.rt_in);
      if (c->rt.rt_ghost1 != NULL) scheduler_activate(s, c->rt.rt_ghost1);
      if (c->rt.rt_ghost2 != NULL) scheduler_activate(s, c->rt.rt_ghost2);
      if (c->rt.rt_transport_out != NULL)
        scheduler_activate(s, c->rt.rt_transport_out);
      if (c->rt.rt_tchem != NULL) scheduler_activate(s, c->rt.rt_tchem);
      if (c->rt.rt_out != NULL) scheduler_activate(s, c->rt.rt_out);
    } else {
#if defined(MPI_SYMMETRIC_FORCE_INTERACTION_RT) && defined(WITH_MPI)
      /* Additionally unskip force interactions between inactive local cell and
       * active remote cell. (The cell unskip will only be called for active
       * cells, so, we have to do this now, from the active remote cell). */
      for (struct link *l = c->rt.rt_transport; l != NULL; l = l->next) {
        struct task *t = l->t;
        if (t->type != task_type_pair) continue;

        struct cell *ci = l->t->ci;
        struct cell *cj = l->t->cj;

        const int ci_active = cell_is_rt_active(ci, e);
        const int cj_active = cell_is_rt_active(cj, e);
        const int ci_nodeID = ci->nodeID;
        const int cj_nodeID = cj->nodeID;
        if ((!ci_active && ci_nodeID == nodeID && cj_active &&
             cj_nodeID != nodeID) ||
            (!cj_active && cj_nodeID == nodeID && ci_active &&
             ci_nodeID != nodeID)) {
          scheduler_activate(s, l->t);

          if (!sub_cycle) {

            /* Store current values of dx_max and h_max. */
            if (t->type == task_type_pair) {
              cell_activate_subcell_rt_tasks(ci, cj, s, sub_cycle);
            }
          }
        }
      }
#endif
    }

    /* The rt_advance_cell_time tasks also run on foreign cells */
    if (c->super != NULL && c->super->rt.rt_advance_cell_time != NULL) {
      scheduler_activate(s, c->super->rt.rt_advance_cell_time);
    }
    if (sub_cycle) {
      /* The rt_collect_times tasks replace the timestep_collect tasks
       * during sub-cycles, so we only activate it when sub-cycling. */
      if (c->top->rt.rt_collect_times != NULL)
        scheduler_activate(s, c->top->rt.rt_collect_times);
    } else {
      /* Otherwise, make sure timestep_collect and timestep is active. */
      if (c->top->timestep_collect != NULL)
        scheduler_activate(s, c->top->timestep_collect);
    }
  }

  return rebuild;
}
