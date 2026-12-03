/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2012 Pedro Gonnet (pedro.gonnet@durham.ac.uk)
 *                    Matthieu Schaller (schaller@strw.leidenuniv.nl)
 *               2015 Peter W. Draper (p.w.draper@durham.ac.uk)
 *               2016 John A. Regan (john.a.regan@durham.ac.uk)
 *                    Tom Theuns (tom.theuns@durham.ac.uk)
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
#ifndef SWIFT_CELL_H
#define SWIFT_CELL_H

/* Config parameters. */
#include <config.h>

/* Includes. */
#include <float.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* Local includes. */
#include "align.h"
#include "atomic.h"
#include "cell_black_holes.h"
#include "cell_grav.h"
#include "cell_grid.h"
#include "cell_hydro.h"
#include "cell_rt.h"
#include "cell_sinks.h"
#include "cell_stars.h"
#include "ghost_stats.h"
#include "kernel_hydro.h"
#include "multipole_struct.h"
#include "part.h"
#include "periodic.h"
#include "sort_part.h"
#include "space.h"
#include "task.h"
#include "timeline.h"
#include "zoom_region/zoom.h"

/* Avoid cyclic inclusions */
struct engine;
struct scheduler;
struct replication_list;
struct threadpool;
struct cell_grav_unskip_list;

/* Max tag size set to 2^29 to take into account some MPI implementations
 * that use 2^31 as the upper bound on MPI tags, lowered by a factor of 4
 * to be on the safe side.
 * This is only a starting point: engine_config() lowers cell_max_tag to
 * MPI_TAG_UB when the MPI implementation reports it. */
#define cell_max_tag_default (1 << 29)

#define cell_align 128

/* Global variables. */
extern int cell_next_tag;
extern int cell_max_tag;

/*! Counter for cell IDs (when exceeding max values for uniqueness) */
#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
extern unsigned long long last_cell_id;
extern unsigned long long last_leaf_cell_id;
#endif

/* Struct to temporarily buffer the particle locations and bin id. */
struct cell_buff {
  double x[3];
  int ind;
} SWIFT_STRUCT_ALIGN;

/* Mini struct to link cells to tasks. Used as a linked list. */
struct link {

  /* The task pointer. */
  struct task *t;

  /* The next pointer. */
  struct link *next;
};

/* Holds the pairs of progeny for each sid. */
struct cell_split_pair {
  int count;
  struct {
    int pid;
    int pjd;
    int sid;
  } pairs[16];
};
extern struct cell_split_pair cell_split_pairs[13];

/**
 * @brief Names of the cell types.
 */
extern const char *cellID_names[];

/**
 * @brief Names of the cell sub-types.
 */
extern const char *subcellID_names[];

/**
 * @brief What type of top level cell is this cell?
 *
 * All cells are cell_type_regular when running a periodic box. The other types
 * are never used in a periodic box and conversely, cell_type_regular cells are
 * never used when running with a zoom region.
 *
 * When running with a zoom region:
 *
 * - Background cells are low resolution cells covering the majority of
 *   the volume. The zoom region fills a number of these cells in the centre
 *   of the volume.
 * - Zoom cells are the high resolution cells that cover the zoom region.
 */
enum cell_types {
  cell_type_regular, /* A standard top level cell (for non-zoom boxes). */
  cell_type_zoom,    /* A zoom cell (only applicable for zooms). */
  cell_type_bkg,     /* A background cell (only applicable for zooms). */
} __attribute__((__packed__));

/**
 * @brief What subtype of top level cell is this cell?
 *
 * When running a periodic box, cells can only have regular_sub type.
 *
 * When running with a zoom region:
 *
 * - Zoom cells can only be cell_subtype_regular.
 * - Background cells can be neighbours if they are within the gravity
 *   criterion of the zoom region or void cells if they contain the zoom
 *   region. Otherwise, they are cell_subtype_regular.
 *
 * All cell types serve a function but only cell_subtype_neighbour and
 * cell_subtype_regular can get tasks.
 *
 * Void cells do not contain any pointers to particles but carry multipoles and
 * particle counts based on the nested zoom cells.
 *
 * Empty cells do not contain anything, they should not feature in any
 * calculation and only exist to ensure the cell grids are maintained.
 */
enum cell_subtypes {
  cell_subtype_regular,   /* A normal cell. */
  cell_subtype_neighbour, /* A cell within the gravity criterion of the zoom
                             region. */
  cell_subtype_void,      /* A cell containing the zoom region (void cell). */
} __attribute__((__packed__));

/**
 * @brief Packed cell for information correct at rebuild time.
 *
 * Contains all the information for a tree walk in a non-local cell.
 */
struct pcell {

  /*! Hydro variables */
  struct {

    /*! Number of #part in this cell. */
    int count;

    /*! Maximal smoothing length. */
    float h_max;

    /*! Minimal integer end-of-timestep in this cell for hydro tasks */
    integertime_t ti_end_min;

    /*! Maximal integer beginning-of-timestep in this cell for hydro tasks */
    integertime_t ti_beg_max;

    /*! Integer time of the last drift of the #part in this cell */
    integertime_t ti_old_part;

  } hydro;

  /*! Gravity variables */
  struct {

    /*! This cell's gravity-related tensors */
    struct multipole m_pole;

    /*! Centre of mass. */
    double CoM[3];

    /*! Centre of mass at rebuild time. */
    double CoM_rebuild[3];

    /*! Upper limit of the CoM<->gpart distance. */
    double r_max;

    /*! Upper limit of the CoM<->gpart distance at last rebuild. */
    double r_max_rebuild;

    /*! Upper limit of the CoM<->gpart distance along each axis */
    float dx_max[3];

    /*! Minimal integer end-of-timestep in this cell for gravity tasks */
    integertime_t ti_end_min;

    /*! Maximal integer beginning-of-timestep in this cell for gravity tasks */
    integertime_t ti_beg_max;

    /*! Integer time of the last drift of the #gpart in this cell */
    integertime_t ti_old_part;

    /*! Integer time of the last drift of the #multipole in this cell */
    integertime_t ti_old_multipole;

    /*! Number of #gpart in this cell. */
    int count;

  } grav;

  /*! Stars variables */
  struct {

    /*! Number of #spart in this cell. */
    int count;

    /*! Maximal smoothing length. */
    float h_max;

    /*! Maximal HII search length / gamma_k. */
    float h_hii_max;

    /*! Minimal integer end-of-timestep in this cell for stars tasks */
    integertime_t ti_end_min;

    /*! Integer time of the last drift of the #spart in this cell */
    integertime_t ti_old_part;

  } stars;

  /*! Black hole variables */
  struct {

    /*! Number of #spart in this cell. */
    int count;

    /*! Maximal smoothing length. */
    float h_max;

    /*! Minimal integer end-of-timestep in this cell for black hole tasks */
    integertime_t ti_end_min;

    /*! Integer time of the last drift of the #spart in this cell */
    integertime_t ti_old_part;

  } black_holes;

  /*! Sink variables */
  struct {

    /*! Number of #sink in this cell. */
    int count;

    /*! Maximal cut off radius. */
    float h_max;

    /*! Minimal integer end-of-timestep in this cell for sinks tasks */
    integertime_t ti_end_min;

    /*! Integer time of the last drift of the #sink in this cell */
    integertime_t ti_old_part;

  } sinks;

  /*! Grid variables */
  struct {
    /*! self complete flag */
    enum grid_completeness self_completeness;
  } grid;

  /*! RT variables */
  struct {

    /*! Minimal integer end-of-timestep in this cell for RT tasks */
    integertime_t ti_rt_end_min;

    /*! smallest RT time-step size in this cell */
    integertime_t ti_rt_min_step_size;

  } rt;

  /*! Maximal depth in that part of the tree */
  int maxdepth;

  /*! Relative indices of the cell's progeny. */
  int progeny[8];

  /*! Cell type. */
  enum cell_types type;

  /*! Cell sub-type. */
  enum cell_subtypes subtype;

#ifdef SWIFT_DEBUG_CHECKS
  /* Cell ID (for debugging) */
  unsigned long long cellID;
#endif

} SWIFT_STRUCT_ALIGN;

/**
 * @brief Cell information at the end of a time-step.
 *
 * The time-steps and the displacements are grouped such that the structure
 * carries no padding between its members. We only include what is needed
 * based on the models we compiled with.
 */
struct pcell_step {

  /*! Minimal integer end-of-timestep in this cell, per particle type */
  struct {
#ifndef NONE_SPH
    integertime_t hydro;
#endif
    integertime_t grav;
#ifndef STARS_NONE
    integertime_t stars;
#endif
#ifndef BLACK_HOLES_NONE
    integertime_t black_holes;
#endif
#ifndef SINK_NONE
    integertime_t sinks;
#endif
  } ti_end_min;

#ifndef RT_NONE
  struct {

    /*! Minimal integer end-of-timestep in this cell (rt) */
    integertime_t ti_rt_end_min;

    /*! smallest RT time-step size in this cell */
    integertime_t ti_rt_min_step_size;

  } rt;
#endif

#if !defined(NONE_SPH) || !defined(STARS_NONE) || \
    !defined(BLACK_HOLES_NONE) || !defined(SINK_NONE)
  /*! Maximal distance any particle has travelled since last rebuild, per
   * particle type */
  struct {
#ifndef NONE_SPH
    float hydro;
#endif
#ifndef STARS_NONE
    float stars;
#endif
#ifndef BLACK_HOLES_NONE
    float black_holes;
#endif
#ifndef SINK_NONE
    float sinks;
#endif
  } dx_max_part;
#endif
};

/**
 * @brief Cell information to propagate the new counts of star particles (star
 * variables).
 *
 * Note: This struct is used for star_formation and star_formation_sink.
 */
struct pcell_sf_stars {

  /* Distance by which the stars pointer has moved since the last rebuild */
  ptrdiff_t delta_from_rebuild;

  /* Number of particles in the cell */
  int count;

  /*! Maximum part movement in this cell since last construction. */
  float dx_max_part;
};

/**
 * @brief Cell information to propagate the new counts of star particles (grav
 * variables).
 *
 * Note: This struct is used for sink_formation, star_formation and
 * star_formation_sink.
 */
struct pcell_sf_grav {

  /* Distance by which the gpart pointer has moved since the last rebuild */
  ptrdiff_t delta_from_rebuild;

  /* Number of particles in the cell */
  int count;
};

/**
 * @brief Cell information to propagate the new counts of sink particles (sink
 * variables).
 */
struct pcell_sink_formation_sinks {

  /* Distance by which the sink pointer has moved since the last rebuild */
  ptrdiff_t delta_from_rebuild;

  /* Number of particles in the cell */
  int count;

  /*! Maximum part movement in this cell since last construction. */
  float dx_max_part;
};

/**
 * @brief Bitmasks for the cell flags. Beware when adding flags that you don't
 * exceed the size of the flags variable in the struct cell.
 */
enum cell_flags {
  cell_flag_split = (1UL << 0),
  cell_flag_do_hydro_drift = (1UL << 1),
  cell_flag_do_hydro_sub_drift = (1UL << 2),
  cell_flag_do_hydro_sub_sort = (1UL << 3),
  cell_flag_do_hydro_limiter = (1UL << 4),
  cell_flag_do_hydro_sub_limiter = (1UL << 5),
  cell_flag_do_grav_drift = (1UL << 6),
  cell_flag_do_grav_sub_drift = (1UL << 7),
  cell_flag_do_stars_sub_sort = (1UL << 8),
  cell_flag_do_stars_drift = (1UL << 9),
  cell_flag_do_stars_sub_drift = (1UL << 10),
  cell_flag_do_bh_drift = (1UL << 11),
  cell_flag_do_bh_sub_drift = (1UL << 12),
  cell_flag_do_sink_drift = (1UL << 13),
  cell_flag_do_sink_sub_drift = (1UL << 14),
  cell_flag_do_stars_resort = (1UL << 15),
  cell_flag_has_tasks = (1UL << 16),
  cell_flag_do_hydro_sync = (1UL << 17),
  cell_flag_do_hydro_sub_sync = (1UL << 18),
  cell_flag_unskip_self_grav_processed = (1UL << 19),
  cell_flag_unskip_pair_grav_processed = (1UL << 20),
  cell_flag_skip_rt_sort = (1UL << 21),     /* skip rt_sort after a RT recv? */
  cell_flag_do_rt_sub_sort = (1UL << 22),   /* same as hydro_sub_sort for RT */
  cell_flag_rt_requests_sort = (1UL << 23), /* was this sort requested by RT? */
  cell_flag_hydro_task_attached = (1UL << 24), /* a density task rests here */
  cell_flag_at_or_below_hydro_attach = (1UL << 25) /* self/ancestor attached */
};

/**
 * @brief Cell within the tree structure.
 *
 * Contains particles, links to tasks, a multipole object and counters.
 */
struct cell {

  /*! The cell location on the grid (corner nearest to the origin). */
  double loc[3];

  /*! The cell dimensions. */
  double width[3];

  /*! Pointers to the next level of cells. */
  struct cell *progeny[8];

  union {

    /*! Linking pointer for "memory management". */
    struct cell *next;

    /*! Parent cell. */
    struct cell *parent;
  };

  /*! Pointer to the top-level cell in a hierarchy */
  struct cell *top;

  /*! Super cell, i.e. the highest-level parent cell with *any* task */
  struct cell *super;

  /*! The direct void cell parent of a zoom cell. Only used if running with
   * a zoom region. */
  struct cell *void_parent;

  /*! The void cell super (if this cell is nested below void cells).
   * Only set for zoom cells that have void cells above them with active
   * gravity. Used during gravity down-pass to check if void level has active
   * tasks. Only used if running with a zoom region. */
  struct cell *void_super;

  /*! (Only applicable to void cells) Flag for whether this void cell has
   * real, non-empty, local zoom cells nested within it. Certain geometries
   * or totally foreign progeny can lead to this being false and we need
   * to be able to know this at a glance. */
  int contains_zoom_cells;

  /*! Cell flags bit-mask. */
  volatile uint32_t flags;

  /*! Hydro variables */
  struct cell_hydro hydro;

  /*! Grav variables */
  struct cell_grav grav;

  /*! Stars variables */
  struct cell_stars stars;

  /*! Black hole variables */
  struct cell_black_holes black_holes;

  /*! Sink particles variables */
  struct cell_sinks sinks;

  /*! The grid variables */
  struct cell_grid grid;

  /*! Radiative transfer variables */
  struct cell_rt rt;

#ifdef WITH_MPI
  /*! MPI variables */
  struct {

    /* Single list of all send tasks associated with this cell.
     *
     * Kept apart from recv: the HII report-back channel
     * (task_subtype_part_hii_tag/part_hii_state) is bidirectional per cell
     * on both sides of a boundary radiation pair. A foreign cell holds a
     * normal recv_xv/rho and its own send_part_hii_tag; the local owner
     * cell holds a normal send_xv/rho and a recv_part_hii_tag. */
    struct link *send;

    /* Single list of all recv tasks associated with this cell. See the
     * send field's comment for why it is a separate list. */
    struct link *recv;

    union {
      /* Single list of all pack tasks associated with this cell. */
      struct link *pack;

      /* Single list of all unpack tasks associated with this cell. */
      struct link *unpack;
    };

    /*! Bit mask of the proxies this cell is registered with. */
    unsigned long long int sendto;

    /*! Pointer to this cell's packed representation. */
    struct pcell *pcell;

    /*! Size of the packed representation */
    int pcell_size;

    /*! MPI tag associated with this cell */
    int tag;

  } mpi;
#endif

  /*! The first kick task */
  struct task *kick1;

  /*! The second kick task */
  struct task *kick2;

  /*! The task to compute time-steps */
  struct task *timestep;

  /*! The task to limit the time-step of inactive particles */
  struct task *timestep_limiter;

  /*! The task to synchronize the time-step of inactive particles hit by
   * feedback */
  struct task *timestep_sync;

  /*! The task to recursively collect time-steps */
  struct task *timestep_collect;

#ifdef WITH_CSDS
  /*! The csds task */
  struct task *csds;
#endif

  /*! Minimum dimension, i.e. smallest edge of this cell (min(width)). */
  float dmin;

  /*! When walking the tree and running loops at different level, this is
   * the minimal h that can be processed at this level */
  float h_min_allowed;

  /*! When walking the tree and running loops at different level, this is
   * the maximal h that can be processed at this level */
  float h_max_allowed;

  /*! ID of the previous owner, e.g. runner. */
  short int owner;

  /*! ID of a threadpool thread that maybe associated with this cell. */
  short int tpid;

  /*! ID of the node this cell lives on. */
  int nodeID;

  /*! The depth of this cell in the tree. */
  char depth;

  /*! Is this cell split ? */
  char split;

  /*! The maximal depth of this cell and its progenies */
  char maxdepth;

  /*! What type of cell is this? */
  enum cell_types type;

  /*! What subtype of cell is this? */
  enum cell_subtypes subtype;

#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
  /* Cell ID (for debugging) */
  long long cellID;
#endif

#ifdef SWIFT_DEBUG_CHECKS

  /*! Number of tasks that are associated with this cell. */
  short int nr_tasks;

  /*! The list of tasks that have been executed on this cell */
  char tasks_executed[task_type_count];

  /*! The list of sub-tasks that have been executed on this cell */
  char subtasks_executed[task_type_count];

  /*! Flag set to 1 when this cell has been reached during task splitting */
  int reached_in_task_split;
#endif

  struct ghost_stats ghost_statistics;

} SWIFT_STRUCT_ALIGN;

/* Convert cell location to ID. */
#define cell_getid(cdim, i, j, k) \
  ((int)(k) + (cdim)[2] * ((int)(j) + (cdim)[1] * (int)(i)))

/**
 * @brief Set the given flag for the given cell.
 */
__attribute__((always_inline)) INLINE static void cell_set_flag(
    struct cell *c, const uint32_t flag) {
  atomic_or(&c->flags, flag);
}

/**
 * @brief Clear the given flag for the given cell.
 */
__attribute__((always_inline)) INLINE static void cell_clear_flag(
    struct cell *c, const uint32_t flag) {
  atomic_and(&c->flags, ~flag);
}

/**
 * @brief  Get the given flag for the given cell.
 */
__attribute__((always_inline)) INLINE static int cell_get_flag(
    const struct cell *c, const uint32_t flag) {
  return (c->flags & flag) > 0;
}

/* Function prototypes. */
void cell_split(struct cell *c, ptrdiff_t parts_offset, ptrdiff_t sparts_offset,
                ptrdiff_t bparts_offset, ptrdiff_t sinks_offset,
                struct cell_buff *buff, struct cell_buff *sbuff,
                struct cell_buff *bbuff, struct cell_buff *gbuff,
                struct cell_buff *sinkbuff);
void cell_sanitize(struct cell *c, int treated);
int cell_locktree(struct cell *c);
void cell_unlocktree(struct cell *c);
int cell_glocktree(struct cell *c);
void cell_gunlocktree(struct cell *c);
int cell_mlocktree(struct cell *c);
void cell_munlocktree(struct cell *c);
int cell_slocktree(struct cell *c, const int split_task);
void cell_sunlocktree(struct cell *c, const int split_task);
int cell_sink_locktree(struct cell *c);
void cell_sink_unlocktree(struct cell *c);
int cell_blocktree(struct cell *c);
void cell_bunlocktree(struct cell *c);
int cell_pack(struct cell *c, struct pcell *pc, const int with_gravity);
int cell_unpack(struct pcell *pc, struct cell *c, struct space *s,
                const int with_gravity);
void cell_pack_part_swallow(const struct cell *c,
                            struct black_holes_part_data *data);
void cell_unpack_part_swallow(struct cell *c,
                              const struct black_holes_part_data *data);
void cell_pack_bpart_swallow(const struct cell *c,
                             struct black_holes_bpart_data *data);
void cell_unpack_bpart_swallow(struct cell *c,
                               const struct black_holes_bpart_data *data);
void cell_pack_part_hii_tag(struct cell *c, struct hii_tag_report *data);
void cell_unpack_part_hii_tag(struct cell *c, const struct hii_tag_report *data,
                              long long *collision_count,
                              double *forfeited_budget);
void cell_pack_part_hii_state(const struct cell *c,
                              struct hii_state_update *data);
void cell_unpack_part_hii_state(struct cell *c,
                                const struct hii_state_update *data);
int cell_pack_hydro_attach(const struct cell *c, int *flags);
int cell_unpack_hydro_attach(const int *flags, struct cell *c);
void cell_pack_sink_gas_swallow(const struct cell *c,
                                struct sink_part_data *data);
void cell_unpack_sink_gas_swallow(struct cell *c,
                                  const struct sink_part_data *data);
void cell_pack_sink_swallow(const struct cell *c, struct sink_sink_data *data);
void cell_unpack_sink_swallow(struct cell *c,
                              const struct sink_sink_data *data);
int cell_pack_tags(const struct cell *c, int *tags);
int cell_unpack_tags(const int *tags, struct cell *c);
int cell_pack_grid_extra(const struct cell *c,
                         enum grid_construction_level *info);
int cell_unpack_grid_extra(const enum grid_construction_level *info,
                           struct cell *c, struct cell *construction_level);
int cell_pack_end_step(const struct cell *c, struct pcell_step *pcell);
int cell_unpack_end_step(struct cell *c, const struct pcell_step *pcell);
void cell_pack_timebin(const struct cell *const c, timebin_t *const t);
void cell_unpack_timebin(struct cell *const c, timebin_t *const t);
void cell_pack_gpart(const struct cell *const c, struct gpart_foreign *const b);
void cell_pack_fof_gpart(const struct cell *const c,
                         struct gpart_fof_foreign *const b);
int cell_pack_multipoles(struct cell *c, struct gravity_tensors *m);
int cell_unpack_multipoles(struct cell *c, struct gravity_tensors *m);
int cell_pack_sf_counts(struct cell *c, struct pcell_sf_stars *pcell);
int cell_unpack_sf_counts(struct cell *c, struct pcell_sf_stars *pcell);
int cell_pack_grav_counts(struct cell *c, struct pcell_sf_grav *pcell);
int cell_unpack_grav_counts(struct cell *c, struct pcell_sf_grav *pcell);
#ifdef SWIFT_DEBUG_CHECKS
void cell_debug_stamp_grav_counts_recv(struct cell *c,
                                       integertime_t ti_current);
void cell_debug_stamp_sf_counts_recv(struct cell *c, integertime_t ti_current);
#endif
int cell_pack_sink_formation_counts(struct cell *c,
                                    struct pcell_sink_formation_sinks *pcell);
int cell_unpack_sink_formation_counts(struct cell *c,
                                      struct pcell_sink_formation_sinks *pcell);
int cell_get_tree_size(struct cell *c);
int cell_link_parts(struct cell *c, struct part *parts);
int cell_link_gparts(struct cell *c, struct gpart_foreign *gparts);
int cell_link_sparts(struct cell *c, struct spart *sparts);
int cell_link_bparts(struct cell *c, struct bpart *bparts);
int cell_link_sinks(struct cell *c, struct sink *sinks);
int cell_link_foreign_parts(struct cell *c, struct part *parts);
int cell_link_foreign_gparts(struct cell *c, struct gpart_foreign *gparts);
int cell_link_foreign_fof_gparts(struct cell *c,
                                 struct gpart_fof_foreign *gparts);
int cell_relink_foreign_gparts(struct cell *c, struct gpart_foreign *gparts);
void cell_unlink_foreign_particles(struct cell *c);
int cell_count_parts_for_tasks(const struct cell *c);
int cell_count_gparts_for_tasks(const struct cell *c);
void cell_clean_links(struct cell *c, void *data);
void cell_make_multipoles(struct cell *c, integertime_t ti_current,
                          const struct gravity_props *const grav_props);
void cell_check_multipole(struct cell *c,
                          const struct gravity_props *const grav_props);
void cell_check_foreign_multipole(const struct cell *c);
void cell_clean(struct cell *c);
void cell_check_part_drift_point(struct cell *c, void *data);
void cell_check_hydro_dx_outside_max(const struct cell *c);
void cell_check_stars_dx_outside_max(const struct cell *c);
void cell_check_black_holes_dx_outside_max(const struct cell *c);
void cell_check_gpart_drift_point(struct cell *c, void *data);
void cell_check_spart_drift_point(struct cell *c, void *data);
void cell_check_bpart_drift_point(struct cell *c, void *data);
void cell_check_sink_drift_point(struct cell *c, void *data);
void cell_check_multipole_drift_point(struct cell *c, void *data);
void cell_reset_task_counters(struct cell *c);
int cell_unskip_hydro_tasks(struct cell *c, struct scheduler *s);
int cell_unskip_stars_tasks(struct cell *c, struct scheduler *s,
                            const int with_star_formation,
                            const int with_star_formation_sink);
int cell_unskip_radiation_tasks(struct cell *c, struct scheduler *s,
                                const int with_star_formation,
                                const int with_star_formation_sink);
int cell_unskip_sinks_tasks(struct cell *c, struct scheduler *s);
int cell_unskip_rt_tasks(struct cell *c, struct scheduler *s,
                         const int sub_cycle);
int cell_unskip_black_holes_tasks(struct cell *c, struct scheduler *s);
int cell_unskip_gravity_tasks(struct cell *c, struct scheduler *s);
void cell_drift_part(struct cell *c, const struct engine *e, int force,
                     const int init_particles,
                     struct replication_list *replication_list_in);
void cell_drift_gpart(struct cell *c, const struct engine *e, int force,
                      const int init_particles,
                      struct replication_list *replication_list);
void cell_drift_spart(struct cell *c, const struct engine *e, int force,
                      const int init_particles,
                      struct replication_list *replication_list);
void cell_drift_sink(struct cell *c, const struct engine *e,
                     const int init_particles, int force);
void cell_drift_bpart(struct cell *c, const struct engine *e, int force,
                      const int init_particles,
                      struct replication_list *replication_list);
void cell_drift_multipole(struct cell *c, const struct engine *e);
void cell_drift_multipole_if_needed(struct cell *c, const struct engine *e);
void cell_drift_all_multipoles(struct cell *c, const struct engine *e);
void cell_init_part(struct cell *c, const struct engine *e);
void cell_init_gpart(struct cell *c, const struct engine *e);
void cell_init_spart(struct cell *c, const struct engine *e);
void cell_init_bpart(struct cell *c, const struct engine *e);
void cell_init_sink(struct cell *c, const struct engine *e);
void cell_check_timesteps(const struct cell *c, const integertime_t ti_current,
                          const timebin_t max_bin);
void cell_store_pre_drift_values(struct cell *c);
void cell_set_star_resort_flag(struct cell *c);
void cell_activate_star_formation_tasks(struct cell *c, struct scheduler *s,
                                        const int with_feedback);
void cell_activate_star_formation_sink_tasks(struct cell *c,
                                             struct scheduler *s,
                                             const int with_feedback);
void cell_activate_sink_formation_tasks(struct cell *c, struct scheduler *s);
void cell_activate_subcell_hydro_tasks(struct cell *ci, struct cell *cj,
                                       struct scheduler *s,
                                       const int with_timestep_limiter);
int cell_activate_subcell_grav_tasks(struct cell *ci, struct cell *cj,
                                     struct scheduler *s);
struct cell_grav_unskip_list *cell_grav_unskip_list_new(void);
void cell_grav_unskip_list_free(struct cell_grav_unskip_list *list);
void cell_grav_unskip_list_reserve(struct space *s);
void cell_clear_grav_unskip_flags(struct space *s, struct threadpool *tp);
void cell_activate_subcell_stars_tasks(struct cell *ci, struct cell *cj,
                                       struct scheduler *s,
                                       const int with_star_formation,
                                       const int with_star_formation_sink,
                                       const int with_timestep_sync);
void cell_activate_subcell_sinks_tasks(struct cell *ci, struct cell *cj,
                                       struct scheduler *s,
                                       const int with_timestep_sync);
void cell_activate_subcell_hydro_aperture_sink_formation_tasks(
    struct cell *ci, struct cell *cj, struct scheduler *s, const float r_cut);
void cell_activate_subcell_hydro_sink_aperture_sink_formation_tasks(
    struct cell *ci, struct cell *cj, struct scheduler *s, const float r_cut);
void cell_activate_subcell_black_holes_tasks(struct cell *ci, struct cell *cj,
                                             struct scheduler *s,
                                             const int with_timestep_sync);
void cell_activate_subcell_external_grav_tasks(struct cell *ci,
                                               struct scheduler *s);
void cell_activate_subcell_rt_tasks(struct cell *ci, struct cell *cj,
                                    struct scheduler *s, const int sub_cycle);
void cell_set_no_rt_sort_flag_up(struct cell *c);
void cell_activate_super_spart_drifts(struct cell *c, struct scheduler *s);
void cell_activate_super_sink_drifts(struct cell *c, struct scheduler *s);
void cell_activate_drift_part(struct cell *c, struct scheduler *s);
void cell_activate_drift_gpart(struct cell *c, struct scheduler *s);
void cell_activate_drift_spart(struct cell *c, struct scheduler *s);
void cell_activate_drift_sink(struct cell *c, struct scheduler *s);
void cell_activate_drift_bpart(struct cell *c, struct scheduler *s);
void cell_activate_sync_part(struct cell *c, struct scheduler *s);
void cell_activate_rt_sorts(struct cell *c, int sid, struct scheduler *s);
void cell_activate_hydro_sorts(struct cell *c, int sid, struct scheduler *s);
void cell_activate_stars_sorts(struct cell *c, int sid, struct scheduler *s);
void cell_activate_limiter(struct cell *c, struct scheduler *s);
void cell_clear_drift_flags(struct cell *c, void *data);
void cell_clear_limiter_flags(struct cell *c, void *data);
void cell_set_super_mapper(void *map_data, int num_elements, void *extra_data);
void cell_grid_update_self_completeness(struct cell *c, int force);
void cell_set_grid_completeness_mapper(void *map_data, int num_elements,
                                       void *extra_data);
void cell_set_grid_construction_level_mapper(void *map_data, int num_elements,
                                             void *extra_data);
void cell_grid_set_self_completeness_mapper(void *map_data, int num_elements,
                                            void *extra_data);
void cell_check_spart_pos(const struct cell *c,
                          const struct spart *global_sparts);
void cell_check_sort_flags(const struct cell *c);
void cell_clear_stars_sort_flags(struct cell *c, const int unused_flags);
void cell_clear_hydro_sort_flags(struct cell *c, const int unused_flags);
int cell_has_tasks(struct cell *c);
void cell_map_hydro_supers(struct cell *c,
                           void (*fun)(struct cell *super, void *data),
                           void *data);
void cell_remove_part(const struct engine *e, struct cell *c, struct part *p,
                      struct xpart *xp);
void cell_remove_gpart(const struct engine *e, struct cell *c,
                       struct gpart *gp);
void cell_remove_spart(const struct engine *e, struct cell *c,
                       struct spart *sp);
void cell_remove_sink(const struct engine *e, struct cell *c,
                      struct sink *sink);
void cell_remove_bpart(const struct engine *e, struct cell *c,
                       struct bpart *bp);
struct spart *cell_add_spart(struct engine *e, struct cell *c);
struct gpart *cell_add_gpart(struct engine *e, struct cell *c);
struct spart *cell_spawn_new_spart_from_part(struct engine *e, struct cell *c,
                                             const struct part *p,
                                             const struct xpart *xp);
struct spart *cell_spawn_new_spart_from_sink(struct engine *e, struct cell *c,
                                             const struct sink *s);
struct gpart *cell_convert_part_to_gpart(const struct engine *e, struct cell *c,
                                         struct part *p, struct xpart *xp);
struct gpart *cell_convert_spart_to_gpart(const struct engine *e,
                                          struct cell *c, struct spart *sp);
struct gpart *cell_convert_bpart_to_gpart(const struct engine *e,
                                          struct cell *c, struct bpart *bp);
struct spart *cell_convert_part_to_spart(struct engine *e, struct cell *c,
                                         struct part *p, struct xpart *xp);
struct sink *cell_convert_part_to_sink(struct engine *e, struct cell *c,
                                       struct part *p, struct xpart *xp);
void cell_reorder_extra_parts(struct cell *c, const ptrdiff_t parts_offset);
void cell_reorder_extra_gparts(struct cell *c, struct part *parts,
                               struct spart *sparts, struct sink *sinks,
                               struct bpart *bparts);
void cell_reorder_extra_sparts(struct cell *c, const ptrdiff_t sparts_offset);
void cell_reorder_extra_sinks(struct cell *c, const ptrdiff_t sinks_offset);
int cell_can_use_pair_mm(const struct cell *ci, const struct cell *cj,
                         const struct engine *e, const struct space *s,
                         const int use_rebuild_data, const int is_tree_walk,
                         const int periodic, const int use_mesh);
int cell_can_use_mesh(struct engine *e, const struct cell *ci,
                      const struct cell *cj);
int cell_can_use_mesh_between_rebuilds(struct engine *e, const struct cell *ci,
                                       const struct cell *cj);
int cell_cant_use_mesh_anymore(struct engine *e, const struct cell *ci,
                               const struct cell *cj);
void cell_check_grav_mesh_pairs(struct cell *c, struct engine *e);
void cell_check_grav_mesh_pairs_zoom(struct cell *c, struct engine *e);

/***
 * @brief Get the cell ID of a cell including an offset.
 *
 * NOTE: This function is only used in the zoom code.
 *
 * @param cdim The dimensions of the cell grid.
 * @param offset The offset to add to the cell ID.
 * @param i, j, k The cell ijk coordinates.
 *
 * @return The cell id.
 * */
__attribute__((always_inline)) INLINE int cell_getid_offset(const int cdim[3],
                                                            const int offset,
                                                            const int i,
                                                            const int j,
                                                            const int k) {
  return cell_getid(cdim, i, j, k) + offset;
}

/**
 * @brief For a given location, what TL cell does it belong to in one of the
 * cell grids below the background level?
 *
 * NOTE: This function is only applicable when running with a zoom region.
 *
 * It finds the cell ID in a region below the background level (zoom/buffer)
 * using the lower boundary of the nested region to offset the input coordinates
 * before multiplying by the inverse width of a cell to get the integer cell
 * coordinates.
 *
 * This function is mainly just a convenience wrapper around cell_getid_offset
 * to remove some boilerplate when applying the bounds.
 *
 * @param cdim The cell grid dimensions.
 * @param bounds The edges of this nested region.
 * @param x, y, z Location of particle within buffer or zoom region.
 * @param iwidth The width of a cell in this grid.
 * @param offset The offset of this cell type in cells_top.
 *
 * @return The cell id.
 */
__attribute__((always_inline)) INLINE int cell_getid_below_bkg(
    const int cdim[3], const double bounds[3], const double x, const double y,
    const double z, const double iwidth[3], const int offset) {

  /* Get the cell ijk coordinates in this grid. */
  const int i = (x - bounds[0]) * iwidth[0];
  const int j = (y - bounds[1]) * iwidth[1];
  const int k = (z - bounds[2]) * iwidth[2];

  /* Which zoom TL cell are we in? */
  return cell_getid_offset(cdim, offset, i, j, k);
}

/**
 * @brief For a given particle location, what TL cell does it belong to?
 *
 * Any calls to cell_getid_from_pos will be redirected to this function when
 * running with a zoom region. This function will then identify which level of
 * top level (TL) cell should be returned, either background or zoom.
 *
 * The cell hierarchy is structured with background cells at the top (largest)
 * and zoom cells nested inside void background cell(s).
 *
 * We do this by testing each level from the top down. First we see what
 * background cell the position is in. If it's a void cell, we then get the
 * zoom cell.
 *
 * Cells are not stored in their hierarchy order in s->cells_top. Instead,
 * zoom cells are first, followed by background cells.
 * This is a bit strange but puts the zoom cells as the primary cell type and
 * means we can simplify the code surrounding hydro operations which are
 * isolated to the zoom region.
 *
 * @param s The space.
 * @param x, y, z Location to get the cell ID for.
 *
 * @return The cell id.
 */
__attribute__((always_inline)) INLINE int zoom_cell_getid(const struct space *s,
                                                          const double x,
                                                          const double y,
                                                          const double z) {

  /* Lets get some properties of the zoom region. */
  const struct zoom_region_properties *zoom_props = s->zoom_props;
  const int bkg_cell_offset = zoom_props->bkg_cell_offset;
  const double zoom_lower_bounds[3] = {zoom_props->region_lower_bounds[0],
                                       zoom_props->region_lower_bounds[1],
                                       zoom_props->region_lower_bounds[2]};

  /* Get the background cell ijk coordinates. */
  const int bkg_i = x * s->iwidth[0];
  const int bkg_j = y * s->iwidth[1];
  const int bkg_k = z * s->iwidth[2];

  /* Which background cell is this? */
  int cell_id =
      cell_getid_offset(s->cdim, bkg_cell_offset, bkg_i, bkg_j, bkg_k);

#ifdef SWIFT_DEBUG_CHECKS
  if (cell_id < 0 || cell_id >= s->nr_cells)
    error("cell_id out of range: %i (%f %f %f)", cell_id, x, y, z);
#endif

  /* If this is a void cell we are in the zoom region. */
  if (s->cells_top[cell_id].subtype == cell_subtype_void) {

    /* Which zoom TL cell are we in? */
    return cell_getid_below_bkg(s->zoom_props->cdim, zoom_lower_bounds, x, y, z,
                                s->zoom_props->iwidth,
                                /*offset*/ 0);
  }

#ifdef SWIFT_DEBUG_CHECKS
  /* Make sure we haven't got a void cell here. */
  if (s->cells_top[cell_id].subtype == cell_subtype_void) {
    error("cell_getid_from_pos: got a void cell (%i) at (%f %f %f)", cell_id, x,
          y, z);
  }
#endif

  return cell_id;
}

/**
 * @brief Convert a coordinate to the cell ID containing it.
 *
 * @param s The space.
 * @param x, y, z Coordinates of particle/cell.
 *
 * @return The cell id.
 */
__attribute__((always_inline)) INLINE int cell_getid_from_pos(
    const struct space *s, const double x, const double y, const double z) {

  /* When running with a zoom region we need to account for the nested
   * cell grids, so call the zoom specific version. */
  if (s->with_zoom_region) {

    /* Use the version that accounts for the zoom region */
    return zoom_cell_getid(s, x, y, z);

  } else {

    /* Zoom region isn't enabled so we can use the simple version */
    const int i = x * s->iwidth[0];
    const int j = y * s->iwidth[1];
    const int k = z * s->iwidth[2];
    return cell_getid(s->cdim, i, j, k);
  }
}

/**
 * @brief Is this cell pair at the zoom top level?
 *
 * A zoom top level pair can either be a pair of depth 0 zoom cells, or a
 * depth 0 zoom cell and a neighbour background cell at the zoom cell depth.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param s The #space.
 * @return 1 if both cells are at the zoom top level, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int cell_pair_is_zoom_tl(
    const struct cell *restrict ci, const struct cell *restrict cj,
    const struct space *restrict s) {

  /* Are the cells zoom top level cells? */
  int ci_is_zoom_tl = (ci->type == cell_type_zoom && ci->depth == 0);
  int cj_is_zoom_tl = (cj->type == cell_type_zoom && cj->depth == 0);

  /* Are the cells neighbour background cells at the zoom cell depth? */
  int ci_is_neighbour_at_zoom_depth =
      (ci->subtype == cell_subtype_neighbour &&
       ci->depth == s->zoom_props->zoom_cell_depth);
  int cj_is_neighbour_at_zoom_depth =
      (cj->subtype == cell_subtype_neighbour &&
       cj->depth == s->zoom_props->zoom_cell_depth);

  /* If both cells are type zoom and have depth 0 then by definition they are
   * zoom top level cells. */
  if (ci_is_zoom_tl && cj_is_zoom_tl) {
    return 1;
  }

  /* If one cell is zoom type and at depth 0, and the other is a background
   * neighbour cell at the zoom top level cell depth then we also have a zoom
   * top level pair. */
  if ((ci_is_zoom_tl && cj_is_neighbour_at_zoom_depth) ||
      (cj_is_zoom_tl && ci_is_neighbour_at_zoom_depth)) {
    return 1;
  }

  return 0;
}

/**
 * @brief Does a #cell contain no particle at all.
 *
 * @param c The #cell.
 */
/**
 * @brief Is a cell empty based on particle counts alone?
 *
 * Returns 1 if the cell contains no particles of any kind.
 *
 * @param c The #cell.
 * @return 1 if all particle counts are zero, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int cell_is_empty_counts(
    const struct cell *c) {

  return c->hydro.count == 0 && c->grav.count == 0 && c->stars.count == 0 &&
         c->black_holes.count == 0 && c->sinks.count == 0;
}

/**
 * @brief Is a cell empty based on multipole mass?
 *
 * Returns 1 if the cell has no multipole mass. In MPI runs, this works for
 * both local and foreign cells as every rank gets a copy of the multipoles.
 *
 * @param c The #cell.
 * @return 1 if the cell has no multipole mass, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int cell_is_empty_mpole(
    const struct cell *c) {

  return c->grav.multipole == NULL || c->grav.multipole->m_pole.M_000 <= 0.f;
}

/**
 * @brief Is a cell empty?
 *
 * Returns 1 if the cell has neither particles nor multipole mass.
 *
 * @param c The #cell.
 * @return 1 if the cell is empty, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int cell_is_empty(
    const struct cell *c) {

  return cell_is_empty_counts(c) && cell_is_empty_mpole(c);
}

/**
 * @brief Is a cell split, or a void cell (which has progeny but split=0)?
 *
 * Void cells only appears in zoom simulations and only take part in gravity
 * calculations. As such this function should be avoided outside these
 * contexts.
 *
 * Void cells sit at the zoom-region boundary and are explicitly given
 * c->split = 0 to stop normal traversal from crossing into the zoom
 * cell tree.
 *
 * @param c The #cell.
 * @return 1 if the cell is split or a void cell, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int cell_is_split_or_void(
    const struct cell *c) {

  return c->split || c->subtype == cell_subtype_void;
}

/**
 * @brief Compute the square of the distance between the CoMs of two multipoles.
 *
 * @param multi_i The first #gravity_tensors.
 * @param multi_j The second #gravity_tensors.
 * @param use_rebuild_data Are we considering the data at the last tree-build
 * (1) or current data (0)?
 * @param periodic Are we using periodic BCs?
 * @param dim The dimensions of the simulation volume.
 *
 * @return The square of the distance between the multiepoles' CoMs.
 */
__attribute__((always_inline)) INLINE static double cell_mpole_CoM_dist2(
    const struct gravity_tensors *restrict multi_i,
    const struct gravity_tensors *restrict multi_j, const int use_rebuild_data,
    const int periodic, const double dim[3]) {

  double dx, dy, dz;

  /* Get the distance between the CoMs */
  if (use_rebuild_data) {
    dx = multi_i->CoM_rebuild[0] - multi_j->CoM_rebuild[0];
    dy = multi_i->CoM_rebuild[1] - multi_j->CoM_rebuild[1];
    dz = multi_i->CoM_rebuild[2] - multi_j->CoM_rebuild[2];
  } else {
    dx = multi_i->CoM[0] - multi_j->CoM[0];
    dy = multi_i->CoM[1] - multi_j->CoM[1];
    dz = multi_i->CoM[2] - multi_j->CoM[2];
  }

  /* Apply BC */
  if (periodic) {
    dx = nearest(dx, dim[0]);
    dy = nearest(dy, dim[1]);
    dz = nearest(dz, dim[2]);
  }
  return dx * dx + dy * dy + dz * dz;
}

/**
 * @brief Test if a cell contains a progeny at some level.
 *
 * @param c The #cell.
 * @param progeny The progeny #cell.
 */
__attribute__((always_inline)) INLINE static int cell_contains_progeny(
    const struct cell *c, const struct cell *progeny) {

  /* Early exit if progeny is above c (only holds for regular cells). */
  if (c->type == cell_type_regular && progeny->depth < c->depth) {
    return 0;
  }

  /* Check all parents of progeny to see if we reach c */
  const struct cell *current = progeny;
  while (current != NULL) {
    if (current == c) {
      return 1;
    }

    /* Handle the zoom->void cell case, otherwise normal parent. */
    if (current->void_parent != NULL) {
      current = current->void_parent;
    } else {
      current = current->parent;
    }
  }
  return 0;
}

/**
 * @brief Compute the square of the minimal distance between any two points in
 * two cells of any size, accounting for periodic boundary conditions.
 *
 * Used by the FOF search and to split the FOF tasks.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param dim The size of the simulation domain.
 */
__attribute__((always_inline)) INLINE static double cell_min_dist(
    const struct cell *restrict ci, const struct cell *restrict cj,
    const double dim[3]) {

  /* Get cell locations. */
  const double cix_min = ci->loc[0];
  const double ciy_min = ci->loc[1];
  const double ciz_min = ci->loc[2];
  const double cjx_min = cj->loc[0];
  const double cjy_min = cj->loc[1];
  const double cjz_min = cj->loc[2];

  const double cix_max = ci->loc[0] + ci->width[0];
  const double ciy_max = ci->loc[1] + ci->width[1];
  const double ciz_max = ci->loc[2] + ci->width[2];
  const double cjx_max = cj->loc[0] + cj->width[0];
  const double cjy_max = cj->loc[1] + cj->width[1];
  const double cjz_max = cj->loc[2] + cj->width[2];

  double not_same_range[3];

  /* If two cells are in the same range of coordinates along
     any of the 3 axis, the distance along this axis is 0 */
  if (ci->width[0] > cj->width[0]) {
    if ((cix_min <= cjx_min) && (cjx_max <= cix_max))
      not_same_range[0] = 0.;
    else
      not_same_range[0] = 1.;
  } else {
    if ((cjx_min <= cix_min) && (cix_max <= cjx_max))
      not_same_range[0] = 0.;
    else
      not_same_range[0] = 1.;
  }
  if (ci->width[1] > cj->width[1]) {
    if ((ciy_min <= cjy_min) && (cjy_max <= ciy_max))
      not_same_range[1] = 0.;
    else
      not_same_range[1] = 1.;
  } else {
    if ((cjy_min <= ciy_min) && (ciy_max <= cjy_max))
      not_same_range[1] = 0.;
    else
      not_same_range[1] = 1.;
  }
  if (ci->width[2] > cj->width[2]) {
    if ((ciz_min <= cjz_min) && (cjz_max <= ciz_max))
      not_same_range[2] = 0.;
    else
      not_same_range[2] = 1.;
  } else {
    if ((cjz_min <= ciz_min) && (ciz_max <= cjz_max))
      not_same_range[2] = 0.;
    else
      not_same_range[2] = 1.;
  }

  /* Find the shortest distance between cells, remembering to account for
   * periodic boundary conditions. */
  double dx[3];
  dx[0] = min4(fabs(nearest(cix_min - cjx_min, dim[0])),
               fabs(nearest(cix_min - cjx_max, dim[0])),
               fabs(nearest(cix_max - cjx_min, dim[0])),
               fabs(nearest(cix_max - cjx_max, dim[0])));

  dx[1] = min4(fabs(nearest(ciy_min - cjy_min, dim[1])),
               fabs(nearest(ciy_min - cjy_max, dim[1])),
               fabs(nearest(ciy_max - cjy_min, dim[1])),
               fabs(nearest(ciy_max - cjy_max, dim[1])));

  dx[2] = min4(fabs(nearest(ciz_min - cjz_min, dim[2])),
               fabs(nearest(ciz_min - cjz_max, dim[2])),
               fabs(nearest(ciz_max - cjz_min, dim[2])),
               fabs(nearest(ciz_max - cjz_max, dim[2])));

  double r2 = 0.;
  for (int k = 0; k < 3; k++) r2 += dx[k] * dx[k] * not_same_range[k];

  return r2;
}

/**
 * @brief Compute the square of the minimal distance between any two points in
 * two cells of the same size
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param periodic Are we using periodic BCs?
 * @param dim The dimensions of the simulation volume
 *
 * @return The square of the minimal distance between the two cells.
 */
__attribute__((always_inline)) INLINE static double cell_min_dist2(
    const struct cell *restrict ci, const struct cell *restrict cj,
    const int periodic, const double dim[3]) {

#ifdef SWIFT_DEBUG_CHECKS
  if (ci->width[0] != cj->width[0]) error("Cells of different size!");
  if (ci->width[1] != cj->width[1]) error("Cells of different size!");
  if (ci->width[2] != cj->width[2]) error("Cells of different size!");
#endif

  const double cix_min = ci->loc[0];
  const double ciy_min = ci->loc[1];
  const double ciz_min = ci->loc[2];
  const double cjx_min = cj->loc[0];
  const double cjy_min = cj->loc[1];
  const double cjz_min = cj->loc[2];

  const double cix_max = ci->loc[0] + ci->width[0];
  const double ciy_max = ci->loc[1] + ci->width[1];
  const double ciz_max = ci->loc[2] + ci->width[2];
  const double cjx_max = cj->loc[0] + cj->width[0];
  const double cjy_max = cj->loc[1] + cj->width[1];
  const double cjz_max = cj->loc[2] + cj->width[2];

  if (periodic) {

    const double dx = min4(fabs(nearest(cix_min - cjx_min, dim[0])),
                           fabs(nearest(cix_min - cjx_max, dim[0])),
                           fabs(nearest(cix_max - cjx_min, dim[0])),
                           fabs(nearest(cix_max - cjx_max, dim[0])));

    const double dy = min4(fabs(nearest(ciy_min - cjy_min, dim[1])),
                           fabs(nearest(ciy_min - cjy_max, dim[1])),
                           fabs(nearest(ciy_max - cjy_min, dim[1])),
                           fabs(nearest(ciy_max - cjy_max, dim[1])));

    const double dz = min4(fabs(nearest(ciz_min - cjz_min, dim[2])),
                           fabs(nearest(ciz_min - cjz_max, dim[2])),
                           fabs(nearest(ciz_max - cjz_min, dim[2])),
                           fabs(nearest(ciz_max - cjz_max, dim[2])));

    return dx * dx + dy * dy + dz * dz;

  } else {

    const double dx = min4(fabs(cix_min - cjx_min), fabs(cix_min - cjx_max),
                           fabs(cix_max - cjx_min), fabs(cix_max - cjx_max));
    const double dy = min4(fabs(ciy_min - cjy_min), fabs(ciy_min - cjy_max),
                           fabs(ciy_max - cjy_min), fabs(ciy_max - cjy_max));
    const double dz = min4(fabs(ciz_min - cjz_min), fabs(ciz_min - cjz_max),
                           fabs(ciz_max - cjz_min), fabs(ciz_max - cjz_max));

    return dx * dx + dy * dy + dz * dz;
  }
}

/**
 * @brief Compute the square of the minimal distance between any two points in
 * two cells of the same size including the maximal displacement of a gpart
 * since the last rebuild (dx_max per axis).
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param periodic Are we using periodic BCs?
 * @param dim The dimensions of the simulation volume
 */
__attribute__((always_inline)) INLINE static double cell_min_dist2_with_max_dx(
    const struct cell *restrict ci, const struct cell *restrict cj,
    const int periodic, const double dim[3]) {

#ifdef SWIFT_DEBUG_CHECKS
  if (ci->width[0] != cj->width[0]) error("Cells of different size!");
  if (ci->width[1] != cj->width[1]) error("Cells of different size!");
  if (ci->width[2] != cj->width[2]) error("Cells of different size!");
#endif

  const double cix_min = ci->loc[0];
  const double ciy_min = ci->loc[1];
  const double ciz_min = ci->loc[2];
  const double cjx_min = cj->loc[0];
  const double cjy_min = cj->loc[1];
  const double cjz_min = cj->loc[2];

  const double cix_max = ci->loc[0] + ci->width[0];
  const double ciy_max = ci->loc[1] + ci->width[1];
  const double ciz_max = ci->loc[2] + ci->width[2];
  const double cjx_max = cj->loc[0] + cj->width[0];
  const double cjy_max = cj->loc[1] + cj->width[1];
  const double cjz_max = cj->loc[2] + cj->width[2];

  /* Include the maximal displacement of a gpart since the last rebuild in
   * each cell. */
  const double dx_maxi = ci->grav.multipole->dx_max[0];
  const double dx_maxj = cj->grav.multipole->dx_max[0];
  const double dy_maxi = ci->grav.multipole->dx_max[1];
  const double dy_maxj = cj->grav.multipole->dx_max[1];
  const double dz_maxi = ci->grav.multipole->dx_max[2];
  const double dz_maxj = cj->grav.multipole->dx_max[2];

  if (periodic) {

    const double dx = min4(fabs(nearest(cix_min - cjx_min, dim[0])),
                           fabs(nearest(cix_min - cjx_max, dim[0])),
                           fabs(nearest(cix_max - cjx_min, dim[0])),
                           fabs(nearest(cix_max - cjx_max, dim[0])));

    const double dy = min4(fabs(nearest(ciy_min - cjy_min, dim[1])),
                           fabs(nearest(ciy_min - cjy_max, dim[1])),
                           fabs(nearest(ciy_max - cjy_min, dim[1])),
                           fabs(nearest(ciy_max - cjy_max, dim[1])));

    const double dz = min4(fabs(nearest(ciz_min - cjz_min, dim[2])),
                           fabs(nearest(ciz_min - cjz_max, dim[2])),
                           fabs(nearest(ciz_max - cjz_min, dim[2])),
                           fabs(nearest(ciz_max - cjz_max, dim[2])));

    const double dx_eff = dx + dx_maxi + dx_maxj;
    const double dy_eff = dy + dy_maxi + dy_maxj;
    const double dz_eff = dz + dz_maxi + dz_maxj;
    return dx_eff * dx_eff + dy_eff * dy_eff + dz_eff * dz_eff;

  } else {

    const double dx = min4(fabs(cix_min - cjx_min), fabs(cix_min - cjx_max),
                           fabs(cix_max - cjx_min), fabs(cix_max - cjx_max));
    const double dy = min4(fabs(ciy_min - cjy_min), fabs(ciy_min - cjy_max),
                           fabs(ciy_max - cjy_min), fabs(ciy_max - cjy_max));
    const double dz = min4(fabs(ciz_min - cjz_min), fabs(ciz_min - cjz_max),
                           fabs(ciz_max - cjz_min), fabs(ciz_max - cjz_max));

    const double dx_eff = dx + dx_maxi + dx_maxj;
    const double dy_eff = dy + dy_maxi + dy_maxj;
    const double dz_eff = dz + dz_maxi + dz_maxj;
    return dx_eff * dx_eff + dy_eff * dy_eff + dz_eff * dz_eff;
  }
}

/**
 * @brief Do the axis-aligned boxes of two cells of any size touch or
 * overlap, once @p b is translated by @p shift into @p a's periodic image?
 *
 * Exact for cells of any size ratio, unlike the equal-size assumptions
 * baked into cell_split_pairs / space_getsid's sid classification. Used to
 * geometrically enumerate facing progeny when only one side of a radiation
 * pair descends (asymmetric pair split, scheduler_splittasks.c) and by the
 * corresponding missing-link SWIFT_DEBUG_CHECKS tripwire
 * (engine_maketasks.c).
 *
 * The per-axis test is inclusive of touching (abutting) boundaries: an
 * overlap-or-abut result of true also covers exact face/edge/corner
 * adjacency, not just volume overlap. Erring towards "touching" is the safe
 * direction here -- a false positive costs one redundant pair task, a false
 * negative would be a silent stencil hole.
 *
 * @param a The first #cell (its own coordinates, unshifted).
 * @param b The second #cell.
 * @param shift Vector added to @p b's location to bring it into @p a's
 * periodic image, e.g. as returned by space_getsid_and_swap_cells() for the
 * pair (a, b).
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_boxes_touch_under_shift(const struct cell *a, const struct cell *b,
                             const double shift[3]) {
  for (int k = 0; k < 3; k++) {
    const double a0 = a->loc[k];
    const double a1 = a->loc[k] + a->width[k];
    const double b0 = b->loc[k] + shift[k];
    const double b1 = b->loc[k] + b->width[k] + shift[k];

    /* Tolerance for floating-point round-off in accumulated loc/width
     * sums; cells that are not actually adjacent are separated by at least
     * a full cell width, far larger than this. */
    const double tol = 1.0e-6 * min(a->width[k], b->width[k]);
    if (a1 + tol < b0 || b1 + tol < a0) return 0;
  }
  return 1;
}

/* Inlined functions (for speed). */

/**
 * @brief The largest distance (max-norm) by which a position lies outside the
 * box of a #cell.
 *
 * @param c The #cell.
 * @param x The position.
 */
__attribute__((always_inline)) INLINE static float cell_distance_outside_box(
    const struct cell *c, const double x[3]) {
  double d = 0.;
  for (int k = 0; k < 3; k++) {
    d = max(d, c->loc[k] - x[k]);
    d = max(d, x[k] - (c->loc[k] + c->width[k]));
  }
  return (float)d;
}

/**
 * @brief The distance by which a position may lie outside the box of a #cell
 * without counting as outside.
 *
 * The edge of a cell is a sum of sub-cell widths and can lie beyond a
 * particle placed on its face by a rounding error. The tolerance is 1e-6 cell
 * widths. The drift and the debug checks of dx_outside_max share it.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static double cell_face_tolerance(
    const struct cell *c) {
  return 1e-6f * c->width[0];
}

/**
 * @brief The largest distance by which the gas of a #cell lies outside the
 * box of its leaf cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static float
cell_get_hydro_dx_outside_max(const struct cell *c) {
  return c->hydro.dx_outside_max;
}

/**
 * @brief The largest distance by which the stars of a #cell lie outside the
 * box of their leaf cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static float
cell_get_stars_dx_outside_max(const struct cell *c) {
  return c->stars.dx_outside_max;
}

/**
 * @brief The largest distance by which the black holes of a #cell lie outside
 * the box of their leaf cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static float
cell_get_black_holes_dx_outside_max(const struct cell *c) {
  return c->black_holes.dx_outside_max;
}

/**
 * @brief The smallest h that a pair recursion handles at the level of a pair
 * of cells rather than in the pairs of their progeny.
 *
 * The progeny pairs that do not touch are at least half of dmin apart along
 * one axis, and no particle lies further than dx_outside_max outside the box
 * of its progeny. A particle with a smaller h hence finds all its neighbours
 * in the progeny pairs that touch.
 *
 * @param c One #cell of the pair.
 * @param dx The sum of the dx_outside_max of the two cells.
 */
__attribute__((always_inline)) INLINE static float cell_pair_h_split(
    const struct cell *c, const float dx) {
  return max(0.5f * c->dmin - dx, 0.f) * kernel_gamma_inv;
}

/**
 * @brief The smallest h that a pair recursion handles at the level of a pair
 * of gas cells rather than in the pairs of their progeny.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 */
__attribute__((always_inline)) INLINE static float cell_pair_hydro_h_split(
    const struct cell *ci, const struct cell *cj) {
  return cell_pair_h_split(ci, cell_get_hydro_dx_outside_max(ci) +
                                   cell_get_hydro_dx_outside_max(cj));
}

/**
 * @brief The smallest h that a self recursion handles at the level of a cell
 * rather than in its progeny.
 *
 * All the progeny of a cell touch each other, so no drift enters.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static float cell_self_h_split(
    const struct cell *c) {
  return 0.5f * c->dmin * kernel_gamma_inv;
}

/**
 * @brief Can a pair hydro task recurse to a lower level based
 * on the status of the particles in the cells.
 *
 * The progeny pairs that the recursion skips are at least half of dmin
 * apart, so the search radius plus the drift of the gas of both cells must
 * stay below that.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_max The largest h of the gas that searches.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_pair_hydro_task(const struct cell *ci,
                                    const struct cell *cj, const float h_max) {

  return ci->split && cj->split &&
         (kernel_gamma * h_max + cell_get_hydro_dx_outside_max(ci) +
          cell_get_hydro_dx_outside_max(cj)) < 0.5f * ci->dmin;
}

/**
 * @brief Can a fixed-radius gas-gas pair task go down to the sub-cells?
 *
 * Gas moves after the last rebuild. Two gas particles in sub-cells that do
 * not touch can then be closer than 0.5 * dmin. So the radius plus the
 * movement of the gas in both cells must be smaller than the sub-cell size.
 * We use the _old values, as they do not change during the drift.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param r_cut The fixed radius.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_pair_aperture_task(const struct cell *ci,
                                       const struct cell *cj,
                                       const float r_cut) {
  const float dx = ci->hydro.dx_max_part_old + cj->hydro.dx_max_part_old;
  return (r_cut + dx) < 0.5f * ci->dmin;
}

/**
 * @brief Can a fixed-radius gas-sink pair task go down to the sub-cells?
 *
 * Same as cell_can_recurse_in_pair_aperture_task(), but the two particles
 * are a gas particle and a sink in the other cell, and the reach is
 * 2 * r_cut. We take the worse of the two directions.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param r_cut The fixed radius of the sinks.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_pair_sink_aperture_task(const struct cell *ci,
                                            const struct cell *cj,
                                            const float r_cut) {
  const float dx_i = ci->hydro.dx_max_part_old + cj->sinks.dx_max_part_old;
  const float dx_j = cj->hydro.dx_max_part_old + ci->sinks.dx_max_part_old;
  return (2.f * r_cut + max(dx_i, dx_j)) < 0.5f * ci->dmin;
}

/**
 * @brief Can a sub-pair hydro task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_subpair_hydro_task(const struct cell *c) {

  /* If so, is the cut-off radius plus the max distance the parts have moved */
  /* smaller than the sub-cell sizes ? */
  return ((kernel_gamma * c->hydro.h_max_active + c->hydro.dx_max_part_old) <
          0.5f * c->dmin);
}

/**
 * @brief Can a sub-pair hydro task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_subpair2_hydro_task(const struct cell *c) {

  /* If so, is the cut-off radius plus the max distance the parts have moved */
  /* smaller than the sub-cell sizes ? */
  return ((kernel_gamma * c->hydro.h_max + c->hydro.dx_max_part) <
          0.5f * c->dmin);
}

/**
 * @brief Can a sub-self hydro task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_self_hydro_task(const struct cell *c) {

  /* Is the cell split and not smaller than the smoothing length? */
  return c->split && (kernel_gamma * c->hydro.h_max_old < 0.5f * c->dmin);
}

/**
 * @brief Can a sub-self hydro task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_subself_hydro_task(const struct cell *c) {

  /* Is the cell not smaller than the smoothing length? */
  return (kernel_gamma * c->hydro.h_max_active < 0.5f * c->dmin);
}

/**
 * @brief Can a hydro task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_subself2_hydro_task(const struct cell *c) {

  /* Is the cell split and not smaller than the smoothing length? */
  return c->split && (kernel_gamma * c->hydro.h_max < 0.5f * c->dmin);
}

/**
 * @brief Can a pair star task recurse to a lower level based
 * on the status of the stars of ci searching the gas of cj.
 *
 * The progeny pairs that the recursion skips are at least half of dmin
 * apart, so the search radius plus the drift of the stars of ci and of the
 * gas of cj must stay below that.
 *
 * @param ci The #cell with the stars.
 * @param cj The #cell with the gas.
 * @param h_max_i The largest h of the stars of ci that search cj.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_pair_stars_task(const struct cell *ci,
                                    const struct cell *cj,
                                    const float h_max_i) {

  return ci->split && cj->split &&
         (kernel_gamma * h_max_i + cell_get_stars_dx_outside_max(ci) +
          cell_get_hydro_dx_outside_max(cj)) < 0.5f * ci->dmin;
}

/**
 * @brief Can a sub-pair stars task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_subpair_stars_task(const struct cell *c) {

  /* If so, is the cut-off radius plus the max distance the parts have moved */
  /* smaller than the sub-cell sizes ? */
  return ((kernel_gamma * c->stars.h_max_active + c->stars.dx_max_part_old) <
          0.5f * c->dmin);
}

/**
 * @brief Can a sub-self stars task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_self_stars_task(const struct cell *c) {

  /* Is the cell split and not smaller than the smoothing length? */
  return c->split && (kernel_gamma * c->stars.h_max_old < 0.5f * c->dmin) &&
         (kernel_gamma * c->hydro.h_max_old < 0.5f * c->dmin);
}

/**
 * @brief Can a sub-self stars task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_subself_stars_task(const struct cell *c) {

  /* Is the cell not smaller than the smoothing length? */
  return (kernel_gamma * c->stars.h_max_active < 0.5f * c->dmin);
}

/**
 * @brief Can the re-run of the stars density loop for a subset of the stars
 * (stars ghost) recurse to a lower level in a self interaction?
 *
 * Same test as cell_can_recurse_in_self_stars_task() but using the largest
 * smoothing length of the stars of the subset rather than h_max_old, which
 * covers all the stars of the cell.
 *
 * @param c The #cell.
 * @param h_max_redo The largest smoothing length of the stars of the subset.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_self_stars_subset(const struct cell *c,
                                      const float h_max_redo) {

  /* Is the cell split and not smaller than the smoothing length? */
  return c->split && (kernel_gamma * h_max_redo < 0.5f * c->dmin);
}

/**
 * @brief Can the re-run of the stars density loop for a subset of the stars
 * (stars ghost) recurse to a lower level in a pair interaction?
 *
 * The recursion only visits the pairs of progeny that touch each other
 * (cell_split_pairs). The pairs it skips are at least half a cell width
 * apart, so no star of the subset may reach the gas of a skipped progeny of
 * cj: the search radius of the stars of the subset plus the largest distance
 * by which the stars of ci and the gas of cj lie outside their cells must be
 * smaller than half the cell width. The stars of cj play no role here, as
 * only the gas of cj is searched.
 *
 * @param ci The #cell holding the stars of the subset.
 * @param cj The #cell holding the gas.
 * @param h_subset_max The largest smoothing length of the stars of the
 * subset.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_pair_stars_subset(const struct cell *ci,
                                      const struct cell *cj,
                                      const float h_subset_max) {

  /* Are both cells split ? */
  /* If so, is the cut-off radius plus the distance the stars of ci and */
  /* the gas of cj lie outside their cells smaller than the sub-cell sizes ? */
  return ci->split && cj->split &&
         ((kernel_gamma * h_subset_max + cell_get_stars_dx_outside_max(ci) +
           cell_get_hydro_dx_outside_max(cj)) < 0.5f * min(ci->dmin, cj->dmin));
}

/**
 * @brief Can a pair sink task recurse to a lower level based
 * on the status of the particles in the cells.
 *
 * Both directions are tested: the sinks of ci on cj and of cj on ci. The
 * cells the recursion skips are at least half of dmin away, so the search
 * radius plus the drifts of the searching sinks and of what they search must
 * stay below that. The search radius also covers the h of the gas searched.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_max_i The largest h of the sinks of ci that search cj.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_pair_sinks_task(const struct cell *ci,
                                    const struct cell *cj,
                                    const float h_max_i) {

  const float h_i = max(h_max_i, cj->hydro.h_max);
  const float h_j = max(cj->sinks.h_max, ci->hydro.h_max);
  const float dx_i =
      max(cell_get_hydro_dx_outside_max(ci), ci->sinks.dx_max_part);
  const float dx_j =
      max(cell_get_hydro_dx_outside_max(cj), cj->sinks.dx_max_part);

  return ci->split && cj->split &&
         ((kernel_gamma * h_i + ci->sinks.dx_max_part + dx_j) <
          0.5f * ci->dmin) &&
         ((kernel_gamma * h_j + cj->sinks.dx_max_part + dx_i) <
          0.5f * cj->dmin);
}

/**
 * @brief Can a pair black hole task recurse to a lower level based
 * on the status of the particles in the cells.
 *
 * Both directions are tested: the black holes of ci on cj and of cj on ci.
 * The cells the recursion skips are at least half of dmin away, so the search
 * radius plus the drifts of the searching black holes and of what they search
 * must stay below that. The search radius also covers the h of the gas
 * searched.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param h_max_i The largest h of the black holes of ci that search cj.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_pair_black_holes_task(const struct cell *ci,
                                          const struct cell *cj,
                                          const float h_max_i) {

  const float h_i = max(h_max_i, cj->hydro.h_max);
  const float h_j = max(cj->black_holes.h_max, ci->hydro.h_max);
  const float dx_bh_i = cell_get_black_holes_dx_outside_max(ci);
  const float dx_bh_j = cell_get_black_holes_dx_outside_max(cj);
  const float dx_i = max(cell_get_hydro_dx_outside_max(ci), dx_bh_i);
  const float dx_j = max(cell_get_hydro_dx_outside_max(cj), dx_bh_j);

  return ci->split && cj->split &&
         ((kernel_gamma * h_i + dx_bh_i + dx_j) < 0.5f * ci->dmin) &&
         ((kernel_gamma * h_j + dx_bh_j + dx_i) < 0.5f * cj->dmin);
}

/**
 * @brief Can a sub-self black hole task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_self_black_holes_task(const struct cell *c) {

  /* Is the cell split and not smaller than the smoothing length? */
  return c->split &&
         (kernel_gamma * c->black_holes.h_max_old < 0.5f * c->dmin) &&
         (kernel_gamma * c->hydro.h_max_old < 0.5f * c->dmin);
}

/**
 * @brief Can a sub-self sinks task recurse to a lower level based
 * on the status of the particles in the cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_recurse_in_self_sinks_task(const struct cell *c) {

  /* Is the cell split and not smaller than the smoothing length? */
  return c->split && (kernel_gamma * c->sinks.h_max_old < 0.5f * c->dmin) &&
         (kernel_gamma * c->hydro.h_max_old < 0.5f * c->dmin);
}

/**
 * @brief Can a pair hydro task associated with a cell be split into smaller
 * sub-tasks.
 *
 * @param c The #cell.
 * @param r_cut The fixed aperture radius used by the sink-formation gas-gas
 * preparation loop (0.f if that loop is not active for this run). Folding it
 * in here makes the shared hydro decomposition -- and hence hydro.super --
 * respect the aperture, so the formation_gas tasks that piggyback these
 * leaves stay complete. See sink_formation_gas_loop_r_cut().
 */
__attribute__((always_inline)) INLINE static int cell_can_split_pair_hydro_task(
    const struct cell *c, const float r_cut) {

  /* Is the cell split ? */
  /* If so, is the cut-off radius with some leeway smaller than */
  /* the sub-cell sizes ? */
  /* Note that since tasks are create after a rebuild no need to take */
  /* into account any part motion (i.e. dx_max == 0 here) */
  /* Note: hydro splitting is a PURE hydro concept -- h_hii_max is
   * deliberately NOT here. Radiation decouples via its own criterion
   * (cell_can_split_pair_radiation_subgrid_task) so that radiation_level
   * may sit at or ABOVE hydro.super without coupling hydro's own task
   * granularity to the fast/jumpy h_hii. */
  return c->split &&
         (space_stretch * kernel_gamma * c->hydro.h_max < 0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->stars.h_max < 0.5f * c->dmin) &&
         (space_stretch * max(kernel_gamma * c->sinks.h_max, r_cut) <
          0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->black_holes.h_max < 0.5f * c->dmin);
}

/**
 * @brief Can a self hydro task associated with a cell be split into smaller
 * sub-tasks.
 *
 * @param c The #cell.
 * @param r_cut The fixed aperture radius used by the sink-formation gas-gas
 * preparation loop (0.f if that loop is not active for this run). See
 * cell_can_split_pair_hydro_task().
 */
__attribute__((always_inline)) INLINE static int cell_can_split_self_hydro_task(
    const struct cell *c, const float r_cut) {

  /* Is the cell split ? */
  /* If so, is the cut-off radius with some leeway smaller than */
  /* the sub-cell sizes ? */
  /* Note: No need for more checks here as all the sub-pairs and sub-self */
  /* tasks will be created. So no need to check for h_max */
  /* Note: h_hii_max deliberately NOT here -- hydro splitting is pure
   * hydro; radiation decouples (see cell_can_split_pair_hydro_task()). */
  return c->split &&
         (space_stretch * kernel_gamma * c->hydro.h_max < 0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->stars.h_max < 0.5f * c->dmin) &&
         (space_stretch * max(kernel_gamma * c->sinks.h_max, r_cut) <
          0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->black_holes.h_max < 0.5f * c->dmin);
}

/**
 * @brief Largest star reach length (max of h_hii and h) around a cell's
 * top-level cell, its top-level neighbours included.
 *
 * A cell that splits pairs its progeny with any neighbour that does not.
 * That neighbour then searches only the facing progeny, so its own reach
 * must fit the progeny width. Bounding the split by the neighbourhood's
 * reach, not the cell's own, keeps the star-reach term of
 * cell_need_rebuild_for_radiation_pair() silent right after a rebuild.
 *
 * @param c The #cell.
 */
__attribute__((always_inline, nonnull)) INLINE static float
cell_radiation_neighbour_reach(const struct cell *c) {
  return (c->top != NULL) ? c->top->stars.h_reach_max_neighbours : 0.f;
}

/**
 * @brief Can a pair radiation subgrid task associated with a cell be split
 * into smaller sub-tasks.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_split_pair_radiation_subgrid_task(const struct cell *c) {

  /* Radiation's OWN split criterion, decoupled from hydro. Same hydro
   * terms PLUS h_hii_max: radiation stops splitting (stays coarse) as soon
   * as the cell is too small to contain the h_hii search radius, so
   * radiation_level lands at or ABOVE hydro.super (coarser-or-equal, never
   * finer). When h_hii is small the h_hii term is inert and this matches
   * hydro (radiation_level == hydro.super); when h_hii grows large,
   * radiation_level rises toward the top level so the 27-neighbour stencil
   * at that level still covers the search radius.
   *
   * Splitting also stops once the cell is at or below a hydro.super, tested
   * via cell_flag_at_or_below_hydro_attach rather than c->hydro.super itself:
   * this predicate runs during task splitting, before cell_set_super_hydro()
   * has populated hydro.super for the rebuild. The flag is a ground-truth
   * proxy, stamped directly from the split density tasks (see the stamp/
   * propagate passes in engine_maketasks()) -- it is exactly where
   * hydro.super will end up, computed early. Once a cell IS (or lies below)
   * a hydro.super, every one of its progeny would end up sharing that same
   * hydro.super, so splitting further would only produce sibling radiation
   * tasks that all wire dependencies to the identical hydro.super -- a
   * duplicate-unlock crash. Stopping AT the attach point keeps self/pair
   * radiation_in tasks landing on a common level by construction, and gives
   * radiation_level == hydro.super for free when h_hii is small; the h_hii
   * terms below still force an EARLIER stop (coarser radiation_level, above
   * hydro.super) when the search radius demands it.
   *
   * c->hydro.count > 0 additionally guards a cell with sparts but no gas
   * anywhere in its subtree: such a branch never gets a hydro-attach stamp
   * (there is no density task to stamp from), so without this term the
   * geometric criterion alone would keep splitting all the way to a leaf for
   * no benefit -- there is no gas at any depth to gain resolution on. This
   * is a no-op wherever hydro.count > 0 (every non-degenerate branch), and
   * for a gasless one it stops splitting immediately, leaving the task
   * coarse (see engine_make_hierarchical_tasks_radiation_subgrid() for how
   * such a cell's own star drift still gets wired). */
  return c->split && !cell_get_flag(c, cell_flag_at_or_below_hydro_attach) &&
         c->hydro.count > 0 &&
         (space_stretch * kernel_gamma * c->hydro.h_max < 0.5f * c->dmin) &&
         (space_stretch * radiation_search_radius_factor * kernel_gamma *
              c->stars.h_max <
          0.5f * c->dmin) &&
         (space_stretch * radiation_search_radius_factor * kernel_gamma *
              c->stars.h_hii_max <
          0.5f * c->dmin) &&
         (space_stretch * radiation_search_radius_factor * kernel_gamma *
              cell_radiation_neighbour_reach(c) <
          0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->sinks.h_max < 0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->black_holes.h_max < 0.5f * c->dmin);
}

/**
 * @brief Can a self radiation_subgrid task associated with a cell be split
 * into smaller sub-tasks.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_split_self_radiation_subgrid_task(const struct cell *c) {

  /* Radiation's own criterion -- see
   * cell_can_split_pair_radiation_subgrid_task() above (including the
   * hydro.count > 0 term guarding a gasless star-only branch). */
  return c->split && !cell_get_flag(c, cell_flag_at_or_below_hydro_attach) &&
         c->hydro.count > 0 &&
         (space_stretch * kernel_gamma * c->hydro.h_max < 0.5f * c->dmin) &&
         (space_stretch * radiation_search_radius_factor * kernel_gamma *
              c->stars.h_max <
          0.5f * c->dmin) &&
         (space_stretch * radiation_search_radius_factor * kernel_gamma *
              c->stars.h_hii_max <
          0.5f * c->dmin) &&
         (space_stretch * radiation_search_radius_factor * kernel_gamma *
              cell_radiation_neighbour_reach(c) <
          0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->sinks.h_max < 0.5f * c->dmin) &&
         (space_stretch * kernel_gamma * c->black_holes.h_max < 0.5f * c->dmin);
}

/**
 * @brief Is a cell above the task level?
 *
 * The task level is defined as space_subdepth_diff_grav above the leaves
 * of the tree.
 *
 * When running a zoom simulation this will use zoom_bkg_subdepth_diff_grav for
 * the background cells while the zoom cells will use the regular threshold.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int cell_is_above_diff_grav_depth(
    const struct cell *c) {
  /* Regular and zoom cells use the usual condition. */
  if (c->type == cell_type_regular || c->type == cell_type_zoom) {
    return (c->maxdepth - c->depth) > space_subdepth_diff_grav;
  }

  /* Otherwise all other cells use the background diff_grav constant. */
  return (c->maxdepth - c->depth) > zoom_bkg_subdepth_diff_grav;
}

/**
 * @brief Can a pair gravity task associated with a pair of cells be split
 * into smaller sub-tasks?
 *
 * This is normally true when both cells are split and above
 * space_subdepth_diff_grav (as given by cell_is_above_diff_grav_depth).
 * However, for zoom-neighbour pairs we need the neighbour side split based on
 * the zoom side depth, not its own depth. This is because the neighbour cell is
 * a background cell at the top level and the zoom is nested inside a background
 * cell.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_split_pair_gravity_task(const struct cell *ci, const struct cell *cj) {

  const int ci_above_depth =
      (ci->subtype == cell_subtype_neighbour && cj->type == cell_type_zoom) ||
      cell_is_above_diff_grav_depth(ci);
  const int cj_above_depth =
      (cj->subtype == cell_subtype_neighbour && ci->type == cell_type_zoom) ||
      cell_is_above_diff_grav_depth(cj);

  /* Let the zoom side set the depth of zoom-neighbour pair tasks. */
  return ci->split && cj->split && ci_above_depth && cj_above_depth;
}

/**
 * @brief Can a self gravity task associated with a cell be split into smaller
 * sub-tasks.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int
cell_can_split_self_gravity_task(const struct cell *c) {

  /* Is the cell split and still far from the leaves ? */
  return c->split && cell_is_above_diff_grav_depth(c);
}

/**
 * @brief Can a self FOF task associated with a cell be split into smaller
 * sub-tasks.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int cell_can_split_self_fof_task(
    const struct cell *c) {

  /* Is the cell split ? */
  return c->split && c->grav.count > 5000 && cell_is_above_diff_grav_depth(c);
}

/**
 * @brief Can a pair FOF task associated with a cell be split into smaller
 * sub-tasks, i.e. can we recurse into this side of the pair.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static int cell_can_split_pair_fof_task(
    const struct cell *c) {

  /* Same criterion as for the self tasks */
  return cell_can_split_self_fof_task(c);
}

/**
 * @brief Have gas particles in a pair of cells moved too much and require a
 * rebuild
 * ?
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_need_rebuild_for_hydro_pair(const struct cell *ci, const struct cell *cj) {

  /* Is the cut-off radius plus the max distance the parts in both cells have */
  /* moved larger than the cell size ? */
  /* Note ci->dmin == cj->dmin */
  if (kernel_gamma * max(ci->hydro.h_max, cj->hydro.h_max) +
          ci->hydro.dx_max_part + cj->hydro.dx_max_part >
      cj->dmin) {
    return 1;
  }
  return 0;
}

/**
 * @brief Have gas particles in a pair of cells moved too much, invalidating the
 * completeness criterion for ci?
 *
 * This function returns true the grid completeness criterion from the
 * perspective of ci (the #cell for which the grid will be constructed) is no
 * longer valid.
 *
 * NOTE: This function assumes that the self_completeness flags are up to date.
 * NOTE: This whether a cell needs a rebuild for a grid construction pair is an
 * asymmetric property, so it should always be checked both ways!
 *
 * @param ci The first #cell. This is the cell for which the grid will be
 * constructed.
 * @param cj The second #cell. This is the neighbouring cell whose particles are
 * used as ghost particles.
 * @return Whether completeness of ci is invalidated by the pair (ci, cj).
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_grid_pair_invalidates_completeness(struct cell *ci, struct cell *cj) {

  /* Check completeness criteria */
  /* NOTE: Both completeness flags should already be updated at this point */
  const int ci_self_complete = ci->grid.self_completeness == grid_complete;
  const int cj_self_complete = cj->grid.self_completeness == grid_complete;
  if (!ci_self_complete) return 1;
#ifdef SHADOWSWIFT_RELAXED_COMPLETENESS
  /* If if ci is self-complete and cj is not, but its maximal search radius is
   * sufficiently small, we still consider the pair (ci, cj) complete.
   * NOTE: ci->dmin == cj->dmin */
  if (!cj_self_complete && kernel_gamma * ci->hydro.h_max > 0.5 * cj->dmin)
    return 1;
#else
  if (!ci_self_complete || !cj_self_complete) return 1;
#endif

  return 0;
}

/**
 * @brief Have star particles in a pair of cells moved too much and require a
 * rebuild?
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_need_rebuild_for_stars_pair(const struct cell *ci, const struct cell *cj) {

  /* Is the cut-off radius plus the max distance the parts in both cells have */
  /* moved larger than the cell size ? */
  /* Note ci->dmin == cj->dmin */
  if (kernel_gamma * max(ci->stars.h_max, cj->hydro.h_max) +
          ci->stars.dx_max_part + cj->hydro.dx_max_part >
      cj->dmin) {
    return 1;
  }
  return 0;
}

/**
 * @brief Have star particles in a pair of cells moved too much, or has
 * h_hii grown too much, to invalidate the radiation_in pair task's pruning
 * and require a rebuild?
 *
 * Separate from cell_need_rebuild_for_stars_pair() because h_hii can grow
 * far larger than the ordinary stellar smoothing length h, and that
 * function is also used by non-radiation stars logic that should not pick
 * up h_hii semantics.
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_need_rebuild_for_radiation_pair(const struct cell *ci,
                                     const struct cell *cj) {

  /* Unlike the equal-size pairs elsewhere in this file, ci->dmin != cj->dmin
   * in general once radiation pairs can be asymmetric: one side may rest at
   * a finer radiation_level than the other. Scale against the SMALLER of
   * the two -- the fine side's coverage margin is the one that binds, since
   * it has less room to spare before drift or h_hii growth outruns its own
   * cell size. The runner searches out to radiation_search_radius_factor *
   * kernel_gamma * max(h_hii_max, h_max)
   * (runner_do_stars_hii_ionization_feedback()); match that here so the
   * criterion bounds the radius actually used, not a narrower one. The
   * search is centred on the star and selects gas by distance only, so the
   * gas smoothing length of cj plays no part; only its drift does. */
  const float pair_dmin = min(ci->dmin, cj->dmin);
  const float star_reach = radiation_search_radius_factor *
                           max(ci->stars.h_hii_max, ci->stars.h_max);
  if (kernel_gamma * star_reach + ci->stars.dx_max_part +
          cj->hydro.dx_max_part >
      pair_dmin) {
    return 1;
  }
  return 0;
}

/**
 * @brief Width of the thinnest of a radiation_level cell and the cells linked
 * to it by its HII tasks, and the largest gas displacement of those partners.
 *
 * @param level The radiation_level #cell.
 * @param partner_drift (return) The largest hydro.dx_max_part of the linked
 * cells, 0 if there are none.
 * @return The thinnest width.
 */
__attribute__((always_inline, nonnull)) INLINE static float
cell_radiation_thinnest_partner_width(const struct cell *level,
                                      float *partner_drift) {

  float width = level->dmin;
  *partner_drift = 0.f;
  for (const struct link *l = level->stars.radiation_in; l != NULL;
       l = l->next) {
    if (l->t->type == task_type_self) continue;
    const struct cell *partner = (l->t->ci == level) ? l->t->cj : l->t->ci;
    width = min(width, partner->dmin);
    *partner_drift = max(*partner_drift, partner->hydro.dx_max_part);
  }
  return width;
}

/**
 * @brief Upper bound of the covered radius the current tree gives a star of
 * this working-level cell: the width of its radiation_level cell plus the
 * thinnest linked width. The real maximum is half that width plus the thinnest
 * linked width.
 *
 * Unlike cell_radiation_covered_radius(), it does not depend on where the star
 * sits, so it changes only when a rebuild changes the tree.
 *
 * @param c The working-level #cell holding the star.
 */
__attribute__((always_inline, nonnull)) INLINE static float
cell_radiation_tree_reach(const struct cell *c) {

  const struct cell *level = c->stars.radiation_level;
  float partner_drift;
  return level->dmin +
         cell_radiation_thinnest_partner_width(level, &partner_drift);
}

/**
 * @brief Radius around a star inside which an HII pass visits every cell that
 * held gas there at the last rebuild.
 *
 * The pass visits the star's radiation_level cell and every cell linked to
 * it. A sphere around the star stays inside them up to its distance to the
 * nearest face of the radiation_level cell plus the width of the thinnest
 * linked partner. A face on the wall of a non-periodic box is left out: no
 * gas lies beyond it. Gas that entered the covered cells from an unlinked
 * cell since the last rebuild is still stored in that cell, so the largest
 * gas displacement of the partners is taken off.
 *
 * @param c The working-level #cell holding the star.
 * @param x The position of the star.
 * @param dim The size of the box.
 * @param periodic Is the box periodic?
 * @return The covered radius, at least 0, or FLT_MAX if every face is a wall.
 */
__attribute__((always_inline, nonnull)) INLINE static float
cell_radiation_covered_radius(const struct cell *c, const double x[3],
                              const double dim[3], const int periodic) {

  const struct cell *level = c->stars.radiation_level;

  float partner_drift;
  const float partner_width =
      cell_radiation_thinnest_partner_width(level, &partner_drift);

  double face_distance = DBL_MAX;
  for (int k = 0; k < 3; k++) {
    const double half_width = 0.5 * level->width[k];
    double dx = x[k] - (level->loc[k] + half_width);
    if (periodic) dx = nearest(dx, dim[k]);

    const int lower_is_wall = !periodic && level->loc[k] <= 0.;
    const int upper_is_wall =
        !periodic && level->loc[k] + level->width[k] >= dim[k];
    if (!lower_is_wall) face_distance = min(face_distance, half_width + dx);
    if (!upper_is_wall) face_distance = min(face_distance, half_width - dx);
  }
  if (face_distance == DBL_MAX) return FLT_MAX;

  const double covered = face_distance + partner_width - partner_drift;
  return covered > 0. ? (float)covered : 0.f;
}

/**
 * @brief Have sink particles in a pair of cells moved too much and require a
 * rebuild?
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_need_rebuild_for_sinks_pair(const struct cell *ci, const struct cell *cj) {

  /* Is the cut-off radius plus the max distance the parts in both cells have */
  /* moved larger than the cell size ? */
  /* Note ci->dmin == cj->dmin */
  if (max(kernel_gamma * ci->sinks.h_max, kernel_gamma * cj->hydro.h_max) +
          ci->sinks.dx_max_part + cj->hydro.dx_max_part >
      cj->dmin) {
    return 1;
  }
  return 0;
}

/**
 * @brief Have gas particles in a pair of cells moved too much, invalidating
 * the fixed-aperture gas-gas sink formation preparation loop's completeness
 * criterion (Fix B: cell_can_split_{pair,self}_hydro_task guarantees
 * r_cut < 0.5 * dmin at build time, this checks whether drift has since
 * eroded that margin)?
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @param r_cut The fixed aperture radius used by the formation loop.
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_need_rebuild_for_hydro_aperture_pair(const struct cell *ci,
                                          const struct cell *cj,
                                          const float r_cut) {

  /* Is the aperture plus the max distance the parts in both cells have moved
     larger than the cell size? Note ci->dmin == cj->dmin. */
  if (r_cut + ci->hydro.dx_max_part + cj->hydro.dx_max_part > cj->dmin) {
    return 1;
  }
  return 0;
}

/**
 * @brief Have star particles in a pair of cells moved too much and require a
 * rebuild?
 *
 * @param ci The first #cell.
 * @param cj The second #cell.
 */
__attribute__((always_inline, nonnull)) INLINE static int
cell_need_rebuild_for_black_holes_pair(const struct cell *ci,
                                       const struct cell *cj) {

  /* Is the cut-off radius plus the max distance the parts in both cells have */
  /* moved larger than the cell size ? */
  /* Note ci->dmin == cj->dmin */
  if (kernel_gamma * max(ci->black_holes.h_max, cj->hydro.h_max) +
          ci->black_holes.dx_max_part + cj->hydro.dx_max_part >
      cj->dmin) {
    return 1;
  }
  return 0;
}

/**
 * @brief Add a unique tag to a cell, mostly for MPI communications.
 *
 * This function locks the cell so that tags can be added concurrently.
 *
 * @param c The #cell to tag.
 */
__attribute__((always_inline)) INLINE static void cell_ensure_tagged(
    struct cell *c) {
#ifdef WITH_MPI

  lock_lock(&c->hydro.lock);
  if (c->mpi.tag < 0 &&
      (c->mpi.tag = atomic_inc(&cell_next_tag)) > cell_max_tag)
    error("Ran out of cell tags.");
  if (lock_unlock(&c->hydro.lock) != 0) {
    error("Failed to unlock cell.");
  }
#else
  error("SWIFT was not compiled with MPI enabled.");
#endif  // WITH_MPI
}

/**
 * @brief Allocate hydro sort memory for cell.
 *
 * @param c The #cell that will require sorting.
 * @param flags Cell flags.
 */
__attribute__((always_inline)) INLINE static void cell_malloc_hydro_sorts(
    struct cell *c, const int flags) {

  const int count = c->hydro.count;

  /* Have we already allocated something? */
  if (c->hydro.sort != NULL) {

    /* Start by counting how many dimensions we need
       and how many we already have */
    const int num_arrays_wanted =
        intrinsics_popcount(c->hydro.sort_allocated | flags);
    const int num_already_allocated =
        intrinsics_popcount(c->hydro.sort_allocated);

    /* Do we already have what we want? */
    if (num_arrays_wanted == num_already_allocated) return;

    /* Allocate memory for the new array */
    struct sort_entry *new_array = NULL;
    if ((new_array = (struct sort_entry *)swift_malloc(
             "hydro.sort", sizeof(struct sort_entry) * num_arrays_wanted *
                               (count + 1))) == NULL)
      error("Failed to allocate sort memory.");

    /* Now, copy the already existing arrays */
    int from = 0;
    int to = 0;
    for (int j = 0; j < 13; j++) {
      if (c->hydro.sort_allocated & (1 << j)) {
        memcpy(&new_array[to * (count + 1)], &c->hydro.sort[from * (count + 1)],
               sizeof(struct sort_entry) * (count + 1));
        ++from;
        ++to;
      } else if (flags & (1 << j)) {
        ++to;
        c->hydro.sort_allocated |= (1 << j);
      }
    }

    /* Swap the pointers */
    swift_free("hydro.sort", c->hydro.sort);
    c->hydro.sort = new_array;

  } else {

    c->hydro.sort_allocated = flags;

    /* Start by counting how many dimensions we need */
    const int num_arrays = intrinsics_popcount(flags);

    /* If there is anything, allocate enough memory */
    if (num_arrays) {
      if ((c->hydro.sort = (struct sort_entry *)swift_malloc(
               "hydro.sort",
               sizeof(struct sort_entry) * num_arrays * (count + 1))) == NULL)
        error("Failed to allocate sort memory.");
    }
  }
}

/**
 * @brief Free hydro sort memory for cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static void cell_free_hydro_sorts(
    struct cell *c) {

#ifdef NONE_SPH
  /* Nothing to do as we have no particles and hence no sorts */
#else
  if (c->hydro.sort != NULL) {
    swift_free("hydro.sort", c->hydro.sort);
    c->hydro.sort = NULL;
    c->hydro.sort_allocated = 0;
    c->hydro.sorted = 0;
  }
#endif
}

/**
 * @brief Returns the array of sorted indices for the gas particles of a given
 * cell along agiven direction.
 *
 * @param c The #cell.
 * @param sid the direction id.
 */
__attribute__((always_inline)) INLINE static struct sort_entry *
cell_get_hydro_sorts(const struct cell *c, const int sid) {

#ifdef SWIFT_DEBUG_CHECKS
  if (sid >= 13 || sid < 0) error("Invalid sid!");

  if (!(c->hydro.sort_allocated & (1 << sid)))
    error("Sort not allocated along direction %d", sid);
#endif

  /* We need to find at what position in the meta-array of
     sorts where the corresponding sid has been allocated since
     there might be gaps as we only allocated the directions that
     are in use.
     We create a mask with all the bits before the sid's one set to 1
     and apply it on the list of allocated directions. We then count
     the number of bits that are in the results to obtain the position
     of the correspondin sid in the meta-array */
  const int j = intrinsics_popcount(c->hydro.sort_allocated & ((1 << sid) - 1));

  /* Return the corresponding array */
  return &c->hydro.sort[j * (c->hydro.count + 1)];
}

/**
 * @brief Allocate stars sort memory for cell.
 *
 * @param c The #cell that will require sorting.
 * @param flags Cell flags.
 */
__attribute__((always_inline)) INLINE static void cell_malloc_stars_sorts(
    struct cell *c, const int flags) {

  const int count = c->stars.count;

  /* Have we already allocated something? */
  if (c->stars.sort != NULL) {

    /* Start by counting how many dimensions we need
       and how many we already have */
    const int num_arrays_wanted =
        intrinsics_popcount(c->stars.sort_allocated | flags);
    const int num_already_allocated =
        intrinsics_popcount(c->stars.sort_allocated);

    /* Do we already have what we want? */
    if (num_arrays_wanted == num_already_allocated) return;

    /* Allocate memory for the new array */
    struct sort_entry *new_array = NULL;
    if ((new_array = (struct sort_entry *)swift_malloc(
             "stars.sort", sizeof(struct sort_entry) * num_arrays_wanted *
                               (count + 1))) == NULL)
      error("Failed to allocate sort memory.");

    /* Now, copy the already existing arrays */
    int from = 0;
    int to = 0;
    for (int j = 0; j < 13; j++) {
      if (c->stars.sort_allocated & (1 << j)) {
        memcpy(&new_array[to * (count + 1)], &c->stars.sort[from * (count + 1)],
               sizeof(struct sort_entry) * (count + 1));
        ++from;
        ++to;
      } else if (flags & (1 << j)) {
        ++to;
        c->stars.sort_allocated |= (1 << j);
      }
    }

    /* Swap the pointers */
    swift_free("stars.sort", c->stars.sort);
    c->stars.sort = new_array;

  } else {

    c->stars.sort_allocated = flags;

    /* Start by counting how many dimensions we need */
    const int num_arrays = intrinsics_popcount(flags);

    /* If there is anything, allocate enough memory */
    if (num_arrays) {
      if ((c->stars.sort = (struct sort_entry *)swift_malloc(
               "stars.sort",
               sizeof(struct sort_entry) * num_arrays * (count + 1))) == NULL)
        error("Failed to allocate sort memory.");
    }
  }
}

/**
 * @brief Free stars sort memory for cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static void cell_free_stars_sorts(
    struct cell *c) {

#ifdef STARS_NONE
  /* Nothing to do as we have no particles and hence no sorts */
#else
  if (c->stars.sort != NULL) {
    swift_free("stars.sort", c->stars.sort);
    c->stars.sort = NULL;
    c->stars.sort_allocated = 0;
    c->stars.sorted = 0;
  }
#endif
}

/**
 * @brief Returns the array of sorted indices for the star particles of a given
 * cell along agiven direction.
 *
 * @param c The #cell.
 * @param sid the direction id.
 */
__attribute__((always_inline)) INLINE static struct sort_entry *
cell_get_stars_sorts(const struct cell *c, const int sid) {

#ifdef SWIFT_DEBUG_CHECKS
  if (sid >= 13 || sid < 0) error("Invalid sid!");

  if (!(c->stars.sort_allocated & (1 << sid)))
    error("Sort not allocated along direction %d", sid);
#endif

  /* We need to find at what position in the meta-array of
     sorts where the corresponding sid has been allocated since
     there might be gaps as we only allocated the directions that
     are in use.
     We create a mask with all the bits before the sid's one set to 1
     and apply it on the list of allocated directions. We then count
     the number of bits that are in the results to obtain the position
     of the correspondin sid in the meta-array */
  const int j = intrinsics_popcount(c->stars.sort_allocated & ((1 << sid) - 1));

  /* Return the corresponding array */
  return &c->stars.sort[j * (c->stars.count + 1)];
}

/**
 * @brief Free grid memory for cell.
 *
 * @param c The #cell.
 */
__attribute__((always_inline)) INLINE static void cell_free_grid(
    struct cell *c) {

#ifndef MOVING_MESH
  /* Nothing to do as we have no tessellations */
#else
#ifdef SWIFT_DEBUG_CHECKS
  if (c->grid.construction_level != c && c->grid.voronoi != NULL)
    error("Grid allocated, but not on grid construction level!");
#endif
  if (c->grid.construction_level == c) {
    if (c->grid.voronoi != NULL) {
      voronoi_destroy(c->grid.voronoi);
      c->grid.voronoi = NULL;
    }
  }
#endif
}

void cell_free_grid_rec(struct cell *c);

/**
 * @brief Check if a cell has a recv task of the given subtype.
 */
__attribute__((always_inline)) INLINE static struct task *cell_get_recv(
    const struct cell *c, enum task_subtypes subtype) {
#ifdef WITH_MPI
  struct link *l = c->mpi.recv;
  while (l != NULL && l->t->subtype != subtype) l = l->next;
  return (l != NULL) ? l->t : NULL;
#else
  return NULL;
#endif
}

/**
 * @brief Check if a cell has a send task of the given subtype to nodeID.
 */
__attribute__((always_inline)) INLINE static struct task *cell_get_send_task(
    const struct cell *c, enum task_subtypes subtype, int nodeID) {
#ifdef WITH_MPI
  struct link *l = c->mpi.send;
  while (l != NULL && !(l->t->subtype == subtype && l->t->cj->nodeID == nodeID))
    l = l->next;
  return (l != NULL) ? l->t : NULL;
#else
  return NULL;
#endif
}

/**
 * @brief Generate the cell ID for top level cells. Only used for debugging.
 *
 * Cell IDs are stored in the long long `cell->cellID`. Top level cells get
 * their index according to their location on the top level grid.
 * We have 15 bits set aside in `cell->cellID` for the top level cells. Hence
 * if we have more that 32^3 top level cells, the cell IDs won't be guaranteed
 * to be unique and reproducible between two runs, but only unique.
 *
 * @param c #cell to work with
 * @param s The #space
 */
__attribute__((always_inline)) INLINE void cell_assign_top_level_cell_index(
    struct cell *c, struct space *s) {

#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
  if (c->depth != 0 && c->subtype != cell_subtype_void) {
    error("assigning top level cell index to cell with depth > 0");
  } else {

    if (!s->with_zoom_region) {

      /* Unpack properties we'll need */
      const int *cdim = s->cdim;
      const double *iwidth = s->iwidth;

      if (cdim[0] * cdim[1] * cdim[2] > 32 * 32 * 32) {
        /* print warning only once */
        if (last_cell_id == 1ULL) {
          message(
              "WARNING: Got %d x %d x %d top level cells. "
              "Cell IDs are only guaranteed to be "
              "reproduceably unique if count is < 32^3",
              cdim[0], cdim[1], cdim[2]);
        }
        /* Do this in same line. Otherwise, bad things happen. */
        c->cellID = atomic_inc(&last_cell_id);
      } else {
        int i = (int)(c->loc[0] * iwidth[0] + 0.5);
        int j = (int)(c->loc[1] * iwidth[1] + 0.5);
        int k = (int)(c->loc[2] * iwidth[2] + 0.5);
        c->cellID = (unsigned long long)(cell_getid(cdim, i, j, k) + 1);
      }
      /* in both cases, keep track of first prodigy index */
      atomic_inc(&last_leaf_cell_id);
    } else {

      /* In the zoom case we assign 2 separate cell grids. These are stored in
       * s->cells_top with zoom cells first, followed by background cells.
       *
       * Therefore: zoom_cell_ids < background_cell_ids
       *
       * The offsets of each cell grid are stored for accessing the cells, but
       * this means cell ids are only reproducable if the total number of all
       * cells is less than 32^3. */

      /* Get the cdims */
      const int cdim[3] = {s->cdim[0], s->cdim[1], s->cdim[2]};
      const int zoom_cdim[3] = {s->zoom_props->cdim[0], s->zoom_props->cdim[1],
                                s->zoom_props->cdim[2]};

      if (((cdim[0] * cdim[1] * cdim[2]) +
           (zoom_cdim[0] * zoom_cdim[1] * zoom_cdim[2])) > 32 * 32 * 32) {
        /* print warning only once */
        if (last_cell_id == 1ULL) {
          message(
              "WARNING: Got (%d x %d x %d + %d x %d x %d) top "
              "level cells. "
              "Cell IDs are only guaranteed to be "
              "reproduceably unique if count is < 32^3",
              cdim[0], cdim[1], cdim[2], zoom_cdim[0], zoom_cdim[1],
              zoom_cdim[2]);
        }
        /* Do this in same line. Otherwise, bad things happen. */
        c->cellID = atomic_inc(&last_cell_id);
      } else {
        c->cellID = (unsigned long long)(cell_getid_from_pos(
            s, c->loc[0], c->loc[1], c->loc[2]));
      }
      /* in both cases, keep track of first prodigy index */
      atomic_inc(&last_leaf_cell_id);
    }
  }
#endif
}

/**
 * @brief Generate the cell ID for progeny cells. Only used for debugging.
 *
 * Cell IDs are stored in the unsigned long long `cell->cellID`.
 * We have 15 bits set aside in `cell->cellID` for the top level cells, with
 * 49 remaining. Each progeny cell gets a unique ID by inheriting
 * its parent ID and adding 3 bits on the left side, which are set according
 * to the progeny's location within its parent cell. Finally, a 1 is set as the
 * leading bit such that all recursive children with index (000) are still
 * recognized as such. This allows us to give IDs to 16 levels of depth
 * uniquely.
 * If the depth exceeds 16, we use the old scheme where we just add up a
 * counter, which is not a reproducible way of giving IDs to cells, but
 * guarantees uniqueness.
 */
__attribute__((always_inline)) INLINE void cell_assign_cell_index(
    struct cell *c, const struct cell *parent) {

#if defined(SWIFT_DEBUG_CHECKS) || defined(SWIFT_CELL_GRAPH)
  if (c->depth == 0) error("assigning progeny cell index to top level cell.");
  if (c->depth > 16 || last_cell_id > 1ULL) {
    /* last_cell_id > 1 => too many top level cells for clever IDs */
    if (last_cell_id == 1ULL) { /* warning not yet printed; do it only once */
      message(
          "WARNING: Got depth %d > 16."
          "IDs are only guaranteed unique if depth <= 16",
          c->depth);
      last_cell_id += 1ULL;
    }
    /* Do this in same line. Otherwise, bad things happen. */
    c->cellID = atomic_inc(&last_leaf_cell_id);
  } else {
    /* we're good to go for unique IDs */
    /* first inherit the parent's ID */
    unsigned long long child_id = parent->cellID;

    /* if parent isn't top level cell, we have to
     * remove the marker (leading 1) of the previous depth first,
     * as we're going to add 3 bits for this new depth at that
     * position in the variable now. So turn that leading 1 into a 0 */
    if (c->depth > 1) child_id &= ~(1ULL << ((c->depth - 1) * 3 + 15));

    /* Now add marker (leading 1) for this depth 3 bits further to the left*/
    child_id |= 1ULL << (15 + c->depth * 3);

    /* get progeny index in parent cell */
    unsigned long long local_id = 0LL;
    if (c->loc[0] > parent->loc[0]) local_id |= 1LL;
    if (c->loc[1] > parent->loc[1]) local_id |= 2LL;
    if (c->loc[2] > parent->loc[2]) local_id |= 4LL;
    local_id <<= (15 + (c->depth - 1) * 3);

    /* add progeny index to cell index */
    child_id |= local_id;

    c->cellID = child_id;
  }

#endif
}

/**
 * @brief Set the depth_h field of a #part.
 *
 * @param p The #part.
 * @param leaf_cell The leaf cell where the particle is located.
 */
__attribute__((always_inline)) static INLINE void cell_set_part_h_depth(
    struct part *p, const struct cell *leaf_cell) {

  const float h = p->h;
  const struct cell *c = leaf_cell;

#ifdef SWIFT_DEBUG_CHECKS
  if (leaf_cell->split) error("Running on an unsplit cell!");
#endif

  /* Case where h is much smaller than the leaf cell itself */
  if (h < c->h_min_allowed) {
    p->depth_h = c->depth;
    return;
  }

  /* Climb the tree to find the correct level */
  while (c != NULL) {
    if (h >= c->h_min_allowed && h < c->h_max_allowed) {
      p->depth_h = c->depth;
      return;
    }
    c = c->parent;
  }

#ifdef SWIFT_DEBUG_CHECKS
  error("Could not find an appropriate depth! (%s/%s)",
        cellID_names[leaf_cell->type], subcellID_names[leaf_cell->subtype]);
#endif
}

/**
 * @brief Set the depth_h field of a #sink.
 *
 * @param sp The #sink.
 * @param leaf_cell The leaf cell where the particle is located.
 */
__attribute__((always_inline)) static INLINE void cell_set_sink_h_depth(
    struct sink *sp, const struct cell *leaf_cell) {

  const float h = sp->h;
  const struct cell *c = leaf_cell;

#ifdef SWIFT_DEBUG_CHECKS
  if (leaf_cell->split) error("Running on an unsplit cell!");
#endif

  /* Case where h is much smaller than the leaf cell itself */
  if (h < c->h_min_allowed) {
    sp->depth_h = c->depth;
    return;
  }

  /* Climb the tree to find the correct level */
  while (c != NULL) {
    if (h >= c->h_min_allowed && h < c->h_max_allowed) {
      sp->depth_h = c->depth;
      return;
    }
    c = c->parent;
  }
#ifdef SWIFT_DEBUG_CHECKS
  error("Could not find an appropriate depth!");
#endif
}

/**
 * @brief Set the depth_h field of a #spart.
 *
 * @param sp The #spart.
 * @param leaf_cell The leaf cell where the particle is located.
 */
__attribute__((always_inline)) static INLINE void cell_set_spart_h_depth(
    struct spart *sp, const struct cell *leaf_cell) {

  const float h = sp->h;
  const struct cell *c = leaf_cell;

#ifdef SWIFT_DEBUG_CHECKS
  if (leaf_cell->split) error("Running on an unsplit cell!");
#endif

  /* Case where h is much smaller than the leaf cell itself */
  if (h < c->h_min_allowed) {
    sp->depth_h = c->depth;
    return;
  }

  /* Climb the tree to find the correct level */
  while (c != NULL) {
    if (h >= c->h_min_allowed && h < c->h_max_allowed) {
      sp->depth_h = c->depth;
      return;
    }
    c = c->parent;
  }
#ifdef SWIFT_DEBUG_CHECKS
  error("Could not find an appropriate depth!");
#endif
}

/**
 * @brief Set the depth_h field of a #bpart.
 *
 * @param bp The #bpart.
 * @param leaf_cell The leaf cell where the particle is located.
 */
__attribute__((always_inline)) static INLINE void cell_set_bpart_h_depth(
    struct bpart *bp, const struct cell *leaf_cell) {

  const float h = bp->h;
  const struct cell *c = leaf_cell;

#ifdef SWIFT_DEBUG_CHECKS
  if (leaf_cell->split) error("Running on an unsplit cell!");
#endif

  /* Case where h is much smaller than the leaf cell itself */
  if (h < c->h_min_allowed) {
    bp->depth_h = c->depth;
    return;
  }

  /* Climb the tree to find the correct level */
  while (c != NULL) {
    if (h >= c->h_min_allowed && h < c->h_max_allowed) {
      bp->depth_h = c->depth;
      return;
    }
    c = c->parent;
  }
#ifdef SWIFT_DEBUG_CHECKS
  error("Could not find an appropriate depth!");
#endif
}

/**
 * @brief Does this cell overlap the zoom region?
 *
 * This will test if there is any overlap whatsoever between the zoom boundaries
 * and the cell boundaries.
 *
 * @param c The #cell.
 * @param s The #space.
 */
__attribute__((always_inline)) INLINE static int zoom_cell_overlaps_zoom_region(
    const struct cell *c, const struct space *s) {

  /* Simple tolerance to suppress FP noise */
  const double tol = 1e-6 * s->zoom_props->dim[0];

  /* Cell boundaries */
  const double cell_min[3] = {c->loc[0], c->loc[1], c->loc[2]};
  const double cell_max[3] = {c->loc[0] + c->width[0], c->loc[1] + c->width[1],
                              c->loc[2] + c->width[2]};

  /* Zoom region boundaries */
  const double zoom_min[3] = {s->zoom_props->region_lower_bounds[0],
                              s->zoom_props->region_lower_bounds[1],
                              s->zoom_props->region_lower_bounds[2]};
  const double zoom_max[3] = {s->zoom_props->region_upper_bounds[0],
                              s->zoom_props->region_upper_bounds[1],
                              s->zoom_props->region_upper_bounds[2]};

  /* Calculate overlap in each dimension */
  const double overlap_x =
      fmin(cell_max[0], zoom_max[0]) - fmax(cell_min[0], zoom_min[0]);
  const double overlap_y =
      fmin(cell_max[1], zoom_max[1]) - fmax(cell_min[1], zoom_min[1]);
  const double overlap_z =
      fmin(cell_max[2], zoom_max[2]) - fmax(cell_min[2], zoom_min[2]);

  /* Check if overlap lengths are positive */
  return (overlap_x > tol) && (overlap_y > tol) && (overlap_z > tol);
}

/**
 * @brief Is this cell entirely inside the zoom region?
 *
 * @param c The #cell.
 * @param s The #space.
 */
__attribute__((always_inline)) INLINE static int zoom_cell_inside_zoom_region(
    const struct cell *c, const struct space *s) {

  /* Cell boundaries */
  const double cell_min[3] = {c->loc[0], c->loc[1], c->loc[2]};
  const double cell_max[3] = {c->loc[0] + c->width[0], c->loc[1] + c->width[1],
                              c->loc[2] + c->width[2]};

  /* Zoom region boundaries */
  const double zoom_min[3] = {s->zoom_props->region_lower_bounds[0],
                              s->zoom_props->region_lower_bounds[1],
                              s->zoom_props->region_lower_bounds[2]};
  const double zoom_max[3] = {s->zoom_props->region_upper_bounds[0],
                              s->zoom_props->region_upper_bounds[1],
                              s->zoom_props->region_upper_bounds[2]};

  /* Check if the cell is entirely inside the zoom region */
  return (cell_min[0] >= zoom_min[0] && cell_min[1] >= zoom_min[1] &&
          cell_min[2] >= zoom_min[2] && cell_max[0] <= zoom_max[0] &&
          cell_max[1] <= zoom_max[1] && cell_max[2] <= zoom_max[2]);
}
#endif /* SWIFT_CELL_H */
