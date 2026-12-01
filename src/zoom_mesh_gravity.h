/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Will J. Roper (w.roper@sussex.ac.uk).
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
#ifndef SWIFT_ZOOM_MESH_GRAVITY_H
#define SWIFT_ZOOM_MESH_GRAVITY_H

/* Config parameters. */
#include <config.h>

/* Local headers. */
#include "cell.h"
#include "gravity_properties.h"
#include "inline.h"

/* Standard headers. */
#include <stddef.h>
#include <stdio.h>

/* Forward declarations. */
struct space;
struct swift_params;
struct threadpool;

/**
 * @brief Data structure for the high-resolution zoom gravity mesh.
 */
struct zoom_pm_mesh {

  /*! Is the zoom mesh enabled? */
  int enabled;

  /*! The number of threads used by the FFTW library */
  int nr_threads;

  /*! Use FFTW-MPI slab decomposition, matching the global mesh option */
  int distributed_mesh;

  /*! Use private cell patches instead of per-particle atomic writes */
  int use_local_patches;

  /*! Number of background top-level cell shells around the zoom region */
  int buffer_cells;

  /*! Requested number of mesh cells along the longest covered axis */
  int side_length;

  /*! Number of mesh cells along each axis */
  int N[3];

  /*! Lower corner of the mesh in box coordinates */
  double loc[3];

  /*! Side-length of the mesh region along each axis */
  double dim[3];

  /*! Conversion factor between box and mesh size (the same on all axes) */
  double cell_fac;

  /*! Lower bound of the region in which forces can be interpolated */
  double active_min[3];

  /*! Upper bound of the region in which forces can be interpolated */
  double active_max[3];

  /*! Scale over which we smooth the forces */
  double r_s;

  /*! Inverse of the scale over which we smooth the forces */
  double r_s_inv;

  /*! Distance beyond which tree forces are handled by the zoom mesh */
  double r_cut_max;

  /*! Distance below which tree forces are retained */
  double r_cut_min;

  /*! Gravity properties used by the interactions covered by this mesh */
  struct gravity_props grav_props;

  /*! Largest covered softening already reported as exceeding r_s */
  double max_softening_reported;

  /*! Full zero-padded mesh used as density and potential field */
  double *potential_global;

  /*! Fourier transform of the static isolated-convolution kernel */
  void *kernel_fft;
};

/**
 * @brief Returns the 1D index of a cell in the zero-padded zoom mesh.
 *
 * The zero-padded mesh has 2 N[i] cells along axis i and is stored in
 * row-major order. As in row_major_id_periodic(), indices wrap around along
 * each axis.
 *
 * @param i Index along x.
 * @param j Index along y.
 * @param k Index along z.
 * @param N Number of cells of the active zoom mesh along each axis.
 */
__attribute__((always_inline)) INLINE static size_t zoom_mesh_padded_id(
    const int i, const int j, const int k, const int N[3]) {

  const int M[3] = {2 * N[0], 2 * N[1], 2 * N[2]};
  const size_t i_wrap = (size_t)((i + M[0]) % M[0]);
  const size_t j_wrap = (size_t)((j + M[1]) % M[1]);
  const size_t k_wrap = (size_t)((k + M[2]) % M[2]);

  return (i_wrap * M[1] + j_wrap) * M[2] + k_wrap;
}

/**
 * @brief Is a cell fully inside the zoom mesh bounds?
 *
 * @param mesh The #zoom_pm_mesh.
 * @param c The #cell.
 * @return 1 if the full cell is inside the mesh, 0 otherwise.
 */
__attribute__((always_inline, nonnull)) INLINE static int
zoom_mesh_cell_is_inside(const struct zoom_pm_mesh *mesh,
                         const struct cell *c) {

  for (int i = 0; i < 3; ++i) {
    if (c->loc[i] < mesh->active_min[i]) return 0;
    if (c->loc[i] + c->width[i] > mesh->active_max[i]) return 0;
  }

  return 1;
}

/**
 * @brief Is a cell fully covered by the high-resolution zoom mesh?
 *
 * @param mesh The #zoom_pm_mesh (can be NULL).
 * @param c The #cell.
 * @return 1 if the cell is fully covered by the zoom mesh, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int zoom_mesh_cell_is_covered(
    const struct zoom_pm_mesh *mesh, const struct cell *c) {

  /* Disabled or absent meshes cannot cover any cell. */
  if (mesh == NULL || !mesh->enabled) return 0;

  /* Long-range gravity can interact at the top level, so the cell's top-level
   * cell has to be inside the zoom mesh too. */
  return zoom_mesh_cell_is_inside(mesh, c->top) &&
         zoom_mesh_cell_is_inside(mesh, c);
}

/**
 * @brief Are two cells fully covered by the high-resolution zoom mesh?
 *
 * @param mesh The #zoom_pm_mesh (can be NULL).
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @return 1 if both cells are fully covered by the zoom mesh, 0 otherwise.
 */
__attribute__((always_inline)) INLINE static int zoom_mesh_cells_are_covered(
    const struct zoom_pm_mesh *mesh, const struct cell *ci,
    const struct cell *cj) {

  return zoom_mesh_cell_is_covered(mesh, ci) &&
         zoom_mesh_cell_is_covered(mesh, cj);
}

/**
 * @brief Returns the gravity properties to use for a pair of cells.
 *
 * @param mesh The #zoom_pm_mesh (can be NULL).
 * @param props The global #gravity_props.
 * @param ci The first #cell.
 * @param cj The second #cell.
 * @return The properties with the smoothing scale of the mesh covering the
 * pair.
 */
__attribute__((always_inline)) INLINE static const struct gravity_props *
zoom_mesh_get_gravity_props(const struct zoom_pm_mesh *mesh,
                            const struct gravity_props *props,
                            const struct cell *ci, const struct cell *cj) {

  return zoom_mesh_cells_are_covered(mesh, ci, cj) ? &mesh->grav_props : props;
}

/* Prototypes. */
void zoom_mesh_init(struct zoom_pm_mesh *mesh, struct swift_params *params,
                    const struct gravity_props *props, const struct space *s,
                    const int nr_threads, const int verbose);
void zoom_mesh_init_no_mesh(struct zoom_pm_mesh *mesh);
void zoom_mesh_clean(struct zoom_pm_mesh *mesh);
void zoom_mesh_allocate(struct zoom_pm_mesh *mesh);
void zoom_mesh_free(struct zoom_pm_mesh *mesh);
void zoom_mesh_regrid(struct zoom_pm_mesh *mesh, const struct space *s);
void zoom_mesh_update_gravity_props(struct zoom_pm_mesh *mesh,
                                    const struct gravity_props *props);
void zoom_mesh_check_geometry(const struct zoom_pm_mesh *mesh,
                              const struct space *s);
void zoom_mesh_report_softening_gparts(const struct zoom_pm_mesh *mesh,
                                       const struct space *s);
double zoom_mesh_check_softening(struct zoom_pm_mesh *mesh,
                                 const struct space *s);
void zoom_mesh_compute_potential(struct zoom_pm_mesh *mesh,
                                 const struct space *s, struct threadpool *tp,
                                 int verbose);
double zoom_mesh_CIC_deconvolution(const int kx, const int ky, const int kz,
                                   const int N[3]);
void zoom_mesh_struct_dump(const struct zoom_pm_mesh *mesh, FILE *stream);
void zoom_mesh_struct_restore(struct zoom_pm_mesh *mesh, FILE *stream);

#endif /* SWIFT_ZOOM_MESH_GRAVITY_H */
