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

/* Config parameters. */
#include <config.h>

/* MPI headers. */
#ifdef WITH_MPI
#include <mpi.h>
#endif

/* This object's header. */
#include "zoom_mesh_gravity_mpi.h"

/* Local includes. */
#include "active.h"
#include "debug.h"
#include "engine.h"
#include "error.h"
#include "exchange_structs.h"
#include "lock.h"
#include "mesh_gravity_patch.h"
#include "mesh_gravity_sort.h"
#include "neutrino.h"
#include "part.h"
#include "periodic.h"
#include "row_major_id.h"
#include "space.h"
#include "threadpool.h"
#include "zoom_mesh_gravity.h"

/**
 * @brief Initialize a mesh patch to cover a cell on the zoom mesh
 *
 * Zoom mesh equivalent of pm_mesh_patch_init(). The patch coordinates are
 * indices into the zero-padded zoom mesh and the particles are not wrapped.
 *
 * @param patch A pointer to the mesh patch
 * @param mesh The #zoom_pm_mesh
 * @param cell The cell which the mesh should cover
 * @param boundary_size Size of the boundary layer to include
 */
static void zoom_mesh_patch_init(struct pm_mesh_patch *patch,
                                 const struct zoom_pm_mesh *mesh,
                                 const struct cell *cell,
                                 const int boundary_size) {

  const int gcount = cell->grav.count;
  const struct gpart *gparts = cell->grav.parts;
  const double fac = mesh->cell_fac;

  /* The zoom mesh can have a different number of cells along each axis, so
   * the patch is never mapped onto it using this single side-length */
  patch->N = -1;
  patch->fac = fac;

  /* No wrapping on the isolated mesh, positions are relative to its corner */
  for (int i = 0; i < 3; i++) {
    patch->wrap_min[i] = 0.;
    patch->wrap_max[i] = mesh->dim[i];
  }

  /* Find the extent of the particle distribution in the cell */
  double pos_min[3];
  double pos_max[3];
  for (int i = 0; i < 3; i++) {
    pos_min[i] = patch->wrap_max[i];
    pos_max[i] = patch->wrap_min[i];
  }
  for (int ipart = 0; ipart < gcount; ipart++) {

    const struct gpart *gp = &gparts[ipart];

    if (gp->time_bin == time_bin_inhibited) continue;

    for (int i = 0; i < 3; i++) {
      const double pos = gp->x[i] - mesh->loc[i];
      if (pos < pos_min[i]) pos_min[i] = pos;
      if (pos > pos_max[i]) pos_max[i] = pos;
    }
  }

  /* Determine the integer size and coordinates of the mesh */
  int num_cells = 1;
  for (int i = 0; i < 3; i++) {
    patch->mesh_min[i] = floor(pos_min[i] * fac) - boundary_size;
    /* CIC interpolation requires one extra element in the positive direction */
    patch->mesh_max[i] = floor(pos_max[i] * fac) + boundary_size + 1;
    patch->mesh_size[i] = patch->mesh_max[i] - patch->mesh_min[i] + 1;
    num_cells *= patch->mesh_size[i];
  }

  /* Allocate the mesh */
  if (swift_memalign("mesh_patch", (void **)&patch->mesh, SWIFT_CACHE_ALIGNMENT,
                     num_cells * sizeof(double)) != 0) {
    error("Failed to allocate array for mesh patch!");
  }
}

/**
 * @brief Accumulate contributions from cell to the zoom mesh density field
 *
 * Zoom mesh equivalent of accumulate_cell_to_local_patch().
 *
 * Allocates a temporary mesh which covers the top level cell and
 * accumulates mass contributions to this mesh.
 *
 * @param mesh The #zoom_pm_mesh
 * @param cell The #cell containing the particles.
 * @param patch The local mesh patch
 * @param nu_model Struct with neutrino constants
 *
 */
void zoom_mesh_accumulate_cell_to_local_patch(
    const struct zoom_pm_mesh *mesh, const struct cell *cell,
    struct pm_mesh_patch *patch, const struct neutrino_model *nu_model) {

  /* If the cell is empty, then there's nothing to do
     (and the code to find the extent of the cell would fail) */
  if (cell->grav.count == 0) return;

  const double fac = mesh->cell_fac;

  /* Initialise the local mesh patch */
  zoom_mesh_patch_init(patch, mesh, cell, /*boundary_size=*/1);
  pm_mesh_patch_zero(patch);

  /* Loop over particles in this cell */
  for (int ipart = 0; ipart < cell->grav.count; ipart++) {

    const struct gpart *gp = &(cell->grav.parts[ipart]);

    /* Position relative to the corner of the zoom mesh */
    const double pos_x = gp->x[0] - mesh->loc[0];
    const double pos_y = gp->x[1] - mesh->loc[1];
    const double pos_z = gp->x[2] - mesh->loc[2];

    /* Workout the CIC coefficients */
    int i = (int)floor(fac * pos_x);
    const double dx = fac * pos_x - i;
    const double tx = 1. - dx;

    int j = (int)floor(fac * pos_y);
    const double dy = fac * pos_y - j;
    const double ty = 1. - dy;

    int k = (int)floor(fac * pos_z);
    const double dz = fac * pos_z - k;
    const double tz = 1. - dz;

#ifdef SWIFT_DEBUG_CHECKS
    if (i < 0 || i >= mesh->N[0]) error("Invalid gpart position in x");
    if (j < 0 || j >= mesh->N[1]) error("Invalid gpart position in y");
    if (k < 0 || k >= mesh->N[2]) error("Invalid gpart position in z");
#endif

    /* Get coordinates within the mesh patch */
    const int ii = i - patch->mesh_min[0];
    const int jj = j - patch->mesh_min[1];
    const int kk = k - patch->mesh_min[2];

    /* Compute weight (for neutrino delta-f weighting) */
    double weight = 1.0;
    if (gp->type == swift_type_neutrino) {
      gpart_neutrino_weight_mesh_only(gp, nu_model, &weight);
    }

    /* Accumulate contributions to the local mesh patch */
    const double mass = gp->mass;
    const double value = mass * weight;
    pm_mesh_patch_CIC_set(patch, ii, jj, kk, tx, ty, tz, dx, dy, dz, value);
  }
}

#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)

/**
 * @brief Returns the side-length of the cubic mesh used to label the cells of
 * the zero-padded zoom mesh.
 *
 * The routines sorting mesh cells by x coordinate are shared with the global
 * mesh and assume a cubic mesh. The cells of the zero-padded zoom mesh are
 * hence labelled by their index in the cubic mesh with the side-length of the
 * longest axis, of which the zero-padded zoom mesh is a sub-volume.
 *
 * @param mesh The #zoom_pm_mesh
 */
__attribute__((always_inline)) INLINE static int zoom_mesh_key_size(
    const struct zoom_pm_mesh *mesh) {
  return 2 * max3(mesh->N[0], mesh->N[1], mesh->N[2]);
}

/**
 * @brief Returns the key of a cell of the zero-padded zoom mesh.
 *
 * Zoom mesh equivalent of row_major_id_periodic_size_t_padded(). The indices
 * wrap around the zero-padded zoom mesh along each axis and the key can be
 * passed to get_xcoord_from_padded_row_major_id() together with
 * zoom_mesh_key_size().
 *
 * @param i Index along x.
 * @param j Index along y.
 * @param k Index along z.
 * @param mesh The #zoom_pm_mesh
 */
__attribute__((always_inline)) INLINE static size_t zoom_mesh_cell_key(
    const int i, const int j, const int k, const struct zoom_pm_mesh *mesh) {

  const int M[3] = {2 * mesh->N[0], 2 * mesh->N[1], 2 * mesh->N[2]};

  return row_major_id_periodic_size_t_padded(
      (i + M[0]) % M[0], (j + M[1]) % M[1], (k + M[2]) % M[2],
      zoom_mesh_key_size(mesh));
}

/**
 * @brief Convert the key of a zero-padded zoom mesh cell to an index in the
 * local slice of the mesh.
 *
 * Zoom mesh equivalent of get_index_in_local_slice(). The local slice is the
 * FFTW-padded array of size local_n0 * M[1] * 2*(M[2]/2+1) with M[i] = 2 N[i].
 *
 * @param key The key returned by zoom_mesh_cell_key().
 * @param mesh The #zoom_pm_mesh
 * @param slice_offset Index of the first slice on this rank
 */
__attribute__((always_inline)) INLINE static size_t
zoom_mesh_key_to_local_slice(const size_t key, const struct zoom_pm_mesh *mesh,
                             const int slice_offset) {

  /* Last two dimensions of the padded cubic mesh the key refers to */
  const size_t key_Nj = zoom_mesh_key_size(mesh);
  const size_t key_Nk = 2 * (key_Nj / 2 + 1);

  /* Recover the coordinates of the cell */
  const size_t i = key / (key_Nj * key_Nk);
  const size_t j = (key % (key_Nj * key_Nk)) / key_Nk;
  const size_t k = key % key_Nk;

  /* Last two dimensions of the padded zoom mesh */
  const size_t Nj = 2 * mesh->N[1];
  const size_t Nk = 2 * (mesh->N[2] + 1);

  return ((i - (size_t)slice_offset) * Nj + j) * Nk + k;
}

/**
 * @brief Shared information about the mesh to be used by all the threads in the
 * pool.
 */
struct zoom_accumulate_mapper_data {
  const struct cell *cells;
  const int *local_cells;
  struct pm_mesh_patch *local_patches;
  const struct zoom_pm_mesh *mesh;
  struct neutrino_model *nu_model;
};

/**
 * @brief Threadpool mapper function for the zoom mesh CIC assignment of a cell.
 *
 * @param map_data A chunk of the list of local cells.
 * @param num The number of cells in the chunk.
 * @param extra The information about the mesh and cells.
 */
static void zoom_accumulate_cell_to_local_patches_mapper(void *map_data,
                                                         int num, void *extra) {

  /* Unpack the shared information */
  const struct zoom_accumulate_mapper_data *data =
      (struct zoom_accumulate_mapper_data *)extra;
  const struct cell *cells = data->cells;
  const struct zoom_pm_mesh *mesh = data->mesh;
  const struct neutrino_model *nu_model = data->nu_model;

  /* Pointer to the chunk to be processed */
  int *local_cells = (int *)map_data;

  /* Start at the same position in the list of local patches */
  const size_t offset = local_cells - data->local_cells;
  struct pm_mesh_patch *local_patches = data->local_patches + offset;

  /* Loop over the elements assigned to this thread */
  for (int i = 0; i < num; ++i) {

    /* Pointer to local cell */
    const struct cell *c = &cells[local_cells[i]];

    /* Skip empty cells */
    if (c->grav.count == 0) continue;

    /* Skip cells not covered by the zoom mesh */
    if (!zoom_mesh_cell_is_covered(mesh, c)) continue;

    /* Assign this cell's content to the mesh */
    zoom_mesh_accumulate_cell_to_local_patch(mesh, c, &local_patches[i],
                                             nu_model);
  }
}

/**
 * @brief Flatten the local patches into an array of (key, value) pairs
 *
 * Zoom mesh equivalent of mesh_patches_to_sorted_array().
 *
 * @param mesh The #zoom_pm_mesh
 * @param local_patches The array of local patches.
 * @param nr_patches The number of local patches.
 * @param array The array of mesh cells to fill.
 * @param size The size of the array.
 */
static void zoom_mesh_patches_to_sorted_array(
    const struct zoom_pm_mesh *mesh, const struct pm_mesh_patch *local_patches,
    const int nr_patches, struct mesh_key_value_rho *array, const size_t size) {

  size_t count = 0;
  for (int p = 0; p < nr_patches; ++p) {
    const struct pm_mesh_patch *patch = &local_patches[p];

    /* Loop over all cells in the patch */
    for (int i = 0; i < patch->mesh_size[0]; i++) {
      for (int j = 0; j < patch->mesh_size[1]; j++) {
        for (int k = 0; k < patch->mesh_size[2]; k++) {

          /* Find array index in the mesh patch */
          const int local_index = pm_mesh_patch_index(patch, i, j, k);

          /* Find index in the zero-padded mesh */
          const size_t global_index =
              zoom_mesh_cell_key(i + patch->mesh_min[0], j + patch->mesh_min[1],
                                 k + patch->mesh_min[2], mesh);

          /* Get the value */
          const double value = patch->mesh[local_index];

          /* Store everything in the flattened array using
           * the global index as a key */
          array[count].value = value;
          array[count].key = global_index;

          ++count;
        }
      }
    }
  }

  /* quick check... */
  if (count != size) error("Error flattening the mesh patches!");
}

#endif

/**
 * @brief Accumulate local contributions to the zoom mesh density field
 *
 * Zoom mesh equivalent of mpi_mesh_accumulate_gparts_to_local_patches().
 *
 * Fill the array of local patches with the data corresponding
 * to the local top-level cells covered by the zoom mesh.
 * The patches are stored in the order of the space->local_cells_top list.
 *
 * @param tp The #threadpool object.
 * @param mesh The #zoom_pm_mesh
 * @param s The #space containing the particles.
 * @param local_patches The array of *local* mesh patches.
 *
 */
void zoom_mpi_mesh_accumulate_gparts_to_local_patches(
    struct threadpool *tp, const struct zoom_pm_mesh *mesh,
    const struct space *s, struct pm_mesh_patch *local_patches) {

#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)
  const int *local_cells = s->local_cells_top;
  const int nr_local_cells = s->nr_local_cells;

  /* Gather some neutrino constants if using delta-f weighting on the mesh */
  struct neutrino_model nu_model;
  bzero(&nu_model, sizeof(struct neutrino_model));
  if (s->e->neutrino_properties->use_delta_f_mesh_only) {
    gather_neutrino_consts(s, &nu_model);
  }

  /* Use the threadpool to parallelize over cells */
  struct zoom_accumulate_mapper_data data;
  data.cells = s->cells_top;
  data.local_cells = local_cells;
  data.local_patches = local_patches;
  data.mesh = mesh;
  data.nu_model = &nu_model;
  threadpool_map(tp, zoom_accumulate_cell_to_local_patches_mapper,
                 (void *)local_cells, nr_local_cells, sizeof(int),
                 threadpool_auto_chunk_size, (void *)&data);

#else
  error("FFTW MPI not found - unable to use distributed mesh");
#endif
}

/**
 * @brief Convert the array of local patches to a slab-distributed zoom mesh
 *
 * Zoom mesh equivalent of mpi_mesh_local_patches_to_slices(), for a mesh with
 * a different number of cells along each axis.
 *
 * For FFTW each rank needs to hold a slice of the full mesh.
 * This routine does the necessary communication to convert
 * the per-rank local patches into a slab-distributed mesh.
 *
 * This function will clean the memory allocated by each of the entry
 * in the local_patches array.
 *
 * @param mesh The #zoom_pm_mesh
 * @param local_n0 The thickness of the slice to store on this rank
 * @param local_patches The array of local patches.
 * @param nr_patches The number of local patches.
 * @param rho_slice Pointer to the output data buffer.
 * @param tp The #threadpool object.
 * @param verbose Are we talkative?
 */
void zoom_mpi_mesh_local_patches_to_slices(
    const struct zoom_pm_mesh *mesh, const int local_n0,
    struct pm_mesh_patch *local_patches, const int nr_patches,
    double *rho_slice, struct threadpool *tp, const int verbose) {

#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)

  /* The size of the cubic mesh the keys of the mesh cells refer to */
  const int N = zoom_mesh_key_size(mesh);

  /* Determine rank, number of ranks */
  int nr_nodes, nodeID;
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);
  MPI_Comm_rank(MPI_COMM_WORLD, &nodeID);

  ticks tic = getticks();

  /* Count the total number of mesh cells we have.
   *
   * Note: There might be duplicates. We don't care at this point. */
  size_t count = 0;
  for (int i = 0; i < nr_patches; ++i) {
    const struct pm_mesh_patch *p = &local_patches[i];
    count += p->mesh_size[0] * p->mesh_size[1] * p->mesh_size[2];
  }

  /* Create an array to contain all the individual mesh cells we have
   * on this node. For now, this is in random order */
  struct mesh_key_value_rho *mesh_sendbuf_unsorted;
  if (swift_memalign("mesh_sendbuf_unsorted", (void **)&mesh_sendbuf_unsorted,
                     SWIFT_CACHE_ALIGNMENT,
                     count * sizeof(struct mesh_key_value_rho)) != 0) {
    error("Failed to allocate array for unsorted mesh send buffer!");
  }

  /* Make an array with the (key, value) pairs from the mesh patches.
   *
   * We're going to distribute them between ranks according to their
   * x coordinate, so we later need to put them in order of destination rank. */
  zoom_mesh_patches_to_sorted_array(mesh, local_patches, nr_patches,
                                    mesh_sendbuf_unsorted, count);

  if (verbose) {
    message(" - Converting mesh patches to array took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }

  /* Clean the local patches array */
  for (int i = 0; i < nr_patches; ++i) {
    pm_mesh_patch_clean(&local_patches[i]);
  }

  tic = getticks();

  /* Now, create space for a sorted version of the array of mesh cells */
  struct mesh_key_value_rho *mesh_sendbuf;
  if (swift_memalign("mesh_sendbuf", (void **)&mesh_sendbuf,
                     SWIFT_CACHE_ALIGNMENT,
                     count * sizeof(struct mesh_key_value_rho)) != 0) {
    error("Failed to allocate array for unsorted mesh send buffer!");
  }

  size_t *sorted_offsets = (size_t *)malloc(N * sizeof(size_t));

  /* Do a bucket sort of the mesh elements to have them sorted
   * by global x-coordinate (note we don't care about y,z at this stage)
   * Also reover the offsets where we switch from one bin to the next */
  bucket_sort_mesh_key_value_rho(mesh_sendbuf_unsorted, count, N, tp,
                                 mesh_sendbuf, sorted_offsets);

  /* Let's free the unsorted array to keep things lean */
  swift_free("mesh_sendbuf_unsorted", mesh_sendbuf_unsorted);
  mesh_sendbuf_unsorted = NULL;

  if (verbose) {
    message(" - Sorting of mesh cells took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }

  tic = getticks();

  /* Get width of the slice on each rank */
  int *slice_width = (int *)malloc(sizeof(int) * nr_nodes);
  MPI_Allgather(&local_n0, 1, MPI_INT, slice_width, 1, MPI_INT, MPI_COMM_WORLD);

  /* Determine offset to the slice on each rank */
  int *slice_offset = (int *)malloc(sizeof(int) * nr_nodes);
  slice_offset[0] = 0;
  for (int i = 1; i < nr_nodes; i++) {
    slice_offset[i] = slice_offset[i - 1] + slice_width[i - 1];
  }

  /* Compute how many elements are to be sent to each rank */
  size_t *nr_send = (size_t *)calloc(nr_nodes, sizeof(size_t));

  /* Loop over the offsets */
  int dest_node = 0;
  for (int i = 0; i < N; ++i) {

    /* Find the first mesh cell in that bucket */
    const size_t j = sorted_offsets[i];

    /* This bucket and all the following ones are empty */
    if (j == count) break;

    /* Get the x coordinate of this mesh cell in the global mesh */
    const int mesh_x =
        get_xcoord_from_padded_row_major_id((size_t)mesh_sendbuf[j].key, N);

    /* Advance to the destination node that is to contain this x coordinate */
    while ((mesh_x >= slice_offset[dest_node] + slice_width[dest_node]) ||
           (slice_width[dest_node] == 0)) {
      dest_node++;
    }

    /* Add all the mesh cells in this bucket */
    if (i < N - 1) {
      nr_send[dest_node] += sorted_offsets[i + 1] - sorted_offsets[i];
    } else {
      nr_send[dest_node] += count - sorted_offsets[i];
    }
  }

#ifdef SWIFT_DEBUG_CHECKS
  size_t *nr_send_check = (size_t *)calloc(nr_nodes, sizeof(size_t));

  /* Brute-force list without using the offsets */
  int dest_node_check = 0;
  for (size_t i = 0; i < count; i++) {
    /* Get the x coordinate of this mesh cell in the global mesh */
    const int mesh_x =
        get_xcoord_from_padded_row_major_id((size_t)mesh_sendbuf[i].key, N);
    /* Advance to the destination node that is to contain this x coordinate */
    while ((mesh_x >=
            slice_offset[dest_node_check] + slice_width[dest_node_check]) ||
           (slice_width[dest_node_check] == 0)) {
      dest_node_check++;
    }
    nr_send_check[dest_node_check]++;
  }

  /* Verify the "smart" list is as good as the brute-force one */
  for (int i = 0; i < nr_nodes; ++i) {
    if (nr_send[i] != nr_send_check[i]) error("Invalid send list!");
  }
  free(nr_send_check);
#endif

  /* We don't need the sorted offsets any more from here onwards */
  free(sorted_offsets);

  /* Determine how many requests we'll receive from each MPI rank */
  size_t *nr_recv = (size_t *)malloc(sizeof(size_t) * nr_nodes);
  MPI_Alltoall(nr_send, sizeof(size_t), MPI_BYTE, nr_recv, sizeof(size_t),
               MPI_BYTE, MPI_COMM_WORLD);
  size_t nr_recv_tot = 0;
  for (int i = 0; i < nr_nodes; i++) {
    nr_recv_tot += nr_recv[i];
  }

  /* Allocate the receive buffer */
  struct mesh_key_value_rho *mesh_recvbuf;
  if (swift_memalign("mesh_recvbuf", (void **)&mesh_recvbuf,
                     SWIFT_CACHE_ALIGNMENT,
                     nr_recv_tot * sizeof(struct mesh_key_value_rho)) != 0) {
    error("Failed to allocate receive buffer for constructing MPI FFT mesh");
  }

  if (verbose) {
    message(" - Preparing comms buffers took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }

  tic = getticks();

  /* Carry out the communication */
  exchange_structs(nr_send, (char *)mesh_sendbuf, nr_recv, (char *)mesh_recvbuf,
                   sizeof(struct mesh_key_value_rho));

  if (verbose) {
    message(" - MPI exchange took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }

  tic = getticks();

  /* Copy received data to the output buffer.
   * This is now a local slice of the zero-padded zoom mesh. */
  for (size_t i = 0; i < nr_recv_tot; i++) {

#ifdef SWIFT_DEBUG_CHECKS
    /* Verify that we indeed got a cell that should be in the local mesh slice
     */
    const int xcoord =
        get_xcoord_from_padded_row_major_id(mesh_recvbuf[i].key, N);
    if (xcoord < slice_offset[nodeID]) {
      error("Received mesh cell is not in the local slice (xcoord too small)");
    }
    if (xcoord >= slice_offset[nodeID] + slice_width[nodeID]) {
      error("Received mesh cell is not in the local slice (xcoord too large)");
    }
#endif

    /* What cell are we looking at? */
    const size_t local_index = zoom_mesh_key_to_local_slice(
        (size_t)mesh_recvbuf[i].key, mesh, slice_offset[nodeID]);

    /* Add to the cell*/
    rho_slice[local_index] += mesh_recvbuf[i].value;
  }

  if (verbose) {
    message(" - Filling of the density values took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
  }

  /* Tidy up */
  free(slice_width);
  free(slice_offset);
  free(nr_send);
  free(nr_recv);
  swift_free("mesh_recvbuf", mesh_recvbuf);
  swift_free("mesh_sendbuf", mesh_sendbuf);
#else
  error("FFTW MPI not found - unable to use distributed mesh");
#endif
}
