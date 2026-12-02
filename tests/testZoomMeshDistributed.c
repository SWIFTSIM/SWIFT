/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (C) 2026 Will J. Roper (w.roper@sussex.ac.uk).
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

/**
 * @file testZoomMeshDistributed.c
 * @brief Check the distributed zoom mesh solve against the replicated one.
 *
 * Every rank builds the same set of single-particle cells and owns every
 * nr_nodes-th one. The zoom mesh correction is computed with the replicated
 * mesh and then with the distributed one, and the two must agree on all the
 * local particles. This is done for a cubic and for a non-cubic mesh.
 */

/* Config parameters. */
#include <config.h>

/* Standard headers. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)

/* Number of cells along each axis of the lattice of test cells. */
#define CELLS_PER_AXIS 4
#define NR_CELLS (CELLS_PER_AXIS * CELLS_PER_AXIS * CELLS_PER_AXIS)

/**
 * @brief Set up a gravity cell with one particle and a multipole.
 *
 * @param c The #cell pointer to set up.
 * @param loc The lower corner of the cell.
 * @param x The position of the particle in the cell.
 * @param mass The mass of the particle.
 */
static void setup_cell(struct cell *c, const double loc[3], const double x[3],
                       const double mass) {

  bzero(c, sizeof(struct cell));
  c->top = c;

  for (int i = 0; i < 3; ++i) {
    c->loc[i] = loc[i];
    c->width[i] = 1.;
  }

  c->grav.count = 1;
  c->grav.multipole =
      (struct gravity_tensors *)malloc(sizeof(struct gravity_tensors));
  if (c->grav.multipole == NULL) error("Failed to allocate multipole");
  bzero(c->grav.multipole, sizeof(struct gravity_tensors));

  if (posix_memalign((void **)&c->grav.parts, gpart_align,
                     sizeof(struct gpart)) != 0) {
    error("Error allocating gparts");
  }
  bzero(c->grav.parts, sizeof(struct gpart));

  for (int i = 0; i < 3; ++i) {
    c->grav.parts[0].x[i] = x[i];
  }
  c->grav.parts[0].mass = mass;
  c->grav.parts[0].time_bin = 1;
  c->grav.parts[0].type = swift_type_dark_matter;
}

/**
 * @brief Compare the replicated and distributed solves on one mesh.
 *
 * @param s The #space (with a mock #engine attached).
 * @param N The number of zoom mesh cells along each axis.
 * @param nr_nodes The number of MPI ranks.
 */
static void compare_solves(struct space *s, const int N[3],
                           const int nr_nodes) {

  struct engine *e = s->e;
  struct zoom_region_properties *zoom_props = s->zoom_props;

  /* The zoom mesh, with the same cell size along all axes */
  const double cell_width = 30. / 16.;
  struct zoom_pm_mesh ref;
  bzero(&ref, sizeof(struct zoom_pm_mesh));
  ref.enabled = 1;
  ref.nr_threads = 1;
  ref.use_local_patches = 1;
  ref.side_length = max3(N[0], N[1], N[2]);
  ref.cell_fac = 1. / cell_width;
  for (int i = 0; i < 3; ++i) {
    const double tol = 1e-6 * N[i] * cell_width;
    ref.N[i] = N[i];
    ref.loc[i] = 10.;
    ref.dim[i] = N[i] * cell_width;
    ref.active_min[i] = ref.loc[i] + 2. * cell_width - tol;
    ref.active_max[i] = ref.loc[i] + ref.dim[i] - 3. * cell_width + tol;
  }
  ref.r_cut_max = 2.;
  ref.r_s = 1.;
  ref.r_s_inv = 1.;

  /* A lattice of cells filling the region covered by the mesh, each with a
   * particle somewhere inside it. All the ranks construct the same cells. */
  struct cell *cells = (struct cell *)malloc(NR_CELLS * sizeof(struct cell));
  int *local_cells = (int *)malloc(NR_CELLS * sizeof(int));
  if (cells == NULL || local_cells == NULL) error("Failed to allocate cells");
  int nr_local_cells = 0;
  unsigned int seed = 42;
  for (int cid = 0; cid < NR_CELLS; ++cid) {

    const int ijk[3] = {cid / (CELLS_PER_AXIS * CELLS_PER_AXIS),
                        (cid / CELLS_PER_AXIS) % CELLS_PER_AXIS,
                        cid % CELLS_PER_AXIS};
    double loc[3], x[3];
    for (int i = 0; i < 3; ++i) {
      const double length = ref.active_max[i] - ref.active_min[i];
      loc[i] = ref.active_min[i] + 0.1 +
               ijk[i] * (length - 1.2) / (CELLS_PER_AXIS - 1);
      x[i] = loc[i] + 0.05 + 0.9 * (rand_r(&seed) / (double)RAND_MAX);
    }
    setup_cell(&cells[cid], loc, x, /*mass=*/1. + cid % 3);

    if (!zoom_mesh_cell_is_covered(&ref, &cells[cid])) {
      error("Test cell %d is not covered by the zoom mesh", cid);
    }

    /* Share the cells between the ranks */
    if (cid % nr_nodes == engine_rank) local_cells[nr_local_cells++] = cid;
  }

  /* Make these the top-level cells */
  s->cells_top = cells;
  s->local_cells_top = local_cells;
  s->nr_local_cells = nr_local_cells;
  zoom_props->local_zoom_cells_top = local_cells;
  zoom_props->nr_local_zoom_cells = nr_local_cells;
  zoom_props->nr_local_bkg_cells = 0;

  /* The replicated solve */
  struct zoom_pm_mesh zoom_mesh = ref;
  zoom_mesh_allocate(&zoom_mesh);
  zoom_mesh_compute_potential(&zoom_mesh, s, &e->threadpool, /*verbose=*/0);
  zoom_mesh_clean(&zoom_mesh);

  /* Keep the result and reset the particles */
  float (*a_replicated)[3] = (float (*)[3])malloc(NR_CELLS * sizeof(float[3]));
  float *pot_replicated = (float *)malloc(NR_CELLS * sizeof(float));
  if (a_replicated == NULL || pot_replicated == NULL) {
    error("Failed to allocate the reference forces");
  }
  double a_max = 0.;
  for (int k = 0; k < nr_local_cells; ++k) {
    struct gpart *gp = &cells[local_cells[k]].grav.parts[0];
    for (int i = 0; i < 3; ++i) {
      a_replicated[k][i] = gp->a_grav_mesh[i];
      a_max = max(a_max, fabs(gp->a_grav_mesh[i]));
      gp->a_grav_mesh[i] = 0.f;
    }
    pot_replicated[k] = gravity_get_comoving_mesh_potential(gp);
#ifndef SWIFT_GRAVITY_NO_POTENTIAL
    gp->potential_mesh = 0.f;
#endif
  }
  MPI_Allreduce(MPI_IN_PLACE, &a_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  if (a_max == 0.) error("The replicated solve gave no forces");

  /* The distributed solve */
  zoom_mesh = ref;
  zoom_mesh.distributed_mesh = 1;
  zoom_mesh_allocate(&zoom_mesh);
  zoom_mesh_compute_potential(&zoom_mesh, s, &e->threadpool, /*verbose=*/0);
  zoom_mesh_clean(&zoom_mesh);

  /* Did we get the same answer? (The accelerations are floats) */
  for (int k = 0; k < nr_local_cells; ++k) {
    const struct gpart *gp = &cells[local_cells[k]].grav.parts[0];
    for (int i = 0; i < 3; ++i) {
      if (fabs(gp->a_grav_mesh[i] - a_replicated[k][i]) > 1e-5 * a_max) {
        error(
            "Distributed and replicated accelerations differ for cell %d "
            "along axis %d (N=[%d %d %d]): %e vs %e",
            local_cells[k], i, N[0], N[1], N[2], gp->a_grav_mesh[i],
            a_replicated[k][i]);
      }
    }
    const float pot = gravity_get_comoving_mesh_potential(gp);
    if (fabs(pot - pot_replicated[k]) > 1e-5 * fabs(pot_replicated[k])) {
      error(
          "Distributed and replicated potentials differ for cell %d "
          "(N=[%d %d %d]): %e vs %e",
          local_cells[k], N[0], N[1], N[2], pot, pot_replicated[k]);
    }
  }

  if (engine_rank == 0) {
    message("Solves agree for N=[%d %d %d] on %d rank(s) (max |a|=%e)", N[0],
            N[1], N[2], nr_nodes, a_max);
  }

  /* Clean up */
  for (int cid = 0; cid < NR_CELLS; ++cid) {
    free(cells[cid].grav.multipole);
    free(cells[cid].grav.parts);
  }
  free(cells);
  free(local_cells);
  free(a_replicated);
  free(pot_replicated);
}

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  int nr_nodes;
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  struct engine e;
  struct space s;
  struct pm_mesh mesh;
  struct gravity_props props;
  struct phys_const phys_const;
  struct neutrino_props neutrino_props;
  struct zoom_region_properties zoom_props;
  bzero(&e, sizeof(struct engine));
  bzero(&s, sizeof(struct space));
  bzero(&mesh, sizeof(struct pm_mesh));
  bzero(&props, sizeof(struct gravity_props));
  bzero(&phys_const, sizeof(struct phys_const));
  bzero(&neutrino_props, sizeof(struct neutrino_props));
  bzero(&zoom_props, sizeof(struct zoom_region_properties));

  /* A periodic box with a global mesh */
  s.periodic = 1;
  s.dim[0] = 100.;
  s.dim[1] = 100.;
  s.dim[2] = 100.;
  mesh.periodic = 1;
  mesh.r_s = 10.;
  mesh.r_s_inv = 0.1;
  phys_const.const_newton_G = 1.;

  /* Link everything into the mock engine */
  e.s = &s;
  e.mesh = &mesh;
  e.gravity_properties = &props;
  e.physical_constants = &phys_const;
  e.neutrino_properties = &neutrino_props;
  s.e = &e;
  s.with_zoom_region = 1;
  s.zoom_props = &zoom_props;

  threadpool_init(&e.threadpool, /*num_threads=*/2);
  initialise_fftw(/*N=*/32, /*nr_threads=*/1);

  /* A cubic mesh and one with a different size along each axis */
  const int N_cubic[3] = {16, 16, 16};
  const int N_non_cubic[3] = {12, 16, 10};
  compare_solves(&s, N_cubic, nr_nodes);
  compare_solves(&s, N_non_cubic, nr_nodes);

  threadpool_clean(&e.threadpool);
  MPI_Finalize();

  return 0;
}

#else

int main(int argc, char *argv[]) {
  message("No MPI FFTW library, skipping the distributed zoom mesh test.");
  return 0;
}

#endif
