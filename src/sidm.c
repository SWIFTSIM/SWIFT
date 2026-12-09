/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2025 Jonathan Davies (j.j.davies@ljmu.ac.uk)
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

/* Some standard headers. */
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

/* Local headers. */
#include "active.h"
#include "error.h"
#include "sidm_properties.h"
#include "version.h"

struct exact_density_data {
  const struct engine *e;
  const struct space *s;
  int counter_global;
  int check_force;
};

/**
 * @brief Mapper function for the exact sidm checks.
 *
 * @brief map_data The #siparts.
 * @brief nr_siparts The number of sidm particles.
 * @brief extra_data Pointers to the structure containing global interaction
 * counters.
 */
void sidm_exact_density_compute_mapper(void *map_data, int nr_siparts,
                                       void *extra_data) {
#ifdef SWIFT_SIDM_DENSITY_CHECKS

  /* Unpack the data */
  struct sipart *restrict siparts = (struct sipart *)map_data;
  struct exact_density_data *data = (struct exact_density_data *)extra_data;
  const struct space *s = data->s;
  const struct engine *e = data->e;
  const int periodic = s->periodic;
  const double dim[3] = {s->dim[0], s->dim[1], s->dim[2]};
  const int check_force = data->check_force;
  int counter = 0;

  for (int i = 0; i < nr_siparts; ++i) {

    struct sipart *sipi = &siparts[i];
    const long long id = sipi->id;

    /* Is the particle active and part of the subset to be tested ? */
    if (id % SWIFT_SIDM_DENSITY_CHECKS == 0 && sipart_is_starting(sipi, e)) {

      /* Get some information about the particle */
      const double pix[3] = {sipi->x[0], sipi->x[1], sipi->x[2]};
      const double hi = sipi->h;
      const float hi_inv = 1.f / hi;
      const float hig2 = hi * hi * sidm_kernel_gamma2;

      /* Be ready for the calculation */
      int N_density_exact = 0;
      int N_force_exact = 0;
      double rho_exact = 0.;
      double n_exact = 0.;
      double n_force_exact = 0.;

      /* Interact it with all other sidm particles in the space.*/
      for (int j = 0; j < (int)s->nr_siparts; ++j) {

        const struct sipart *sipj = &s->siparts[j];
        const double hj = sipj->h;
        const float hj_inv = 1.f / hj;
        const float hjg2 = hj * hj * sidm_kernel_gamma2;

        /* Compute the pairwise distance. */
        double dx = sipj->x[0] - pix[0];
        double dy = sipj->x[1] - pix[1];
        double dz = sipj->x[2] - pix[2];

        /* Now apply periodic BC */
        if (periodic) {
          dx = nearest(dx, dim[0]);
          dy = nearest(dy, dim[1]);
          dz = nearest(dz, dim[2]);
        }

        const double r2 = dx * dx + dy * dy + dz * dz;

        /* Interact loop of type 1? */
        if (r2 < hig2) {

          const float mj = sipj->mass;

          float wi, wi_dx;

          /* Kernel function */
          const float r = sqrtf(r2);
          const float ui = r * hi_inv;
          sidm_kernel_deval(ui, &wi, &wi_dx);

          /* Flag that we found an inhibited neighbour */
          if (sipart_is_inhibited(sipj, e)) {
            sipi->inhibited_exact = 1;
          } else {

            /* Density */
            rho_exact += mj * wi;

            /* Number density */
            n_exact += wi;

            /* Number of neighbours */
            N_density_exact++;
          }
        }

        /* Interact loop of type 2 (force / scattering loop)? */
        if (check_force && (sipi != sipj) && (r2 < hig2 || r2 < hjg2)) {

          float wi, wj;

          /* Kernel function */
          const float r = sqrtf(r2);
          sidm_kernel_eval(r * hi_inv, &wi);
          sidm_kernel_eval(r * hj_inv, &wj);

          /* Flag that we found an inhibited neighbour */
          if (sipart_is_inhibited(sipj, e)) {
            sipi->inhibited_exact = 1;
          } else {
            /* Force count */
            n_force_exact += wi + wj;
          }

          /* Number of neighbours */
          N_force_exact++;
        }
      }

      /* Store the exact answer */
      sipi->N_density_exact = N_density_exact;
      sipi->N_force_exact = N_force_exact;
      sipi->rho_exact = rho_exact * pow_dimension(hi_inv);
      sipi->n_exact = n_exact * pow_dimension(hi_inv);
      sipi->n_force_exact = n_force_exact;

      counter++;
    }
  }
  atomic_add(&data->counter_global, counter);

#else
  error("SIDM checking function called without the corresponding flag.");
#endif
}

/**
 * @brief Compute the exact interactions for a selection of sidm particles
 * by running a brute force loop over all the particles in the simulation.
 *
 * Will be incorrect over MPI.
 *
 * @param s The #space.
 * @param e The #engine.
 * @param check_force Whether or not to run checks also for the force loop.
 */
void sidm_exact_density_compute(struct space *s, const struct engine *e,
                                const int check_force) {

#ifdef SWIFT_SIDM_DENSITY_CHECKS

  const ticks tic = getticks();

  struct exact_density_data data;
  data.e = e;
  data.s = s;
  data.counter_global = 0;
  data.check_force = check_force;

  threadpool_map(&s->e->threadpool, sidm_exact_density_compute_mapper,
                 s->siparts, s->nr_siparts, sizeof(struct sipart), 0, &data);

  if (e->verbose)
    message("Computed exact densities for %d parts (took %.3f %s). ",
            data.counter_global, clocks_from_ticks(getticks() - tic),
            clocks_getunit());
#else
  error("SIDM checking function called without the corresponding flag.");
#endif
}

/**
 * @brief Check the sidm particles' density and force calculations against the
 * values obtained via the brute-force summation.
 *
 * @param s The #space.
 * @param e The #engine.
 * @param rel_tol Relative tolerance for the checks
 * @param check_force Whether or not to run checks also for the force loop.
 */
void sidm_exact_density_check(struct space *s, const struct engine *e,
                              const double rel_tol, const int check_force) {

#ifdef SWIFT_SIDM_DENSITY_CHECKS

  const ticks tic = getticks();

  const struct sipart *siparts = s->siparts;
  const size_t nr_siparts = s->nr_siparts;

  const double eta = e->sidm_properties->eta_neighbours;
  const double N_ngb_target =
      (4. / 3.) * M_PI * pow_dimension(sidm_kernel_gamma * eta);
  const double N_ngb_max =
      N_ngb_target + 2. * e->sidm_properties->delta_neighbours;
  const double N_ngb_min =
      N_ngb_target - 2. * e->sidm_properties->delta_neighbours;

  /* File name */
  char file_name_swift[100];
  sprintf(file_name_swift, "sidm_checks_swift_step%.4d.dat", e->step);

  /* Creare files and write header */
  FILE *file_swift = fopen(file_name_swift, "w");
  if (file_swift == NULL) error("Could not create file '%s'.", file_name_swift);
  fprintf(file_swift, "# SIDM accuracy test - SWIFT DENSITIES\n");
  fprintf(file_swift, "# N= %d\n", SWIFT_SIDM_DENSITY_CHECKS);
  fprintf(file_swift, "# periodic= %d\n", s->periodic);
  fprintf(file_swift, "# N_ngb_target= %f +/- %f\n", N_ngb_target,
          e->sidm_properties->delta_neighbours);
  fprintf(file_swift, "# Git Branch: %s\n", git_branch());
  fprintf(file_swift, "# Git Revision: %s\n", git_revision());
  fprintf(file_swift,
          "# %16s %16s %16s %16s %16s %7s %7s %16s %16s %16s %16s\n", "id",
          "pos[0]", "pos[1]", "pos[2]", "h", "Nd", "Nf", "rho", "n_rho",
          "n_force", "N_ngb");

  /* Output particle SWIFT densities */
  for (size_t i = 0; i < nr_siparts; ++i) {

    const struct sipart *sipi = &siparts[i];
    const long long id = sipi->id;

    const double N_ngb = (4. / 3.) * M_PI * sidm_kernel_gamma *
                         sidm_kernel_gamma * sidm_kernel_gamma * sipi->h *
                         sipi->h * sipi->h * sipi->n;

    if (id % SWIFT_SIDM_DENSITY_CHECKS == 0 && sipart_is_starting(sipi, e)) {

      fprintf(file_swift,
              "%18lld %16.8e %16.8e %16.8e %16.8e %7d %7d %16.8e %16.8e "
              "%16.8e %16.8e\n",
              id, sipi->x[0], sipi->x[1], sipi->x[2], sipi->h, sipi->N_density,
              sipi->N_force, sipi->rho, sipi->n, sipi->n_force, N_ngb);
    }
  }

  if (e->verbose)
    message("Written SWIFT densities in file '%s'.", file_name_swift);

  /* Be nice */
  fclose(file_swift);

  /* File name */
  char file_name_exact[100];
  sprintf(file_name_exact, "sidm_checks_exact_step%.4d.dat", e->step);

  /* Creare files and write header */
  FILE *file_exact = fopen(file_name_exact, "w");
  if (file_exact == NULL) error("Could not create file '%s'.", file_name_exact);
  fprintf(file_exact, "# SIDM accuracy test - EXACT DENSITIES\n");
  fprintf(file_exact, "# N= %d\n", SWIFT_SIDM_DENSITY_CHECKS);
  fprintf(file_exact, "# periodic= %d\n", s->periodic);
  fprintf(file_exact, "# N_ngb_target= %f +/- %f\n", N_ngb_target,
          e->sidm_properties->delta_neighbours);
  fprintf(file_exact, "# Git Branch: %s\n", git_branch());
  fprintf(file_exact, "# Git Revision: %s\n", git_revision());
  fprintf(file_exact,
          "# %16s %16s %16s %16s %16s %7s %7s %16s %16s %16s %16s\n", "id",
          "pos[0]", "pos[1]", "pos[2]", "h", "Nd", "Nf", "rho_exact",
          "n_rho_exact", "n_force_exact", "N_ngb");

  int wrong_rho = 0;
  int wrong_n_ngb = 0;
  int wrong_n_force = 0;
  int counter = 0;

  /* Output particle SWIFT densities */
  for (size_t i = 0; i < nr_siparts; ++i) {

    const struct sipart *sipi = &siparts[i];
    const long long id = sipi->id;
    const int found_inhibited = sipi->inhibited_exact;

    const double N_ngb = (4. / 3.) * M_PI * sidm_kernel_gamma *
                         sidm_kernel_gamma * sidm_kernel_gamma * sipi->h *
                         sipi->h * sipi->h * sipi->n_exact;

    if (id % SWIFT_SIDM_DENSITY_CHECKS == 0 && sipart_is_starting(sipi, e)) {

      counter++;

      fprintf(file_exact,
              "%18lld %16.8e %16.8e %16.8e %16.8e %7d %7d %16.8e %16.8e "
              "%16.8e %16.8e\n",
              id, sipi->x[0], sipi->x[1], sipi->x[2], sipi->h,
              sipi->N_density_exact, sipi->N_force_exact, sipi->rho_exact,
              sipi->n_exact, sipi->n_force_exact, N_ngb);

      /* Check that we did not go above the threshold.
       * Note that we ignore particles that saw an inhibited particle as a
       * neighbour as we don't know whether that neighbour became inhibited in
       * that step or not. */
      if (!found_inhibited && sipi->N_density_exact != sipi->N_density &&
          (fabsf(sipi->rho / sipi->rho_exact - 1.f) > rel_tol ||
           fabsf(sipi->rho_exact / sipi->rho - 1.f) > rel_tol)) {
        message("RHO: id=%lld swift=%e exact=%e N_true=%d N_swift=%d", id,
                sipi->rho, sipi->rho_exact, sipi->N_density_exact,
                sipi->N_density);
        wrong_rho++;
      }

      /* The force loop must find exactly the brute-force pairs: the weighted
       * count only differs by round-off when the pair counts agree. */
      if (check_force && !found_inhibited &&
          sipi->N_force != sipi->N_force_exact &&
          (fabsf(sipi->n_force / sipi->n_force_exact - 1.f) > 2e-6f ||
           fabsf(sipi->n_force_exact / sipi->n_force - 1.f) > 2e-6f)) {
        message("N_FORCE: id=%lld swift=%e exact=%e N_swift=%d N_true=%d", id,
                sipi->n_force, sipi->n_force_exact, sipi->N_force,
                sipi->N_force_exact);
        wrong_n_force++;
      }

      if (!found_inhibited && (N_ngb > N_ngb_max || N_ngb < N_ngb_min)) {

        message("N_NGB: id=%lld exact=%f N_true=%d N_swift=%d", id, N_ngb,
                sipi->N_density_exact, sipi->N_density);

        wrong_n_ngb++;
      }
    }
  }

  if (e->verbose)
    message("Written exact densities in file '%s'.", file_name_exact);

  /* Be nice */
  fclose(file_exact);

  if (wrong_rho)
    error(
        "Density difference larger than the allowed tolerance for %d "
        "sidm particles! (out of %d particles)",
        wrong_rho, counter);
  else
    message("Verified %d sidm particles", counter);

  if (wrong_n_ngb)
    error(
        "N_ngb difference larger than the allowed tolerance for %d "
        "sidm particles! (out of %d particles)",
        wrong_n_ngb, counter);
  else
    message("Verified %d sidm particles", counter);

  if (wrong_n_force)
    error(
        "N_force difference larger than the allowed tolerance for %d "
        "sidm particles! (out of %d particles)",
        wrong_n_force, counter);

  if (e->verbose)
    message("Writing brute-force density files took %.3f %s. ",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

#else
  error("SIDM checking function called without the corresponding flag.");
#endif
}
