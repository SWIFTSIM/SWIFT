/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (C) 2016 Matthieu Schaller (schaller@strw.leidenuniv.nl).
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
#include <config.h>

/* Local includes. */
#include "swift.h"
#include "timestep_limiter_iact.h"

/* System includes. */
#include <fenv.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void print_bytes(void *p, size_t len) {
  printf("(");
  for (size_t i = 0; i < len; ++i) {
    printf("%02x", ((unsigned char *)p)[i]);
    if (i % 4 == 3) printf("|");
  }
  printf(")\n");
}

/* Tolerances of the field-by-field comparisons below: a field differs when
 * |a - b| > rel (|a| + |b|) + abs. The absolute term is for the fields that
 * nearly cancel (curls and divergences of the random velocities, the
 * heating rate): the random densities make their terms as large as 1e3
 * and the clang-based compilers' fast model leaves rounding differences of
 * 1e-7 of those terms in the cancelled result. A mistake in one of the
 * terms is of the order of the term itself. The other compilers evaluate
 * both functions identically and need no absolute term. */
#if defined(__clang__)
#define symmetry_tolerance_rel 1.e-3f
#define symmetry_tolerance_abs 1.e-2f
#else
#define symmetry_tolerance_rel 1.e-4f
#define symmetry_tolerance_abs 0.f
#endif

/**
 * @brief Compares two particles field by field with a relative tolerance.
 *
 * The symmetric and non-symmetric pair functions evaluate the same
 * expressions, but a compiler with value-unsafe floating-point optimisations
 * (reassociation, contraction) is free to round them differently in the two
 * functions. GCC does not in practice, even with -ffast-math, so the
 * comparison stays bit for bit there; the clang-based compilers (clang, icx
 * with its default fast model) do, so they compare to a tolerance in every
 * phase, as do the schemes whose symmetric force function derives particle
 * j's update from the pair terms in particle i's orientation.
 *
 * @return 1 if some field differs by more than the tolerance, 0 otherwise.
 */
int particles_differ(const struct part *p, const struct part *p2) {

  int not_ok = 0;
  for (size_t i = 0; i < sizeof(struct part) / sizeof(float); ++i) {

    /* try this first to avoid dealing with NaNs and infinities */
    if (!memcmp((const float *)p + i, (const float *)p2 + i, sizeof(float)))
      continue;

    /* allow some wiggle room for roundoff errors */
    const float aa = *((const float *)p + i);
    const float bb = *((const float *)p2 + i);

    const int a_is_not_b =
        fabsf(aa - bb) > symmetry_tolerance_rel * (fabsf(aa) + fabsf(bb)) +
                             symmetry_tolerance_abs;

    if (a_is_not_b) {
      message("%.8e, %.8e, %lu", aa, bb, i);
    }

    not_ok |= a_is_not_b;
  }
  return not_ok;
}

void test(void) {

  /* Start with some values for the cosmological parameters */
  const float a = (float)random_uniform(0.8, 1.);
  const float H = 1.f;
  const float mu_0 = 4. * M_PI;
  const integertime_t ti_current = 1;
  const double time_base = 1e-5;
  const int with_cosmology = floor(random_uniform(0., 2.));
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct chemistry_global_data chemistry_data;

  /* Create two random particles (don't do this at home !) */
  struct part pi, pj;
  for (size_t i = 0; i < sizeof(struct part) / sizeof(float); ++i) {
    *(((float *)&pi) + i) = (float)random_uniform(0., 2.);
    *(((float *)&pj) + i) = (float)random_uniform(0., 2.);
  }

  /* Make the particle smoothing length and position reasonable. The two
   * smoothing lengths differ so that a term using the wrong particle's h
   * shows up in the comparison. */
  for (size_t i = 0; i < 3; ++i) pi.x[i] = random_uniform(-1., 1.);
  for (size_t i = 0; i < 3; ++i) pj.x[i] = random_uniform(-1., 1.);
  pi.h = 2.f;
  pj.h = 1.5f;
  pi.id = 1ll;
  pj.id = 2ll;
  pi.time_bin = 1;
  pj.time_bin = 1;

#if defined(GIZMO_MFV_SPH)
  /* Give the primitive variables sensible values, since the Riemann solver does
     not like negative densities and pressures */
  pi.rho = random_uniform(0.1f, 1.0f);
  pi.v[0] = random_uniform(-10.0f, 10.0f);
  pi.v[1] = random_uniform(-10.0f, 10.0f);
  pi.v[2] = random_uniform(-10.0f, 10.0f);
  pi.P = random_uniform(0.1f, 1.0f);
  pj.rho = random_uniform(0.1f, 1.0f);
  pj.v[0] = random_uniform(-10.0f, 10.0f);
  pj.v[1] = random_uniform(-10.0f, 10.0f);
  pj.v[2] = random_uniform(-10.0f, 10.0f);
  pj.P = random_uniform(0.1f, 1.0f);
  /* make gradients zero */
  pi.gradients.rho[0] = 0.0f;
  pi.gradients.rho[1] = 0.0f;
  pi.gradients.rho[2] = 0.0f;
  pi.gradients.v[0][0] = 0.0f;
  pi.gradients.v[0][1] = 0.0f;
  pi.gradients.v[0][2] = 0.0f;
  pi.gradients.v[1][0] = 0.0f;
  pi.gradients.v[1][1] = 0.0f;
  pi.gradients.v[1][2] = 0.0f;
  pi.gradients.v[2][0] = 0.0f;
  pi.gradients.v[2][1] = 0.0f;
  pi.gradients.v[2][2] = 0.0f;
  pi.gradients.P[0] = 0.0f;
  pi.gradients.P[1] = 0.0f;
  pi.gradients.P[2] = 0.0f;
  pj.gradients.rho[0] = 0.0f;
  pj.gradients.rho[1] = 0.0f;
  pj.gradients.rho[2] = 0.0f;
  pj.gradients.v[0][0] = 0.0f;
  pj.gradients.v[0][1] = 0.0f;
  pj.gradients.v[0][2] = 0.0f;
  pj.gradients.v[1][0] = 0.0f;
  pj.gradients.v[1][1] = 0.0f;
  pj.gradients.v[1][2] = 0.0f;
  pj.gradients.v[2][0] = 0.0f;
  pj.gradients.v[2][1] = 0.0f;
  pj.gradients.v[2][2] = 0.0f;
  pj.gradients.P[0] = 0.0f;
  pj.gradients.P[1] = 0.0f;
  pj.gradients.P[2] = 0.0f;
#endif

  /* Make an xpart companion */
  struct xpart xpi, xpj;
  bzero(&xpi, sizeof(struct xpart));
  bzero(&xpj, sizeof(struct xpart));

  /* Make some copies */
  struct part pi2, pj2;
  memcpy(&pi2, &pi, sizeof(struct part));
  memcpy(&pj2, &pj, sizeof(struct part));

  int i_not_ok = memcmp(&pi, &pi2, sizeof(struct part));
  int j_not_ok = memcmp(&pj, &pj2, sizeof(struct part));

  if (i_not_ok) error("Particles 'pi' do not match after copy");
  if (j_not_ok) error("Particles 'pj' do not match after copy");

  /* Compute distance vector */
  float dx[3];
  dx[0] = pi.x[0] - pj.x[0];
  dx[1] = pi.x[1] - pj.x[1];
  dx[2] = pi.x[2] - pj.x[2];
  float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

  /* --- Test the density loop --- */

  /* Call the symmetric version */
  runner_iact_density(r2, dx, pi.h, pj.h, &pi, &pj, a, H);
  runner_iact_mhd_density(r2, dx, pi.h, pj.h, &pi, &pj, mu_0, a, H);
  runner_iact_chemistry(r2, dx, pi.h, pj.h, &pi, &pj, a, H);
  runner_iact_pressure_floor(r2, dx, pi.h, pj.h, &pi, &pj, a, H);
  runner_iact_star_formation(r2, dx, pi.h, pj.h, &pi, &pj, a, H);
  runner_iact_sink(r2, dx, pi.h, pj.h, &pi, &pj, a, H);

  /* Call the non-symmetric version */
  runner_iact_nonsym_density(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  runner_iact_nonsym_mhd_density(r2, dx, pi2.h, pj2.h, &pi2, &pj2, mu_0, a, H);
  runner_iact_nonsym_chemistry(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  runner_iact_nonsym_pressure_floor(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  runner_iact_nonsym_star_formation(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  runner_iact_nonsym_sink(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  dx[0] = -dx[0];
  dx[1] = -dx[1];
  dx[2] = -dx[2];
  runner_iact_nonsym_density(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);
  runner_iact_nonsym_mhd_density(r2, dx, pj2.h, pi2.h, &pj2, &pi2, mu_0, a, H);
  runner_iact_nonsym_chemistry(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);
  runner_iact_nonsym_pressure_floor(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);
  runner_iact_nonsym_star_formation(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);
  runner_iact_nonsym_sink(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);

  /* Check that the particles are the same */
#if defined(__clang__)
  i_not_ok = particles_differ(&pi, &pi2);
  j_not_ok = particles_differ(&pj, &pj2);
#else
  i_not_ok = memcmp(&pi, &pi2, sizeof(struct part));
  j_not_ok = memcmp(&pj, &pj2, sizeof(struct part));
#endif

  if (i_not_ok) {
    printParticle_single(&pi, &xpi);
    printParticle_single(&pi2, &xpi);
    print_bytes(&pi, sizeof(struct part));
    print_bytes(&pi2, sizeof(struct part));
    error("Particles 'pi' do not match after density (byte = %d)", i_not_ok);
  }
  if (j_not_ok) {
    printParticle_single(&pj, &xpj);
    printParticle_single(&pj2, &xpj);
    print_bytes(&pj, sizeof(struct part));
    print_bytes(&pj2, sizeof(struct part));
    error("Particles 'pj' do not match after density (byte = %d)", j_not_ok);
  }

  /* --- Test the gradient loop --- */
#ifdef EXTRA_HYDRO_LOOP

  /* Call the symmetric version */
  runner_iact_gradient(r2, dx, pi.h, pj.h, &pi, &pj, a, H);
  runner_iact_mhd_gradient(r2, dx, pi.h, pj.h, &pi, &pj, mu_0, a, H);
  runner_iact_gradient_diffusion(r2, dx, pi.h, pj.h, &pi, &pj, a, H);

  /* Call the non-symmetric version */
  runner_iact_nonsym_gradient(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  runner_iact_nonsym_mhd_gradient(r2, dx, pi2.h, pj2.h, &pi2, &pj2, mu_0, a, H);
  runner_iact_nonsym_gradient_diffusion(r2, dx, pi.h, pj.h, &pi2, &pj2, a, H);
  dx[0] = -dx[0];
  dx[1] = -dx[1];
  dx[2] = -dx[2];
  runner_iact_nonsym_gradient(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);
  runner_iact_nonsym_mhd_gradient(r2, dx, pj2.h, pi2.h, &pj2, &pi2, mu_0, a, H);
  runner_iact_nonsym_gradient_diffusion(r2, dx, pj.h, pi.h, &pj2, &pi2, a, H);

#if defined(__clang__)
  i_not_ok = particles_differ(&pi, &pi2);
  j_not_ok = particles_differ(&pj, &pj2);
#else
  i_not_ok = memcmp((char *)&pi, (char *)&pi2, sizeof(struct part));
  j_not_ok = memcmp((char *)&pj, (char *)&pj2, sizeof(struct part));
#endif

  if (i_not_ok) {
    printParticle_single(&pi, &xpi);
    printParticle_single(&pi2, &xpi);
    print_bytes(&pi, sizeof(struct part));
    print_bytes(&pi2, sizeof(struct part));
    error("Particles 'pi' do not match after gradient (byte = %d)", i_not_ok);
  }
  if (j_not_ok) {
    printParticle_single(&pj, &xpj);
    printParticle_single(&pj2, &xpj);
    print_bytes(&pj, sizeof(struct part));
    print_bytes(&pj2, sizeof(struct part));
    error("Particles 'pj' do not match after gradient (byte = %d)", j_not_ok);
  }
#endif

  /* --- Test the force loop --- */

  /* Call the symmetric version */
  runner_iact_force(r2, dx, pi.h, pj.h, &pi, &pj, a, H);
  runner_iact_mhd_force(r2, dx, pi.h, pj.h, &pi, &pj, mu_0, a, H);
  runner_iact_diffusion(r2, dx, pi.h, pj.h, &pi, &pj, a, H, time_base,
                        ti_current, &cosmo, with_cosmology, &chemistry_data);
  runner_iact_timebin(r2, dx, pi.h, pj.h, &pi, &pj, a, H);
  runner_iact_rt_timebin(r2, dx, pi.h, pj.h, &pi, &pj, a, H);

  /* Call the non-symmetric version */
  runner_iact_nonsym_force(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  runner_iact_nonsym_mhd_force(r2, dx, pi2.h, pj2.h, &pi2, &pj2, mu_0, a, H);
  runner_iact_nonsym_diffusion(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H,
                               time_base, ti_current, &cosmo, with_cosmology,
                               &chemistry_data);
  runner_iact_nonsym_timebin(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  runner_iact_nonsym_rt_timebin(r2, dx, pi2.h, pj2.h, &pi2, &pj2, a, H);
  dx[0] = -dx[0];
  dx[1] = -dx[1];
  dx[2] = -dx[2];
  runner_iact_nonsym_force(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);
  runner_iact_nonsym_mhd_force(r2, dx, pj2.h, pi2.h, &pj2, &pi2, mu_0, a, H);
  runner_iact_nonsym_diffusion(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H,
                               time_base, ti_current, &cosmo, with_cosmology,
                               &chemistry_data);
  runner_iact_nonsym_timebin(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);
  runner_iact_nonsym_rt_timebin(r2, dx, pj2.h, pi2.h, &pj2, &pi2, a, H);

/* Check that the particles are the same */
#if defined(GIZMO_MFV_SPH) || defined(FUSE_SPH) || defined(__clang__)
  i_not_ok = particles_differ(&pi, &pi2);
  j_not_ok = particles_differ(&pj, &pj2);
#else
  i_not_ok = memcmp((char *)&pi, (char *)&pi2, sizeof(struct part));
  j_not_ok = memcmp((char *)&pj, (char *)&pj2, sizeof(struct part));
#endif

  if (i_not_ok) {
    printParticle_single(&pi, &xpi);
    printParticle_single(&pi2, &xpi);
    print_bytes(&pi, sizeof(struct part));
    print_bytes(&pi2, sizeof(struct part));
    error("Particles 'pi' do not match after force (byte = %d)", i_not_ok);
  }
  if (j_not_ok) {
    printParticle_single(&pj, &xpj);
    printParticle_single(&pj2, &xpj);
    print_bytes(&pj, sizeof(struct part));
    print_bytes(&pj2, sizeof(struct part));
    error("Particles 'pj' do not match after force (byte = %d)", j_not_ok);
  }
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

/* Choke on FPEs. Not with the clang-based compilers (clang, icx): under
 * their fast floating-point model they pack scalar divisions into SIMD lanes
 * with undefined contents, which raises exceptions the code does not. */
#if defined(HAVE_FE_ENABLE_EXCEPT) && !defined(__clang__)
  feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
#endif

  /* Get some randomness going */
  const int seed = time(NULL);
  message("Seed = %d", seed);
  srand(seed);

  for (int i = 0; i < 100; ++i) {
    message("Random test %d/100", i);
    test();
  }
  message("All good");

  return 0;
}
