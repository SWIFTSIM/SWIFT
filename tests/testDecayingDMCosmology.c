/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (C) 2026 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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

#include "swift.h"

#include <config.h>
#include <math.h>

/* Number of scale-factors at which the background is checked */
#define N_CHECK 200

/* Tolerance on the closure relation Omega_dcdm(1) + Omega_dr(1) */
#define CLOSURE_TOLERANCE 1e-8

/* Tolerance on the analytic decay law */
#define DECAY_LAW_TOLERANCE 1e-6

/* Tolerance on the continuity of the tables across their first bin */
#define CONTINUITY_TOLERANCE 1e-6

/* Tolerance on the comparison between Gamma = 0 and LCDM */
#define LCDM_TOLERANCE 1e-9

/* Hubble constant of the test cosmology in km/s/Mpc */
#define H0_KMSMPC 67.37

/**
 * @brief Set the parameters of one test cosmology.
 *
 * @param params The parameter structure to fill.
 * @param Omega_cdm The stable cold dark matter density parameter.
 * @param Omega_dcdmdr_0 The present-day decaying dark matter + dark radiation
 * density parameter (0 for LCDM).
 * @param Gamma_dcdm The decay rate in km/s/Mpc.
 * @param a_begin Starting scale-factor.
 * @param a_end Final scale-factor.
 */
void test_params_init(struct swift_params *params, const double Omega_cdm,
                      const double Omega_dcdmdr_0, const double Gamma_dcdm,
                      const double a_begin, const double a_end) {

  char buffer[256];

  parser_init("", params);
  sprintf(buffer, "Cosmology:Omega_cdm:%.12e", Omega_cdm);
  parser_set_param(params, buffer);
  parser_set_param(params, "Cosmology:Omega_lambda:0.685365");
  parser_set_param(params, "Cosmology:Omega_b:0.049199");
  parser_set_param(params, "Cosmology:h:0.6737");
  sprintf(buffer, "Cosmology:a_begin:%.12e", a_begin);
  parser_set_param(params, buffer);
  sprintf(buffer, "Cosmology:a_end:%.12e", a_end);
  parser_set_param(params, buffer);
  if (Omega_dcdmdr_0 > 0.) {
    sprintf(buffer, "Cosmology:Omega_dcdmdr_0:%.12e", Omega_dcdmdr_0);
    parser_set_param(params, buffer);
    sprintf(buffer, "Cosmology:Gamma_dcdm:%.12e", Gamma_dcdm);
    parser_set_param(params, buffer);
  }

  parser_set_param(params, "InternalUnitSystem:UnitMass_in_cgs:1.988435e+43");
  parser_set_param(params,
                   "InternalUnitSystem:UnitLength_in_cgs:3.0856775815e+24");
  parser_set_param(params,
                   "InternalUnitSystem:UnitVelocity_in_cgs:9.7846194238e+07");
  parser_set_param(params, "InternalUnitSystem:UnitCurrent_in_cgs:1");
  parser_set_param(params, "InternalUnitSystem:UnitTemp_in_cgs:1");
}

/**
 * @brief Initialise a cosmology from a set of parameters.
 */
void init_cosmology(struct cosmology *cosmo, const double Omega_cdm,
                    const double Omega_dcdmdr_0, const double Gamma_dcdm,
                    const double a_begin, const double a_end) {

  struct swift_params params;
  test_params_init(&params, Omega_cdm, Omega_dcdmdr_0, Gamma_dcdm, a_begin,
                   a_end);

  struct unit_system us;
  units_init_from_params(&us, &params, "InternalUnitSystem");

  struct phys_const phys_const;
  phys_const_init(&us, &params, &phys_const);

  cosmology_init(&params, &us, &phys_const, cosmo);
}

/**
 * @brief Check the factor applied to the particle masses.
 *
 * The masses follow the mean dark matter density (including the baryons in
 * runs without hydro). The factor must be exactly 1 over an empty interval,
 * match the analytic decay law, and compose exactly over sub-intervals.
 */
void check_dcdm_mass_factor(struct cosmology *cosmo, const double a_begin,
                            const double a_end) {

  /* Dark-matter-only run: the baryons are part of the particles */
  const int baryons_in_dm = 1;

  /* Empty interval: the factor must be exactly 1 */
  if (cosmology_get_dcdm_mass_factor(cosmo, a_begin, a_begin, baryons_in_dm) !=
      1.)
    error("Non-unit mass factor for an empty interval");

  /* Analytic law over the whole run */
  const double t_begin = cosmology_get_time_since_big_bang(cosmo, a_begin);
  const double t_end = cosmology_get_time_since_big_bang(cosmo, a_end);
  const double Omega_dcdm_begin =
      cosmo->Omega_dcdm_ini * exp(-cosmo->Gamma_dcdm * t_begin);
  const double Omega_dcdm_end =
      cosmo->Omega_dcdm_ini * exp(-cosmo->Gamma_dcdm * t_end);
  const double expected =
      (cosmo->Omega_cdm + cosmo->Omega_b + Omega_dcdm_end) /
      (cosmo->Omega_cdm + cosmo->Omega_b + Omega_dcdm_begin);
  const double factor =
      cosmology_get_dcdm_mass_factor(cosmo, a_begin, a_end, baryons_in_dm);
  message("Mass factor over the run: %.8f (expected %.8f)", factor, expected);
  if (fabs(factor / expected - 1.) > DECAY_LAW_TOLERANCE)
    error("Mass factor over the run %e differs from %e", factor, expected);

  /* Composition over many sub-intervals (as done at every mesh step) */
  const int num_steps = 1000;
  double product = 1.;
  for (int i = 0; i < num_steps; i++) {
    const double a_old = a_begin * pow(a_end / a_begin, i / (double)num_steps);
    const double a_new =
        a_begin * pow(a_end / a_begin, (i + 1) / (double)num_steps);
    product *=
        cosmology_get_dcdm_mass_factor(cosmo, a_old, a_new, baryons_in_dm);
  }
  if (fabs(product / factor - 1.) > 1e-12)
    error("Composed mass factor %e differs from %e", product, factor);

  /* Without the baryons the factor must be smaller (more decay per mass) */
  if (cosmology_get_dcdm_mass_factor(cosmo, a_begin, a_end, 0) > factor)
    error("Mass factor without baryons larger than with baryons");
}

/**
 * @brief Check the background evolution of one decaying dark matter cosmology.
 */
void check_dcdm_cosmology(const double Omega_cdm, const double Omega_dcdmdr_0,
                          const double Gamma_over_H0, const double a_begin,
                          const double a_end) {

  const double Gamma_dcdm = Gamma_over_H0 * H0_KMSMPC;

  message(
      "Checking Omega_cdm=%g Omega_dcdmdr_0=%g Gamma/H0=%g a_begin=%g "
      "a_end=%g",
      Omega_cdm, Omega_dcdmdr_0, Gamma_over_H0, a_begin, a_end);

  /* The initialisation itself is the first test: it computes all the
   * integration tables with the decaying species in the background */
  struct cosmology cosmo;
  init_cosmology(&cosmo, Omega_cdm, Omega_dcdmdr_0, Gamma_dcdm, a_begin, a_end);

  /* Closure: the present-day densities must add up to the parameter */
  const double Omega_dcdm_0 = cosmology_get_dcdm_density(&cosmo, 1.);
  const double Omega_dr_0 = cosmology_get_dr_density(&cosmo, 1.);
  const double closure = (Omega_dcdm_0 + Omega_dr_0) / Omega_dcdmdr_0 - 1.;
  message("Closure error at a=1: %e", closure);
  if (fabs(closure) > CLOSURE_TOLERANCE)
    error("Omega_dcdm(1) + Omega_dr(1) != Omega_dcdmdr_0 (error %e)", closure);

  /* The initial density must be larger than the present-day one */
  if (cosmo.Omega_dcdm_ini < Omega_dcdm_0)
    error("Omega_dcdm_ini (%e) < Omega_dcdm(1) (%e)", cosmo.Omega_dcdm_ini,
          Omega_dcdm_0);

  /* Continuity of the tables across their first bins and at a_begin */
  const double eps = 1e-9;
  const double a_table_start = exp(cosmo.log_a_dcdm_begin);
  const double a_table_mid = exp(cosmo.log_a_dcdm_mid);
  const double a_probe[4] = {a_table_start, a_table_mid, a_begin, a_end};
  for (int k = 0; k < 4; k++) {
    const double a = a_probe[k];
    const double d_lo = cosmology_get_dcdm_density(&cosmo, a * (1. - eps));
    const double d_hi = cosmology_get_dcdm_density(&cosmo, a * (1. + eps));
    const double r_lo = cosmology_get_dr_density(&cosmo, a * (1. - eps));
    const double r_hi = cosmology_get_dr_density(&cosmo, a * (1. + eps));
    if (fabs(d_hi / d_lo - 1.) > CONTINUITY_TOLERANCE)
      error("Omega_dcdm discontinuous at a=%e: %e vs %e", a, d_lo, d_hi);
    if (r_lo > 0. && fabs(r_hi / r_lo - 1.) > CONTINUITY_TOLERANCE)
      error("Omega_dr discontinuous at a=%e: %e vs %e", a, r_lo, r_hi);
  }

  /* Check the conversion of the decay rate to internal units against H0 */
  if (fabs(cosmo.Gamma_dcdm / cosmo.H0 / Gamma_over_H0 - 1.) > 1e-10)
    error("Gamma_dcdm / H0 = %e, expected %e", cosmo.Gamma_dcdm / cosmo.H0,
          Gamma_over_H0);

  /* Analytic law: Omega_dcdm(a) = Omega_dcdm_ini * exp(-Gamma * t(a)),
   * with t(a) the cosmic time, follows exactly from the ODE. The tables for
   * t(a) and for Omega_dcdm(a) are built independently, so this checks both
   * the ODE solution and the time integrals. Also check monotonicity. */
  double max_law_error = 0.;
  double Omega_dcdm_prev = cosmology_get_dcdm_density(&cosmo, a_begin);
  double Omega_dr_prev = cosmology_get_dr_density(&cosmo, a_begin);
  for (int i = 1; i < N_CHECK; i++) {
    const double a = a_begin * pow(a_end / a_begin, i / (N_CHECK - 1.));
    const double t = cosmology_get_time_since_big_bang(&cosmo, a);
    const double Omega_dcdm = cosmology_get_dcdm_density(&cosmo, a);
    const double Omega_dr = cosmology_get_dr_density(&cosmo, a);
    const double expected = cosmo.Omega_dcdm_ini * exp(-cosmo.Gamma_dcdm * t);
    const double law_error = Omega_dcdm / expected - 1.;
    max_law_error = max(max_law_error, fabs(law_error));
    if (Omega_dcdm > Omega_dcdm_prev)
      error("Omega_dcdm increases between a=%e and a=%e", a_begin, a);
    if (Omega_dr < Omega_dr_prev)
      error("Omega_dr decreases between a=%e and a=%e", a_begin, a);
    if (Omega_dcdm < 0. || Omega_dr < 0.) error("Negative density at a=%e", a);
    Omega_dcdm_prev = Omega_dcdm;
    Omega_dr_prev = Omega_dr;
  }
  message("Max error on the decay law: %e", max_law_error);
  if (max_law_error > DECAY_LAW_TOLERANCE)
    error("Omega_dcdm(a) does not follow exp(-Gamma t) (error %e)",
          max_law_error);

  check_dcdm_mass_factor(&cosmo, a_begin, a_end);

  cosmology_clean(&cosmo);
}

/**
 * @brief Check that a non-decaying "decaying" species reproduces LCDM.
 */
void check_lcdm_limit(const double Omega_cdm, const double Omega_dcdmdr_0,
                      const double a_begin, const double a_end) {

  message("Checking the Gamma=0 limit against LCDM (a_begin=%g a_end=%g)",
          a_begin, a_end);

  struct cosmology lcdm, dcdm;
  init_cosmology(&lcdm, Omega_cdm + Omega_dcdmdr_0, 0., 0., a_begin, a_end);
  init_cosmology(&dcdm, Omega_cdm, Omega_dcdmdr_0, 0., a_begin, a_end);

  if (fabs(dcdm.Omega_dcdm_ini / Omega_dcdmdr_0 - 1.) > LCDM_TOLERANCE)
    error("Omega_dcdm_ini != Omega_dcdmdr_0 for Gamma=0");
  if (fabs(dcdm.Omega_k - lcdm.Omega_k) > LCDM_TOLERANCE)
    error("Omega_k differs for Gamma=0: %e vs %e", dcdm.Omega_k, lcdm.Omega_k);

  double max_error = 0.;
  for (int i = 0; i < N_CHECK; i++) {
    const double a = a_begin * pow(a_end / a_begin, i / (N_CHECK - 1.));
    const double a_next = a * 1.01;

    const double t1 = cosmology_get_time_since_big_bang(&lcdm, a);
    const double t2 = cosmology_get_time_since_big_bang(&dcdm, a);
    max_error = max(max_error, fabs(t2 / t1 - 1.));

    const double dt1 =
        cosmology_get_delta_time_from_scale_factors(&lcdm, a, a_next);
    const double dt2 =
        cosmology_get_delta_time_from_scale_factors(&dcdm, a, a_next);
    max_error = max(max_error, fabs(dt2 / dt1 - 1.));

    const double Omega_dcdm = cosmology_get_dcdm_density(&dcdm, a);
    max_error = max(max_error, fabs(Omega_dcdm / Omega_dcdmdr_0 - 1.));
    max_error = max(max_error, fabs(cosmology_get_dr_density(&dcdm, a)));
  }
  message("Max deviation from LCDM: %e", max_error);
  if (max_error > LCDM_TOLERANCE)
    error("Gamma=0 does not reproduce LCDM (error %e)", max_error);

  cosmology_clean(&lcdm);
  cosmology_clean(&dcdm);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* The Gamma = 0 limit */
  check_lcdm_limit(0.2, 0.0637, 1. / 128., 1.);
  check_lcdm_limit(0.0, 0.2637, 1. / 32., 0.3);

  /* A scan over decay rates, decaying fractions, start and end times. The
   * small fractions with slow decays at a_end = 1 are the cases that used to
   * fail in the cosmological integrals. */
  const double Gamma_over_H0[3] = {0.001, 0.1, 10.};
  const double fractions[2] = {0.01, 1.};
  const double a_ends[2] = {0.3, 1.};
  const double Omega_dm = 0.2637;

  for (int g = 0; g < 3; g++)
    for (int f = 0; f < 2; f++)
      for (int e = 0; e < 2; e++)
        check_dcdm_cosmology(Omega_dm * (1. - fractions[f]),
                             Omega_dm * fractions[f], Gamma_over_H0[g],
                             1. / 32., a_ends[e]);

  /* Two earlier starts */
  check_dcdm_cosmology(Omega_dm * 0.99, Omega_dm * 0.01, 0.001, 1. / 128., 1.);
  check_dcdm_cosmology(0., Omega_dm, 10., 1. / 128., 0.3);

  message("All decaying dark matter cosmology checks passed.");

  return 0;
}
