/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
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
 * @file tests/testStarTimestepCaps.c
 * @brief Checks of the GEAR star time-step caps and of the HII rebuild
 * schedule: the caps of the active channels combine as a minimum, each cap
 * acts only in its age window, the floor never clips a cap, the HII cap lands
 * in the rebuild bin and every star rebuilds at the same integer times.
 */

#include <config.h>

/* Some standard headers. */
#include <float.h>
#include <stdio.h>
#include <stdlib.h>

/* Needed by random.h, which radiation_hii.h includes. */
#include "minmax.h"
#include "timeline.h"

/* Local headers. */
#include "feedback/GEAR/radiation_hii.h"
#include "stars/GEAR/stars_timestep.h"

#if defined(FEEDBACK_GEAR) && defined(GEAR_SUBGRID_RADIATION_HII)
#include "swift.h"
#endif

/* Time unit of the checks: 1 Myr. */
#define MYR 1.

static int fail_count = 0;

static void check(const int ok, const char *what, const double got,
                  const double expected) {
  if (ok) return;
  printf("FAIL %s: got %g, expected %g\n", what, got, expected);
  fail_count++;
}

static void check_equal(const char *what, const double got,
                        const double expected) {
  check(got == expected, what, got, expected);
}

/**
 * @brief Caps of a POPII population: SNII between 3.9 and 36.6 Myr.
 */
static struct stars_timestep_caps default_caps(void) {
  struct stars_timestep_caps caps;
  caps.SN = 0.1 * MYR;
  caps.wind = 0.25 * MYR;
  caps.young = FLT_MAX;
  caps.old = FLT_MAX;
  caps.age_threshold = FLT_MAX;
  caps.age_threshold_unlimited = 0.;
  return caps;
}

static const double age_first_SN = 3.9 * MYR;
static const double age_last_SN = 36.6 * MYR;

static void test_windows(void) {
  struct stars_timestep_caps caps = default_caps();

  /* No channel active: no cap. */
  check_equal(
      "before first SN, no winds, no HII",
      stars_compute_dt_caps(&caps, 1., age_first_SN, age_last_SN, 0, FLT_MAX),
      FLT_MAX);
  check_equal(
      "after last SN, no age caps",
      stars_compute_dt_caps(&caps, 50., age_first_SN, age_last_SN, 1, FLT_MAX),
      FLT_MAX);

  /* Each cap inside its window. */
  check_equal(
      "SN window",
      stars_compute_dt_caps(&caps, 10., age_first_SN, age_last_SN, 0, FLT_MAX),
      (float)caps.SN);
  check_equal("SN window edges",
              stars_compute_dt_caps(&caps, age_first_SN, age_first_SN,
                                    age_last_SN, 0, FLT_MAX) +
                  stars_compute_dt_caps(&caps, age_last_SN, age_first_SN,
                                        age_last_SN, 0, FLT_MAX),
              2.f * (float)caps.SN);
  check_equal(
      "winds before first SN",
      stars_compute_dt_caps(&caps, 1., age_first_SN, age_last_SN, 1, FLT_MAX),
      (float)caps.wind);

  /* Minimum of the active caps. */
  check_equal(
      "SN and winds",
      stars_compute_dt_caps(&caps, 10., age_first_SN, age_last_SN, 1, FLT_MAX),
      (float)caps.SN);
  check_equal(
      "SN, winds and HII",
      stars_compute_dt_caps(&caps, 10., age_first_SN, age_last_SN, 1, 0.05f),
      0.05f);
  check_equal(
      "HII only",
      stars_compute_dt_caps(&caps, 50., age_first_SN, age_last_SN, 0, 0.07f),
      0.07f);

  /* Young and old caps: transition at the earlier of the threshold and the
     last SN, end at the unlimited age. */
  caps.young = 1. * MYR;
  caps.old = 5. * MYR;
  caps.age_threshold_unlimited = 1000. * MYR;
  check_equal(
      "young cap before last SN",
      stars_compute_dt_caps(&caps, 1., age_first_SN, age_last_SN, 0, FLT_MAX),
      (float)caps.young);
  check_equal(
      "old cap after last SN",
      stars_compute_dt_caps(&caps, 50., age_first_SN, age_last_SN, 0, FLT_MAX),
      (float)caps.old);
  check_equal("no age cap after the unlimited age",
              stars_compute_dt_caps(&caps, 2000., age_first_SN, age_last_SN, 0,
                                    FLT_MAX),
              FLT_MAX);
  caps.age_threshold = 10. * MYR;
  check_equal(
      "old cap after an earlier threshold, SN cap smaller",
      stars_compute_dt_caps(&caps, 20., age_first_SN, age_last_SN, 0, FLT_MAX),
      (float)caps.SN);
  caps.SN = 10. * MYR;
  check_equal(
      "old cap after an earlier threshold",
      stars_compute_dt_caps(&caps, 20., age_first_SN, age_last_SN, 0, FLT_MAX),
      (float)caps.old);
  check_equal(
      "young cap before an earlier threshold",
      stars_compute_dt_caps(&caps, 5., age_first_SN, age_last_SN, 0, FLT_MAX),
      (float)caps.young);
  caps.SN = 0.1 * MYR;

  /* Without a stellar model (feedback none or AGORA): only the age caps. */
  check_equal("no stellar model, young",
              stars_compute_dt_caps(&caps, 5., FLT_MAX, FLT_MAX, 0, FLT_MAX),
              (float)caps.young);
  check_equal("no stellar model, old",
              stars_compute_dt_caps(&caps, 20., FLT_MAX, FLT_MAX, 0, FLT_MAX),
              (float)caps.old);
}

static void test_dt_min(void) {
  check_equal("factor without cosmology", stars_timestep_limit_factor(0., 1.),
              1.);
  check_equal("factor with cosmology is H0",
              stars_timestep_limit_factor(0.07, 3.), 0.07);
  check_equal("limit above dt_min",
              stars_timestep_limit_below_dt_min(1e-5, 1., 1e-10), 0);
  check_equal("limit below dt_min",
              stars_timestep_limit_below_dt_min(1e-5, 1., 1e-4), 1);
  check_equal("limit below dt_min after the cosmology factor",
              stars_timestep_limit_below_dt_min(1e-5, 0.07, 1e-6), 1);
}

static void test_floor(void) {
  const float floor = 0.01f;
  check_equal("floor does not clip a cap",
              stars_combine_timesteps(0.001f, FLT_MAX, FLT_MAX, floor), 0.001f);
  check_equal("floor clips the gas term",
              stars_combine_timesteps(FLT_MAX, FLT_MAX, 1e-6f, floor), floor);
  check_equal("event term wins",
              stars_combine_timesteps(0.1f, 0.02f, FLT_MAX, floor), 0.02f);
  check_equal("gas term wins",
              stars_combine_timesteps(0.1f, FLT_MAX, 0.05f, floor), 0.05f);
}

/**
 * @brief Integer time-step that get_spart_timestep() gives to a cap.
 */
static timebin_t bin_of_cap(const float dt, const double time_step_factor,
                            const double time_base) {
  const float new_dt = dt * time_step_factor;
  return get_time_bin((integertime_t)(new_dt * (1. / time_base)));
}

static void test_rebuild_bin(void) {
  const double factors[3] = {1., 0.37, 13.1};

  srand(7);
  int n_wrong_bin = 0, n_wrong_cap = 0, n_short_cap = 0;
  for (int f = 0; f < 3; f++) {
    for (int i = 0; i < 100000; i++) {
      /* The float rounding of a cap depends on the mantissa of the time
         base, so draw the time base too. */
      const double time_end = 0.1 + rand() / (double)RAND_MAX;
      const double time_base = time_end / max_nr_timesteps;

      /* From 2^-40 to 1/2 of the time line, plus exact bin steps. */
      double T = time_end * pow(2., -1. - 39. * rand() / (double)RAND_MAX) /
                 factors[f];
      if (i % 10 == 0) {
        const timebin_t b = 10 + (i / 10) % 40;
        T = get_timestep(b, time_base) / factors[f];
      }

      const timebin_t bin =
          radiation_hii_rebuild_time_bin(T, factors[f], time_base);
      /* At an exact power of two the truncation may give the bin below. */
      const double step = get_timestep(bin, time_base) / factors[f];
      if (bin > 1 && !(step <= T && 2. * step >= T * (1. - 1e-12)))
        n_wrong_bin++;

      const float cap =
          radiation_hii_rebuild_dt_max(T, 1e-4f, factors[f], time_base);
      if (bin_of_cap(cap, factors[f], time_base) != bin) n_wrong_cap++;

      /* The start-up check of the rebuild time against dt_min uses 0.75 T. */
      if (cap < 0.75 * T * (1. - 1e-6)) n_short_cap++;
    }
  }
  check_equal("rebuild bins outside [T/2, T]", n_wrong_bin, 0);
  check_equal("caps outside the rebuild bin", n_wrong_cap, 0);
  check_equal("caps below 0.75 x the rebuild time", n_short_cap, 0);

  check_equal("every-step cap for a negative rebuild time",
              radiation_hii_rebuild_dt_max(-1., 1e-4f, 1., 1e-17), 1e-4f);
  check_equal("every-step cap for a zero rebuild time",
              radiation_hii_rebuild_dt_max(0., 1e-4f, 1., 1e-17), 1e-4f);
  check_equal("rebuild bin past the end of the time line",
              radiation_hii_rebuild_time_bin(1e30, 1., 1e-17), num_time_bins);
  check_equal("rebuild at every step",
              radiation_hii_rebuild_is_due(12345, 0., -1., 1., 1e-17), 1);
}

/**
 * @brief Walk a star along the time line with random bins up to the rebuild
 * bin and record its rebuilds.
 */
static void test_schedule(void) {
  const double time_base = 1.;
  const double T = 1000.;
  const timebin_t bin_T = radiation_hii_rebuild_time_bin(T, 1., time_base);
  const integertime_t dti_T = get_integer_timestep(bin_T);
  const integertime_t ti_end = 1000 * dti_T;

  srand(42);
  int n_off_schedule = 0, n_missed = 0, n_double = 0;
  for (int star = 0; star < 100; star++) {
    timebin_t bin = 1 + rand() % bin_T;
    integertime_t ti = get_integer_timestep(bin) * (rand() % 64);
    integertime_t ti_last_pass = -1;
    integertime_t ti_last_attempt = ti;

    while (ti < ti_end) {
      /* A bin may grow only at a time it divides, and never above bin_T. */
      timebin_t new_bin = 1 + rand() % bin_T;
      while (ti % get_integer_timestep(new_bin) != 0) new_bin--;
      bin = new_bin;

      const integertime_t ti_pass = ti + get_integer_timestep(bin);
      if (radiation_hii_rebuild_is_due(ti_pass, (double)(ti - ti_last_attempt),
                                       T, 1., time_base)) {
        if (ti_pass % dti_T != 0) n_off_schedule++;
        if (ti_last_pass >= 0 && ti_pass - ti_last_pass > dti_T) n_missed++;
        if (ti_pass == ti_last_pass) n_double++;
        ti_last_pass = ti_pass;
        ti_last_attempt = ti;
      }
      ti = ti_pass;
    }
  }
  check_equal("rebuilds off the rebuild steps", n_off_schedule, 0);
  check_equal("rebuild steps missed", n_missed, 0);
  check_equal("rebuilds counted twice", n_double, 0);

  /* A star that missed the schedule rebuilds after twice the rebuild time. */
  check_equal("overdue star",
              radiation_hii_rebuild_is_due(1, 2. * T, T, 1., 1.), 1);
  check_equal("star not due", radiation_hii_rebuild_is_due(1, T, T, 1., 1.), 0);
}

/**
 * @brief Check that the tags of every pass outlive the gap to the star's next
 * pass, for stars born at any time between two rebuild steps.
 */
static void test_tag_cover(void) {
  const double time_base = 1.;
  const double T = 1000.;
  const double floor = 1.;
  const double interval = radiation_hii_rebuild_interval(T, 1., time_base);
  const integertime_t dti_T = (integertime_t)interval;

  int n_short = 0;
  for (integertime_t ti_birth = 0; ti_birth < dti_T; ti_birth++) {
    /* The birth pass, then the passes at the rebuild steps. */
    double t_last = (double)ti_birth;
    double tag_end =
        t_last + 2. * radiation_hii_tag_interval(floor, interval, 2. * T);
    for (int k = 1; k <= 3; k++) {
      const double t_pass = (double)(k * dti_T);
      if (tag_end < t_pass) n_short++;
      tag_end = t_pass + 2. * radiation_hii_tag_interval(t_pass - t_last,
                                                         interval, 2. * T);
      t_last = t_pass;
    }
  }
  check_equal("tags that end before the next pass", n_short, 0);
  check_equal("no rebuild interval at every step",
              radiation_hii_rebuild_interval(-1., 1., time_base), 0.);
  check_equal("every-step tag keeps the gap",
              radiation_hii_tag_interval(3., 0., 10.), 3.);
  check_equal("tag at most the ceiling",
              radiation_hii_tag_interval(30., interval, 10.), 10.);
}

#if defined(FEEDBACK_GEAR) && defined(GEAR_SUBGRID_RADIATION_HII)
/**
 * @brief HII cap of a star with photoionization on and the stellar model
 * left empty: only the HII cap of the limits is checked.
 */
static float HII_cap(const double star_age, const double ionization_rate) {
  struct feedback_props fp;
  bzero(&fp, sizeof(fp));
  fp.radiation_policy = radiation_policy_photoionization;
  fp.HII_max_age = 20.;
  fp.HII_rebuild_time = 0.1;
  fp.HII_rebuild_floor_time = 0.01;

  struct spart sp;
  bzero(&sp, sizeof(sp));
  sp.star_type = star_population;
  sp.feedback_data.radiation.dot_N_ion_pix[0] = ionization_rate;

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(phys_const));
  phys_const.const_year = 1e-6;

  struct cosmology cosmo;
  bzero(&cosmo, sizeof(cosmo));
  cosmo.time_step_factor = 1.;

  double first_SN, last_SN;
  int with_winds;
  float dt_event, dt_HII;
  feedback_get_spart_timestep_limits(&sp, &fp, &phys_const, &cosmo, 1e-12,
                                     star_age, &first_SN, &last_SN, &with_winds,
                                     &dt_event, &dt_HII);
  return dt_HII;
}

static void test_newborn_HII_cap(void) {
  const float cap = radiation_hii_rebuild_dt_max(0.1, 0.01f, 1., 1e-12);
  check_equal("newborn star before its rate is set", HII_cap(0., 0.), cap);
  check_equal("star with a rate", HII_cap(1., 1e48), cap);
  check_equal("older star without a rate", HII_cap(1., 0.), FLT_MAX);
}
#endif

int main(int argc, char *argv[]) {

  test_windows();
  test_floor();
  test_dt_min();
  test_rebuild_bin();
  test_schedule();
  test_tag_cover();
#if defined(FEEDBACK_GEAR) && defined(GEAR_SUBGRID_RADIATION_HII)
  test_newborn_HII_cap();
#endif

  if (fail_count) printf("%d check(s) failed\n", fail_count);
  return fail_count ? 1 : 0;
}
