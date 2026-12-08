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
#include <config.h>

/* Some standard headers. */
#include <stdio.h>
#include <string.h>

/* Local headers. */
#include "runner_radiation_feedback.h"
#include "swift.h"

#ifdef IONIZATION_FEEDBACK_LOOP

static int fail_count = 0;

static void check(const int ok, const char *what) {
  if (!ok) {
    printf("FAIL: %s\n", what);
    fail_count++;
  }
}

/**
 * @brief Is the gate open at ti_current after the reduction of the next HII
 * pass of two top-level cells?
 */
static int gate_after_reduction(const integertime_t ti_pass_a,
                                const integertime_t ti_pass_b,
                                const integertime_t ti_current) {
  struct cell cells[2];
  bzero(cells, sizeof(cells));
  cells[0].stars.count = 1;
  cells[0].stars.ti_hii_pass_min = ti_pass_a;
  cells[1].stars.count = 1;
  cells[1].stars.ti_hii_pass_min = ti_pass_b;
  int local_cells[2] = {0, 1};

  struct space s;
  bzero(&s, sizeof(s));
  s.cells_top = cells;
  s.local_cells_top = local_cells;
  s.nr_local_cells = 2;

  struct engine e;
  bzero(&e, sizeof(e));
  e.s = &s;
  e.ti_current = ti_current;

  runner_hii_collect_next_pass(&e);
  return engine_is_hii_pass_step(&e);
}

int main(int argc, char *argv[]) {
  (void)argc;
  (void)argv;

  const integertime_t ti_past = 1000;
  const integertime_t ti_pass = 3000;

  check(!gate_after_reduction(ti_pass, max_nr_timesteps, 2000),
        "gate closed before the next pass");
  check(gate_after_reduction(ti_pass, max_nr_timesteps, ti_pass),
        "gate open at the next pass");

  /* Fail-safe checks: a pass time in the past does not occur in a run. */
  check(gate_after_reduction(ti_past, max_nr_timesteps, 2000),
        "fail-safe: gate open while a pass time is in the past");
  check(gate_after_reduction(ti_past, ti_pass, ti_pass),
        "fail-safe: gate open at a pass of another cell while a pass time "
        "is in the past");

  if (fail_count) printf("%d check(s) failed\n", fail_count);
  return fail_count ? 1 : 0;
}

#else

int main(int argc, char *argv[]) {
  (void)argc;
  (void)argv;
  printf("skip: the HII feedback loop is not configured\n");
  return 0;
}

#endif /* IONIZATION_FEEDBACK_LOOP */
