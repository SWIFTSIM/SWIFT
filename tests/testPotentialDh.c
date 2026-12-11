/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (C) 2026 Owen Jessop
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

/* Standard includes. */
#include <fenv.h>
#include <math.h>

/* Local includes. */
#include "clocks.h"
#include "error.h"
#include "kernel_gravity.h"
#include "kernel_hydro.h"

/**
 * @brief Softened potential of a unit mass for a particle of smoothing
 * length h (softening length H = kernel_gamma * h).
 *
 * @param r The distance to the particle.
 * @param h The smoothing length.
 */
double potential(const double r, const double h) {

  const double H = kernel_gamma * h;
  if (r < H)
    return kernel_grav_pot_eval(r / H) / H;
  else
    return -1. / r;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Choke on FP-exceptions */
#ifdef HAVE_FE_ENABLE_EXCEPT
  feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
#endif

#ifdef WENDLAND_C2_KERNEL

  /* Compare potential_dh() with a finite difference of the potential */
  const double h = 1.;
  const double dh = 1e-3;

  for (int k = 0; k <= 100; ++k) {

    const double r = 0.01 * k * kernel_gamma * h;
    const double fd = (potential(r, h + dh) - potential(r, h - dh)) / (2. * dh);
    const double dphi_dh = potential_dh(r / h, 1. / h);

    if (fabs(dphi_dh - fd) > 1e-3)
      error("Wrong dphi/dh at r/H=%f: potential_dh=%e finite difference=%e",
            0.01 * k, dphi_dh, fd);
  }

  message("All values are consistent");
  return 0;

#else

  message("potential_dh() is only defined for the Wendland-C2 kernel");
  return 77; /* Skip the test */

#endif
}
