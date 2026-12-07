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
#ifndef SWIFT_GEAR_STARS_TIMESTEP_H
#define SWIFT_GEAR_STARS_TIMESTEP_H

/**
 * @file src/stars/GEAR/stars_timestep.h
 * @brief Maximal time-step of a star from the physics it runs now. Each
 * active channel imposes its own cap; no cap is derived from the gas.
 */

/* Config parameters. */
#include <config.h>

/* Local headers. */
#include "error.h"
#include "inline.h"
#include "minmax.h"

#include <float.h>

/**
 * @brief Maximal time-step lengths of a star (internal units).
 */
struct stars_timestep_caps {

  /*! While the star can explode as a SNII. */
  double SN;

  /*! While the stellar winds blow, up to the last SNII. */
  double wind;

  /*! Before the young/old transition. */
  double young;

  /*! After the young/old transition. */
  double old;

  /*! Age of the young/old transition, if earlier than the last SNII. */
  double age_threshold;

  /*! Age above which the young and old caps no longer apply. */
  double age_threshold_unlimited;
};

/**
 * @brief Smallest cap of the channels active for a star of a given age.
 *
 * @param caps The #stars_timestep_caps.
 * @param star_age Age of the star at the start of its next step.
 * @param age_first_SN Age of the first SNII of the star.
 * @param age_last_SN Age of the last SNII of the star.
 * @param with_winds Does the star have stellar winds?
 * @param dt_HII Cap of the HII region rebuild, FLT_MAX without a region.
 * @return The cap, FLT_MAX if no channel is active.
 */
__attribute__((always_inline)) INLINE static float stars_compute_dt_caps(
    const struct stars_timestep_caps *caps, const double star_age,
    const double age_first_SN, const double age_last_SN, const int with_winds,
    const float dt_HII) {

  double dt = dt_HII;

  if (star_age >= age_first_SN && star_age <= age_last_SN)
    dt = min(dt, caps->SN);

  if (with_winds && star_age <= age_last_SN) dt = min(dt, caps->wind);

  /* A place for a radiation pressure cap. */

  if (star_age <= caps->age_threshold_unlimited) {
    const double age_old = min(caps->age_threshold, age_last_SN);
    dt = min(dt, star_age <= age_old ? caps->young : caps->old);
  }

  return (float)dt;
}

/**
 * @brief Combine the caps of a star with its time to the next event and its
 * gas CFL term.
 *
 * The floor applies to the gas term only: a cap is a fixed value and the
 * event term carries its own floor.
 *
 * @param dt_caps The caps, see stars_compute_dt_caps().
 * @param dt_event Time to the next event, already floored.
 * @param dt_cfl The gas CFL term of the star.
 * @param dt_floor Floor of the gas CFL term.
 */
__attribute__((always_inline)) INLINE static float stars_combine_timesteps(
    const float dt_caps, const float dt_event, const float dt_cfl,
    const float dt_floor) {
  return min3(dt_caps, dt_event, max(dt_cfl, dt_floor));
}

/**
 * @brief Factor that turns a time-step limit into the units of
 * TimeIntegration:dt_min.
 *
 * With cosmology it is H(a) >= H0 up to a = 1, so H0 gives the smallest
 * time-step a limit can become in a run that ends by a = 1.
 *
 * @param H0 The Hubble constant, 0 without cosmology.
 * @param time_step_factor The cosmology factor of the time-steps.
 */
__attribute__((always_inline)) INLINE static double stars_timestep_limit_factor(
    const double H0, const double time_step_factor) {
  return H0 > 0. ? H0 : time_step_factor;
}

/**
 * @brief Is a star time-step limit below TimeIntegration:dt_min?
 *
 * @param limit The limit (internal units).
 * @param factor See stars_timestep_limit_factor().
 * @param dt_min TimeIntegration:dt_min.
 */
__attribute__((always_inline)) INLINE static int
stars_timestep_limit_below_dt_min(const double limit, const double factor,
                                  const double dt_min) {
  return limit * factor < dt_min;
}

/**
 * @brief Stop at start-up if a star time-step limit is below
 * TimeIntegration:dt_min.
 *
 * @param name The parameter of the limit.
 * @param limit The limit (internal units).
 * @param factor See stars_timestep_limit_factor().
 * @param dt_min TimeIntegration:dt_min.
 */
INLINE static void stars_check_timestep_limit(const char *name,
                                              const double limit,
                                              const double factor,
                                              const double dt_min) {
  if (stars_timestep_limit_below_dt_min(limit, factor, dt_min))
    error(
        "%s (%e internal units, %e after the cosmology factor) is below "
        "TimeIntegration:dt_min (%e): a star limited by it would stop the "
        "run.",
        name, limit, limit * factor, dt_min);
}

#endif /* SWIFT_GEAR_STARS_TIMESTEP_H */
