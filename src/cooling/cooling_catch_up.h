/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Darwin Roduit (darwin.roduit@epfl.ch)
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
#ifndef SWIFT_COOLING_CATCH_UP_H
#define SWIFT_COOLING_CATCH_UP_H

/**
 * @file src/cooling/cooling_catch_up.h
 * @brief Time of a cut step that a chemistry-solving cooling module covers.
 */

/* Config parameters. */
#include <config.h>

/* Local headers. */
#include "../cooling.h"
#include "timestep_limiter.h"

/**
 * @brief Time of a cut step that the cooling solve must still cover.
 *
 * Gas under a rate-coupled HII tag has none: a fresh claim starts the
 * photoionization at the cut, and a held tag keeps the species at equilibrium
 * over the stretch. Other gas catches up on the time the limiter skipped.
 *
 * @param cooling The #cooling_function_data used in the run.
 * @param p Pointer to the particle data.
 * @param xp Pointer to the extended particle data.
 * @param cosmo The #cosmology.
 * @return Time to add to the solve, internal units.
 */
INLINE static double cooling_get_catch_up_time_subgrid(
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp, const struct cosmology *cosmo) {
  if (cooling_is_part_rate_coupled_subgrid(cooling, p, xp)) return 0.;
  return timestep_limiter_get_skipped_time(p, cooling->ti_current,
                                           cooling->time_base, cosmo,
                                           cooling->with_cosmology);
}

#endif /* SWIFT_COOLING_CATCH_UP_H */
