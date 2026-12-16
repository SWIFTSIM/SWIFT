/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2025 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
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
 * @file src/feedback/GEAR/radiation_pressure.c
 * @brief Star-side infrared radiation pressure for GEAR: the gas
 * column, the IR dust opacity and optical depth, and the resulting pressure.
 */

/* Config parameters. */
#include <config.h>

/* Include header */
#include "inline.h"
#include "kernel_hydro.h"
#include "radiation.h"

#include <math.h>

/**
 * @brief Compute the gas comoving column density at the star's location:
 * the mean column over all directions of the gas inside the star's kernel.
 *
 * @param sp The #spart.
 * @return Comoving gas column density at the star's location.
 */
__attribute__((always_inline)) INLINE float
radiation_get_comoving_gas_column_density_at_star(const struct spart *sp) {
  return sp->feedback_data.gas_column_star;
}

/**
 * @brief Compute a metallicity-scaled dust opacity around a star, in
 * physical internal units, from its cgs value at solar metallicity.
 *
 * @param sp The #spart.
 * @param us Unit system.
 * @param kappa0_cgs Opacity at solar metallicity, in cm^2/g.
 * @return Gas opacity around the star, in internal units.
 */
__attribute__((always_inline)) INLINE static float
radiation_get_physical_opacity(const struct spart *sp,
                               const struct unit_system *us,
                               const float kappa0_cgs) {
  const float Z_gas = sp->feedback_data.Z_star;
  const float Z_sun = 0.02;
  const float value = kappa0_cgs *
                      units_cgs_conversion_factor(us, UNIT_CONV_MASS) /
                      units_cgs_conversion_factor(us, UNIT_CONV_AREA);
  return value * Z_gas / Z_sun;
}

/**
 * @brief Compute the physical optical depth around a star for a given
 * opacity.
 *
 * @param sp The #spart.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @param kappa0_cgs Opacity at solar metallicity, in cm^2/g.
 * @return Gas optical depth around the star.
 */
__attribute__((always_inline)) INLINE static float
radiation_get_physical_optical_depth(const struct spart *sp,
                                     const struct unit_system *us,
                                     const struct cosmology *cosmo,
                                     const float kappa0_cgs) {
  const float Sigma_gas_c =
      radiation_get_comoving_gas_column_density_at_star(sp);
  const float Sigma_gas_p = Sigma_gas_c * cosmo->a2_inv;
  const float kappa = radiation_get_physical_opacity(sp, us, kappa0_cgs);
  return kappa * Sigma_gas_p;
}

/**
 * @brief Compute the physical radiation pressure emitted by the star.
 *
 * Momentum coupling (Hopkins et al. 2014, MNRAS 445, 581, App A):
 * dot_p = (1-exp(-tau_NUV)) * (1+tau_IR) * L_bol/c.
 * kappa_NUV = 1800 cm^2/g * (Z/Zsun) is a population-calibrated flux-mean
 * opacity for the whole non-ionizing continuum.
 *
 * @param sp The #spart.
 * @param Delta_t The current #spart timestep.
 * @param phys_const Physical constants.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @return Radiation pressure emitted by the star.
 */
__attribute__((always_inline)) INLINE float
radiation_get_star_physical_radiation_pressure(
    const struct spart *sp, const float Delta_t,
    const struct phys_const *phys_const, const struct unit_system *us,
    const struct cosmology *cosmo) {

  const float tau_IR =
      radiation_get_physical_optical_depth(sp, us, cosmo, 10.0f);
  const float tau_NUV =
      radiation_get_physical_optical_depth(sp, us, cosmo, 1800.0f);
  const double L_bol = sp->feedback_data.radiation.L_bol;
  const double c = phys_const->const_speed_light_c;

  /* Double: -ffast-math may reassociate this product and overflow float32
     at extreme inputs (L_bol~1e38, tau_IR~19). */
  const double p_rad = (double)Delta_t * L_bol / c *
                       (1.0 - exp(-(double)tau_NUV)) * (1.0 + (double)tau_IR);
  return (float)p_rad;
}
