/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2016 Yves Revaz (yves.revaz@epfl.ch)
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
#ifndef SWIFT_POTENTIAL_AGAMA_H
#define SWIFT_POTENTIAL_AGAMA_H

/* Config parameters. */
#include <config.h>

/* Agama library */
#include <agama/interface_c.h>

/* Some standard headers. */
#include <float.h>
#include <math.h>
#include <unistd.h>

/* Local includes. */
#include "error.h"
#include "gravity.h"
#include "parser.h"
#include "part.h"
#include "physical_constants.h"
#include "space.h"
#include "units.h"

/**
 * @brief External Potential Properties - Point mass case
 */
struct external_potential {

  /* Potential object */
  agama_Potential *agama_potential;

  /* AGAMA potential parameter */
  char param_string[256];

  /*! Position of the point mass */
  double x[3];

  /*! Time-step condition pre-factor (local orbital-time criterion) */
  float timestep_mult;

  /*! Time-step condition pre-factor for the background-variability
   * criterion (how fast the time-dependent AGAMA potential itself is
   * changing -- see external_gravity_timestep()) */
  float timestep_mult_bg;
};

/**
 * @brief Computes the time-step due to the acceleration from a (possibly
 * time-dependent) AGAMA potential.
 *
 * We pass in the real simulation time (unconverted -- see the note in
 * potential_init_backend()) so that a genuinely time-dependent AGAMA
 * potential (e.g. a moving LMC/SMC, or a MW reflex-motion
 * UniformAcceleration component) is evaluated consistently with whatever
 * AGAMA potential object was loaded.
 *
 * Besides the usual local orbital-time criterion (bounding the step by the
 * ratio of the particle's velocity/escape-velocity scale to its
 * acceleration), this also bounds the step by how fast the *background*
 * itself is changing: since the time-dependence lives inside AGAMA's own
 * splines (there is no snapshot array on the SWIFT side to bracket), this
 * is estimated by a direct finite-difference probe of the force at a second
 * nearby time.
 *
 * @param time The current time.
 * @param potential The properties of the externa potential.
 * @param phys_const The physical constants in internal units.
 * @param g Pointer to the g-particle data.
 */
__attribute__((always_inline)) INLINE static float external_gravity_timestep(
    double time, const struct external_potential *restrict potential,
    const struct phys_const *restrict phys_const,
    const struct gpart *restrict g) {

  double deriv[3];
  double deriv2[6];

  /* Center the potential */
  const float dx = g->x[0] - potential->x[0];
  const float dy = g->x[1] - potential->x[1];
  const float dz = g->x[2] - potential->x[2];
  const double xyz[3] = {dx, dy, dz};

  /* Compute potential and forces at the current time */
  const double pot = agama_evalPotential(potential->agama_potential, xyz,
                                         time, deriv, deriv2);

  const float a_2 = g->a_grav[0] * g->a_grav[0] + g->a_grav[1] * g->a_grav[1] +
                    g->a_grav[2] * g->a_grav[2];
  const float vp_2 = -pot;
  const float vv_2 = g->v_full[0] * g->v_full[0] + g->v_full[1] * g->v_full[1] +
                     g->v_full[2] * g->v_full[2];

  const float v_2 = max(vv_2, vp_2);

  float dt_orbit = FLT_MAX;
  if (fabsf(a_2) > 0.f)
    dt_orbit = potential->timestep_mult * sqrtf(v_2 / a_2);

  /* Background-variability bound: probe the gradient a short interval
   * `dt_probe` later and bound the step by the ratio of the local force
   * magnitude to its rate of change, so a particle can never take a step
   * so large that it skips over a significant change in the (possibly
   * moving/evolving) background. `deriv2` is not needed for the probe, so
   * NULL is passed for it (agama_evalPotential() accepts NULL there). */
  const double dt_probe = dt_orbit < FLT_MAX ? dt_orbit : 1.0;
  double deriv_probe[3];
  agama_evalPotential(potential->agama_potential, xyz, time + dt_probe,
                      deriv_probe, NULL);

  const double da0 = deriv_probe[0] - deriv[0];
  const double da1 = deriv_probe[1] - deriv[1];
  const double da2 = deriv_probe[2] - deriv[2];
  const double da_mag = sqrt(da0 * da0 + da1 * da1 + da2 * da2);
  const double a_mag =
      sqrt(deriv[0] * deriv[0] + deriv[1] * deriv[1] + deriv[2] * deriv[2]);

  float dt_background = FLT_MAX;
  if (da_mag > 0. && a_mag > 0.)
    dt_background =
        (float)(potential->timestep_mult_bg * dt_probe * a_mag / da_mag);

  return min(dt_orbit, dt_background);
}

/**
 * @brief Computes the gravitational acceleration of a particle due to a
 * point mass
 *
 * Note that the accelerations are multiplied by Newton's G constant later
 * on.
 *
 * We pass in the time for simulations where the potential evolves with time.
 *
 * @param time The current time.
 * @param potential The proerties of the external potential.
 * @param phys_const The physical constants in internal units.
 * @param g Pointer to the g-particle data.
 */
__attribute__((always_inline)) INLINE static void external_gravity_acceleration(
    double time, const struct external_potential *restrict potential,
    const struct phys_const *restrict phys_const, struct gpart *restrict g) {

  const float G_newton = phys_const->const_newton_G;

  double deriv[3];
  double deriv2[6];

  /* Center the potential */
  const float dx = g->x[0] - potential->x[0];
  const float dy = g->x[1] - potential->x[1];
  const float dz = g->x[2] - potential->x[2];
  const double xyz[3] = {dx, dy, dz};

  /* Compute potential and forces at the current simulation time. AGAMA's
   * potential file is generated with its own internal units set to match
   * SWIFT's InternalUnitSystem exactly (agama.setUnits(mass=.., length=..,
   * velocity=..), see potential_init_backend()) -- the same convention
   * already relied on above for G_newton and for `xyz` needing no
   * conversion. Since SWIFT's internal time unit is also
   * UnitLength/UnitVelocity by construction, that same convention means
   * `time` can be passed straight through with no conversion factor
   * either, so a genuinely time-dependent AGAMA potential (a moving
   * LMC/SMC `center=`, a MW reflex `UniformAcceleration`, ...) is
   * evaluated at the right moment with no extra bookkeeping. */
  const double pot = agama_evalPotential(potential->agama_potential, xyz,
                                         time, deriv, deriv2);

  g->a_grav[0] -= deriv[0] / G_newton;
  g->a_grav[1] -= deriv[1] / G_newton;
  g->a_grav[2] -= deriv[2] / G_newton;
  /* gravity_add_comoving_potential() accumulates in the same "pre-G"
   * convention as a_grav: gravity_end_force() multiplies gp->potential by
   * G_newton exactly once, the same way it does for a_grav (see
   * src/gravity/Default/gravity.h:gravity_end_force()). `pot` above already
   * includes AGAMA's own G, so it must be divided by G_newton here too,
   * otherwise the particle's stored/output potential (the "Potentials"
   * snapshot field) ends up wrong by a factor of G_newton -- confirmed by
   * cross-checking it against a direct AGAMA potential() call at the same
   * state. */
  gravity_add_comoving_potential(g, pot / G_newton);
}

/**
 * @brief Computes the gravitational potential energy of a particle in a point
 * mass potential.
 *
 * @param time The current time (unused here).
 * @param potential The #external_potential used in the run.
 * @param phys_const Physical constants in internal units.
 * @param g Pointer to the particle data.
 */
__attribute__((always_inline)) INLINE static float
external_gravity_get_potential_energy(
    double time, const struct external_potential *potential,
    const struct phys_const *const phys_const, const struct gpart *g) {

  double deriv[3];
  double deriv2[6];

  /* Center the potential */
  const float dx = g->x[0] - potential->x[0];
  const float dy = g->x[1] - potential->x[1];
  const float dz = g->x[2] - potential->x[2];
  const double xyz[3] = {dx, dy, dz};

  /* Compute potential and forces at the current simulation time (see the
   * unit-convention note in external_gravity_acceleration() for why `time`
   * needs no conversion). Unlike external_gravity_acceleration() (whose
   * a_grav accumulator uses SWIFT's "pre-G" convention, scaled by G once
   * for all potentials in gravity_end_force()), this function must return
   * the final, fully-scaled physical potential energy per unit mass
   * directly -- see e.g. point_mass's -G*M/r. agama_evalPotential() already
   * includes AGAMA's own G (set to match G_newton via agama.setUnits()), so
   * no further division/multiplication by G_newton is needed here. */
  const double pot = agama_evalPotential(potential->agama_potential, xyz,
                                         time, deriv, deriv2);

  return pot;
}

/**
 * @brief Initialises the external potential properties in the internal system
 * of units.
 *
 * @param parameter_file The parsed parameter file
 * @param phys_const Physical constants in internal units
 * @param us The current internal system of units
 * @param s The #space we run in.
 * @param potential The external potential properties to initialize
 */
static INLINE void potential_init_backend(
    struct swift_params *parameter_file, const struct phys_const *phys_const,
    const struct unit_system *us, const struct space *s,
    struct external_potential *potential) {

  /* Read in the name of the AGAMA potential file */
  char agama_potential_filename[200];
  parser_get_param_string(parameter_file, "AGAMAPotential:filename",
                          agama_potential_filename);

  /* Check file exists */
  if (access(agama_potential_filename, F_OK) != 0)
    error("File %s not found !\n", agama_potential_filename);

  /* Read in the position of the centre of potential */
  parser_get_param_double_array(parameter_file, "AGAMAPotential:position", 3,
                                potential->x);

  /* agama_createPotential(), when given only "file=...", builds the
   * potential under AGAMA's own default internal units, *not* under
   * whatever units the file's raw numbers were actually generated in -- it
   * silently ignores any agama.setUnits() convention used on the Python
   * side when the file was written (that is a separate process; nothing
   * about setUnits() is recorded in the file itself). The only way to tell
   * the C interface what physical scale the file's numbers are in is the
   * undocumented "G=..." key (see interface_c.cpp:agama_createPotential()):
   * passing the numerical value of Newton's constant *in the desired
   * external units* fixes the implied mass scale, while length and
   * velocity are hard-coded by that same function to be exactly 1 kpc and
   * 1 km/s. So this backend requires UnitLength_in_cgs/UnitVelocity_in_cgs
   * to correspond to kpc/(km/s) -- checked below -- and then simply passes
   * SWIFT's own already-correct const_newton_G (already expressed in the
   * run's internal units) as that G value, which makes the mass scale
   * come out as exactly whatever this run's UnitMass_in_cgs is. Without
   * this, every quantity read from the AGAMA potential file is silently
   * wrong by whatever factor separates AGAMA's internal mass unit from
   * this run's actual UnitMass_in_cgs. */
  const double kpc_in_cgs = 3.0856775814913673e21;
  const double kms_in_cgs = 1.0e5;
  const double unit_velocity_in_cgs = us->UnitLength_in_cgs / us->UnitTime_in_cgs;
  if (fabs(us->UnitLength_in_cgs - kpc_in_cgs) / kpc_in_cgs > 1e-3 ||
      fabs(unit_velocity_in_cgs - kms_in_cgs) / kms_in_cgs > 1e-3)
    error(
        "The AGAMA external potential backend requires "
        "UnitLength_in_cgs/UnitVelocity_in_cgs to correspond to 1 kpc / "
        "1 km/s (found %e cm, %e cm/s) -- this is a hard-coded assumption "
        "of AGAMA's own C interface (the undocumented 'G=' unit-scaling "
        "parameter), not something this backend can work around.",
        us->UnitLength_in_cgs, unit_velocity_in_cgs);

  snprintf(potential->param_string, sizeof(potential->param_string),
           "file=%s,G=%.17e", agama_potential_filename,
           phys_const->const_newton_G);

  /* Create the AGAMA potential */
  potential->agama_potential = agama_createPotential(potential->param_string);
  if (potential->agama_potential == NULL)
    error("Failed to create AGAMA potential from '%s': %s",
          potential->param_string, agama_getError());

  /* Read the other parameters of the model */
  potential->timestep_mult = parser_get_opt_param_float(
      parameter_file, "AGAMAPotential:timestep_mult", FLT_MAX);

  /* Pre-factor for the background-variability time-step criterion (see
   * external_gravity_timestep()). Only matters if the loaded AGAMA
   * potential is actually time-dependent; otherwise the finite-difference
   * probe finds no change and this criterion is inactive (returns
   * FLT_MAX). */
  potential->timestep_mult_bg = parser_get_opt_param_float(
      parameter_file, "AGAMAPotential:timestep_mult_bg", 0.05f);
}

/**
 * @brief Prints the properties of the external potential to stdout.
 *
 * @param  potential The external potential properties.
 */
static INLINE void potential_print_backend(
    const struct external_potential *potential) {

  message(
      "External potential is 'AGAMA' with properties (x,y,z) = (%e, %e, "
      "%e), timestep multiplier = %e, background timestep multiplier = %e, "
      "parameter = %s",
      potential->x[0], potential->x[1], potential->x[2],
      potential->timestep_mult, potential->timestep_mult_bg,
      potential->param_string);
}

#endif /* SWIFT_POTENTIAL_AGAMA_H */
