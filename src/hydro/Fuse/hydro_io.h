/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2024 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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
#ifndef SWIFT_FUSE_HYDRO_IO_H
#define SWIFT_FUSE_HYDRO_IO_H

/**
 * @file Fuse/hydro_io.h
 * @brief Fuse-SPH (based on MAGMA2, Rosswog 2020): i/o routines
 */

#include "adiabatic_index.h"
#include "hydro.h"
#include "hydro_parameters.h"
#include "io_properties.h"
#include "kernel_hydro.h"

/**
 * @brief Specifies which particle fields to read from a dataset
 *
 * @param parts The particle array.
 * @param list The list of i/o properties to read.
 * @param num_fields The number of i/o fields to read.
 */
INLINE static void hydro_read_particles(struct part *parts,
                                        struct io_props *list,
                                        int *num_fields) {

  *num_fields = 8;

  /* List what we want to read */
  list[0] = io_make_input_field("Coordinates", DOUBLE, 3, COMPULSORY,
                                UNIT_CONV_LENGTH, parts, x);
  list[1] = io_make_input_field("Velocities", FLOAT, 3, COMPULSORY,
                                UNIT_CONV_SPEED, parts, v);
  list[2] = io_make_input_field("Masses", FLOAT, 1, COMPULSORY, UNIT_CONV_MASS,
                                parts, mass);
  list[3] = io_make_input_field("SmoothingLength", FLOAT, 1, COMPULSORY,
                                UNIT_CONV_LENGTH, parts, h);
  list[4] = io_make_input_field("InternalEnergy", FLOAT, 1, COMPULSORY,
                                UNIT_CONV_ENERGY_PER_UNIT_MASS, parts, u);
  list[5] = io_make_input_field("ParticleIDs", ULONGLONG, 1, COMPULSORY,
                                UNIT_CONV_NO_UNITS, parts, id);
  list[6] = io_make_input_field("Accelerations", FLOAT, 3, OPTIONAL,
                                UNIT_CONV_ACCELERATION, parts, a_hydro);
  list[7] = io_make_input_field("Density", FLOAT, 1, OPTIONAL,
                                UNIT_CONV_DENSITY, parts, rho);
}

INLINE static void convert_S(const struct engine *e, const struct part *p,
                             const struct xpart *xp, float *ret) {

  ret[0] = hydro_get_comoving_entropy(p, xp);
}

INLINE static void convert_P(const struct engine *e, const struct part *p,
                             const struct xpart *xp, float *ret) {

  ret[0] = hydro_get_comoving_pressure(p);
}

INLINE static void convert_part_pos(const struct engine *e,
                                    const struct part *p,
                                    const struct xpart *xp, double *ret) {

  const struct space *s = e->s;
  ret[0] = p->x[0];
  ret[1] = p->x[1];
  ret[2] = p->x[2];
  if (e->s->with_zoom_region) zoom_unshift_pos(e->s, ret);
  if (s->periodic) {
    ret[0] = box_wrap(ret[0], 0.0, s->dim[0]);
    ret[1] = box_wrap(ret[1], 0.0, s->dim[1]);
    ret[2] = box_wrap(ret[2], 0.0, s->dim[2]);
  }
  if (e->snapshot_use_delta_from_edge) {
    ret[0] = min(ret[0], s->dim[0] - e->snapshot_delta_from_edge);
    ret[1] = min(ret[1], s->dim[1] - e->snapshot_delta_from_edge);
    ret[2] = min(ret[2], s->dim[2] - e->snapshot_delta_from_edge);
  }
}

INLINE static void convert_part_vel(const struct engine *e,
                                    const struct part *p,
                                    const struct xpart *xp, float *ret) {

  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct cosmology *cosmo = e->cosmology;
  const integertime_t ti_current = e->ti_current;
  const double time_base = e->time_base;
  const float dt_kick_grav_mesh = e->dt_kick_grav_mesh_for_io;

  const integertime_t ti_beg = get_integer_time_begin(ti_current, p->time_bin);
  const integertime_t ti_end = get_integer_time_end(ti_current, p->time_bin);

  /* Get time-step since the last kick */
  float dt_kick_grav, dt_kick_hydro;
  if (with_cosmology) {
    dt_kick_grav = cosmology_get_grav_kick_factor(cosmo, ti_beg, ti_current);
    dt_kick_grav -=
        cosmology_get_grav_kick_factor(cosmo, ti_beg, (ti_beg + ti_end) / 2);
    dt_kick_hydro = cosmology_get_hydro_kick_factor(cosmo, ti_beg, ti_current);
    dt_kick_hydro -=
        cosmology_get_hydro_kick_factor(cosmo, ti_beg, (ti_beg + ti_end) / 2);
  } else {
    dt_kick_grav = (ti_current - ((ti_beg + ti_end) / 2)) * time_base;
    dt_kick_hydro = (ti_current - ((ti_beg + ti_end) / 2)) * time_base;
  }

  /* Extrapolate the velocites to the current time (hydro term)*/
  ret[0] = xp->v_full[0] + p->a_hydro[0] * dt_kick_hydro;
  ret[1] = xp->v_full[1] + p->a_hydro[1] * dt_kick_hydro;
  ret[2] = xp->v_full[2] + p->a_hydro[2] * dt_kick_hydro;

  /* Add the gravity term */
  if (p->gpart != NULL) {
    ret[0] += p->gpart->a_grav[0] * dt_kick_grav;
    ret[1] += p->gpart->a_grav[1] * dt_kick_grav;
    ret[2] += p->gpart->a_grav[2] * dt_kick_grav;
  }

  /* And the mesh gravity term */
  if (p->gpart != NULL) {
    ret[0] += p->gpart->a_grav_mesh[0] * dt_kick_grav_mesh;
    ret[1] += p->gpart->a_grav_mesh[1] * dt_kick_grav_mesh;
    ret[2] += p->gpart->a_grav_mesh[2] * dt_kick_grav_mesh;
  }

  /* Conversion from internal units to peculiar velocities */
  ret[0] *= cosmo->a_inv;
  ret[1] *= cosmo->a_inv;
  ret[2] *= cosmo->a_inv;
}

INLINE static void convert_part_potential(const struct engine *e,
                                          const struct part *p,
                                          const struct xpart *xp, float *ret) {

  if (p->gpart != NULL)
    ret[0] = gravity_get_comoving_potential(p->gpart);
  else
    ret[0] = 0.f;
}

INLINE static void convert_part_softening(const struct engine *e,
                                          const struct part *p,
                                          const struct xpart *xp, float *ret) {
  if (p->gpart != NULL)
    ret[0] = kernel_gravity_softening_plummer_equivalent_inv *
             gravity_get_softening(p->gpart, e->gravity_properties);
  else
    ret[0] = 0.f;
}

/**
 * @brief Specifies which particle fields to write to a dataset
 *
 * @param parts The particle array.
 * @param xparts The extended particle array.
 * @param list The list of i/o properties to write.
 * @param num_fields The number of i/o fields to write.
 */
INLINE static void hydro_write_particles(const struct part *parts,
                                         const struct xpart *xparts,
                                         struct io_props *list,
                                         int *num_fields) {

  *num_fields = 23;

  /* List what we want to write */
  list[0] = io_make_output_field_convert_part(
      "Coordinates", DOUBLE, 3, UNIT_CONV_LENGTH, 1.f, parts, xparts,
      convert_part_pos, "Co-moving positions of the particles");

  list[1] =
      io_make_output_field_convert_part("Velocities", FLOAT, 3, UNIT_CONV_SPEED,
                                        0.f, parts, xparts, convert_part_vel,
                                        "Peculiar velocities of the particles. "
                                        "This is (a * dx/dt) where x is the "
                                        "co-moving positions of the particles");

  list[2] = io_make_output_field("Masses", FLOAT, 1, UNIT_CONV_MASS, 0.f, parts,
                                 mass, "Masses of the particles");

  list[3] = io_make_output_field(
      "SmoothingLengths", FLOAT, 1, UNIT_CONV_LENGTH, 1.f, parts, h,
      "Co-moving smoothing lengths (FWHM of the kernel) of the particles");

  list[4] = io_make_output_field(
      "InternalEnergies", FLOAT, 1, UNIT_CONV_ENERGY_PER_UNIT_MASS,
      -3.f * hydro_gamma_minus_one, parts, u,
      "Co-moving thermal energies per unit mass of the particles");

  list[5] = io_make_physical_output_field(
      "ParticleIDs", ULONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, parts, id,
      /*can convert to comoving=*/0, "Unique IDs of the particles");

  list[6] = io_make_output_field("Densities", FLOAT, 1, UNIT_CONV_DENSITY, -3.f,
                                 parts, rho,
                                 "Co-moving mass densities of the particles");

  list[7] = io_make_output_field_convert_part(
      "Entropies", FLOAT, 1, UNIT_CONV_ENTROPY_PER_UNIT_MASS, 0.f, parts,
      xparts, convert_S, "Co-moving entropies per unit mass of the particles");

  list[8] = io_make_output_field_convert_part(
      "Pressures", FLOAT, 1, UNIT_CONV_PRESSURE, -3.f * hydro_gamma, parts,
      xparts, convert_P, "Co-moving pressures of the particles");

  list[9] = io_make_output_field_convert_part(
      "Potentials", FLOAT, 1, UNIT_CONV_POTENTIAL, -1.f, parts, xparts,
      convert_part_potential,
      "Co-moving gravitational potential at position of the particles");

  list[10] = io_make_output_field(
      "GradientsXVelocities", FLOAT, 3, UNIT_CONV_FREQUENCY, -2.f, parts,
      force.gradient_vx,
      "Co-moving gradient of the x-component of the velocity field of the "
      "particles (the a-exponent gives the physical peculiar gradient)");
  list[11] = io_make_output_field(
      "GradientsYVelocities", FLOAT, 3, UNIT_CONV_FREQUENCY, -2.f, parts,
      force.gradient_vy,
      "Co-moving gradient of the y-component of the velocity field of the "
      "particles (the a-exponent gives the physical peculiar gradient)");
  list[12] = io_make_output_field(
      "GradientsZVelocities", FLOAT, 3, UNIT_CONV_FREQUENCY, -2.f, parts,
      force.gradient_vz,
      "Co-moving gradient of the z-component of the velocity field of the "
      "particles (the a-exponent gives the physical peculiar gradient)");
  list[13] = io_make_output_field(
      "GradientsInternalEnergies", FLOAT, 3, UNIT_CONV_ACCELERATION,
      2.f - 3.f * hydro_gamma, parts, force.gradient_u,
      "Co-moving gradient of the internal energies per unit mass of the "
      "particles");

  list[14] = io_make_output_field_convert_part(
      "Softenings", FLOAT, 1, UNIT_CONV_LENGTH, 1.f, parts, xparts,
      convert_part_softening,
      "Co-moving gravitational Plummer-equivalent softenings of the particles");

  list[15] = io_make_output_field(
      "FallbackFlags", UINT8, 1, UNIT_CONV_NO_UNITS, 0.f, parts, fallback_flags,
      "Bit flags describing the gradient functions of the particle in its "
      "last force loop. Bit 0 (value 1): the C-matrix could not be inverted "
      "and standard SPH gradients were used. Bit 1 (value 2): the smoothing "
      "length was close to h_max and standard SPH gradients were used. Bit 2 "
      "(value 4): the C-matrix was ill-conditioned (planar or filamentary "
      "neighbourhood) and its inverse was regularised in the degenerate "
      "directions; the gradient functions were still used. 0: regular "
      "matrix-inversion gradient functions.");

  list[16] = io_make_output_field(
      "GradientFallbackPairs", INT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      force.n_pair_fallbacks,
      "Number of neighbour pairs of the particle in which the gradient "
      "functions were replaced by kernel gradients during its last force loop "
      "because they were misaligned with, or pointing away from, the pair "
      "separation.");

  list[17] = io_make_output_field(
      "ConvergenceFraction", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      force.convergence_fraction,
      "Convergence fraction of the local flow, (div v)^2 / ((div v)^2 + "
      "|S|^2) with S the traceless shear, from the matrix velocity gradient: "
      "1 in pure compression, 0 in pure shear. Scales the distance cut-off "
      "of the slope limiter (the larger of the two particles' values for a "
      "pair; 1 for a particle without a valid gradient). 0 in the initial "
      "snapshot, before the first gradient loop.");

  list[18] = io_make_output_field(
      "ViscosityLimiter", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      force.viscosity_limiter,
      "Cullen & Dehnen (2010) limiter of the viscous pressure with the "
      "shock-presence boost, (boost div v)^2 / ((boost div v)^2 + |S|^2); "
      "scales the particle's viscous pressure.");

  list[19] = io_make_output_field(
      "DiffusionParameters", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      alpha_diff,
      "Per-particle coefficient of the artificial conduction terms: grows "
      "where the internal energy has a local minimum, decays towards "
      "diffusion_alpha_min over a kernel-support signal crossing time, and "
      "is capped where the particle's or its neighbours' Cullen & Dehnen "
      "coefficient (before the viscosity floor) is up (shocks, and the "
      "surroundings of a particle a feedback event has heated)");

  list[20] = io_make_output_field(
      "ViscosityParameters", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, parts,
      alpha_visc,
      "Per-particle coefficient alpha of the viscous pressure, of the "
      "Cullen & Dehnen (2010) form: raised towards the maximum where the "
      "flow converges faster and faster, decaying towards "
      "viscosity_alpha_min otherwise. The coefficient before that floor "
      "(floored at the smaller of viscosity_alpha_min and 0.5), maximised "
      "over the particle and its neighbours, caps the conduction coefficient.");

  list[21] = io_make_output_field(
      "VelocityDivergences", FLOAT, 1, UNIT_CONV_FREQUENCY, -2.f, parts, div_v,
      "Co-moving divergence of the peculiar velocity field around the "
      "particles, the trace of the matrix velocity gradient of their last "
      "force preparation (the a-exponent gives the physical peculiar "
      "divergence; the Hubble flow is not included). 0 for particles whose "
      "C-matrix could not be inverted.");

  list[22] = io_make_output_field(
      "LaplacianInternalEnergies", FLOAT, 1, UNIT_CONV_FREQUENCY_SQUARED,
      1.f - 3.f * hydro_gamma, parts, laplace_u,
      "Co-moving SPH estimate of the Laplacian of the internal energies per "
      "unit mass of the particles from their last gradient loop, with the "
      "linear part of the jumps removed (the source of the conduction "
      "coefficient)");
}

/**
 * @brief Writes the current model of SPH to the file
 * @param h_grpsph The HDF5 group in which to write
 */
INLINE static void hydro_write_flavour(hid_t h_grpsph) {

  /* Viscosity and thermal conduction */
  io_write_attribute_s(h_grpsph, "Thermal Conductivity Model", "Fuse-SPH");
  io_write_attribute_s(h_grpsph, "Viscosity Model", "Fuse-SPH");
}

/**
 * @brief Are we writing entropy in the internal energy field ?
 *
 * @return 1 if entropy is in 'internal energy', 0 otherwise.
 */
INLINE static int writeEntropyFlag(void) { return 0; }

#endif /* SWIFT_FUSE_HYDRO_IO_H */
