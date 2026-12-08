/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2019 Loic Hausammann (loic.hausammann@epfl.ch)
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
#ifndef SWIFT_GEAR_STARS_IO_H
#define SWIFT_GEAR_STARS_IO_H

#include "feedback.h"
#include "io_properties.h"
#include "kick.h"
#include "stars/GEAR/stars_stellar_type.h"
#include "stars_part.h"

/**
 * @brief Specifies which s-particle fields to read from a dataset
 *
 * @param sparts The s-particle array.
 * @param list The list of i/o properties to read.
 * @param num_fields The number of i/o fields to read.
 */
INLINE static void stars_read_particles(struct spart *sparts,
                                        struct io_props *list,
                                        int *num_fields) {

  /* Say how much we want to read */
  *num_fields = 7;

  /* List what we want to read */
  list[0] = io_make_input_field("Coordinates", DOUBLE, 3, COMPULSORY,
                                UNIT_CONV_LENGTH, sparts, x);
  list[1] = io_make_input_field("Velocities", FLOAT, 3, COMPULSORY,
                                UNIT_CONV_SPEED, sparts, v);
  list[2] = io_make_input_field("Masses", FLOAT, 1, COMPULSORY, UNIT_CONV_MASS,
                                sparts, mass);
  list[3] = io_make_input_field("ParticleIDs", LONGLONG, 1, COMPULSORY,
                                UNIT_CONV_NO_UNITS, sparts, id);
  list[4] = io_make_input_field("SmoothingLength", FLOAT, 1, OPTIONAL,
                                UNIT_CONV_LENGTH, sparts, h);
  list[5] = io_make_input_field("BirthTime", DOUBLE, 1, OPTIONAL,
                                UNIT_CONV_NO_UNITS, sparts, birth_time);

  /* By default, stars are set to star_population */
  const int default_star_type = 0;
  list[6] = io_make_input_field_default("StellarParticleType", INT, 1, OPTIONAL,
                                        UNIT_CONV_NO_UNITS, sparts, star_type,
                                        default_star_type);
}

INLINE static void convert_spart_pos(const struct engine *e,
                                     const struct spart *sp, double *ret) {

  const struct space *s = e->s;
  ret[0] = sp->x[0];
  ret[1] = sp->x[1];
  ret[2] = sp->x[2];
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

INLINE static void convert_spart_vel(const struct engine *e,
                                     const struct spart *sp, float *ret) {
  const int with_cosmology = (e->policy & engine_policy_cosmology);
  const struct cosmology *cosmo = e->cosmology;
  const integertime_t ti_current = e->ti_current;
  const double time_base = e->time_base;
  const float dt_kick_grav_mesh = e->dt_kick_grav_mesh_for_io;

  const integertime_t ti_beg = get_integer_time_begin(ti_current, sp->time_bin);
  const integertime_t ti_end = get_integer_time_end(ti_current, sp->time_bin);

  /* Get time-step since the last kick */
  const float dt_kick_grav =
      kick_get_grav_kick_dt(ti_beg, ti_current, time_base, with_cosmology,
                            cosmo) -
      kick_get_grav_kick_dt(ti_beg, (ti_beg + ti_end) / 2, time_base,
                            with_cosmology, cosmo);

  /* Extrapolate the velocites to the current time */
  const struct gpart *gp = sp->gpart;
  ret[0] = gp->v_full[0] + gp->a_grav[0] * dt_kick_grav;
  ret[1] = gp->v_full[1] + gp->a_grav[1] * dt_kick_grav;
  ret[2] = gp->v_full[2] + gp->a_grav[2] * dt_kick_grav;

  /* Extrapolate the velocites to the current time (mesh forces) */
  ret[0] += gp->a_grav_mesh[0] * dt_kick_grav_mesh;
  ret[1] += gp->a_grav_mesh[1] * dt_kick_grav_mesh;
  ret[2] += gp->a_grav_mesh[2] * dt_kick_grav_mesh;

  /* Conversion from internal units to peculiar velocities */
  ret[0] *= cosmo->a_inv;
  ret[1] *= cosmo->a_inv;
  ret[2] *= cosmo->a_inv;
}

INLINE static void convert_spart_potential(const struct engine *e,
                                           const struct spart *sp, float *ret) {

  if (sp->gpart != NULL)
    ret[0] = gravity_get_comoving_potential(sp->gpart);
  else
    ret[0] = 0.f;
}

INLINE static void convert_spart_HII_radius(const struct engine *e,
                                            const struct spart *sp,
                                            float *ret) {
  ret[0] = sp->h_hii * kernel_gamma;
}

INLINE static void convert_spart_HII_mass(const struct engine *e,
                                          const struct spart *sp, float *ret) {
  ret[0] = feedback_get_star_HII_mass(sp);
}

INLINE static void convert_spart_L_PE(const struct engine *e,
                                      const struct spart *sp, double *ret) {
  ret[0] = feedback_get_star_L_PE(sp);
}

INLINE static void convert_spart_L_LW(const struct engine *e,
                                      const struct spart *sp, double *ret) {
  ret[0] = feedback_get_star_L_LW(sp);
}

INLINE static void convert_spart_teff(const struct engine *e,
                                      const struct spart *sp, float *ret) {
  ret[0] = feedback_get_star_teff(sp);
}

#ifdef DEBUG_INTERACTIONS_STARS
INLINE static void convert_spart_gas_density_at_star(const struct engine *e,
                                                     const struct spart *sp,
                                                     float *ret) {
  ret[0] = feedback_get_comoving_gas_density_at_star(sp);
}
#endif

/**
 * @brief Specifies which s-particle fields to write to a dataset
 *
 * @param sparts The s-particle array.
 * @param list The list of i/o properties to write.
 * @param num_fields The number of i/o fields to write.
 * @param with_cosmology Is it a cosmological run?
 */
INLINE static void stars_write_particles(const struct spart *sparts,
                                         struct io_props *list, int *num_fields,
                                         const int with_cosmology) {

  /* Say how much we want to write */
  int num = 8;

  /* List what we want to write */
  list[0] = io_make_output_field_convert_spart(
      "Coordinates", DOUBLE, 3, UNIT_CONV_LENGTH, 1.f, sparts,
      convert_spart_pos, "Co-moving position of the particles");

  list[1] = io_make_output_field_convert_spart(
      "Velocities", FLOAT, 3, UNIT_CONV_SPEED, 0.f, sparts, convert_spart_vel,
      "Peculiar velocities of the particles. This is a * dx/dt where x is the "
      "co-moving position of the particles.");

  list[2] = io_make_output_field("Masses", FLOAT, 1, UNIT_CONV_MASS, 0.f,
                                 sparts, mass, "Masses of the particles");

  list[3] = io_make_physical_output_field(
      "ParticleIDs", LONGLONG, 1, UNIT_CONV_NO_UNITS, 0.f, sparts, id,
      /*can convert to comoving=*/0, "Unique IDs of the particles");

  list[4] = io_make_output_field(
      "SmoothingLengths", FLOAT, 1, UNIT_CONV_LENGTH, 1.f, sparts, h,
      "Co-moving smoothing lengths (FWHM of the kernel) of the particles");

  if (with_cosmology) {
    list[5] = io_make_physical_output_field(
        "BirthScaleFactors", DOUBLE, 1, UNIT_CONV_NO_UNITS, 0.f, sparts,
        birth_scale_factor, /*can convert to comoving=*/0,
        "Scale-factors at which the stars were born");
  } else {
    list[5] = io_make_output_field("BirthTimes", DOUBLE, 1, UNIT_CONV_TIME, 0.f,
                                   sparts, birth_time,
                                   "Times at which the stars were born");
  }

  list[6] = io_make_output_field_convert_spart(
      "Potentials", FLOAT, 1, UNIT_CONV_POTENTIAL, -1.f, sparts,
      convert_spart_potential, "Gravitational potentials of the particles");

  list[7] =
      io_make_output_field("StellarParticleTypes", CHAR, 1, UNIT_CONV_NO_UNITS,
                           0.f, sparts, star_type,
                           "Type of stellar particle: 0=single star ; 1=stellar"
                           " cont. IMF part.  ; 2=normal");

#ifdef GEAR_SUBGRID_RADIATION_HII
  list[num++] = io_make_output_field_convert_spart(
      "HIIRegionRadii", FLOAT, 1, UNIT_CONV_LENGTH, 1.f, sparts,
      convert_spart_HII_radius,
      "Co-moving HII region radius of the star particles when the HII was last "
      "rebuilt. This is the search/tagging algorithm's own bookkeeping (how "
      "far the star has claimed gas as ionized), not a measurement of the "
      "gas's actual physical state. Previously-tagged gas can stay warm "
      "well past its tag's expiry without being re-tagged, so the true "
      "thermally-affected extent can be larger than this radius.");

  list[num++] = io_make_output_field_convert_spart(
      "HIIRegionMasses", FLOAT, 1, UNIT_CONV_MASS, 0.f, sparts,
      convert_spart_HII_mass,
      "Gas mass the star particle is currently holding ionized, as of its "
      "last HII region rebuild. Same caveat as HIIRegionRadii: this is the "
      "algorithm's bookkeeping, not a direct measurement of the gas's "
      "physical state. Under IONIZATION_FEEDBACK_DEBUG_NO_COOLING, tags "
      "never lapse and the maintenance pass that re-adds already-held mass "
      "is compiled out, so this field counts only each pass's newly-tagged "
      "mass rather than the region's true total.");
#endif

#ifdef GEAR_SUBGRID_RADIATION_ISRF
  list[num++] = io_make_output_field_convert_spart(
      "PELuminosities", DOUBLE, 1, UNIT_CONV_POWER, 0.f, sparts,
      convert_spart_L_PE,
      "Star's current non-ionizing PE-band (6-11.2 eV) luminosity, "
      "physical units. Feeds the ISRF injection term; 0 unless "
      "GEARFeedback:with_interstellar_radiation_field is on.");

  list[num++] = io_make_output_field_convert_spart(
      "LWLuminosities", DOUBLE, 1, UNIT_CONV_POWER, 0.f, sparts,
      convert_spart_L_LW,
      "Star's current Lyman-Werner-band (11.2-13.6 eV) luminosity, "
      "physical units. See #PELuminosities.");
#endif

#ifdef GEAR_SUBGRID_RADIATION
  list[num++] = io_make_output_field_convert_spart(
      "EffectiveTemperatures", FLOAT, 1, UNIT_CONV_TEMPERATURE, 0.f, sparts,
      convert_spart_teff,
      "Photospheric effective temperature of the star, from the radiation "
      "table. For a particle representing a whole IMF population, this is "
      "the value at the upper mass bound of the stars still alive, i.e. "
      "the hottest surviving star, not an IMF average. A diagnostic of "
      "stellar evolution only: no feedback channel uses it. 0 when no "
      "radiation table is loaded or the table carries no Teff dataset.");
#endif

  *num_fields = num;

#ifdef DEBUG_INTERACTIONS_STARS

  list += *num_fields;
  *num_fields += 5;

  list[0] = io_make_output_field(
      "Num_ngb_density", INT, 1, UNIT_CONV_NO_UNITS, 0.f, sparts,
      num_ngb_density, "Number of interactions in the density SELF and PAIR");
  list[1] = io_make_output_field(
      "Num_ngb_feedback", INT, 1, UNIT_CONV_NO_UNITS, 0.f, sparts,
      num_ngb_feedback, "Number of interactions in the feedback SELF and PAIR");
  list[2] = io_make_output_field(
      "Ids_ngb_density", LONGLONG, MAX_NUM_OF_NEIGHBOURS_STARS,
      UNIT_CONV_NO_UNITS, 0.f, sparts, ids_ngbs_density,
      "List of interacting particles in the density SELF and PAIR");
  list[3] = io_make_output_field(
      "Ids_ngb_feedback", LONGLONG, MAX_NUM_OF_NEIGHBOURS_STARS,
      UNIT_CONV_NO_UNITS, 0.f, sparts, ids_ngbs_feedback,
      "List of interacting particles in the feedback SELF and PAIR");

  list[4] = io_make_output_field_convert_spart(
      "EnrichmentWeight", FLOAT, 1, UNIT_CONV_DENSITY, 0.f, sparts,
      convert_spart_gas_density_at_star,
      "Star's SPH-kernel-weighted local gas density, as used by the "
      "radiation-pressure Sobolev column-density estimate "
      "(radiation_get_comoving_gas_column_density_at_star). Debug-only "
      "diagnostic, not meant for physics analysis outside this build.");

#ifdef GEAR_SUBGRID_RADIATION_PRESSURE
  list[5] = io_make_output_field(
      "GradRhoStar", FLOAT, 3, UNIT_CONV_NO_UNITS, 0.f, sparts,
      feedback_data.grad_rho_star,
      "Star's SPH-kernel gas density gradient (internal density/length "
      "units), feeding the Sobolev length in the radiation-pressure column "
      "density. Debug-only diagnostic.");

  list[6] = io_make_output_field(
      "ZStar", FLOAT, 1, UNIT_CONV_NO_UNITS, 0.f, sparts, feedback_data.Z_star,
      "Star's SPH-kernel-weighted local gas metallicity mass fraction, used "
      "by the radiation-pressure opacity. Debug-only diagnostic.");
  *num_fields += 2;
#endif
#endif
}

/**
 * @brief Initialize the global properties of the stars scheme.
 *
 * By default, takes the values provided by the hydro.
 *
 * @param sp The #stars_props.
 * @param phys_const The physical constants in the internal unit system.
 * @param us The internal unit system.
 * @param params The parsed parameters.
 * @param p The already read-in properties of the hydro scheme.
 * @param cosmo The cosmological model.
 */
INLINE static void stars_props_init(struct stars_props *sp,
                                    const struct phys_const *phys_const,
                                    const struct unit_system *us,
                                    struct swift_params *params,
                                    const struct hydro_props *p,
                                    const struct cosmology *cosmo) {

  /* Kernel properties */
  sp->eta_neighbours = parser_get_opt_param_float(
      params, "Stars:resolution_eta", p->eta_neighbours);

  /* Tolerance for the smoothing length Newton-Raphson scheme */
  sp->h_tolerance =
      parser_get_opt_param_float(params, "Stars:h_tolerance", p->h_tolerance);

  /* Get derived properties */
  sp->target_neighbours = pow_dimension(sp->eta_neighbours) * kernel_norm;
  const float delta_eta = sp->eta_neighbours * (1.f + sp->h_tolerance);
  sp->delta_neighbours =
      (pow_dimension(delta_eta) - pow_dimension(sp->eta_neighbours)) *
      kernel_norm;

  /* Number of iterations to converge h */
  sp->max_smoothing_iterations = parser_get_opt_param_int(
      params, "Stars:max_ghost_iterations", p->max_smoothing_iterations);

  /* Time integration properties */
  const float max_volume_change =
      parser_get_opt_param_float(params, "Stars:max_volume_change", -1);
  if (max_volume_change == -1)
    sp->log_max_h_change = p->log_max_h_change;
  else
    sp->log_max_h_change = logf(powf(max_volume_change, hydro_dimension_inv));

  /* Maximal time-step lengths */
  const double max_time_step_SN_Myr =
      parser_get_opt_param_float(params, "Stars:max_timestep_SN_Myr", 0.1);
  const double max_time_step_wind_Myr =
      parser_get_opt_param_float(params, "Stars:max_timestep_wind_Myr", 0.25);
  const double max_time_step_young_Myr = parser_get_opt_param_float(
      params, "Stars:max_timestep_young_Myr", FLT_MAX);
  const double max_time_step_old_Myr =
      parser_get_opt_param_float(params, "Stars:max_timestep_old_Myr", FLT_MAX);
  const double age_threshold_Myr = parser_get_opt_param_float(
      params, "Stars:timestep_age_threshold_Myr", FLT_MAX);
  const double age_threshold_unlimited_Myr = parser_get_opt_param_float(
      params, "Stars:timestep_age_threshold_unlimited_Myr", 0.);

  if (max_time_step_SN_Myr <= 0. || max_time_step_wind_Myr <= 0.)
    error(
        "Stars:max_timestep_SN_Myr (%g) and Stars:max_timestep_wind_Myr (%g) "
        "must be > 0.",
        max_time_step_SN_Myr, max_time_step_wind_Myr);

  /* Guards the gas CFL term against a value below dt_min. */
  const double min_star_timestep_Myr =
      parser_get_opt_param_float(params, "Stars:min_star_timestep_Myr", 0.01);

  /* Check for consistency */
  if (age_threshold_unlimited_Myr != 0. && age_threshold_Myr != FLT_MAX) {
    if (age_threshold_unlimited_Myr < age_threshold_Myr)
      error(
          "The age threshold for unlimited stellar time-step sizes (%e Myr) is "
          "smaller than the transition threshold from young to old ages (%e "
          "Myr)",
          age_threshold_unlimited_Myr, age_threshold_Myr);
  }

  /* Convert to internal units */
  const double Myr_internal_units = 1e6 * phys_const->const_year;
  struct stars_timestep_caps *caps = &sp->timestep_caps;
  caps->SN = max_time_step_SN_Myr * Myr_internal_units;
  caps->wind = max_time_step_wind_Myr * Myr_internal_units;
  caps->young = max_time_step_young_Myr * Myr_internal_units;
  caps->old = max_time_step_old_Myr * Myr_internal_units;
  caps->age_threshold = age_threshold_Myr * Myr_internal_units;
  caps->age_threshold_unlimited =
      age_threshold_unlimited_Myr * Myr_internal_units;
  sp->min_star_timestep = min_star_timestep_Myr * Myr_internal_units;

  const double dt_min =
      parser_get_param_double(params, "TimeIntegration:dt_min");
  const double factor =
      stars_timestep_limit_factor(cosmo->H0, cosmo->time_step_factor);
  stars_check_timestep_limit("Stars:max_timestep_SN_Myr", caps->SN, factor,
                             dt_min);
  stars_check_timestep_limit("Stars:max_timestep_wind_Myr", caps->wind, factor,
                             dt_min);
  if (max_time_step_young_Myr != FLT_MAX)
    stars_check_timestep_limit("Stars:max_timestep_young_Myr", caps->young,
                               factor, dt_min);
  if (max_time_step_old_Myr != FLT_MAX)
    stars_check_timestep_limit("Stars:max_timestep_old_Myr", caps->old, factor,
                               dt_min);
  stars_check_timestep_limit("Stars:min_star_timestep_Myr",
                             sp->min_star_timestep, factor, dt_min);

  /* CFL condition for stars_compute_dt_cfl() (dt_cfl), mirroring
     GEARSink:CFL_condition. Not radiation-gated: dt_cfl applies to every
     star type regardless of feedback/radiation configuration. */
  sp->CFL_condition =
      parser_get_opt_param_float(params, "Stars:CFL_condition", 0.1f);
  if (sp->CFL_condition <= 0.f)
    error("Stars:CFL_condition must be > 0 (got %g).", sp->CFL_condition);

  /* Do we want to overwrite the stars' birth properties? */
  sp->overwrite_birth_time =
      parser_get_opt_param_int(params, "Stars:overwrite_birth_time", 0);

  /* Read birth time to set all stars in ICs */
  if (sp->overwrite_birth_time) {
    sp->spart_first_init_birth_time =
        parser_get_param_float(params, "Stars:birth_time");
  }

#ifdef IONIZATION_FEEDBACK_LOOP
  /* Read the maximal search radius. Comoving: the physical reach grows with
   * the box, i.e. physical_reach = a * HII_max_search_radius. Required only
   * when the HII regions are on, so that a run without them needs no HII
   * key. */
  if (parser_get_opt_param_int(params, "GEARFeedback:with_photoionization", 0))
    sp->HII_max_search_radius =
        parser_get_param_float(params, "Stars:HII_max_search_radius");
  else
    sp->HII_max_search_radius =
        parser_get_opt_param_float(params, "Stars:HII_max_search_radius", 0.f);

  /* Read the HII full-buffer retry count. Default matches the value this
   * used to be hardcoded to, so existing parameter files keep working
   * unchanged. Tune this up for higher gas mass resolution or denser
   * regions (e.g. cosmological zoom-ins) where a single HII search pass
   * may need several passes to cover all gas within the search radius
   * (the per-pass buffer capacity, max_ngbs, is a compile-time
   * constant, see runner_radiation_feedback.h). */
  sp->HII_max_retry_full_buffer =
      parser_get_opt_param_int(params, "Stars:HII_max_retry_full_buffer", 10);

  /* Read the search-radius expansion knobs. Defaults: 5 tries at 10%
   * growth each (~1.1^5 =~ 1.61x total reach) matches a full pass of
   * same-radius buffer retries in cost order of magnitude, while still
   * bounded by HII_max_search_radius. */
  sp->HII_max_radius_expansion_tries = parser_get_opt_param_int(
      params, "Stars:HII_max_radius_expansion_tries", 5);
  sp->HII_radius_expansion_factor = parser_get_opt_param_float(
      params, "Stars:HII_radius_expansion_factor", 1.1f);
#endif
}

/**
 * @brief Print the global properties of the stars scheme.
 *
 * @param sp The #stars_props.
 */
INLINE static void stars_props_print(const struct stars_props *sp) {

  /* Now stars */
  message("Stars kernel: %s with eta=%f (%.2f neighbours).", kernel_name,
          sp->eta_neighbours, sp->target_neighbours);

  message("Stars relative tolerance in h: %.5f (+/- %.4f neighbours).",
          sp->h_tolerance, sp->delta_neighbours);

  message(
      "Stars integration: Max change of volume: %.2f "
      "(max|dlog(h)/dt|=%f).",
      pow_dimension(expf(sp->log_max_h_change)), sp->log_max_h_change);

  message("Maximal iterations in ghost task set to %d",
          sp->max_smoothing_iterations);

  message("Stars CFL condition: %g", sp->CFL_condition);
  message("Stars maximal time-step: %g with SNII, %g with winds [U_t]",
          sp->timestep_caps.SN, sp->timestep_caps.wind);

  if (sp->overwrite_birth_time)
    message("Stars' birth time read from the ICs will be overwritten to %f",
            sp->spart_first_init_birth_time);

#ifdef IONIZATION_FEEDBACK_LOOP
  message("Maximal search radius for HII ionization: %e (U_L, comoving)",
          sp->HII_max_search_radius);
  message("HII search-radius expansion: up to %d tries, %.2fx per try",
          sp->HII_max_radius_expansion_tries, sp->HII_radius_expansion_factor);
#endif
}

#if defined(HAVE_HDF5)
INLINE static void stars_props_print_snapshot(hid_t h_grpstars,
                                              hid_t h_grp_columns,
                                              const struct stars_props *sp) {

  io_write_attribute_s(h_grpstars, "Kernel function", kernel_name);
  io_write_attribute_f(h_grpstars, "Kernel target N_ngb",
                       sp->target_neighbours);
  io_write_attribute_f(h_grpstars, "Kernel delta N_ngb", sp->delta_neighbours);
  io_write_attribute_f(h_grpstars, "Kernel eta", sp->eta_neighbours);
  io_write_attribute_f(h_grpstars, "Smoothing length tolerance",
                       sp->h_tolerance);
  io_write_attribute_f(h_grpstars, "Volume log(max(delta h))",
                       sp->log_max_h_change);
  io_write_attribute_f(h_grpstars, "Volume max change time-step",
                       pow_dimension(expf(sp->log_max_h_change)));
  io_write_attribute_i(h_grpstars, "Max ghost iterations",
                       sp->max_smoothing_iterations);
}
#endif

/**
 * @brief Free the memory allocated for the stellar properties.
 *
 * Nothing to do here.
 *
 * @param sp The #stars_props structure.
 */
INLINE static void stars_props_clean(struct stars_props *sp) {}

/**
 * @brief Write a #stars_props struct to the given FILE as a stream of bytes.
 *
 * @param p the struct
 * @param stream the file stream
 */
INLINE static void stars_props_struct_dump(const struct stars_props *p,
                                           FILE *stream) {
  restart_write_blocks((void *)p, sizeof(struct stars_props), 1, stream,
                       "starsprops", "stars props");
}

/**
 * @brief Restore a stars_props struct from the given FILE as a stream of
 * bytes.
 *
 * @param p the struct
 * @param stream the file stream
 */
INLINE static void stars_props_struct_restore(const struct stars_props *p,
                                              FILE *stream) {
  restart_read_blocks((void *)p, sizeof(struct stars_props), 1, stream, NULL,
                      "stars props");
}

#endif /* SWIFT_GEAR_STAR_IO_H */
