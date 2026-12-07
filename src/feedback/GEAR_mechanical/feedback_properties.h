/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2024 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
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
#ifndef SWIFT_GEAR_MECHANICAL_FEEDBACK_PROPERTIES_H
#define SWIFT_GEAR_MECHANICAL_FEEDBACK_PROPERTIES_H

#include "../GEAR/radiation_isrf.h"
#include "../GEAR/radiation_selection.h"
#include "../GEAR/radiation_struct.h"
#include "../GEAR/stellar_evolution.h"
#include "../GEAR/stellar_evolution_struct.h"
#include "chemistry.h"
#include "hydro_properties.h"

#include <strings.h>

/* Default value for the terminal momentum normalisation factor. */
#define DEFAULT_P_TERMINAL_0_MSUN_KM_PER_S 2.5e5

/* Idealized Sedov solution in a homogenous background*/
#define DEFAULT_F_KIN_0 0.28

#define default_dt_evolution_factor_max 300.0
#define default_event_dt_floor_Myr 1e-4

/**
 * @brief Properties of the GEAR feedback model.
 */
struct feedback_props {

  /*! Whether sinks are configured; set by sink_props_init(), 0 otherwise. */
  int with_sinks;

  /*! Supernovae energy effectively deposited */
  float supernovae_efficiency;

  /*! The stellar model */
  struct stellar_model stellar_model;

  /*! The stellar model for first stars */
  struct stellar_model stellar_model_first_stars;

  /* Metallicity limits for the first stars */
  float metallicity_max_first_stars;

  /* Metallicity [Fe/H] transition for the first stars */
  float imf_transition_metallicity;

  /* Comoving maximal radius for feedback injection */
  float r_max;

#if FEEDBACK_GEAR_MECHANICAL_MODE == 2
  /* Idealized fraction of the total energy of the SN available to kinetic
     energy. It must respect 0 <= f_kin_0 <= 1 */
  float f_kin_0;
#endif

  /* Terminal momentum normalisation factor (in internal units). */
  float p_terminal_0;

  /* Enable the correction factor to momentum if multiple SN affect a gas
     particle during one timestep. This factor ensures exact energy
     conservation in the case of multiple SN. */
  char enable_multiple_SN_momentum_correction_factor;

  /* Set the viscosity to its maximum and the conduction to zero for gas that
     receives the thermal energy of a SN in its energy-conserving phase */
  char enable_SN_diffusive_feedback_reset;

  /*! Pre-supernova feedback energy effectively deposited */
  float winds_efficiency;

  /*! Do stellar wind feedback? */
  char with_stellar_wind_feedback;

  /* ------------- Star evolution timestep properties ------------- */

  /*! Timestep refinement factor of SSP stars as lifetime_myr -> 0. */
  float dt_evolution_factor_max;

  /*! Floor on the event-anchored star timestep terms, in internal units after
   * init. Never zero. */
  float event_dt_floor_Myr;

  /* The subgrid radiation fields have the names and the meaning of the GEAR
     thermal module's #feedback_props: the shared GEAR radiation code reads
     them by name. */

  /* ------------- Subgrid Radiation properties ------------- */

  /* The radiation processes enabled */
  int radiation_policy;

  /*! Radiation pressure momentum effectively injected */
  float radiation_pressure_efficiency;

  /*! Transport the ISRF with the packet hop? With 0, a star adds its dose to
   * the field of the receivers at once. Only meaningful when
   * radiation_policy_isrf is set. */
  char ISRF_propagation;

  /*! Do the H2 lines absorb the Lyman-Werner light along its path? The packet
   * carries the H2 column it crossed and the H2 dissociation rate is read
   * from the dissociating part of the light. Needs ISRF_propagation. */
  char ISRF_H2_transported_column;

  /*! Band-edge weights lambda_E(PE), lambda_E(LW), lambda_N(LW). Never 0 or
   * 1. */
  double band_edge_weight_pe;
  double band_edge_weight_lw;
  double band_edge_photon_weight_lw;

  /*! Active #isrf_dust_extinction_path_mechanism. */
  char ISRF_dust_extinction_path_mechanism;

  /*! Path R of #isrf_dust_extinction_path_constant_kernel_path, in kernel
   * support radii. Only parsed for that mechanism. */
  float ISRF_dust_extinction_path_in_kernel_radii;

  /*! Temperature cap in K of
   * #isrf_dust_extinction_path_temperature_capped_jeans. */
  float ISRF_dust_extinction_jeans_temperature_cap_K;

  /*! Margin `f_dt` of the step bound `f_dt a h_i / v` of the packet transport
   * with the fixed light speed, see feedback_props_init() for its range. */
  float ISRF_packet_light_speed_time_step_margin;

  /*! Speed limit of the light of the packet transport, a
   * #isrf_packet_light_speed. */
  int ISRF_packet_light_speed;

  /*! Limit speed of the packet transport as a fraction of the speed of light.
   * Read only when #ISRF_packet_light_speed is not unlimited. */
  float ISRF_packet_light_speed_fraction_of_c;

  /*! Minimum speed of the packet hops with the cap light speed, internal
   * units. The gas time step is bounded by `a h_i / v`. 0 is off. */
  float ISRF_packet_minimum_hop_speed;

  /*! Time constant of the running mean of the packet field, internal units. 0
   * is off. */
  float ISRF_packet_read_mean_time;

  /*! Octant frame, cone power, light speed switch and LW population factor of
   * the packet transport. */
  struct radiation_packet_constants ISRF_packet_constants;

  /*! Test beams, see #radiation_packet_inject_test_beams. */
  float ISRF_packet_test_beam[RADIATION_PACKET_TEST_BEAMS]
                             [RADIATION_PACKET_TEST_BEAM_FIELDS];

  /*! Distance behind the particle, in smoothing lengths, of the origin of the
   * test beams. Large is collimated, 1 fans the first hop out. */
  float ISRF_packet_test_beam_origin_distance_h;

  /*! Minimal density to consider a particle eligible for HII ionization */
  float HII_min_density;

  /*! HII region rebuild frequency */
  float HII_rebuild_time;

  /*! Maximun age of star particle to trigger the HII region algorithm */
  float HII_max_age;

  /*! Boundary particle the photon budget cannot fully ionize: 0 =
   * probabilistic, 1 = always ionize it. */
  char HII_deterministic_boundary_ionization;

  /*! Rotate each star's HEALPix cone frame by a rotation set by its ID and,
   * with HII_cone_frame_redraw_period > 0, by its pass epoch (1, the
   * default), or keep the cones fixed to the box axes (0). */
  char HII_random_cone_frame_per_star;

  /*! Number of the star's own HII passes between two draws of its cone
   * frame; 0 keeps the frame for the star's life. */
  int HII_cone_frame_redraw_period;

  /*! Floor on the interval the photon budget is integrated over. */
  float HII_rebuild_floor_Myr;

  /*! Keep the photons of a pass stopped at the tree coverage for the next
   * pass (1), or count them as escaped (0). */
  char HII_carry_photons_at_coverage_stop;
};

/* The shared radiation parameters read the fields above. */
#include "../GEAR/radiation_properties.h"

/**
 * @brief Does this run need the radiation task layer (HII gather and
 * ionization tasks)? Only with the HII regions, so that a run without them
 * builds no radiation task.
 *
 * @param fp The #feedback_props.
 */
__attribute__((always_inline)) INLINE static int
feedback_props_radiation_tasks_needed(const struct feedback_props *fp) {
  return (fp->radiation_policy & radiation_policy_photoionization) != 0;
}

/**
 * @brief Print the feedback model.
 *
 * @param feedback_props The #feedback_props
 */
__attribute__((always_inline)) INLINE static void feedback_props_print(
    const struct feedback_props *feedback_props) {

  /* Only the master print */
  if (engine_rank != 0) {
    return;
  }

  /* Print the name of the elements */
  char txt[GEAR_CHEMISTRY_ELEMENT_COUNT * (GEAR_LABELS_SIZE + 2)] = "";
  for (int i = 0; i < GEAR_CHEMISTRY_ELEMENT_COUNT; i++) {
    if (i != 0) {
      strcat(txt, ", ");
    }
    strcat(txt, stellar_evolution_get_element_name(
                    &feedback_props->stellar_model, i));
  }

  if (engine_rank == 0) {
    message("Chemistry elements: %s", txt);
  }

  /* Print the feedback properties */
  message("Supernovae efficiency = %.2g",
          feedback_props->supernovae_efficiency);
  message("Stellar wind feedback = %s",
          feedback_props->with_stellar_wind_feedback ? "ON" : "OFF");
  message("Stellar winds efficiency = %.2g", feedback_props->winds_efficiency);
  message("Yields table = %s", feedback_props->stellar_model.yields_table);
  message("Star evolution dt_evolution_factor_max = %g",
          feedback_props->dt_evolution_factor_max);
  message("Star evolution event_dt_floor (internal units) = %g",
          feedback_props->event_dt_floor_Myr);

  /* Print the stellar model */
  stellar_model_print(&feedback_props->stellar_model);

  /* Print the first stars */
  if (feedback_props->metallicity_max_first_stars != -1) {
    message("Yields table first stars = %s",
            feedback_props->stellar_model_first_stars.yields_table);
    stellar_model_print(&feedback_props->stellar_model_first_stars);
    message("Metallicity max for the first stars (in abundance) = %g",
            feedback_props->imf_transition_metallicity);
    message("Metallicity max for the first stars (in mass fraction) = %g",
            feedback_props->metallicity_max_first_stars);
  }

  message(
      "Subgrid radiation parts compiled (--with-subgrid-radiation) =%s%s%s%s",
      RADIATION_COMPILED_PRESSURE ? " rp" : "",
      RADIATION_COMPILED_HII ? " hii" : "",
      RADIATION_COMPILED_ISRF ? " isrf" : "",
      radiation_selection_absent_mask() ==
              (RADIATION_SELECTION_BIT_PRESSURE | RADIATION_SELECTION_BIT_HII |
               RADIATION_SELECTION_BIT_ISRF)
          ? " none"
          : "");

  feedback_props_print_radiation(feedback_props);
}

/**
 * @brief Initialize the global properties of the feedback scheme.
 *
 * @param fp The #feedback_props.
 * @param phys_const The physical constants in the internal unit system.
 * @param us The internal unit system.
 * @param params The parsed parameters.
 * @param hydro_props The already read-in properties of the hydro scheme.
 * @param cosmo The cosmological model.
 */
__attribute__((always_inline)) INLINE static void feedback_props_init(
    struct feedback_props *fp, const struct phys_const *phys_const,
    const struct unit_system *us, struct swift_params *params,
    const struct hydro_props *hydro_props, const struct cosmology *cosmo) {

  /* sink_props_init() writes with_sinks after this function returns. */
  bzero(fp, sizeof(struct feedback_props));

  /* Every operator-state writer trusts the owner map. Mirrored on restart by
     feedback_props_restore_radiation(). */
  feedback_check_isrf_operator_owner_map(
      radiation_isrf_moment_to_operator, ISRF_MOMENT_COUNT,
      radiation_isrf_operator_owner, ISRF_OPERATOR_COUNT);

  /* Supernovae energy efficiency */
  fp->supernovae_efficiency =
      parser_get_param_double(params, "GEARFeedback:supernovae_efficiency");

  /* Activate the stellar wind feedback */
  fp->with_stellar_wind_feedback = (char)parser_get_param_int(
      params, "GEARFeedback:with_stellar_wind_feedback");

  /* Pre-Supernovae energy efficiency */
  double w_efficiency = 0.0;
  if (fp->with_stellar_wind_feedback) {
    w_efficiency = parser_get_param_double(
        params, "GEARFeedback:stellar_winds_efficiency");
  }

  fp->winds_efficiency = w_efficiency;

  /* Every subgrid radiation channel switch, and the radiation pressure
     efficiency. */
  const char with_radiation =
      feedback_props_init_radiation_switches(fp, params);

  /* filename of the chemistry tables. */
  parser_get_param_string(params, "GEARFeedback:yields_table",
                          fp->stellar_model.yields_table);

  /* Initialize the stellar models. */
  stellar_evolution_props_init(&fp->stellar_model, phys_const, us, params,
                               cosmo, fp->with_stellar_wind_feedback,
                               with_radiation);

  /* Announce the H2 photodissociation coefficient, once per run (not for the
     first-stars model). */
  radiation_set_lw_photon_energy_cgs(&fp->stellar_model.rad,
                                     &fp->stellar_model);

  /* Announce the band-edge weights. */
  radiation_set_band_edge_coefficients(fp, &fp->stellar_model.rad,
                                       &fp->stellar_model);

  /* Read the metallicity threshold */
  fp->imf_transition_metallicity = parser_get_opt_param_float(
      params, "GEARFeedback:imf_transition_metallicity", 0);

  /* Read and get the solar abundances */
  struct chemistry_global_data data;
  bzero(&data, sizeof(struct chemistry_global_data));
  chemistry_read_solar_abundances(params, &data);

  const int iFe = stellar_evolution_get_element_index(&fp->stellar_model, "Fe");
  const float XFe = data.solar_abundances[iFe];

  if (fp->imf_transition_metallicity == 0)
    fp->metallicity_max_first_stars = -1;
  else
    fp->metallicity_max_first_stars =
        pow(10, fp->imf_transition_metallicity) * XFe;

  /* Now initialize the first stars. */
  if (fp->metallicity_max_first_stars == -1) {
    message("First stars are disabled.");
  } else {
    if (fp->metallicity_max_first_stars < 0) {
      error(
          "The metallicity threshold for the first stars is in mass fraction. "
          "It cannot be lower than 0.");
    }
    message("Reading the stellar model for the first stars");
    parser_get_param_string(params, "GEARFeedback:yields_table_first_stars",
                            fp->stellar_model_first_stars.yields_table);
    stellar_evolution_props_init(&fp->stellar_model_first_stars, phys_const, us,
                                 params, cosmo, fp->with_stellar_wind_feedback,
                                 with_radiation);
  }

  /* ------------- Star evolution timestep properties ------------- */
  const double Myr_internal_units = 1e6 * phys_const->const_year;

  fp->dt_evolution_factor_max =
      parser_get_opt_param_float(params, "GEARFeedback:dt_evolution_factor_max",
                                 default_dt_evolution_factor_max);

  if (fp->dt_evolution_factor_max < 1.f)
    error("GEARFeedback:dt_evolution_factor_max must be >= 1 (got %g).",
          fp->dt_evolution_factor_max);

  fp->event_dt_floor_Myr = parser_get_opt_param_float(
      params, "GEARFeedback:event_dt_floor_Myr", default_event_dt_floor_Myr);

  if (fp->event_dt_floor_Myr <= 0.f)
    error("GEARFeedback:event_dt_floor_Myr must be > 0 (got %g).",
          fp->event_dt_floor_Myr);

  fp->event_dt_floor_Myr *= Myr_internal_units;

  /* The floor must exceed dt_min to avoid get_spart_timestep()'s error. */
  const double dt_min =
      parser_get_param_double(params, "TimeIntegration:dt_min");
  if (fp->event_dt_floor_Myr <= dt_min)
    error(
        "GEARFeedback:event_dt_floor_Myr (%g, internal units) must exceed "
        "TimeIntegration:dt_min (%g, internal units).",
        fp->event_dt_floor_Myr, dt_min);

  /* ------------- Subgrid Radiation properties ------------- */
  feedback_props_init_radiation(fp, phys_const, us, params, hydro_props);

  /*****************************************/
  /* Mechanical feedback properties */
  /*****************************************/
  /* Get the maximal feedback radius */
  const float default_r_max = 2.0e3 * phys_const->const_parsec;

  fp->r_max = parser_get_opt_param_float(params, "GEARFeedback:maximal_radius",
                                         default_r_max);

  /* Get the fraction of the SN energy available to kinetic energy. */
#if FEEDBACK_GEAR_MECHANICAL_MODE == 2
  fp->f_kin_0 = parser_get_opt_param_float(params, "GEARFeedback:f_kin_0",
                                           DEFAULT_F_KIN_0);

  /* f_kin_0 = 0 would give a zero coupled kinetic energy and divisions by 0 */
  if (fp->f_kin_0 <= 0 || fp->f_kin_0 > 1) {
    error("f_kin_0 must be comprised between 0 and 1  (0 < f_kin_0 <= 1)!");
  }
#endif

  /* Get the terminal momentum normalisation */
  fp->p_terminal_0 = parser_get_opt_param_float(
      params, "GEARFeedback:terminal_momentum_normalisation_Msun_km_per_s",
      DEFAULT_P_TERMINAL_0_MSUN_KM_PER_S);

  /* Convert to internal units. The 1e5 term converts km/s to cm/s. */
  fp->p_terminal_0 *= phys_const->const_solar_mass * 1e5 /
                      units_cgs_conversion_factor(us, UNIT_CONV_VELOCITY);

  /* Do we want to correct the total momentum of the gas particles after
     multiple SN ? */
  fp->enable_multiple_SN_momentum_correction_factor = parser_get_opt_param_int(
      params, "GEARFeedback:enable_multiple_SN_momentum_correction_factor", 0);

  fp->enable_SN_diffusive_feedback_reset = parser_get_opt_param_int(
      params, "GEARFeedback:enable_SN_diffusive_feedback_reset", 1);

  /* Print the stellar properties */
  feedback_props_print(fp);

  /* Print a final message. */
  if (engine_rank == 0) {
    message("Stellar feedback initialized");
  }
}

#endif /* SWIFT_GEAR_FEEDBACK_PROPERTIES_H */
