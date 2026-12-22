/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2018 Loic Hausammann (loic.hausammann@epfl.ch)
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
#ifndef SWIFT_GEAR_FEEDBACK_PROPERTIES_H
#define SWIFT_GEAR_FEEDBACK_PROPERTIES_H

#include "../GEAR/radiation_hii.h"
#include "../GEAR/radiation_isrf.h"
#include "../GEAR/radiation_selection.h"
#include "../GEAR/stellar_evolution.h"
#include "../GEAR/stellar_evolution_struct.h"
#include "chemistry.h"
#include "dimension.h"
#include "hydro_properties.h"
#include "minmax.h"
#include "stars/GEAR/stars_timestep.h"

#include <math.h>
#include <string.h>

#define default_HII_min_density_Hpcm3 1.0
#define default_HII_max_age_Myr 20.0
#define default_HII_rebuild_time_Myr 0.1
#define default_HII_deterministic_boundary_ionization 0
#define default_HII_random_cone_frame_per_star 1
#define default_HII_cone_frame_redraw_period 0
#define default_HII_rebuild_floor_Myr 1e-4
#define default_HII_carry_photons_at_coverage_stop 1
#define default_event_dt_floor_Myr 0.01
/* One kernel support radius: the largest path with the star inside the
 * receiver's kernel. */
#define default_ISRF_dust_extinction_path_in_kernel_radii 1.0

/* Temperature cap in K of the temperature_capped_jeans extinction path:
 * Safranek-Shrader et al. (2017), MNRAS 465, 885, Section 3.4. */
#define default_ISRF_dust_extinction_jeans_temperature_cap_K 40.0

/**
 * @brief The subgrid radiation feedback processes.
 */
enum radiation_policy {
  radiation_policy_none = 0,
  /*! Photoionization (Strömgren sphere). */
  radiation_policy_photoionization = (1 << 0),
  /*! Radiation pressure from the stars' bolometric luminosity */
  radiation_policy_radiation_pressure = (1 << 1),

  /*! Interstellar radiation field: photoelectric heating and H2
   * photodissociation. */
  radiation_policy_isrf = (1 << 2),
};

/**
 * @brief Speed limit of the light of the packet transport
 * (GEARFeedback:ISRF_packet_light_speed). The integer values go to the restart
 * file.
 */
enum isrf_packet_light_speed {
  /*! A share arrives at the next step of its receiver, whatever the distance.
   * The light can move faster than c. For debugging only. */
  isrf_packet_light_speed_unlimited = 0,
  /*! A share arrives no earlier than its path divided by the limit speed,
   * in the frame of the gas: gas that moves away from the sender faster than
   * 0.99 of the limit speed gets its light early. The step is not bounded:
   * the light moves at most one kernel per gas step, so the gas step sets its
   * speed, typically far below the limit. Default. */
  isrf_packet_light_speed_cap = 1,
  /*! As the cap, and the time step is bounded so that the light can move at
   * the limit speed, at the cost of many more steps. */
  isrf_packet_light_speed_fixed = 2,
};

/*! Values of GEARFeedback:ISRF_packet_light_speed. */
#define isrf_packet_light_speed_name_unlimited "unlimited"
#define isrf_packet_light_speed_name_cap "cap"
#define isrf_packet_light_speed_name_fixed "fixed"

/*! Default limit speed of the packet transport, as a fraction of the speed of
 * light. A share to a receiver that moves away from the sender at the speed
 * `u` arrives after the separation over `v - u`, at most 100 times the
 * separation over `v`. The limit holds in the frame of the gas: a sender that
 * moves towards the receiver between its stamp and its booking, or a receiver
 * that speeds up after it, can make the front move at up to `v + u` in the
 * frame of the box, which is harmless for `v` near `c`. */
#define default_ISRF_packet_light_speed_fraction_of_c 0.99f

/*! Default power of the soft transmission cone. */
#define default_ISRF_packet_cone_power 4.f

/*! Default time constant of the running mean of the packet field, in Myr. */
#define default_ISRF_packet_read_mean_time_Myr 0.f

/*! Default angles in degrees of the frame of the packet reception slots: a
 * generic rotation, not aligned with the box. */
#define default_ISRF_packet_octant_frame_angle_x_deg 24.f
#define default_ISRF_packet_octant_frame_angle_y_deg 36.f
#define default_ISRF_packet_octant_frame_angle_z_deg 66.f

/*! Default seed offset of the packet octant frame. 0 is the frame of the
 * angles alone. */
#define default_ISRF_packet_octant_frame_seed_offset 0

/*! Default distance of the origin of the test beams behind the particle, in
 * smoothing lengths. */
#define default_ISRF_packet_test_beam_origin_distance_h 1000.f

/**
 * @brief Dust extinction path of the LW/PE bands
 * (GEARFeedback:ISRF_dust_extinction_path).
 */
enum isrf_dust_extinction_path_mechanism {
  /*! `l = R * kernel_gamma * h_j`, with `R` =
   * #feedback_props.ISRF_dust_extinction_path_in_kernel_radii. */
  isrf_dust_extinction_path_constant_kernel_path = 0,
  /*! `l = r`, the star-to-particle separation of the pair. */
  isrf_dust_extinction_path_pair_separation = 1,
  /*! `l = min(lambda_J(min(T, T_cap)), kernel_gamma * h_j)`, with `T_cap` =
   * #feedback_props.ISRF_dust_extinction_jeans_temperature_cap_K. */
  isrf_dust_extinction_path_temperature_capped_jeans = 2,
};

/**
 * @brief Properties of the GEAR feedback model.
 */
struct feedback_props {

  /*! Whether sinks are configured; set by sink_props_init(), 0 otherwise. */
  int with_sinks;

  /*! Supernovae energy effectively deposited */
  float supernovae_efficiency;

  /* ------------- Stellar model properties ------------- */

  /*! The stellar model */
  struct stellar_model stellar_model;

  /*! The stellar model for first stars */
  struct stellar_model stellar_model_first_stars;

  /*! Metallicity limits for the first stars */
  float metallicity_max_first_stars;

  /*! Metallicity [Fe/H] transition for the first stars */
  float imf_transition_metallicity;

  /* ------------- Star evolution timestep properties ------------- */

  /*! Floor on the time of a star to its first SNII or its death, in internal
   * units after init. Never zero. */
  float event_dt_floor_Myr;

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
  double band_edge_weight_PE;
  double band_edge_weight_LW;
  double band_edge_photon_weight_LW;

  /*! Active #isrf_dust_extinction_path_mechanism. */
  char ISRF_dust_extinction_path_mechanism;

  /*! Path R of #isrf_dust_extinction_path_constant_kernel_path, in kernel
   * support radii. Only parsed for that mechanism. */
  float ISRF_dust_extinction_path_in_kernel_radii;

  /*! Temperature cap in K of
   * #isrf_dust_extinction_path_temperature_capped_jeans. */
  float ISRF_dust_extinction_jeans_temperature_cap_K;

  /*! Margin `f_dt` of the step bound `f_dt a h_i / v` of the packet transport
   * with the fixed light speed, see feedback_props_init_isrf() for its range.
   */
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
  float HII_rebuild_floor_time;

  /*! Keep the photons of a pass stopped at the tree coverage for the next
   * pass (1), or count them as escaped (0). */
  char HII_carry_photons_at_coverage_stop;

  /* ------------- Stellar winds properties ------------- */

  /*! Pre-supernova feedback energy effectively deposited */
  float winds_efficiency;

  /*! Do stellar wind feedback? */
  char with_stellar_wind_feedback;

  /*! Correct the momentum and the thermal energy of a gas particle that
     several events reach in one timestep, so that the energy is conserved */
  char enable_multiple_SN_momentum_correction_factor;

  /*! radiation_selection_absent_mask() of the build that started the run.
      Last, in the tail padding, so that the struct keeps its size. */
  int radiation_absent_parts;
};

/**
 * @brief Does this run need cooling_init() to have run, so that the ISRF
 * reads a real local_dust_to_gas_ratio?
 *
 * @param feedback_props The #feedback_props.
 * @return True if the ISRF is enabled.
 */
__attribute__((always_inline)) INLINE static int
feedback_props_needs_cooling_initialized(
    const struct feedback_props *feedback_props) {
  return (feedback_props->radiation_policy & radiation_policy_isrf) != 0;
}

/**
 * @brief Do the stars build HII regions (GEARFeedback:with_photoionization)?
 *
 * @param feedback_props The #feedback_props.
 * @return True if the HII photoionization is on.
 */
__attribute__((always_inline)) INLINE static int
feedback_props_do_photoionization(const struct feedback_props *feedback_props) {
  return (feedback_props->radiation_policy &
          radiation_policy_photoionization) != 0;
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

  /* Grouped like GEARFeedback in parameter_example.yml. */

  /* Stellar evolution */
  message("Yields table                                               = %s",
          feedback_props->stellar_model.yields_table);
  message("event_dt_floor (internal units)                            = %g",
          feedback_props->event_dt_floor_Myr);

  /* Print the stellar model */
  stellar_model_print(&feedback_props->stellar_model);

  /* Print the first stars */
  if (feedback_props->metallicity_max_first_stars != -1) {
    message("Yields table first stars                                 = %s",
            feedback_props->stellar_model_first_stars.yields_table);
    stellar_model_print(&feedback_props->stellar_model_first_stars);
    message("Metallicity max for the first stars (in abundance)       = %g",
            feedback_props->imf_transition_metallicity);
    message("Metallicity max for the first stars (in mass fraction)   = %g",
            feedback_props->metallicity_max_first_stars);
  }

  /* Supernovae */
  message("Supernovae efficiency                                      = %.2g",
          feedback_props->supernovae_efficiency);

  /* Stellar winds */
  message("Stellar wind feedback                                      = %s",
          feedback_props->with_stellar_wind_feedback ? "ON" : "OFF");
  message("Stellar winds efficiency                                   = %.2g",
          feedback_props->winds_efficiency);
  message("Multiple-event correction                                  = %s",
          feedback_props->enable_multiple_SN_momentum_correction_factor
              ? "ON"
              : "OFF");

  message(
      "Subgrid radiation parts compiled (--with-subgrid-radiation) =%s%s%s%s%s",
      RADIATION_COMPILED_PRESSURE ? " rp" : "",
      RADIATION_COMPILED_HII ? " hii" : "",
      RADIATION_COMPILED_ISRF ? " isrf" : "",
      RADIATION_COMPILED_SOBOLEV ? " sobolev" : "",
      radiation_selection_absent_mask() ==
              (RADIATION_SELECTION_BIT_PRESSURE | RADIATION_SELECTION_BIT_HII |
               RADIATION_SELECTION_BIT_ISRF | RADIATION_SELECTION_BIT_SOBOLEV)
          ? " none"
          : "");

  /* Radiation pressure */
  message(
      "Radiation pressure                                         = %i",
      feedback_props->radiation_policy & radiation_policy_radiation_pressure);
  message("Radiation pressure efficiency                              = %.2g",
          feedback_props->radiation_pressure_efficiency);

  /* HII regions */
  const char do_photoionization =
      feedback_props->radiation_policy & radiation_policy_photoionization;
  message("Photoionization                                            = %i",
          do_photoionization);

  if (do_photoionization) {
    message("HII region minimal gas density (internal units)            = %g",
            feedback_props->HII_min_density);
    message("HII boundary ionization mode                               = %s",
            feedback_props->HII_deterministic_boundary_ionization
                ? "deterministic"
                : "probabilistic");
    message("HII random cone frame per star                             = %s",
            feedback_props->HII_random_cone_frame_per_star ? "on" : "off");
    message("HII cone frame redraw period (star passes)                 = %d",
            feedback_props->HII_cone_frame_redraw_period);
    message("HII max age (internal units)                               = %g",
            feedback_props->HII_max_age);
    message("HII rebuild time (internal units)                          = %g",
            feedback_props->HII_rebuild_time);
    message("HII rebuild floor (internal units)                         = %g",
            feedback_props->HII_rebuild_floor_time);
    message("HII carry photons at the coverage stop                     = %s",
            feedback_props->HII_carry_photons_at_coverage_stop ? "on" : "off");
  }

  /* ISRF */
  const char do_photoelectric_heating =
      feedback_props->radiation_policy & radiation_policy_isrf;
  message("Photo-electric heating / H2 photodissociation (ISRF)       = %i",
          do_photoelectric_heating);
  if (do_photoelectric_heating) {
    message("ISRF propagation                                           = %s",
            feedback_props->ISRF_propagation ? "ON" : "OFF (injection only)");
    message("ISRF LW population dissociation factor (tables)            = %s",
            feedback_props->ISRF_packet_constants.LW_population_track ? "ON"
                                                                      : "OFF");
    message("ISRF LW dissociation factor bound                          = %.6g",
            feedback_props->ISRF_packet_constants.LW_dissociating_factor_max);
    message("ISRF cooling field                                         = %s",
            feedback_props->ISRF_packet_constants.cooling_reads_own_field
                ? radiation_cooling_field_name_own_field
                : radiation_dissociating_input_name(
                      feedback_props->ISRF_packet_constants
                          .cooling_dissociating_input));
    if (feedback_props->ISRF_propagation) {
      message(
          "ISRF transport                                             = packet "
          "hop (the only scheme)");
      message("ISRF packet transmission cone power                        = %g",
              feedback_props->ISRF_packet_constants.cone_power);
      message("ISRF packet light speed limit                              = %s",
              feedback_props->ISRF_packet_light_speed ==
                      isrf_packet_light_speed_fixed
                  ? isrf_packet_light_speed_name_fixed
              : feedback_props->ISRF_packet_light_speed ==
                      isrf_packet_light_speed_cap
                  ? isrf_packet_light_speed_name_cap
                  : isrf_packet_light_speed_name_unlimited);
      if (feedback_props->ISRF_packet_light_speed !=
          isrf_packet_light_speed_unlimited)
        message(
            "ISRF packet limit speed (fraction of c)                    = %g",
            feedback_props->ISRF_packet_light_speed_fraction_of_c);
      if (feedback_props->ISRF_packet_light_speed ==
          isrf_packet_light_speed_fixed)
        message(
            "ISRF packet light speed time step margin                   = %g",
            feedback_props->ISRF_packet_light_speed_time_step_margin);
      if (feedback_props->ISRF_packet_minimum_hop_speed > 0.f)
        message(
            "ISRF packet minimum hop speed (internal units)             = %g",
            feedback_props->ISRF_packet_minimum_hop_speed);
      message("ISRF packet field read mean time (internal units, 0 = off) = %g",
              feedback_props->ISRF_packet_read_mean_time);
      message("ISRF transported H2 column along the packet path           = %s",
              feedback_props->ISRF_H2_transported_column ? "ON" : "OFF");
      message(
          "ISRF packet octant frame rotation (row-major)              = "
          "%g %g %g, %g %g %g, %g %g %g",
          feedback_props->ISRF_packet_constants.octant_frame[0],
          feedback_props->ISRF_packet_constants.octant_frame[1],
          feedback_props->ISRF_packet_constants.octant_frame[2],
          feedback_props->ISRF_packet_constants.octant_frame[3],
          feedback_props->ISRF_packet_constants.octant_frame[4],
          feedback_props->ISRF_packet_constants.octant_frame[5],
          feedback_props->ISRF_packet_constants.octant_frame[6],
          feedback_props->ISRF_packet_constants.octant_frame[7],
          feedback_props->ISRF_packet_constants.octant_frame[8]);
    }
  }
}

/**
 * @brief Enforce that the operator -> owning-moment map is the first-match
 * reverse of the moment -> operator map.
 *
 * @p owner[o] must be the lowest-index entry of @p forward equal to @p o.
 * Every operator must own a moment. The maps are arguments so a unit test can
 * pass synthetic ones.
 *
 * @param forward Moment -> operator map (#radiation_isrf_moment_to_operator
 * or a test stand-in).
 * @param n_moments Number of entries in @p forward.
 * @param owner Operator -> owning-moment map (#radiation_isrf_operator_owner
 * or a test stand-in).
 * @param n_operators Number of entries in @p owner.
 */
__attribute__((always_inline)) INLINE static void
feedback_check_isrf_operator_owner_map(
    const enum radiation_isrf_operator *forward, int n_moments,
    const enum radiation_isrf_moment *owner, int n_operators) {

  for (int m = 0; m < n_moments; m++)
    if ((int)forward[m] < 0 || (int)forward[m] >= n_operators)
      error(
          "the moment->operator map's entry %d is %d, out of range "
          "[0, %d): would index feedback_part_data.isrf_operator out of "
          "bounds.",
          m, (int)forward[m], n_operators);

  for (int o = 0; o < n_operators; o++)
    if ((int)owner[o] < 0 || (int)owner[o] >= n_moments)
      error(
          "the operator->owner map's entry %d is %d, out of range "
          "[0, %d): would index moment-keyed state out of bounds.",
          o, (int)owner[o], n_moments);

  for (int o = 0; o < n_operators; o++) {
    int first = -1;
    for (int m = 0; m < n_moments; m++)
      if ((int)forward[m] == o) {
        first = m;
        break;
      }
    if (first == -1)
      error(
          "no moment maps to operator %d through the moment->operator "
          "map: every operator must own at least one moment.",
          o);
    if ((int)owner[o] != first)
      error(
          "the operator->owner map's entry %d is %d, but the first moment "
          "mapping to operator %d is %d: the owner must be the first "
          "moment that maps to the operator, not merely any moment that "
          "does.",
          o, (int)owner[o], o, first);
  }
}

/**
 * @brief Read and check the speed limit of the light of the packet transport
 * (GEARFeedback:ISRF_packet_light_speed and
 * GEARFeedback:ISRF_packet_light_speed_fraction_of_c).
 *
 * A key left out gives the mode cap with ISRF_propagation, and unlimited
 * otherwise. Writes a warning for the mode unlimited, for which light can move
 * faster than c, and for a fraction above 0.99, for which gas faster than `(1
 * - fraction) c` can push the front above c. A limited mode also prints a
 * message that the limit applies in the gas frame, so that gas which moves
 * away faster than 0.99 of the limit speed gets its light early. Stops the run
 * on an unknown mode, on a fraction outside (0, 1] and on a limit without
 * ISRF_propagation, which must already be set in #fp.
 *
 * @param params The parameter file.
 * @param fp The #feedback_props, with ISRF_propagation set.
 */
INLINE static void feedback_props_read_packet_light_speed(
    struct swift_params *params, struct feedback_props *fp) {

  const int packet_hop = fp->ISRF_propagation;
  char light_speed[PARSER_MAX_LINE_SIZE];
  parser_get_opt_param_string(
      params, "GEARFeedback:ISRF_packet_light_speed", light_speed,
      packet_hop ? isrf_packet_light_speed_name_cap
                 : isrf_packet_light_speed_name_unlimited);
  if (strcmp(light_speed, isrf_packet_light_speed_name_unlimited) == 0)
    fp->ISRF_packet_light_speed = isrf_packet_light_speed_unlimited;
  else if (strcmp(light_speed, isrf_packet_light_speed_name_cap) == 0)
    fp->ISRF_packet_light_speed = isrf_packet_light_speed_cap;
  else if (strcmp(light_speed, isrf_packet_light_speed_name_fixed) == 0)
    fp->ISRF_packet_light_speed = isrf_packet_light_speed_fixed;
  else
    error(
        "GEARFeedback:ISRF_packet_light_speed must be %s, %s or %s, got '%s'.",
        isrf_packet_light_speed_name_unlimited,
        isrf_packet_light_speed_name_cap, isrf_packet_light_speed_name_fixed,
        light_speed);
  fp->ISRF_packet_light_speed_fraction_of_c = parser_get_opt_param_float(
      params, "GEARFeedback:ISRF_packet_light_speed_fraction_of_c",
      default_ISRF_packet_light_speed_fraction_of_c);
  if (fp->ISRF_packet_light_speed != isrf_packet_light_speed_unlimited &&
      !(fp->ISRF_packet_light_speed_fraction_of_c > 0.f &&
        fp->ISRF_packet_light_speed_fraction_of_c <= 1.f))
    error(
        "GEARFeedback:ISRF_packet_light_speed_fraction_of_c must be in "
        "(0, 1] (got %g).",
        fp->ISRF_packet_light_speed_fraction_of_c);
  fp->ISRF_packet_constants.light_speed_limited =
      fp->ISRF_packet_light_speed != isrf_packet_light_speed_unlimited;
  if (fp->ISRF_packet_light_speed != isrf_packet_light_speed_unlimited &&
      !fp->ISRF_propagation)
    error(
        "GEARFeedback:ISRF_packet_light_speed: %s acts only with "
        "GEARFeedback:ISRF_propagation: 1.",
        light_speed);
  if (packet_hop &&
      fp->ISRF_packet_light_speed == isrf_packet_light_speed_unlimited)
    warning(
        "GEARFeedback:ISRF_packet_light_speed: unlimited lets the light of "
        "the packet transport move faster than c. Use it for debugging only.");
  if (packet_hop &&
      fp->ISRF_packet_light_speed != isrf_packet_light_speed_unlimited)
    message(
        "GEARFeedback:ISRF_packet_light_speed: %s, light limited to v = f c "
        "in the gas frame.",
        light_speed);
  if (packet_hop &&
      fp->ISRF_packet_light_speed != isrf_packet_light_speed_unlimited &&
      fp->ISRF_packet_light_speed_fraction_of_c > 0.99f)
    warning(
        "GEARFeedback:ISRF_packet_light_speed_fraction_of_c = %g: gas that "
        "moves faster than (1 - fraction) c can make the light front move "
        "faster than c in the frame of the box.",
        fp->ISRF_packet_light_speed_fraction_of_c);
}

__attribute__((always_inline)) INLINE static void feedback_props_init_isrf(
    struct feedback_props *fp, const struct unit_system *us,
    struct swift_params *params, const struct hydro_props *hydro_props,
    const char with_interstellar_radiation_field,
    const double Myr_internal_units);

__attribute__((always_inline)) INLINE static void feedback_props_init_hii(
    struct feedback_props *fp, const struct phys_const *phys_const,
    const struct unit_system *us, struct swift_params *params,
    const char with_photoionization, const double dt_limit_factor,
    const double dt_min, const double Myr_internal_units);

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

  /* Several fields are only assigned in conditional branches but read
   * unconditionally downstream. sink_props_init() writes with_sinks after
   * this function returns. */
  bzero(fp, sizeof(struct feedback_props));

  /* Every operator-state writer trusts the owner map. Mirrored on restart by
   * feedback_struct_restore(). */
  feedback_check_isrf_operator_owner_map(
      radiation_isrf_moment_to_operator, ISRF_MOMENT_COUNT,
      radiation_isrf_operator_owner, ISRF_OPERATOR_COUNT);

  /* Supernovae energy efficiency */
  double e_efficiency =
      parser_get_param_double(params, "GEARFeedback:supernovae_efficiency");

  if (e_efficiency < 0.0)
    error("GEARFeedback:supernovae_efficiency must be >= 0 (got %g).",
          e_efficiency);

  fp->supernovae_efficiency = e_efficiency;

  /* Activate the stellar wind feedback */
  char with_stellar_wind_feedback = (char)parser_get_param_int(
      params, "GEARFeedback:with_stellar_wind_feedback");
  fp->with_stellar_wind_feedback = with_stellar_wind_feedback;

  /* The keys of a part this build lacks are ignored, with one warning. */
  radiation_selection_warn_absent_parts(params);
  fp->radiation_absent_parts = radiation_selection_absent_mask();

  /* Are we running with photoionization? */
  const char with_photoionization = (char)radiation_selection_get_switch(
      params, "GEARFeedback:with_photoionization", RADIATION_COMPILED_HII);

  /* Radiation pressure. The efficiency is read only when this is on. */
  const char with_radiation_pressure = (char)radiation_selection_get_switch(
      params, "GEARFeedback:with_radiation_pressure",
      RADIATION_COMPILED_PRESSURE);

  /* Stays 0 when radiation pressure is off. */
  float radiation_pressure_efficiency = 0.f;
  if (with_radiation_pressure) {
    radiation_pressure_efficiency = parser_get_opt_param_float(
        params, "GEARFeedback:radiation_pressure_efficiency", 0.0);
    if (radiation_pressure_efficiency <= 0.0f)
      error(
          "GEARFeedback:with_radiation_pressure is on but "
          "GEARFeedback:radiation_pressure_efficiency is %g (<= 0): there is "
          "nothing to inject. Set radiation_pressure_efficiency to a "
          "positive value (1 reproduces the table's own unboosted L_bol).",
          radiation_pressure_efficiency);
  }

  /* Are we running with the local Lyman-Werner/PE feedback (photoelectric
   * heating + H2 photodissociation)? */
  const char with_interstellar_radiation_field =
      (char)radiation_selection_get_switch(
          params, "GEARFeedback:with_interstellar_radiation_field",
          RADIATION_COMPILED_ISRF);

  /* Every channel switch must appear here. Keep in sync with
   * feedback_struct_restore(). */
  const char with_radiation = with_photoionization || with_radiation_pressure ||
                              with_interstellar_radiation_field;

  /* Pre-Supernovae energy efficiency */
  double w_efficiency = 0.0;
  if (with_stellar_wind_feedback) {
    w_efficiency = parser_get_param_double(
        params, "GEARFeedback:stellar_winds_efficiency");
  }

  if (w_efficiency < 0.0)
    error("GEARFeedback:stellar_winds_efficiency must be >= 0 (got %g).",
          w_efficiency);

  fp->winds_efficiency = w_efficiency;

  /* Correct the gas particles that several events reach in one timestep? */
  fp->enable_multiple_SN_momentum_correction_factor = parser_get_opt_param_int(
      params, "GEARFeedback:enable_multiple_SN_momentum_correction_factor", 0);

  /* filename of the chemistry tables. */
  parser_get_param_string(params, "GEARFeedback:yields_table",
                          fp->stellar_model.yields_table);

  /* Initialize the stellar models. */
  stellar_evolution_props_init(&fp->stellar_model, phys_const, us, params,
                               cosmo, fp->with_stellar_wind_feedback,
                               with_radiation);

  /* Announce the H2 photodissociation coefficient, once per run (not for the
     first-stars model). */
  radiation_set_LW_photon_energy_cgs(&fp->stellar_model.rad,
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
        exp10(fp->imf_transition_metallicity) * XFe;

  /* Now initialize the first stars. */
  if (fp->metallicity_max_first_stars == -1) {
    message("First stars are disabled.");
  } else {
    if (fp->metallicity_max_first_stars < 0) {
      error(
          "The metallicity threshold for the first stars is in mass fraction. "
          "It cannot be lower than 0.");
    }
    if (engine_rank == 0) {
      message("Reading the stellar model for the first stars");
    }
    parser_get_param_string(params, "GEARFeedback:yields_table_first_stars",
                            fp->stellar_model_first_stars.yields_table);
    stellar_evolution_props_init(&fp->stellar_model_first_stars, phys_const, us,
                                 params, cosmo, fp->with_stellar_wind_feedback,
                                 with_radiation);
  }

  /* ------------- Star evolution timestep properties ------------- */
  /* Parsed unconditionally: applies to every star. */
  const double Myr_internal_units = 1e6 * phys_const->const_year;

  fp->event_dt_floor_Myr = parser_get_opt_param_float(
      params, "GEARFeedback:event_dt_floor_Myr", default_event_dt_floor_Myr);

  if (fp->event_dt_floor_Myr <= 0.f)
    error(
        "GEARFeedback:event_dt_floor_Myr must be > 0 (got %g): it floors the "
        "time of a star to its first SNII or its death.",
        fp->event_dt_floor_Myr);

  fp->event_dt_floor_Myr *= Myr_internal_units;

  const double dt_min =
      parser_get_param_double(params, "TimeIntegration:dt_min");
  const double dt_limit_factor =
      stars_timestep_limit_factor(cosmo->H0, cosmo->time_step_factor);
  stars_check_timestep_limit("GEARFeedback:event_dt_floor_Myr",
                             fp->event_dt_floor_Myr, dt_limit_factor, dt_min);

  /* ------------- Subgrid Radiation properties ------------- */
  fp->radiation_policy = 0;

  /* TODO: For the future, enforce these to have a non-zero value */

  /* Radiation pressure. The policy bit gates the injection. */
  fp->radiation_pressure_efficiency = radiation_pressure_efficiency;

  if (with_radiation_pressure) {
    fp->radiation_policy |= radiation_policy_radiation_pressure;
  }

  feedback_props_init_isrf(fp, us, params, hydro_props,
                           with_interstellar_radiation_field,
                           Myr_internal_units);
  feedback_props_init_hii(fp, phys_const, us, params, with_photoionization,
                          dt_limit_factor, dt_min, Myr_internal_units);

  /* -------------------------------------------- */
  /* Print the stellar properties */
  feedback_props_print(fp);

  /* Print a final message. */
  if (engine_rank == 0) {
    message("Stellar feedback initialized");
  }
}

/**
 * @brief Read the path over which the dust absorbs, and its magnitude key.
 *
 * @param fp The #feedback_props.
 * @param params The parsed parameters.
 */
INLINE static void feedback_props_read_dust_extinction_path(
    struct feedback_props *fp, struct swift_params *params) {

  /* The magnitude keys are parsed only by the mechanism that reads them. */
  fp->ISRF_dust_extinction_path_in_kernel_radii = 0.f;
  fp->ISRF_dust_extinction_jeans_temperature_cap_K = 0.f;

  /* A build without the ISRF keeps the default and reads no ISRF key. */
  char extinction_path[PARSER_MAX_LINE_SIZE] = "pair_separation";
  if (RADIATION_COMPILED_ISRF)
    parser_get_opt_param_string(params,
                                "GEARFeedback:ISRF_dust_extinction_path",
                                extinction_path, "pair_separation");

  if (strcmp(extinction_path, "constant_kernel_path") == 0) {
    fp->ISRF_dust_extinction_path_mechanism =
        (char)isrf_dust_extinction_path_constant_kernel_path;
    fp->ISRF_dust_extinction_path_in_kernel_radii = parser_get_opt_param_float(
        params, "GEARFeedback:ISRF_dust_extinction_path_in_kernel_radii",
        default_ISRF_dust_extinction_path_in_kernel_radii);
    if (fp->ISRF_dust_extinction_path_in_kernel_radii <= 0.f)
      error(
          "GEARFeedback:ISRF_dust_extinction_path_in_kernel_radii must be "
          "positive, got %g.",
          fp->ISRF_dust_extinction_path_in_kernel_radii);
  } else if (strcmp(extinction_path, "pair_separation") == 0) {
    fp->ISRF_dust_extinction_path_mechanism =
        (char)isrf_dust_extinction_path_pair_separation;
  } else if (strcmp(extinction_path, "temperature_capped_jeans") == 0) {
    fp->ISRF_dust_extinction_path_mechanism =
        (char)isrf_dust_extinction_path_temperature_capped_jeans;
    fp->ISRF_dust_extinction_jeans_temperature_cap_K =
        parser_get_opt_param_float(
            params, "GEARFeedback:ISRF_dust_extinction_jeans_temperature_cap_K",
            default_ISRF_dust_extinction_jeans_temperature_cap_K);
    if (fp->ISRF_dust_extinction_jeans_temperature_cap_K <= 0.f)
      error(
          "GEARFeedback:ISRF_dust_extinction_jeans_temperature_cap_K must be "
          "positive, got %g.",
          fp->ISRF_dust_extinction_jeans_temperature_cap_K);
  } else {
    /* Stop the run on an unknown value rather than fall back to a default. */
    error(
        "GEARFeedback:ISRF_dust_extinction_path must be one of "
        "constant_kernel_path, pair_separation or temperature_capped_jeans, "
        "got '%s'.",
        extinction_path);
  }
}

/**
 * @brief Set the packet constants that hold with or without the field.
 *
 * @param packet_constants The constants to set.
 * @param params The parsed parameters.
 * @param hydro_props The already read-in properties of the hydro scheme.
 */
INLINE static void feedback_props_init_packet_constants(
    struct radiation_packet_constants *packet_constants,
    struct swift_params *params, const struct hydro_props *hydro_props) {

  packet_constants->LW_population_track = 0;
  packet_constants->LW_dissociating_factor_max = 1.f;
  packet_constants->cooling_reads_own_field = 0;
  packet_constants->cooling_dissociating_input =
      radiation_dissociating_input_kernel_mean;
  packet_constants->density_gradient =
      radiation_selection_wants_density_gradient(params);
  packet_constants->sobolev_floor_over_h = 1.f / hydro_props->eta_neighbours;
  if (packet_constants->density_gradient &&
      packet_constants->sobolev_floor_over_h > kernel_gamma)
    error(
        "SPH:resolution_eta = %g is below 1 / kernel_gamma: the floor h / eta "
        "of the Sobolev length would exceed its cap kernel_gamma h.",
        hydro_props->eta_neighbours);
}

/**
 * @brief Set the bound of the LW dissociation factor of the stellar models.
 *
 * @param fp The #feedback_props, with the stellar models already read.
 */
INLINE static void feedback_props_set_LW_dissociating_factor(
    struct feedback_props *fp) {

  struct radiation_packet_constants *packet_constants =
      &fp->ISRF_packet_constants;

  /* The tables are already read. A model without the datasets keeps the
       factor 1 for its stars. */
  const struct radiation *rad_main = &fp->stellar_model.rad;
  if (rad_main->has_luminosity_LW_dissociating) {
    packet_constants->LW_population_track = 1;
    packet_constants->LW_dissociating_factor_max =
        rad_main->LW_dissociating_factor_max;
  }
  if (fp->metallicity_max_first_stars != -1) {
    const struct radiation *rad_first = &fp->stellar_model_first_stars.rad;
    if (rad_first->has_luminosity_LW_dissociating) {
      packet_constants->LW_population_track = 1;
      packet_constants->LW_dissociating_factor_max =
          max(packet_constants->LW_dissociating_factor_max,
              rad_first->LW_dissociating_factor_max);
    }
  }
  if (!(packet_constants->LW_dissociating_factor_max >= 1.f))
    error("The LW dissociation factor bound is %g, below 1.",
          packet_constants->LW_dissociating_factor_max);
  if (!packet_constants->LW_population_track &&
      packet_constants->LW_dissociating_factor_max != 1.f)
    error("The LW dissociation factor bound is %g without the factor.",
          packet_constants->LW_dissociating_factor_max);
}

/**
 * @brief Read the H2 self-shielding choice and the field the cooling reads.
 *
 * @param fp The #feedback_props, with ISRF_propagation set.
 * @param params The parsed parameters.
 */
INLINE static void feedback_props_read_cooling_field(
    struct feedback_props *fp, struct swift_params *params) {

  struct radiation_packet_constants *packet_constants =
      &fp->ISRF_packet_constants;

  char H2_length[PARSER_MAX_LINE_SIZE];
  const int H2_transported_column =
      radiation_selection_read_H2_shielding(params, H2_length);
  fp->ISRF_H2_transported_column = (char)H2_transported_column;

  char cooling_field[PARSER_MAX_LINE_SIZE];
  parser_get_opt_param_string(
      params, "GEARFeedback:ISRF_cooling_field", cooling_field,
      H2_transported_column ? radiation_dissociating_input_name_own_transmission
                            : radiation_dissociating_input_name_kernel_mean);
  if (strcmp(cooling_field, radiation_cooling_field_name_own_field) == 0)
    packet_constants->cooling_reads_own_field = 1;
  else if (strcmp(cooling_field,
                  radiation_dissociating_input_name_kernel_mean) == 0)
    packet_constants->cooling_dissociating_input =
        radiation_dissociating_input_kernel_mean;
  else if (strcmp(cooling_field,
                  radiation_dissociating_input_name_own_transmission) == 0)
    packet_constants->cooling_dissociating_input =
        radiation_dissociating_input_own_transmission;
  else if (strcmp(cooling_field,
                  radiation_dissociating_input_name_log_mean_transmission) == 0)
    packet_constants->cooling_dissociating_input =
        radiation_dissociating_input_log_mean_transmission;
  else
    error(
        "GEARFeedback:ISRF_cooling_field must be %s, %s, %s or %s, got "
        "'%s'.",
        radiation_dissociating_input_name_kernel_mean,
        radiation_cooling_field_name_own_field,
        radiation_dissociating_input_name_own_transmission,
        radiation_dissociating_input_name_log_mean_transmission, cooling_field);
  if (packet_constants->cooling_reads_own_field && !fp->ISRF_propagation)
    error(
        "GEARFeedback:ISRF_cooling_field: %s acts on the transported "
        "light, which needs GEARFeedback:ISRF_propagation: 1.",
        cooling_field);
  if (packet_constants->cooling_dissociating_input !=
          radiation_dissociating_input_kernel_mean &&
      !H2_transported_column)
    error(
        "GEARFeedback:ISRF_cooling_field: %s needs the transported H2 column "
        "(" RADIATION_SELECTION_H2_SHIELDING_KEY
        ": " RADIATION_SELECTION_TRANSPORTED_COLUMN_PREFIX "<length>).",
        cooling_field);

  if (fp->ISRF_H2_transported_column && !fp->ISRF_propagation)
    error(RADIATION_SELECTION_H2_SHIELDING_KEY
          ": the transported column acts on the transported light, which needs "
          "GEARFeedback:ISRF_propagation: 1.");
#ifdef GEAR_CHEMISTRY_ELEMENT_COUNT
  const int n_elements = GEAR_CHEMISTRY_ELEMENT_COUNT;
#else
  const int n_elements = 0;
#endif
  if (fp->ISRF_H2_transported_column && sizeof(struct part) == 4096)
    error(
        "sizeof(struct part) is 4096 B in this build (%d chemistry "
        "elements). A particle of exactly 4096 bytes costs about 7 per cent "
        "more CPU time in a test without the transported H2 column; the cost "
        "with it on was not measured. Pad feedback_part_data or change the "
        "number of chemistry elements.",
        n_elements);
}

/**
 * @brief Read the parameters of the speed, the cone and the time average of the
 * packets of light.
 *
 * @param fp The #feedback_props, with the cooling field already read.
 * @param us The internal unit system.
 * @param params The parsed parameters.
 * @param Myr_internal_units One Myr in internal time units.
 */
INLINE static void feedback_props_read_packet_motion(
    struct feedback_props *fp, const struct unit_system *us,
    struct swift_params *params, const double Myr_internal_units) {

  const struct radiation_packet_constants *packet_constants =
      &fp->ISRF_packet_constants;

  /* Parsed even with ISRF_propagation off. */
  fp->ISRF_packet_light_speed_time_step_margin = parser_get_opt_param_float(
      params, "GEARFeedback:ISRF_packet_light_speed_time_step_margin", 0.5f);

  /* Largest accepted margin. */
  const float ISRF_time_step_margin_bound = sqrtf(2.f / 0.70f);

  if (fp->ISRF_packet_light_speed_time_step_margin <= 0.f ||
      fp->ISRF_packet_light_speed_time_step_margin >
          ISRF_time_step_margin_bound)
    error(
        "GEARFeedback:ISRF_packet_light_speed_time_step_margin must lie in "
        "(0, %g] (got %g).",
        ISRF_time_step_margin_bound,
        fp->ISRF_packet_light_speed_time_step_margin);

  feedback_props_read_packet_light_speed(params, fp);

  const float minimum_hop_speed_km_s = parser_get_opt_param_float(
      params, "GEARFeedback:ISRF_packet_minimum_hop_speed_km_s", 0.f);
  if (!(minimum_hop_speed_km_s >= 0.f))
    error(
        "GEARFeedback:ISRF_packet_minimum_hop_speed_km_s must be >= 0 (got "
        "%g).",
        minimum_hop_speed_km_s);
  if (minimum_hop_speed_km_s > 0.f &&
      fp->ISRF_packet_light_speed != isrf_packet_light_speed_cap)
    error(
        "GEARFeedback:ISRF_packet_minimum_hop_speed_km_s acts only with "
        "GEARFeedback:ISRF_packet_light_speed: cap.");
  fp->ISRF_packet_minimum_hop_speed =
      1e5 * minimum_hop_speed_km_s /
      units_cgs_conversion_factor(us, UNIT_CONV_SPEED);

  fp->ISRF_packet_constants.cone_power =
      parser_get_opt_param_float(params, "GEARFeedback:ISRF_packet_cone_power",
                                 default_ISRF_packet_cone_power);
  fp->ISRF_packet_read_mean_time = parser_get_opt_param_float(
      params, "GEARFeedback:ISRF_packet_read_mean_time_Myr",
      default_ISRF_packet_read_mean_time_Myr);
  if (!(fp->ISRF_packet_read_mean_time >= 0.f))
    error("GEARFeedback:ISRF_packet_read_mean_time_Myr must be >= 0 (got %g).",
          fp->ISRF_packet_read_mean_time);
  /* A running mean can keep the LW energy above 0 in a step with no light,
     where the log of the transmission comes from sums of 0. */
  if (packet_constants->cooling_dissociating_input ==
          radiation_dissociating_input_log_mean_transmission &&
      fp->ISRF_packet_read_mean_time > 0.f)
    error(
        "GEARFeedback:ISRF_cooling_field: %s needs "
        "GEARFeedback:ISRF_packet_read_mean_time_Myr 0.",
        radiation_dissociating_input_name_log_mean_transmission);
  fp->ISRF_packet_read_mean_time *= Myr_internal_units;
}

/**
 * @brief Read the orientation of the direction slots and build their frame.
 *
 * @param fp The #feedback_props.
 * @param params The parsed parameters.
 */
INLINE static void feedback_props_read_octant_frame(
    struct feedback_props *fp, struct swift_params *params) {

  float frame_angles_deg[3] = {default_ISRF_packet_octant_frame_angle_x_deg,
                               default_ISRF_packet_octant_frame_angle_y_deg,
                               default_ISRF_packet_octant_frame_angle_z_deg};
  parser_get_opt_param_float_array(
      params, "GEARFeedback:ISRF_packet_octant_frame_angles_deg", 3,
      frame_angles_deg);
  const int frame_seed_offset = parser_get_opt_param_int(
      params, "GEARFeedback:ISRF_packet_octant_frame_seed_offset",
      default_ISRF_packet_octant_frame_seed_offset);
  if (frame_seed_offset < 0)
    error(
        "GEARFeedback:ISRF_packet_octant_frame_seed_offset must be >= 0 "
        "(got %d).",
        frame_seed_offset);
  for (int k = 0; k < 3; k++)
    if (!(fabsf(frame_angles_deg[k]) < 1e4f))
      error(
          "GEARFeedback:ISRF_packet_octant_frame_angles_deg must be finite "
          "angles in degrees (got %g).",
          frame_angles_deg[k]);
  radiation_packet_build_octant_frame(frame_angles_deg, frame_seed_offset,
                                      fp->ISRF_packet_constants.octant_frame);
}

/**
 * @brief Read the test beams of light.
 *
 * @param fp The #feedback_props, with ISRF_propagation set.
 * @param params The parsed parameters.
 */
INLINE static void feedback_props_read_packet_test_beams(
    struct feedback_props *fp, struct swift_params *params) {

  const int n_test_beams =
      radiation_packet_read_test_beams(params, fp->ISRF_packet_test_beam);
  fp->ISRF_packet_test_beam_origin_distance_h = parser_get_opt_param_float(
      params, "GEARFeedback:ISRF_packet_test_beam_origin_distance_h",
      default_ISRF_packet_test_beam_origin_distance_h);
  if (!float_is_finite(&fp->ISRF_packet_test_beam_origin_distance_h) ||
      !(fp->ISRF_packet_test_beam_origin_distance_h > 0.f &&
        fp->ISRF_packet_test_beam_origin_distance_h <= 1e4f))
    error(
        "GEARFeedback:ISRF_packet_test_beam_origin_distance_h must be in "
        "(0, 1e4] (got %g).",
        fp->ISRF_packet_test_beam_origin_distance_h);
  if (n_test_beams > 0 && !fp->ISRF_propagation)
    error(
        "GEARFeedback:ISRF_packet_test_beam_* is set, but it acts only with "
        "GEARFeedback:ISRF_propagation: 1.");
}

/**
 * @brief Stop the run if the build or the tables cannot transport light, and
 * warn about gas without metals. Does nothing with ISRF_propagation off.
 *
 * @param fp The #feedback_props, with the packet constants already read.
 */
INLINE static void feedback_props_check_packet_transport(
    const struct feedback_props *fp) {

  if (!fp->ISRF_propagation) return;

#ifndef HAVE_CHEALPIX
  error(
      "GEARFeedback:ISRF_propagation: 1 needs the HEALPix C library for "
      "the emission cones of the stars. Configure with --with-chealpix.");
#endif
  if (!(fp->ISRF_packet_constants.cone_power >= 1.f))
    error("GEARFeedback:ISRF_packet_cone_power must be >= 1 (got %g).",
          fp->ISRF_packet_constants.cone_power);
  /* Stars emit energy and photon number from one spectrum per band. */
  if (!fp->stellar_model.rad.has_mean_photon_energy_PE ||
      (fp->metallicity_max_first_stars != -1 &&
       !fp->stellar_model_first_stars.rad.has_mean_photon_energy_PE))
    error(
        "GEARFeedback:ISRF_propagation: 1 needs the datasets "
        "MeanPhotonEnergyPE and Integrated_MeanPhotonEnergyPE in the "
        "Data/Radiation group of every yields table.");

  /* The IC metallicity is not visible here, so warn unconditionally. */
  warning(
      "GEARFeedback:ISRF_propagation is on together with "
      "GEARFeedback:with_interstellar_radiation_field. The propagation's "
      "only loss channel is dust absorption, whose rate is proportional "
      "to the gas metallicity. Gas at or near zero metallicity has no "
      "loss channel. Check GEARChemistry:initial_metallicity and any "
      "MetalMassFraction field in the initial conditions before a long "
      "run.");
}

/**
 * @brief Read the parameters of the interstellar radiation field and set up its
 * packet constants. The constants are set with or without the field.
 *
 * @param fp The #feedback_props, with the stellar models already read.
 * @param us The internal unit system.
 * @param params The parsed parameters.
 * @param hydro_props The already read-in properties of the hydro scheme.
 * @param with_interstellar_radiation_field Is the field switched on?
 * @param Myr_internal_units One Myr in internal time units.
 */
__attribute__((always_inline)) INLINE static void feedback_props_init_isrf(
    struct feedback_props *fp, const struct unit_system *us,
    struct swift_params *params, const struct hydro_props *hydro_props,
    const char with_interstellar_radiation_field,
    const double Myr_internal_units) {

  feedback_props_read_dust_extinction_path(fp, params);
  feedback_props_init_packet_constants(&fp->ISRF_packet_constants, params,
                                       hydro_props);

  if (!with_interstellar_radiation_field) return;
  fp->radiation_policy |= radiation_policy_isrf;

  const int propagation =
      parser_get_opt_param_int(params, "GEARFeedback:ISRF_propagation", 0);
  if (propagation != 0 && propagation != 1)
    error("GEARFeedback:ISRF_propagation must be 0 or 1, got %d.", propagation);
  fp->ISRF_propagation = (char)propagation;

  feedback_props_set_LW_dissociating_factor(fp);
  feedback_props_read_cooling_field(fp, params);
  feedback_props_read_packet_motion(fp, us, params, Myr_internal_units);
  feedback_props_read_octant_frame(fp, params);
  feedback_props_read_packet_test_beams(fp, params);
  feedback_props_check_packet_transport(fp);
}

/**
 * @brief Read the parameters of the HII regions.
 *
 * @param fp The #feedback_props.
 * @param phys_const The physical constants in the internal unit system.
 * @param us The internal unit system.
 * @param params The parsed parameters.
 * @param with_photoionization Is photoionization switched on?
 * @param dt_limit_factor Cosmology factor of the time-step limits.
 * @param dt_min TimeIntegration:dt_min.
 * @param Myr_internal_units One Myr in internal time units.
 */
__attribute__((always_inline)) INLINE static void feedback_props_init_hii(
    struct feedback_props *fp, const struct phys_const *phys_const,
    const struct unit_system *us, struct swift_params *params,
    const char with_photoionization, const double dt_limit_factor,
    const double dt_min, const double Myr_internal_units) {

  if (with_photoionization) {
    fp->radiation_policy |= radiation_policy_photoionization;

    /* Read the minimal density */
    fp->HII_min_density =
        parser_get_opt_param_float(params, "GEARFeedback:HII_min_density_Hpcm3",
                                   default_HII_min_density_Hpcm3);

    /* Read the HII region maximal age */
    fp->HII_max_age = parser_get_opt_param_float(
        params, "GEARFeedback:HII_max_age_Myr", default_HII_max_age_Myr);

    /* Read the HII region rebuild frequency */
    fp->HII_rebuild_time =
        parser_get_opt_param_float(params, "GEARFeedback:HII_rebuild_time_Myr",
                                   default_HII_rebuild_time_Myr);

    /* Read the boundary-particle ionization mode */
    fp->HII_deterministic_boundary_ionization = parser_get_opt_param_int(
        params, "GEARFeedback:HII_deterministic_boundary_ionization",
        default_HII_deterministic_boundary_ionization);

    const int random_cone_frame = parser_get_opt_param_int(
        params, "GEARFeedback:HII_random_cone_frame_per_star",
        default_HII_random_cone_frame_per_star);
    if (random_cone_frame != 0 && random_cone_frame != 1)
      error(
          "GEARFeedback:HII_random_cone_frame_per_star must be 0 or 1, got %d.",
          random_cone_frame);
    fp->HII_random_cone_frame_per_star = (char)random_cone_frame;

    fp->HII_cone_frame_redraw_period = parser_get_opt_param_int(
        params, "GEARFeedback:HII_cone_frame_redraw_period",
        default_HII_cone_frame_redraw_period);
    if (fp->HII_cone_frame_redraw_period < 0)
      error("GEARFeedback:HII_cone_frame_redraw_period must be >= 0, got %d.",
            fp->HII_cone_frame_redraw_period);

    const float rebuild_floor_Myr =
        parser_get_opt_param_float(params, "GEARFeedback:HII_rebuild_floor_Myr",
                                   default_HII_rebuild_floor_Myr);
    if (rebuild_floor_Myr <= 0.f)
      error(
          "GEARFeedback:HII_rebuild_floor_Myr must be > 0 (got %g): it "
          "sets the interval a star's first HII pass issues ahead: <= 0 "
          "silently zeroes every star's first-pass budget.",
          rebuild_floor_Myr);
    if (!radiation_hii_rebuilds_every_step(fp->HII_rebuild_time) &&
        rebuild_floor_Myr > fp->HII_rebuild_time)
      error(
          "GEARFeedback:HII_rebuild_floor_Myr (%g) must not exceed "
          "GEARFeedback:HII_rebuild_time_Myr (%g): the first pass issues the "
          "floor interval ahead, so it must fit inside one rebuild interval "
          "(above twice the rebuild time, photons are lost).",
          rebuild_floor_Myr, fp->HII_rebuild_time);

    const int carry_photons = parser_get_opt_param_int(
        params, "GEARFeedback:HII_carry_photons_at_coverage_stop",
        default_HII_carry_photons_at_coverage_stop);
    if (carry_photons != 0 && carry_photons != 1)
      error(
          "GEARFeedback:HII_carry_photons_at_coverage_stop must be 0 or 1, "
          "got %d.",
          carry_photons);
    fp->HII_carry_photons_at_coverage_stop = (char)carry_photons;

    /* Convert to internal units */
    const double m_p_cgs = phys_const->const_proton_mass *
                           units_cgs_conversion_factor(us, UNIT_CONV_MASS);
    fp->HII_min_density *=
        m_p_cgs / units_cgs_conversion_factor(us, UNIT_CONV_DENSITY);

    fp->HII_max_age *= Myr_internal_units;
    fp->HII_rebuild_time *= Myr_internal_units;
    fp->HII_rebuild_floor_time = rebuild_floor_Myr * Myr_internal_units;

    /* The floor is the time-step of a star with an HII region in this mode,
       otherwise the cap is at least 0.75 x the rebuild time. */
    if (radiation_hii_rebuilds_every_step(fp->HII_rebuild_time))
      stars_check_timestep_limit("GEARFeedback:HII_rebuild_floor_Myr",
                                 fp->HII_rebuild_floor_time, dt_limit_factor,
                                 dt_min);
    else if (stars_timestep_limit_below_dt_min(0.75 * fp->HII_rebuild_time,
                                               dt_limit_factor, dt_min))
      error(
          "GEARFeedback:HII_rebuild_time_Myr (%e internal units) caps the "
          "time-step of a star with an HII region down to 0.75 times this "
          "value (%e after the cosmology factor), below TimeIntegration:dt_min "
          "(%e): such a star would stop the run.",
          fp->HII_rebuild_time, 0.75 * fp->HII_rebuild_time * dt_limit_factor,
          dt_min);
  }
}

/**
 * @brief Shortest interval between two HII passes of a star
 * (GEARFeedback:HII_rebuild_floor_Myr), in internal units.
 *
 * @param feedback_props The #feedback_props.
 * @return The floor of the HII rebuild interval.
 */
__attribute__((always_inline)) INLINE static float
feedback_get_HII_rebuild_floor(const struct feedback_props *feedback_props) {
  return feedback_props->HII_rebuild_floor_time;
}

#endif /* SWIFT_GEAR_FEEDBACK_PROPERTIES_H */
