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

/* The thin feedback_get_*() and feedback_*_star_*() wrappers forward to the
   radiation code so that callers compiled with any feedback model (stars
   I/O, star formation, sink) can use them, and every model provides them. */

/* Include header */
#include "feedback_common.h"

#include "cosmology.h"
#include "engine.h"
#include "minmax.h"
#include "part.h"
#include "radiation.h"
#include "radiation_packet.h"
#include "stellar_evolution.h"
#include "timeline.h"
#include "tracers.h"
#include "units.h"

#ifdef GEAR_SUBGRID_RADIATION_HII
/**
 * @brief Does a star emit ionizing photons for its HII region?
 *
 * A newborn star has one, as in feedback_will_do_feedback(): its rate is set
 * only after its first time-step.
 *
 * @param sp The #spart.
 * @param feedback_props The #feedback_props.
 * @param star_age The age of the star.
 */
static int feedback_star_has_HII_region(
    const struct spart *sp, const struct feedback_props *feedback_props,
    const double star_age) {
  return feedback_props_do_photoionization(feedback_props) &&
         !sp->feedback_data.is_dead &&
         (star_age == 0. || feedback_get_star_ionization_rate(sp, 0) > 0.0) &&
         star_age <= feedback_props->HII_max_age;
}
#endif

/**
 * @brief Maximal time-step of a star from its HII region: one step of the
 * rebuild bin, so that the star is active at every rebuild time, or
 * the HII rebuild floor for a rebuild at every step.
 *
 * @param sp The #spart.
 * @param feedback_props The #feedback_props.
 * @param cosmo The current cosmological model.
 * @param time_base The time base.
 * @param star_age The age of the star.
 * @return The cap, FLT_MAX without HII region.
 */
static float feedback_compute_spart_HII_timestep(
    const struct spart *sp, const struct feedback_props *feedback_props,
    const struct cosmology *cosmo, const double time_base,
    const double star_age) {
#ifdef GEAR_SUBGRID_RADIATION_HII
  if (!feedback_star_has_HII_region(sp, feedback_props, star_age))
    return FLT_MAX;

  return radiation_hii_rebuild_dt_max(feedback_props->HII_rebuild_time,
                                      feedback_props->HII_rebuild_floor_time,
                                      cosmo->time_step_factor, time_base);
#else
  return FLT_MAX;
#endif
}

/**
 * @brief The stellar model of a star: the first-stars tables when its iron
 * mass fraction is below the first-stars threshold, the regular tables
 * otherwise. With a single set of tables the threshold is negative.
 *
 * @param sp The #spart.
 * @param feedback_props The #feedback_props.
 * @return The #stellar_model of the star.
 */
static const struct stellar_model *feedback_get_stellar_model(
    const struct spart *sp, const struct feedback_props *feedback_props) {
  const float iron_fraction =
      chemistry_get_star_total_iron_mass_fraction_for_feedback(sp);

  return iron_fraction < feedback_props->metallicity_max_first_stars
             ? &feedback_props->stellar_model_first_stars
             : &feedback_props->stellar_model;
}

/**
 * @brief Physics limits of the time-step of a star: its SNII window, its
 * winds, its time to the first SNII and its HII rebuild cap.
 *
 * The first SNII comes from the most massive star of the particle: the top of
 * the IMF, the lightest discrete star for a continuous IMF population, or the
 * star itself. The last SNII comes from the lightest SNII progenitor, or the
 * star itself.
 *
 * @param sp The #spart.
 * @param feedback_props The #feedback_props.
 * @param phys_const The #phys_const.
 * @param cosmo The current cosmological model.
 * @param time_base The time base.
 * @param star_age Age of the star at the start of its next step.
 * @param age_first_SN (return) Age of the first SNII.
 * @param age_last_SN (return) Age of the last SNII.
 * @param with_winds (return) Does the star have stellar winds?
 * @param dt_event (return) Time to the first SNII, floored at
 * event_dt_floor_Myr; FLT_MAX once reached.
 * @param dt_HII (return) HII rebuild cap, FLT_MAX without HII region.
 */
void feedback_get_spart_timestep_limits(
    const struct spart *sp, const struct feedback_props *feedback_props,
    const struct phys_const *phys_const, const struct cosmology *cosmo,
    const double time_base, const double star_age, double *age_first_SN,
    double *age_last_SN, int *with_winds, float *dt_event, float *dt_HII) {

  if (sp->feedback_data.is_dead) {
    *age_first_SN = 0.;
    *age_last_SN = 0.;
    *with_winds = 0;
    *dt_event = FLT_MAX;
    *dt_HII = FLT_MAX;
    return;
  }

  /* The lifetime metallicity follows the SN trigger of the stellar
     evolution. */
  const struct stellar_model *sm =
      feedback_get_stellar_model(sp, feedback_props);
  const float metallicity =
      chemistry_get_star_total_metal_mass_fraction_for_feedback(sp);

  float mass_first_SN_Msun, mass_last_SN_Msun;
  if (sp->star_type == single_star) {
    mass_first_SN_Msun = sp->sf_data.birth_mass / phys_const->const_solar_mass;
    mass_last_SN_Msun = mass_first_SN_Msun;
  } else if (sp->star_type == star_population_continuous_IMF &&
             feedback_props->with_sinks) {
    mass_first_SN_Msun = sm->imf.minimal_discrete_mass_Msun;
    mass_last_SN_Msun = sm->snii.mass_min;
  } else {
    mass_first_SN_Msun = sm->imf.mass_max;
    mass_last_SN_Msun = sm->snii.mass_min;
  }

  const double Myr = 1e6 * phys_const->const_year;
  *age_first_SN =
      Myr * exp10(lifetime_get_log_lifetime_from_mass(
                &sm->lifetime, log10f(mass_first_SN_Msun), metallicity));
  *age_last_SN =
      Myr * exp10(lifetime_get_log_lifetime_from_mass(
                &sm->lifetime, log10f(mass_last_SN_Msun), metallicity));

  *with_winds = feedback_props->with_stellar_wind_feedback;

  *dt_event = star_age < *age_first_SN
                  ? max(*age_first_SN - star_age,
                        (double)feedback_props->event_dt_floor_Myr)
                  : FLT_MAX;

  *dt_HII = feedback_compute_spart_HII_timestep(sp, feedback_props, cosmo,
                                                time_base, star_age);
}

/**
 * @brief Scale the bolometric luminosity of a star by the radiation pressure
 * efficiency.
 *
 * @param sp The particle to act upon
 * @param feedback_props The #feedback_props structure.
 */
__attribute__((always_inline)) INLINE static void
feedback_apply_radiation_pressure_efficiency(
    struct spart *sp, const struct feedback_props *feedback_props) {
  radiation_set_star_bolometric_luminosity(
      sp, radiation_get_star_bolometric_luminosity(sp) *
              feedback_props->radiation_pressure_efficiency);
}

/**
 * @brief Will this star particle want to do feedback during the next time-step?
 *
 * This is called in the time step task.
 *
 * In GEAR, we compute the full stellar evolution here.
 *
 * @param sp The particle to act upon
 * @param feedback_props The #feedback_props structure.
 * @param with_cosmology Are we running with cosmology?
 * @param cosmo The current cosmological model.
 * @param us The unit system.
 * @param phys_const The #phys_const.
 * @param ti_current The current time (in integer)
 * @param time_base The time base.
 * @param time The physical time in internal units.
 * @param old_time_bin The star's time bin for the step that just finished,
 * captured by the caller before it overwrites sp->time_bin with the next
 * step's bin.
 */
void feedback_will_do_feedback(
    struct spart *sp, const struct feedback_props *feedback_props,
    const int with_cosmology, const struct cosmology *cosmo, const double time,
    const struct unit_system *us, const struct phys_const *phys_const,
    const integertime_t ti_current, const double time_base,
    const timebin_t old_time_bin) {

  radiation_packet_check_star_cones(sp, ti_current);

  /* Zero the energy of supernovae */
  sp->feedback_data.supernovae.energy_ejected = 0.f;
  sp->feedback_data.winds.energy_ejected = 0.f;

  /* A per-step budget like the energies above. The stellar evolution writes it
     only on a step that ejects, so a dead star would otherwise offer its last
     ejection to the gas on every later step. */
  sp->feedback_data.supernovae.mass_ejected = 0.f;
  sp->feedback_data.winds.mass_ejected = 0.f;

  sp->feedback_data.will_do_feedback = 0;
  radiation_set_star_will_do_HII_ionization(sp, 0);

  /* The early returns below skip
     stellar_evolution_compute_radiation_and_winds_*, so a dead star would
     keep kicking gas neighbours with its last L_bol (radiation pressure). */
  radiation_set_star_bolometric_luminosity(sp, 0.0);

  /* Quit if the birth_scale_factor or birth_time is negative.
     No Feedback event for the initial fake step. */
  if (sp->birth_scale_factor < 0.0 || sp->birth_time < 0.0 || sp->time_bin == 0)
    return;

  const struct stellar_model *model =
      feedback_get_stellar_model(sp, feedback_props);

  /* Compute the times */
  double star_age_beg_step = 0;
  double dt_enrichment = 0;
  integertime_t ti_begin = 0;
  compute_time(sp, with_cosmology, cosmo, &star_age_beg_step, &dt_enrichment,
               &ti_begin, ti_current, time_base, time, old_time_bin);

  /* A newborn star ejects nothing, but it shines during its first step */
  const double star_age_end_step = star_age_beg_step + dt_enrichment;
  if (star_age_end_step == 0.0) {
    stellar_evolution_compute_radiation_at_birth(sp, model, us, phys_const);
    feedback_apply_radiation_pressure_efficiency(sp, feedback_props);

    /* See the comment in feedback_init_after_star_formation(). But you will
       need to go through the feedback loops in the next timestep to compute
       all required quantities for the stellar evolution. */
    sp->feedback_data.will_do_feedback = 1;
    radiation_set_star_will_do_HII_ionization(
        sp, feedback_props_do_photoionization(feedback_props));
    return;
  }

#ifdef SWIFT_DEBUG_CHECKS
  if (sp->birth_time == -1.) error("Evolving a star particle that should not!");
  if (star_age_beg_step + dt_enrichment < 0) {
    error("Negative age for a star");
  }
#endif

  /* Ensure that the age is positive (rounding errors) */
  const double star_age_beg_step_safe =
      star_age_beg_step < 0 ? 0 : star_age_beg_step;

  /* A single star */
  if (sp->star_type == single_star) {
    /* A fully-exploded discrete star's mass floors at
       discrete_star_minimal_gravity_mass (not 0, see
       stellar_evolution_compute_discrete_feedback_properties), so compare
       against that floor rather than 0 to detect it and avoid NaNs in the
       lifetime calculation below. */
    if (sp->mass <= model->discrete_star_minimal_gravity_mass) {
      return;
    }

    /* Now, compute the stellar evolution state for individual star particles.
     */
    stellar_evolution_evolve_individual_star(
        sp, model, with_cosmology, cosmo, time, us, phys_const,
        feedback_props->with_stellar_wind_feedback, ti_begin,
        star_age_beg_step_safe, dt_enrichment);
  } else {
    /* Compute the stellar evolution including SNe energy. This function treats
       the case of particles representing the whole IMF (star_type =
       star_population) and the particles representing only the continuous part
       of the IMF (star_type = star_population_continuous_IMF) */
    stellar_evolution_evolve_spart(
        sp, model, with_cosmology, cosmo, time, us, phys_const,
        feedback_props->with_stellar_wind_feedback, ti_begin,
        star_age_beg_step_safe, dt_enrichment);
  }

  /* Apply the energy efficiency factor */
  sp->feedback_data.supernovae.energy_ejected *=
      feedback_props->supernovae_efficiency;

  /* Multiply pre-SN energy by the efficiency */
  sp->feedback_data.winds.energy_ejected *= feedback_props->winds_efficiency;

  /* Record the star's own wind budget, after the efficiency factor, so that
     it can be compared with what the gas-side tracers report as received. */
  tracers_after_winds_event_spart(sp, sp->feedback_data.winds.mass_ejected,
                                  sp->feedback_data.winds.energy_ejected,
                                  sp->feedback_data.enrichment_weight);

  feedback_apply_radiation_pressure_efficiency(sp, feedback_props);

  /* Set the particle as doing some feedback. The ejected mass is a gate in
     its own right and not implied by the energy: the efficiency factors
     applied just above can zero the energy of an ejection whose mass has
     already been subtracted from sp->mass by the stellar evolution, and that
     mass has to reach the gas or it is lost from the simulation. */
  sp->feedback_data.will_do_feedback =
      sp->feedback_data.supernovae.energy_ejected != 0. ||
      sp->feedback_data.winds.energy_ejected != 0. ||
      sp->feedback_data.supernovae.mass_ejected != 0. ||
      !sp->feedback_data.is_dead;

  feedback_will_do_HII_ionization(sp, feedback_props, cosmo, star_age_beg_step,
                                  star_age_end_step, ti_current, time_base);
}

#ifdef GEAR_SUBGRID_RADIATION_HII

/**
 * @brief Determines whether this star does HII ionization feedback during
 * the next time-step, and retires its HII region once it stops doing so.
 *
 * A newborn star rebuilds at its first step (see feedback_will_do_feedback()).
 * Later, all stars rebuild in the same steps: the ends of the steps of the
 * rebuild bin, unless radiation_hii_rebuilds_every_step().
 *
 * @param sp The particle to act upon.
 * @param feedback_props The #feedback_props structure.
 * @param cosmo The current cosmological model.
 * @param star_age_beg_step The star's age at the start of the step (internal
 * units).
 * @param star_age_end_step The star's age at the end of the step (internal
 * units).
 * @param ti_current The current integer time.
 * @param time_base The time base.
 */
void feedback_will_do_HII_ionization(
    struct spart *sp, const struct feedback_props *feedback_props,
    const struct cosmology *cosmo, const double star_age_beg_step,
    const double star_age_end_step, const integertime_t ti_current,
    const double time_base) {

  const char is_HII_eligible = star_age_end_step <= feedback_props->HII_max_age;

  /* Gated on HII_region_last_attempt, not HII_region_last_rebuild: only the
     attempt also advances on a gas-free pass (see
     runner_radiation_feedback.c). */
  const double HII_region_last_attempt = feedback_get_star_HII_last_attempt(sp);
  const float HII_rebuild_time = feedback_props->HII_rebuild_time;

  /* sp->time_bin already holds the next step, at whose end the pass runs. */
  const integertime_t ti_pass = ti_current + get_integer_timestep(sp->time_bin);
  const char need_HII_region_rebuild = radiation_hii_rebuild_is_due(
      ti_pass, star_age_end_step - HII_region_last_attempt, HII_rebuild_time,
      cosmo->time_step_factor, time_base);

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
  message(
      "HII_region_last_rebuild = %e, HII_region_last_attempt = %e, "
      "age_beg_step = %e, age_end_step = %e, next_rebuild_time = %e, "
      "need_HII_region_rebuild = %i, HII_photons_issued_age = %.17g",
      sp->feedback_data.radiation.HII_region_last_rebuild,
      HII_region_last_attempt, star_age_beg_step, star_age_end_step,
      HII_region_last_attempt + HII_rebuild_time, need_HII_region_rebuild,
      feedback_get_star_HII_photons_issued_age(sp));
#endif

  sp->feedback_data.will_do_HII_ionization =
      feedback_star_has_HII_region(sp, feedback_props, star_age_end_step) &&
      need_HII_region_rebuild;

  /* This star stopped doing HII for the rest of its life. Its region is no
     longer maintained and will lapse, so freeze both of its extent measures
     rather than leave snapshots reporting a region that no longer exists. */
  if ((sp->feedback_data.is_dead || !is_HII_eligible) && sp->h_hii != 0.0) {
    sp->feedback_data.radiation.final_HII_radius = sp->h_hii * kernel_gamma;
    sp->feedback_data.radiation.final_HII_mass =
        sp->feedback_data.radiation.mass_HII_region;

    /* Reset to 0. This prevents dead particles with large h_hii to force the
       tasks at higher levels than necessary. */
    sp->h_hii = 0.0;
    sp->feedback_data.radiation.mass_HII_region = 0.f;
  }

  /* A star with no region can still hold a search request and a carry. */
  if (sp->feedback_data.is_dead || !is_HII_eligible) {
    sp->h_hii_request = 0.f;
    sp->feedback_data.radiation.HII_coverage_stop_tree_reach = 0.f;
    sp->feedback_data.radiation.HII_photons_carried = 0;
  }
}

#endif /* GEAR_SUBGRID_RADIATION_HII */

/**
 * @brief Compute age of the star at the end of the current timestep.
 *
 * @param sp The #spart to act upon
 * @param with_cosmology Are we running with the cosmological expansion?
 * @param cosmo The current cosmological model.
 * @param time The current time (in double)
 * @return Age of the star at the end of the current timestep.
 */
double compute_star_age_end_of_step(const struct spart *sp,
                                    const int with_cosmology,
                                    const struct cosmology *cosmo,
                                    const double time) {
  double star_age_end_of_step;
  if (with_cosmology) {
    if (cosmo->a > sp->birth_scale_factor)
      star_age_end_of_step = cosmology_get_delta_time_from_scale_factors(
          cosmo, sp->birth_scale_factor, cosmo->a);
    else
      star_age_end_of_step = 0.;
  } else {
    star_age_end_of_step = max(time - sp->birth_time, 0.);
  }
  return star_age_end_of_step;
}

/**
 * @brief Compute the times for the stellar model.
 *
 * This function assumed to be called in the time step task.
 *
 * @param sp The #spart to act upon
 * @param with_cosmology Are we running with the cosmological expansion?
 * @param cosmo The current cosmological model.
 * @param star_age_beg_of_step (output) Age of the star at the beginning of the
 * step.
 * @param dt_enrichment (output) Time step for the stellar evolution.
 * @param ti_begin_star (output) Integer time at the beginning of the time step.
 * @param ti_current The current time (in integer)
 * @param time_base The time base.
 * @param time The current time (in double)
 * @param old_time_bin The star's time bin for the step that just finished
 * (not its possibly-already-overwritten current bin; see the caller's
 * comment at its own call site for which value that is).
 */
void compute_time(const struct spart *sp, const int with_cosmology,
                  const struct cosmology *cosmo, double *star_age_beg_of_step,
                  double *dt_enrichment, integertime_t *ti_begin_star,
                  const integertime_t ti_current, const double time_base,
                  const double time, const timebin_t old_time_bin) {
  const integertime_t ti_step = get_integer_timestep(old_time_bin);
  *ti_begin_star = get_integer_time_begin(ti_current, old_time_bin);

  /* Get particle time-step */
  double dt_star;
  if (with_cosmology) {
    dt_star = cosmology_get_delta_time(cosmo, *ti_begin_star,
                                       *ti_begin_star + ti_step);
  } else {
    dt_star = get_timestep(old_time_bin, time_base);
  }

  /* Calculate age of the star at current time */
  const double star_age_end_of_step =
      compute_star_age_end_of_step(sp, with_cosmology, cosmo, time);

  /* Get the length of the enrichment time-step */
  *dt_enrichment = feedback_get_enrichment_timestep(sp, with_cosmology, cosmo,
                                                    time, dt_star);

  *star_age_beg_of_step = star_age_end_of_step - *dt_enrichment;
}

/**
 * @brief Returns the length of time since the particle last did
 * enrichment/feedback.
 *
 * @param sp The #spart.
 * @param with_cosmology Are we running with cosmological time integration on?
 * @param cosmo The cosmological model.
 * @param time The current time (since the Big Bang / start of the run) in
 * internal units.
 * @param dt_star the length of this particle's time-step in internal units.
 * @return The length of the enrichment step in internal units.
 */
double feedback_get_enrichment_timestep(const struct spart *sp,
                                        const int with_cosmology,
                                        const struct cosmology *cosmo,
                                        const double time,
                                        const double dt_star) {
  return dt_star;
}

/**
 * @brief Is this gas particle currently tagged as HII-ionized?
 *
 * Returns false in every feedback model except GEAR.
 *
 * @param p The #part to query.
 * @param xp The #part's extended data.
 * @return 1 if the particle is tagged as HII-ionized, 0 otherwise.
 */
char feedback_is_part_tagged_as_ionized(const struct part *p,
                                        const struct xpart *xp) {
  return radiation_is_part_tagged_as_ionized(p, xp);
}

/**
 * @brief Id of the star that tagged this gas particle as HII-ionized.
 *
 * Only meaningful while #feedback_is_part_tagged_as_ionized returns true.
 *
 * @param p The #part to query.
 * @param xp The #part's extended data.
 * @return The id of the star that tagged this particle as HII-ionized.
 */
long long feedback_get_part_ionized_star_id(const struct part *p,
                                            const struct xpart *xp) {
  return radiation_get_part_ionized_star_id(p, xp);
}

#ifdef GEAR_SUBGRID_RADIATION_ISRF

/**
 * @brief Local specific PE-band radiation field, see
 * #feedback_part_data.isrf_moment[ISRF_MOMENT_PE].u. It is 0 in every
 * feedback model except GEAR.
 *
 * @param p The #part to query.
 * @return Local specific PE-band radiation field.
 */
double feedback_get_part_u_PE(const struct part *p) {
  return p->feedback_data.isrf_moment[ISRF_MOMENT_PE].u;
}

/**
 * @brief Local specific Lyman-Werner-band radiation field, see
 * #feedback_get_part_u_PE.
 *
 * @param p The #part to query.
 * @return Local specific Lyman-Werner-band radiation field.
 */
double feedback_get_part_u_LW(const struct part *p) {
  return p->feedback_data.isrf_moment[ISRF_MOMENT_LW].u;
}

/**
 * @brief Local Lyman-Werner-band photon-number moment, energy-equivalent
 * at a fixed reference photon energy, see #feedback_get_part_u_PE.
 *
 * @param p The #part to query.
 * @return Local Lyman-Werner-band photon-number moment.
 */
double feedback_get_part_u_LW_photon(const struct part *p) {
  return p->feedback_data.isrf_moment[ISRF_MOMENT_LW_PHOTON].u;
}

/**
 * @brief Local Lyman-Werner-band specific energy weighted by the H2 line
 * transmission, the fraction of the dissociation rate that the lines let
 * through, see #feedback_get_part_u_PE. It is the field that sets the
 * dissociation rate with the transported H2 column.
 *
 * @param p The #part to query.
 * @return The specific energy, 0 without the transported H2 column.
 */
double feedback_get_part_u_LW_dissociating(const struct part *p) {
  return p->feedback_data.LW_dissociating_u;
}

/**
 * @brief Local transmission of the H2 lines: the dissociating Lyman-Werner
 * specific energy over the Lyman-Werner specific energy.
 *
 * @param p The #part to query.
 * @return The ratio, 1 if the Lyman-Werner specific energy is not positive.
 */
double feedback_get_part_LW_line_transmission(const struct part *p) {
  const double u_LW = p->feedback_data.isrf_moment[ISRF_MOMENT_LW].u;
  if (!(u_LW > 0.)) return 1.;
  return p->feedback_data.LW_dissociating_u / u_LW;
}

#endif /* GEAR_SUBGRID_RADIATION_ISRF */

/**
 * @brief Current ionized mass of this star's HII region.
 *
 * @param sp The #spart to query.
 * @return Current ionized mass of this star's HII region.
 */
float feedback_get_star_HII_mass(const struct spart *sp) {
#ifdef GEAR_SUBGRID_RADIATION_HII
  return sp->feedback_data.radiation.mass_HII_region;
#else
  return 0.f;
#endif
}

/**
 * @brief Star's current non-ionizing PE-band luminosity.
 *
 * @param sp The #spart to query.
 * @return Star's current non-ionizing PE-band luminosity.
 */
double feedback_get_star_luminosity_PE(const struct spart *sp) {
  return radiation_get_star_band_luminosity(sp, ISRF_MOMENT_PE);
}

/**
 * @brief Star's current Lyman-Werner-band luminosity, see
 * #feedback_get_star_luminosity_PE.
 *
 * @param sp The #spart to query.
 * @return Star's current Lyman-Werner-band luminosity.
 */
double feedback_get_star_luminosity_LW(const struct spart *sp) {
  return radiation_get_star_band_luminosity(sp, ISRF_MOMENT_LW);
}

/**
 * @brief Star's photospheric effective temperature, see
 * #feedback_get_star_luminosity_PE.
 *
 * @param sp The #spart to query.
 * @return Star's photospheric effective temperature.
 */
float feedback_get_star_effective_temperature(const struct spart *sp) {
#ifdef GEAR_SUBGRID_RADIATION
  return sp->feedback_data.radiation.effective_temperature;
#else
  return 0.f;
#endif
}

/**
 * @brief Seed the HII state of a star at its birth or at the first init.
 *
 * @param sp The #spart.
 * @param first_init Is this the first init after reading the ICs?
 */
static INLINE void feedback_seed_star_HII_state(struct spart *sp,
                                                const int first_init) {
#ifdef GEAR_SUBGRID_RADIATION_HII
  /* n_HII_pixels bounds the loop in feedback_get_star_ionization_budget_max();
     set it before the first stellar_evolution call so a population star
     that returns early (already past the IMF's alive range) never reads
     it uninitialized. */
  if (first_init) sp->feedback_data.radiation.n_HII_pixels = 1;

  /* 0.0 reads as "never attempted" and "nothing issued yet": the first
     pass measures from the star's birth. */
  sp->feedback_data.radiation.HII_region_last_attempt = 0.0;
  sp->feedback_data.radiation.HII_photons_issued_age = 0.0;
  sp->feedback_data.radiation.HII_pass_count = 0;

  /* Over the whole array, not n_HII_pixels, which can still grow. */
  for (int p = 0; p < HII_MAX_ANGULAR_PIXELS; p++) {
    sp->feedback_data.radiation.N_ion_budget_pix[p] = 0.0;
  }
  sp->feedback_data.radiation.HII_coverage_stop_tree_reach = 0.f;
  sp->feedback_data.radiation.HII_photons_carried = 0;

  /* No rate and no previous pass to average against yet; -1 is the sentinel
     radiation_open_ionizing_photon_budget() checks for. */
  for (int p = 0; p < HII_MAX_ANGULAR_PIXELS; p++) {
    sp->feedback_data.radiation.dot_N_ion_pix_prev[p] = -1.0;
    sp->feedback_data.radiation.dot_N_ion_pix[p] = 0.0;
  }
#endif
}

/**
 * @brief Prepare the feedback fields after a star is born.
 *
 * This function is called in the functions sink_copy_properties_to_star() and
 * star_formation_copy_properties().
 *
 * @param sp The #spart to act upon.
 * @param feedback_props The feedback properties to use.
 * @param star_type The stellar particle type.
 */
void feedback_init_after_star_formation(
    struct spart *sp, const struct feedback_props *feedback_props,
    const enum stellar_type star_type) {

  feedback_init_spart(sp);
  radiation_packet_first_init_star(sp);
  radiation_set_star_LW_dissociating_factor(sp, 1.f);

  /* Zero the energy of supernovae */
  sp->feedback_data.supernovae.energy_ejected = 0;

  /* A newborn star has nothing to distribute this step: the timestep task runs
     its stellar evolution (feedback_will_do_feedback()), which is distributed
     from the next step on. */
  sp->feedback_data.will_do_feedback = 0;
  radiation_set_star_will_do_HII_ionization(sp, 0);

  feedback_seed_star_HII_state(sp, /*first_init=*/0);

  /* Give to the star its appropriate type: single star, continuous IMF star or
     single population star */
  sp->star_type = star_type;
}

/**
 * @brief A gas particle is converted into a star: book what the gas's
 * feedback carried to the star. Called after
 * feedback_init_after_star_formation().
 *
 * @param p The converted #part.
 * @param sp The new #spart.
 */
void feedback_book_removed_gas_to_spart(const struct part *p,
                                        struct spart *sp) {
  radiation_packet_book_removed_gas_to_star(p, sp);
}

/**
 * @brief A gas particle is converted into or swallowed by a sink: book what
 * the gas's feedback carried to the sink.
 *
 * @param p The removed #part.
 * @param s The #sink.
 */
void feedback_book_removed_gas_to_sink(const struct part *p, struct sink *s) {
  radiation_packet_book_removed_gas_to_sink(p, s);
}

/**
 * @brief A sink swallows another: the survivor takes the feedback budget of
 * the swallowed sink.
 *
 * @param si The surviving #sink.
 * @param sj The swallowed #sink.
 */
void feedback_book_sink_merger(struct sink *si, const struct sink *sj) {
  radiation_packet_sink_merger(si, sj);
}

/**
 * @brief A gas particle leaves a non-periodic box and is removed: book what
 * its feedback carried. Called with the space lock held.
 *
 * @param p The removed #part.
 */
void feedback_book_removed_gas_left_box(const struct part *p) {
  radiation_packet_book_gas_left_box(p);
}

/**
 * @brief A star leaves a non-periodic box and is removed: book what its
 * feedback carried. Called with the space lock held.
 *
 * @param sp The removed #spart.
 */
void feedback_book_star_left_box(const struct spart *sp) {
  radiation_packet_book_star_left_box(sp);
}

/**
 * @brief A sink leaves a non-periodic box and is removed: book what its
 * feedback carried. Called with the space lock held.
 *
 * @param s The removed #sink.
 */
void feedback_book_sink_left_box(const struct sink *s) {
  radiation_packet_book_sink_left_box(s);
}

/**
 * @brief A black hole swallows a gas particle, which is removed: book what
 * its feedback carried. Called on the rank of the gas, with the space lock
 * held.
 *
 * @param p The removed #part.
 */
void feedback_book_removed_gas_swallowed_by_black_hole(const struct part *p) {
  radiation_packet_book_gas_swallowed_by_black_hole(p);
}

/**
 * @brief Zero the feedback fields of a sink, after the ICs are read or when
 * the sink is formed.
 *
 * @param s The #sink.
 */
void feedback_first_init_sink(struct sink *s) {
  radiation_packet_first_init_sink(s);
}

/**
 * @brief Initialises the s-particles feedback props for the first time
 *
 * This function is called only once just after the ICs have been
 * read in to do some conversions.
 *
 * @param sp The particle to act upon.
 * @param feedback_props The properties of the feedback model.
 */
void feedback_first_init_spart(struct spart *sp,
                               const struct feedback_props *feedback_props) {
  /* Initialize the feedback struct for the first time */
  feedback_init_spart(sp);
  radiation_packet_first_init_star(sp);
  radiation_set_star_LW_dissociating_factor(sp, 1.f);

  /* Zero energies and masses */
  sp->feedback_data.supernovae.energy_ejected = 0.0;
  sp->feedback_data.supernovae.mass_ejected = 0.0;
  sp->feedback_data.winds.energy_ejected = 0.0;
  sp->feedback_data.winds.mass_ejected = 0.0;

  feedback_seed_star_HII_state(sp, /*first_init=*/1);

  /* Activate the feedback loop for the first step */
  sp->feedback_data.will_do_feedback = 1;
  radiation_set_star_will_do_HII_ionization(
      sp, feedback_props_do_photoionization(feedback_props));
}

/**
 * @brief Write a feedback struct to the given FILE as a stream of bytes.
 *
 * @param feedback the struct
 * @param stream the file stream
 */
void feedback_struct_dump(const struct feedback_props *feedback, FILE *stream) {

  /* To make sure everything is restored correctly, we zero all the pointers to
     tables. If they are not restored correctly, we would crash after restart on
     the first call to the feedback routines. Helps debugging. */
  struct feedback_props feedback_copy = *feedback;

  /* Zero the stellar_evolution */
  stellar_evolution_zero_pointers(feedback_copy.stellar_model);
  if (feedback->metallicity_max_first_stars != -1) {
    stellar_evolution_zero_pointers(feedback_copy.stellar_model_first_stars);
  }

  restart_write_blocks((void *)&feedback_copy, sizeof(struct feedback_props), 1,
                       stream, "feedback", "feedback function");

  /* Now dump the stellar evolution */
  stellar_evolution_dump(&feedback->stellar_model, stream);
  if (feedback->metallicity_max_first_stars != -1) {
    stellar_evolution_dump(&feedback->stellar_model_first_stars, stream);
  }

  radiation_packet_left_box_dump(stream);
}

/**
 * @brief Restore a feedback struct from the given FILE as a stream of
 * bytes.
 *
 * @param feedback the struct
 * @param stream the file stream
 * @param us The unit system.
 * @param phys_const The physical constants in internal units.
 */
void feedback_struct_restore(struct feedback_props *feedback, FILE *stream,
                             const struct unit_system *us,
                             const struct phys_const *phys_const) {

  restart_read_blocks((void *)feedback, sizeof(struct feedback_props), 1,
                      stream, NULL, "feedback function");
  if (feedback->radiation_absent_parts != radiation_selection_absent_mask())
    error(
        "The restart file comes from a build with absent radiation parts %d, "
        "this build has %d (%d rp, %d hii, %d isrf, %d sobolev). Resume with "
        "the same --with-subgrid-radiation.",
        feedback->radiation_absent_parts, radiation_selection_absent_mask(),
        RADIATION_SELECTION_BIT_PRESSURE, RADIATION_SELECTION_BIT_HII,
        RADIATION_SELECTION_BIT_ISRF, RADIATION_SELECTION_BIT_SOBOLEV);
  if (feedback->HII_random_cone_frame_per_star != 0 &&
      feedback->HII_random_cone_frame_per_star != 1)
    error("The restart file holds an invalid HII random cone frame flag %d.",
          (int)feedback->HII_random_cone_frame_per_star);
  if (feedback->HII_cone_frame_redraw_period < 0)
    error("The restart file holds an invalid HII cone frame redraw period %d.",
          feedback->HII_cone_frame_redraw_period);

  /* The two ISRF operator/moment maps are compile-time constants, so
   * feedback_props_init()'s own check of them applies unchanged here; it
   * does not run on a restart, so its call is mirrored explicitly. */
  feedback_check_isrf_operator_owner_map(
      radiation_isrf_moment_to_operator, ISRF_MOMENT_COUNT,
      radiation_isrf_operator_owner, ISRF_OPERATOR_COUNT);

  /* Must match with_radiation in feedback_props_init(), or a restart leaves the
   * radiation table closed for a channel that reads it (see
   * stellar_evolution_props_init()). radiation_policy was restored with the
   * flat block above. */
  const char with_radiation =
      (feedback->radiation_policy &
       (radiation_policy_photoionization | radiation_policy_radiation_pressure |
        radiation_policy_isrf)) != 0;

  stellar_evolution_restore(&feedback->stellar_model, stream,
                            feedback->with_stellar_wind_feedback,
                            with_radiation, us, phys_const);

  /* The mean LW photon energy is a run-level diagnostic derived from the
     table, not part of the dumped struct, so it is reported again here
     exactly as feedback_props_init() does. */
  radiation_set_LW_photon_energy_cgs(&feedback->stellar_model.rad,
                                     &feedback->stellar_model);

  /* The band-edge weights are plain fields of *feedback, restored by the flat
     read above. Printing them lets a restarted log be checked against the
     start-up one. */
  if (engine_rank == 0 && feedback->radiation_policy != 0)
    message(
        "Band-edge weights restored from the restart file: lambda_E(PE)=%.5g, "
        "lambda_E(LW)=%.5g, lambda_N(LW)=%.5g",
        feedback->band_edge_weight_PE, feedback->band_edge_weight_LW,
        feedback->band_edge_photon_weight_LW);

  if (feedback->metallicity_max_first_stars != -1) {
    stellar_evolution_restore(&feedback->stellar_model_first_stars, stream,
                              feedback->with_stellar_wind_feedback,
                              with_radiation, us, phys_const);
  }

  radiation_packet_left_box_restore(stream);
}

/**
 * @brief Clean the allocated memory.
 *
 * @param feedback the #feedback_props.
 */
void feedback_clean(struct feedback_props *feedback) {

  stellar_evolution_clean(&feedback->stellar_model);
  if (feedback->metallicity_max_first_stars != -1) {
    stellar_evolution_clean(&feedback->stellar_model_first_stars);
  }
}
