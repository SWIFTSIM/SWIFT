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

/* Include header */
#include "feedback_common.h"

#include "cooling.h"
#include "cosmology.h"
#include "engine.h"
#include "hydro_properties.h"
#include "minmax.h"
#include "part.h"
#include "radiation.h"
#include "radiation_packet.h"
#include "runner_radiation_feedback.h"
#include "stellar_evolution.h"
#include "timeline.h"
#include "timestep_sync_part.h"
#include "tracers.h"
#include "units.h"

/*! Fixed midpoint (Myr) of dt_evolution_ssp's logistic transition: factor =
 * 1 + (factor_max-1)/2 there. Not a parameter: only factor_max is tunable. */
#define GEAR_dt_evolution_lifetime_myr_0 30.0

/*! Fixed steepness of that logistic transition in log10(lifetime_myr);
 * higher is a sharper (more step-like) transition. */
#define GEAR_dt_evolution_steepness 8.0

/**
 * @brief Computes the time-step length of a given star particle from feedback
 * physics
 *
 * Splits the result into two event-anchored/evolution terms rather than one
 * combined value: dt_event_side (single_star's exact death moment and
 * dt_HII_safe, both floored at feedback_props->event_dt_floor_Myr) must not
 * be floored by the same coarse min_star_timestep applied to the other
 * criteria (stars_compute_timestep(), src/stars/GEAR/stars.h), or an
 * event-anchored bound gets clipped back up past its scheduled target.
 *
 * @param sp Pointer to the s-particle data.
 * @param feedback_props Properties of the feedback model.
 * @param phys_const The #phys_const.
 * @param us The #unit_system.
 * @param with_cosmology Are we running with cosmological time integration.
 * @param cosmo The current cosmological model (used if running with
 * cosmology).
 * @param ti_current The current time (in integer).
 * @param time  The current time (in double, used if running without cosmology).
 * @param time_base The time base.
 * @param old_time_bin The star's time bin for the step that just finished;
 * at this call site (before runner_do_timestep() overwrites it) that is
 * simply sp->time_bin, passed live by the caller.
 * @param dt_event_side (out) single_star's exact death-anchored timestep
 * combined with dt_HII_safe and floored at event_dt_floor_Myr; FLT_MAX if
 * the star is dead.
 * @param dt_evolution_ssp (out) SSP's logistic evolution timestep; FLT_MAX
 * for single_star particles and for a dead star.
 */
void feedback_compute_spart_timestep(
    const struct spart *const sp, const struct feedback_props *feedback_props,
    const struct phys_const *phys_const, const struct unit_system *us,
    const int with_cosmology, const struct cosmology *cosmo,
    const integertime_t ti_current, const double time, const double time_base,
    const timebin_t old_time_bin, float *dt_event_side,
    float *dt_evolution_ssp) {

  /* If the star is dead, do not limit its timestep with either term. */
  if (sp->feedback_data.is_dead) {
    *dt_event_side = FLT_MAX;
    *dt_evolution_ssp = FLT_MAX;
    return;
  }

  /* Pick the correct table. (if only one table, threshold is < 0) */
  const float metallicity =
      chemistry_get_star_total_iron_mass_fraction_for_feedback(sp);
  const float threshold = feedback_props->metallicity_max_first_stars;

  /* If metal < threshold, then  sp is a first star particle. */
  const int is_first_star = metallicity < threshold;
  const struct stellar_model *sm =
      is_first_star ? &feedback_props->stellar_model_first_stars
                    : &feedback_props->stellar_model;

  /* Compute the times */
  double star_age_beg_step = 0;

  double dt_enrichment = 0;
  integertime_t ti_begin = 0;
  compute_time(sp, with_cosmology, cosmo, &star_age_beg_step, &dt_enrichment,
               &ti_begin, ti_current, time_base, time, old_time_bin);

  /*----------------------------------------*/
  /* dt_event (single_star only): the star's own fixed death/SN moment,
     exact, zero tuning parameters. dt_evolution_ssp (SSP only): the
     logistic transition, tightening as the population ages. Mutually
     exclusive by star_type. */
  float dt_event = FLT_MAX;
  *dt_evolution_ssp = FLT_MAX;

  if (sp->star_type == single_star) {
    /* Convert mass to M_sun. The lifetime function assumes solar masses. */
    const float log_mass =
        log10(sp->sf_data.birth_mass / phys_const->const_solar_mass);
    const float lifetime_myr =
        pow(10, lifetime_get_log_lifetime_from_mass(&sm->lifetime, log_mass,
                                                    metallicity));
    const double lifetime = lifetime_myr * 1e6 * phys_const->const_year;
    dt_event = (float)(lifetime - star_age_beg_step);
  } else {
    /* SSP: no single mass, so use the population's current age directly
       as lifetime_myr (equivalent, by the exact lifetime<->mass
       inversion, to the turnoff mass driving feedback right now).
       star_age_beg_step can be slightly negative here (compute_time()
       subtracts the full timestep-bin length, not time-since-birth, from
       a >=0-clamped end-of-step age, routinely negative right after a
       star forms), so clamp it. */
    const double star_age_beg_step_safe =
        star_age_beg_step < 0 ? 0 : star_age_beg_step;
    const double conversion_to_myr = phys_const->const_year * 1e6;
    float lifetime_myr = (float)(star_age_beg_step_safe / conversion_to_myr);

    /* Floor age-as-lifetime at the IMF tail's shortest-lived star;
     * with_sinks-gated since minimal_discrete_mass_Msun is only populated when
     * sinks are configured. */
    if (sp->star_type == star_population_continuous_IMF &&
        feedback_props->with_sinks) {
      const float min_discrete_mass_Msun = sm->imf.minimal_discrete_mass_Msun;
      const float lifetime_myr_floor = pow(
          10, lifetime_get_log_lifetime_from_mass(
                  &sm->lifetime, log10f(min_discrete_mass_Msun), metallicity));
      lifetime_myr = max(lifetime_myr, lifetime_myr_floor);
    }

    const float lifetime = lifetime_myr * 1e6 * phys_const->const_year;

    /* Adapt the factor depending on the population's current age to
       provide adequate timesteps as it evolves: a logistic transition in
       log10(lifetime_myr), from dt_evolution_factor_max (young population)
       down to 1 (old population), centred on the fixed
       GEAR_dt_evolution_lifetime_myr_0 with steepness
       GEAR_dt_evolution_steepness. Purely a numerical resolution
       heuristic, not a physical law. */
    const float factor =
        1.f + (feedback_props->dt_evolution_factor_max - 1.f) /
                  (1.f + expf(GEAR_dt_evolution_steepness *
                              (log10f(lifetime_myr) -
                               log10f(GEAR_dt_evolution_lifetime_myr_0))));
    *dt_evolution_ssp = lifetime / factor;
  }
  /*----------------------------------------*/

  /* HII region constraint to rebuild the HII region every
   * feedback_props->HII_rebuild_time. Applies to every star_type. */
  const float HII_region_rebuild_dt = feedback_props->HII_rebuild_time;
  const double HII_max_age = feedback_props->HII_max_age;

  float dt_HII_safe = FLT_MAX;

  if (HII_region_rebuild_dt < 0.0 && star_age_beg_step < HII_max_age) {
    /* Negative rebuild time means "rebuild every step"
       (feedback_will_do_feedback()'s need_HII_region_rebuild gate already
       treats this as unconditional). Force a small step so the star is
       reliably active every step; the event_dt_floor_Myr floor below
       guards against this ever reaching 0.0. */
    dt_HII_safe = (float)feedback_props->HII_rebuild_floor_Myr;
  } else if (HII_region_rebuild_dt > 0.0 && star_age_beg_step < HII_max_age) {
    /* HII_region_last_rebuild zero-inits with the rest of the spart
       struct and is only ever written a non-negative age (see the stamp
       in runner_dosub_stars_hii_ionization_feedback()), so treating it
       as "0.0 = never rebuilt yet" below is correct for a brand-new
       star too, so no separate first-time case is needed. */
    const double HII_region_last_rebuild =
        feedback_get_star_HII_last_rebuild(sp);

    /* Calculate the absolute target age for the next rebuild */
    const double target = HII_region_last_rebuild + HII_region_rebuild_dt;
    double next_rebuild_age;
    if (star_age_beg_step > target) {
      /* Already past due, possibly because HII_region_last_rebuild is
         stuck at a stale age (it only advances on a rebuild that finds
         gas), which would make a grid anchored there a Zeno approach:
         dt_HII_safe shrinking every step without ever reaching the next
         grid point. Re-anchor to now instead; nothing downstream needs
         this bound phase-aligned to HII_region_last_rebuild. */
      next_rebuild_age = star_age_beg_step + HII_region_rebuild_dt;
    } else {
      next_rebuild_age = target;
    }

    /* Limit next rebuild age by the maximum possible HII life stage */
    if (next_rebuild_age > HII_max_age) {
      next_rebuild_age = HII_max_age;
    }

    /* The maximum allowable time-step size to avoid overshooting the
       rebuild point. */
    dt_HII_safe = (float)(next_rebuild_age - star_age_beg_step);
  }

  /* Floor to make_integer_timestep()'s power-of-two grid so the bin can ramp
     up; a no-op below dti=4 (get_time_bin()'s smallest nonzero bin), rescued
     by event_dt_floor_Myr below regardless. */
  if (dt_HII_safe > 0.f && dt_HII_safe < FLT_MAX) {
    const integertime_t dti = (integertime_t)(dt_HII_safe / time_base);
    if (dti > 0) {
      const timebin_t bin = get_time_bin(dti);
      if (bin > 0) dt_HII_safe = (float)get_timestep(bin, time_base);
    }
  }

  /* Event-anchored side: dt_event is FLT_MAX for SSP particles, so this
     degenerates to max(dt_HII_safe, floor) there. Floored at the
     unconditionally-parsed event_dt_floor_Myr, not at min_star_timestep
     (see stars_compute_timestep()): the latter is applied to the *other*
     side (dt_cfl/dt_evolution_ssp/dt_age) by the caller. */
  const float dt_event_side_unfloored = min(dt_event, dt_HII_safe);
  *dt_event_side =
      max(dt_event_side_unfloored, feedback_props->event_dt_floor_Myr);

#ifdef SWIFT_DEBUG_CHECKS_VERBOSE
  {
    const double to_myr = 1.0 / (1e6 * phys_const->const_year);
    message(
        "Star %lld (star_type=%d): dt_event=%e dt_HII_safe=%e "
        "dt_event_side=%e dt_evolution_ssp=%e [Myr]",
        sp->id, (int)sp->star_type, dt_event * to_myr, dt_HII_safe * to_myr,
        *dt_event_side * to_myr, *dt_evolution_ssp * to_myr);
  }
#endif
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
  sp->feedback_data.supernovae.energy_ejected = 0;
  sp->feedback_data.winds.energy_ejected = 0;

  /* The ejected masses are a per-step budget, exactly like the energies
     above: whatever is left here is what the next step's feedback loops
     hand to the gas. The stellar evolution below only ever writes them on a
     step that actually ejects, and it returns early for a star that is
     already dead, so without this reset a dead star would keep offering its
     last ejection to the gas on every later step. */
  sp->feedback_data.supernovae.mass_ejected = 0;
  sp->feedback_data.winds.mass_ejected = 0;

  sp->feedback_data.will_do_feedback = 0;
  radiation_set_star_will_do_HII_ionization(sp, 0);

  /* Zero the radiation pressure luminosity. Unlike the energies above, this
     is not otherwise reset when a star is dead (mass floored, or age past
     lifetime): every early-return path below skips the fresh assignment in
     stellar_evolution_compute_preSN_feedback_*, so without this a dead star
     would keep exerting its last living L_bol as a radiation-pressure kick
     on its gas neighbours indefinitely. */
  radiation_set_star_bolometric_luminosity(sp, 0);

  /* Quit if the birth_scale_factor or birth_time is negative.
     No Feedback event for the initial fake step. */
  if (sp->birth_scale_factor < 0.0 || sp->birth_time < 0.0 || sp->time_bin == 0)
    return;

  /* Pick the correct table. (if only one table, threshold is < 0) */
  const float metal =
      chemistry_get_star_total_iron_mass_fraction_for_feedback(sp);
  const float threshold = feedback_props->metallicity_max_first_stars;

  /* If metal < threshold, then  sp is a first star particle. */
  const int is_first_star = metal < threshold;
  const struct stellar_model *model =
      is_first_star ? &feedback_props->stellar_model_first_stars
                    : &feedback_props->stellar_model;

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
                                  sp->feedback_data.winds.energy_ejected);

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

  feedback_will_do_HII_ionization(sp, feedback_props, star_age_beg_step,
                                  star_age_end_step);
}

#ifdef GEAR_SUBGRID_RADIATION_HII

/**
 * @brief Determines whether this star does HII ionization feedback during
 * the next time-step, and retires its HII region once it stops doing so.
 *
 * @param sp The particle to act upon.
 * @param feedback_props The #feedback_props structure.
 * @param star_age_beg_step The star's age at the start of the step (internal
 * units).
 * @param star_age_end_step The star's age at the end of the step (internal
 * units).
 */
void feedback_will_do_HII_ionization(
    struct spart *sp, const struct feedback_props *feedback_props,
    const double star_age_beg_step, const double star_age_end_step) {

  /* Do we need to do HII ionization feedback? */
  const char do_photoionization =
      feedback_props_do_photoionization(feedback_props);
  /* A rate question, asked before the pass opens its photon budget: is this
     star emitting at all? */
  const char has_enough_photons =
      feedback_get_star_ionization_rate(sp, 0) > 0.0;
  const char is_HII_eligible = star_age_beg_step <= feedback_props->HII_max_age;

  /* Only rebuild every HII_rebuild_time (internal units) and at the
     first timestep the star is born. A negative rebuild time means "every
     step". */
  const double HII_region_last_attempt = feedback_get_star_HII_last_attempt(sp);
  const float HII_rebuild_time = feedback_props->HII_rebuild_time;

  char need_HII_region_rebuild = 0;
  if (HII_rebuild_time < 0.0) {
    need_HII_region_rebuild = 1;
  } else {
    /* Gated on HII_region_last_attempt, not HII_region_last_rebuild: both
       zero-init the same way (0.0 = never yet, covering a brand-new star,
       whose first rebuild is triggered separately by the
       star_age_end_step == 0.0 case above) and coincide after any real
       rebuild, but only last_attempt also advances on a gas-free pass
       (see runner_radiation_feedback.c). Gating on last_rebuild would
       leave this latched true every step for as long as a local void
       persists, instead of re-arming once per HII_rebuild_time like a
       real rebuild does. */
    const double next_rebuild_target =
        HII_region_last_attempt + HII_rebuild_time;
    const double eps = 1e-4 * HII_rebuild_time;

    if (star_age_end_step >= next_rebuild_target - eps) {
      need_HII_region_rebuild = 1;
    }
  }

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
      do_photoionization && (!sp->feedback_data.is_dead && has_enough_photons &&
                             is_HII_eligible && need_HII_region_rebuild);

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
    sp->feedback_data.radiation.HII_carry_tree_reach = 0.f;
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

#ifdef GEAR_SUBGRID_RADIATION_HII

/**
 * @brief Get the #spart ionization photon emission rate for a given angular
 * pixel.
 *
 * A pure rate, never debited during a rebuild pass: use it for physical
 * quantities derived from the star's emission (the rate-coupled flux, the
 * bootstrap Stromgren radius), not for the pass's spending decisions:
 * those go through #feedback_get_star_ionization_budget.
 *
 * @param sp The star.
 * @param pixel The angular pixel.
 * @return Ionizing photon emission rate of that pixel.
 */
__attribute__((always_inline)) INLINE double feedback_get_star_ionization_rate(
    const struct spart *sp, int pixel) {
  return sp->feedback_data.radiation.dot_N_ion_pix[pixel];
}

/**
 * @brief Get the #spart's remaining ionizing photon *count* for a given
 * angular pixel this rebuild pass.
 *
 * @param sp The star.
 * @param pixel The angular pixel.
 * @return Ionizing photon count remaining in that pixel.
 */
__attribute__((always_inline)) INLINE double
feedback_get_star_ionization_budget(const struct spart *sp, int pixel) {
  return sp->feedback_data.radiation.N_ion_budget_pix[pixel];
}

/**
 * @brief Get the largest remaining ionizing photon count across all of the
 * #spart's active angular pixels. Used only for loop-termination/retry
 * decisions: one exhausted pixel doesn't mean the star is done.
 *
 * @param sp The star.
 * @return Largest remaining ionizing photon count over all active pixels.
 */
__attribute__((always_inline)) INLINE double
feedback_get_star_ionization_budget_max(const struct spart *sp) {
  double budget_max = 0.0;
  for (int p = 0; p < sp->feedback_data.radiation.n_HII_pixels; p++) {
    budget_max =
        max(budget_max, sp->feedback_data.radiation.N_ion_budget_pix[p]);
  }
  return budget_max;
}

/**
 * @brief Get the sum of the remaining ionizing photon count over all of the
 * #spart's active angular pixels. Diagnostic only: the per-pixel budget is
 * what every spending decision above is gated on.
 *
 * @param sp The star.
 * @return Sum of the remaining ionizing photon count over all active pixels.
 */
__attribute__((always_inline)) INLINE double
feedback_get_star_ionization_budget_total(const struct spart *sp) {
  double budget_total = 0.0;
  for (int p = 0; p < sp->feedback_data.radiation.n_HII_pixels; p++) {
    budget_total += sp->feedback_data.radiation.N_ion_budget_pix[p];
  }
  return budget_total;
}

/**
 * @brief Should this particle be doing any HII ionization feedback-related
 * operation?
 *
 * @param sp The #spart.
 * @param e The #engine.
 * @return 1 if this star should run HII ionization feedback, 0 otherwise.
 */
int feedback_is_HII_ionization_active(const struct spart *sp,
                                      const struct engine *e) {

  /* the particle is inactive if its birth_scale_factor or birth_time is
   * negative */

  /* If the spart is dead, don't do anything */
  if (sp->birth_scale_factor < 0.0 || sp->birth_time < 0.0) return 0;

  return sp->feedback_data.will_do_HII_ionization;
}

/**
 * @brief HII eligibility temperature of a #part, safe for a foreign copy.
 *
 * cooling_get_temperature() reads the species of the #xpart, which a foreign
 * copy does not have. A foreign copy returns the temperature cached at the
 * owner's last cooling call and sent with the post-cooling state. The cache
 * is read as it stands, never recombined with the internal energy of the
 * xv/rho channel, which is an earlier snapshot. One cooling call writes this
 * cache and mu_eligibility, so the two stay a matched pair.
 *
 * @param phys_const Physical constants.
 * @param hydro_props The #hydro_props.
 * @param us Unit system.
 * @param cosmo The current cosmological model.
 * @param cooling The #cooling_function_data used in the run.
 * @param p The particle.
 * @param xp The extended data of the particle, or NULL for a foreign copy.
 * @return The particle's eligibility temperature.
 */
__attribute__((always_inline)) INLINE float
feedback_get_eligibility_temperature(
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp) {

#ifdef WITH_MPI
  if (xp == NULL) return p->feedback_data.T_eligibility;
#endif

  return cooling_get_temperature(phys_const, hydro_props, us, cosmo, cooling, p,
                                 xp);
}

/**
 * @brief Determines whether a gas #part can be ionized.
 *
 * A foreign copy whose caches still hold the -1 "not yet primed" sentinel of
 * feedback_first_init_part() is excluded.
 *
 * @param p The particle.
 * @param xp The extended data of the particle, or NULL for a foreign copy.
 * @param e The #engine.
 * @return Is the particle ionized?
 */
__attribute__((always_inline)) INLINE char feedback_part_can_be_ionized(
    const struct part *p, const struct xpart *xp, const struct engine *e) {

#ifdef WITH_MPI
  /* The owner has not yet cooled this foreign copy: its caches hold the
     sentinel, not data. The next state update replaces them. */
  if (xp == NULL && (p->feedback_data.mu_eligibility < 0.f ||
                     p->feedback_data.neutral_H_frac < 0.f))
    return 0;
#endif

  const struct phys_const *phys_const = e->physical_constants;
  const struct hydro_props *hydro_props = e->hydro_properties;
  const struct feedback_props *feedback_props = e->feedback_props;
  const struct unit_system *us = e->internal_units;
  const struct cosmology *cosmo = e->cosmology;
  const struct cooling_function_data *cooling = e->cooling_func;

  /* Is T > 10^4 K ? */
  const float T = feedback_get_eligibility_temperature(
      phys_const, hydro_props, us, cosmo, cooling, p, xp);
  const float ten_to_four_kelvin =
      1e4 / units_cgs_conversion_factor(us, UNIT_CONV_TEMPERATURE);

  /* The 1.01 factor is here for safety margin and numerical stability */
  const char is_cold = (T <= 1.01 * ten_to_four_kelvin);

  /* Density threshold criterion */
  const float rho = hydro_get_physical_density(p, cosmo);
  const float rho_threshold = feedback_props->HII_min_density;
  const char is_dense = rho >= rho_threshold;

  /* Can the particle be ionized? */
  return (is_cold && is_dense && !radiation_is_part_tagged_as_ionized(p, xp));
}

/**
 * @brief Photoionization rate coefficient this star delivers at a gas
 * particle's location, frozen at tag time.
 *
 * The cooling task cannot recompute it later (it has no neighbour search),
 * so it is stored on the particle. The intermediate photon flux would
 * overflow float32 in this unit system, so only the final coefficient,
 * computed in double up to that point, is returned. Zero unless
 * GEARFeedback:HII_couple_ionization_rate is on.
 *
 * @param si The #spart (star) providing photons.
 * @param r2 Squared comoving distance between star and gas.
 * @param pixel The angular pixel this gas particle was assigned to.
 * @param us Internal unit system.
 * @param cosmo The current cosmological model.
 * @param cooling Cooling function data.
 * @return Photoionization rate coefficient Gamma_HI, internal 1/time, or 0
 * if GEARFeedback:HII_couple_ionization_rate is off.
 */
__attribute__((always_inline)) INLINE static float
feedback_hii_photoionization_rate_HI(
    const struct spart *restrict si, float r2, int pixel,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling) {

  if (!cooling->HII_couple_ionization_rate) return 0.f;

  const float Omega_pixel =
      4.0f * (float)M_PI / si->feedback_data.radiation.n_HII_pixels;

  /* r2 is comoving, so the physical 1/r^2 dilution carries an a^-2. Floored at
     a fraction of the star's own smoothing length: a gas particle sitting on
     top of the star would otherwise divide by zero and hand Grackle an
     infinite heating rate. */
  const float r2_min = 1e-6f * si->h * si->h;
  const double r2_phys = max(r2, r2_min) * cosmo->a * cosmo->a;
  const double ionizing_flux_HI =
      feedback_get_star_ionization_rate(si, pixel) / (Omega_pixel * r2_phys);
  return (float)radiation_get_photoionization_rate_coefficient_from_flux_HI(
      us, ionizing_flux_HI);
}

/**
 * @brief Absolute time until which an ionization tag stamped now stays valid.
 *
 * Sized on the gap since the star's previous pass, so a tag outlives the gap
 * to its next rebuild and cooling cannot expire it first.
 *
 * @param time The current simulation time.
 * @param dt_tag Gap since the star's previous HII pass.
 * @return Absolute simulation time until which the tag stays valid.
 */
__attribute__((always_inline)) INLINE static double feedback_hii_tag_end_time(
    const double time, const double dt_tag) {
  return time + RADIATION_TAG_LIFETIME_INTERVALS * dt_tag;
}

/**
 * @brief Tag a gas particle as ionized by this star and charge its photons.
 *
 * Called by #feedback_iact_HII_ionization for every claimed particle.
 * No atomics: task_type_stars_hii_ionization_feedback's cell locking
 * (src/task.c) already serializes every writer of these fields.
 *
 * @param si The #spart (star) providing photons.
 * @param pj The #part (gas) being ionized.
 * @param xpj The #xpart (gas) being ionized, or NULL for a foreign copy
 * under MPI owner-computes; the tracer-float write is then skipped.
 * @param r2 Squared distance between star and gas.
 * @param pixel The angular pixel this gas particle was assigned to.
 * @param us Internal unit system.
 * @param cosmo The current cosmological model.
 * @param cooling Cooling function data.
 * @param time The current simulation time.
 * @param dt_tag Gap since the star's previous HII pass, which the tag outlives.
 * @param cost Ionizing photon count the particle costs; at most the budget
 * left is charged.
 */
__attribute__((always_inline)) INLINE static void feedback_hii_claim_part(
    struct spart *restrict si, struct part *restrict pj,
    struct xpart *restrict xpj, float r2, int pixel,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling, const double time,
    const double dt_tag, const double cost) {

  if (radiation_is_part_tagged_as_ionized(pj, xpj)) return;

  radiation_tag_part_as_ionized(
      pj, xpj, si->id, feedback_hii_tag_end_time(time, dt_tag),
      si->feedback_data.radiation.mean_excess_photon_energy_HI,
      feedback_hii_photoionization_rate_HI(si, r2, pixel, us, cosmo, cooling));
#ifdef SWIFT_DEBUG_CHECKS
  /* Same claim path for local and foreign pj under owner-computes, so this
     also guards the report-back channel against a silent-zero-rate bug.
     xpj == NULL for a foreign copy: radiation_tag_part_as_ionized just
     skipped storing the rate for it, so there is nothing valid to read back
     and the check does not apply. */
  if (xpj != NULL && cooling->HII_couple_ionization_rate &&
      radiation_get_part_photoionization_rate_coefficient(pj, xpj) <= 0.f)
    error(
        "Fresh HII claim with HII_couple_ionization_rate on but a "
        "non-positive photoionization rate coefficient (part %lld).",
        pj->id);
#endif
#ifdef WITH_MPI
  /* Owner-side merge tiebreak and forfeited-budget accounting: only
     meaningful when pj is a foreign copy (xpj == NULL, this subsystem's
     established xp == NULL contract, see feedback_get_eligibility_temperature)
     and this claim must be reported to pj's real owner. A claim on this
     rank's own local pj (xpj != NULL) has no owner to report to, so leaving
     these fields untouched avoids latching claimed_this_pass at 1 on a
     local part, which would otherwise re-echo as a phantom claim every time
     the whole-part xv/rho/gradient channels re-deliver it to foreign
     mirrors. */
  if (xpj == NULL) {
    pj->feedback_data.r2 = r2;
    pj->feedback_data.cost =
        min(cost, feedback_get_star_ionization_budget(si, pixel));
    pj->feedback_data.claimed_this_pass = 1;
  }
#endif
  timestep_sync_part(pj);
  radiation_mark_part_claimed_since_drift(pj);

  /* A candidate costing more than the budget takes what is left. */
  radiation_consume_ionizing_photons(si, pixel, cost);

  /* Update HII region properties */
  si->feedback_data.radiation.mass_HII_region += hydro_get_mass(pj);
  si->h_hii = max(si->h_hii, sqrtf(r2) * kernel_gamma_inv);
}

/**
 * @brief Charge an already-ionized gas particle's recombination losses and
 * renew its tag.
 *
 * Recombinations must be replaced continuously to hold gas ionized, so a
 * particle already held ionized costs photons every pass: charging only
 * newly-claimed ones is what let the ionized volume grow without bound as the
 * rebuild cadence was refined. There is no one-off N_H term here: those
 * electrons are already stripped.
 *
 * Renewal is budget-gated: once a pixel is spent, its remaining gas is not
 * renewed and cooling expires those tags at end_time. The last renewal of a
 * pixel can be paid only in part, and is then renewed with probability
 * paid / owed; a lost renewal ends the tag at once. The caller
 * (runner_dosub_stars_hii_ionization_feedback) invokes this in ascending
 * (r2, id) order over the star's whole held region, so a shortfall lapses
 * the outermost shell (largest r2, the recession front) first, rather than
 * a set determined by cell-traversal order.
 *
 * @param si The #spart (star) providing photons.
 * @param pj The #part (gas) being maintained.
 * @param xpj The #xpart (gas) being maintained, or NULL for a foreign copy
 * under MPI owner-computes; the tracer-float write is then skipped.
 * @param r2 Squared distance between star and gas.
 * @param pixel The angular pixel this gas particle was assigned to.
 * @param phys_const Physics constants.
 * @param hydro_props Hydrodynamics properties.
 * @param us Internal unit system.
 * @param cosmo Cosmology.
 * @param cooling Cooling function data.
 * @param ti_begin Integer time at the start of the step (for RNG).
 * @param time The current simulation time.
 * @param dt_back Interval whose photons this pass issues.
 * @param dt_tag Gap since the star's previous HII pass, which the tag outlives.
 * @return Photons charged for this particle, 0 if the budget was exhausted.
 */
__attribute__((always_inline)) INLINE double
feedback_iact_HII_maintain_ionized_part(
    struct spart *restrict si, struct part *restrict pj,
    struct xpart *restrict xpj, float r2, int pixel,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling, const integertime_t ti_begin,
    const double time, const double dt_back, const double dt_tag) {

  /* Counted whether or not its photons can be afforded: this field is the
     mass the star HOLDS ionized, matching h_hii's extent (see stars_io.h). */
  si->feedback_data.radiation.mass_HII_region += hydro_get_mass(pj);

  if (feedback_get_star_ionization_budget(si, pixel) <= 0.0) return 0.0;

  const struct radiation_gas_context gas = {phys_const, hydro_props, us, cosmo,
                                            cooling};
  const double cost =
      dt_back * radiation_get_part_rate_to_fully_ionize(&gas, pj, xpj);
  const double charged = radiation_consume_ionizing_photons(si, pixel, cost);

  /* A part-paid upkeep renews with probability paid / owed. The gas that
     loses the roll ends its tag now: a tag left to run its full lifetime
     would hold the gas for an interval nobody paid for. Cooling clears the
     flag on the particle's next call. */
  const int renewed =
      charged >= cost ||
      runner_hii_upkeep_renewed(
          charged, cost,
          random_unit_interval_part_ID_and_index(pj->id, pixel, ti_begin,
                                                 random_number_HII_regions));

  if (!renewed) {
    pj->feedback_data.end_time = time;
  } else {
    /* Renew in place: the tag's other fields would otherwise keep values
       frozen at first claim, growing staler every pass the particle survives.
       Deliberately no timestep_sync_part() here, unlike a fresh claim: waking
       every held particle every pass would drag the whole region down to the
       shortest time bin. Expiry is therefore checked on the gas particle's own
       next cooling task, so recession can lag by up to one of its timesteps. */
    radiation_tag_part_as_ionized(
        pj, xpj, si->id, feedback_hii_tag_end_time(time, dt_tag),
        si->feedback_data.radiation.mean_excess_photon_energy_HI,
        feedback_hii_photoionization_rate_HI(si, r2, pixel, us, cosmo,
                                             cooling));
#ifdef SWIFT_DEBUG_CHECKS
    /* xpj == NULL for a foreign copy: see feedback_hii_claim_part's identical
       guard for why the check does not apply there. */
    if (xpj != NULL && cooling->HII_couple_ionization_rate &&
        radiation_get_part_photoionization_rate_coefficient(pj, xpj) <= 0.f)
      error(
          "HII maintenance renewal with HII_couple_ionization_rate on but a "
          "non-positive photoionization rate coefficient (part %lld).",
          pj->id);
#endif
  }

#ifdef WITH_MPI
  /* Foreign-copy guard: see feedback_hii_claim_part's identical block for
     why this only applies when xpj == NULL. A lost renewal is reported too,
     so the owner also ends the tag. */
  if (xpj == NULL) {
    pj->feedback_data.r2 = r2;
    pj->feedback_data.cost = charged;
    pj->feedback_data.claimed_this_pass = 1;
  }
#endif

  return charged;
}

/**
 * @brief Perform the ionization of a gas particle by a star.
 *
 * @param si The #spart (star) providing photons.
 * @param pj The #part (gas) being ionized.
 * @param xpj The #xpart (gas) being ionized.
 * @param r2 Squared distance between star and gas.
 * @param pixel The angular pixel this gas particle was assigned to.
 * @param phys_const Physics constants.
 * @param hydro_props Hydrodynamics properties.
 * @param us Internal unit system.
 * @param cosmo Cosmology.
 * @param cooling Cooling function data.
 * @param feedback_props The #feedback_props.
 * @param ti_begin Integer time at the start of the step (for RNG).
 * @param time The current simulation time.
 * @param dt_back Interval whose photons this pass issues.
 * @param dt_tag Gap since the star's previous HII pass, which the tag outlives.
 * @return The #hii_candidate_outcome.
 */
__attribute__((always_inline)) INLINE int feedback_iact_HII_ionization(
    struct spart *restrict si, struct part *restrict pj,
    struct xpart *restrict xpj, float r2, int pixel,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling,
    const struct feedback_props *feedback_props, const integertime_t ti_begin,
    const double time, const double dt_back, const double dt_tag) {

  const int deterministic_boundary =
      feedback_props->HII_deterministic_boundary_ionization;

  /* If already ionized (by another thread, or by an earlier pass), just move
     on: recombination losses for gas already held ionized are charged by
     feedback_iact_HII_maintain_ionized_part, not here. */
  if (radiation_is_part_tagged_as_ionized(pj, xpj)) return hii_candidate_passed;

  /* Photons this candidate costs: a one-off payment to strip its remaining
     NEUTRAL hydrogen (not its total hydrogen content: a particle whose
     tag lapsed on a marginal budget shortfall, or one pre-ionized by a UV
     background, is already partway or fully stripped, and re-paying full
     N_H on reclaim would be a cadence-coupled photon sink), plus a
     maintenance reserve sized by the *elapsed* interval (the next
     interval's recombinations are charged by
     feedback_iact_HII_maintain_ionized_part, not here). That reserve is what
     makes region growth implicit (dS/dt = (Q-S)/t_rec integrates as
     dS = (Q-S)*dt/(t_rec+dt)), and so unconditionally stable at the
     dt >> t_rec that a long HII_rebuild_time_Myr produces. Dropping it would
     give explicit Euler, which overshoots and then churns. */
  const struct radiation_gas_context gas = {phys_const, hydro_props, us, cosmo,
                                            cooling};
  const double N_HI =
      radiation_get_part_number_neutral_hydrogen_atoms(&gas, pj, xpj);
  const double Delta_dot_N_ion_maintenance_rate =
      radiation_get_part_rate_to_fully_ionize(&gas, pj, xpj);
  const double cost = N_HI + dt_back * Delta_dot_N_ion_maintenance_rate;

  const double budget = feedback_get_star_ionization_budget(si, pixel);

  /* Keyed on the star and the pixel, deliberately *not* on pj: one draw per
     pixel per pass. The first unaffordable candidate ends the cone whether
     it is claimed or absorbs the rest, so the expected spend equals the
     budget. */
  float random_number = 0.f;
  if (cost > budget && !deterministic_boundary)
    random_number = random_unit_interval_part_ID_and_index(
        si->id, pixel, ti_begin, random_number_HII_regions);

  const enum hii_candidate_outcome outcome = runner_hii_candidate_outcome(
      deterministic_boundary, budget, cost, random_number);

  if (outcome == hii_candidate_claimed) {
    /* At most the budget left is charged. On a won roll that is all of it,
       and p = budget / cost keeps the claimed cost equal to the budget on
       average. */
    feedback_hii_claim_part(si, pj, xpj, r2, pixel, us, cosmo, cooling, time,
                            dt_tag, cost);
  } else if (outcome == hii_candidate_front) {
    /* The front absorbs what is left, which ends the cone. */
    radiation_consume_ionizing_photons(si, pixel, budget);
  }
  return outcome;
}

/**
 * @brief Number of active angular pixels this star's ionizing photon budget
 * is currently split across (1 = spherical, HEALPix disabled).
 *
 * Exists so callers outside this feedback model (e.g. the generic
 * runner_radiation_feedback.c) never need to reach directly into
 * sp->feedback_data.radiation, a GEAR-specific struct.
 *
 * @param sp The #spart to query.
 * @return Number of active angular pixels for this star.
 */
int feedback_get_star_HII_pixel_count(const struct spart *sp) {
  return sp->feedback_data.radiation.n_HII_pixels;
}

/**
 * @brief Does each star rotate its HEALPix cone frame by a rotation set by its
 * ID and pass epoch?
 *
 * @param feedback_props The #feedback_props.
 * @return 1 if the cone frame is rotated, 0 if cones follow the box axes.
 */
int feedback_get_HII_random_cone_frame(
    const struct feedback_props *feedback_props) {
  return feedback_props->HII_random_cone_frame_per_star;
}

/**
 * @brief Number of passes between two draws of a star's cone frame.
 *
 * @param feedback_props The #feedback_props.
 * @return The redraw period, or 0 when the frame is kept for the star's life.
 */
int feedback_get_HII_cone_frame_redraw_period(
    const struct feedback_props *feedback_props) {
  return feedback_props->HII_cone_frame_redraw_period;
}

/**
 * @brief Count one HII pass of this star.
 *
 * @param sp The #spart to update.
 * @return The number of passes the star made before this one.
 */
int64_t feedback_count_star_HII_pass(struct spart *sp) {
  return sp->feedback_data.radiation.HII_pass_count++;
}

/**
 * @brief Record the (star-relative) age at which this star's HII region was
 * last rebuilt.
 *
 * @param sp The #spart to update.
 * @param star_age_beg_step The star's age at the start of the current step.
 */
void feedback_set_star_HII_last_rebuild(struct spart *sp,
                                        double star_age_beg_step) {
  sp->feedback_data.radiation.HII_region_last_rebuild = star_age_beg_step;
}

/**
 * @brief The (star-relative) age at which this star's HII region was last
 * rebuilt.
 *
 * @param sp The #spart to query.
 */
double feedback_get_star_HII_last_rebuild(const struct spart *sp) {
  return sp->feedback_data.radiation.HII_region_last_rebuild;
}

/**
 * @brief Record the (star-relative) age at which this star was last given a
 * chance to rebuild its HII region, whether or not that chance found gas.
 *
 * @param sp The #spart to update.
 * @param star_age_beg_step The star's age at the start of the current step.
 */
void feedback_set_star_HII_last_attempt(struct spart *sp,
                                        double star_age_beg_step) {
  sp->feedback_data.radiation.HII_region_last_attempt = star_age_beg_step;
}

/**
 * @brief The (star-relative) age at which this star was last given a chance
 * to rebuild its HII region, whether or not that chance found gas.
 *
 * @param sp The #spart to query.
 * @return The (star-relative) age at which this star's HII region was last
 * given a chance to rebuild.
 */
double feedback_get_star_HII_last_attempt(const struct spart *sp) {
  return sp->feedback_data.radiation.HII_region_last_attempt;
}

/**
 * @brief Record the star age up to which the ionizing photons were issued.
 *
 * @param sp The #spart to update.
 * @param star_age The star age.
 */
void feedback_set_star_HII_photons_issued_age(struct spart *sp,
                                              double star_age) {
  sp->feedback_data.radiation.HII_photons_issued_age = star_age;
}

/**
 * @brief The star age up to which the ionizing photons were issued.
 *
 * @param sp The #spart to query.
 * @return The star age up to which the photons have been issued.
 */
double feedback_get_star_HII_photons_issued_age(const struct spart *sp) {
  return sp->feedback_data.radiation.HII_photons_issued_age;
}

/**
 * @brief The star age up to which a pass issues the photons of a star.
 *
 * Each pass issues the photons of [issued age, returned age], so every instant
 * of the star's life is issued once. While the star is younger than the floor
 * interval, the first pass issues the floor interval ahead and a later pass
 * inside it issues nothing. The age is compared to the floor, not to 0,
 * because a rounding residue above 0 (every-step mode, cosmology) would
 * otherwise pass for an emitted interval.
 *
 * @param issued_age The star age up to which the photons were already issued.
 * @param star_age The star age at the start of its step, floored at 0.
 * @param dt_floor The interval the first pass issues ahead.
 * @param is_emitting Whether the star has a non-zero ionizing photon rate.
 * @return The star age up to which this pass issues the photons.
 */
double feedback_get_star_HII_issue_until_age(const double issued_age,
                                             const double star_age,
                                             const double dt_floor,
                                             const int is_emitting) {

  double issue_until_age = max(issued_age, star_age);
  if (is_emitting && star_age < dt_floor)
    issue_until_age = max(issue_until_age, dt_floor);
  return issue_until_age;
}

/**
 * @brief The HII rebuild cadence currently in force for this star, i.e. the
 * interval one scheduled pass is expected to cover.
 *
 * Used to bound the elapsed interval the photon budget is integrated over
 * (#HII_DT_BACK_MAX_INTERVALS), a backstop for a star pinned below its own
 * cadence. The issued age already stops gas-free passes from banking photons.
 *
 * @param feedback_props The #feedback_props.
 * @param dt_enrichment This star's current enrichment timestep, the stand-in
 * cadence in "rebuild every step" mode.
 * @return The HII rebuild cadence currently in force for this star.
 */
double feedback_get_star_HII_nominal_interval(
    const struct feedback_props *feedback_props, const double dt_enrichment) {

  const double floor_interval = (double)feedback_props->HII_rebuild_floor_Myr;

  if (feedback_props->HII_rebuild_time > 0.f)
    return (double)feedback_props->HII_rebuild_time;

  /* Negative rebuild time means "every step", so the star's own timestep is
     the cadence. */
  return max(dt_enrichment, floor_interval);
}

/**
 * @brief Dispatch wrapper exposing radiation_open_ionizing_photon_budget()
 * (radiation.c) to runner_radiation_feedback.c, same reasoning as
 * #feedback_get_star_HII_pixel_count.
 *
 * @param sp The star.
 * @param dt_back Interval whose photons this pass issues.
 */
void feedback_open_star_ionizing_photon_budget(struct spart *sp,
                                               double dt_back) {
  radiation_open_ionizing_photon_budget(sp, dt_back);
}

/**
 * @brief Dispatch wrapper exposing
 * radiation_resync_ionizing_photon_rate_cache() (radiation.c) to
 * runner_radiation_feedback.c, same reasoning as
 * #feedback_get_star_HII_pixel_count.
 *
 * @param sp The star.
 */
void feedback_resync_star_ionizing_photon_rate_cache(struct spart *sp) {
  radiation_resync_ionizing_photon_rate_cache(sp);
}

/**
 * @brief Clear the ionized mass accumulated by the previous HII rebuild.
 *
 * Called at the start of a rebuild pass that reaches the gas search, just
 * before the pass recounts the gas the star holds. A snapshot then reads the
 * last rebuild that ran. A pass skipped for lack of gas leaves the mass as is.
 *
 * @param sp The star.
 */
void feedback_reset_star_HII_mass(struct spart *sp) {
  sp->feedback_data.radiation.mass_HII_region = 0.f;
}

/**
 * @brief Tree reach of the last coverage stop of this star: positive if its
 * photons are carried to the next pass, negative if they were released or
 * spent, 0 if none.
 *
 * @param sp The star.
 */
float feedback_get_star_HII_carry_tree_reach(const struct spart *sp) {
  return sp->feedback_data.radiation.HII_carry_tree_reach;
}

/**
 * @brief Keep the unspent photons of a pass stopped at the edge of the gas
 * the tree covers, for the next pass of the star, or release them.
 *
 * The stop asks for a wider tree. The photons are kept only if the tree reach
 * is larger than at the star's last coverage stop, carried or released. The
 * tree reach does not depend on where the star sits, so a star that drifts
 * inside a tree that cannot widen releases its photons instead of piling them
 * up or carrying every other pass.
 *
 * @param sp The star.
 * @param feedback_props The #feedback_props.
 * @param tree_reach cell_radiation_tree_reach() of the cell of this pass.
 * @param last_tree_reach feedback_get_star_HII_carry_tree_reach() before the
 * budget of this pass opened.
 * @return The photons released (escaped), 0 if they are kept.
 */
double feedback_carry_star_HII_unspent_photons(
    struct spart *sp, const struct feedback_props *feedback_props,
    const float tree_reach, const float last_tree_reach) {

  if (feedback_props->HII_carry_photons_at_coverage_stop &&
      tree_reach > fabsf(last_tree_reach)) {
    sp->feedback_data.radiation.HII_carry_tree_reach = tree_reach;
    return 0.;
  }

  sp->feedback_data.radiation.HII_carry_tree_reach = -tree_reach;
  return feedback_get_star_ionization_budget_total(sp);
}

/**
 * @brief Ceiling on the interval the photon budget of one star pass is
 * integrated over: #HII_DT_BACK_MAX_INTERVALS nominal cadences.
 *
 * @param feedback_props The #feedback_props.
 * @param dt_enrichment This star's current enrichment timestep.
 * @return The ceiling of the budget interval.
 */
double feedback_get_star_HII_budget_interval_ceiling(
    const struct feedback_props *feedback_props, const double dt_enrichment) {
  return HII_DT_BACK_MAX_INTERVALS *
         feedback_get_star_HII_nominal_interval(feedback_props, dt_enrichment);
}

#endif /* GEAR_SUBGRID_RADIATION_HII */

/**
 * @brief Is this gas particle currently tagged as HII-ionized?
 *
 * Thin dispatch wrapper so callers outside this feedback model (e.g.
 * star_formation/GEAR, sink/GEAR, both of which are selectable
 * independently of the feedback model) can query ionization state without
 * depending on this model being the one actually compiled in: every
 * feedback model provides this function, matching #radiation_is_part_
 * tagged_as_ionized() here for GEAR and unconditionally returning false
 * everywhere else.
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
 * Thin dispatch wrapper, same reasoning as
 * #feedback_is_part_tagged_as_ionized. Only meaningful while that function
 * returns true.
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
 * #feedback_part_data.isrf_moment[ISRF_MOMENT_PE].u. Thin dispatch wrapper,
 * same reasoning as #feedback_is_part_tagged_as_ionized: every feedback model
 * provides this function, returning 0 everywhere except here for GEAR.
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
double feedback_get_part_u_LW_PHOTON(const struct part *p) {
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
 * Dispatch wrapper so callers outside this feedback model (e.g. the GEAR
 * stars I/O converter, which is compiled whenever stars=GEAR regardless of
 * the feedback model) can read this without depending on GEAR feedback
 * being the one actually compiled in.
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
 * Dispatch wrapper so callers outside this feedback model (e.g. the GEAR
 * stars I/O converter, which is compiled whenever stars=GEAR regardless of
 * the feedback model) can read this without depending on GEAR feedback
 * being the one actually compiled in.
 *
 * @param sp The #spart to query.
 * @return Star's current non-ionizing PE-band luminosity.
 */
double feedback_get_star_L_PE(const struct spart *sp) {
  return radiation_get_star_band_luminosity(sp, ISRF_MOMENT_PE);
}

/**
 * @brief Star's current Lyman-Werner-band luminosity, see
 * #feedback_get_star_L_PE.
 *
 * @param sp The #spart to query.
 * @return Star's current Lyman-Werner-band luminosity.
 */
double feedback_get_star_L_LW(const struct spart *sp) {
  return radiation_get_star_band_luminosity(sp, ISRF_MOMENT_LW);
}

/**
 * @brief Star's photospheric effective temperature, see
 * #feedback_get_star_L_PE.
 *
 * @param sp The #spart to query.
 * @return Star's photospheric effective temperature.
 */
float feedback_get_star_teff(const struct spart *sp) {
#ifdef GEAR_SUBGRID_RADIATION
  return sp->feedback_data.radiation.teff;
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
  sp->feedback_data.radiation.HII_carry_tree_reach = 0.f;

  /* No previous pass to average against yet; -1 is the sentinel
     radiation_open_ionizing_photon_budget() checks for. */
  for (int p = 0; p < HII_MAX_ANGULAR_PIXELS; p++) {
    sp->feedback_data.radiation.dot_N_ion_pix_prev[p] = -1.0;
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

  /* The star has nothing useful to do in this loop yet. Order of operations
     for a newly-formed star:
     1. Star formation: age_beg_step < 0, age_end_step = 0.
     2. Stars density/prep/feedback-apply tasks this step: nothing to
        distribute (will_do_feedback = 0 below).
     3. Timestep task: feedback_will_do_feedback() runs the stellar
        evolution, to be distributed starting next step. */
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
 * @brief A sink swallows another: the survivor takes the feedback ledger of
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

  /* radiation_policy is a plain scalar in feedback_props, so it is already
   * restored by the flat block read above. Photoionization, radiation
   * pressure, and the local Lyman-Werner/PE feedback (photoelectric
   * heating / H2 photodissociation, which reads the radiation table's
   * L_PE/L_LW datasets) all consume the radiation table (see
   * stellar_evolution_props_init()); must match feedback_props_init()'s
   * own with_radiation computation exactly, or a restart can restore a
   * feedback_props whose radiation table was never opened even though the
   * original run's was. This is a restart-consistency hazard that must be
   * re-checked whenever this struct's radiation fields change. */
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
  radiation_set_lw_photon_energy_cgs(&feedback->stellar_model.rad,
                                     &feedback->stellar_model);

  /* feedback->band_edge_weight_pe/lw/photon_weight_lw need NO re-derivation
     here, unlike the LW photon energy report above: they are plain
     fields of *feedback, already restored verbatim by the flat
     restart_read_blocks() call at the top of this function. Announcing the
     restored value (not re-deriving it) still lets a restarted run's log be
     checked against its own start-up announcement, confirming the restart
     path preserves this value across a change to the radiation sub-struct. */
  if (engine_rank == 0 && feedback->radiation_policy != 0)
    message(
        "Band-edge weights restored from the restart file: lambda_E(PE)=%.5g, "
        "lambda_E(LW)=%.5g, lambda_N(LW)=%.5g",
        feedback->band_edge_weight_pe, feedback->band_edge_weight_lw,
        feedback->band_edge_photon_weight_lw);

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

/**
 * @brief Radiation timestep bound of a particle: the smaller of the ISRF
 * bound (#radiation_isrf_part_timestep) and the bound of a fresh HII claim
 * (#radiation_hii_claim_part_timestep).
 *
 * Stops the run if the ISRF bound is below TimeIntegration:dt_min.
 *
 * @param p The particle to consider.
 * @param e The #engine.
 * @return The radiation timestep bound (before the cosmology factor), or
 *     FLT_MAX if none applies.
 */
float feedback_radiation_compute_part_timestep(const struct part *restrict p,
                                               const struct engine *e) {
  const float dt_isrf = radiation_isrf_part_timestep(p, e);
  /* Compared to dt_min after the cosmology factor, like the other
   * candidates in get_part_timestep(). */
  const float dt_isrf_scaled = dt_isrf * e->cosmology->time_step_factor;
  if (dt_isrf_scaled < e->dt_min) {
    const char *remedy =
        e->feedback_props->ISRF_packet_light_speed ==
                isrf_packet_light_speed_fixed
            ? "GEARFeedback:ISRF_packet_light_speed=fixed forces "
              "dt_rad = margin*a*h/(f*c) below dt_min for this particle's h. "
              "Lower GEARFeedback:ISRF_packet_light_speed_fraction_of_c "
              "(dt_rad grows as 1/f), use the mode cap, or lower dt_min."
            : "GEARFeedback:ISRF_packet_minimum_hop_speed_km_s forces "
              "dt_rad = a*h/v_min below dt_min for this particle's h. Lower "
              "it (dt_rad grows as 1/v_min), set it to 0, or lower dt_min.";
    error(
        "part (id=%lld) wants an ISRF radiation time-step (%e, %e after "
        "the cosmology factor) below TimeIntegration:dt_min (%e): %s",
        p->id, dt_isrf, dt_isrf_scaled, e->dt_min, remedy);
  }

  return min(dt_isrf, radiation_hii_claim_part_timestep(p, e));
}

/**
 * @brief Finishes the #part gradient calculation, see
 * #radiation_end_gradient_propagation.
 *
 * @param p The particle to act upon.
 * @param e The #engine.
 */
void feedback_end_gradient(struct part *p, const struct engine *e) {
  radiation_end_gradient_propagation(p, e);
}

/**
 * @brief Finishes the #part force calculation, see
 * #radiation_end_force_propagation.
 *
 * @param p The particle to act upon.
 * @param e The #engine.
 */
void feedback_end_force(struct part *p, const struct engine *e) {
  radiation_end_force_propagation(p, e);
}

/**
 * @brief Radiation timestep bound of a particle, see
 * #feedback_radiation_compute_part_timestep.
 *
 * @param p The particle to consider.
 * @param e The #engine.
 * @return The radiation timestep bound (before the cosmology factor), or
 *     FLT_MAX if none applies.
 */
float feedback_compute_part_timestep(const struct part *restrict p,
                                     const struct engine *e) {
  return feedback_radiation_compute_part_timestep(p, e);
}

/**
 * @brief Reset the feedback fields of a gas particle once per step, before
 * the density loop's h-iterations.
 *
 * @param p The particle.
 * @param xp The extended data of the particle.
 * @param e The #engine.
 */
void feedback_reset_part(struct part *p, struct xpart *xp,
                         const struct engine *e) {
  radiation_snapshot_part_propagation(p, xp, e);
  radiation_reset_part_ISRF_illumination_tag(p, e);
  radiation_clear_part_claimed_since_drift(p);
}

/**
 * @brief First-init of a #part's feedback state, see
 * #radiation_first_init_part.
 *
 * Also sets the mu_eligibility and neutral_H_frac caches to the -1 sentinel:
 * 0 is a physical value of both, so it cannot mean "not yet primed". Before
 * the owner's first cooling call, a foreign copy would otherwise be priced
 * at almost zero photons. feedback_part_can_be_ionized() excludes a foreign
 * copy that still holds the sentinel.
 *
 * @param p The #part to initialise.
 */
void feedback_first_init_part(struct part *restrict p) {
  radiation_first_init_part(p);
  radiation_clear_part_claimed_since_drift(p);
#if defined(WITH_MPI) && defined(GEAR_SUBGRID_RADIATION_HII)
  p->feedback_data.mu_eligibility = -1.f;
#endif
#ifdef GEAR_COOLING
  p->feedback_data.neutral_H_frac = -1.f;
#endif
}
