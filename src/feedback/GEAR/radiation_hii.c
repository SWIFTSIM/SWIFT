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

/**
 * @file src/feedback/GEAR/radiation_hii.c
 * @brief Star and gas side of the HII regions: the ionizing photon budget of a
 * star, the claim and the upkeep of an ionized gas particle, and the per-star
 * accessors of the rebuild schedule. Compiled only with the HII regions.
 */

/* Config parameters. */
#include <config.h>

/* Include header */
#include "feedback_common.h"

/* Local headers. */
#include "cooling.h"
#include "cosmology.h"
#include "engine.h"
#include "hydro_properties.h"
#include "kernel_hydro.h"
#include "minmax.h"
#include "part.h"
#include "radiation.h"
#include "random.h"
#include "runner_radiation_feedback.h"
#include "timestep_sync_part.h"
#include "units.h"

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
double feedback_get_star_ionization_rate(const struct spart *sp, int pixel) {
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
double feedback_get_star_ionization_budget(const struct spart *sp, int pixel) {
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
double feedback_get_star_ionization_budget_max(const struct spart *sp) {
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
double feedback_get_star_ionization_budget_total(const struct spart *sp) {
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
float feedback_get_eligibility_temperature(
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
  /* Report the claim to pj's owner for the merge tiebreak, only for a foreign
     copy (xpj == NULL, see feedback_get_eligibility_temperature). On a local
     part, claimed_this_pass would latch at 1 and echo a phantom claim each time
     the xv/rho/gradient channels re-send the part to its foreign mirrors. */
  if (xpj == NULL) {
    pj->feedback_data.r2 = r2;
#ifdef SWIFT_DEBUG_CHECKS
    pj->feedback_data.cost =
        min(cost, feedback_get_star_ionization_budget(si, pixel));
#endif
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
 * Recombinations must be replaced continuously, so held gas costs photons on
 * every pass. Without this charge the ionized volume would grow with the number
 * of passes.
 *
 * Once a pixel is spent, its remaining gas is not renewed and cooling expires
 * those tags. A renewal paid in part succeeds with probability paid / owed. The
 * caller goes in ascending (r2, id) order, so a shortfall drops the outermost
 * gas first, whatever the order of the cell traversal.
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
double feedback_iact_HII_maintain_ionized_part(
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
    /* Renew in place so the tag's other fields do not stay frozen at the first
       claim. No timestep_sync_part(), unlike a fresh claim: waking every held
       particle each pass would drag the region to the shortest time bin. The
       gas particle's next cooling task checks expiry, so recession can lag by
       up to one of its timesteps. */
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
#ifdef SWIFT_DEBUG_CHECKS
    pj->feedback_data.cost = charged;
#endif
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
int feedback_iact_HII_ionization(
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

  /* Cost: the hydrogen still neutral (the gas may be partly ionized already),
     plus a recombination reserve over the elapsed interval. The reserve makes
     the region growth implicit, dS = (Q-S)*dt/(t_rec+dt), which stays stable
     for dt >> t_rec. */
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
 * (#RADIATION_HII_BUDGET_LOOKBACK_MAX_INTERVALS), a backstop for a star pinned
 * below its own cadence. The issued age already stops gas-free passes from
 * banking photons.
 *
 * @param feedback_props The #feedback_props.
 * @param dt_enrichment This star's current enrichment timestep, the stand-in
 * cadence in "rebuild every step" mode.
 * @return The HII rebuild cadence currently in force for this star.
 */
double feedback_get_star_HII_nominal_interval(
    const struct feedback_props *feedback_props, const double dt_enrichment) {

  const double floor_interval = (double)feedback_props->HII_rebuild_floor_time;

  if (!radiation_hii_rebuilds_every_step(feedback_props->HII_rebuild_time))
    return (double)feedback_props->HII_rebuild_time;

  /* A star that rebuilds at every step has its own time-step as the
     cadence. */
  return max(dt_enrichment, floor_interval);
}

/**
 * @brief Open the ionizing photon budget of a star, see
 * radiation_open_ionizing_photon_budget().
 *
 * @param sp The star.
 * @param dt_back Interval whose photons this pass issues.
 */
void feedback_open_star_ionizing_photon_budget(struct spart *sp,
                                               double dt_back) {
  radiation_open_ionizing_photon_budget(sp, dt_back);
}

/**
 * @brief Resynchronise the ionizing photon rate cache of a star, see
 * radiation_resync_ionizing_photon_rate_cache().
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
 * @brief Tree reach of the last coverage stop of this star, 0 if none.
 *
 * @param sp The star.
 */
float feedback_get_star_HII_coverage_stop_tree_reach(const struct spart *sp) {
  return sp->feedback_data.radiation.HII_coverage_stop_tree_reach;
}

/**
 * @brief Does this star hold unspent photons for its next HII pass?
 *
 * @param sp The star.
 * @return 1 if the star holds unspent photons, 0 otherwise.
 */
int feedback_get_star_HII_photons_carried(const struct spart *sp) {
  return sp->feedback_data.radiation.HII_photons_carried;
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
 * @return The photons released (escaped), 0 if they are kept.
 */
double feedback_carry_star_HII_unspent_photons(
    struct spart *sp, const struct feedback_props *feedback_props,
    const float tree_reach) {

  const int carried =
      feedback_props->HII_carry_photons_at_coverage_stop &&
      tree_reach > sp->feedback_data.radiation.HII_coverage_stop_tree_reach;

  sp->feedback_data.radiation.HII_coverage_stop_tree_reach = tree_reach;
  sp->feedback_data.radiation.HII_photons_carried = carried;

  return carried ? 0. : feedback_get_star_ionization_budget_total(sp);
}

/**
 * @brief Ceiling on the interval the photon budget of one star pass is
 * integrated over: #RADIATION_HII_BUDGET_LOOKBACK_MAX_INTERVALS nominal
 * cadences.
 *
 * @param feedback_props The #feedback_props.
 * @param dt_enrichment This star's current enrichment timestep.
 * @return The ceiling of the budget interval.
 */
double feedback_get_star_HII_budget_interval_ceiling(
    const struct feedback_props *feedback_props, const double dt_enrichment) {
  return RADIATION_HII_BUDGET_LOOKBACK_MAX_INTERVALS *
         feedback_get_star_HII_nominal_interval(feedback_props, dt_enrichment);
}

/**
 * @brief Interval the gas tags of one star pass must cover, see
 * #radiation_hii_tag_interval.
 *
 * @param feedback_props The #feedback_props.
 * @param cosmo The current cosmological model.
 * @param time_base The time base.
 * @param dt_gap Time since the star's last pass, or the first-pass floor.
 * @param dt_ceiling Ceiling of the budget interval.
 */
double feedback_get_star_HII_tag_interval(
    const struct feedback_props *feedback_props, const struct cosmology *cosmo,
    const double time_base, const double dt_gap, const double dt_ceiling) {
  const double rebuild_interval = radiation_hii_rebuild_interval(
      feedback_props->HII_rebuild_time, cosmo->time_step_factor, time_base);
  return radiation_hii_tag_interval(dt_gap, rebuild_interval, dt_ceiling);
}
