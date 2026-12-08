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
#ifndef SWIFT_FEEDBACK_GEAR_COMMON_H
#define SWIFT_FEEDBACK_GEAR_COMMON_H

/* We need to explicitly point to the src/ file to ensure the correct file is
   included for each feedback */
#include "../../feedback_properties.h"
#include "cooling.h"
#include "hydro_properties.h"
#include "part.h"
#include "units.h"

/**
 * @file src/feedback/GEAR/feedback_common.h
 * @brief Header file with common functions for GEAR and GEAR-mechanical
 * feedback modules.
 */

void feedback_get_spart_timestep_limits(
    const struct spart *sp, const struct feedback_props *feedback_props,
    const struct phys_const *phys_const, const struct cosmology *cosmo,
    const double time_base, const double star_age, double *age_first_SN,
    double *age_last_SN, int *with_winds, float *dt_event, float *dt_HII);

void feedback_will_do_feedback(
    struct spart *sp, const struct feedback_props *feedback_props,
    const int with_cosmology, const struct cosmology *cosmo, const double time,
    const struct unit_system *us, const struct phys_const *phys_const,
    const integertime_t ti_current, const double time_base,
    const timebin_t old_time_bin);

void compute_time(const struct spart *sp, const int with_cosmology,
                  const struct cosmology *cosmo, double *star_age_beg_of_step,
                  double *dt_enrichment, integertime_t *ti_begin_star,
                  const integertime_t ti_current, const double time_base,
                  const double time, const timebin_t old_time_bin);

double compute_star_age_end_of_step(const struct spart *sp,
                                    const int with_cosmology,
                                    const struct cosmology *cosmo,
                                    const double time);

double feedback_get_enrichment_timestep(const struct spart *sp,
                                        const int with_cosmology,
                                        const struct cosmology *cosmo,
                                        const double time,
                                        const double dt_star);

#ifdef GEAR_SUBGRID_RADIATION_HII
/**
 * @brief Can an ionization tag expire, so held gas needs its upkeep charged?
 *
 * False in the test build where tagged gas never cools
 * (IONIZATION_FEEDBACK_DEBUG_NO_COOLING): tags are then permanent.
 *
 * @return True if tags expire.
 */
__attribute__((always_inline)) INLINE static int feedback_HII_tags_expire(
    void) {
#ifdef IONIZATION_FEEDBACK_DEBUG_NO_COOLING
  return 0;
#else
  return 1;
#endif
}

void feedback_will_do_HII_ionization(
    struct spart *sp, const struct feedback_props *feedback_props,
    const struct cosmology *cosmo, const double star_age_beg_step,
    const double star_age_end_step, const integertime_t ti_current,
    const double time_base);
int feedback_is_HII_ionization_active(const struct spart *sp,
                                      const struct engine *e);
double feedback_get_star_ionization_rate(const struct spart *sp, int pixel);
double feedback_get_star_ionization_budget(const struct spart *sp, int pixel);
double feedback_get_star_ionization_budget_max(const struct spart *sp);
double feedback_get_star_ionization_budget_total(const struct spart *sp);
float feedback_get_eligibility_temperature(
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling, const struct part *p,
    const struct xpart *xp);
char feedback_part_can_be_ionized(const struct part *p, const struct xpart *xp,
                                  const struct engine *e);
int feedback_iact_HII_ionization(
    struct spart *restrict si, struct part *restrict pj,
    struct xpart *restrict xpj, float r2, int pixel,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling,
    const struct feedback_props *feedback_props, const integertime_t ti_begin,
    const double time, const double dt_back, const double dt_tag);

double feedback_iact_HII_maintain_ionized_part(
    struct spart *restrict si, struct part *restrict pj,
    struct xpart *restrict xpj, float r2, int pixel,
    const struct phys_const *phys_const, const struct hydro_props *hydro_props,
    const struct unit_system *us, const struct cosmology *cosmo,
    const struct cooling_function_data *cooling, const integertime_t ti_begin,
    const double time, const double dt_back, const double dt_tag);

int feedback_get_star_HII_pixel_count(const struct spart *sp);
int feedback_get_HII_random_cone_frame(
    const struct feedback_props *feedback_props);
int feedback_get_HII_cone_frame_redraw_period(
    const struct feedback_props *feedback_props);
int64_t feedback_count_star_HII_pass(struct spart *sp);
double feedback_get_star_HII_last_rebuild(const struct spart *sp);
double feedback_get_star_HII_nominal_interval(
    const struct feedback_props *feedback_props, const double dt_enrichment);
double feedback_get_star_HII_budget_interval_ceiling(
    const struct feedback_props *feedback_props, const double dt_enrichment);
double feedback_get_star_HII_tag_interval(
    const struct feedback_props *feedback_props, const struct cosmology *cosmo,
    const double time_base, const double dt_gap, const double dt_ceiling);
void feedback_open_star_ionizing_photon_budget(struct spart *sp,
                                               double dt_back);
void feedback_resync_star_ionizing_photon_rate_cache(struct spart *sp);
void feedback_reset_star_HII_mass(struct spart *sp);
float feedback_get_star_HII_carry_tree_reach(const struct spart *sp);
double feedback_carry_star_HII_unspent_photons(
    struct spart *sp, const struct feedback_props *feedback_props,
    const float tree_reach, const float last_tree_reach);
void feedback_set_star_HII_last_rebuild(struct spart *sp,
                                        double star_age_beg_step);
double feedback_get_star_HII_last_attempt(const struct spart *sp);
void feedback_set_star_HII_last_attempt(struct spart *sp,
                                        double star_age_beg_step);
double feedback_get_star_HII_photons_issued_age(const struct spart *sp);
void feedback_set_star_HII_photons_issued_age(struct spart *sp,
                                              double star_age);
double feedback_get_star_HII_issue_until_age(double issued_age, double star_age,
                                             double dt_floor, int is_emitting);
#else
/* Without the part: the star carries no HII state. */
__attribute__((always_inline)) INLINE static void
feedback_will_do_HII_ionization(struct spart *sp,
                                const struct feedback_props *feedback_props,
                                const struct cosmology *cosmo,
                                const double star_age_beg_step,
                                const double star_age_end_step,
                                const integertime_t ti_current,
                                const double time_base) {}
__attribute__((always_inline)) INLINE static double
feedback_get_star_HII_last_rebuild(const struct spart *sp) {
  return 0.;
}
#endif /* GEAR_SUBGRID_RADIATION_HII */

char feedback_is_part_tagged_as_ionized(const struct part *p,
                                        const struct xpart *xp);
long long feedback_get_part_ionized_star_id(const struct part *p,
                                            const struct xpart *xp);
float feedback_get_star_HII_mass(const struct spart *sp);
double feedback_get_star_L_PE(const struct spart *sp);
double feedback_get_star_L_LW(const struct spart *sp);
float feedback_get_star_teff(const struct spart *sp);
#ifdef GEAR_SUBGRID_RADIATION_ISRF
double feedback_get_part_u_PE(const struct part *p);
double feedback_get_part_u_LW(const struct part *p);
double feedback_get_part_u_LW_PHOTON(const struct part *p);
double feedback_get_part_u_LW_dissociating(const struct part *p);
double feedback_get_part_LW_line_transmission(const struct part *p);
#endif /* GEAR_SUBGRID_RADIATION_ISRF */

void feedback_init_after_star_formation(
    struct spart *sp, const struct feedback_props *feedback_props,
    enum stellar_type star_type);

void feedback_first_init_spart(struct spart *sp,
                               const struct feedback_props *feedback_props);

float feedback_get_comoving_gas_density_at_star(const struct spart *sp);

float feedback_radiation_compute_part_timestep(const struct part *restrict p,
                                               const struct engine *e);

void feedback_end_gradient(struct part *p, const struct engine *e);
void feedback_end_force(struct part *p, const struct engine *e);
float feedback_compute_part_timestep(const struct part *restrict p,
                                     const struct engine *e);
void feedback_reset_part(struct part *p, struct xpart *xp,
                         const struct engine *e);
void feedback_first_init_part(struct part *restrict p);

void feedback_book_removed_gas_to_spart(const struct part *p, struct spart *sp);
void feedback_book_removed_gas_to_sink(const struct part *p, struct sink *s);
void feedback_book_sink_merger(struct sink *si, const struct sink *sj);
void feedback_book_removed_gas_left_box(const struct part *p);
void feedback_book_star_left_box(const struct spart *sp);
void feedback_book_sink_left_box(const struct sink *s);
void feedback_book_removed_gas_swallowed_by_black_hole(const struct part *p);
void feedback_first_init_sink(struct sink *s);

void feedback_struct_dump(const struct feedback_props *feedback, FILE *stream);
void feedback_struct_restore(struct feedback_props *feedback, FILE *stream,
                             const struct unit_system *us,
                             const struct phys_const *phys_const);
void feedback_clean(struct feedback_props *feedback);

#endif /* SWIFT_FEEDBACK_GEAR_COMMON_H */
