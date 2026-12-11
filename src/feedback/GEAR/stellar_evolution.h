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
#ifndef SWIFT_STELLAR_EVOLUTION_GEAR_H
#define SWIFT_STELLAR_EVOLUTION_GEAR_H

#include "hdf5_functions.h"
#include "initial_mass_function.h"
#include "lifetime.h"
#include "random.h"
#include "stellar_evolution_struct.h"
#include "supernovae_ia.h"
#include "supernovae_ii.h"

#include <math.h>
#include <stddef.h>

/**
 * @brief Scheme used to pick a single representative upper-mass bound for a
 * continuous-emission feedback channel (radiation, radiation pressure,
 * stellar winds, ...) over one timestep's mass window.
 *
 * A population particle's mass window this step is (m_end_step, m_beg_step],
 * with m_end_step <= m_beg_step: stars above m_beg_step were already dead
 * before the step began, stars in the window die sometime during the step,
 * and stars at or below m_end_step survive the whole step. A continuous
 * channel needs one representative mass to integrate/query up to; the two
 * extremes each bias the result in opposite directions (see
 * stellar_evolution_get_continuous_feedback_mass_sup()'s doxygen).
 */
enum stellar_evolution_mass_sup_scheme {
  mass_sup_scheme_beg_step,     /* overestimate: m_beg_step */
  mass_sup_scheme_end_step,     /* underestimate: m_end_step, today's default */
  mass_sup_scheme_midpoint,     /* (m_beg_step + m_end_step) / 2 */
  mass_sup_scheme_imf_weighted, /* IMF-number-weighted mean over the window */
};

/**
 * Compile-time default scheme for
 * stellar_evolution_get_continuous_feedback_mass_sup(), overridable at
 * configure time, e.g.
 * CFLAGS+="-DSTELLAR_EVOLUTION_CONTINUOUS_MASS_SUP_SCHEME=mass_sup_scheme_midpoint"
 * ./configure
 *
 * mass_sup_scheme_end_step is the default: it matches this branch's
 * validated behaviour. The other schemes are not yet used in production.
 */
#ifndef STELLAR_EVOLUTION_CONTINUOUS_MASS_SUP_SCHEME
#define STELLAR_EVOLUTION_CONTINUOUS_MASS_SUP_SCHEME mass_sup_scheme_end_step
#endif

/*! Floor applied to the absolute metal mass fraction before log10() in the
    Data/SW lookup, so a metal-free star does not give log10(0). */
#define STELLAR_WIND_LOG_FLOOR 1e-300

float stellar_evolution_get_continuous_feedback_mass_sup(
    const struct stellar_model *sm, float m_end_step, float m_beg_step,
    enum stellar_evolution_mass_sup_scheme scheme);

void stellar_model_print(const struct stellar_model *sm);
int stellar_evolution_compute_integer_number_supernovae(
    struct spart *restrict sp, float number_supernovae_f,
    const integertime_t ti_begin, enum random_number_type random_type);

void stellar_evolution_compute_continuous_feedback_properties(
    struct spart *restrict sp, const struct stellar_model *sm,
    const struct phys_const *phys_const, const float log_m_beg_step,
    const float log_m_end_step, const float m_beg_step, const float m_end_step,
    const float m_init, const float number_snia_f, const float number_snii_f);
void stellar_evolution_compute_discrete_feedback_properties(
    struct spart *restrict sp, const struct stellar_model *sm,
    const struct phys_const *phys_const, const float m_beg_step,
    const float m_end_step, const float m_init, const int number_snia,
    const int number_snii);

void stellar_evolution_evolve_individual_star(
    struct spart *restrict sp, const struct stellar_model *sm,
    const int with_cosmology, const struct cosmology *cosmo, const double time,
    const struct unit_system *us, const struct phys_const *phys_const,
    const char with_stellar_wind_feedback, const integertime_t ti_begin,
    const double star_age_beg_step, const double dt);

void stellar_evolution_evolve_spart(
    struct spart *restrict sp, const struct stellar_model *sm,
    const int with_cosmology, const struct cosmology *cosmo, const double time,
    const struct unit_system *us, const struct phys_const *phys_const,
    const char with_stellar_wind_feedback, const integertime_t ti_begin,
    const double star_age_beg_step, const double dt);

const char *stellar_evolution_get_element_name(const struct stellar_model *sm,
                                               int i);
int stellar_evolution_get_element_index(const struct stellar_model *sm,
                                        const char *element_name);
float stellar_evolution_get_solar_abundance(const struct stellar_model *sm,
                                            const char *element_name);
void stellar_evolution_read_elements(struct stellar_model *sm,
                                     struct swift_params *params);
void stellar_evolution_read_solar_abundances(struct stellar_model *sm,
                                             struct swift_params *params);
void stellar_evolution_props_init(struct stellar_model *sm,
                                  const struct phys_const *phys_const,
                                  const struct unit_system *us,
                                  struct swift_params *params,
                                  const struct cosmology *cosmo,
                                  const char with_stellar_wind_feedback,
                                  const char with_radiation);

float stellar_evolution_compute_initial_mass(
    const struct spart *restrict sp, const struct stellar_model *sm,
    const struct phys_const *phys_consts);

void stellar_evolution_compute_SN_feedback_individual_star(
    struct spart *restrict sp, const struct stellar_model *sm,
    const int with_cosmology, const struct cosmology *cosmo, const double time,
    const struct unit_system *us, const struct phys_const *phys_const,
    const integertime_t ti_begin, const double star_age_beg_step,
    const double dt);

void stellar_evolution_compute_SN_feedback_spart(
    struct spart *restrict sp, const struct stellar_model *sm,
    const int with_cosmology, const struct cosmology *cosmo, const double time,
    const struct unit_system *us, const struct phys_const *phys_const,
    const integertime_t ti_begin, const double star_age_beg_step,
    const double dt);

void stellar_evolution_compute_radiation_and_winds_individual_star(
    struct spart *restrict sp, const struct stellar_model *sm,
    const struct cosmology *cosmo, const struct unit_system *us,
    const struct phys_const *phys_const, const char with_stellar_winds,
    const integertime_t ti_begin, const double star_age_beg_step,
    const double dt);

void stellar_evolution_compute_radiation_and_winds_spart(
    struct spart *restrict sp, const struct stellar_model *sm,
    const struct cosmology *cosmo, const struct unit_system *us,
    const struct phys_const *phys_const, const char with_stellar_winds,
    const integertime_t ti_begin, const double star_age_beg_step,
    const double dt);

void stellar_evolution_compute_radiation_at_birth(
    struct spart *restrict sp, const struct stellar_model *sm,
    const struct unit_system *us, const struct phys_const *phys_const);

void stellar_evolution_compute_wind_properties(
    struct spart *restrict sp, const struct stellar_model *sm,
    const struct unit_system *us, const struct phys_const *phys_const,
    const float dt_myr, const float m_beg_step, const float m_end_step,
    const float m_init);
void stellar_evolution_zero_pointers(struct stellar_model sm);
void stellar_evolution_dump(const struct stellar_model *sm, FILE *stream);
void stellar_evolution_restore(struct stellar_model *sm, FILE *stream,
                               const char with_stellar_wind_feedback,
                               const char with_radiation,
                               const struct unit_system *us,
                               const struct phys_const *phys_const);
void stellar_evolution_clean(struct stellar_model *sm);

#endif  // SWIFT_STELLAR_EVOLUTION_GEAR_H
