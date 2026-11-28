/*******************************************************************************
 * This file is part of SWIFT.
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

/* Config parameters. */
#include <config.h>

/* Local headers. */
#include "statistics.h"
#include "swift.h"

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <string.h>

/**
 * Check the kinetic energy of the statistics at a scale factor different from
 * 1, for each particle type on its own.
 *
 * The internal velocity is v_full = a^2 dx/dt and the peculiar velocity is
 * a dx/dt = v_full / a, so E_kin = 0.5 m |v_full|^2 / a^2. All accelerations
 * are zero, so the velocity drift of the i/o converters does not contribute.
 */

#define NUM_TYPES 5

static const char *type_name[NUM_TYPES] = {"part", "spart", "sink", "bpart",
                                           "gpart"};

int main(int argc, char *argv[]) {

  const double a = 0.25;
  const float mass = 3.f;
  const float v_full[3] = {1.f, -2.f, 0.5f};
  const double v2 =
      v_full[0] * v_full[0] + v_full[1] * v_full[1] + v_full[2] * v_full[2];
  const double E_kin_expected = 0.5 * mass * v2 / (a * a);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.a = a;
  cosmo.a_inv = 1. / a;

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));

  /* No engine policy: the converters then use time_base for the velocity
     drift, which is zero here. */
  static struct engine e;
  bzero(&e, sizeof(struct engine));
  e.cosmology = &cosmo;
  e.physical_constants = &phys_const;
  threadpool_init(&e.threadpool, 1);

  static struct part p;
  static struct xpart xp;
  static struct spart sp;
  static struct sink sink;
  static struct bpart bp;
  static struct gpart gp;
  bzero(&p, sizeof(struct part));
  bzero(&xp, sizeof(struct xpart));
  bzero(&sp, sizeof(struct spart));
  bzero(&sink, sizeof(struct sink));
  bzero(&bp, sizeof(struct bpart));
  bzero(&gp, sizeof(struct gpart));

  p.time_bin = 1;
  sp.time_bin = 1;
  sink.time_bin = 1;
  bp.time_bin = 1;
  gp.time_bin = 1;

#if defined(GIZMO_MFV_SPH) || defined(GIZMO_MFM_SPH)
  p.conserved.mass = mass;
  for (int i = 0; i < 3; i++) p.fluid_v[i] = v_full[i];
#else
  hydro_set_mass(&p, mass);
#endif
  sp.mass = mass;
  sink.mass = mass;
  bp.mass = mass;
  gp.mass = mass;
  for (int i = 0; i < 3; i++) {
    xp.v_full[i] = v_full[i];
    gp.v_full[i] = v_full[i];
  }

  /* The stars, sinks and black holes read their velocity from this gpart */
  sp.gpart = &gp;
  sink.gpart = &gp;
  bp.gpart = &gp;

  int num_fail = 0;
  for (int type = 0; type < NUM_TYPES; type++) {

    static struct space s;
    bzero(&s, sizeof(struct space));
    s.e = &e;
    e.s = &s;

    switch (type) {
      case 0:
        s.parts = &p;
        s.xparts = &xp;
        s.nr_parts = 1;
        break;
      case 1:
        s.sparts = &sp;
        s.nr_sparts = 1;
        break;
      case 2:
        s.sinks = &sink;
        s.nr_sinks = 1;
        break;
      case 3:
        s.bparts = &bp;
        s.nr_bparts = 1;
        break;
      default:
        s.gparts = &gp;
        s.nr_gparts = 1;
        break;
    }

    /* Only the gpart-only case may count the gpart as a particle */
    gp.type = (type == 4) ? swift_type_dark_matter : swift_type_stars;

    struct statistics stats;
    stats_init(&stats);
    stats_collect(&s, &stats);

    const int ok = fabs(stats.E_kin - E_kin_expected) < 1e-5 * E_kin_expected;
    if (!ok) num_fail++;

    message("%-5s: E_kin = %.6e expected = %.6e ratio = %.6f %s",
            type_name[type], stats.E_kin, E_kin_expected,
            stats.E_kin / E_kin_expected, ok ? "OK" : "FAIL");
  }

  threadpool_clean(&e.threadpool);

  if (num_fail > 0)
    error("Wrong kinetic energy for %d particle type(s).", num_fail);

  message("All particle types give the physical kinetic energy.");
  return 0;
}
