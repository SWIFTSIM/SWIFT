################################################################################
# This file is part of SWIFT.
# Copyright (c) 2026 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
################################################################################
"""
Compare the simulated growth of the HII region radius against the STARBENCH
semi-empirical D-type expansion formula (Bisbas et al. 2015, MNRAS 453, 1324,
arXiv:1507.05621), Eqns 8, 12, 28 and 29.

Unlike the classical Spitzer (1978) solution used by
stromgren_analytic_check.py, STARBENCH is a numerically-integrated blend of
two ODEs, tuned against 12 independent radiation-hydrodynamics codes to
agree with high-resolution simulations to <~2%:

  Eqn 8  (Raga-I):  the exact pressure-driven thin-shell ODE (Spitzer's
                     closed-form solution is what you get by dropping the
                     small mu_i*T_o/(mu_o*T_i) term from this).
  Eqn 12 (Raga-II): Hosokawa & Inutsuka (2006)'s shell-inertia solution as
                     printed in the paper. It is not the exact first integral
                     of Eqn 11 (that has -c_o^2 where Eqn 12 has -c_o^2/2, and
                     stalls near 2.80 pc for the paper's inputs; Eqn 12 stalls
                     at 4.452 pc). The paper's text names Eqn 11, but its
                     figures and Table 4 follow Eqn 12, so this check does too.
                     The curve starts at R_St and stops at the stagnation
                     radius R_STAG, where its square root reaches 0.
  Eqn 28: R_SB = R_II + f_SB * (R_I - R_II)
  Eqn 29: f_SB = 1 - 0.733 * exp(-t / 1 Myr)

This is the STARBENCH paper's own late-phase test density and source
(rho_o=5.21e-21 g/cm3, Q_H=1e49/s). The comparison is evaluated at the
ionized and neutral temperatures this run actually holds, not at the papers'
flat T_i=1e4 K and T_o=1e3 K: T_i is measured from the tagged gas and T_o from
the never-tagged gas before the wave of the shell reaches it
(--T-ionized-K and --T-neutral-K override them). See this example's README
for the parameter derivation and why Z=0 (not the Z/Zsun~0.231 workaround
used elsewhere in this project) is the right choice here.

Two r_hii conventions are reported, because the photon-count budget can
genuinely recede a region and the two then diverge:

  ever-tagged extent: the current position of every gas particle the star
    has *ever* tagged (HIIStarIDs) -- a historical-extent measure. The
    right front proxy for the default flag-and-floor scheme, where the
    dense swept shell keeps its ownership stamp after tag expiry.
  instantaneous front: the star's own current HIIRegionRadii (h_hii),
    per snapshot -- the distance the budget maintains *right now*. The
    right measure for rate-coupled (HII_couple_ionization_rate) runs,
    where it coincides with the actual x_HII front; the ever-tagged
    extent instead freezes at the historical maximum when the region
    recedes.

The PASS/FAIL verdict is attached to each line separately; when the two
conventions diverge by more than 10% the region receded and the
scheme-appropriate line is the meaningful one (see above).

The ever-tagged extent itself is outlier-rejected, not the max, of
ever-tagged gas radii: HIIStarIDs is a one-way stamp (never cleared on tag
expiry), so a single particle that lapsed early and advected outward for
several Myr can inflate a plain max() by double digits percent.
robust_ever_tagged_radius() rejects such a particle only when it is
detached from the population both radially and in its own direction, which
leaves a smooth shell edge exact and keeps a genuinely anisotropic front
(a leading HEALPix cone at HII_angular_nside > 0, a breakout finger)
intact. The true max is still reported as a secondary diagnostic.

Composition is treated the same way as T_i. These solutions are
parameterised by n_H, T_i, T_o, Q_H and the mean molecular weights, none of
which is tied to the source papers' own setup, so the curves are evaluated
at the run's OWN measured mu_i and mu_o rather than at the papers'
pure-hydrogen convention (mu_i=0.5, mu_o=1), which this run does not have:
it carries helium and Grackle sets the ionization state. Both values are
printed with their source. See resolve_composition().

Scope and limits: Spitzer over-predicts the late-time radius, which is why STARBENCH exists. The front
oscillates at this metallicity, so run-to-run and phase differences of several percent at t=3 Myr are expected.
HII_rebuild_time_Myr must stay at or below the value of params.yml: too coarse a cadence updates the ionization
state less often than the hydrodynamic response of the swept shell needs, and the front growth diverges from the
analytic solution.

Usage:
    python3 starbench_analytic_check.py [-s snap/snapshot] [-o out.png]
"""

import argparse
import glob
import os
import re
import sys
from typing import List, Optional, Sequence, Tuple

import h5py
import numpy as np
from astropy import constants as const
from astropy import units as u
from scipy.integrate import solve_ivp

try:
    import swiftsimio as sw
except ImportError:
    sw = None

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from hydrogen_mass_fraction import read_hydrogen_mass_fraction
from radiation_table_reader import ionizing_photon_rate, load_radiation_table


def alpha_b_hui_gnedin(T):
    """Case-B recombination coefficient (Hui & Gnedin 1997, MNRAS 292, 27,
    Appendix A), the same fit used in
    radiation_get_case_b_recombination_coefficient_cgs
    (src/feedback/GEAR/radiation.c). Copied verbatim from
    stromgren_analytic_check.py."""
    lam = 315614.0 / T.to(u.K).value
    return (
        2.753e-14 * lam**1.5 / (1.0 + (lam / 2.740) ** 0.407) ** 2.242 * u.cm**3 / u.s
    )


# -----------------------------------------------------------------------------
# STARBENCH semi-empirical formula (Bisbas et al. 2015)
# -----------------------------------------------------------------------------
def stagnation_radius_pc(R_St_pc: float, c_i_km_s: float, c_o_km_s: float) -> float:
    """Return the stagnation radius of Eqn 12, R_STAG = R_St (8/3)^(2/3) (c_i/c_o)^(4/3).

    @param R_St_pc Initial Stromgren radius (pc).
    @param c_i_km_s, c_o_km_s Ionized/neutral isothermal sound speeds (km/s).
    @return R_STAG (pc).
    """
    return R_St_pc * (8.0 / 3.0) ** (2.0 / 3.0) * (c_i_km_s / c_o_km_s) ** (4.0 / 3.0)


def starbench_curve(t_myr, R_St_pc, c_i_km_s, c_o_km_s, mu_i, mu_o, T_i_K, T_o_K):
    """Solve Eqns 8 and 12 numerically and blend via Eqns 28-29.

    mu_i and mu_o are the ionized and neutral mean molecular weights the
    curve is evaluated at, and must be the same ones c_i_km_s and c_o_km_s
    were computed from: Eqn 8's second term is (mu_i T_o)/(mu_o T_i), i.e.
    (c_o/c_i)^2, so mixing conventions between the two silently changes the
    equation. The papers assume pure hydrogen (mu_i = 0.5, mu_o = 1); these
    checks pass the run's own measured composition instead, see
    resolve_composition().

    @param t_myr Array of times (Myr) to evaluate at, within [0, inf).
    @param R_St_pc Initial Stromgren radius (pc).
    @param c_i_km_s, c_o_km_s Ionized/neutral isothermal sound speeds (km/s).
    @param mu_i, mu_o Ionized/neutral mean molecular weights.
    @param T_i_K, T_o_K Ionized/neutral temperatures (K).
    @return (R_I, R_II, R_SB) arrays in pc, same shape as t_myr.
    """
    pc_to_km = 3.0857e13
    Myr_to_s = 3.15576e13
    c_i = c_i_km_s * Myr_to_s / pc_to_km  # pc / Myr

    def rhs_raga1(t, y):
        R = y[0]
        ratio = (R_St_pc / R) ** 0.75
        term2 = (mu_i * T_o_K) / (mu_o * T_i_K) * (R_St_pc / R) ** (-0.75)
        return [c_i * (ratio - term2)]

    outside_pressure = 0.5 * (mu_i * T_o_K) / (mu_o * T_i_K)

    def rhs_raga2(t, y):
        # The square root is clamped at 0: the shell stops at R_STAG instead
        # of the argument turning negative.
        radicand = 4.0 / 3.0 * (R_St_pc / y[0]) ** 1.5 - outside_pressure
        return [c_i * np.sqrt(max(radicand, 0.0))]

    t_span = [0.0, t_myr.max()]

    sol1 = solve_ivp(rhs_raga1, t_span, [R_St_pc], t_eval=t_myr, rtol=1e-10, atol=1e-12)
    if sol1.status != 0:
        raise RuntimeError(f"Raga-I (Eqn 8) integration failed: {sol1.message}")

    sol2 = solve_ivp(
        rhs_raga2,
        t_span,
        [R_St_pc],
        t_eval=t_myr,
        rtol=1e-10,
        atol=1e-12,
        max_step=1e-3,
    )
    if sol2.status != 0:
        raise RuntimeError(f"Raga-II (Eqn 12) integration failed: {sol2.message}")

    R_I = sol1.y[0]
    R_II = np.minimum(sol2.y[0], stagnation_radius_pc(R_St_pc, c_i_km_s, c_o_km_s))
    f_SB = 1.0 - 0.733 * np.exp(-t_myr / 1.0)  # Eqn 29
    R_SB = R_II + f_SB * (R_I - R_II)  # Eqn 28
    return R_I, R_II, R_SB


# -----------------------------------------------------------------------------
# Robust ever-tagged front radius. This block is duplicated verbatim in
# StromgrenSphere/stromgren_analytic_check.py,
# Starbench/starbench_analytic_check.py,
# Hu2017/hu_smith_analytic_check.py and
# StromgrenSphereCosmo/cosmo_stromgren_analytic_check.py. The examples share
# no import path, so the four copies are kept identical by hand -- change one,
# change all four.
# -----------------------------------------------------------------------------

# A candidate is radially detached only if the gap down to the next-lower
# ever-tagged distance exceeds this many times the local radial spacing.
GAP_REJECTION_FACTOR = 5.0
# Fraction of the ever-tagged particles, counted in from the front, whose
# radial gaps set that local spacing. It is measured at the front rather than
# over the whole population because an anisotropic region's outer radii are
# populated by its leading directions alone, and are therefore genuinely
# sparser than its interior.
GAP_SCALE_TOP_FRACTION = 0.05
# ... but never from fewer than this many gaps. The median of two gaps is
# their mean, so "one gap exceeds GAP_REJECTION_FACTOR times the median of
# the top two" cannot be satisfied by non-negative gaps, and the whole test
# switches itself off below ~40 ever-tagged particles.
GAP_SCALE_MIN_GAPS = 5
# Half-angle of the cone searched for angular support. 30 deg is roughly one
# HEALPix nside=1 pixel (4*pi/12 sr is a 33.6 deg cap), the coarsest angular
# structure HII_angular_nside can impose on the front.
ANGULAR_SUPPORT_HALFANGLE_DEG = 30.0
# A candidate is angularly supported when another retained ever-tagged
# particle in its cone reaches at least this fraction of its own radius.
ANGULAR_SUPPORT_RADIUS_FRACTION = 0.95
# Ceiling on how many particles may be rejected, so a mis-estimated spacing
# can never consume a large part of the front.
GAP_MAX_REJECT_FRACTION = 0.02
GAP_MIN_REJECT = 3
GAP_MAX_REJECT = 32
# Below this many ever-tagged particles there are too few points to estimate
# a spacing scale at all; trust the max unmodified.
GAP_MIN_POINTS = 10


def robust_ever_tagged_radius(offsets_kpc):
    """Robust "ever-tagged" HII front radius, rejecting particles that are
    isolated both radially and in their own direction.

    HIIStarIDs is a one-way stamp (radiation_reset_part_ionized_tag never
    clears it, the stamp intentionally marks the swept shell), so a particle
    whose tag lapsed early and then advected outward for several Myr can
    dominate a plain max() and inflate the reported extent by double digits
    percent. A blind percentile trim removes such stragglers too, but also
    cuts several percent into a perfectly smooth, gap-free shell edge where
    every particle is legitimate.

    A purely radial gap test cannot tell a straggler from the leading edge of
    an anisotropic front: at HII_angular_nside > 0 the region advances at a
    different rate in each HEALPix cone, so the outermost cone's tip is
    radially separated from every other cone's gas and a radial test alone
    eats it. The two cases differ in direction, not in radius. A leading edge
    has companions at a comparable radius inside its own cone; an advected
    straggler has none anywhere near it. Both conditions are therefore
    required before anything is rejected:

      1. radial detachment: the gap down to the next ever-tagged particle
         exceeds GAP_REJECTION_FACTOR times the local radial spacing (the
         median gap over the front-most GAP_SCALE_TOP_FRACTION of the
         points, taken over no fewer than GAP_SCALE_MIN_GAPS gaps);
      2. angular isolation: no retained ever-tagged particle within
         ANGULAR_SUPPORT_HALFANGLE_DEG of the candidate's direction reaches
         ANGULAR_SUPPORT_RADIUS_FRACTION of the candidate's radius.

    The largest cut satisfying both is taken, so a small clump of stragglers
    that advected together, and that would shield each other from a
    stop-at-the-first-survivor walk, is rejected as a group. At most
    max(GAP_MIN_REJECT, GAP_MAX_REJECT_FRACTION * n) particles are removed,
    and never more than GAP_MAX_REJECT.

    Assumes the offsets are already minimum-imaged about the source, so the
    directions and radii are the physical ones.

    @param offsets_kpc (N, 3) ever-tagged particle offsets from the source
    (kpc), minimum-imaged.
    @return (front radius after outlier rejection, true max), both in kpc.
    """
    offsets = np.asarray(offsets_kpc, dtype=np.float64)
    radii = np.linalg.norm(offsets, axis=1)
    order = np.argsort(radii)[::-1]
    r_sorted = radii[order]
    true_max = float(r_sorted[0])
    n = len(r_sorted)
    if n < GAP_MIN_POINTS:
        return true_max, true_max

    gaps = -np.diff(r_sorted)
    n_top = min(
        max(GAP_SCALE_MIN_GAPS, int(np.ceil(GAP_SCALE_TOP_FRACTION * n))), n - 1
    )
    local_scale = float(np.median(gaps[:n_top]))
    if local_scale <= 0.0:
        positive = gaps[gaps > 0.0]
        local_scale = float(np.median(positive)) if len(positive) else 0.0
    if local_scale <= 0.0:
        return true_max, true_max
    threshold = GAP_REJECTION_FACTOR * local_scale

    max_reject = min(
        max(GAP_MIN_REJECT, int(np.ceil(GAP_MAX_REJECT_FRACTION * n))),
        GAP_MAX_REJECT,
        n - 1,
    )

    # Directions, in the same descending-radius order. A particle sitting
    # exactly on the source has no direction; leave its unit vector at zero so
    # it never enters anyone's cone.
    unit = np.zeros((n, 3))
    has_direction = r_sorted > 0.0
    unit[has_direction] = offsets[order][has_direction] / r_sorted[has_direction, None]
    cos_halfangle = np.cos(np.radians(ANGULAR_SUPPORT_HALFANGLE_DEG))
    # cone_ranks[k]: descending-radius ranks of the particles inside candidate
    # k's cone, ascending, so the first entry past a cut is the largest radius
    # that cut retains in that direction.
    cone_ranks = []
    for k in range(max_reject):
        in_cone = (unit @ unit[k]) >= cos_halfangle
        in_cone[k] = False
        cone_ranks.append(np.flatnonzero(in_cone))

    cut = -1
    for i in range(max_reject):
        if gaps[i] <= threshold:
            continue
        supported = False
        for k in range(i + 1):
            ranks = cone_ranks[k]
            first_retained = np.searchsorted(ranks, i, side="right")
            if (
                first_retained < len(ranks)
                and r_sorted[ranks[first_retained]]
                >= ANGULAR_SUPPORT_RADIUS_FRACTION * r_sorted[k]
            ):
                supported = True
                break
        if not supported:
            cut = i
    if cut < 0:
        return true_max, true_max
    return float(r_sorted[cut + 1]), true_max


def snapshot_index(filename):
    """Trailing integer of a snapshot filename (snapshot_0007.hdf5 -> 7), or
    None when the stem carries no such index."""
    stem = os.path.splitext(os.path.basename(filename))[0]
    match = re.search(r"(\d+)$", stem)
    return int(match.group(1)) if match else None


def print_n_H_with_source(n_H, source, files, label="n_H"):
    """Print n_H together with the snapshot it was measured in, and warn when
    that snapshot is not the run's own first one.

    n_H is read once, from the first snapshot of the glob that holds a live
    star, and never revisited. A glob that skips the run's early snapshots
    samples a post-expansion, shell-biased density instead of the initial
    uniform one, which shifts every reference curve computed from it -- so
    the source has to be visible in the output rather than implicit.
    """
    print(f"{label:<19}: {n_H:.4g}  (measured in {source})")
    if source != files[0]:
        print(
            f"  NOTE: not the earliest snapshot in the glob ({files[0]}); "
            f"that one holds no live star yet."
        )
    first_index = snapshot_index(files[0])
    if first_index is not None and first_index != 0:
        print(
            f"  WARNING: the snapshot glob starts at index {first_index}, not "
            f"0. n_H is then measured after the region has already expanded, "
            f"so it is a shell-biased density and every reference curve below "
            f"is shifted. Re-run against the complete snapshot series."
        )


# -----------------------------------------------------------------------------
# Read the simulated r_hii(t) from the snapshots, in both conventions (see
# the module docstring): ever-tagged gas extent and the star's own current
# HIIRegionRadii (instantaneous front).
# -----------------------------------------------------------------------------
def read_simulated_r_hii(snapshot_glob, X_H_override=None):
    if sw is None:
        raise RuntimeError("swiftsimio is required to read the snapshots.")

    files = sorted(glob.glob(snapshot_glob))
    if not files:
        raise RuntimeError(f"No snapshots found matching {snapshot_glob!r}.")

    times, r_hii, r_hii_max, r_now = [], [], [], []
    star_mass_msun = None
    n_H_atom_cc = None
    n_H_source = None
    boxsize_kpc = None

    for f in files:
        data = sw.load(f)
        if boxsize_kpc is None:
            boxsize_kpc = float(np.min(data.metadata.boxsize.to("kpc").value))
        if len(data.stars.hiiregion_radii) == 0:
            continue

        times.append(data.metadata.time.to("Myr").value)
        r_now.append(float(np.max(data.stars.hiiregion_radii).to("kpc").value))

        star_id = int(data.stars.particle_ids[0])
        ever_tagged = data.gas.hiistar_ids == star_id
        if np.any(ever_tagged):
            star_pos = data.stars.coordinates[0].to("kpc").value
            gas_pos = data.gas.coordinates[ever_tagged].to("kpc").value
            box_kpc = data.metadata.boxsize.to("kpc").value
            dx = gas_pos - star_pos
            dx -= box_kpc * np.round(dx / box_kpc)
            r_robust, r_max = robust_ever_tagged_radius(dx)
            r_hii.append(r_robust)
            r_hii_max.append(r_max)
        else:
            r_hii.append(r_now[-1])
            r_hii_max.append(r_now[-1])

        if star_mass_msun is None:
            n_stars = len(data.stars.masses)
            if n_stars != 1:
                raise RuntimeError(f"Expected exactly 1 star, found {n_stars}.")
            star_mass_msun = float(np.max(data.stars.masses).to("Msun").value)
        if n_H_atom_cc is None:
            rho_g_cm3 = float(np.mean(data.gas.densities).to("g/cm**3").value)
            X_H, _ = read_hydrogen_mass_fraction(
                data.metadata.parameters,
                data.metadata.subgrid_scheme.get("Cooling Model"),
                X_H_override,
            )
            n_H_atom_cc = (rho_g_cm3 * u.g / u.cm**3 * X_H / const.m_p).to(1 / u.cm**3)
            n_H_source = f

    return (
        u.Quantity(times, u.Myr),
        u.Quantity(r_hii, u.kpc),
        u.Quantity(r_hii_max, u.kpc),
        u.Quantity(r_now, u.kpc),
        star_mass_msun,
        n_H_atom_cc,
        n_H_source,
        boxsize_kpc * u.kpc,
        files,
    )


def measure_ionized_temperature_K(files, min_count=20):
    """Median temperature of the currently-tagged (ionized) gas, from the
    latest snapshot holding at least min_count tagged particles.

    The run's actual T_i depends on build flags
    (IONIZATION_FEEDBACK_DEBUG_FIXED_IONIZED_TEMPERATURE_K) and
    metallicity; measuring it removes the silent tens-of-percent error of
    computing the reference at a temperature the run never used.

    mu is returned alongside so the sound speeds can be evaluated at the same
    composition this temperature was derived from.

    @return (median T [K], median mu, mu came from species arrays, source
    filename), or (None, None, False, None) if no snapshot holds enough
    tagged gas.
    """
    for filename in reversed(files):
        with h5py.File(filename, "r") as h:
            gas = h["PartType0"]
            ionized = gas["IsIonizedFlags"][:].astype(bool)
            if np.sum(ionized) < min_count:
                continue
            u_L = h["Units"].attrs["Unit length in cgs (U_L)"][0]
            u_t = h["Units"].attrs["Unit time in cgs (U_t)"][0]
            u_to_cgs = (u_L / u_t) ** 2  # internal energy unit -> erg/g
            if "HI" in gas:
                inv_mu = (
                    gas["HI"][ionized]
                    + 2.0 * gas["HII"][ionized]
                    + 0.25 * gas["HeI"][ionized]
                    + 0.5 * gas["HeII"][ionized]
                    + 0.75 * gas["HeIII"][ionized]
                )
                mu = 1.0 / np.clip(inv_mu, 1e-10, None)
                mu_measured = True
            else:
                # No species arrays (COOLING_GRACKLE_MODE 0): this selection
                # is fully ionized by construction, so use the fully-ionized
                # primordial mu.
                mu = MU_IONIZED_FALLBACK
                mu_measured = False
            u_cgs = gas["InternalEnergies"][ionized] * u_to_cgs
            gamma_m1 = 2.0 / 3.0
            T = u_cgs * gamma_m1 * mu * const.m_p.cgs.value / const.k_B.cgs.value
            return (
                float(np.median(T)),
                float(np.median(mu)) if mu_measured else mu,
                mu_measured,
                filename,
            )
    return None, None, False, None


# -----------------------------------------------------------------------------
# Composition the reference curves are evaluated at. Duplicated verbatim in all
# four analytic checks, same rule as the estimator block above: change one,
# change all four.
#
# The Raga/Spitzer/Bisbas solutions are parameterised by n_H, T_i, T_o, Q_H and
# the mean molecular weights. None of that is tied to the source papers' own
# setup, so the reference is evaluated at THIS run's own composition rather
# than at the papers' pure-hydrogen convention (mu_i = 0.5 for fully ionized
# hydrogen, mu_o = 1 for neutral atomic hydrogen), which this run does not
# have: it carries helium, and Grackle sets the ionization state.
#
# Fallbacks, used only when a run carries no species arrays
# (COOLING_GRACKLE_MODE 0) and marked in the verdict token when they are:
# primordial X=0.76, Y=0.24, fully ionized (1/mu = 2X + 3Y/4) and fully
# neutral (1/mu = X + Y/4) respectively.
# -----------------------------------------------------------------------------
MU_IONIZED_FALLBACK = 0.6
MU_NEUTRAL_FALLBACK = 1.0 / (0.76 + 0.24 / 4.0)


def measure_neutral_mu(files, min_count=20):
    """Median mean molecular weight of the gas no source has ever tagged.

    That selection is the undisturbed ambient medium the front expands into,
    which is exactly what c_o describes. Species mass fractions are
    dimensionless, so no comoving-to-physical conversion applies and this
    reads the same in a cosmological snapshot as in a plain one.

    @param files Snapshot filenames, in time order.
    @param min_count Fewest never-tagged particles a snapshot must hold.
    @return (median mu, mu came from species arrays, source filename). Falls
    back to (MU_NEUTRAL_FALLBACK, False, None) when no snapshot qualifies or
    the run carries no species arrays.
    """
    for filename in reversed(files):
        with h5py.File(filename, "r") as h:
            gas = h["PartType0"]
            if "HI" not in gas:
                return MU_NEUTRAL_FALLBACK, False, None
            star_ids = (
                h["PartType4"]["ParticleIDs"][:] if "PartType4" in h else np.array([])
            )
            never = ~np.isin(gas["HIIStarIDs"][:], star_ids)
            if np.sum(never) < min_count:
                continue
            inv_mu = (
                gas["HI"][:][never]
                + 2.0 * gas["HII"][:][never]
                + 0.25 * gas["HeI"][:][never]
                + 0.5 * gas["HeII"][:][never]
                + 0.75 * gas["HeIII"][:][never]
            )
            mu = 1.0 / np.clip(inv_mu, 1e-10, None)
            return float(np.median(mu)), True, filename
    return MU_NEUTRAL_FALLBACK, False, None


def resolve_composition(files, uses_neutral):
    """Return (mu_i, mu_o, verdict marker) the sound speeds are evaluated at.

    Both are measured from the run's own species arrays, the same arrays the
    temperature measurement already uses to convert internal energy to T, so
    c_i, c_o and T are all read off one composition instead of mixing a
    measured T with an assumed mu. See the block comment above.

    @param files Snapshot filenames, in time order.
    @param uses_neutral Whether this check's curve contains a T_o term. The
    Spitzer D-type solution does not, so mu_o is reported there for
    reference but must not reach the verdict token.
    @return (mu_i, mu_o, "" or a " (COMPOSITION FALLBACK: ...)" marker).
    """
    _, mu_i, mu_i_measured, source_i = measure_ionized_temperature_K(files)
    mu_o, mu_o_measured, source_o = measure_neutral_mu(files)
    if mu_i is None:
        mu_i, mu_i_measured, source_i = MU_IONIZED_FALLBACK, False, None

    def describe(measured, source):
        if measured:
            return f"measured from species, {source}"
        return "primordial fallback, no species arrays in this run"

    print(f"mu_ionized         : {mu_i:.4f} ({describe(mu_i_measured, source_i)})")
    unused = "" if uses_neutral else ", not used: this curve has no T_o term"
    print(
        f"mu_neutral         : {mu_o:.4f} "
        f"({describe(mu_o_measured, source_o)}{unused})"
    )

    fell_back = []
    if not mu_i_measured:
        fell_back.append("mu_i")
    if uses_neutral and not mu_o_measured:
        fell_back.append("mu_o")
    if not fell_back:
        return mu_i, mu_o, ""
    return (
        mu_i,
        mu_o,
        f" (COMPOSITION FALLBACK: {', '.join(fell_back)} assumed, not measured)",
    )


# The shell wave reaches the gas in a series of radial shells one after the
# other. The shells below are fractions of the box half-width, from the
# inner edge of the far field outwards. The far field is uniform while the
# medians of its shells agree within this fraction.
FAR_SHELL_EDGES = (0.5, 0.6, 0.8, 1.0, 1.2, 1.8)
FAR_FIELD_UNIFORMITY = 0.02
# Largest change of the far-field temperature between successive snapshots for
# the gas to count as warmed.
PLATEAU_CHANGE = 0.01


def never_tagged_far_field_temperatures_K(
    filename: str, min_count: int = 20
) -> Tuple[Optional[List[np.ndarray]], bool]:
    """Return the temperatures of the never-tagged gas in the far-field shells.

    A particle is never-tagged when its HIIStarIDs entry matches no star of
    the snapshot. Its temperature uses its own mean molecular weight from the
    species arrays, or MU_NEUTRAL_FALLBACK when the run has none.

    @param filename Snapshot file.
    @param min_count Fewest particles each shell must hold.
    @return (list of per-shell temperature arrays [K], whether mu was
    measured), or (None, False) when the snapshot holds no star or a shell
    holds fewer than min_count particles.
    """
    with h5py.File(filename, "r") as h:
        if "PartType4" not in h:
            return None, False
        gas = h["PartType0"]
        star_ids = h["PartType4"]["ParticleIDs"][:]
        box = np.asarray(h["Header"].attrs["BoxSize"], dtype=np.float64)
        dx = gas["Coordinates"][:] - h["PartType4"]["Coordinates"][0]
        dx -= box * np.round(dx / box)
        r = np.linalg.norm(dx, axis=1)
        half_width = 0.5 * float(np.min(box))
        never = ~np.isin(gas["HIIStarIDs"][:], star_ids)
        u_L = h["Units"].attrs["Unit length in cgs (U_L)"][0]
        u_t = h["Units"].attrs["Unit time in cgs (U_t)"][0]
        u_cgs = gas["InternalEnergies"][:] * (u_L / u_t) ** 2
        mu_measured = "HI" in gas
        if mu_measured:
            inv_mu = (
                gas["HI"][:]
                + 2.0 * gas["HII"][:]
                + 0.25 * gas["HeI"][:]
                + 0.5 * gas["HeII"][:]
                + 0.75 * gas["HeIII"][:]
            )
            mu = 1.0 / np.clip(inv_mu, 1e-10, None)
        else:
            mu = MU_NEUTRAL_FALLBACK
        T = u_cgs * (2.0 / 3.0) * mu * const.m_p.cgs.value / const.k_B.cgs.value
        shells = []
        for lo, hi in zip(FAR_SHELL_EDGES[:-1], FAR_SHELL_EDGES[1:]):
            in_shell = never & (r >= lo * half_width) & (r < hi * half_width)
            if np.sum(in_shell) < min_count:
                return None, mu_measured
            shells.append(T[in_shell])
        return shells, mu_measured


def measure_neutral_temperature_K(
    files: Sequence[str], min_count: int = 20
) -> Tuple[Optional[float], Optional[str]]:
    """Measure the median temperature of the never-tagged far-field gas, in the
    last snapshot before the shell wave reaches it.

    The neutral gas warms for about 0.3 Myr from its initial temperature, then
    a density and temperature wave from the shell crosses the box. The wave
    arrival is the first snapshot where the shell medians of the far field
    differ by more than FAR_FIELD_UNIFORMITY; the snapshot before it is used.
    A snapshot qualifies only on the warm plateau: its temperature differs
    from the previous snapshot's by at most PLATEAU_CHANGE. The first snapshot
    (initial temperature) never qualifies, so a series too sparse to show the
    plateau gives no value.

    @param files Snapshot filenames, in time order.
    @param min_count Fewest particles each far-field shell must hold.
    @return (median T [K] over the far field, source filename), or
    (None, None) when no snapshot is on the plateau or a shell median is not
    finite.
    """
    chosen = (None, None)
    previous_K = None
    for filename in files:
        shells, _ = never_tagged_far_field_temperatures_K(filename, min_count)
        if shells is None:
            previous_K = None
            continue
        medians = np.array([np.median(s) for s in shells])
        if not np.all(np.isfinite(medians)) or np.any(medians <= 0.0):
            return None, None
        if np.max(medians) / np.min(medians) - 1.0 > FAR_FIELD_UNIFORMITY:
            break
        T_K = float(np.median(np.concatenate(shells)))
        if previous_K is not None and abs(T_K / previous_K - 1.0) <= PLATEAU_CHANGE:
            chosen = (T_K, filename)
        previous_K = T_K
    return chosen


def resolve_T_neutral_K(
    requested_K: Optional[float], files: Sequence[str]
) -> Tuple[float, str]:
    """Return (T_o [K] the reference is computed at, verdict marker).

    None (the default) means "measure it from the run's own never-tagged gas".
    An explicit value is honoured, but when it disagrees with the measured one
    by more than 10% the marker appended to every verdict token says so, as
    resolve_T_ionized_K does.

    @param requested_K Explicit T_o [K], or None to measure it.
    @param files Snapshot filenames, in time order.
    @return (T_o [K], "" or a " (T_o MISMATCH: ...)" verdict marker).
    """
    T_measured_K, source = measure_neutral_temperature_K(files)
    if requested_K is None:
        if T_measured_K is None:
            raise RuntimeError(
                "Could not measure T_o: no snapshot holds uniform far-field "
                "gas on the warm plateau (the series needs snapshots at most "
                "0.05 Myr apart up to 0.3 Myr). Pass --T-neutral-K explicitly."
            )
        print(
            f"T_neutral          : {T_measured_K:.4g} K "
            f"(measured from never-tagged far-field gas, {source})"
        )
        return T_measured_K, ""
    if T_measured_K is not None and abs(T_measured_K / requested_K - 1.0) > 0.1:
        print("\n" + "!" * 72)
        print(
            f"WARNING: --T-neutral-K {requested_K:.4g} K disagrees with the "
            f"temperature this run actually holds its neutral gas at "
            f"({T_measured_K:.4g} K, measured in {source})."
        )
        print(
            "The outside pressure of the reference is computed at a "
            "temperature the run did not use. Omit --T-neutral-K to use "
            "the measured value."
        )
        print("!" * 72 + "\n")
        return requested_K, (
            f" (T_o MISMATCH: reference {requested_K:.4g} K vs measured "
            f"{T_measured_K:.4g} K)"
        )
    return requested_K, ""


def verdict_for(rel_error: float, tol: float) -> str:
    """Return "PASS" when rel_error is finite and within tol, else "FAIL"."""
    if not np.isfinite(rel_error):
        return "FAIL"
    return "PASS" if rel_error <= tol else "FAIL"


def resolve_T_ionized_K(requested_K, files):
    """Return (T_i [K] the reference is computed at, verdict marker).

    None (the default) means "measure it from the run's own tagged gas". An
    explicit value is honoured, but when it disagrees with the measured one
    by more than 10% the reference describes a temperature the run never
    held. The marker returned alongside is appended to every verdict token
    below: a banner printed at the top of the output does not survive a
    harness grepping for PASS/FAIL, so without it such a harness records a
    clean verdict reached against the wrong temperature.

    @param requested_K Explicit T_i [K], or None to measure it.
    @param files Snapshot filenames, in time order.
    @return (T_i [K], "" or a " (T_i MISMATCH: ...)" verdict marker).
    """
    T_measured_K, _, _, source = measure_ionized_temperature_K(files)
    if requested_K is None:
        if T_measured_K is None:
            raise RuntimeError(
                "Could not measure T_i (no snapshot holds enough tagged "
                "gas); pass --T-ionized-K explicitly."
            )
        print(
            f"T_ionized          : {T_measured_K:.4g} K "
            f"(measured from tagged gas, {source})"
        )
        return T_measured_K, ""
    if T_measured_K is not None and abs(T_measured_K / requested_K - 1.0) > 0.1:
        print("\n" + "!" * 72)
        print(
            f"WARNING: --T-ionized-K {requested_K:.4g} K disagrees with the "
            f"temperature this run actually holds its tagged gas at "
            f"({T_measured_K:.4g} K, measured in {source})."
        )
        print(
            "Every reference curve below is computed at a temperature the "
            "run did not use, so the verdict is not meaningful. Omit "
            "--T-ionized-K to use the measured value."
        )
        print("!" * 72 + "\n")
        return requested_K, (
            f" (T_i MISMATCH: reference {requested_K:.4g} K vs measured "
            f"{T_measured_K:.4g} K)"
        )
    return requested_K, ""


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("-s", "--snapshot-glob", default="snap/snapshot_*.hdf5")
    parser.add_argument("-o", "--output", default="starbench_check.png")
    parser.add_argument(
        "--tol",
        type=float,
        default=0.1,
        help="Relative-error tolerance for a pass (default: 0.1, "
        "tighter than the Spitzer check's 0.3 since STARBENCH "
        "agrees with high-resolution sims to <~2%%).",
    )
    parser.add_argument(
        "--T-ionized-K",
        type=float,
        default=None,
        dest="T_ionized_K",
        help="Ionized-gas temperature the reference is computed at. Default: "
        "measured from the run's own tagged gas, which always matches "
        "whatever build flag/metallicity convention the run used. An "
        "explicit value overrides the measurement but warns loudly if the "
        "two disagree by >10%%.",
    )
    parser.add_argument(
        "--T-neutral-K",
        type=float,
        default=None,
        dest="T_neutral_K",
        help="Neutral-gas temperature the reference is computed at. Default: "
        "median of the never-tagged far-field gas in the last snapshot "
        "before the shell wave reaches it. An explicit value overrides the "
        "measurement but warns loudly if the two disagree by >10%%.",
    )
    parser.add_argument(
        "--hydrogen-mass-fraction",
        type=float,
        default=None,
        dest="hydrogen_mass_fraction",
        help="X_H of the run. Default: read from the snapshot parameters. "
        "Required for a geajay mode 0 snapshot, which records -1.",
    )
    args = parser.parse_args()
    snapshot_files = sorted(glob.glob(args.snapshot_glob))
    T_ionized_K, T_i_marker = resolve_T_ionized_K(args.T_ionized_K, snapshot_files)
    T_neutral_K, T_o_marker = resolve_T_neutral_K(args.T_neutral_K, snapshot_files)
    mu_i, mu_o, mu_marker = resolve_composition(snapshot_files, uses_neutral=True)
    verdict_marker = T_i_marker + T_o_marker + mu_marker

    (
        t_sim,
        r_sim,
        r_sim_max,
        r_now,
        star_mass_msun,
        n_H,
        n_H_source,
        boxsize,
        files,
    ) = read_simulated_r_hii(args.snapshot_glob, args.hydrogen_mass_fraction)
    box_half_width = 0.5 * boxsize

    script_dir = os.path.dirname(os.path.abspath(__file__))
    radiation_table = load_radiation_table(files, script_dir)
    Q_H = ionizing_photon_rate(radiation_table, star_mass_msun)
    alpha_B = alpha_b_hui_gnedin(T_ionized_K * u.K)
    R_St = ((3 * Q_H / (4 * np.pi * alpha_B * n_H**2)) ** (1 / 3.0)).to(u.pc)
    c_i = (np.sqrt(const.k_B * T_ionized_K * u.K / (mu_i * const.m_p))).to(u.km / u.s)
    c_o = (np.sqrt(const.k_B * T_neutral_K * u.K / (mu_o * const.m_p))).to(u.km / u.s)
    R_stag = stagnation_radius_pc(R_St.to(u.pc).value, c_i.value, c_o.value) * u.pc

    print(f"Star mass          : {star_mass_msun:.3f} Msun")
    print_n_H_with_source(n_H, n_H_source, files)
    print(f"Q_H                : {Q_H.to(1/u.s).value:.3e} 1/s")
    print(f"R_St               : {R_St:.4g}")
    print(f"R_STAG (Eqn 12)    : {R_stag:.4g}")
    print(f"c_i = {c_i:.4g} (mu_i={mu_i:.4f}), c_o = {c_o:.4g} (mu_o={mu_o:.4f})")
    print(f"Box half-width     : {box_half_width.to(u.pc):.4g}")

    t_grid = np.linspace(max(t_sim.min().value, 1e-4), t_sim.max().value, 400) * u.Myr
    R_I, R_II, R_SB = starbench_curve(
        t_grid.to(u.Myr).value,
        R_St.to(u.pc).value,
        c_i.value,
        c_o.value,
        mu_i,
        mu_o,
        T_ionized_K,
        T_neutral_K,
    )

    # Interpolate the STARBENCH curve onto the simulation's own snapshot
    # times for the comparison-point error (avoid re-solving the ODE once
    # per snapshot).
    R_SB_at_t_sim = np.interp(t_sim.to(u.Myr).value, t_grid.to(u.Myr).value, R_SB)

    r_sim_pc = r_sim.to(u.pc).value
    r_sim_max_pc = r_sim_max.to(u.pc).value
    r_now_pc = r_now.to(u.pc).value
    box_valid = R_SB_at_t_sim <= box_half_width.to(u.pc).value
    # Liveness must come from h_hii, not from the ever-tagged extent: the
    # HIIStarIDs stamp is never cleared, so r_sim keeps growing by advection
    # after the star dies and never returns to 0, which would silently
    # compare pure advection against a live-source analytic curve.
    alive = r_now_pc > 0
    ok = box_valid & alive
    if not np.any(ok):
        raise RuntimeError("No box-valid, alive snapshot to compare at.")
    last = np.where(ok)[0][-1]
    t_c = t_sim[last]
    R_SB_c = R_SB_at_t_sim[last]

    print(f"\nComparison time: t={t_c:.4g}  R_SB={R_SB_c:.4g} pc")
    if last < len(t_sim) - 1:
        reason = []
        if np.any(~box_valid):
            reason.append(
                f"reference curve leaves the box from "
                f"t={t_sim[np.where(~box_valid)[0][0]]:.4g}"
            )
        first_live = np.where(alive)[0][0]
        dead = np.where(~alive[first_live:])[0]
        if len(dead) > 0:
            reason.append(
                f"star inactive/dead from t={t_sim[first_live + dead[0]]:.4g}"
            )
        print(
            f"  (not the final simulated time t={t_sim[-1]:.4g}: "
            f"{'; '.join(reason) if reason else 'no reason recorded'})"
        )
    for label, r_c in [
        ("ever-tagged extent ", r_sim_pc[last]),
        ("instantaneous front", r_now_pc[last]),
    ]:
        rel_error = abs(r_c - R_SB_c) / R_SB_c
        verdict = verdict_for(rel_error, args.tol)
        print(
            f"  {label}: r_sim={r_c:.4g} pc  "
            f"rel_error={rel_error:.2%}  [{verdict}{verdict_marker}]"
        )
    print(
        f"  (secondary diagnostic, true max ever-tagged extent: "
        f"{r_sim_max_pc[last]:.4g} pc)"
    )
    if abs(r_sim_pc[last] - r_now_pc[last]) / max(r_now_pc[last], 1e-10) > 0.1:
        print(
            "  NOTE: the two conventions diverge by >10% -- the region "
            "receded. The scheme-appropriate line is the meaningful one: "
            "ever-tagged for flag-and-floor, instantaneous for rate-coupled "
            "(HII_couple_ionization_rate) runs. See the module docstring."
        )

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(
        t_sim.to(u.Myr),
        r_sim_pc,
        "o-",
        color="#d62728",
        markersize=4,
        label="Simulation (ever-tagged $r_{\\rm HII}$)",
    )
    ax.plot(
        t_sim.to(u.Myr),
        r_now_pc,
        "s-",
        color="#1f77b4",
        markersize=3,
        alpha=0.8,
        label="Simulation (instantaneous $h_{\\rm HII}$)",
    )
    ax.plot(t_grid, R_I, ":", color="grey", label="Raga-I (Eqn 8)")
    ax.plot(t_grid, R_II, "-.", color="grey", label="Raga-II (Eqn 12)")
    ax.plot(t_grid, R_SB, "--", color="black", label="STARBENCH (Eqns 28-29)")
    ax.axhline(
        box_half_width.to(u.pc).value,
        color="firebrick",
        linestyle=":",
        alpha=0.6,
        label="Box half-width",
    )
    ax.axvline(
        t_c.to(u.Myr).value,
        color="black",
        linestyle="-.",
        alpha=0.4,
        label="Comparison point",
    )
    ax.set_xlabel("Time [Myr]")
    ax.set_ylabel(r"HII region radius $r_{\rm HII}$ [pc]")
    ax.legend(loc="lower right", fontsize=9)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(args.output, dpi=150)
    print(f"Plot saved to {args.output}")


if __name__ == "__main__":
    main()
