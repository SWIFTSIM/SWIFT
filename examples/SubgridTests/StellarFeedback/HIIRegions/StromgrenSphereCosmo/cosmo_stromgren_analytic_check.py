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
Cosmological counterpart of ../StromgrenSphere/stromgren_analytic_check.py:
judges the simulated HII region radius against an analytic D-type band, at the
INSTANTANEOUS PHYSICAL density.

At each snapshot the lower edge is the Spitzer (1978) radius and the upper edge
the Hosokawa & Inutsuka (2006) radius, for gas at the temperature the build pins
it to. The mean molecular weight is the highest plausible one for the lower edge
(He neutral) and the lowest for the upper edge (He doubly ionized). The density
is the total gas mass over the physical box volume. Each edge is widened by:

- the 2 per cent agreement of the STARBENCH formula with high-resolution codes
  (Bisbas et al. 2015),
- one HII rebuild interval in time,
- one mean particle spacing in radius,
- a noise term. The gas particles sit at random positions, so the density inside
  the starting Stromgren sphere, which holds N of them, scatters by 1/sqrt(N).
  The radius scatters by R(t) (2/3) k / sqrt(N), with k = d ln R / d ln R_st of
  the Spitzer law. The term is z of these, z set so that this scatter fails a
  correct run at most once in a hundred over all judged snapshots and both
  edges.

The run passes when at least 10 snapshots are judged and all lie inside the
band. A snapshot is judged from 1 Myr, while the Spitzer radius fits the box
half-width and the star is active.

Every length/density SWIFT writes to a cosmological snapshot is COMOVING.
This script converts to physical explicitly, per field, using that field's
own "a-scale exponent" HDF5 attribute and the snapshot's Header/Scale-factor
(physical = comoving * a**exponent) -- it does not assume a fixed convention
per field name. That conversion is the entire point of this script: for
params_identity.yml (a~=1 throughout) it should barely matter, but for
params_highz.yml (a_begin=0.1) skipping it would be a ~1000x density error.

The temperature and composition measured in the run are printed and never enter
the band, so a fault that puts the wrong energy into the ionized gas cannot move
the band with it.

Usage:
    python3 cosmo_stromgren_analytic_check.py [-s snap/snapshot] [-o out.png]
"""

import argparse
import glob
import os
import sys
from statistics import NormalDist

import h5py
import numpy as np
from astropy import constants as const
from astropy import units as u

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from hydrogen_mass_fraction import read_hydrogen_mass_fraction
from radiation_table_reader import ionizing_photon_rate, load_radiation_table

STARBENCH_SPREAD = 0.02
T_FIRST_MYR = 1.0
MIN_POINTS = 10
FALSE_FAIL_RATE = 0.01


def a_scale_exponent(dataset):
    """The "a-scale exponent" n such that physical = comoving * a**n for
    this HDF5 dataset (written by SWIFT on every field it outputs)."""
    return float(dataset.attrs["a-scale exponent"][0])


# -----------------------------------------------------------------------------
# Analytic Stromgren-sphere solution
# -----------------------------------------------------------------------------
def alpha_b_hui_gnedin(T):
    """Case-B recombination coefficient (Hui & Gnedin 1997, MNRAS 292, 27,
    Appendix A), the same fit used in
    radiation_get_case_b_recombination_coefficient_cgs
    (src/feedback/GEAR/radiation.c)."""
    lam = 315614.0 / T.to(u.K).value
    return (
        2.753e-14 * lam**1.5 / (1.0 + (lam / 2.740) ** 0.407) ** 2.242 * u.cm**3 / u.s
    )


def sound_speed_ionized(T_ionized, mu_ionized):
    """Isothermal sound speed of the photoionized gas, c_s = sqrt(kT/(mu m_p))."""
    return (np.sqrt(const.k_B * T_ionized / (mu_ionized * const.m_p))).to(u.km / u.s)


def stromgren_radius(Q_H, n_H, alpha_B):
    """Equilibrium (Stromgren) radius: R_st = (3 Q_H / (4 pi alpha_B n_H^2))^(1/3)."""
    R_st3 = 3.0 * Q_H / (4.0 * np.pi * alpha_B * n_H**2)
    return R_st3.to(u.cm**3) ** (1.0 / 3.0)


def dtype_expansion_radius(t, R_st, c_s):
    """Spitzer (1978) D-type expansion: R(t) = R_st (1 + 7 c_s t / (4 R_st))^(4/7)."""
    return R_st * (1.0 + 7.0 * c_s * t / (4.0 * R_st)) ** (4.0 / 7.0)


def density_noise_radius(t, R_st, c_s, spacing):
    """1 sigma scatter of the D-type radius that comes from the random number of
    particles inside the starting Stromgren sphere."""
    particles = (4.0 * np.pi / 3.0 * (R_st / spacing) ** 3).decompose().value
    x = (7.0 * c_s * t / (4.0 * R_st)).decompose().value
    sensitivity = 1.0 - 4.0 / 7.0 * x / (1.0 + x)
    radius = dtype_expansion_radius(t, R_st, c_s)
    return radius * 2.0 / 3.0 * sensitivity / np.sqrt(particles)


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


# -----------------------------------------------------------------------------
# Undisturbed gas of each snapshot and the run's rebuild interval
# -----------------------------------------------------------------------------
def read_mean_density(files, X_H):
    """Return the physical n_H and mean particle spacing of each snapshot. In a
    periodic box the total gas mass over the box volume is the undisturbed
    density, whatever shell the HII region has swept up.

    @return (n_H, spacing), one value per snapshot.
    """
    n_H, spacing = [], []
    for filename in files:
        with h5py.File(filename, "r") as h:
            a = float(h["Header"].attrs["Scale-factor"][0])
            u_L = h["Units"].attrs["Unit length in cgs (U_L)"][0]
            u_M = h["Units"].attrs["Unit mass in cgs (U_M)"][0]
            box = h["Header"].attrs["BoxSize"] * a * u_L * u.cm
            masses = h["PartType0/Masses"]
            to_physical = a ** a_scale_exponent(masses) * u_M
            mass = np.sum(masses[...] * to_physical, dtype=float) * u.g
            volume = box[0] * box[1] * box[2]
            n_H.append((X_H * mass / volume / const.m_p).to(u.cm**-3))
            spacing.append((volume / len(masses)) ** (1.0 / 3.0))
    return u.Quantity(n_H), u.Quantity(spacing)


# -----------------------------------------------------------------------------
# Read the simulated, PHYSICAL r_hii(t) from the snapshots
# -----------------------------------------------------------------------------
def read_simulated_r_hii(snapshot_glob, X_H_override=None):
    files = sorted(glob.glob(snapshot_glob))
    if not files:
        raise RuntimeError(f"No snapshots found matching {snapshot_glob!r}.")

    times = []
    r_hii = []
    r_hii_max = []
    r_now = []
    star_mass_msun = None
    n_H_atom_cc = None
    n_H_source = None
    unit_time_to_Myr = None
    time_begin_internal = None

    for f in files:
        with h5py.File(f, "r") as h:
            header = h["Header"]
            a = float(header.attrs["Scale-factor"][0])
            u_L = h["Units"].attrs["Unit length in cgs (U_L)"][0]
            u_M = h["Units"].attrs["Unit mass in cgs (U_M)"][0]
            u_t = h["Units"].attrs["Unit time in cgs (U_t)"][0]
            if unit_time_to_Myr is None:
                unit_time_to_Myr = (u_t * u.s).to(u.Myr).value

            gas = h["PartType0"]
            stars = h["PartType4"]

            # Header/Time is the ABSOLUTE physical cosmic age at this
            # snapshot's scale factor (src/engine.c: e->time_begin =
            # cosmology->time_begin, itself the age of the Universe at
            # a_begin via the Friedmann integral) -- not elapsed run time,
            # and not a comoving quantity needing an a-factor. Subtract the
            # first snapshot's cosmic age to get elapsed time since a_begin,
            # matching the non-cosmological check's t=0-at-start convention.
            if time_begin_internal is None:
                time_begin_internal = float(header.attrs["Time"][0])
            times.append(
                (float(header.attrs["Time"][0]) - time_begin_internal)
                * unit_time_to_Myr
            )

            boxsize_comoving = header.attrs["BoxSize"][0]  # cubic box
            boxsize_physical_kpc = (
                boxsize_comoving * a ** a_scale_exponent(gas["Coordinates"])
            ) * (u_L * u.cm).to(u.kpc).value

            # r_hii from the star's own HIIRegionRadii (h_hii, comoving) is
            # frozen at the moment each gas particle was tagged and never
            # updates as that particle keeps moving -- see the non-cosmological
            # check for the full rationale. Use the current PHYSICAL position
            # of every gas particle this star has *ever* tagged instead
            # (HIIStarIDs, dimensionless, never reset when a tag expires).
            # h_hii, in physical units. Unlike the ever-tagged extent this
            # returns to exactly 0 when the star dies or ages past
            # HII_max_age, so it, not r_hii, is what tells the comparison
            # window when the source went dark.
            r_now.append(
                float(
                    np.max(
                        stars["HIIRegionRadii"][...]
                        * a ** a_scale_exponent(stars["HIIRegionRadii"])
                    )
                )
                * (u_L * u.cm).to(u.kpc).value
            )

            star_id = int(stars["ParticleIDs"][0])
            hii_star_ids = gas["HIIStarIDs"][...]
            ever_tagged = hii_star_ids == star_id
            if np.any(ever_tagged):
                star_pos_comoving = stars["Coordinates"][0]
                gas_pos_comoving = gas["Coordinates"][...][ever_tagged]
                a_L = a_scale_exponent(gas["Coordinates"])
                star_pos_kpc = (star_pos_comoving * a**a_L) * (u_L * u.cm).to(
                    u.kpc
                ).value
                gas_pos_kpc = (gas_pos_comoving * a**a_L) * (u_L * u.cm).to(u.kpc).value
                # Minimum-image convention in PHYSICAL coordinates, using the
                # PHYSICAL box size at this snapshot's scale factor.
                dx = gas_pos_kpc - star_pos_kpc
                dx -= boxsize_physical_kpc * np.round(dx / boxsize_physical_kpc)
                r_robust, r_max = robust_ever_tagged_radius(dx)
                r_hii.append(r_robust)
                r_hii_max.append(r_max)
            else:
                r_hii.append(r_now[-1])
                r_hii_max.append(r_now[-1])

            if star_mass_msun is None:
                masses = stars["Masses"][...]
                if len(masses) != 1:
                    raise RuntimeError(
                        f"Expected exactly 1 star (this check assumes "
                        f"star_type=single_star, matching the Q_H(mass) fit "
                        f"reimplemented below), found {len(masses)}."
                    )
                star_mass_msun = float(
                    (masses[0] * a ** a_scale_exponent(stars["Masses"]))
                    * (u_M * u.g).to(u.Msun).value
                )

            if n_H_atom_cc is None:
                # Hydrogen number density from the gas PHYSICAL density and
                # the Grackle-reported hydrogen mass fraction (see the
                # non-cosmological check for why this is read, not assumed).
                rho_comoving = gas["Densities"][...]
                a_rho = a_scale_exponent(gas["Densities"])
                rho_g_cm3 = (
                    float(np.mean(rho_comoving * a**a_rho))
                    * ((u_M * u.g) / (u_L * u.cm) ** 3).to(u.g / u.cm**3).value
                )
                # The Parameters attributes are byte strings of the parameter text.
                X_H, _ = read_hydrogen_mass_fraction(
                    h["Parameters"].attrs,
                    h["SubgridScheme"].attrs.get("Cooling Model"),
                    X_H_override,
                )
                n_H_atom_cc = (rho_g_cm3 * u.g / u.cm**3 * X_H / const.m_p).to(
                    1 / u.cm**3
                )
                n_H_source = f

    return (
        u.Quantity(times, u.Myr),
        u.Quantity(r_hii, u.kpc),
        u.Quantity(r_hii_max, u.kpc),
        u.Quantity(r_now, u.kpc),
        star_mass_msun,
        n_H_atom_cc,
        n_H_source,
        files,
    )


def measure_ionized_temperature_K(files, min_count=20):
    """Median PHYSICAL temperature of the currently-tagged (ionized) gas,
    from the latest snapshot holding at least min_count tagged particles.

    mu is returned alongside so the sound speeds can be evaluated at the same
    composition this temperature was derived from.

    @return (median T [K], median mu, mu came from species arrays, source
    filename), or (None, None, False, None) if no snapshot holds enough
    tagged gas.
    """
    for filename in reversed(files):
        with h5py.File(filename, "r") as h:
            gas = h["PartType0"]
            ionized = gas["IsIonizedFlags"][...].astype(bool)
            if np.sum(ionized) < min_count:
                continue
            a = float(h["Header"].attrs["Scale-factor"][0])
            u_L = h["Units"].attrs["Unit length in cgs (U_L)"][0]
            u_t = h["Units"].attrs["Unit time in cgs (U_t)"][0]
            u_to_cgs_comoving = (
                u_L / u_t
            ) ** 2  # comoving internal energy unit -> erg/g
            a_u = a_scale_exponent(gas["InternalEnergies"])
            if "HI" in gas:
                inv_mu = (
                    gas["HI"][...][ionized]
                    + 2.0 * gas["HII"][...][ionized]
                    + 0.25 * gas["HeI"][...][ionized]
                    + 0.5 * gas["HeII"][...][ionized]
                    + 0.75 * gas["HeIII"][...][ionized]
                )
                mu = 1.0 / np.clip(inv_mu, 1e-10, None)
                mu_measured = True
            else:
                # No species arrays (COOLING_GRACKLE_MODE 0): this selection
                # is fully ionized by construction, so use the fully-ionized
                # primordial mu.
                mu = MU_IONIZED_FALLBACK
                mu_measured = False
            u_cgs_physical = (
                gas["InternalEnergies"][...][ionized] * a**a_u * u_to_cgs_comoving
            )
            gamma_m1 = 2.0 / 3.0
            T = (
                u_cgs_physical
                * gamma_m1
                * mu
                * const.m_p.cgs.value
                / const.k_B.cgs.value
            )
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


def resolve_T_ionized_K(requested_K, files):
    """Return (T_i [K] the reference is computed at, verdict marker).

    When the requested temperature disagrees with the one measured in the run
    by more than 10% the reference describes a temperature the run never held.
    The marker returned alongside is appended to the verdict token: a banner
    printed at the top of the output does not survive a harness grepping for
    PASS/FAIL, so without it such a harness records a clean verdict reached
    against the wrong temperature.

    @param requested_K T_i [K] the build pins the ionized gas to.
    @param files Snapshot filenames, in time order.
    @return (T_i [K], "" or a " (T_i MISMATCH: ...)" verdict marker).
    """
    T_measured_K, _, _, source = measure_ionized_temperature_K(files)
    if T_measured_K is not None and abs(T_measured_K / requested_K - 1.0) > 0.1:
        print("\n" + "!" * 72)
        print(
            f"WARNING: --T-ionized-K {requested_K:.4g} K disagrees with the "
            f"temperature this run actually holds its tagged gas at "
            f"({T_measured_K:.4g} K, measured in {source})."
        )
        print(
            "Every reference curve below is computed at a temperature the "
            "run did not use, so the verdict is not meaningful. Build with the "
            "flag of the README, or pass the value the run was built with."
        )
        print("!" * 72 + "\n")
        return requested_K, (
            f" (T_i MISMATCH: reference {requested_K:.4g} K vs measured "
            f"{T_measured_K:.4g} K)"
        )
    return requested_K, ""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-s",
        "--snapshot-glob",
        default="snap/snapshot_*.hdf5",
        help="Glob pattern for the snapshots to read (default: snap/snapshot_*.hdf5)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="cosmo_stromgren_analytic_check.png",
        help="Output plot filename.",
    )
    parser.add_argument(
        "--T-ionized-K",
        type=float,
        default=1e4,
        dest="T_ionized_K",
        help="Temperature the build pins the ionized gas to, at which alpha_B "
        "and c_s are evaluated (default: 1e4).",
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
    files = sorted(glob.glob(args.snapshot_glob))
    t_sim, r_sim, _, r_now, star_mass_msun, _, _, files = read_simulated_r_hii(
        args.snapshot_glob, args.hydrogen_mass_fraction
    )
    if star_mass_msun is None:
        raise RuntimeError("Could not infer the star mass from the snapshots.")

    with h5py.File(files[0], "r") as h:
        X_H, _ = read_hydrogen_mass_fraction(
            h["Parameters"].attrs,
            h["SubgridScheme"].attrs.get("Cooling Model"),
            args.hydrogen_mass_fraction,
        )
        # The Parameters attributes are byte strings of the parameter text.
        rebuild = float(h["Parameters"].attrs["GEARFeedback:HII_rebuild_time_Myr"])
        a = float(h["Header"].attrs["Scale-factor"][0])
        u_L = h["Units"].attrs["Unit length in cgs (U_L)"][0]
        half_width = 0.5 * h["Header"].attrs["BoxSize"][0] * a * u_L * u.cm
    if rebuild <= 0:
        raise RuntimeError("The band needs a positive HII_rebuild_time_Myr.")
    rebuild = rebuild * u.Myr

    T_ionized_K, T_i_marker = resolve_T_ionized_K(args.T_ionized_K, files)
    T_ionized = T_ionized_K * u.K
    alpha_B = alpha_b_hui_gnedin(T_ionized)
    helium_fraction = 1.0 - X_H
    c_low = sound_speed_ionized(T_ionized, 1.0 / (2 * X_H + helium_fraction / 4))
    c_high = sound_speed_ionized(T_ionized, 1.0 / (2 * X_H + 3 * helium_fraction / 4))

    script_dir = os.path.dirname(os.path.abspath(__file__))
    Q_H = ionizing_photon_rate(
        load_radiation_table(files, script_dir), star_mass_msun
    ).to(1 / u.s)
    n_H, spacing = read_mean_density(files, X_H)
    R_st = stromgren_radius(Q_H, n_H, alpha_B)

    spitzer = dtype_expansion_radius(t_sim, R_st, c_low).to(u.pc)
    t_early = np.maximum(t_sim - rebuild, 0 * u.Myr)
    lower = dtype_expansion_radius(t_early, R_st, c_low)
    upper = dtype_expansion_radius(t_sim + rebuild, R_st, np.sqrt(4 / 3) * c_high)
    sigma = density_noise_radius(t_sim, R_st, c_low, spacing)

    # Liveness comes from h_hii (r_now): the ever-tagged extent keeps growing
    # by advection after the star dies.
    judged = (t_sim >= T_FIRST_MYR * u.Myr) & (spitzer <= half_width) & (r_now > 0)
    n = int(np.sum(judged))
    z = NormalDist().inv_cdf(1 - FALSE_FAIL_RATE / (2 * max(n, 1)))
    low = ((1 - STARBENCH_SPREAD) * lower - spacing - z * sigma).to(u.pc)
    high = ((1 + STARBENCH_SPREAD) * upper + spacing + z * sigma).to(u.pc)
    r_sim = r_sim.to(u.pc)

    finite = all(np.all(np.isfinite(x)) for x in (r_sim, spitzer, low, high))
    inside = (r_sim >= low) & (r_sim <= high)
    passed = finite and n >= MIN_POINTS and np.all(inside[judged])

    print(f"Star mass          : {star_mass_msun:.3f} Msun")
    print(f"Q_H                : {Q_H:.4g}")
    print(f"n_H (physical, t=0): {n_H[0]:.4g}")
    print(f"Particle spacing   : {spacing[0].to(u.pc):.3g}")
    print(f"T_ionized (applied): {T_ionized:.4g}  ->  alpha_B = {alpha_B:.4g}")
    print(f"c_s of the band    : {c_low:.4g} to {c_high:.4g}")
    print(f"Equilibrium R_st   : {R_st[0].to(u.pc):.4g}")
    print(f"HII rebuild time   : {rebuild:.4g}")
    # The composition and sound speed of the run are diagnostics only.
    mu_i, _, _ = resolve_composition(files, uses_neutral=False)
    T_measured_K = measure_ionized_temperature_K(files)[0]
    if T_measured_K is not None:
        c_measured = sound_speed_ionized(T_measured_K * u.K, mu_i)
        print(f"c_s in the run     : {c_measured:.4g} (not used by the band)")

    if n:
        z_sigma = (z * sigma[judged]).to(u.pc)
        print(
            f"Noise term         : z={z:.2f}, {z_sigma.min():.3g} to {z_sigma.max():.3g}"
        )
        low_margin = np.min(r_sim[judged] - low[judged])
        high_margin = np.min(high[judged] - r_sim[judged])
        offset = np.mean((r_sim[judged] / spitzer[judged]).decompose().value) - 1
        print(f"Smallest margin    : {low_margin:.3g} lower, {high_margin:.3g} upper")
        print(f"Mean offset from Spitzer: {offset:+.2%}")
    print(
        f"Judged snapshots: {n}, outside the band: {np.sum(~inside[judged])}, "
        f"finite: {finite}  [{'PASS' if passed else 'FAIL'}{T_i_marker}]"
    )

    t_Myr = t_sim.to(u.Myr).value
    fig, ax = plt.subplots()
    ax.fill_between(t_Myr, low.value, high.value, alpha=0.25, label="Pass band")
    ax.plot(t_Myr, spitzer.value, "--", label="Spitzer (1978)")
    ax.plot(t_Myr, r_sim.value, "o-", ms=3, label="Simulation ($r_{hii}$, physical)")
    if n:
        ax.axvspan(
            t_Myr[judged][0],
            t_Myr[judged][-1],
            color="grey",
            alpha=0.1,
            label="Judged window",
        )
    ax.set_ylim(0, 1.4 * half_width.to(u.pc).value)
    ax.set_xlabel("Time [Myr]")
    ax.set_ylabel("HII region radius [pc] (physical)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(args.output, dpi=200)
    print(f"Plot saved to {args.output}")

    if not passed or T_i_marker:
        sys.exit(1)


if __name__ == "__main__":
    main()
