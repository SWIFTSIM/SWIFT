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
Compare the radial momentum of the gas around a star that pushes it with
radiation pressure only against the momentum-driven shell of the same
luminosity:

    dp/dt = (1 + tau_IR) L_bol / c,   tau_IR = kappa_IR rho_0 R / 3
    d(R^4)/dt = 3 p / (pi rho_0)      (i.e. (4/3) pi rho_0 R^3 dR/dt = p)

At tau_IR = 0 this is R^4 = 3 L_bol t^2 / (2 pi rho_0 c), Krumholz & Matzner
(2009, ApJ 703, 1352), Eq. 11 at k_rho = 0. The ultraviolet absorbed fraction
is 1: the uniform medium is opaque to the star's continuum.

The check passes if the total radial momentum stays within --tol of this
reference in every snapshot of the time window. It exits with status 1 if it
does not, if a value is not finite, or if the run stops before the window ends.
"""

import argparse
import glob
import os
import sys

import h5py
import numpy as np
from scipy.integrate import solve_ivp

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from radiation_table_reader import load_radiation_table

# src/feedback/GEAR/radiation_pressure.c, per unit Z/Zsun.
KAPPA_IR_CGS = 10.0
C_LIGHT_CGS = 2.99792458e10
MSUN_CGS = 1.988409870698051e33
MYR_CGS = 3.15576e13
KM_S_CGS = 1.0e5


def load_snapshot(path):
    """Return the time [s] and the gas radial momentum about the star [g cm/s]."""
    with h5py.File(path, "r") as f:
        units = f["Units"].attrs
        unit_length = float(units["Unit length in cgs (U_L)"][0])
        unit_mass = float(units["Unit mass in cgs (U_M)"][0])
        unit_time = float(units["Unit time in cgs (U_t)"][0])
        box = f["Header"].attrs["BoxSize"][0]
        time = float(f["Header"].attrs["Time"][0]) * unit_time
        dx = f["PartType0/Coordinates"][:] - f["PartType4/Coordinates"][0]
        v = f["PartType0/Velocities"][:].astype(np.float64)
        m = f["PartType0/Masses"][:].astype(np.float64)

    dx -= box * np.round(dx / box)
    r = np.maximum(np.linalg.norm(dx, axis=1), 1e-30)
    momentum = np.sum(m * np.sum(v * dx, axis=1) / r)

    return time, momentum * unit_mass * unit_length / unit_time


def load_inputs(files):
    """Return the ambient density [g/cm^3], Z/Zsun and L_bol [erg/s] of a run."""
    with h5py.File(files[0], "r") as f:
        units = f["Units"].attrs
        unit_length = float(units["Unit length in cgs (U_L)"][0])
        unit_mass = float(units["Unit mass in cgs (U_M)"][0])
        box = f["Header"].attrs["BoxSize"][0]
        gas_mass = np.sum(f["PartType0/Masses"][:].astype(np.float64))
        star_mass_msun = float(f["PartType4/Masses"][0]) * unit_mass / MSUN_CGS
        metallicity = float(f["Parameters"].attrs["GEARChemistry:initial_metallicity"])

    table = load_radiation_table(files, os.path.dirname(os.path.abspath(__file__)))
    rho_0 = gas_mass * unit_mass / (box * unit_length) ** 3

    return rho_0, metallicity, table.luminosity_erg_s(star_mass_msun)


def reference_momentum(times, rho_0, metallicity, luminosity):
    """Integrate the shell equations and return the momentum at `times`."""
    kappa = KAPPA_IR_CGS * metallicity

    def rhs(_, y):
        momentum, radius4 = y
        radius = max(radius4, 0.0) ** 0.25
        return [
            (1.0 + kappa * rho_0 * radius / 3.0) * luminosity / C_LIGHT_CGS,
            3.0 * momentum / (np.pi * rho_0),
        ]

    solution = solve_ivp(
        rhs, (0.0, times[-1]), [0.0, 0.0], t_eval=times, rtol=1e-9, atol=1e-30
    )
    if solution.status != 0:
        raise RuntimeError(solution.message)

    return solution.y[0]


def plot(times_myr, momentum, reference, args):
    """Plot the momentum against the reference and the tolerance band."""
    unit = MSUN_CGS * KM_S_CGS
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(times_myr, momentum / unit, "o-", ms=3, label="simulation")
    ax.plot(times_myr, reference / unit, "k--", label="analytic")
    ax.fill_between(
        times_myr,
        reference * (1 - args.tol) / unit,
        reference * (1 + args.tol) / unit,
        color="grey",
        alpha=0.3,
        label=f"{args.tol:.0%} tolerance",
    )
    ax.axvspan(*args.window, color="khaki", alpha=0.3, label="compared window")
    ax.set_xlabel("Time [Myr]")
    ax.set_ylabel(r"Radial momentum [M$_\odot$ km/s]")
    ax.legend()
    fig.tight_layout()
    fig.savefig(args.output, dpi=150)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("-s", "--snapshot-glob", default="snap/snapshot_*.hdf5")
    parser.add_argument("-o", "--output", default="shell_expansion_check.png")
    parser.add_argument(
        "--tol",
        type=float,
        default=0.10,
        help="Relative tolerance (default: 0.10, a stated choice, not derived "
        "from a mechanism; gaps of 0.030 and 0.065 pass, 0.128 fails).",
    )
    parser.add_argument(
        "--window",
        type=float,
        nargs=2,
        default=(0.2, 0.5),
        help="Compared time window in Myr (default: 0.2 0.5).",
    )
    args = parser.parse_args()

    files = sorted(glob.glob(args.snapshot_glob))
    if not files:
        sys.exit(f"FAIL: no snapshot matches {args.snapshot_glob!r}")

    times, momentum = np.array([load_snapshot(f) for f in files]).T
    reference = reference_momentum(times, *load_inputs(files))
    times_myr = times / MYR_CGS
    plot(times_myr, momentum, reference, args)

    start, end = args.window
    if times_myr[-1] < 0.999 * end:
        sys.exit(f"FAIL: the run stops at {times_myr[-1]:.3f} Myr, before {end} Myr")

    window = (times_myr >= 0.999 * start) & (times_myr <= 1.001 * end)
    if not window.any():
        sys.exit("FAIL: no snapshot inside the window")

    ratio = momentum[window] / reference[window]
    if not np.isfinite(ratio).all():
        sys.exit("FAIL: non-finite momentum ratio")

    worst = np.max(np.abs(ratio - 1.0))
    passed = worst <= args.tol
    print(
        f"{'PASS' if passed else 'FAIL'}: momentum over reference from "
        f"{ratio.min():.3f} to {ratio.max():.3f} between {start} and {end} Myr "
        f"(worst deviation {worst:.3f}, tolerance {args.tol:.2f})"
    )
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
