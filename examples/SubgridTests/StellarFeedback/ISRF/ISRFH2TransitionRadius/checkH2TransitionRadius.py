#!/usr/bin/env python3
"""Check the H2 transition radius of a run against an offline straight-ray solution.

The transition radius is the distance from the star at which half of the hydrogen
is in H2. The reference evolves the H2 fraction along one ray from the star, with
the H2 column summed along that ray, from the start value of the run. It takes
from the run only the gas density, the atomic gas temperature and the star
luminosities.

Pass bar: the run must lie closer to the reference than the same solution with
the local Jeans length column, by more than MARGIN_DEX.

Exit status: 0 pass, 1 failed bar, 2 missing input, 3 non-finite value, 4 void run.
"""

import argparse
import ctypes
import glob
import os
import re
import sys

import h5py
import matplotlib
import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp

sys.path.insert(
    0,
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../")
    + "GEAR_ICs_and_SCRIPTS",
)
from checkH2Attenuation import K_B, M_H, shielding  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

MARGIN_DEX = 0.010  # radii closer than this are counted as a tie
WINDOW_MYR = (2.45, 2.75)

PC = 3.0856775814913673e18  # cm
MYR = 3.15576e13  # s
C_LIGHT = 2.99792458e10  # cm/s
M_PROTON = 1.67262192369e-24  # g
G_NEWTON = 6.674e-8  # cm^3 g^-1 s^-2
HABING_FLUX = 1.6e-3  # erg cm^-2 s^-1
X_H = 0.76
Z_SUN_DUST = 0.01295  # metal mass fraction of a dust-to-gas ratio of 1
SIGMA_D_PE = 9e-22  # dust cross-section per H at that ratio, cm^2 (radiation.h)
SIGMA_D_LW = 1.5e-21
KAPPA_LW = 1.4425e-7  # H2 photodissociation rate per unit LW energy, cm^2 erg^-1
T_CMB = 2.725  # K


class CheckError(Exception):
    """A run that cannot be judged, with the exit status to report."""

    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def require_finite(name, *arrays):
    if not all(np.all(np.isfinite(a)) for a in arrays):
        raise CheckError(3, f"non-finite value in {name}")


def read_snapshot(filename):
    """Return the gas and star quantities of one snapshot in cgs units."""
    with h5py.File(filename, "r") as f:
        units = f["Units"].attrs
        unit_mass = units["Unit mass in cgs (U_M)"][0]
        unit_length = units["Unit length in cgs (U_L)"][0]
        unit_time = units["Unit time in cgs (U_t)"][0]
        unit_energy = (unit_length / unit_time) ** 2  # per unit mass
        gas, star = f["PartType0"], f["PartType4"]

        box = f["Header"].attrs["BoxSize"][0]
        d = gas["Coordinates"][:] - star["Coordinates"][0]
        d -= box * np.round(d / box)
        rho = gas["Densities"][:].astype(float) * unit_mass / unit_length**3
        species = {
            name: gas[name][:].astype(float)
            for name in ("HI", "HII", "H2I", "HeI", "HeII", "HeIII")
        }
        hydrogen = species["HI"] + species["HII"] + species["H2I"]
        mu = 1.0 / (
            species["HI"]
            + 2 * species["HII"]
            + species["H2I"] / 2
            + species["HeI"] / 4
            + species["HeII"] / 2
            + 3 * species["HeIII"] / 4
        )
        u = gas["InternalEnergies"][:].astype(float) * unit_energy
        luminosity = unit_mass * unit_length**2 / unit_time**3
        out = dict(
            t=float(f["Header"].attrs["Time"][0]) * unit_time,
            box=box * unit_length,
            r=np.linalg.norm(d, axis=1) * unit_length,
            h=np.median(gas["SmoothingLengths"][:]) * unit_length,
            x2=species["H2I"] / 2 / hydrogen,
            n_H=rho * hydrogen / M_PROTON,
            T=(2.0 / 3.0) * u * mu * M_PROTON / K_B,
            Z=gas["MetalMassFractions"][:, -1].astype(float),
            E_PE=gas["PESpecificEnergies"][:] * unit_energy * rho,
            E_LW=gas["LWSpecificEnergies"][:] * unit_energy * rho,
            L_PE=float(star["PELuminosities"][0]) * luminosity,
            L_LW=float(star["LWLuminosities"][0]) * luminosity,
        )
    require_finite(filename, *out.values())
    return out


def first_crossing(r, f_h2, level=0.5):
    """Return the radius where f_h2 first reaches level (NaN if it never does)."""
    i = np.argmax(f_h2 >= level)
    if i == 0:
        return np.nan
    return float(
        np.exp(np.interp(level, f_h2[i - 1 : i + 1], np.log(r[i - 1 : i + 1])))
    )


def shell_medians(r, values, edges, min_count=20):
    """Return the centres and medians of the radial shells with enough particles."""
    centres, medians = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        inside = (r >= a) & (r < b)
        if inside.sum() >= min_count:
            centres.append(0.5 * (a + b))
            medians.append(np.median(values[inside]))
    return np.array(centres), np.array(medians)


def run_profile(snap):
    """Return the median H2 fraction 2 n_H2 / n_H of the run against radius.

    The shells are h/2 wide and stop at L/2 - 2h, beyond which the periodic
    images of the star matter.
    """
    h = snap["h"]
    edges = np.arange(0.5 * h, snap["box"] / 2 - 2 * h, 0.5 * h)
    return shell_medians(snap["r"], 2 * snap["x2"], edges)


def dust_temperature(library, T_gas, n_H, G_0, dust_ratio):
    """Return the dust temperature [K] that the cooling library solves for."""
    m_h = 1.67262171e-24
    fgr = 0.009387
    gas_grain = (
        dust_ratio
        * 1.2e-31
        * 1e3**-0.5
        * T_gas**0.5
        * (1 - 0.8 * np.exp(-75.0 / T_gas))
        / m_h
    )
    T = np.array(
        [
            library.geajay_solve_dust_temperature(
                T_gas, n_H, gas_grain, g * 3.9e-24 / m_h / fgr, T_CMB
            )
            for g in G_0
        ]
    )
    require_finite("dust temperature", T)
    return T


def mean_molecular_weight(x2):
    y_he = (1 - X_H) / (4 * X_H)
    return (1 + 4 * y_he) / (1 - x2 + y_he)


def radial_light(snap, n_H, dust_ratio, r):
    """Return E_PE and E_LW [erg cm^-3] of the star at the radii r, dust only."""
    column = dust_ratio * n_H * r
    dilution = 4 * np.pi * r**2 * C_LIGHT
    return (
        snap["L_PE"] / dilution * np.exp(-SIGMA_D_PE * column),
        snap["L_LW"] / dilution * np.exp(-SIGMA_D_LW * column),
    )


def stored_light(snap, r):
    """Return E_PE and E_LW at the radii r from shell medians of the run."""
    edges = np.arange(0.08 * PC, snap["box"] / 2, 0.04 * PC)
    out = []
    for name in ("E_PE", "E_LW"):
        centres, medians = shell_medians(snap["r"], snap[name], edges)
        lit = medians > 0
        out.append(np.exp(np.interp(r, centres[lit], np.log(medians[lit]))))
    return out


def solve_h2(library, snap, inputs, light="point source", column="ray"):
    """Return the radii and 2 n_H2 / n_H of the offline solution at the snapshot time.

    column is "ray" (H2 column summed from the star) or "Jeans" (local H2 density
    times the local Jeans length).
    """
    n_H, T_atomic, dust_ratio = inputs["n_H"], inputs["T_atomic"], inputs["dust"]
    r = np.geomspace(3e17, 1.6e19, 1000)
    dr = np.gradient(r)
    if light == "point source":
        E_PE, E_LW = radial_light(snap, n_H, dust_ratio, r)
    else:
        E_PE, E_LW = stored_light(snap, r)
    G_0 = C_LIGHT * (E_PE + E_LW) / HABING_FLUX
    T_dust = dust_temperature(library, T_atomic, n_H, G_0, dust_ratio)
    dissociation = KAPPA_LW * C_LIGHT * E_LW
    rho = n_H * M_H / X_H
    # H2 formation on dust (Omukai 2000), the part that does not depend on x2
    dust_formation = 6.0e-17 * dust_ratio / (1 + np.exp(7.5e2 * (1 / 75 - 1 / T_dust)))

    def rate(t, x):
        x = np.clip(x, 1e-14, 0.5)
        mu = mean_molecular_weight(x)
        T = T_atomic * mu / mean_molecular_weight(0.0)
        if column == "ray":
            N_H2 = n_H * (np.cumsum(x * dr) - 0.5 * x * dr)
        else:
            jeans = np.sqrt((5.0 / 3.0) * np.pi * K_B * T / (G_NEWTON * M_H * rho * mu))
            N_H2 = x * n_H * jeans
        formation = (
            dust_formation
            * np.sqrt(T / 300.0)
            / (1 + 4e-2 * np.sqrt(T + T_dust) + 2e-3 * T + 8e-6 * T**2)
        )
        f_shield = shielding(N_H2, T, rho / (mu * M_H))
        return formation * n_H * (1 - 2 * x) - dissociation * f_shield * x

    solution = solve_ivp(
        rate,
        (0, snap["t"]),
        np.full(len(r), inputs["x2_start"]),
        method="BDF",
        jac_sparsity=sparse.identity(len(r)) if column == "Jeans" else None,
        rtol=1e-6,
        atol=1e-14,
    )
    if not solution.success:
        raise CheckError(4, f"offline solver failed: {solution.message}")
    require_finite("offline solution", solution.y[:, -1])
    return r, 2 * solution.y[:, -1]


def parameter(text, key):
    found = re.findall(rf"^\s*{key}:\s*(\S+)", text, re.M)
    if len(found) != 1:
        raise CheckError(2, f"{key} not found once in used_parameters.yml")
    return found[0]


def check_run(run_dir, library):
    """Return True when the run in run_dir meets the bar."""
    with open(os.path.join(run_dir, "used_parameters.yml")) as f:
        used = f.read()
    for key in ("with_radiative_cooling", "ISRF_LW_population_dissociation"):
        if parameter(used, key) != "0":
            raise CheckError(4, f"the reference assumes {key}: 0")

    files = sorted(glob.glob(os.path.join(run_dir, "snap", "snapshot_*[0-9].hdf5")))
    if not files:
        raise CheckError(2, f"no snapshot in {run_dir}/snap")
    x2_start = float(np.median(read_snapshot(files[0])["x2"]))
    window = [
        s
        for s in map(read_snapshot, files[1:])
        if WINDOW_MYR[0] <= s["t"] / MYR <= WINDOW_MYR[1]
    ]
    if len(window) < 3:
        raise CheckError(
            4, f"{len(window)} snapshots in {WINDOW_MYR} Myr, need 3 (run to the end)"
        )

    atomic = np.concatenate([s["T"][s["x2"] < 1e-3] for s in window])
    if len(atomic) <= 50:
        raise CheckError(4, "too little atomic gas to read its temperature")
    inputs = dict(
        x2_start=x2_start,
        T_atomic=float(np.median(atomic)),
        n_H=float(np.median(window[-1]["n_H"])),
        dust=float(np.median(window[-1]["Z"])) / Z_SUN_DUST,
    )

    shifts = {"run": [], "Jeans": [], "stored light": []}
    print("t [Myr]  r_run [pc]  r_ref [pc]  r_Jeans [pc]")
    for snap in window:
        centres, f_h2 = run_profile(snap)
        r_run = first_crossing(centres, f_h2)
        reference = solve_h2(library, snap, inputs)
        jeans = solve_h2(library, snap, inputs, column="Jeans")
        stored = solve_h2(library, snap, inputs, light="stored")
        r_ref, r_jeans, r_stored = (
            first_crossing(*s) for s in (reference, jeans, stored)
        )
        if not np.all(np.isfinite([r_run, r_ref, r_jeans, r_stored])):
            raise CheckError(
                4,
                f"no transition radius at t = {snap['t'] / MYR:.2f} Myr (run "
                f"{r_run / PC:.3f}, reference {r_ref / PC:.3f}, Jeans "
                f"{r_jeans / PC:.3f}, stored light {r_stored / PC:.3f} pc)",
            )
        print(
            f"{snap['t'] / MYR:7.2f}  {r_run / PC:10.4f}  {r_ref / PC:10.4f}"
            f"  {r_jeans / PC:12.4f}"
        )
        shifts["run"].append(np.log10(r_run / r_ref))
        shifts["Jeans"].append(np.log10(r_jeans / r_ref))
        shifts["stored light"].append(np.log10(r_run / r_stored))

    run, jeans_shift, stored_shift = (float(np.median(v)) for v in shifts.values())
    plot_profiles(
        os.path.join(run_dir, "h2_transition_radius.png"),
        {
            "run": (centres, f_h2),
            "straight ray": reference,
            "Jeans length column": jeans,
        },
    )
    print(f"Shift of the run against the reference:  {run:+.4f} dex")
    print(f"Shift of the Jeans length column:        {jeans_shift:+.4f} dex")
    print(
        f"Run against a reference fed its own LW light (not scored): "
        f"{stored_shift:+.4f} dex"
    )
    bar = abs(jeans_shift) - MARGIN_DEX
    passed = abs(run) < bar
    print(
        f"{'PASS' if passed else 'FAIL'}: |run shift| = {abs(run):.4f} dex, "
        f"bar |Jeans shift| - {MARGIN_DEX} = {bar:.4f} dex"
    )
    return passed


def plot_profiles(filename, profiles):
    """Plot the H2 fraction against radius for the run and the offline solutions."""
    plt.figure(figsize=(6, 4))
    for label, (r, f_h2) in profiles.items():
        plt.plot(r / PC, f_h2, "o" if label == "run" else "-", ms=3, label=label)
    plt.axhline(0.5, color="grey", lw=0.5)
    plt.xlim(0, profiles["run"][0][-1] / PC)
    plt.ylim(0, 1)
    plt.xlabel("distance from the star [pc]")
    plt.ylabel(r"$2 n_{\rm H_2} / n_{\rm H}$")
    plt.legend()
    plt.tight_layout()
    plt.savefig(filename, dpi=150)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("run_dir", nargs="?", default=".")
    parser.add_argument(
        "--geajay-lib", required=True, help="libgeajay.so that the run loaded"
    )
    options = parser.parse_args()

    try:
        library = ctypes.CDLL(options.geajay_lib)
        library.geajay_solve_dust_temperature.restype = ctypes.c_double
        library.geajay_solve_dust_temperature.argtypes = [ctypes.c_double] * 5
        passed = check_run(options.run_dir, library)
    except CheckError as error:
        print(f"REFUSED: {error}")
        sys.exit(error.status)
    except (OSError, KeyError, AttributeError) as error:
        print(f"REFUSED: missing input: {error}")
        sys.exit(2)
    except Exception as error:
        # Python exits with 1 on an uncaught error, the status of a failed bar
        print(f"REFUSED: cannot judge the run: {error!r}")
        sys.exit(4)
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
