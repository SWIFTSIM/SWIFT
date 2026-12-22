#!/usr/bin/env python3
"""Check the transported H2 column of the ISRF on the three H2 fixtures.

Subcommands
-----------
starlit     Transmission at depth against the shielding function (star-lit box).
twosource   Two stars whose lights never share a slot: the two-star run is the sum of the
            one-star runs, and each star's column follows the straight ray.
merge       Two stars in line with a receiver: the lights merge in one slot, and the merged
            transmission stays between the separate shares and 1 / w_l times them.
velocity    Reset of the carried column by a velocity shift.
parity      Per-particle comparison of two runs (two ranks, or restart).
stale_key   The removed key GeajayCooling:h2_transported_lw_rate_shielding is ignored.

Exit codes
----------
0 all checks passed
1 a bar failed
2 a required file, field or key is missing
3 a value is not finite
4 the run is void: a premise or a positive control is not met
5 parity only: the comparison passed without a counters file, so the premises of the
  run (foreign bookings, refits) were not checked

A missing field, a void run and a non-finite value never pass and never crash.

The shielding function is the fit of the design: x = N_H2 / 5e14 cm^-2,
b_5 = sqrt(2 k T / m_H2) / (1 km/s), f = 0.965 / (1 + x / b_5)^alpha +
0.035 exp(-8.5e-4 sqrt(1 + x)) / sqrt(1 + x), with alpha from the temperature
and density fit of Wolcott-Green and Haiman (2019). The density is floored
at 1e-8 cm^-3 as in the module. The expected transmission is f(N) / f(0).
"""

import argparse
import itertools
import json
import math
import os
import re
import sys
from typing import Dict, Iterator, List, Optional, Tuple

import h5py
import numpy as np

EXIT_OK, EXIT_BAR, EXIT_MISSING, EXIT_NONFINITE, EXIT_VOID, EXIT_REDUCED = (
    0,
    1,
    2,
    3,
    4,
    5,
)

K_B = 1.380649e-16
M_H = 1.6735575e-24
M_PROTON = 1.67262192369e-24
C_LIGHT = 2.99792458e10
SIGMA_DUST_LW = 1.5e-21  # cm^2 per H nucleon at a Milky-Way dust-to-gas ratio
MU_H = 1.4  # gas mass per H nucleon, in proton masses, of the dust opacity
SOLAR_METALS_OF_PARAMETER = 0.02  # GEARChemistry:initial_metallicity is in these units
DUST_SCALE_METALS = 0.01295  # metal fraction of a dust-to-gas ratio of 1, linear model
DUST_SCALE_RATIO = 0.009387  # DustToGasRatios of a Milky-Way dust-to-gas ratio
FLOAT32_EPS = 2.0**-24
MERGE_POINT_RTOL = 1e-5
FROZEN_H2_REL = 1e-3
TEMPERATURE_REL = 0.05
THIN_COLUMN_CM2 = 1e17
WIDTH_RESET = 3.0
KERNEL_GAMMA = 1.9364916731  # Wendland C2 support radius in units of h
PARITY_COLUMN = "LWLineH2ColumnDensities"

SPECIES_MASS_NUMBER = {
    "HI": 1.0,
    "HII": 1.0,
    "HM": 1.0,
    "HeI": 4.0,
    "HeII": 4.0,
    "HeIII": 4.0,
    "H2I": 2.0,
    "H2II": 2.0,
    "DI": 2.0,
    "DII": 2.0,
    "HDI": 3.0,
}
ELECTRONS_PER_MASS = {
    "HII": 1.0,
    "HeII": 0.25,
    "HeIII": 0.5,
    "H2II": 0.5,
    "DII": 0.5,
    "HM": -1.0,
}
REQUIRED_LW = (
    "LWSpecificEnergies",
    "LWDissociatingSpecificEnergies",
    "LWLineTransmissions",
)
REQUIRED_OWN = (
    "LWOwnSpecificEnergies",
    "LWOwnDissociatingSpecificEnergies",
)
REQUIRED_COLUMN = (PARITY_COLUMN,)
REQUIRED_KERNEL = ("Masses", "Velocities")
FLOAT32_TINY = float(np.finfo(np.float32).tiny)
# The values of GEARFeedback:ISRF_cooling_field that the starlit gate can test
COOLING_FIELDS = (
    "kernel_mean",
    "own_field",
    "own_transmission",
    "log_mean_transmission",
)
# Bar of the own_transmission identity, in double roundings. D: reciprocal and two products
# in the code (-freciprocal-math). LWLineTransmissions: a reciprocal and a product more.
# The check: one ratio, one product (D only) and one division in the log deviation. The
# longest chain is 7 for T and 6 for D.
OWN_TRANSMISSION_BAR = 7.0 * 2.0**-53
# Bar of T = D / E with own_field, in double roundings: a reciprocal and a product in the
# code, one division in the check. E and D themselves are copies of the own fields.
OWN_FIELD_T_BAR = 3.0 * 2.0**-53
LN_TRANSMISSION_CLIP = 3.0  # RADIATION_PACKET_LN_TRANSMISSION_CLIP
# exp, log and products in double, in the code and in the check
LOG_MEAN_DOUBLE_TERM = 32.0 * 2.0**-53
KERNEL_WEIGHT_AT_ZERO = 21.0 / (2.0 * math.pi * KERNEL_GAMMA**3)
# Piecewise polynomial of src/kernel_hydro.h for Wendland C2 in 3D: W = Horner(c, t) with t = u - origin
# on the interval index = int(u * 4 / gamma_code); the last interval ends at the support gamma_code.
KERNEL_CODE_GAMMA = 1.9364917278289795
KERNEL_POLY_ORIGIN = np.array(
    [
        0.0,
        0.9682458639144897,
        1.4523687362670898,
        1.9364917278289795,
        1.9364917278289795,
    ]
)
KERNEL_POLY_COEFFS = np.array(
    [
        [
            0.0676042888394359,
            -0.4909317978874823,
            1.2675804873830907,
            -1.2273295640873905,
            0.0,
            0.4602486125460297,
        ],
        [
            0.0676042888394359,
            -0.16364393262916077,
            0.0,
            0.3068323910218476,
            -0.2970891935218974,
            0.08629661485238058,
        ],
        [
            0.0676042888394359,
            -2.014764810783741e-08,
            -0.15844756092288392,
            0.15341622384355558,
            -0.055704242073993125,
            0.007191387891262731,
        ],
        [0.0676042888394359, 0.16364393262916077, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    ]
)
# Relative error of u = r / h in float, in units of eps32, after the float positions dx: the
# subtraction of the two float positions (1 eps in r), r^2 as three products and two sums (3 eps in
# r^2, so 1.5 in r), sqrtf (1 eps), the product with the reciprocal of h under -freciprocal-math
# (2 eps): 1 + 1.5 + 1 + 2, rounded up.
ARGUMENT_ROUNDING_EPS = 6.0
# Absolute error of u from the float positions, in units of eps32 C / h. The force loops cast
# (x - loc) to float for each particle, with loc the corner of the cell of pj (shifted for a periodic
# pair), so the cast error of a coordinate is eps32 |x - loc|, not eps32 r. For a pair of adjacent
# cells of width C, |x_i - loc_j| < 2 C and |x_j - loc_j| < C on each axis, so one component of dx
# is off by at most 3 C eps32 and the vector by sqrt(3) times that.
POSITION_ROUNDING_COEFF = 3.0 * math.sqrt(3.0)
KERNEL_NAME = "Wendland C2"
TIME_RTOL = 1e-5
REQUIRED_GAS = (
    "ParticleIDs",
    "Coordinates",
    "SmoothingLengths",
    "Densities",
    "InternalEnergies",
    "H2I",
) + tuple(SPECIES_MASS_NUMBER)
FACE_MARGIN = 1e-6


class GateExit(Exception):
    """Stop the gate with an exit class and a message."""

    def __init__(self, code: int, message: str):
        super().__init__(message)
        self.code = code
        self.message = message


class Report:
    """Collect named checks and print one line for each."""

    def __init__(self) -> None:
        self.failed: List[str] = []

    def check(self, name: str, ok: bool, detail: str) -> None:
        print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")
        if not ok:
            self.failed.append(name)

    @staticmethod
    def info(name: str, detail: str) -> None:
        print(f"INFO  {name}: {detail}")

    @staticmethod
    def reading(name: str, detail: str) -> None:
        print(f"READ  {name}: {detail}  (printed only, no exit code)")

    def exit_code(self) -> int:
        return EXIT_BAR if self.failed else EXIT_OK


def shielding(n_h2: np.ndarray, temp: np.ndarray, dens_cm3: np.ndarray) -> np.ndarray:
    """Return the H2 line shielding function f_sh(N) of the design.

    Parameters
    ----------
    n_h2 : np.ndarray
        H2 column in cm^-2.
    temp : np.ndarray
        Gas temperature in K.
    dens_cm3 : np.ndarray
        Gas density in cm^-3 (H atoms), floored at 1e-8.
    """
    n_h2, temp, dens_cm3 = np.broadcast_arrays(
        np.asarray(n_h2, float), np.asarray(temp, float), np.asarray(dens_cm3, float)
    )
    x = n_h2 / 5e14
    b5 = np.sqrt(2.0 * K_B * temp / (2.0 * M_H)) / 1e5
    tp = np.log10(np.clip(temp, 100.0, 8000.0))
    npr = np.log10(np.clip(dens_cm3, 1e-8, 1e7))
    alpha = (0.8711 * tp - 1.928) * np.exp(-0.2856 * npr) + (-0.9639 * tp + 3.892)
    f = 0.965 / (1.0 + x / b5) ** alpha + 0.035 * np.exp(
        -8.5e-4 * np.sqrt(1.0 + x)
    ) / np.sqrt(1.0 + x)
    return np.minimum(f, 1.0)


def transmission(n_h2, temp, dens_cm3):
    """Return f_sh(N) / f_sh(0), the expected line transmission."""
    return shielding(n_h2, temp, dens_cm3) / shielding(0.0, temp, dens_cm3)


def log_slope(n_h2, temp, dens_cm3, rel: float = 1e-3):
    """Return |d ln f_sh / d ln N| by a central difference in ln N."""
    n_h2 = np.asarray(n_h2, float)
    hi = shielding(n_h2 * (1.0 + rel), temp, dens_cm3)
    lo = shielding(n_h2 * (1.0 - rel), temp, dens_cm3)
    return np.abs(np.log(hi / lo) / (np.log1p(rel) - np.log1p(-rel)))


def column_for_transmission(target: float, temp: float, dens_cm3: float) -> float:
    """Return the column where the transmission equals target (bisection in ln N)."""
    lo, hi = math.log(1e8), math.log(1e24)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if float(transmission(math.exp(mid), temp, dens_cm3)) > target:
            lo = mid
        else:
            hi = mid
    return math.exp(0.5 * (lo + hi))


def load_json(path: Optional[str], what: str) -> dict:
    if path is None:
        raise GateExit(EXIT_MISSING, f"{what} is required and was not given")
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError) as err:
        raise GateExit(EXIT_MISSING, f"{what} {path} is missing or unreadable: {err}")


def load_snapshot(path: str, fields: Tuple[str, ...]) -> Dict[str, np.ndarray]:
    """Read the gas fields, the box size and the units of a snapshot.

    Raises
    ------
    GateExit
        With EXIT_MISSING on an absent file or field.
    """
    try:
        f = h5py.File(path, "r")
    except OSError as err:
        raise GateExit(EXIT_MISSING, f"snapshot {path} cannot be opened: {err}")
    with f:
        if "PartType0" not in f:
            raise GateExit(EXIT_MISSING, f"{path} has no PartType0")
        missing = [k for k in fields if k not in f["PartType0"]]
        if missing:
            raise GateExit(EXIT_MISSING, f"{path} lacks the fields {missing}")
        out = {k: np.asarray(f["PartType0"][k][:], dtype=np.float64) for k in fields}
        out["box"] = np.asarray(f["Header"].attrs["BoxSize"], float)[0]
        scheme = f["HydroScheme"].attrs if "HydroScheme" in f else {}
        kernel = (
            np.asarray(scheme["Kernel function"]).ravel()[0]
            if "Kernel function" in scheme
            else None
        )
        out["kernel_name"] = kernel.decode() if isinstance(kernel, bytes) else kernel
        cells = f["Cells/Meta-data"].attrs if "Cells/Meta-data" in f else {}
        out["cell_width"] = (
            float(np.max(np.asarray(cells["size"], float))) if "size" in cells else None
        )
        out["time"] = (
            float(np.asarray(f["Header"].attrs["Time"]).ravel()[0])
            if "Time" in f["Header"].attrs
            else float("nan")
        )
        out["unit_length"] = float(
            np.asarray(f["Units"].attrs["Unit length in cgs (U_L)"]).ravel()[0]
        )
        out["unit_mass"] = float(
            np.asarray(f["Units"].attrs["Unit mass in cgs (U_M)"]).ravel()[0]
        )
        out["unit_time"] = float(
            np.asarray(f["Units"].attrs["Unit time in cgs (U_t)"]).ravel()[0]
        )
    if "InternalEnergies" in out:
        out["Temperatures"] = temperature_from_energy(out)
    return out


def temperature_from_energy(snap: dict) -> np.ndarray:
    """Return T = (2/3) u mu m_H / k_B in K, with mu from the species mass fractions.

    The species fractions of the snapshot sum to slightly more than 1 (H2 is added on top
    of HI), so mu is a first estimate; calibrate_temperatures() scales it to the IC.
    """
    n_per_mass = sum(snap[k] / a for k, a in SPECIES_MASS_NUMBER.items())
    n_per_mass = n_per_mass + sum(c * snap[k] for k, c in ELECTRONS_PER_MASS.items())
    mu = 1.0 / n_per_mass
    u_cgs = snap["InternalEnergies"] * (snap["unit_length"] / snap["unit_time"]) ** 2
    return (2.0 / 3.0) * u_cgs * mu * M_H / K_B


def calibrate_temperatures(first: dict, last: dict, params: dict, rep: Report) -> None:
    """Scale both temperature arrays so that the first snapshot has SPH:initial_temperature.

    The code sets the initial energy with its own mean molecular weight; the estimate of
    temperature_from_energy() differs from it by a constant factor. The factor cancels in
    the temperature premise, and it is applied to the fit.
    """
    key = "SPH:initial_temperature"
    if key not in params:
        rep.info("temperature scale", f"{key} not in the parameters: factor 1")
        return
    t_init = float(params[key])
    scale = t_init / float(np.median(first["Temperatures"]))
    first["Temperatures"] = first["Temperatures"] * scale
    last["Temperatures"] = last["Temperatures"] * scale
    rep.info(
        "temperature scale",
        f"first snapshot median T estimate scaled by {scale:.5f} to the initial temperature {t_init:g} K",
    )


def check_box_faces(snap: dict, extra: Optional[np.ndarray] = None) -> None:
    """Refuse a snapshot with a coordinate within 1e-6 L of a box face.

    A gas particle on a face can leave the box by less than one ulp of L and be placed in
    a non-existing cell by SWIFT.

    Raises
    ------
    GateExit
        EXIT_VOID with 'coordinate on a box face'.
    """
    box = snap["box"]
    pos = (
        snap["Coordinates"]
        if extra is None
        else np.vstack([snap["Coordinates"], extra])
    )
    d = np.minimum(pos, box - pos)
    bad = int(np.sum(d < FACE_MARGIN * box))
    if bad:
        raise GateExit(
            EXIT_VOID,
            f"coordinate on a box face: {bad} coordinates within {FACE_MARGIN:g} L of a face (fixture IC defect)",
        )


def require_keys(table: dict, keys: Tuple[str, ...], what: str) -> None:
    """Stop with the missing-input exit when table lacks one of keys."""
    missing = [k for k in keys if k not in table]
    if missing:
        raise GateExit(EXIT_MISSING, f"{what} lacks {', '.join(missing)}")


def require_finite(label: str, **arrays: np.ndarray) -> None:
    for name, a in arrays.items():
        if not np.all(np.isfinite(a)):
            raise GateExit(
                EXIT_NONFINITE,
                f"{label}: {name} has {np.sum(~np.isfinite(a))} non-finite values",
            )


def read_params(path: str) -> dict:
    """Return used_parameters.yml as a flat dict of 'Section:key' to value."""
    flat: Dict[str, str] = {}
    section = ""
    try:
        text = open(path).read().splitlines()
    except OSError as err:
        raise GateExit(EXIT_MISSING, f"parameter file {path} is missing: {err}")
    for line in text:
        line = line.split("#")[0].rstrip()
        if not line.strip():
            continue
        if not line.startswith((" ", "\t")):
            section = line.rstrip(":").strip()
            continue
        key, _, val = line.strip().partition(":")
        flat[f"{section}:{key.strip()}"] = val.strip().strip("'\"")
    return flat


def param_equals(params: dict, key: str, expected: str, default: Optional[str]) -> bool:
    val = params.get(key, default)
    if val is None:
        raise GateExit(EXIT_MISSING, f"parameter {key} is absent and has no default")
    try:
        return float(val) == float(expected)
    except ValueError:
        return val == expected


def has_transported_column(params: dict) -> bool:
    """Return whether the run selected the transported H2 column."""
    value = params.get("GeajayCooling:h2_self_shielding", "")
    return value.startswith(
        ("transported_column_background_", "line_absorption_background_")
    )


def check_premise_parameters(
    params: dict, rep: Report, startup_log: Optional[str]
) -> None:
    """Fail the run as void if the transported-column fixture parameters are not set.

    SWIFT does not write the transported LW shielding option to used_parameters.yml: it
    sets it from GeajayCooling:h2_self_shielding, passes it to the library, and prints
    the line h2_transported_lw_rate_shielding in its start-up log, which this check
    reads.
    """
    wanted = [
        ("GEARFeedback:with_photoionization", "0", "0"),
        ("GEARFeedback:HII_couple_ionization_rate", "0", "0"),
        ("GEARFeedback:with_stellar_wind_feedback", "0", None),
        ("GEARFeedback:supernovae_efficiency", "0", None),
        ("GEARFeedback:ISRF_packet_light_speed", "unlimited", None),
    ]
    bad = [k for k, v, d in wanted if not param_equals(params, k, v, d)]
    if not has_transported_column(params):
        bad.append("GeajayCooling:h2_self_shielding")
    if bad:
        raise GateExit(
            EXIT_VOID, f"void run, premise parameters not as required: {bad}"
        )
    if startup_log is None:
        raise GateExit(EXIT_MISSING, "the check needs --startup-log")
    try:
        text = open(startup_log).read()
    except OSError as err:
        raise GateExit(EXIT_MISSING, f"start-up log {startup_log} is missing: {err}")
    if not re.search(r"h2_transported_lw_rate_shielding = 1\b", text):
        raise GateExit(
            EXIT_VOID,
            "void run, the SWIFT start-up line h2_transported_lw_rate_shielding = 1 is absent",
        )
    rep.info(
        "premise parameters",
        "HII, winds, SN off, unlimited speed, SWIFT start-up line reports background_only",
    )


def factor_bound(
    startup_log: str, population_factor: float, rep: Report
) -> Tuple[float, float]:
    """Return the range of F_MAX, the bound of the dissociation factor, from the start-up log.

    SWIFT caps the dissociating energy of the kernel mean at F_MAX times the LW energy, and
    F_MAX is exactly 1 with the population factor off. With it on, the log prints F_MAX
    with 6 significant digits (%.6g), so the range is that value plus or minus half a unit
    of its sixth digit. A log without the population lines (a build without the factor)
    gives exactly 1.

    Raises
    ------
    GateExit
        With EXIT_MISSING if the factor of the star is not 1 and the log does not report the
        population factor on with its bound; with EXIT_VOID if the factor of the star is
        above the bound.
    """
    text = open(startup_log).read()
    on = re.search(r"ISRF LW population dissociation factor \(tables\)\s*=\s*ON", text)
    found = re.search(r"ISRF LW dissociation factor bound\s*=\s*(\S+)", text)
    if on is None or found is None:
        if population_factor != 1.0:
            raise GateExit(
                EXIT_MISSING,
                f"--population-factor {population_factor} needs the start-up lines that report "
                "the population factor ON and its bound, which the log lacks",
            )
        return 1.0, 1.0
    value = float(found.group(1))
    half = 0.5 * 10.0 ** (math.floor(math.log10(value)) - 5)
    lo, hi = value - half, value + half
    if population_factor > hi:
        raise GateExit(
            EXIT_VOID,
            f"--population-factor {population_factor} is above the bound {found.group(1)} "
            "that SWIFT printed",
        )
    rep.info("dissociation factor bound", f"F_MAX in [{lo:.9g}, {hi:.9g}] from the log")
    return lo, hi


def probe_geometry(
    snap: dict, star_kpc: np.ndarray, h_cm_floor: float = 0.0
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return r (cm), h (cm) and the probe mask r < L/2 - 2h around a star."""
    box = snap["box"]
    d = snap["Coordinates"] - star_kpc[None, :]
    d -= box * np.round(d / box)
    cm = snap["unit_length"]
    r = np.linalg.norm(d, axis=1) * cm
    h = snap["SmoothingLengths"] * cm
    mask = (r > 0.0) & (r < 0.5 * box * cm - 2.0 * h)
    return r, h, mask


def gas_number_density(snap: dict) -> np.ndarray:
    """Return rho in H atoms per cm^3 (rho / m_H) in cgs."""
    return snap["Densities"] * snap["unit_mass"] / snap["unit_length"] ** 3 / M_H


def h2_column_density(snap: dict) -> np.ndarray:
    """Return n_H2 = rho X_H2 / (2 m_H) in cm^-3."""
    return (
        snap["Densities"]
        * snap["unit_mass"]
        / snap["unit_length"] ** 3
        * snap["H2I"]
        / (2.0 * M_H)
    )


def probe_premises(
    first: dict,
    last: dict,
    mask: np.ndarray,
    column: np.ndarray,
    rep: Report,
    frozen_h2: bool = True,
) -> np.ndarray:
    """Check frozen H2, the LW source and the temperature; return the read mask.

    With frozen_h2 False the per-probe H2 change is only printed: the caller states its
    own premise on the n_H2 range.

    Raises
    ------
    GateExit
        EXIT_VOID if H2 is not frozen on a read probe or no LW light was emitted.
    """
    if not np.any(last["LWSpecificEnergies"] > 0.0):
        raise GateExit(
            EXIT_VOID,
            "void run, no gas particle holds LW energy (does Z = 0 give LW light?)",
        )
    if not np.array_equal(first["ParticleIDs"], last["ParticleIDs"]):
        order0 = np.argsort(first["ParticleIDs"])
        order1 = np.argsort(last["ParticleIDs"])
        if not np.array_equal(
            first["ParticleIDs"][order0], last["ParticleIDs"][order1]
        ):
            raise GateExit(
                EXIT_VOID, "void run, the two snapshots hold different particles"
            )
        for k in ("H2I", "Temperatures", "Densities"):
            tmp = np.empty_like(first[k])
            tmp[order1] = first[k][order0]
            first[k] = tmp
    dx = np.abs(last["H2I"] - first["H2I"]) / np.maximum(first["H2I"], 1e-300)
    bad_h2 = int(np.sum(mask & (dx > FROZEN_H2_REL)))
    if not frozen_h2:
        rep.info(
            "H2 change per probe",
            f"{bad_h2} probes changed by more than {FROZEN_H2_REL} against the reference snapshot",
        )
    elif bad_h2:
        raise GateExit(
            EXIT_VOID,
            f"void run, H2 changed by more than {FROZEN_H2_REL} on {bad_h2} probes",
        )
    dt = np.abs(last["Temperatures"] - first["Temperatures"]) / first["Temperatures"]
    hot = dt > TEMPERATURE_REL
    skipped = int(np.sum(mask & hot & (column < THIN_COLUMN_CM2)))
    rep.info(
        "temperature premise",
        f"{skipped} thin probes (N < 1e17 cm^-2) skipped, T moved by more than 5 per cent",
    )
    return mask & ~(hot & (column < THIN_COLUMN_CM2))


def hop_length(counters: dict, h_cm: np.ndarray, rep: Report) -> np.ndarray:
    """Return l_hop per particle: the measured mean path, else the smoothing length."""
    if "mean_hop_path_cm" in counters:
        val = float(counters["mean_hop_path_cm"])
        rep.info(
            "l_hop", f"measured mean (d_r - d_s) of the booked shares: {val:.4g} cm"
        )
        return np.full_like(h_cm, val)
    rep.info(
        "l_hop", "packet statistics not given: the smoothing length h of each probe"
    )
    return h_cm


def read_timestep_rows(path: str) -> List[Tuple[int, float, float, int]]:
    """Return (step, time, time step, updates) for each row of a timesteps.txt.

    Raises
    ------
    GateExit
        With EXIT_MISSING if the file is unreadable.
    """
    rows = []
    try:
        with open(path) as f:
            for line in f:
                tok = line.split()
                if tok and not tok[0].startswith("#") and len(tok) >= 8:
                    rows.append(
                        (int(tok[0]), float(tok[1]), float(tok[4]), int(tok[7]))
                    )
    except (OSError, ValueError) as err:
        raise GateExit(EXIT_MISSING, f"timesteps file {path} is unreadable: {err}")
    return rows


def light_hops(first: dict, last: dict, timesteps: Optional[str] = None) -> int:
    """Return the number of light hops up to the last snapshot, one per step.

    With the timesteps file of the run (timesteps.txt), the count is the number of the
    step that ends at the last snapshot time. Without it, the count is Time_last /
    Time_first, which holds only if the first snapshot is written after step 1 and
    the step is constant. That ratio is wrong when the step is shorter than the snapshot
    interval (a step of half dt_max gives half the count), so starlit, twosource and merge require the
    file. Only the parity check calls this without it.
    This assumes that every gas particle sits on one time bin: a particle on a shorter bin
    forwards the light more than once per base step, and the gate does not check it.

    Raises
    ------
    GateExit
        EXIT_VOID when no step ends at the last snapshot time, or when the count is not
        an integer of at least 2 (ratio of the snapshot times, without the file).
    """
    if timesteps:
        t_last = last["time"]
        hit = [
            k
            for k, t, _, _ in read_timestep_rows(timesteps)
            if abs(t - t_last) <= TIME_RTOL * max(abs(t_last), 1e-300)
        ]
        if not hit or hit[-1] < 2:
            raise GateExit(
                EXIT_VOID,
                f"void run, no step of at least 2 in {timesteps} ends at the snapshot time {t_last:.7g}",
            )
        return int(hit[-1])
    ratio = last["time"] / first["time"]
    require_finite("snapshot times", time_ratio=np.array([ratio]))
    n = round(ratio)
    if n < 2 or abs(ratio - n) > 1e-3 * n:
        raise GateExit(
            EXIT_VOID,
            f"void run, time ratio of the snapshots {ratio:.6g} is not a step count of at least 2",
        )
    return int(n)


def own_transmission(
    last: dict, population_factor: float = 1.0
) -> Tuple[np.ndarray, np.ndarray]:
    """Return the own LW field of each particle and its line transmission.

    The own field is the light that crosses the particle itself, before the kernel
    mean. The kernel mean of LWLineTransmissions is a mean of the neighbours' own
    ratios weighted by their LW energy, so it differs from f(n_H2 r) by the averaging;
    the bars on the own ratio do not carry that offset.
    With GEARFeedback:ISRF_LW_population_dissociation the dissociating energy also carries
    the dissociation factor of the star, which the ratio is divided by.
    """
    own = last["LWOwnSpecificEnergies"]
    ratio = last["LWOwnDissociatingSpecificEnergies"] / np.where(own > 0, own, 1.0)
    return own, ratio / population_factor


def h2_range_premise(
    first: dict,
    last: dict,
    mask: np.ndarray,
    rep: Report,
) -> Tuple[float, float]:
    """Return the n_H2 range of the probe domain over the reference and the last snapshot.

    The carried column is a sum of n_H2 of the hop ends at the hop times, so the bar
    needs the range of n_H2 of every particle on the paths at every time. H2 only falls
    here (dissociation), so the range of the two ends bounds every state between them.
    The premise: at the last snapshot every particle of the domain lies inside the range
    of the reference snapshot, up to FROZEN_H2_REL.

    Raises
    ------
    GateExit
        EXIT_VOID if the n_H2 of a domain particle left the reference range.
    """
    ranges = h2_region_ranges(first, last, [("", mask)], rep)
    return ranges[0][1], ranges[0][2]


def h2_region_ranges(
    first: dict, last: dict, regions: List[Tuple[str, np.ndarray]], rep: Report
) -> List[Tuple[str, float, float, float, float]]:
    """Apply the n_H2 range premise per region.

    Regions are for domains whose gas differs by design (a slab and clear gas), where
    one range would carry no meaning.

    Returns (label, n_min, n_max, lo_ref, hi_ref) per region, n_min and n_max over the
    reference and the last snapshot, lo_ref and hi_ref over the reference alone.

    Raises
    ------
    GateExit
        EXIT_VOID if a particle of a region left the reference range of that region.
    """
    n_first, n_last = h2_column_density(first), h2_column_density(last)
    out = []
    for label, mask in regions:
        tag = f" ({label})" if label else ""
        if not mask.any():
            raise GateExit(EXIT_VOID, f"void run, the n_H2 domain{tag} holds no gas")
        nf, nl = n_first[mask], n_last[mask]
        lo_ref, hi_ref = float(nf.min()), float(nf.max())
        n_out = int(
            np.sum(
                (nl < lo_ref * (1.0 - FROZEN_H2_REL))
                | (nl > hi_ref * (1.0 + FROZEN_H2_REL))
            )
        )
        if n_out:
            raise GateExit(
                EXIT_VOID,
                f"void run, H2 changed: n_H2 of {n_out} probe-domain particles{tag} left the "
                f"reference range {lo_ref:.5g} to {hi_ref:.5g} cm^-3 by more than "
                f"{FROZEN_H2_REL} (last range {float(nl.min()):.5g} to {float(nl.max()):.5g})",
            )
        n_min, n_max = min(lo_ref, float(nl.min())), max(hi_ref, float(nl.max()))
        rep.info(
            f"n_H2 range premise{tag}",
            f"all domain particles inside the reference range; bar range {n_min:.5g} to {n_max:.5g} cm^-3",
        )
        out.append((label, n_min, n_max, lo_ref, hi_ref))
    return out


def column_spread_bar(
    r: np.ndarray,
    n_h2: np.ndarray,
    mask: np.ndarray,
    temp,
    dens,
    n_range: Optional[Tuple[float, float]] = None,
) -> np.ndarray:
    """Return the bar on |ln(t / f(n_H2 r))| set by the spread of n_H2 alone.

    The carried column is a sum over the hops of the mean n_H2 of the two ends times
    the path, and the paths telescope to r, so it lies between n_min r and n_max r (n
    over the probe domain). The held transmission is a mean of factors of such columns, and
    the factor falls with the column, so the bar is the larger of
    |ln f(n_max r) / f(n_i r)| and |ln f(n_min r) / f(n_i r)|, in the fit of the probe.
    """
    pos = mask & (n_h2 > 0.0)
    n_min, n_max = (
        n_range if n_range else (float(n_h2[pos].min()), float(n_h2[pos].max()))
    )
    base = np.log(transmission(n_h2 * r, temp, dens))
    lo = np.abs(np.log(transmission(n_max * r, temp, dens)) - base)
    hi = np.abs(np.log(transmission(n_min * r, temp, dens)) - base)
    return np.maximum(lo, hi)


def kernel_weight_with_error(
    u: np.ndarray, cell_over_h: float
) -> Tuple[np.ndarray, np.ndarray]:
    """Return the code's kernel W(u) for h = 1 and a bound on its float error.

    W is the piecewise polynomial of the code evaluated in double. The error bound is
    the sum of three float effects: the Horner rounding, 10 eps32 sum_k |c_k| |t|^(5-k)
    (the standard bound 2 n eps for degree n = 5); the rounding of t = u - origin, which
    is exact near the edge, so only |dW/dt| eps32 |t|; and the rounding of u itself,
    |dW/du| eps32 (POSITION_ROUNDING_COEFF C / h + ARGUMENT_ROUNDING_EPS u), with C the
    cell width. Their sum is large relative to W only at the edge of the support, where W
    vanishes as (gamma - u)^4.

    Returns
    -------
    (np.ndarray, np.ndarray)
        W and the absolute error bound, both zero at and beyond the code's support.
    """
    u = np.asarray(u, float)
    index = np.minimum(
        (np.minimum(u, KERNEL_CODE_GAMMA) * (4.0 / KERNEL_GAMMA)).astype(int), 4
    )
    index = np.where(u >= KERNEL_CODE_GAMMA, 4, index)
    c = KERNEL_POLY_COEFFS[index]
    t = u - KERNEL_POLY_ORIGIN[index]
    w = c[:, 0].copy()
    dw = np.zeros_like(u)
    mag = np.abs(c[:, 0])
    for k in range(1, 6):
        dw = dw * t + w
        w = w * t + c[:, k]
        mag = mag * np.abs(t) + np.abs(c[:, k])
    w = np.maximum(w, 0.0)
    err = FLOAT32_EPS * (
        10.0 * mag
        + np.abs(dw) * np.abs(t)
        + np.abs(dw)
        * (POSITION_ROUNDING_COEFF * cell_over_h + ARGUMENT_ROUNDING_EPS * u)
        + w
    )
    inside = u < KERNEL_CODE_GAMMA
    return np.where(inside, w, 0.0), np.where(inside, err, 0.0)


def kernel_neighbour_weights(
    snap: dict,
) -> Iterator[Tuple[int, np.ndarray, np.ndarray, np.ndarray]]:
    """Yield (i, j, w, rel) for every particle i.

    j are the neighbours, w = m_j W(r_ij / h_i) the weights of the force loop and rel the
    relative error bound of each weight (see kernel_weight_with_error; the cell width is
    snap["cell_width"]). The list includes
    i itself, which carries the self term m_i W(0) that the code adds when it closes the
    mean. A weight of zero (the edge of the support) carries a relative error of zero; a
    neighbour within a few eps32 of the edge that the code counts and this list does not, or the
    other way round, has a weight below 1e-26 of W(0) and is not accounted for.
    """
    from scipy.spatial import cKDTree

    box = snap["box"]
    cell = snap["cell_width"]
    pos = np.mod(snap["Coordinates"], box)
    h, m = snap["SmoothingLengths"], snap["Masses"]
    tree = cKDTree(pos, boxsize=box)
    ngb = tree.query_ball_point(pos, KERNEL_GAMMA * h * (1.0 + 1e-6))
    for i, found in enumerate(ngb):
        j = np.asarray(found)
        d = pos[j] - pos[i]
        d -= box * np.round(d / box)
        w, err = kernel_weight_with_error(
            np.sqrt((d * d).sum(axis=1)) / h[i], cell / h[i]
        )
        rel = np.where(w > 0.0, err / np.where(w > 0.0, w, 1.0), 0.0)
        yield i, j, m[j] * w, rel


def step_premises(path: Optional[str], snap: dict, rep: Report) -> float:
    """Return the length of the last step; void unless every particle was updated in it.

    The kernel mean is closed in the last step, so it equals the mean of the own fields
    in the snapshot only if all particles were active in that step and the positions
    moved by less than a float rounding of the kernel since then.

    Raises
    ------
    GateExit
        With EXIT_VOID if the file is not given, no step ends at the snapshot time, a
        step did not update every particle or the positions moved; with EXIT_MISSING if
        the file is unreadable.
    """
    if not path:
        raise GateExit(
            EXIT_VOID,
            "the kernel-mean check needs --timesteps (timesteps.txt of the run)",
        )
    rows = [(t, dt, up) for _, t, dt, up in read_timestep_rows(path)]
    t_snap = snap["time"]
    hit = [
        r for r in rows if abs(r[0] - t_snap) <= TIME_RTOL * max(abs(t_snap), 1e-300)
    ]
    if not hit:
        raise GateExit(
            EXIT_VOID, f"no step of {path} ends at the snapshot time {t_snap:.7g}"
        )
    _, dt, updates = hit[-1]
    n_gas = len(snap["ParticleIDs"])
    if updates != n_gas:
        raise GateExit(
            EXIT_VOID,
            f"the step that ends at the snapshot updated {updates} of {n_gas} gas particles",
        )
    drift = float(np.max(np.linalg.norm(snap["Velocities"], axis=1))) * dt
    h_min = float(np.min(snap["SmoothingLengths"]))
    if drift > FLOAT32_EPS * h_min:
        raise GateExit(
            EXIT_VOID,
            f"positions moved up to {drift / h_min:.3g} h in the last step, above one float rounding",
        )
    rep.info(
        "kernel-mean premises",
        f"all {n_gas} particles updated in the last step; largest displacement {drift / h_min:.3g} h",
    )
    return dt


def check_own_field(
    last: dict, rep: Report, factor_max: Tuple[float, float] = (1.0, 1.0)
) -> None:
    """Check the energies that the cooling reads with own_field against the own fields.

    The code copies the own LW energy into the LW energy E and min(D_own, F_MAX E_own)
    into the dissociating energy D (radiation_packet_couple_field). No sum and no
    rounding enter, so both statements are exact. The code can read a stored own value
    below the smallest normal float as 0 (denormals-are-zero), so 0 is accepted for it.
    The PE energy and the LW photon number switch to the own values too, but no own
    field of either is written, so they are not tested. Neither is D_own itself.

    Parameters
    ----------
    last : dict
        Datasets of the last snapshot, from #load_snapshot.
    rep : Report
        Receives the two checks and the tier-2 note.
    factor_max : tuple of float
        Lower and upper value of F_MAX, the bound of the H2 dissociation factor.
    """
    e_own = last["LWOwnSpecificEnergies"]
    d_own = last["LWOwnDissociatingSpecificEnergies"]
    e_snap = last["LWSpecificEnergies"]
    d_snap = last["LWDissociatingSpecificEnergies"]

    def flushed_to_zero(value, own):
        return (np.abs(own) < FLOAT32_TINY) & (value == 0.0)

    bad_e = (e_snap != e_own) & ~flushed_to_zero(e_snap, e_own)
    in_window = (d_snap >= np.minimum(d_own, factor_max[0] * e_snap)) & (
        d_snap <= np.minimum(d_own, factor_max[1] * e_snap)
    )
    bad_d = ~in_window & ~flushed_to_zero(d_snap, d_own)
    ratio = np.where(e_snap > 0.0, d_snap / np.where(e_snap > 0.0, e_snap, 1.0), 1.0)
    bad_t = ~(np.abs(last["LWLineTransmissions"] - ratio) <= OWN_FIELD_T_BAR * ratio)
    n = len(e_own)
    rep.check(
        "T against the dissociating energy over the LW energy (tier 1)",
        not bad_t.any(),
        f"own_field: {int(bad_t.sum())} of {n} particles outside |T - D/E| <= "
        f"{OWN_FIELD_T_BAR:.3g} D/E",
    )
    rep.info(
        "kernel mean against the kernel mean of f(n_H2 r) (tier 2)",
        "not applicable for own_field: no kernel mean enters",
    )
    rep.check(
        "LW and dissociating energies against the own fields (tier 3)",
        not bad_e.any() and not bad_d.any(),
        f"own_field: {int(bad_e.sum())} of {n} particles with E != E_own, {int(bad_d.sum())} "
        f"with D != min(D_own, F_MAX E); both exact; {int(np.sum(e_own > 0.0))} particles hold "
        f"own light, {int(np.sum(d_snap < d_own))} are capped",
    )


def log_mean_exponent(
    own_ln: np.ndarray, i: int, j: np.ndarray, w: np.ndarray, rel: np.ndarray
) -> Tuple[float, float, int]:
    """Return ln(D / E) of particle i with log_mean_transmission, its bar and the clips.

    The code forms each log from the double sums of the step and stores it in float,
    while the stored own fields are floats: the log of a particle differs by up to
    eps32 (2 + |ln|). The differences, their weighted sums and the weights are floats
    in the code; the clip does not enlarge an error.

    Parameters
    ----------
    own_ln : np.ndarray
        ln(D_own / E_own) of the stored own fields, for all particles.
    i : int
        Index of the particle.
    j : np.ndarray
        Indices of the neighbours of i with own LW light, i included.
    w : np.ndarray
        Weights of the neighbours j.
    rel : np.ndarray
        Relative error bounds of the weights w.

    Returns
    -------
    tuple
        ln(D / E), the bar on it, and the number of neighbour differences beyond the clip.
    """
    share = w / w.sum()
    raw = own_ln[j] - own_ln[i]
    diff = np.clip(raw, -LN_TRANSMISSION_CLIP, LN_TRANSMISSION_CLIP)
    mean = float(share @ diff)
    eta = FLOAT32_EPS * (2.0 + np.abs(own_ln))
    bar = (
        eta[i]
        + float(share @ (eta[i] + eta[j] + 3.0 * FLOAT32_EPS))
        + FLOAT32_EPS
        * ((len(j) + 1.0) * float(share @ np.abs(diff)) + (len(j) + 1.0) * abs(mean))
        + float(share @ (rel * np.abs(diff - mean)))
        + LOG_MEAN_DOUBLE_TERM
    )
    return own_ln[i] + mean, bar, int(np.sum(np.abs(raw) > LN_TRANSMISSION_CLIP))


def own_log_transmissions(
    energy: np.ndarray, dissoc: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Return the own logs of the log mean and the particles that cannot give one.

    Parameters
    ----------
    energy : np.ndarray
        Stored own LW energy.
    dissoc : np.ndarray
        Stored own dissociating energy.

    Returns
    -------
    tuple
        ln(D_own / E_own), 0 where either is not positive, and the mask of the particles
        whose own fields are too small for the stored floats to give the double sums that
        the code takes the log of.
    """
    positive = (energy > 0.0) & (dissoc > 0.0)
    own_ln = np.log(np.where(positive, dissoc, 1.0) / np.where(positive, energy, 1.0))
    too_small = (energy > 0.0) & (np.minimum(energy, dissoc) < FLOAT32_TINY)
    return own_ln, too_small


def apply_log_mean_windows(
    t_win: np.ndarray,
    d_win: np.ndarray,
    bar_t: np.ndarray,
    bar_d: np.ndarray,
    log_t: np.ndarray,
    log_bar: np.ndarray,
    undecided: np.ndarray,
    clipped: int,
    lit_own: np.ndarray,
    compared: np.ndarray,
    e_snap: np.ndarray,
    factor_max: Tuple[float, float],
) -> str:
    """Put the log-mean windows and bars on the decided particles with own LW light.

    Parameters
    ----------
    t_win, d_win : np.ndarray
        Windows (2, n) of T and D, changed in place.
    bar_t, bar_d : np.ndarray
        Bars of T and D, changed in place.
    log_t, log_bar : np.ndarray
        Offline ln(D / E) and its bar, from #log_mean_exponent.
    undecided : np.ndarray
        Particles with an own field too small in their kernel.
    clipped : int
        Number of neighbour differences beyond the clip.
    lit_own : np.ndarray
        Particles with own LW light.
    compared : np.ndarray
        Particles that the tiers compare.
    e_snap : np.ndarray
        LW energy of the snapshot.
    factor_max : tuple of float
        Lower and upper value of F_MAX.

    Returns
    -------
    str
        The text that opens the lines of tiers 1 and 3.

    Raises
    ------
    GateExit
        With EXIT_VOID if no particle with own LW light can be decided.
    """
    decided = lit_own & ~undecided
    if not (decided & compared).any():
        raise GateExit(EXIT_VOID, "no particle with own LW light can be decided")
    t_win[:, decided] = np.minimum(
        np.exp(log_t[decided]), np.array(factor_max)[:, None]
    )
    d_win[:, decided] = e_snap[decided] * t_win[:, decided]
    bar_t[decided] = bar_d[decided] = log_bar[decided]
    return (
        f"log_mean_transmission: the {int(np.sum(decided & compared))} particles with own LW light are "
        f"tested against ln T_offline = ln t_i + sum w clip(ln t_j - ln t_i) / sum w and D_offline = "
        f"E_mean T_offline, median bar {float(np.median(log_bar[decided & compared])):.3g}; "
        f"{int(undecided.sum())} particles not decided (own fields below FLT_MIN in the kernel), "
        f"{clipped} neighbour differences beyond the clip; the kernel-mean text that follows holds "
        f"for E_mean and for the {int(np.sum(~lit_own & compared))} particles without own light; "
    )


def check_kernel_mean(
    last: dict,
    rep: Report,
    probes: np.ndarray,
    exp: np.ndarray,
    bar_own: np.ndarray,
    population_factor: float = 1.0,
    factor_max: Tuple[float, float] = (1.0, 1.0),
    cooling_field: str = "kernel_mean",
) -> None:
    """Check the snapshot kernel means of the LW fields in three tiers.

    cooling_field is GEARFeedback:ISRF_cooling_field, one of #COOLING_FIELDS. With
    own_transmission the code sets the dissociating energy of a particle with own LW light
    (E_own > 0) to E_mean D_own / E_own, capped at F_MAX E_mean, with E_mean the kernel
    mean that the snapshot holds (radiation_packet_couple_field). For those particles
    tier 1 tests T against min(D_own / E_own, F_MAX) and tier 3 tests D against the
    snapshot E_mean times that value, both to #OWN_TRANSMISSION_BAR. A particle with no
    own LW light keeps the kernel mean of the dissociating energy and the bars below.
    With log_mean_transmission the same two statements hold with the offline transmission
    of #log_mean_exponent and its bar. A particle with own light in whose kernel an own
    field is below FLT_MIN is not decided in either statement.
    E_mean is tested against its offline mean in every input. Tier 2 compares a kernel
    mean of T, so it is reported as not applicable (INFO) for the other two inputs.
    own_field takes no kernel mean and is checked by #check_own_field.

    The tiers read the own fields of the snapshot, so the own LW energy E_j itself is
    not tested here. The snapshot must hold the Wendland C2 kernel (else the run is void)
    and the cell width of Cells/Meta-data/size, which bounds the float rounding of the
    positions in the force loops.

    The float LW sum of the code flushes a product w E_j below the smallest normal float
    (FLT_MIN) to zero, or keeps it, depending on the order of the sum and on fused
    multiply-add; the dissociating sum, in double, loses nothing. A product within its own
    relative error of FLT_MIN is undecided. The LW sum lies between the sum of the products
    certainly kept and the sum of all products, and the offline value is measured from the
    window that this range opens. The edge terms are bounded over every set of dropped
    products. A particle whose terms are all below FLT_MIN must hold no LW and no
    dissociating energy.

    Tier 1 (identity): T_offline is the code's kernel mean, sum_j m_j W(r_ij / h_i) D_j
    over sum_j m_j W(r_ij / h_i) E_j with the self term, of the own fields in the
    snapshot (clamped at F_MAX, the bound of the dissociation factor that SWIFT prints at
    start-up, 1 without the population factor). It must agree with the snapshot to (n_ngb + 2) eps32.
    A particle with no lit neighbour must have no LW energy. Each bar adds the kernel-edge
    term sum_j max |b_j - a_j| rel_j, with b_j the share of
    neighbour j in the numerator, a_j its share of the weight sum (the largest value over the
    possible sums of the terms kept) and rel_j the relative
    float error of its weight (kernel_weight_with_error): the weights of the neighbours near
    the edge of the support carry a large relative error, and one lit neighbour there can set
    the mean. The weight sum of the mean cancels in T and is tested by tier 3.

    Tier 3 (means): E_mean and D_mean, which the cooling reads, against the offline sum
    w E / sum w and min(sum w D, F_MAX sum w E) / sum w with the self term. The bar is the float
    sums, (2 n_ngb + 4) eps32 for E_mean (numerator, weight sum, division) and the same
    plus (n_ngb + 3) eps32 for D_mean, plus the kernel-edge term. A change of the weight
    sum, the weights or the fields of 0.5 per cent or more of E_mean or D_mean fails
    wherever the bar is below that. The run is void if no particle has such a bar.

    Tier 2 (physics): T_snapshot against K[f], the same weighted mean of the prediction
    f(n_H2 r) of each neighbour, times the dissociation factor of the star. T / K is a
    convex combination of the ratios t_j / f_j,
    so the bar is the largest own bar over the lit neighbours plus (n_ngb + 2) eps32.
    It skips the particles that lose more than the float term to the flush, because the
    convex combination does not hold for them.

    Raises
    ------
    GateExit
        With EXIT_MISSING if the snapshot lacks the kernel name or the cell width; with
        EXIT_VOID if the kernel is not Wendland C2 or no particle has a tier-3 bar below
        0.5 per cent.
    """
    if last.get("kernel_name") is None or last.get("cell_width") is None:
        raise GateExit(
            EXIT_MISSING,
            "the snapshot lacks HydroScheme/Kernel function or Cells/Meta-data/size, which the "
            "kernel-mean check reads",
        )
    if last["kernel_name"] != KERNEL_NAME:
        raise GateExit(
            EXIT_VOID,
            f"the snapshot kernel is {last['kernel_name']!r}; the kernel-mean check holds the "
            f"polynomial of {KERNEL_NAME!r} only",
        )
    energy = last["LWOwnSpecificEnergies"]
    dissoc = last["LWOwnDissociatingSpecificEnergies"]
    t_snap = last["LWLineTransmissions"]
    n = len(energy)
    t_win = np.full((2, n), np.nan)
    e_win = np.full((2, n), np.nan)
    d_win = np.full((2, n), np.nan)
    kmean = np.full(n, np.nan)
    bar2 = np.full(n, np.nan)
    n_ngb = np.zeros(n)
    flushed = np.zeros(n)
    gone = np.zeros(n, dtype=bool)
    unlit = np.zeros(n, dtype=bool)
    edge_t = np.zeros(n)
    edge_e = np.zeros(n)
    edge_d = np.zeros(n)
    log_mean = cooling_field == "log_mean_transmission"
    own_ln, too_small = own_log_transmissions(energy, dissoc)
    log_t = np.full(n, np.nan)
    log_bar = np.full(n, np.nan)
    undecided = np.zeros(n, dtype=bool)
    clipped = 0
    for i, j, w, rel in kernel_neighbour_weights(last):
        n_ngb[i] = len(j)
        terms = w * energy[j]
        total = terms.sum()
        if total <= 0.0:
            unlit[i] = True
            continue
        # A product below FLT_MIN can be flushed to zero in the float LW sum, depending on the
        # order of the sum and on fused multiply-add. A product within its own relative error of
        # FLT_MIN is undecided. The LW sum lies between the sum of the products certainly kept
        # and the sum of all products; the dissociating sum, in double, loses nothing.
        slack = rel + 2.0 * FLOAT32_EPS
        kept = terms[terms * (1.0 - slack) >= FLOAT32_TINY].sum()
        flushed[i] = terms[terms < FLOAT32_TINY].sum() / total
        gone[i] = not np.any(terms * (1.0 + slack) >= FLOAT32_TINY)
        weight_sum = w.sum()
        d_terms = w * dissoc[j]
        d_total = d_terms.sum()
        e_win[:, i] = np.array([kept, total]) / weight_sum
        d_win[:, i] = (
            np.minimum(d_total, np.array(factor_max) * np.array([kept, total]))
            / weight_sum
        )
        # A nonzero float LW sum is at least FLT_MIN with flush-to-zero; min() keeps the end
        # valid without it, where the sum cannot exceed total.
        t_ends = np.array(
            [d_total / total, d_total / max(kept, min(total, FLOAT32_TINY))]
        )
        t_win[:, i] = np.minimum(np.array(factor_max), t_ends)
        share_w = w / weight_sum
        share_d = d_terms / d_total if d_total > 0.0 else np.zeros_like(w)
        # The share of term j in the LW sum is terms_j s with s between 1 / total and 1 / kept, or
        # zero if the term is dropped. |b - share| is convex in s, so its maximum over the
        # possible sums is at an end of the range, or at the dropped value |b|.
        sure = terms * (1.0 - slack) >= FLOAT32_TINY
        share_lo = terms / total
        share_hi = terms / kept if kept > 0.0 else np.ones_like(w)

        def worst_gap(b):
            gap = np.maximum(np.abs(b - share_lo), np.abs(b - share_hi))
            return np.where(sure, gap, np.maximum(gap, np.abs(b)))

        edge_t[i] = float(np.sum(worst_gap(share_d) * rel))
        edge_e[i] = float(np.sum(worst_gap(share_w) * rel))
        edge_d[i] = float(np.sum(np.abs(share_d - share_w) * rel))
        if log_mean and energy[i] > 0.0:
            lit_j = energy[j] > 0.0
            if too_small[j[lit_j]].any():
                undecided[i] = True
            else:
                log_t[i], log_bar[i], n_clip = log_mean_exponent(
                    own_ln, i, j[lit_j], w[lit_j], rel[lit_j]
                )
                clipped += n_clip
        if probes[i]:
            kmean[i] = population_factor * float(terms @ exp[j]) / total
            bar2[i] = bar_own[j][energy[j] > 0.0].max()
    float_term = (n_ngb + 2.0) * FLOAT32_EPS
    bar_t = float_term + edge_t

    e_snap = last["LWSpecificEnergies"]
    d_snap = last["LWDissociatingSpecificEnergies"]
    stray = unlit & (e_snap != 0.0)
    gone_bad = gone & ((e_snap != 0.0) | (d_snap != 0.0))
    flushable = ~unlit & (flushed > float_term)
    compared = ~unlit & ~gone
    if not compared.any():
        raise GateExit(
            EXIT_VOID, "no particle has a lit neighbour that survives the flush"
        )
    dark = e_snap == 0.0

    def window_deviation(value, window):
        """Return the log distance of value from [window[0], window[1]], zero inside it."""
        with np.errstate(divide="ignore", invalid="ignore"):
            below = np.where(
                value < window[0],
                np.log(window[0] / np.where(value > 0.0, value, 1.0)),
                0.0,
            )
            below = np.where((value <= 0.0) & (window[0] > 0.0), np.inf, below)
            above = np.where(value > window[1], np.log(value / window[1]), 0.0)
        dev = np.maximum(below, above)
        return np.where(np.isfinite(value), dev, np.inf)

    bar_e = float_term + (n_ngb + 2.0) * FLOAT32_EPS + edge_e
    bar_d = bar_e + (n_ngb + 3.0) * FLOAT32_EPS + edge_d
    identity = ""
    if cooling_field == "own_transmission":
        lit_own = energy > 0.0
        t_win[:, lit_own] = np.minimum(
            dissoc[lit_own] / energy[lit_own], np.array(factor_max)[:, None]
        )
        d_win[:, lit_own] = e_snap[lit_own] * t_win[:, lit_own]
        bar_t[lit_own] = bar_d[lit_own] = OWN_TRANSMISSION_BAR
        identity = (
            f"own_transmission: the {int(np.sum(lit_own & compared))} particles with own LW light are tested "
            f"against T_offline = min(D_own / E_own, F_MAX) and D_offline = E_mean T_offline, bar "
            f"{OWN_TRANSMISSION_BAR:.3g}; the kernel-mean text that follows holds for E_mean and for the "
            f"{int(np.sum(~lit_own & compared))} others; "
        )
    elif log_mean:
        identity = apply_log_mean_windows(
            t_win,
            d_win,
            bar_t,
            bar_d,
            log_t,
            log_bar,
            undecided,
            clipped,
            energy > 0.0,
            compared,
            e_snap,
            factor_max,
        )
    dev1 = np.where(dark & (e_win[0] == 0.0), 0.0, window_deviation(t_snap, t_win))
    t_compared = compared & ~undecided
    over1 = int(np.sum(t_compared & (dev1 > bar_t)))
    margin1 = np.where(t_compared, dev1 / bar_t, -np.inf)
    worst1 = int(np.argmax(margin1))
    t_bar_text = "(n_ngb + 2) eps32 plus the kernel-edge term"
    if log_mean:
        t_bar_text = (
            f"the per-particle log-mean bar (own light) or {t_bar_text} (no own light)"
        )
    rep.check(
        (
            (
                "T against the log-mean transmission (tier 1)"
                if log_mean
                else "T against the particle's own line transmission (tier 1)"
            )
            if identity
            else "kernel mean against the kernel mean of the own fields (tier 1)"
        ),
        over1 == 0 and not stray.any() and not gone_bad.any(),
        f"{identity}{over1} of {int(t_compared.sum())} particles outside |ln(T/T_offline)| <= {t_bar_text}, "
        f"measured from the window that terms below FLT_MIN open (any change of T; "
        f"the weight sum of the mean is tested by tier 3); "
        f"worst margin {float(margin1[worst1]):.3g} of its bar (deviation {float(dev1[worst1]):.3g}, bar {float(bar_t[worst1]):.3g}), "
        f"median bar {float(np.median(bar_t[compared])):.3g}; "
        f"{int(stray.sum())} of {int(unlit.sum())} particles without a lit neighbour hold LW energy; "
        f"{int(np.sum(flushable & compared))} particles can lose more than the float term to terms below FLT_MIN, "
        f"{int(gone.sum())} lose all their terms and {int(gone_bad.sum())} of those hold LW energy",
    )

    dev_e = window_deviation(e_snap, e_win)
    dev_d = window_deviation(d_snap, d_win)
    over_e = compared & (dev_e > bar_e)
    over_d = t_compared & (dev_d > bar_d)
    margin_e = np.where(compared, dev_e / bar_e, -np.inf)
    margin_d = np.where(t_compared, dev_d / bar_d, -np.inf)
    worst_e, worst_d = int(np.argmax(margin_e)), int(np.argmax(margin_d))
    resolve = int(np.sum(compared & (bar_e < 5e-3)))
    if resolve == 0:
        raise GateExit(
            EXIT_VOID,
            "no particle has a tier-3 bar below 0.5 per cent, so a change of the weight sum, the weights "
            "or the fields of that size cannot be seen",
        )
    rep.check(
        (
            "LW kernel mean against its offline mean, dissociating energy against the identity (tier 3)"
            if identity
            else "kernel means of the LW and dissociating energies against their offline means (tier 3)"
        ),
        not over_e.any() and not over_d.any(),
        f"{identity}{int(over_e.sum())} of {int(compared.sum())} particles outside |ln(E_mean/E_offline)| and "
        f"{int(over_d.sum())} outside |ln(D_mean/D_offline)|; offline mean = sum w E / sum w with the self term, "
        f"measured from the window that terms below FLT_MIN open, "
        f"bar = float sums + sum_j |b_j - a_j| (error of w_j) with the kernel-edge error of each weight; "
        f"worst margin E {float(margin_e[worst_e]):.3g} of its bar (deviation {float(dev_e[worst_e]):.3g}, bar {float(bar_e[worst_e]):.3g}), "
        f"worst margin D {float(margin_d[worst_d]):.3g} (deviation {float(dev_d[worst_d]):.3g}, bar {float(bar_d[worst_d]):.3g}); "
        f"{resolve} of {int(compared.sum())} particles have a bar below 0.5 per cent (a change of 0.5 per cent or more of "
        f"E_mean or D_mean fails there, whatever its cause: the weight sum, the weights or the fields)",
    )

    if cooling_field != "kernel_mean":
        rep.info(
            "kernel mean against the kernel mean of f(n_H2 r) (tier 2)",
            f"not applicable for {cooling_field}: a particle with own LW light does not hold a "
            "kernel mean of T; its own transmission is compared with f(n_H2 r) in its own check, "
            "and a particle without own light keeps the kernel mean, which tier 1 tests",
        )
        return

    use = probes & ~flushable & np.isfinite(kmean) & compared
    bar = bar2 + float_term
    dev2 = np.abs(np.log(np.maximum(t_snap, 1e-300) / kmean))
    over2 = use & (dev2 > bar)
    rep.check(
        "kernel mean against the kernel mean of f(n_H2 r) (tier 2)",
        not over2.any(),
        f"{int(over2.sum())} of {int(use.sum())} probes outside |ln(T/K[f])| <= largest own bar of the lit "
        f"neighbours + (n_ngb + 2) eps32; worst margin {float(np.max((dev2 / bar)[use])):.3g} of the bar; "
        f"median bar {float(np.median(bar[use])):.3g}",
    )


def gate_starlit(args: argparse.Namespace) -> int:
    """Check the transmission at depth of the star-lit box against the shielding function.

    Premises. The run holds H2 and the temperature frozen: photoionization, stellar winds
    and supernovae are off and the light speed is unlimited, with short steps so that the
    H2 stays frozen while the light arrives. The check refuses a run in which any of these
    is not set, in which the H2 density of a domain particle leaves the range of the
    reference snapshot, or in which the temperature of a thin particle (column below
    1e17 cm^-2) changes by more than 5 per cent. It refuses a snapshot with a coordinate
    within 1e-6 L of a box face. Only particles at r < L/2 - 2h are read, so that the
    nearest periodic image of the star is the right one. SWIFT does not write the LW
    shielding option to used_parameters.yml: the check reads it from the start-up line
    h2_transported_lw_rate_shielding = 1 and calls the run void if the line is absent or
    reads 0. The reference is snapshot_0001, the first snapshot written after the first
    step and before any probe is lit; snapshot_0000 holds the initial species fractions,
    which the first step changes in every particle.

    Bar. |ln(ratio / f)| at most the larger of |ln f(n_max r) / f(n r)| and
    |ln f(n_min r) / f(n r)|, with n_min and n_max the extreme H2 densities of the domain
    particles at the reference and the last snapshot: the carried column is a sum of the
    mean n_H2 of the two ends of each hop times the path of the hop, with paths that add up
    to r. Dissociation only lowers H2, so the two ends bound every state between them. The
    run is void if the n_H2 of a domain particle at the last snapshot lies outside the
    reference range by more than 1e-3. Taking the range over both snapshots makes the bar
    wider than the range of the last snapshot alone (about 0.2 per cent in the median on
    the default run); the check prints the widening.

    Kernel mean (GEARFeedback:ISRF_cooling_field kernel_mean; for the other values see
    #check_kernel_mean and #check_own_field). The cooling reads the kernel mean of the own
    fields, not the own ratio.
    The snapshot field LWLineTransmissions is the mean of the neighbours' own ratios
    weighted by m_j W(r_ij / h_i) E_j, with E_j the own LW energy of neighbour j and the
    self term included. Neighbours nearer the star are brighter and more transparent, so
    the mean exceeds f at the particle by a few per cent. That is a property of the
    averaging, so the check compares the field with the kernel mean of the prediction,
    not with f. All tiers take E_j and the own dissociating energy from the snapshot, so
    E_j itself is not tested.

    Tier 1, identity: |ln(T / T_offline)| at most (n_ngb + 2) 2^-24 plus the kernel-edge
    term (tier 3) for every particle (n_ngb the neighbours in its kernel), with T_offline
    the weighted mean above computed from the own fields of the snapshot (dissociating
    mean clamped to the LW mean). The float LW sum of the code flushes a product
    m_j W E_j below the smallest normal float to zero, depending on the order of the sum;
    the dissociating sum, in double, does not. So the offline T is a window: its lower end
    keeps every product, its upper end drops the products below the smallest normal float,
    and the bar is measured from the window. The check prints how many particles can lose
    more than the float term to this. A particle whose products are all below the smallest
    normal float must hold no LW and no dissociating energy. A particle with no lit
    neighbour must hold no LW energy. This tier catches a missing self term, a kernel in
    h_j in place of h_i, and any change of T of 0.5 per cent or more. The weight sum of
    the mean (its normalisation) cancels in T: tier 3 tests it.

    Tier 2, physics: |ln(T / K)| at most the largest own bar over the lit neighbours plus
    the float term of tier 1, with K the same weighted mean of f(n_H2 r) of each
    neighbour. T / K is a convex combination of the ratios t_j / f_j, so the bound holds
    for a correct mean. This tier catches the prediction or the own ratio used in place of
    the mean. A change of 0.5 per cent and the h_j kernel are below its resolution: tier 1
    catches them. Tier 2 skips the particles that can lose more than the float term to
    the flush.

    Tier 3, means: E_mean (LWSpecificEnergies) and D_mean (LWDissociatingSpecificEnergies),
    which the cooling reads, against the offline sum w E / sum w and
    min(sum w D, sum w E) / sum w, with the self term, so the weight sum is tested. The
    bar is the float sums, (2 n_ngb + 4) 2^-24 for E_mean and that plus (n_ngb + 3) 2^-24
    for D_mean, plus the kernel-edge term sum_j |b_j - a_j| rel_j. Here b_j is the share of
    neighbour j in the numerator, a_j its share of the weight sum and rel_j the relative
    float error of its weight: the Horner rounding of the kernel polynomial, the rounding
    of t = u - origin and the rounding of u = r / h. The force loops cast x - loc to float
    for each particle, with loc the corner of the cell, so the position error scales with
    the cell width C, not with r. Per component of dx it is at most 3 C 2^-24 (a pair of
    adjacent cells), 3 sqrt(3) C 2^-24 for the vector, and the rest of the arithmetic adds
    6 times 2^-24 in u. The width C is the top-level cell size of the snapshot
    (Cells/Meta-data/size), an upper bound for every cell of the tree. Near the edge of
    the support W falls as (gamma - u)^4, so rel_j is large there and one lit neighbour
    can set the mean. A change of 0.5 per cent or more of E_mean or D_mean, of the weight
    sum, of the weights or of the fields, fails wherever the bar is below that; the check
    prints how many particles have such a bar, and the run is void if there are none. A
    neighbour that the code counts or drops within a few 2^-24 of the support edge has a
    weight below 1e-26 of W(0) and is not accounted for. The LW and dissociating sums are
    held to the same flush window as T.

    Premises read from the run: the snapshot kernel must be Wendland C2, the kernel whose
    polynomial the check holds. The step that ends at the snapshot must have updated every
    gas particle (--timesteps timesteps.txt), and the positions must have moved by less
    than one float rounding of h in it. Otherwise the run is void.

    Not covered: the own LW energy E_j, and a gather that weights a neighbour by the mass
    of the updated particle in place of its own. All gas particles of this fixture have the
    same mass, so that defect gives the same means.

    Lit set. The light moves one hop per step, so the lit probes fill a ball. With n the
    number of steps (the ratio of the snapshot times, an integer of at least 2; it counts
    one hop per step only if all gas sits on one time bin, as in the default run, and the
    check does not test that), every probe at r < (n - 1) h_min must be lit, and no probe
    may be lit beyond n gamma h_max (gamma the kernel support in units of h). The check
    fails on a lit count outside these bounds and on any unlit probe inside the first
    radius.

    Count and minimum. They read the lit probes only; an unlit probe carries no
    transmission. The number of lit particles with a transmission below 0.99 must be above
    0 and must lie between the numbers of lit particles beyond r_0.99 + l_hop and beyond
    r_0.99 - l_hop, with l_hop the smoothing length of the probe. A counters file from an
    instrumented build (--counters, key mean_hop_path_cm, which the code does not write)
    replaces it by the mean path of the booked shares.

    Column. The carried column LWLineH2ColumnDensities of every lit probe must lie between
    n_min r (1 - e) and n_max r (1 + e), with n_min and n_max as in the first bar and e the
    float rounding term of the transmission bar. The band is about 2 per cent wide on the
    default run, so it catches a column that is off by a few per cent. The check prints how
    many particles can detect a doubled H2 column; if that is 0, the run is void.
    """
    rep = Report()
    fix = load_json(args.fixture, "geometry file")
    first = load_snapshot(args.first, REQUIRED_GAS)
    fields = (
        REQUIRED_GAS + REQUIRED_LW + REQUIRED_OWN + REQUIRED_COLUMN + REQUIRED_KERNEL
    )
    last = load_snapshot(args.last, fields)
    require_finite("last snapshot", **{k: last[k] for k in fields})
    check_box_faces(first)
    params = read_params(args.params)
    calibrate_temperatures(first, last, params, rep)
    check_premise_parameters(params, rep, args.startup_log)
    cooling_field = params.get("GEARFeedback:ISRF_cooling_field")
    if cooling_field not in COOLING_FIELDS:
        raise GateExit(
            EXIT_VOID,
            f"void run, GEARFeedback:ISRF_cooling_field is {cooling_field!r}; the starlit "
            f"gate tests {' or '.join(COOLING_FIELDS)}",
        )
    rep.info("cooling field", cooling_field)
    bound = factor_bound(args.startup_log, args.population_factor, rep)
    counters = load_json(args.counters, "counters file") if args.counters else {}

    r, h, mask = probe_geometry(last, np.array(fix["star_kpc"]))
    n_h2 = h2_column_density(last)
    column = n_h2 * r
    read = probe_premises(first, last, mask, column, rep, frozen_h2=False)
    n_range = h2_range_premise(first, last, mask, rep)
    own, meas = own_transmission(last, args.population_factor)
    lit = read & (own > 0.0)
    rep.info(
        "probes",
        f"{int(mask.sum())} in r < L/2 - 2h, {int(read.sum())} read, {int(lit.sum())} lit",
    )
    if not lit.any():
        raise GateExit(EXIT_VOID, "void run, no lit probe")

    require_finite("measured own ratio", ratio=meas[lit])
    dens = gas_number_density(last)
    temp = last["Temperatures"]
    exp = transmission(column, temp, dens)
    slope = log_slope(np.maximum(column, 1.0), temp, dens)
    l_hop = hop_length(counters, h, rep)
    n_float = r / np.maximum(h, 1e-300) + 2.0
    float_term = n_float * (2.0 + 2.0 * slope) * FLOAT32_EPS
    bar_last = column_spread_bar(r, n_h2, mask, temp, dens) + float_term
    bar = column_spread_bar(r, n_h2, mask, temp, dens, n_range) + float_term
    widening = float(np.median(bar[lit]) / np.median(bar_last[lit]) - 1.0)
    rep.info(
        "bar widening",
        f"the bar uses the n_H2 range of the reference and the last snapshot; its median is "
        f"{100.0 * widening:.3g} per cent above the bar of the last snapshot alone",
    )
    dev = np.abs(np.log(np.maximum(meas, 1e-300) / exp))
    over = lit & (dev > bar)
    rep.info(
        "column spread",
        f"n_H2 over the probe domain from {float(n_h2[mask].min()):.4g} to "
        f"{float(n_h2[mask].max()):.4g} cm^-3; median bar {float(np.median(bar[lit])):.3g}",
    )
    rep.check(
        "own transmission against f_sh(n_H2 r)",
        not over.any(),
        f"{int(over.sum())} of {int(lit.sum())} probes outside |ln(own ratio/f)| <= the n_H2 spread bar; "
        f"worst margin {np.max((dev / bar)[lit]):.3g} of the bar; "
        f"median ln(own ratio/f) {float(np.median(np.log(np.maximum(meas[lit], 1e-300) / exp[lit]))):.4g}",
    )
    # The carried column is a sum of the mean n_H2 of the hop ends times paths that add
    # up to r.
    col_field = last[PARITY_COLUMN] / last["unit_length"] ** 2  # stored in U_L^-2
    col_lo, col_hi = n_range[0] * r * (1.0 - float_term), n_range[1] * r * (
        1.0 + float_term
    )
    col_out = lit & ((col_field < col_lo) | (col_field > col_hi))
    rep.check(
        "carried column field between n_min r and n_max r",
        not col_out.any(),
        f"{int(col_out.sum())} of {int(lit.sum())} lit probes outside "
        f"[n_min r (1 - e), n_max r (1 + e)], e the float term; "
        f"ln(N_field / (n_H2 r)) median {float(np.median(np.log(np.maximum(col_field[lit], 1e-300) / column[lit]))):.4g}",
    )
    lw = last["LWSpecificEnergies"]
    mean_ratio = last["LWDissociatingSpecificEnergies"] / np.where(lw > 0, lw, 1.0)
    mean_ratio /= args.population_factor
    lit_mean = read & (lw > 0.0)
    if cooling_field == "kernel_mean" and lit_mean.any():
        rep.reading(
            "kernel-mean ratio LWLineTransmissions",
            f"median ln(ratio/f) {float(np.median(np.log(np.maximum(mean_ratio[lit_mean], 1e-300) / exp[lit_mean]))):.4g} "
            f"over {int(lit_mean.sum())} probes; it exceeds f where brighter neighbours are "
            f"nearer the star, a property of the averaging (checked against the kernel mean of f below)",
        )

    # Lit set: the light moves one hop per step, so the lit probes fill a ball.
    n_hops = light_hops(first, last, args.timesteps)
    h_dom = h[mask]
    r_full = (n_hops - 1) * float(h_dom.min())
    r_reach = n_hops * KERNEL_GAMMA * float(h_dom.max())
    inside = mask & (r < r_full)
    n_full = int(inside.sum())
    n_reach = int(np.sum(mask & (r <= r_reach)))
    lit_dom = mask & (own > 0.0)
    n_lit = int(lit_dom.sum())
    rep.info(
        "light front",
        f"{n_hops} hops: every probe at r < (hops - 1) h_min = {r_full:.4g} cm ({n_full} probes) "
        f"is lit; none beyond hops gamma h_max = {r_reach:.4g} cm ({n_reach} probes)",
    )
    rep.check(
        "lit count within the light front",
        n_full <= n_lit <= n_reach,
        f"{n_lit} lit probes; bounds [{n_full}, {n_reach}]",
    )
    unlit_in = inside & ~lit_dom
    rep.check(
        "lit set complete inside the light front",
        not unlit_in.any(),
        f"{int(unlit_in.sum())} of {n_full} probes at r < {r_full:.4g} cm are unlit",
    )

    # Count gate and minimum, on the lit probes only: an unlit probe carries no transmission.
    c = int(np.sum(lit & (meas < 0.99)))
    med_t, med_n = float(np.median(temp[lit])), float(np.median(dens[lit]))
    n_h2_med = float(np.median(n_h2[lit]))
    r099 = column_for_transmission(0.99, med_t, med_n) / n_h2_med
    lh = float(np.median(l_hop[lit]))
    lo_count = int(np.sum(lit & (r >= r099 + lh)))
    hi_count = int(np.sum(lit & (r >= r099 - lh)))
    if lo_count == 0:
        raise GateExit(
            EXIT_VOID,
            "void run, no lit particle is expected to have a transmission below 0.99 (positive-control count 0)",
        )
    rep.check(
        "count of lit transmission below 0.99",
        lo_count <= c <= hi_count,
        f"{c} lit particles; shell bounds [{lo_count}, {hi_count}] around r_0.99 = {r099:.3g} cm",
    )
    deepest = np.argmax(np.where(lit, r, -1.0))
    f_deepest = float(exp[deepest])
    rep.check(
        "minimum lit transmission at or below the deepest lit probe",
        float(meas[lit].min()) <= f_deepest * math.exp(min(float(bar[deepest]), 50.0)),
        f"min {float(meas[lit].min()):.4g}, f_sh of the deepest lit probe {f_deepest:.4g} times exp(its bar)",
    )

    # N2 detection range, with the slope of the bar.
    n2 = np.abs(np.log(transmission(2.0 * column, temp, dens) / exp))
    detect = int(np.sum(lit & (n2 > bar)))
    rep.info(
        "N2 effect",
        f"|ln| of doubling n_H2 is {np.median(n2[lit]):.3g} at the median probe",
    )
    if detect == 0:
        raise GateExit(
            EXIT_VOID, "no probe can detect the doubled-column error (N2 is not a test)"
        )
    rep.info("N2 detectable probes", f"{detect} of {int(lit.sum())}")

    step_premises(args.timesteps, last, rep)
    probes = read & (last["LWSpecificEnergies"] > 0.0)
    if cooling_field == "own_field":
        check_own_field(last, rep, bound)
    else:
        check_kernel_mean(
            last, rep, probes, exp, bar, args.population_factor, bound, cooling_field
        )
    return rep.exit_code()


LOG_IDENTITY = (
    ("code version", r"^\s*Version\s*:.*$"),
    ("code revision", r"^\s*Revision:.*$"),
    ("compiler", r"^\s*Compiler:.*$"),
    ("geajay library", r"geajay version = .*$"),
    ("slot frame", r"octant frame rotation \(row-major\)\s*=.*$"),
)
SLOTS_HANDLED = 12


def read_startup_log(path: str) -> Dict[str, str]:
    """Return the lines of a swift log that identify the build and the slot frame.

    Raises
    ------
    GateExit
        EXIT_MISSING if the log or one of the lines is absent.
    """
    try:
        text = open(path).read()
    except OSError as err:
        raise GateExit(EXIT_MISSING, f"start-up log {path} is missing: {err}")
    out = {}
    for name, pattern in LOG_IDENTITY:
        found = re.search(pattern, text, re.M)
        if found is None:
            raise GateExit(EXIT_MISSING, f"start-up log {path} has no {name} line")
        out[name] = found.group(0).strip()
    return out


def slot_frame(line: str) -> np.ndarray:
    """Return the 3x3 slot frame (row-major) from its start-up log line."""
    vals = [float(v) for v in line.split("=", 1)[1].replace(",", " ").split()]
    if len(vals) != 9:
        raise GateExit(
            EXIT_MISSING, f"slot frame line holds {len(vals)} numbers, not 9"
        )
    return np.array(vals).reshape(3, 3)


def packet_slot(frame: np.ndarray, direction: np.ndarray, n_slots: int) -> np.ndarray:
    """Return the reception slot of each direction, as radiation_packet_slot for 12 slots."""
    if n_slots != SLOTS_HANDLED:
        raise GateExit(
            EXIT_MISSING,
            f"the check handles {SLOTS_HANDLED} reception slots, the build has {n_slots}",
        )
    q = np.atleast_2d(direction) @ frame.T
    m = np.argmin(np.abs(q), axis=1)
    i = np.where(m == 0, 1, 0)
    j = np.where(m == 2, 1, 2)
    r = np.arange(len(q))
    return 4 * m + 2 * (q[r, i] >= 0.0) + (q[r, j] >= 0.0)


def image_displacements(pos: np.ndarray, star: np.ndarray, box: float):
    """Return the vectors and lengths from the 27 nearest periodic images of a star to pos."""
    shifts = box * np.array(list(itertools.product((-1.0, 0.0, 1.0), repeat=3)))
    d = pos[:, None, :] - (star[None, None, :] + shifts[None, :, :])
    return d, np.linalg.norm(d, axis=2)


def image_reach(
    label: str,
    pos: np.ndarray,
    star: np.ndarray,
    box: float,
    lit: np.ndarray,
    h_max: float,
):
    """Return the image displacements of a star and the reach of its light.

    The reach is the largest distance to the nearest image over the lit particles plus the
    kernel support of the largest smoothing length.

    Raises
    ------
    GateExit
        EXIT_VOID if the reach is a box or more, or a lit particle is in reach of two images.
    """
    images = image_displacements(pos, star, box)
    dist = images[1]
    reach = float(dist.min(axis=1)[lit].max()) + KERNEL_GAMMA * h_max
    if reach >= box:
        raise GateExit(
            EXIT_VOID,
            f"void check, the light of {label} reaches {reach:.4g}, a box is {box:.4g}",
        )
    many = int(np.sum(np.sum(dist <= reach, axis=1)[lit] > 1))
    if many:
        raise GateExit(
            EXIT_VOID,
            f"void run, {many} lit particles are in reach of two images of {label}",
        )
    return images, reach


def slot_rule_control(frame: np.ndarray, n_slots: int) -> None:
    """Raise if the slot rule gives one slot to parallel directions and another to the opposite one.

    Raises
    ------
    GateExit
        EXIT_VOID if the control fails.
    """
    control = packet_slot(
        frame,
        np.array([[1.0, 0, 0], [2.0, 0, 0], [1.0, 0.01, 0], [-1.0, 0, 0]]),
        n_slots,
    )
    if not (control[0] == control[1] == control[2] != control[3]):
        raise GateExit(
            EXIT_VOID, f"void check, the slot rule fails its control {control.tolist()}"
        )


def load_one_star_runs(
    run_dirs: Dict[str, str],
    last_path: str,
    ab: dict,
    ids: np.ndarray,
    fields: Tuple[str, ...],
) -> Tuple[Dict[str, dict], Dict[str, str]]:
    """Return the snapshots and paths of the runs, with the two-star run first, in its particle order.

    Raises
    ------
    GateExit
        EXIT_VOID if a run is at another time than the two-star run or holds other particles.
    """
    runs = {"two-star": ab}
    paths = {"two-star": last_path}
    for label, run_dir in run_dirs.items():
        paths[label] = run_last_snapshot(run_dir, last_path)
        runs[label] = load_snapshot(paths[label], fields)
        align_to_ids(runs[label], ids, label)
        require_finite(
            label, **{k: runs[label][k] for k in REQUIRED_OWN + REQUIRED_COLUMN}
        )
        if runs[label]["time"] != ab["time"]:
            raise GateExit(
                EXIT_VOID,
                f"void run, {label} is at time {runs[label]['time']}, the two-star run at {ab['time']}",
            )
    return runs, paths


def same_build_and_parameters(
    params: dict, run_dirs: Dict[str, str], startup_log: str, count: str
) -> Dict[str, Dict[str, str]]:
    """Return the start-up lines of the runs, after checking that they share parameters and build.

    Raises
    ------
    GateExit
        EXIT_VOID if a run used other parameters or its build lines differ.
    """
    logs = {"two-star": read_startup_log(startup_log)}
    for label, run_dir in run_dirs.items():
        other = read_params(os.path.join(run_dir, "used_parameters.yml"))
        if other != params:
            diff = sorted(
                k for k in set(other) | set(params) if other.get(k) != params.get(k)
            )
            raise GateExit(
                EXIT_VOID, f"void run, {label} used other parameters: {diff[:5]}"
            )
        logs[label] = read_startup_log(os.path.join(run_dir, "output.log"))
    for name, _ in LOG_IDENTITY:
        if len({log[name] for log in logs.values()}) != 1:
            raise GateExit(
                EXIT_VOID, f"void run, the {count} runs differ in the {name} line"
            )
    return logs


def check_star_positions(
    paths: Dict[str, str],
    expect: Dict[str, List[np.ndarray]],
    same_id: Dict[str, Tuple[str, slice]],
    box: float,
) -> Dict[str, List[int]]:
    """Return the star IDs of each run, after checking positions and the IDs of the one-star runs.

    The ID seeds the random frame of the emission pixels, so a star must keep its ID in the
    one-star runs. same_id maps a run to the run and the slice of IDs it must equal.

    Raises
    ------
    GateExit
        EXIT_VOID if a star is off the fixture position or has another ID.
    """
    star_id = {}
    for label, want in expect.items():
        coords, sids = star_particles(paths[label])
        dist = [np.linalg.norm(coords - w[None, :], axis=1) for w in want]
        if len(coords) != len(want) or any(d.min() >= 1e-5 * box for d in dist):
            raise GateExit(
                EXIT_VOID,
                f"void run, the stars of the {label} run are not at the fixture positions",
            )
        star_id[label] = [int(sids[int(np.argmin(d))]) for d in dist]
    for label, (other, part) in same_id.items():
        if star_id[label] != star_id[other][part]:
            raise GateExit(
                EXIT_VOID,
                f"void run, the star of the {label} run has ID {star_id[label]}, in the {other} run {star_id[other][part]}: "
                "the ID seeds the random frame of the emission pixels",
            )
    return star_id


def star_particles(path: str) -> Tuple[np.ndarray, np.ndarray]:
    """Return the coordinates and the IDs of the star particles of a snapshot."""
    try:
        with h5py.File(path, "r") as f:
            if "PartType4" not in f:
                raise GateExit(EXIT_MISSING, f"{path} has no PartType4")
            return (
                np.asarray(f["PartType4/Coordinates"][:], float).reshape(-1, 3),
                np.asarray(f["PartType4/ParticleIDs"][:], dtype=np.int64),
            )
    except OSError as err:
        raise GateExit(EXIT_MISSING, f"snapshot {path} cannot be opened: {err}")


def previous_snapshot(path: str) -> str:
    """Return the path of the snapshot written before the given one."""
    found = re.search(r"snapshot_(\d+)\.hdf5$", path)
    if found is None or int(found.group(1)) < 1:
        raise GateExit(
            EXIT_MISSING, f"{path} is not a numbered snapshot after the first"
        )
    num = found.group(1)
    return path[: found.start(1)] + f"{int(num) - 1:0{len(num)}d}.hdf5"


def run_last_snapshot(run_dir: str, like: str) -> str:
    """Return the snapshot of a run directory with the same file name as the reference."""
    path = os.path.join(run_dir, "snap", os.path.basename(like))
    if not os.path.exists(path):
        raise GateExit(
            EXIT_VOID,
            f"void run, {run_dir} has no {os.path.basename(like)} like the two-star run",
        )
    return path


def align_to_ids(snap: dict, ids: np.ndarray, label: str) -> None:
    """Reorder the per-particle arrays of a snapshot to the order of ids."""
    order = np.argsort(snap["ParticleIDs"])
    where = np.minimum(np.searchsorted(snap["ParticleIDs"][order], ids), len(order) - 1)
    if len(snap["ParticleIDs"]) != len(ids) or not np.array_equal(
        snap["ParticleIDs"][order][where], ids
    ):
        raise GateExit(EXIT_VOID, f"void run, {label} holds other particles")
    idx = order[where]
    for key, val in snap.items():
        if isinstance(val, np.ndarray) and val.ndim >= 1 and len(val) == len(ids):
            snap[key] = val[idx]


def ray_column(
    star: np.ndarray,
    pos: np.ndarray,
    box: float,
    slab: Tuple[float, float],
    n_clear: float,
    n_slab: float,
    reach: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return the straight-ray column from a star (nearest image) and the face variation.

    The gas is n_clear outside the slab (periodic in x) and n_slab inside it. Positions are
    in the length unit of the box. The column is in n times that unit. The variation is
    the jump |n_slab - n_clear| times the number of slab faces within reach of the ray in
    x: the SPH density spreads a face over the kernel support, so a face closer than
    reach to the ray is crossed by the smoothed field as well. The size of one jump per
    face follows from the smoothing reach; it is not a proven bound for a slanted ray.
    The reference does not call the shielding function.
    """
    d = pos - star[None, :]
    d -= box * np.round(d / box)
    length = np.linalg.norm(d, axis=1)
    x_end = star[0] + d[:, 0]
    lo, hi = np.minimum(star[0], x_end), np.maximum(star[0], x_end)
    overlap, faces = np.zeros(len(pos)), np.zeros(len(pos))
    star_in_slab = False
    for m in range(-2, 3):
        a, b = slab[0] + m * box, slab[1] + m * box
        overlap += np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0.0, None)
        faces += ((a > lo - reach) & (a < hi + reach)).astype(float)
        faces += ((b > lo - reach) & (b < hi + reach)).astype(float)
        star_in_slab |= a <= star[0] <= b
    dx = np.abs(d[:, 0])
    fraction = np.where(
        dx > 0.0, overlap / np.where(dx > 0.0, dx, 1.0), float(star_in_slab)
    )
    in_slab = length * fraction
    return (
        n_clear * length + (n_slab - n_clear) * in_slab,
        abs(n_slab - n_clear) * faces,
    )


def round_off_bar(steps: float, k_terms: int, p_power: float, delta_h: float) -> float:
    """Return n (k 2^-24 + p delta_h), the round-off bar of a field that is a sum of shares."""
    return steps * (k_terms * FLOAT32_EPS + p_power * delta_h)


def smoothing_gap(h_x: np.ndarray, h_y: np.ndarray) -> float:
    """Return the largest relative smoothing-length gap between two runs."""
    return float(np.max(np.abs(h_x - h_y) / np.maximum(h_x, h_y)))


def round_off_gaps(
    x: np.ndarray, y: np.ndarray, held: np.ndarray, ngb: List[List[int]], bar: float
) -> Dict[str, float]:
    """Return how far two fields differ in the round-off sense of the parity check.

    Particles in held are held to bar times their own value. The others (light front and
    dark) are held to bar times the largest value in their kernel.
    """
    scale = np.maximum(np.abs(x), np.abs(y))
    gap = np.abs(x - y)
    own = np.where(scale > 0, gap / np.where(scale > 0, scale, 1), 0.0)
    local = np.array([scale[n].max() for n in ngb])
    rest = ~held
    worst = np.where(local > 0, gap / np.where(local > 0, local, 1), 0.0)
    return {
        "n_held": int(held.sum()),
        "over_held": int(np.sum(held & (gap > bar * scale))),
        "held_own": float(own[held].max(initial=0.0)),
        "n_rest": int(rest.sum()),
        "over_rest": int(np.sum(rest & (gap > bar * local))),
        "rest_local": float(worst[rest].max(initial=0.0)),
        "rest_own": float(own[rest].max(initial=0.0)),
    }


def gate_twosource(args: argparse.Namespace) -> int:
    """Check two stars that never share a reception slot, with one-star runs as references.

    Four runs share one binary: star A alone, star B alone, star A alone again, and both.
    Where the light of the two stars never sits in one slot of a receiver, the field of
    the two-star run is the sum of the one-star fields. Four checks follow.

    1. Premises, read from the runs: same build, parameters and slot frame; the stars
       where the fixture says; the light of the two stars shares no slot at any particle
       that holds both (all periodic images within the reach of the light, which is the
       largest lit distance of the one-star run plus one hop); two identical runs agree
       within the bar of check 2, which controls the bar.
    2. The own LW energy and its dissociating part of the two-star run equal the sums of
       the one-star fields within the round-off bar of the two-rank check,
       n (k 2^-24 + p delta_h), for gas that held light at the previous snapshot, and
       within the same bar times the largest value in the kernel for the light front
       and dark gas. A field is a sum of positive shares, so reordering the sum moves it
       by at most that. A coupling of the two lights moves it more.
    3. The column of each one-star run lies within the interface bar of the design,
       l_hop (n_H2 + TV), of the straight-ray column through the slab and the clear gas
       (nearest periodic image). This sees an error common to the one-star and the
       two-star runs, which check 2 cancels.
    4. Where both stars are lit, the column of the two-star run is the mean of the one-star
       columns weighted by their dissociating energies, N_AB = (D_A N_A + D_B N_B) / (D_A + D_B),
       because the code stores sum(D_s N_s) / sum(D_s) over the slots. Numerator and
       denominator are sums of positive shares. The bar covers the round-off of the energy
       weights, and the ratio lies within twice that bar. The gap of the slot column
       between the runs is not bounded by check 2; it stayed below 0.02 of the bar on the
       default run. The identity needs ISRF_packet_read_mean_time_Myr = 0, because the
       dissociating energy is a running mean and the column is weighted by the
       instantaneous energies.

    Limits. A column 1.5 times too large must fall outside the bar of check 3 at some
    particle, else the run is void. The face term of that bar is set from the smoothing
    reach gamma h_max; it is not a proven bound for a ray that crosses a face at a slant.
    The reference sums the nominal H2 densities along the ray and does not call the
    shielding function, so it detects no error in the shielding function that all four
    runs share; the star-lit check covers that. The check also prints, without gating,
    the largest change of the ratio D / E at the particles lit by both stars and the
    largest change of H2I between the runs; the dissociation of H2 by the other star is
    not part of the round-off bar. The H2 of every gas particle at the last snapshot must
    lie inside the range of snapshot 1 (slab gas and clear gas separately) up to 1e-3.

    Raises
    ------
    GateExit
        EXIT_VOID if a premise is not met.
    """
    rep = Report()
    fix = load_json(args.fixture, "geometry file")
    for key in (
        "box_kpc",
        "star_a_kpc",
        "star_b_kpc",
        "slab_x_kpc",
        "n_h2_clear_cm3",
        "n_h2_slab_cm3",
    ):
        if key not in fix:
            raise GateExit(EXIT_MISSING, f"geometry file lacks {key}")
    fields = REQUIRED_GAS + REQUIRED_OWN + REQUIRED_COLUMN
    first = load_snapshot(args.first, REQUIRED_GAS)
    ab = load_snapshot(args.last, fields)
    require_finite("two-star snapshot", **{k: ab[k] for k in fields})
    check_box_faces(first)
    ids = ab["ParticleIDs"]
    align_to_ids(first, ids, "snapshot 1")
    run_dirs = {
        "star A": args.only_a,
        "star B": args.only_b,
        "star A again": args.repeat_a,
    }
    runs, paths = load_one_star_runs(run_dirs, args.last, ab, ids, fields)
    previous = {}
    for label in ("two-star", "star A"):
        snap = load_snapshot(
            previous_snapshot(paths[label]), ("ParticleIDs", "LWOwnSpecificEnergies")
        )
        align_to_ids(snap, ids, f"{label} previous snapshot")
        previous[label] = snap["LWOwnSpecificEnergies"] > 0.0

    params = read_params(args.params)
    check_premise_parameters(params, rep, args.startup_log)
    if not param_equals(
        params, "GEARFeedback:ISRF_packet_read_mean_time_Myr", "0", "0"
    ):
        raise GateExit(
            EXIT_VOID,
            "void run, ISRF_packet_read_mean_time_Myr is not 0: the column weights are instantaneous",
        )
    logs = same_build_and_parameters(params, run_dirs, args.startup_log, "four")
    rep.info(
        "same build and parameters",
        "four runs; "
        + "; ".join(f"{v}" for k, v in logs["two-star"].items() if k != "slot frame"),
    )
    frame = slot_frame(logs["two-star"]["slot frame"])
    box = ab["box"]
    star_a = np.asarray(fix["star_a_kpc"], float)
    star_b = np.asarray(fix["star_b_kpc"], float)
    expect = {
        "two-star": [star_a, star_b],
        "star A": [star_a],
        "star A again": [star_a],
        "star B": [star_b],
    }
    star_id = check_star_positions(
        paths,
        expect,
        {
            "star A": ("two-star", slice(0, 1)),
            "star A again": ("two-star", slice(0, 1)),
            "star B": ("two-star", slice(1, 2)),
        },
        box,
    )
    rep.info(
        "stars",
        f"the two-star run holds both stars, the one-star runs star A, star B and star A, at the "
        f"fixture positions and with the IDs of the two-star run ({star_id['two-star']})",
    )

    slab = tuple(fix["slab_x_kpc"])
    in_slab = (ab["Coordinates"][:, 0] >= slab[0]) & (
        ab["Coordinates"][:, 0] <= slab[1]
    )
    h2_region_ranges(first, ab, [("slab gas", in_slab), ("clear gas", ~in_slab)], rep)

    own = {k: runs[k]["LWOwnSpecificEnergies"] for k in runs}
    dis = {k: runs[k]["LWOwnDissociatingSpecificEnergies"] for k in runs}
    lit = {k: own[k] > 0.0 for k in runs}
    both = lit["star A"] & lit["star B"] & lit["two-star"]
    if not both.any():
        raise GateExit(EXIT_VOID, "void run, no particle is lit by both stars")

    slot_rule_control(frame, args.slots)
    pos = ab["Coordinates"]
    h_max = float(ab["SmoothingLengths"].max())
    images, reach = {}, {}
    for label, star in (("star A", star_a), ("star B", star_b)):
        images[label], reach[label] = image_reach(
            label, pos, star, box, lit[label], h_max
        )
    slots = {
        k: np.stack(
            [packet_slot(frame, images[k][0][:, i, :], args.slots) for i in range(27)],
            axis=1,
        )
        for k in images
    }
    near = {k: images[k][1] <= reach[k] for k in images}
    shared = np.zeros(len(pos), bool)
    for i in range(27):
        for j in range(27):
            shared |= (
                near["star A"][:, i]
                & near["star B"][:, j]
                & (slots["star A"][:, i] == slots["star B"][:, j])
            )
    n_shared = int(np.sum(shared & both))
    h_min = float(ab["SmoothingLengths"].min())
    rep.info(
        "slot premise",
        f"reach of the light {reach['star A'] / h_min:.4g} and {reach['star B'] / h_min:.4g} h_min "
        f"(largest lit distance plus gamma h_max); {int(both.sum())} particles lit by both stars; "
        f"{n_shared} hold both lights in one slot",
    )
    if n_shared:
        raise GateExit(
            EXIT_VOID,
            f"void run, {n_shared} particles hold the light of both stars in one slot: "
            "the sum of the one-star runs is not the reference there",
        )

    steps = float(light_hops(first, ab, args.timesteps))
    ngb = kernel_neighbours(ab)
    k_terms = max(len(n) for n in ngb)
    p_power = float(params.get("GEARFeedback:ISRF_packet_cone_power", 4.0)) + 4.0
    h = {k: runs[k]["SmoothingLengths"] for k in runs}
    delta_sum = max(
        smoothing_gap(h["two-star"], h["star A"]),
        smoothing_gap(h["two-star"], h["star B"]),
    )
    delta_rep = smoothing_gap(h["star A"], h["star A again"])
    bar_sum = round_off_bar(steps, k_terms, p_power, delta_sum)
    bar_rep = round_off_bar(steps, k_terms, p_power, delta_rep)
    rep.info(
        "round-off bar",
        f"n (k 2^-24 + p delta_h): sum {steps:g} ({k_terms} x 2^-24 + {p_power:g} x {delta_sum:.3g}) "
        f"= {bar_sum:.3g}; repeat {bar_rep:.3g}",
    )
    held_sum, held_rep = previous["two-star"], previous["star A"]
    if not held_sum.any() or not held_rep.any():
        raise GateExit(
            EXIT_VOID, "void run, no particle held light at the previous snapshot"
        )
    for name, key in (("LW energy", own), ("dissociating energy", dis)):
        g = round_off_gaps(key["star A"], key["star A again"], held_rep, ngb, bar_rep)
        rep.info(
            "control of the bar",
            f"two identical star A runs, {name}: largest gap {g['held_own']:.3g} of the own value "
            f"({g['held_own'] / bar_rep:.3g} of the bar), front and dark {g['rest_local']:.3g} of the "
            f"kernel maximum ({g['rest_local'] / bar_rep:.3g} of the bar)",
        )
        if g["over_held"] or g["over_rest"]:
            raise GateExit(
                EXIT_VOID,
                f"void check, two identical runs differ by more than the round-off bar in the {name}: "
                "the bar is unfit",
            )

    for name, key in (("own LW energy", own), ("own dissociating LW energy", dis)):
        g = round_off_gaps(
            key["two-star"], key["star A"] + key["star B"], held_sum, ngb, bar_sum
        )
        rep.check(
            f"{name}: two stars equal the sum of the one-star runs, lit before",
            g["over_held"] == 0,
            f"{g['over_held']} of {g['n_held']} particles over the bar, largest gap over the own value "
            f"{g['held_own']:.3g}, bar {bar_sum:.3g}",
        )
        rep.check(
            f"{name}: two stars equal the sum of the one-star runs, light front and dark",
            g["over_rest"] == 0,
            f"{g['over_rest']} of {g['n_rest']} particles over the bar times the kernel maximum, "
            f"largest {g['rest_local']:.3g}; largest gap over the own value {g['rest_own']:.3g} (read only)",
        )
    d_a, d_b = dis["star A"][both], dis["star B"][both]
    n_a, n_b = runs["star A"][PARITY_COLUMN][both], runs["star B"][PARITY_COLUMN][both]
    n_ab = ab[PARITY_COLUMN][both]
    require_finite("columns of the particles lit by both", a=n_a, b=n_b, two_star=n_ab)
    if not np.all(d_a + d_b > 0.0):
        raise GateExit(
            EXIT_VOID,
            "void run, a particle lit by both has no dissociating energy",
        )
    if not np.all(n_ab > 0.0):
        raise GateExit(
            EXIT_BAR,
            "FAIL: the two-star column is zero at a particle lit by both that has dissociating energy",
        )
    mix = (d_a * n_a + d_b * n_b) / (d_a + d_b)
    gap_col = np.abs(n_ab / mix - 1.0)
    bar_col = 2.0 * bar_sum
    rep.check(
        "column of the two-star run: dissociating-energy-weighted mean of the one-star columns",
        bool(np.all(gap_col <= bar_col)),
        f"{int(np.sum(gap_col > bar_col))} of {int(both.sum())} particles lit by both outside "
        f"|N_AB / ((D_A N_A + D_B N_B) / (D_A + D_B)) - 1| <= 2 x {bar_sum:.3g}; "
        f"largest {float(gap_col.max()):.3g} ({float(gap_col.max()) / bar_col:.3g} of the bar)",
    )
    ratio_ab = dis["two-star"][both] / own["two-star"][both]
    ratio_sum = (dis["star A"][both] + dis["star B"][both]) / (
        own["star A"][both] + own["star B"][both]
    )
    require_finite(
        "own ratios of the particles lit by both",
        two_star=ratio_ab,
        one_star_sum=ratio_sum,
    )
    rep.reading(
        "ln of the two-star ratio over the ratio of the sums",
        f"largest |ln| {float(np.max(np.abs(np.log(ratio_ab / ratio_sum)))):.3g} "
        f"over {int(both.sum())} particles lit by both stars",
    )
    rep.reading(
        "H2 of the two-star run against the one-star runs",
        f"largest |ln| {float(np.max(np.abs(np.log(ab['H2I'] / runs['star A']['H2I'])))):.3g} (star A), "
        f"{float(np.max(np.abs(np.log(ab['H2I'] / runs['star B']['H2I'])))):.3g} (star B); "
        "the dissociation of H2 by the other star is not in the round-off bar",
    )

    cm = ab["unit_length"]
    for label, star in (("star A", star_a), ("star B", star_b)):
        snap = runs[label]
        l_hop = KERNEL_GAMMA * float(snap["SmoothingLengths"].max())
        n_ray, tv = ray_column(
            star,
            snap["Coordinates"],
            box,
            slab,
            fix["n_h2_clear_cm3"],
            fix["n_h2_slab_cm3"],
            l_hop,
        )
        n_ray *= cm
        bar = l_hop * cm * (h2_column_density(snap) + tv)
        n_code = snap[PARITY_COLUMN] / cm**2
        lit_s = lit[label]
        dev = np.abs(n_code - n_ray)
        out = lit_s & (dev > bar)
        seen = int(np.sum(lit_s & (np.abs(1.5 * n_code - n_ray) > bar)))
        rep.check(
            f"column of {label} against the straight ray",
            not out.any(),
            f"{int(out.sum())} of {int(lit_s.sum())} lit particles outside |N - N_ray| <= l_hop (n_H2 + TV); "
            f"worst {float(np.max((dev / bar)[lit_s])):.3g} of the bar; "
            f"ln(N / N_ray) median {float(np.median(np.log(n_code[lit_s] / n_ray[lit_s]))):.3g}",
        )
        rep.info(
            f"column error of 1.5 times, {label}",
            f"outside the bar at {seen} of {int(lit_s.sum())} lit particles",
        )
        if seen == 0:
            raise GateExit(
                EXIT_VOID,
                f"void check, a column of {label} 1.5 times too large is outside the bar nowhere",
            )
    return rep.exit_code()


MERGE_SEGMENT_POINTS = 17
MERGE_MIN_PROBES = 30
MERGE_MIN_ACTIVE = 10
MERGE_TEMPERATURE_SPREAD = 1e-3


def gate_merge(args: argparse.Namespace) -> int:
    """Check the merge of two lights with different columns in one reception slot.

    Star B sits behind star A on a line, so that a receiver in front of A is at distance d
    from A and 3 d from B. The lights of the two stars then reach the receiver in one slot
    and merge. Three runs share one binary: star A alone, star B alone, both.

    Reference. The merged transmission is T_AB = D_AB / E_AB from the own fields of the
    two-star run. With the shares kept apart, each at its own column, the transmission is
    T_ref = w_A t_A + w_B t_B, with t_s = D_s / E_s from the one-star run of star s and
    w_s = E_s / (E_A + E_B). The merge sets the transmission of the merged light to the
    energy-weighted mean of the shares and infers a column from it with the fit. In one gas
    (an isothermal fit, where the exponent does not depend on the density) the fit is
    log-convex in the column, so by Jensen's inequality the merged light is shielded no
    more than the shares kept apart. The merged column is at least the smallest share
    column, so the merged light is shielded less by at most a factor 1 / w_l, with w_l the
    energy fraction of the least-shielded light:

        1 - e  <=  R = T_AB / T_ref  <=  (1 / w_l) (1 + e).

    The merged column is at least the smaller share column, so also
    min(t_A, t_B) (1 - e) <= T_AB <= max(t_A, t_B) (1 + e), with no weight in it.

    Float term. e = (n (2 + 2 s) + 6) 2^-24 + s (r_H2 - 1). Per merge, the float32
    of the transmission (2^-24), of the column (s 2^-24 with s the log slope of the fit),
    the inverse of the fit (below s 2^-24) and the float sum of the energies (2^-24) give
    (2 + 2 s) 2^-24, and a light merges at most once per hop, n hops. The 6 2^-24 are the
    float ratios D / E and the weights. The last term is the columns of the three runs,
    each a sum of n_H2 along the path: the n_H2 of a particle in the three runs, at the
    reference and the last snapshot, lies within a factor r_H2 (the largest over the
    particles of its maximum over its minimum), so the columns differ by at most that
    factor and the transmission by s times it. The hop length does not enter: the one-star runs
    and the two-star run carry the same hops.

    Probes. Gas lit in all three runs, forward of star A (the weights at the receiver are
    then not larger than at the merge, where the packet was nearer to A), with the whole
    segment between the stars in the slot of the receiver (the merged origin is a mean of
    origins on the segment), and with the angle subtended by the stars at the receiver at
    most --max-subtended-deg. Beyond that angle the weights w_s of the one-star runs no
    longer give the composition of the merged light (E_AB differs from E_A + E_B by
    percents), and R below 1 occurs, while the bound without weights still holds. The angle
    limit is not derived. The bound without weights is held on every receiver ahead of
    star A with the segment in one slot, and the count beyond the angle limit is printed.

    Controls. A failed bound comes first: the gate then returns exit 1 before the controls
    and still prints the two readings above. The gate is void if fewer than
    MERGE_MIN_PROBES probes remain, if fewer than MERGE_MIN_ACTIVE have R above 1 + 2 e
    (the merge changes nothing otherwise), or if a merged column 1.05 times too large or a
    transmission 0.98 times too low is inside the bar at every probe.

    The --plant options change the arrays read, as a known error would: the transmission
    of the two-star run times a factor, its column times a factor (the transmission follows
    the fit), a NaN in its dissociating energy.

    Raises
    ------
    GateExit
        EXIT_VOID if a premise or a control is not met, EXIT_NONFINITE on a NaN.
    """
    rep = Report()
    fix = load_json(args.fixture, "geometry file")
    for key in ("box_kpc", "star_a_kpc", "star_b_kpc"):
        if key not in fix:
            raise GateExit(EXIT_MISSING, f"geometry file lacks {key}")
    fields = REQUIRED_GAS + REQUIRED_OWN + REQUIRED_COLUMN
    first = load_snapshot(args.first, REQUIRED_GAS)
    ab = load_snapshot(args.last, fields)
    if args.plant_nan:
        ab["LWOwnDissociatingSpecificEnergies"][
            int(np.argmax(ab["LWOwnSpecificEnergies"]))
        ] = np.nan
    require_finite("two-star snapshot", **{k: ab[k] for k in fields})
    check_box_faces(first)
    ids = ab["ParticleIDs"]
    align_to_ids(first, ids, "snapshot 1")
    run_dirs = {"star A": args.only_a, "star B": args.only_b}
    runs, paths = load_one_star_runs(run_dirs, args.last, ab, ids, fields)
    params = read_params(args.params)
    calibrate_temperatures(first, ab, params, rep)
    check_premise_parameters(params, rep, args.startup_log)
    logs = same_build_and_parameters(params, run_dirs, args.startup_log, "three")
    rep.info(
        "same build and parameters",
        "three runs; "
        + "; ".join(f"{v}" for k, v in logs["two-star"].items() if k != "slot frame"),
    )
    frame = slot_frame(logs["two-star"]["slot frame"])
    box = ab["box"]
    star_a = np.asarray(fix["star_a_kpc"], float)
    star_b = np.asarray(fix["star_b_kpc"], float)
    star_id = check_star_positions(
        paths,
        {"two-star": [star_a, star_b], "star A": [star_a], "star B": [star_b]},
        {"star A": ("two-star", slice(0, 1)), "star B": ("two-star", slice(1, 2))},
        box,
    )
    rep.info(
        "stars",
        f"the two-star run holds both stars, the one-star runs star A and star B, at the "
        f"fixture positions and with the IDs of the two-star run ({star_id['two-star']})",
    )

    temp = ab["Temperatures"]
    spread = float(temp.max() / temp.min() - 1.0)
    if not spread <= MERGE_TEMPERATURE_SPREAD:
        raise GateExit(
            EXIT_VOID,
            f"void run, the gas is not isothermal: T spans {spread:.3g} of its minimum, "
            f"above {MERGE_TEMPERATURE_SPREAD:g} (the exponent of the fit would differ along the path)",
        )
    n_ref = np.stack(
        [h2_column_density(first)] + [h2_column_density(s) for s in runs.values()]
    )
    h2_region_ranges(first, ab, [("", np.ones(len(ids), bool))], rep)
    eps_h2 = float(np.max(n_ref.max(axis=0) / n_ref.min(axis=0))) - 1.0

    own, ratio = {}, {}
    for k, snap in runs.items():
        own[k], ratio[k] = own_transmission(snap, args.population_factor)
    lit = {k: own[k] > 0.0 for k in runs}
    slot_rule_control(frame, args.slots)
    pos = ab["Coordinates"]
    h_max = float(ab["SmoothingLengths"].max())
    rows = np.arange(len(pos))
    disp, dist = {}, {}
    for label, star in (("star A", star_a), ("star B", star_b)):
        images, _ = image_reach(label, pos, star, box, lit[label], h_max)
        nearest = np.argmin(images[1], axis=1)
        disp[label] = images[0][rows, nearest]
        dist[label] = images[1][rows, nearest]
    seg_slots = []
    for t in np.linspace(0.0, 1.0, MERGE_SEGMENT_POINTS):
        d = pos - (star_a + t * (star_b - star_a))[None, :]
        seg_slots.append(packet_slot(frame, d - box * np.round(d / box), args.slots))
    in_one_slot = np.all(np.stack(seg_slots) == seg_slots[0][None, :], axis=0)
    gap = float(np.linalg.norm(star_b - star_a))
    forward = disp["star A"] @ ((star_a - star_b) / gap) > 0.0
    cos_sub = (dist["star A"] ** 2 + dist["star B"] ** 2 - gap**2) / (
        2.0 * dist["star A"] * dist["star B"]
    )
    subtended = np.degrees(np.arccos(np.clip(cos_sub, -1.0, 1.0)))
    held = np.ones(len(ids), bool)
    for label in runs:
        before = load_snapshot(
            previous_snapshot(paths[label]), ("ParticleIDs", "LWOwnSpecificEnergies")
        )
        align_to_ids(before, ids, f"{label} previous snapshot")
        held &= before["LWOwnSpecificEnergies"] > 0.0
    both = lit["star A"] & lit["star B"] & lit["two-star"] & held
    shared = both & in_one_slot & forward
    probes = shared & (subtended <= args.max_subtended_deg)
    n_probes = int(probes.sum())
    rep.info(
        "probes",
        f"{int(both.sum())} particles lit in all three runs, also at the previous snapshot, "
        f"{int(shared.sum())} forward of star A with "
        f"the segment between the stars in one slot, {n_probes} within {args.max_subtended_deg:g} degrees "
        f"subtended by the stars",
    )
    if n_probes < MERGE_MIN_PROBES:
        raise GateExit(
            EXIT_VOID, f"void run, {n_probes} probes, fewer than {MERGE_MIN_PROBES}"
        )

    e_a, e_b = own["star A"], own["star B"]
    e_sum = e_a + e_b
    w_a = np.divide(e_a, e_sum, out=np.zeros_like(e_sum), where=e_sum > 0.0)
    t_a, t_b, t_ab = ratio["star A"], ratio["star B"], ratio["two-star"]
    dens = gas_number_density(ab)
    cm = ab["unit_length"]
    n_h2 = h2_column_density(ab)
    column = ab[PARITY_COLUMN] / cm**2

    def column_error(t: np.ndarray, factor: float) -> np.ndarray:
        return (
            t
            * transmission(factor * column, temp, dens)
            / transmission(column, temp, dens)
        )

    t_ab = t_ab * args.plant_transmission
    if args.plant_column != 1.0:
        t_ab = column_error(t_ab, args.plant_column)
    require_finite(
        "ratios of the probes",
        t_a=t_a[probes],
        t_b=t_b[probes],
        t_ab=t_ab[probes],
        w_a=w_a[probes],
    )
    t_ref = w_a * t_a + (1.0 - w_a) * t_b
    if not np.all(t_ref[probes] > 0.0):
        raise GateExit(EXIT_VOID, "void run, a probe has a zero reference transmission")
    r_ratio = t_ab / np.where(t_ref > 0.0, t_ref, 1.0)
    w_least = np.where(t_a >= t_b, w_a, 1.0 - w_a)
    slope = np.maximum(
        log_slope(np.maximum(n_h2 * dist["star A"] * cm, 1.0), temp, dens),
        log_slope(np.maximum(n_h2 * dist["star B"] * cm, 1.0), temp, dens),
    )
    n_hops = light_hops(first, ab, args.timesteps)
    eps = (n_hops * (2.0 + 2.0 * slope) + 6.0) * FLOAT32_EPS + slope * eps_h2
    rep.info(
        "bar term",
        f"e = (n (2 + 2 s) + 6) 2^-24 + s (r_H2 - 1): n = {n_hops} hops, s up to "
        f"{float(slope[probes].max()):.3g}, r_H2 - 1 = {eps_h2:.3g}; e from "
        f"{float(eps[probes].min()):.3g} to {float(eps[probes].max()):.3g}",
    )
    require_finite("reference ratio of the probes", r=r_ratio[probes])
    low = probes & (r_ratio < 1.0 - eps)
    high = probes & (r_ratio * w_least > 1.0 + eps)
    rep.check(
        "merged transmission is not below the separate shares",
        not low.any(),
        f"{int(low.sum())} of {n_probes} probes with R < 1 - e; R from "
        f"{float(r_ratio[probes].min()):.6g} to {float(r_ratio[probes].max()):.6g}",
    )
    rep.check(
        "merged transmission is at most 1 / w_l times the separate shares",
        not high.any(),
        f"{int(high.sum())} of {n_probes} probes with R w_l > 1 + e; largest R w_l "
        f"{float(np.max((r_ratio * w_least)[probes])):.6g}",
    )
    require_finite(
        "ratios of the receivers ahead of star A",
        t_a=t_a[shared],
        t_b=t_b[shared],
        t_ab=t_ab[shared],
    )
    outside = shared & (
        (t_ab > np.maximum(t_a, t_b) * (1.0 + eps))
        | (t_ab < np.minimum(t_a, t_b) * (1.0 - eps))
    )
    rep.check(
        "merged transmission between the transmissions of the two stars",
        not outside.any(),
        f"{int(outside.sum())} of {int(shared.sum())} receivers ahead of star A outside "
        f"[min t, max t] widened by e",
    )

    beyond = shared & ~probes
    if beyond.any():
        rep.reading(
            "probes beyond the angle limit",
            f"{int(beyond.sum())} particles; R from {float(np.min(r_ratio[beyond])):.6g} to "
            f"{float(np.max(r_ratio[beyond])):.6g}, {int(np.sum(beyond & (r_ratio < 1.0 - eps)))} below 1 - e",
        )
    gap_e = np.abs(
        ab["LWOwnSpecificEnergies"] / np.where(e_sum > 0.0, e_sum, 1.0) - 1.0
    )
    rep.reading(
        "E_AB over E_A + E_B",
        f"largest |ratio - 1| {float(gap_e[probes].max()):.3g} over the probes",
    )

    if rep.failed:
        # The controls below build on the measured t_ab, so a faulty t_ab can void them.
        return rep.exit_code()

    merged = probes & (r_ratio > 1.0 + 2.0 * eps)
    active = int(merged.sum())
    rep.info("merge acts", f"{active} probes with R above 1 + 2 e")
    if active < MERGE_MIN_ACTIVE:
        raise GateExit(
            EXIT_VOID,
            f"void run, the merge changes the transmission at {active} probes, fewer than {MERGE_MIN_ACTIVE}",
        )
    for what, t_plant in (
        ("transmission x0.98", t_ab * 0.98),
        ("merged column x1.05", column_error(t_ab, 1.05)),
    ):
        caught = probes & (t_plant / np.where(t_ref > 0.0, t_ref, 1.0) < 1.0 - eps)
        seen = int(caught.sum())
        rep.info(
            f"plant {what}",
            f"outside the bar at {seen} of {n_probes} probes, {int((caught & merged).sum())} "
            f"of them where the merge acts ({active} such probes)",
        )
        if seen == 0:
            raise GateExit(
                EXIT_VOID,
                f"void check, the plant {what} is inside the bar at every probe",
            )
    return rep.exit_code()


def velocity_bar(
    r: np.ndarray,
    h: np.ndarray,
    depth: np.ndarray,
    n_range: Tuple[float, float],
    reach: float,
    temp: np.ndarray,
    dens: np.ndarray,
    reset: bool,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return the lower and upper bound of ln(own ratio) of the cloud probes.

    A hop books the mean n of its two ends, and a resetting hop only the receiver's half,
    so with a reset the column is n (d + x - l/2), with l <= R = gamma h_max the resetting
    hop, x in [0, l] the part of it in front of the face and d the path inside the cloud:
    n_min (d - min(d, R)/2) <= N <= n_max (d + R/2). Without a reset the column telescopes
    to n r over all the gas: n_min r <= N <= n_max r. The factor falls with the column, so
    the bound on ln t is that of the opposite column. The float term is that of the
    star-lit gate for a slope of at most 1.
    """
    n_min, n_max = n_range
    eps = (r / np.maximum(h, 1e-300) + 2.0) * 4.0 * FLOAT32_EPS
    col_hi = n_max * (depth + 0.5 * reach) if reset else n_max * r
    col_lo = n_min * (depth - 0.5 * np.minimum(depth, reach)) if reset else n_min * r
    lo = np.log(transmission(col_hi, temp, dens)) - eps
    hi = np.log(transmission(col_lo, temp, dens)) + eps
    return lo, hi


def gate_velocity(args: argparse.Namespace) -> int:
    """Check the reset of the carried column by a velocity shift.

    The cloud moves radially away from the star. Light that crosses gas moving by more
    than three line widths (3 b, b = sqrt(2 k T / m_H2)) relative to the column it carries
    sees fresh absorption: the transport resets the carried column. The check reads the
    particles inside the cloud and compares their line transmission with the bar of the
    reset (the column of the cloud alone) or of no reset (the column of all the gas from
    the star). The expected case follows the speed written in fixture.json: more than 3
    widths gives the reset. The run lasts 16 steps (run.sh passes -n 15), so that the light crosses the cloud face by several hops and the light of the
    periodic images of the star has not yet reached the probes.

    Bar. Per particle in the cloud at r < L/2 - 2h, with d the path from the cloud face to
    the particle and R = gamma h_max the largest hop of the transport (gamma = 1.936 for
    the Wendland C2 kernel), the own ratio lies between f(n_max (d + R/2)) and
    f(n_min (d - min(d, R)/2)) for the reset, and between f(n_max r) and f(n_min r) for no
    reset, with f the shielding function and n_min, n_max the extreme H2 densities of the
    gas in the snapshot. A hop books the mean H2 density of its two ends, and the hop that
    resets books only the receiver's half of its path, so the face is placed within half a
    hop. The speed of 1 width is the control: a run that shows a reset there fails.

    Resolution. Deeper than about one hop (R) behind the face, the reset bar accepts a
    column up to R/2 (about 0.97 h) too small. A reset that comes late by a quarter of R is
    caught only by probes shallower than h. A reset that comes late by one h is caught with
    a margin of about 0.03 h.
    """
    rep = Report()
    fix = load_json(args.fixture, "geometry file")
    first = load_snapshot(args.first, REQUIRED_GAS)
    last = load_snapshot(args.last, REQUIRED_GAS + REQUIRED_LW + REQUIRED_OWN)
    require_finite(
        "last snapshot",
        **{k: last[k] for k in REQUIRED_GAS + REQUIRED_LW + REQUIRED_OWN},
    )
    check_box_faces(first)
    params = read_params(args.params)
    calibrate_temperatures(first, last, params, rep)
    check_premise_parameters(params, rep, args.startup_log)
    star = np.array(fix["star_kpc"])
    r, h, mask = probe_geometry(last, star)
    cm = last["unit_length"]
    face, outer = (v * cm for v in fix["cloud_radius_kpc"])
    in_cloud = mask & (r > face) & (r < outer)
    read = probe_premises(first, last, in_cloud, np.full(len(mask), np.inf), rep)
    lw, meas = own_transmission(last, args.population_factor)
    lit = read & (lw > 0.0)
    if not lit.any():
        raise GateExit(EXIT_VOID, "void run, no lit probe inside the cloud")
    require_finite("measured own ratio", ratio=meas[lit])
    dens, temp = gas_number_density(last), last["Temperatures"]
    n_h2 = h2_column_density(last)
    require_finite("n_H2", n_h2=n_h2[mask])
    dv = float(fix["cloud_speed_widths"])
    reset = dv > WIDTH_RESET if args.case == "auto" else args.case == "reset"
    gas = in_cloud if reset else mask
    n_range = (float(n_h2[gas].min()), float(n_h2[gas].max()))
    near = mask & (r > face - 2.0 * KERNEL_GAMMA * float(h[mask].max()))
    reach = KERNEL_GAMMA * float(h[near].max())
    depth = np.maximum(r - face, 0.0)
    lo, hi = velocity_bar(r, h, depth, n_range, reach, temp, dens, reset)
    ln_t = np.log(np.maximum(meas, 1e-300))
    require_finite("velocity bar", lo=lo[lit], hi=hi[lit], ln_ratio=ln_t[lit])
    dark = lit & (ln_t < lo)
    bright = lit & (ln_t > hi)
    shallow = lit & (depth < h)
    rep.info(
        "velocity bar",
        f"n_H2 {n_range[0]:.5g} to {n_range[1]:.5g} cm^-3, reach gamma h_max = {reach:.4g} cm, "
        f"{int(lit.sum())} lit probes, {int(shallow.sum())} less than one h deep",
    )
    rep.check(
        f"cloud probes follow the {'own' if reset else 'full'} column",
        not (dark | bright).any(),
        f"{int(dark.sum())} too dark and {int(bright.sum())} too bright of {int(lit.sum())} probes "
        f"({int((dark | bright)[shallow].sum())} of {int(shallow.sum())} less than one h deep); "
        f"cloud speed {dv:g} widths, expected {'reset' if reset else 'no reset'}",
    )
    return rep.exit_code()


def raw_gas_datasets(path: str) -> Dict[str, np.ndarray]:
    """Return every PartType0 dataset of a snapshot as stored, sorted by particle ID."""
    try:
        f = h5py.File(path, "r")
    except OSError as err:
        raise GateExit(EXIT_MISSING, f"snapshot {path} cannot be opened: {err}")
    with f:
        if "PartType0" not in f or "ParticleIDs" not in f["PartType0"]:
            raise GateExit(EXIT_MISSING, f"{path} has no PartType0 particle IDs")
        g = f["PartType0"]
        order = np.argsort(g["ParticleIDs"][:])
        return {k: g[k][:][order] for k in g}


def differing_rows(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Return a mask of the particles whose stored bytes differ."""
    bx = np.ascontiguousarray(x).view(np.uint8).reshape(len(x), -1)
    by = np.ascontiguousarray(y).view(np.uint8).reshape(len(y), -1)
    return np.any(bx != by, axis=1)


def kernel_neighbours(snap: dict) -> List[List[int]]:
    """Return, for each particle, the particles within gamma h of it (periodic)."""
    from scipy.spatial import cKDTree

    box = snap["box"]
    pos = np.mod(snap["Coordinates"], box)
    tree = cKDTree(pos, boxsize=box)
    return tree.query_ball_point(pos, KERNEL_GAMMA * snap["SmoothingLengths"])


def gate_parity(args: argparse.Namespace) -> int:
    """Compare two runs particle by particle: two rank counts, or a restart.

    restart: the same binary and rank count, resumed from a restart file. Every
    LW and packet field must be equal bit for bit.

    ranks: the reordered float sums of the transport give a round-off gap. A
    particle's field is a sum of positive shares, each a weight times the
    sender's energy. A sum of k float32 terms errs by at most k 2^-24 of its
    value, and a smoothing length that differs by delta_h changes a weight of
    power p by p delta_h of its value away from the edge of the kernel. Over n
    steps the light crosses n such sums, so a particle that held light at the
    previous snapshot has a gap of at most n (k 2^-24 + p delta_h) of its own
    value. A particle first lit after the previous snapshot is at the light
    front: its light came through weights near the kernel edge, where the
    relative change of a weight is not bounded, so it is held to the same bar
    times the largest value in its kernel, which is weaker.

    restart also needs some particle dark at --stop that is lit at the compared snapshot,
    else the run is void. The same binary, rank count and one thread make the run repeat
    exactly; other fields are printed only.

    The code does not count the booked shares of other ranks, the probes on another rank
    or the slots that wait at a restart. Without a counters file the check therefore
    prints REDUCED and exits with class 5 when the comparison passes: the values agree, but
    the run is not shown to have exercised the transport between ranks or the restore of
    the held light. A counters file (--counters, JSON) from an instrumented build restores
    the full check: it must give probes_on_other_rank and foreign_bookings for ranks,
    held_lw_slots_at_restart and refits_after_restart for restart, each above 0, and may
    give steps in place of --first.
    """
    rep = Report()
    gated = ("LWSpecificEnergies", "LWDissociatingSpecificEnergies", PARITY_COLUMN)
    geom = ("ParticleIDs", "Coordinates", "SmoothingLengths")
    a = load_snapshot(args.a, geom + gated)
    b = load_snapshot(args.b, geom + gated)
    counters = load_json(args.counters, "counters file") if args.counters else {}
    need = (
        ["probes_on_other_rank", "foreign_bookings"]
        if args.mode == "ranks"
        else ["held_lw_slots_at_restart", "refits_after_restart"]
    )
    reduced = args.counters is None
    if not reduced:
        for key in need:
            if not float(counters.get(key, 0)) > 0:
                raise GateExit(
                    EXIT_VOID,
                    f"void run, {key} is {counters.get(key, 'absent')} (must be above 0)",
                )
    if not a["time"] == b["time"]:
        raise GateExit(
            EXIT_VOID,
            f"void run, the snapshots are at times {a['time']} and {b['time']}",
        )
    oa, ob = np.argsort(a["ParticleIDs"]), np.argsort(b["ParticleIDs"])
    if not np.array_equal(a["ParticleIDs"][oa], b["ParticleIDs"][ob]):
        raise GateExit(
            EXIT_VOID, "void run, the two snapshots hold different particles"
        )
    for key in gated:
        require_finite(key, a=a[key], b=b[key])
    if reduced:
        print(
            "REDUCED  no counters file: the run is not shown to exercise the "
            f"comparison ({', '.join(need)} not checked); a pass proves agreement only"
        )
    else:
        rep.info("premises", ", ".join(f"{k} {counters[k]}" for k in need))

    if args.mode == "restart":
        if args.stop is None:
            raise GateExit(EXIT_MISSING, "restart mode needs --stop")
        stop = load_snapshot(args.stop, ("ParticleIDs", "LWSpecificEnergies"))
        os_ = np.argsort(stop["ParticleIDs"])
        if not np.array_equal(stop["ParticleIDs"][os_], a["ParticleIDs"][oa]):
            raise GateExit(
                EXIT_VOID, "void run, the stop snapshot holds other particles"
            )
        dark = stop["LWSpecificEnergies"][os_] == 0.0
        new_lit = int(np.sum(dark & (a["LWSpecificEnergies"][oa] > 0.0)))
        if new_lit == 0:
            raise GateExit(
                EXIT_VOID, "void run, no particle dark at the stop is lit after it"
            )
        rep.info("lit after the restart", f"{new_lit} particles dark at the stop")
        ra, rb = raw_gas_datasets(args.a), raw_gas_datasets(args.b)
        for key in sorted(set(ra) | set(rb)):
            if key not in ra or key not in rb:
                raise GateExit(EXIT_MISSING, f"{key} is in one snapshot only")
            neq = differing_rows(ra[key], rb[key])
            detail = f"{int(neq.sum())} of {len(neq)} particles differ"
            if key in gated or key.startswith(("LW", "Packet")):
                rep.check(f"{key} bitwise", not neq.any(), detail)
            else:
                rep.reading(f"{key} bitwise", detail)
        return EXIT_REDUCED if reduced and not rep.failed else rep.exit_code()

    if "steps" in counters:
        steps = float(counters["steps"])
    else:
        if args.first is None:
            raise GateExit(
                EXIT_MISSING, "ranks mode needs --first or a counters file with steps"
            )
        steps = float(light_hops(load_snapshot(args.first, geom), a))
    ngb = kernel_neighbours(a)
    k_terms = max(len(n) for n in ngb)
    params = read_params(args.params) if args.params else {}
    p_power = float(params.get("GEARFeedback:ISRF_packet_cone_power", 4.0)) + 4.0
    ha, hb = a["SmoothingLengths"][oa], b["SmoothingLengths"][ob]
    delta_h = smoothing_gap(ha, hb)
    bar = round_off_bar(steps, k_terms, p_power, delta_h)
    rep.info(
        "round-off bar",
        f"n (k 2^-24 + p delta_h) = {steps:g} ({k_terms} x 2^-24 + {p_power:g} x "
        f"{delta_h:.3g}) = {bar:.3g} of the largest value in the kernel",
    )
    if args.previous is None:
        raise GateExit(EXIT_MISSING, "ranks mode needs --previous")
    prev = load_snapshot(args.previous, ("ParticleIDs", "LWSpecificEnergies"))
    op = np.argsort(prev["ParticleIDs"])
    if not np.array_equal(prev["ParticleIDs"][op], a["ParticleIDs"][oa]):
        raise GateExit(
            EXIT_VOID, "void run, the previous snapshot holds other particles"
        )
    held = np.empty(len(oa), bool)
    held[oa] = prev["LWSpecificEnergies"][op] > 0.0
    front = ~held & (a["LWSpecificEnergies"] > 0.0)
    if not held.any():
        raise GateExit(EXIT_VOID, "void run, no particle held light at --previous")
    rep.info(
        "particles",
        f"{int(held.sum())} held light at the previous snapshot, {int(front.sum())} "
        "first lit after it (light front)",
    )
    for key in gated:
        x = a[key]
        y = np.empty_like(x)
        y[oa] = b[key][ob]
        g = round_off_gaps(x, y, held, ngb, bar)
        rep.check(
            f"{key} round-off, lit before",
            g["over_held"] == 0,
            f"{g['over_held']} of {g['n_held']} particles over the bar, "
            f"largest gap over the own value {g['held_own']:.3g}, bar {bar:.3g}",
        )
        rep.check(
            f"{key} round-off, light front and dark",
            g["over_rest"] == 0,
            f"{g['over_rest']} of {g['n_rest']} particles over the bar times "
            f"the kernel maximum, largest {g['rest_local']:.3g}; largest gap over the "
            f"own value {g['rest_own']:.3g} (read only)",
        )
    return EXIT_REDUCED if reduced and not rep.failed else rep.exit_code()


def gate_stale_key(args: argparse.Namespace) -> int:
    """Check that a given GeajayCooling:h2_transported_lw_rate_shielding has no effect.

    The run gave the removed key a value that contradicts the transported column.
    It must start, and the SWIFT start-up line must report background_only, which only the switch sets.
    """
    rep = Report()
    try:
        text = open(args.log).read()
    except OSError as err:
        raise GateExit(EXIT_MISSING, f"log {args.log} is missing: {err}")
    rep.check(
        "run started and stopped cleanly",
        args.exit_status == 0,
        f"exit status {args.exit_status}",
    )
    values = re.findall(r"h2_transported_lw_rate_shielding = (\d+)", text)
    rep.check(
        "SWIFT start-up line reports background_only (1) for the switch on",
        values == ["1"],
        f"start-up values {values}",
    )
    return rep.exit_code()


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(sp: argparse.ArgumentParser, counters: bool = True) -> None:
        sp.add_argument("--first", required=True, help="First snapshot")
        sp.add_argument("--last", required=True, help="Last snapshot")
        sp.add_argument("--fixture", default="fixture.json")
        sp.add_argument("--params", default="used_parameters.yml")
        sp.add_argument(
            "--startup-log",
            default=None,
            help="swift log with the library start-up lines (output.log)",
        )
        sp.add_argument(
            "--population-factor",
            type=float,
            default=1.0,
            help="dissociation factor f of the star (1 with "
            "GEARFeedback:ISRF_LW_population_dissociation: 0); the prediction is "
            "f times the line transmission",
        )
        if counters:
            sp.add_argument("--counters", default=None)

    for name, fn in (
        ("starlit", gate_starlit),
        ("twosource", gate_twosource),
        ("merge", gate_merge),
        ("velocity", gate_velocity),
    ):
        sp = sub.add_parser(name)
        common(sp, counters=name not in ("twosource", "merge"))
        if name in ("starlit", "twosource", "merge"):
            sp.add_argument(
                "--timesteps",
                required=True,
                help="timesteps.txt of the run: the hop count, and the premises of the kernel-mean check",
            )
        if name == "velocity":
            sp.add_argument(
                "--case", choices=["auto", "reset", "noreset"], default="auto"
            )
        if name == "merge":
            sp.add_argument(
                "--max-subtended-deg",
                type=float,
                default=10.0,
                help="largest angle subtended by the two stars at a probe",
            )
            sp.add_argument("--plant-transmission", type=float, default=1.0)
            sp.add_argument("--plant-column", type=float, default=1.0)
            sp.add_argument("--plant-nan", action="store_true")
        if name in ("twosource", "merge"):
            flags = [
                ("--only-a", "run directory of star A alone"),
                ("--only-b", "run directory of star B alone"),
            ]
            if name == "twosource":
                flags.append(("--repeat-a", "run directory of star A alone, run again"))
            for flag, what in flags:
                sp.add_argument(flag, required=True, help=what)
            sp.add_argument(
                "--slots",
                type=int,
                required=True,
                help="RADIATION_PACKET_SLOTS of the build (config.h)",
            )
        sp.set_defaults(fn=fn)
    sp = sub.add_parser("parity")
    sp.add_argument("--a", required=True)
    sp.add_argument("--b", required=True)
    sp.add_argument("--mode", choices=["ranks", "restart"], required=True)
    sp.add_argument(
        "--counters",
        default=None,
        help="counters file of the premises; without it the check is reduced",
    )
    sp.add_argument(
        "--first",
        default=None,
        help="ranks: first snapshot of run a, whose time gives the step count",
    )
    sp.add_argument(
        "--stop", default=None, help="restart: snapshot of run a at the stop time"
    )
    sp.add_argument(
        "--params", default=None, help="ranks: used_parameters.yml, for the cone power"
    )
    sp.add_argument(
        "--previous",
        default=None,
        help="ranks: snapshot of run a before the compared one, to find the light front",
    )
    sp.set_defaults(fn=gate_parity)
    sp = sub.add_parser("stale_key")
    sp.add_argument("--log", required=True)
    sp.add_argument("--exit-status", type=int, required=True)
    sp.set_defaults(fn=gate_stale_key)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        code = args.fn(args)
    except GateExit as stop:
        print(f"FAIL  {stop.message}")
        code = stop.code
    print(f"exit class {code}")
    return code


if __name__ == "__main__":
    sys.exit(main())
