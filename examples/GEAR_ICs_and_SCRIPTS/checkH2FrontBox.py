"""Check the H2 front that one star dissociates in a uniform molecular box against a 1D reference.

The front error and the dissociated mass ratio come from h2_front_reader.py. This script chooses the snapshots of
each run, refuses a run whose parameters differ from the ones the test is defined for, and applies the bars.

  checkH2FrontBox.py overrides coarse|dense <leg or density>   print the swift -P overrides of one leg
  checkH2FrontBox.py gas <density>                             print the hydrogen density and the gas particle mass of a dense box
  checkH2FrontBox.py glass <glass cube>                        check the particle positions of the glass cube
  checkH2FrontBox.py coarse <run dir> <reference.json>         four legs, gas shifted by 0, 0.5, 0.25, 0.75 glass cells
  checkH2FrontBox.py dense <leg dir> <reference.json>          one leg of a dense box

coarse: the run dir holds the four legs (shift_0, shift_0p5, shift_0p25, shift_0p75). Every leg is read at the five
snapshots from 4.0 to 5.0 Myr. A leg passes when the median front error is within 0.5 h and the median ratio of
the dissociated H2 mass to the reference is positive with |ln ratio| <= 0.777. The test passes when all four legs pass.

dense: the leg is read at the five snapshots at 0.80, 0.85, 0.90, 0.95 and 1.00 of the end time of the reference.
It passes when the median front error is within 0.5 h. The mass ratio is printed.

A snapshot with no reference front counts as a failed leg. A value that is not finite makes the run invalid.
Exit codes: 0 pass, 1 fail, 2 a leg or a window snapshot is missing, 3 invalid (a value is not finite, the
parameters or the reference differ from the test, or the script failed).
"""

import argparse
import glob
import hashlib
import json
import math
import os
import sys

import h5py
import numpy as np
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h2_front_reader as reader  # noqa: E402

FRONT_BAR_H = reader.BAR_H
LN_MASS_BAR = 0.777  # |ln 0.46|

COARSE_TIMES_MYR = [4.0, 4.25, 4.5, 4.75, 5.0]
COARSE_SNAPSHOT_TOLERANCE_MYR = 0.01
COARSE_REFERENCE_SHA256 = (
    "f6a5c4f99569ab3e5666a0c67279a6c9338e2a1e644b760b0f7e5a2362da34b5"
)
# The glass cube is pinned by its particle positions: the files of two downloads differ in metadata only.
GLASS_COORDINATES_SHA256 = (
    "7505d7155f7b571ef025bbb9141e5989132c248fa6ca5406b7331d8fe7b7d5a0"
)
# Gas shift in glass cells of each leg, and the initial conditions file it runs from.
COARSE_LEGS = {
    "shift_0": (0.0, "IC_coarse_shift_0.hdf5"),
    "shift_0p5": (0.5, "IC_coarse_shift_0p5.hdf5"),
    "shift_0p25": (0.25, "IC_coarse_shift_0p25.hdf5"),
    "shift_0p75": (0.75, "IC_coarse_shift_0p75.hdf5"),
}

DENSE_WINDOW_SLOTS = (16, 17, 18, 19, 20)  # snapshots at k / 20 of the end time
DENSE_SLOT_TOLERANCE = 0.002  # of the end time
# Per gas density in cm^-3: the reference, its hash, and the time settings of the run (the run lasts until the
# reference front reaches 90 per cent of its steady radius).
DENSE_BOXES = {
    "1e4": dict(
        n_hydrogen=1e4,
        gas_mass_msun="0.0038598921525179047",
        reference="ref_nH1e4.json",
        sha256="cd63a7720dc7937eb1ada671d6342ee5e2e30dfbf4f2f23f9ed1c3667f353005",
        time_end="3.784035011e-05",
        dt_max="3.78404e-08",
        snapshot_delta="1.892017505e-06",
        hii_radius_kpc="0.000146",
    ),
    "1e5": dict(
        n_hydrogen=1e5,
        gas_mass_msun="7.741995126866071e-05",
        reference="ref_nH1e5.json",
        sha256="8eafbbe8d5aa7f7635cede6722944dd6b3971b82f9e027771a47377f038f930d",
        time_end="3.057909373e-06",
        dt_max="3.05791e-09",
        snapshot_delta="1.528954687e-07",
        hii_radius_kpc="1.84e-05",
    ),
    "1e6": dict(
        n_hydrogen=1e6,
        gas_mass_msun="1.3943028235100683e-06",
        reference="ref_nH1e6.json",
        sha256="376af71409c0c92744f1372c260fdd0dcf49023d7cc705b0efdb6c50afde1899",
        time_end="2.464736318e-07",
        dt_max="2.46474e-10",
        snapshot_delta="1.232368159e-08",
        hii_radius_kpc="2.24e-06",
    ),
}

# Settings of the box that used_parameters.yml must hold, as section:key.
COMMON_SETTINGS = {
    "GEARFeedback:ISRF_cooling_field": "own_transmission",
    "GEARFeedback:ISRF_LW_population_dissociation": 0,
    "GEARFeedback:ISRF_packet_light_speed": "cap",
    "GEARFeedback:with_photoionization": 0,
    "GeajayCooling:h2_self_shielding": "transported_column_background_Jeans",
    "GeajayCooling:solver": 1,
    "GeajayCooling:initial_h2i_to_h_ratio": 0.49,
    "GeajayCooling:dust_to_gas_model": "linear",
    "GeajayCooling:with_radiative_cooling": 0,
    "GeajayCooling:with_uv_background": 0,
    "GEARChemistry:initial_metallicity": 0.6475,
    "SPH:resolution_eta": 1.2348,
    "SPH:initial_temperature": 100,
}


class Missing(Exception):
    pass


class Invalid(Exception):
    pass


def finite(*vals):
    return all(isinstance(v, (int, float)) and math.isfinite(v) for v in vals)


def sha_of(fn):
    with open(fn, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def same_value(got, want):
    try:
        return float(got) == float(want)
    except (TypeError, ValueError):
        return str(got) == str(want)


class DenseReference(reader.Reference):
    """Reference of a dense box. The whole run lasts 2.4e-4 Myr at n_H 1e6, so the snapshot time
    is matched to the nearest stored time, within a relative 1e-6."""

    def profile(self, t_myr):
        t = min(self.times, key=lambda s: abs(s - t_myr))
        if not abs(t - t_myr) <= 1e-6 * t_myr:
            raise KeyError("reference has no time %.8g Myr" % t_myr)
        return self.x2[t]


def dense_overrides(density):
    """The swift -P overrides of a dense box, without the parameter file's own values."""
    box = DENSE_BOXES[density]
    return {
        "InitialConditions:file_name": "IC_nH%s.hdf5" % density,
        "TimeIntegration:time_end": box["time_end"],
        "TimeIntegration:dt_max": box["dt_max"],
        "Snapshots:delta_time": box["snapshot_delta"],
        "Statistics:delta_time": box["snapshot_delta"],
        "Stars:HII_max_search_radius": box["hii_radius_kpc"],
        "GEARFeedback:ISRF_packet_minimum_hop_speed_km_s": "32",
    }


def coarse_overrides(leg):
    return {
        "InitialConditions:file_name": COARSE_LEGS[leg][1],
        "GEARFeedback:ISRF_packet_minimum_hop_speed_km_s": "0",
    }


def check_run_parameters(leg_dir, overrides):
    """Every override and every common setting must have the value of the test in the used parameters of the run."""
    fn = leg_dir + "/used_parameters.yml"
    if not os.path.exists(fn):
        raise Invalid("no used_parameters.yml in %s" % leg_dir)
    with open(fn) as f:
        used = yaml.safe_load(f)
    for key, want in {**overrides, **COMMON_SETTINGS}.items():
        section, name = key.split(":")
        got = used.get(section, {}).get(name)
        if got is None or not same_value(got, want):
            raise Invalid(
                "used_parameters.yml of %s has %s = %r, the test needs %s"
                % (leg_dir, key, got, want)
            )


def check_glass_cube(fn):
    with h5py.File(fn, "r") as f:
        coordinates = f["PartType0/Coordinates"][:].astype("float64")
    if hashlib.sha256(coordinates.tobytes()).hexdigest() != GLASS_COORDINATES_SHA256:
        raise Invalid(
            "the particle positions of %s differ from the glass cube of the test" % fn
        )


def check_reference(fn, sha256):
    if sha_of(fn) != sha256:
        raise Invalid("reference %s differs from the one the test is defined for" % fn)


def score_snapshot(ref, fn, t_ref):
    """Score one snapshot at the reference time t_ref. A snapshot with no reference front is a state, not an error."""
    s = reader.read_snapshot(fn)
    if (
        not finite(s["t"], s["lum"])
        or abs(s["lum"] * reader.L_UNIT - ref.L) > 1e-3 * ref.L
    ):
        raise Invalid(
            "star luminosity %r differs from the reference %.5e"
            % (s["lum"] * reader.L_UNIT, ref.L)
        )
    for key in ("r", "m", "h"):
        if not np.all(np.isfinite(s[key])):
            raise Invalid("non-finite %s in %s" % (key, fn))
    try:
        row = reader.score(ref, t_ref, s["r"], s["m"], s["x2"], s["h"])
    except ValueError as e:
        msg = str(e)
        if "non-finite" in msg:
            raise Invalid(msg)
        row = dict(
            t_myr=t_ref,
            state="NO_FRONT" if "no front" in msg else "OUT_OF_BRACKET",
            detail=msg,
        )
    row["file"] = os.path.basename(fn)
    row["h_pc"] = s["h"] / reader.PC
    return row


def read_coarse_rows(leg_dir, ref):
    rows, seen = [], set()
    for fn in sorted(glob.glob(leg_dir + "/snap/snapshot_*.hdf5")):
        t = reader.read_snapshot(fn)["t"]
        if not math.isfinite(t):
            raise Invalid("non-finite time in %s" % fn)
        t_ref = round(t / 0.25) * 0.25
        if (
            not (COARSE_TIMES_MYR[0] - 1e-2 <= t <= COARSE_TIMES_MYR[-1] + 1e-2)
            or t_ref in seen
        ):
            continue
        if abs(t - t_ref) > COARSE_SNAPSHOT_TOLERANCE_MYR:
            raise Invalid(
                "snapshot time %.4f Myr is more than 0.01 Myr from the reference time %.2f"
                % (t, t_ref)
            )
        seen.add(t_ref)
        rows.append(score_snapshot(ref, fn, t_ref))
    if sorted(seen) != COARSE_TIMES_MYR:
        raise Missing(
            "window snapshots %s of %s found in %s"
            % (sorted(seen), COARSE_TIMES_MYR, leg_dir)
        )
    return rows


def read_dense_rows(leg_dir, ref):
    end_time = max(ref.times)
    slots = {k: end_time * k / 20 for k in DENSE_WINDOW_SLOTS}
    rows = {}
    for fn in sorted(glob.glob(leg_dir + "/snap/snapshot_*.hdf5")):
        t = reader.read_snapshot(fn)["t"]
        if not math.isfinite(t):
            raise Invalid("non-finite time in %s" % fn)
        k = int(round(t / end_time * 20))
        if (
            k not in slots
            or k in rows
            or not abs(t - slots[k]) <= DENSE_SLOT_TOLERANCE * end_time
        ):
            continue
        rows[k] = score_snapshot(
            ref, fn, min(ref.times, key=lambda s: abs(s - slots[k]))
        )
    if sorted(rows) != list(DENSE_WINDOW_SLOTS):
        raise Missing(
            "window slots %s of %s found in %s"
            % (sorted(rows), list(DENSE_WINDOW_SLOTS), leg_dir)
        )
    return [rows[k] for k in DENSE_WINDOW_SLOTS]


def leg_medians(rows):
    """Median front error in h and mass ratio of the window, or None if one snapshot has no front."""
    if any("state" in q for q in rows):
        return None, None
    front = float(np.median([q["front_error_h"] for q in rows]))
    ratio = float(np.median([q["mass_ratio"] for q in rows]))
    if not finite(front, ratio):
        raise Invalid("non-finite front error or mass ratio: %r %r" % (front, ratio))
    return front, ratio


def failure_word(rows):
    """The failed verdict of a window with a snapshot that has no scored front, or None."""
    states = {q["state"] for q in rows if "state" in q}
    if "NO_FRONT" in states:
        return "FAIL_NO_FRONT"
    return "FAIL_OUT_OF_BRACKET" if states else None


def coarse_verdict(front, ratio):
    if abs(front) > FRONT_BAR_H:
        return "FAIL_FRONT"
    if not (ratio > 0.0 and abs(math.log(ratio)) <= LN_MASS_BAR):
        return "FAIL_MASS"
    return "PASS"


def coarse_main(run_dir, reference):
    check_reference(reference, COARSE_REFERENCE_SHA256)
    ref = reader.Reference(reference)
    missing = [
        leg for leg in COARSE_LEGS if not os.path.isdir(os.path.join(run_dir, leg))
    ]
    if missing:
        print("CASE coarse MISSING legs %s" % missing)
        return 2
    words, fronts, ratios = [], [], []
    for leg in COARSE_LEGS:
        leg_dir = os.path.join(run_dir, leg)
        check_run_parameters(leg_dir, coarse_overrides(leg))
        rows = read_coarse_rows(leg_dir, ref)
        front, ratio = leg_medians(rows)
        word = failure_word(rows) or coarse_verdict(front, ratio)
        words.append(word)
        if front is not None:
            fronts.append(front)
            ratios.append(ratio)
        print("LEG %s front_error_h=%s mass_ratio=%s %s" % (leg, front, ratio, word))
    passed = all(w == "PASS" for w in words)
    print(
        "CASE coarse %s front_error_h=%s mass_ratio=%s"
        % (
            "PASS" if passed else "FAIL",
            np.round(fronts, 4).tolist(),
            np.round(ratios, 4).tolist(),
        )
    )
    return 0 if passed else 1


def dense_main(leg_dir, reference):
    densities = [
        d
        for d, box in DENSE_BOXES.items()
        if os.path.basename(reference) == box["reference"]
    ]
    if len(densities) != 1:
        raise Invalid(
            "reference file name %s is not one of the dense boxes"
            % os.path.basename(reference)
        )
    density = densities[0]
    check_reference(reference, DENSE_BOXES[density]["sha256"])
    if not os.path.isdir(leg_dir):
        print("DENSE n_H=%s MISSING leg directory %s" % (density, leg_dir))
        return 2
    check_run_parameters(leg_dir, dense_overrides(density))
    front, ratio = leg_medians(read_dense_rows(leg_dir, DenseReference(reference)))
    within = front is not None and abs(front) <= FRONT_BAR_H
    print(
        "DENSE n_H=%s front_error_h=%s mass_ratio=%s %s"
        % (density, front, ratio, "PASS" if within else "FAIL")
    )
    return 0 if within else 1


class ExitCodeParser(argparse.ArgumentParser):
    """A usage error is an invalid call (3): exit status 2 means a missing leg."""

    def error(self, message):
        self.print_usage(sys.stderr)
        print(message, file=sys.stderr)
        sys.exit(3)


def build_parser():
    parser = ExitCodeParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("overrides", help="print the swift -P overrides of one leg")
    p.add_argument("system", choices=["coarse", "dense"])
    p.add_argument("name", help="a coarse leg or a dense density")
    p = commands.add_parser(
        "gas", help="print the hydrogen density and the gas mass of a dense box"
    )
    p.add_argument("density", choices=list(DENSE_BOXES))
    p = commands.add_parser(
        "glass", help="check the particle positions of the glass cube"
    )
    p.add_argument("file")
    p = commands.add_parser("coarse", help="check the four legs of the coarse box")
    p.add_argument("run_dir")
    p.add_argument("reference")
    p = commands.add_parser("dense", help="check one dense box")
    p.add_argument("leg_dir")
    p.add_argument("reference")
    return parser


def main(argv):
    args = build_parser().parse_args(argv)
    if args.command == "overrides":
        if args.system == "coarse" and args.name in COARSE_LEGS:
            overrides = coarse_overrides(args.name)
        elif args.system == "dense" and args.name in DENSE_BOXES:
            overrides = dense_overrides(args.name)
        else:
            raise Invalid("no %s leg named %s" % (args.system, args.name))
        for key, value in overrides.items():
            print("%s:%s" % (key, value))
        return 0
    if args.command == "gas":
        box = DENSE_BOXES[args.density]
        print(box["n_hydrogen"], box["gas_mass_msun"])
        return 0
    if args.command == "glass":
        check_glass_cube(args.file)
        return 0
    if args.command == "coarse":
        return coarse_main(args.run_dir, args.reference)
    return dense_main(args.leg_dir, args.reference)


if __name__ == "__main__":
    try:
        rc = main(sys.argv[1:])
    except Missing as e:
        print("MISSING %s" % e)
        rc = 2
    except Exception as e:
        # Any other failure of the script is invalid, never a failed bar.
        print("INVALID %s: %s" % (type(e).__name__, e))
        rc = 3
    sys.exit(rc)
