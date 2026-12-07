#!/usr/bin/env python3
"""Score the H2 dissociation rate of the lit gas near the two stars against the exact straight ray.

The reference rate of gas particle i is the sum over the two stars (nearest image) of
L / (4 pi r^2 c) exp(-tau_dust) f(N_H2) / f(0): the dust and H2 columns follow the straight
ray through the nominal gas of `fixture.json` (clear gas and the sharp slab). It uses no
field that the run computes. The rate of the run is rho_SPH times the dissociating
specific energy that the cooling reads (`LWDissociatingSpecificEnergies`). With the
kernel-radius length (no transported column), the library shields that
energy with the column n_H2 times the kernel radius, which this script recomputes.

Region: gas between 0.5 h and 3 h from the nearest star, outside the slab and more than
1.5 h from both slab faces.
Statistic: bias = median of ln(k_run / k_ref). Yardstick: `--shift-h` smoothing lengths
times |d ln k_ref / dr| along the ray from the nearest star, the first-order change of ln k_ref when
the particle moves by that distance. With `--rule median_se` (default) the leg passes if
|bias| is at most the median yardstick plus three bootstrap standard errors of the bias;
`--rule median` drops the standard errors; with `--rule fraction` it passes if at least
`--fraction-min` of the particles have |ln(k_run / k_ref)| within their own yardstick.

Exit status: 0 passed, 1 failed, 2 missing input, 3 non-finite value or no
GeajayCooling:h2_self_shielding in used_parameters.yml,
4 not judgeable (light not steady, H2 not frozen, too few particles, far images not dark),
7 the reader stopped on an unexpected error (not judged), 8 inputs that disagree.
"""

import argparse
import glob
import json
import os
import sys

import h5py
import numpy as np

SCRIPTS_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "../../../../GEAR_ICs_and_SCRIPTS"
)
sys.path.insert(0, SCRIPTS_DIR)
try:
    import checkH2Attenuation as chk
except ImportError as err:  # an import crash must not read as a failed leg
    print(f"LIT_STATE 7 reader error: {err}")
    sys.exit(7)

EXIT_PASS, EXIT_FAIL, EXIT_MISSING, EXIT_NONFINITE, EXIT_STATE = 0, 1, 2, 3, 4
EXIT_READER_ERROR, EXIT_INCONSISTENT = 7, 8
FIXTURE_KEYS = (
    "box_kpc",
    "contrast",
    "n_atom_clear_cm3",
    "n_h2_clear_cm3",
    "n_h2_slab_cm3",
    "slab_x_kpc",
    "star_a_kpc",
    "star_b_kpc",
)
STEADY_BAR = 0.05
H2_FROZEN_BAR = 0.05
FAR_IMAGE_BAR = 1e-3
MIN_PARTICLES = 50
DERIVATIVE_STEP_H = 0.01
N_BOOT = 200
FIELDS = (
    "ParticleIDs",
    "Coordinates",
    "SmoothingLengths",
    "Densities",
    "InternalEnergies",
    "H2I",
    "LWSpecificEnergies",
) + tuple(chk.SPECIES_MASS_NUMBER)
# Written only with the transported column or the per-star dissociation factor.
LINE_FIELDS = ("LWOwnSpecificEnergies", "LWDissociatingSpecificEnergies")


class State(chk.GateExit):
    """A reader verdict that is not pass or fail: the exit code and the message."""


def finite(label, arr):
    arr = np.asarray(arr, float)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise State(EXIT_NONFINITE, f"{label}: non-finite or empty")
    return arr


def read_run(run):
    fix = chk.load_json(os.path.join(run, "fixture.json"), "fixture.json")
    params = chk.read_params(os.path.join(run, "used_parameters.yml"))
    paths = sorted(glob.glob(os.path.join(run, "snap", "snapshot_*.hdf5")))
    if len(paths) < 3:
        raise State(EXIT_MISSING, f"{run}: fewer than 3 snapshots")
    chk.require_keys(fix, FIXTURE_KEYS, "fixture.json")
    return fix, params, paths


def snapshot(path, with_transported_column=True):
    s = chk.load_snapshot(
        path, FIELDS + (LINE_FIELDS if with_transported_column else ())
    )
    order = np.argsort(s["ParticleIDs"])
    for k, v in list(s.items()):
        if isinstance(v, np.ndarray) and v.ndim >= 1 and len(v) == len(order):
            s[k] = v[order]
    with h5py.File(path, "r") as f:
        st = f["PartType4"]
        s["star_pos"] = np.asarray(st["Coordinates"][:], float).reshape(-1, 3)
        s["star_L"] = np.asarray(st["LWLuminosities"][:], float) * (
            s["unit_mass"] * s["unit_length"] ** 2 / s["unit_time"] ** 3
        )
        s["dust"] = np.asarray(f["PartType0"]["DustToGasRatios"][:], float)[order]
    # Whole box, ahead of the region pick: a non-finite position drops out of it.
    read = (
        FIELDS
        + (LINE_FIELDS if with_transported_column else ())
        + ("star_pos", "star_L", "dust")
    )
    for key in read:
        finite(f"{os.path.basename(path)} {key}", s[key])
    return s


def param(params, key, default=None):
    v = params.get(key, default)
    if v is None:
        raise State(EXIT_MISSING, f"used_parameters.yml lacks {key}")
    return v


def h2_shielding(params):
    """Value of GeajayCooling:h2_self_shielding, and whether it selects the transported column."""
    # A used file with only the retired keys must not read as plain missing input.
    if "GeajayCooling:h2_self_shielding" not in params:
        raise State(
            EXIT_NONFINITE, "used_parameters.yml lacks GeajayCooling:h2_self_shielding"
        )
    value = str(params["GeajayCooling:h2_self_shielding"])
    return value, value.startswith("transported_column_")


def dust_ratio(params, s):
    """Dust-to-gas ratio relative to the Milky Way, from the parameters, checked on the run."""
    z = float(param(params, "GEARChemistry:initial_metallicity"))
    d = z * chk.SOLAR_METALS_OF_PARAMETER / chk.DUST_SCALE_METALS
    d_run = float(np.median(s["dust"])) / chk.DUST_SCALE_RATIO
    finite("dust-to-gas ratio", [d, d_run])
    if d > 0 and abs(d_run / d - 1.0) > 0.01:
        raise State(
            EXIT_INCONSISTENT,
            f"dust-to-gas ratio {d:.4g} from the parameters, {d_run:.4g} in the run",
        )
    return d


def stars(s, fix):
    out = []
    for label in ("a", "b"):
        want = np.asarray(fix[f"star_{label}_kpc"], float)
        dist = np.linalg.norm(s["star_pos"] - want[None, :], axis=1)
        if dist.min() < 1e-5 * fix["box_kpc"]:
            out.append((label, want, float(s["star_L"][int(np.argmin(dist))])))
    if not out:
        raise State(EXIT_INCONSISTENT, "no star of fixture.json in the snapshot")
    return out


def segment_columns(d, x_start, box, slab):
    """Return the length of the straight segments d from x_start and their length in the periodic slab."""
    length = np.linalg.norm(d, axis=1)
    x_end = x_start + d[:, 0]
    lo, hi = np.minimum(x_start, x_end), np.maximum(x_start, x_end)
    overlap = np.zeros(len(d))
    for m in range(-4, 5):
        a, b = slab[0] + m * box, slab[1] + m * box
        overlap += np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0.0, None)
    dx = np.abs(d[:, 0])
    inside = float(slab[0] <= x_start % box < slab[1])
    fraction = np.where(dx > 0.0, overlap / np.where(dx > 0.0, dx, 1.0), inside)
    return length, length * fraction


def reference_rate(pos, temp, s, fix, star_list, d_mw, image_shift=None):
    """Exact rate over KAPPA_LW c at pos, in erg cm^-3: nearest images, or the images at image_shift."""
    box, cm = s["box"], s["unit_length"]
    n_atom = fix["n_atom_clear_cm3"]
    slab = tuple(fix["slab_x_kpc"])
    x = pos[:, 0] % box
    in_slab = (x >= slab[0]) & (x < slab[1])
    n_nominal = np.where(in_slab, fix["contrast"], 1.0) * n_atom
    n_h2_clear = fix["n_h2_clear_cm3"]
    n_h2_slab = fix["n_h2_slab_cm3"]
    total = np.zeros(len(pos))
    for _, star, lum in star_list:
        origin = star if image_shift is None else star + image_shift
        d = pos - origin[None, :]
        if image_shift is None:
            d -= box * np.round(d / box)
        r, r_slab = segment_columns(d, origin[0], box, slab)
        n_h2 = n_h2_clear * r + (n_h2_slab - n_h2_clear) * r_slab
        n_at = n_atom * r + n_atom * (fix["contrast"] - 1.0) * r_slab
        tau = d_mw * chk.SIGMA_DUST_LW * n_at * cm / chk.MU_H
        u = lum / (4.0 * np.pi * (r * cm) ** 2 * chk.C_LIGHT) * np.exp(-tau)
        total += u * chk.transmission(n_h2 * cm, temp, 0.76 * n_nominal)
    return total


def run_rate(s, params):
    """Rate of the run over KAPPA_LW c, in erg cm^-3."""
    v2 = (s["unit_length"] / s["unit_time"]) ** 2
    rho = s["Densities"] * s["unit_mass"] / s["unit_length"] ** 3
    shielding, with_transported_column = h2_shielding(params)
    if with_transported_column:
        return rho * s["LWDissociatingSpecificEnergies"] * v2
    u = rho * s["LWSpecificEnergies"] * v2
    if shielding != "kernel_radius":
        raise State(EXIT_MISSING, f"no transported column with the length {shielding}")
    n_h2 = rho * s["H2I"] / (2.0 * chk.M_H)
    length = chk.KERNEL_GAMMA * s["SmoothingLengths"] * s["unit_length"]
    n_part = rho / (chk.M_H * mean_weight(s))
    return u * chk.transmission(n_h2 * length, s["T"], n_part)


def mean_weight(s):
    n_per_mass = sum(s[k] / a for k, a in chk.SPECIES_MASS_NUMBER.items())
    return 1.0 / n_per_mass


def stats(y, rng):
    y = finite("ln ratio", y)
    p16, p50, p84 = np.percentile(y, [16, 50, 84])
    idx = rng.integers(0, y.size, size=(N_BOOT, y.size))
    return dict(
        n=int(y.size),
        bias=float(p50),
        noise=float(0.5 * (p84 - p16)),
        se=float(np.std(np.median(y[idx], axis=1))),
    )


def judge(args):
    fix, params, paths = read_run(args.run)
    with_transported_column = h2_shielding(params)[1]
    s0, s, sp = (
        snapshot(p, with_transported_column) for p in (paths[0], paths[-1], paths[-3])
    )
    if int(param(params, "GEARFeedback:ISRF_LW_population_dissociation", "0")):
        raise State(
            EXIT_MISSING,
            "ISRF_LW_population_dissociation 1: the star factor is not modelled",
        )
    d_mw = dust_ratio(params, s)
    t_init = float(param(params, "SPH:initial_temperature"))
    scale = t_init / float(np.median(chk.temperature_from_energy(s0)))
    s["T"] = chk.temperature_from_energy(s) * scale
    h = float(np.median(s0["SmoothingLengths"]))
    star_list = stars(s, fix)
    box = s["box"]
    offsets = []
    for _, star, _ in star_list:
        dd = s["Coordinates"] - star[None, :]
        offsets.append(dd - box * np.round(dd / box))
    dist = np.array([np.linalg.norm(o, axis=1) for o in offsets])
    nearest = np.argmin(dist, axis=0)
    d = np.array(offsets)[nearest, np.arange(len(nearest))]
    r_a = dist[nearest, np.arange(len(nearest))]
    x = s["Coordinates"][:, 0] % box
    x0, x1 = fix["slab_x_kpc"]
    near_slab = (x >= x0 - 1.5 * h) & (x < x1 + 1.5 * h)
    region = (r_a >= 0.5 * h) & (r_a <= 3.0 * h) & ~near_slab
    idx = np.flatnonzero(region)
    if idx.size < MIN_PARTICLES:
        raise State(EXIT_STATE, f"{idx.size} particles in the region")

    light = "LWOwnSpecificEnergies" if with_transported_column else "LWSpecificEnergies"
    e_now = finite(light, s[light][idx])
    e_before = finite(f"{light} two snapshots before", sp[light][idx])
    if np.any(e_now <= 0) or np.any(e_before <= 0):
        raise State(EXIT_STATE, f"a region particle holds no light in {light}")
    change = float(np.median(np.abs(np.log(e_now / e_before))))
    with np.errstate(divide="ignore", invalid="ignore"):
        h2_ratio = finite("H2I", s["H2I"][idx]) / finite("H2I at start", s0["H2I"][idx])
        h2_change = float(np.max(np.abs(finite("ln H2I ratio", np.log(h2_ratio)))))

    pos, temp = s["Coordinates"][idx], finite("temperature", s["T"][idx])
    k_ref = finite("reference rate", reference_rate(pos, temp, s, fix, star_list, d_mw))
    for _, star, _ in star_list:
        dd = pos - star[None, :]
        dd -= box * np.round(dd / box)
        mine = segment_columns(dd, star[0], box, tuple(fix["slab_x_kpc"]))
        mine = (
            fix["n_h2_clear_cm3"] * mine[0]
            + (fix["n_h2_slab_cm3"] - fix["n_h2_clear_cm3"]) * mine[1]
        )
        shared, _ = chk.ray_column(
            star,
            pos,
            box,
            tuple(fix["slab_x_kpc"]),
            fix["n_h2_clear_cm3"],
            fix["n_h2_slab_cm3"],
            0.0,
        )
        with np.errstate(divide="ignore", invalid="ignore"):
            column_ratio = finite("segment column ratio", mine / shared)
        if np.max(np.abs(column_ratio - 1.0)) > 1e-9:
            raise State(
                EXIT_INCONSISTENT,
                "segment column differs from the ray column of the shared check",
            )
    k_run = finite("run rate", run_rate(s, params)[idx])
    if np.any(k_ref <= 0) or np.any(k_run <= 0):
        raise State(EXIT_STATE, "a region particle has a rate <= 0")
    if args.plant_factor is not None:
        k_run = k_run * args.plant_factor
    if args.plant_nan:
        k_run[0] = np.nan
    k_run = finite("run rate after the plant", k_run)

    far = np.zeros(idx.size)
    for shift in box * np.array(
        [[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]
    ):
        far += reference_rate(pos, temp, s, fix, star_list, d_mw, image_shift=shift)
    hsml = s["SmoothingLengths"][idx]
    unit = d[idx] / r_a[idx][:, None]
    step = (DERIVATIVE_STEP_H * hsml)[:, None] * unit
    k_out = reference_rate(pos + step, temp, s, fix, star_list, d_mw)
    k_in = reference_rate(pos - step, temp, s, fix, star_list, d_mw)
    slope = np.abs(np.log(k_out / k_in)) / (2.0 * DERIVATIVE_STEP_H)
    yard = finite("yardstick", args.shift_h * slope)
    # The nearest-image sum must hold almost all of the 27-image sum of the next shell.
    far_share = float(np.max(finite("image sum", far) / k_ref - 1.0))

    y = finite("ln(k_run / k_ref)", np.log(k_run / k_ref))
    rng = np.random.default_rng(1)
    st = stats(y, rng)
    y_med = float(np.median(yard))
    within = float(np.mean(np.abs(y) <= yard))
    inner = r_a[idx] < chk.KERNEL_GAMMA * h
    out = dict(
        run=args.run,
        snapshot=os.path.basename(paths[-1]),
        h_kpc=h,
        dust_to_gas=d_mw,
        n=int(idx.size),
        light_change=change,
        h2_change=h2_change,
        far_image_share=far_share,
        bias=st["bias"],
        noise=st["noise"],
        se=st["se"],
        yardstick_median=y_med,
        yardstick_range=[float(yard.min()), float(yard.max())],
        fraction_within_own_yardstick=within,
        bias_inside_kernel=float(np.median(y[inner])) if inner.any() else None,
        bias_outside_kernel=float(np.median(y[~inner])) if (~inner).any() else None,
        shift_h=args.shift_h,
        rule=args.rule,
        plant_factor=args.plant_factor,
    )
    for key in (
        "light_change",
        "h2_change",
        "bias",
        "yardstick_median",
        "fraction_within_own_yardstick",
        "far_image_share",
    ):
        finite(key, out[key])
    if args.json:
        with open(args.json, "w") as f:
            json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    if change > STEADY_BAR:
        raise State(
            EXIT_STATE,
            f"light not steady: median |ln change| {change:.3f} > {STEADY_BAR}",
        )
    if h2_change > H2_FROZEN_BAR:
        raise State(
            EXIT_STATE,
            f"H2 not frozen: max |ln change| {h2_change:.3f} > {H2_FROZEN_BAR}",
        )
    if far_share > FAR_IMAGE_BAR:
        raise State(
            EXIT_STATE,
            f"far images add {far_share:.2e} > {FAR_IMAGE_BAR:g} of the rate",
        )
    if args.rule == "median_se":
        bar = y_med + 3.0 * st["se"]
        ok = abs(st["bias"]) <= bar
        text = (
            f"|bias| {abs(st['bias']):.4f} against the median yardstick {y_med:.4f}"
            f" + 3 standard errors {3.0 * st['se']:.4f}"
        )
    elif args.rule == "median":
        ok = abs(st["bias"]) <= y_med
        text = f"|bias| {abs(st['bias']):.4f} against the median yardstick {y_med:.4f}"
    else:
        ok = within >= args.fraction_min
        text = f"{within:.3f} of the particles within their yardstick, bar {args.fraction_min}"
    print(f"LIT_RESULT {'PASS' if ok else 'FAIL'} {args.run}: {text}")
    return EXIT_PASS if ok else EXIT_FAIL


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--run", required=True, help="run directory of the lit leg")
    p.add_argument(
        "--shift-h", type=float, default=0.5, help="shift of the yardstick, in h"
    )
    p.add_argument(
        "--rule", choices=("median_se", "median", "fraction"), default="median_se"
    )
    p.add_argument("--fraction-min", type=float, default=0.5)
    p.add_argument("--json", help="write the numbers to this file")
    p.add_argument(
        "--plant-factor", type=float, help="multiply the run rate (self-test)"
    )
    p.add_argument(
        "--plant-nan", action="store_true", help="make one run rate NaN (self-test)"
    )
    a = p.parse_args()
    try:
        return judge(a)
    except State as err:
        print(f"LIT_STATE {err.code} {err.message}")
        return err.code
    except chk.GateExit as err:
        print(f"LIT_STATE {EXIT_MISSING} {err.message}")
        return EXIT_MISSING
    except Exception as err:  # noqa: BLE001  a crash must not read as a failed leg
        print(
            f"LIT_STATE {EXIT_READER_ERROR} reader error: {type(err).__name__}: {err}"
        )
        return EXIT_READER_ERROR


if __name__ == "__main__":
    sys.exit(main())
