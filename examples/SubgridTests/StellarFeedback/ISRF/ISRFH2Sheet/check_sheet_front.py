#!/usr/bin/env python3
"""Score the H2 front of a sheet run against the 1D sheet chemistry fed with the light the run stores.

The run's front is the depth where the plane-mean 2 x_H2 first reaches 0.5 at the read time.
Two references come from `sheet_h2_reference.py`:

- stored light: the light factor Q(depth, t) = plane mean of rho LWOwnSpecificEnergies over
  the plane mean of the exact dust-only light of the sheet, and the dust temperature from
  the plane-mean Habing G0 of the run, both read from every `--light-every`-th snapshot;
- analytic light: Q = 1, and the dust temperature of the analytic light.

The leg passes if |front - stored-light front| <= `--shift-h` times the median smoothing
length. A run without the transported column and per-star factor writes no own light; its kernel
mean, the light its cooling reads, stands in. The model scales the shielded rate by Q, as if
the light lost were the same at every angle. The script also prints the shift against the
analytic light and the stored-light loss: the mean over particles of the stored over the exact
light of all stars and images.

Exit status: 0 passed, 1 failed with a front, 2 missing input, 3 non-finite value,
4 the stored-light reference has no front (not judged), 5 failed: no front in the run,
6 failed: the gas at the sheet is already molecular, 7 the reader stopped on an unexpected
error (not judged), 8 inputs that disagree.
"""

import argparse
import glob
import json
import os
import sys

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "../../../../GEAR_ICs_and_SCRIPTS"
)
sys.path.insert(0, SCRIPTS_DIR)
try:
    import checkH2Attenuation as chk
    import sheet_h2_reference as ref
except ImportError as err:  # an import crash must not read as a failed leg
    print(f"SHEET_STATE 7 reader error: {err}")
    sys.exit(7)

EXIT_PASS, EXIT_FAIL, EXIT_MISSING, EXIT_NONFINITE = 0, 1, 2, 3
EXIT_REF_NO_FRONT, EXIT_NO_FRONT, EXIT_MOLECULAR_SHEET = 4, 5, 6
EXIT_READER_ERROR, EXIT_INCONSISTENT = 7, 8
FIXTURE_KEYS = ("sheet_z_kpc", "star_kpc", "star_mass_msun", "n_hydrogen_cm3")
LIGHT_BIN_PC = 0.1
UNLIT_MAX = 0.01
LOSS_SHELLS = [(1.0, 1.25), (1.25, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.0)]
TAU_MAX = 8.0
LOSS_SAMPLE = 16384


class State(chk.GateExit):
    """A reader verdict that is not pass or fail: the exit code and the message."""


def finite(label, arr):
    arr = np.asarray(arr, float)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise State(EXIT_NONFINITE, f"{label}: non-finite or empty")
    return arr


def light_field(gas):
    """Own LW light field, or the kernel mean when the run does not write the own one."""
    return (
        "LWOwnSpecificEnergies"
        if "LWOwnSpecificEnergies" in gas
        else "LWSpecificEnergies"
    )


def load(path, sheet_z_kpc):
    with h5py.File(path, "r") as f:
        p, s = f["PartType0"], f["PartType4"]
        units = f["Units"].attrs
        ul = float(np.ravel(units["Unit length in cgs (U_L)"])[0])
        um = float(np.ravel(units["Unit mass in cgs (U_M)"])[0])
        ut = float(np.ravel(units["Unit time in cgs (U_t)"])[0])
        g = lambda k: p[k][:].astype(np.float64)  # noqa: E731
        hydrogen = g("HI") + g("HII") + g("H2I")
        d = dict(
            time_myr=float(np.ravel(f["Header"].attrs["Time"])[0]) * ut / ref.MYR,
            box=np.asarray(f["Header"].attrs["BoxSize"], float) * ul,
            pos=g("Coordinates") * ul,
            rho=g("Densities") * um / ul**3,
            h=g("SmoothingLengths") * ul,
            dust=g("DustToGasRatios") / chk.DUST_SCALE_RATIO,
            x2=g("H2I") / (2.0 * hydrogen),
            e_own=g(light_field(p)) * (ul / ut) ** 2,
            e_lw=g("LWSpecificEnergies") * (ul / ut) ** 2,
            e_pe=g("PESpecificEnergies") * (ul / ut) ** 2,
            light_field=light_field(p),
            star=s["Coordinates"][:].astype(np.float64) * ul,
            lum=s["LWLuminosities"][:].astype(np.float64) * um * ul**2 / ut**3,
        )
        temp_fields = {k: g(k) for k in chk.SPECIES_MASS_NUMBER}
        temp_fields.update(
            InternalEnergies=g("InternalEnergies"), unit_length=ul, unit_time=ut
        )
    d["temp"] = chk.temperature_from_energy(temp_fields)
    d["depth"] = np.abs(d["pos"][:, 2] - sheet_z_kpc * ref.KPC)
    for k in ("pos", "rho", "h", "dust", "x2", "e_own", "e_lw", "e_pe", "lum", "temp"):
        finite(f"{os.path.basename(path)} {k}", d[k])
    return d


def light_rows(d, depth_edges, sheet):
    """Q and G0 of one snapshot per depth bin."""
    k = np.digitize(d["depth"], depth_edges) - 1
    ok = (k >= 0) & (k < len(depth_edges) - 1)
    exact = ref.dust_only_sheet_light(
        d["depth"], sheet.kappa, sheet.sigma_light, sheet.period, sheet.mu, sheet.wmu
    )
    nb = len(depth_edges) - 1
    stored = np.bincount(k[ok], (d["rho"] * d["e_own"])[ok], nb)
    analytic = np.bincount(k[ok], exact[ok], nb)
    g0 = chk.C_LIGHT * d["rho"] * (d["e_lw"] + d["e_pe"]) / ref.HABING_FLUX
    count = np.bincount(k[ok], minlength=nb)
    unlit = np.bincount(k[ok], (d["e_own"] <= 0.0)[ok].astype(float), nb)
    if np.any(count == 0):
        raise State(EXIT_MISSING, "a depth bin of the light profile holds no particle")
    return stored / analytic, np.bincount(k[ok], g0[ok], nb) / count, unlit / count


def front(depth_pc, x2, bin_pc, hi_pc):
    edges = np.arange(0.0, hi_pc + bin_pc, bin_pc)
    k = np.digitize(depth_pc, edges) - 1
    ok = (k >= 0) & (k < len(edges) - 1)
    nb = len(edges) - 1
    prof = np.bincount(k[ok], 2.0 * x2[ok], nb) / np.maximum(
        np.bincount(k[ok], minlength=nb), 1
    )
    zc = 0.5 * (edges[1:] + edges[:-1])
    return ref.first_crossing(zc, prof, 0.5), zc, prof


def stored_light_loss(d, idx):
    """Mean over particles of stored own LW light over the exact image sum of all stars, per shell."""
    kap = d["dust"] * chk.SIGMA_DUST_LW * d["rho"] / (chk.MU_H * chk.M_PROTON)
    n = np.ceil(TAU_MAX / kap.min() / d["box"]).astype(int) + 1
    shifts = np.array(
        [
            [i, j, k]
            for i in range(-n[0], n[0] + 1)
            for j in range(-n[1], n[1] + 1)
            for k in range(-n[2], n[2] + 1)
        ]
    )
    imgs = (d["star"][None, :, :] + (shifts * d["box"])[:, None, :]).reshape(-1, 3)
    lum = np.tile(d["lum"], len(shifts))
    u = np.empty(len(idx))
    for a in range(0, len(idx), 128):
        j = idx[a : a + 128]
        r = np.linalg.norm(d["pos"][j, None, :] - imgs[None, :, :], axis=2)
        kr = kap[j, None] * r
        with np.errstate(divide="ignore", invalid="ignore"):
            term = np.where(
                (kr < TAU_MAX) & (r > 0),
                lum[None, :] * np.exp(-kr) / (4 * np.pi * r**2),
                0.0,
            )
        u[a : a + 128] = term.sum(axis=1) / chk.C_LIGHT
    q = finite("stored over exact light", d["rho"][idx] * d["e_own"][idx] / u)
    depth = d["depth"][idx] / ref.PC
    return {
        f"{lo}-{hi}": float(q[(depth >= lo) & (depth < hi)].mean())
        for lo, hi in LOSS_SHELLS
        if np.any((depth >= lo) & (depth < hi))
    }


def judge(a):
    fix = chk.load_json(os.path.join(a.run, "fixture.json"), "fixture.json")
    params = chk.read_params(os.path.join(a.run, "used_parameters.yml"))
    paths = sorted(glob.glob(os.path.join(a.run, "snap", "snapshot_*.hdf5")))
    if len(paths) < 3:
        raise State(EXIT_MISSING, f"{a.run}: fewer than 3 snapshots")
    read_index = len(paths) - 1 if a.read_snapshot is None else a.read_snapshot
    if read_index >= len(paths):
        raise State(EXIT_MISSING, f"snapshot {read_index} missing")
    chk.require_keys(fix, FIXTURE_KEYS, "fixture.json")
    chk.require_keys(
        params, ("GEARChemistry:initial_metallicity",), "used_parameters.yml"
    )
    z_sheet = fix["sheet_z_kpc"]
    s0 = load(paths[0], z_sheet)
    last = load(paths[read_index], z_sheet)
    n_stars = len(fix["star_kpc"])
    if len(last["star"]) != n_stars:
        raise State(
            EXIT_INCONSISTENT, f"{len(last['star'])} stars, fixture.json has {n_stars}"
        )

    metals = (
        float(params["GEARChemistry:initial_metallicity"])
        * chk.SOLAR_METALS_OF_PARAMETER
    )
    dust = metals / chk.DUST_SCALE_METALS
    finite("dust-to-gas ratio", [dust, np.median(last["dust"])])
    if dust <= 0:
        raise State(
            EXIT_NONFINITE, "dust-to-gas ratio from the parameters is not above 0"
        )
    if abs(np.median(last["dust"]) / dust - 1.0) > 0.01:
        raise State(
            EXIT_INCONSISTENT,
            f"dust ratio {dust:.4g} from the parameters, {np.median(last['dust']):.4g} in the run",
        )
    population = int(params.get("GEARFeedback:ISRF_LW_population_dissociation", "0"))
    factor, lum_table = ref.star_factor(a.table, float(fix["star_mass_msun"]), metals)
    finite("table luminosity and factor", [lum_table, factor])
    if lum_table <= 0:
        raise State(EXIT_NONFINITE, "table luminosity is not above 0")
    if abs(np.median(last["lum"]) / lum_table - 1.0) > 1e-3:
        raise State(
            EXIT_INCONSISTENT,
            f"star LW luminosity {np.median(last['lum']):.4g}, table {lum_table:.4g} erg/s",
        )
    factor = factor if population else 1.0

    area = last["box"][0] * last["box"][1]
    sigma_lw = float(np.sum(last["lum"])) / area
    rho = fix["n_hydrogen_cm3"] / ref.X_H * chk.M_PROTON
    n_h = ref.X_H * rho / chk.M_H
    t_atomic = float(np.median(s0["temp"]))
    period = last["box"][2]
    with h5py.File(paths[read_index], "r") as f:
        pe_over_lw = float(
            np.median(
                f["PartType4/PELuminosities"][:] / f["PartType4/LWLuminosities"][:]
            )
        )
    dust_t = ref.DustTemperature(a.geajay_lib)

    def model():
        return ref.Sheet(
            n_h,
            dust,
            t_atomic,
            sigma_lw * factor,
            pe_over_lw,
            period,
            a.dz_pc * ref.PC,
            dust_t,
            sigma_light=sigma_lw,
        )

    sheet = model()
    edges = np.arange(0.0, 0.5 * period / ref.PC + LIGHT_BIN_PC, LIGHT_BIN_PC) * ref.PC
    centres = 0.5 * (edges[1:] + edges[:-1])
    light_paths = paths[1 : read_index + 1 : a.light_every]
    if paths[read_index] not in light_paths:
        light_paths.append(paths[read_index])
    times, q_rows, g0_rows = [], [], []
    for p in light_paths:
        d = load(p, z_sheet)
        if a.plant_light is not None:
            d["e_own"] = d["e_own"] * a.plant_light
        q, g0, unlit = light_rows(d, edges, sheet)
        if a.plant_nan and p == light_paths[-1]:
            q[len(q) // 2] = np.nan
        q = finite(f"{os.path.basename(p)} Q", q)
        finite(f"{os.path.basename(p)} G0", g0)
        if np.any(unlit[centres < 3.0 * ref.PC] > UNLIT_MAX):
            raise State(
                EXIT_MISSING,
                f"{os.path.basename(p)}: more than {UNLIT_MAX} of a bin holds no own light",
            )
        times.append(d["time_myr"])
        q_rows.append(q)
        g0_rows.append(g0)
    sheet.set_light(times, centres, np.array(q_rows))
    sheet.set_g0(times, np.array(g0_rows), centres)
    t_read = last["time_myr"]
    x_stored = sheet.solve(1e-6, [t_read])[-1]
    analytic = model()
    x_analytic = analytic.solve(1e-6, [t_read])[-1]
    half = sheet.z < 0.5 * period
    zpc = sheet.z[half] / ref.PC
    ref_front = ref.first_crossing(zpc, finite("model x2", 2.0 * x_stored[half]), 0.5)
    analytic_front = ref.first_crossing(
        zpc, finite("analytic model x2", 2.0 * x_analytic[half]), 0.5
    )

    x2 = last["x2"]
    if a.plant_atomic:
        x2 = np.full_like(x2, 1e-6)
    if a.plant_molecular:
        x2 = np.full_like(x2, 0.5)
    depth_pc = last["depth"] / ref.PC
    run_front, zc, prof = front(
        depth_pc, finite("run x2", x2), a.front_bin_pc, 0.5 * period / ref.PC
    )
    h_pc = float(np.median(last["h"])) / ref.PC
    if a.plant_front_shift_h is not None and np.isfinite(run_front):
        run_front += a.plant_front_shift_h * h_pc

    rng = np.random.default_rng(1)
    loss = {}
    for label, d in (
        ("read", last),
        ("first_light", load(paths[min(a.loss_snapshot, read_index)], z_sheet)),
    ):
        cand = np.flatnonzero(
            (d["depth"] / ref.PC < LOSS_SHELLS[-1][1]) & (d["e_own"] > 0)
        )
        idx = rng.choice(cand, size=min(LOSS_SAMPLE, cand.size), replace=False)
        loss[label] = dict(time_myr=d["time_myr"], shells=stored_light_loss(d, idx))

    out = dict(
        run=a.run,
        read_snapshot=os.path.basename(paths[read_index]),
        time_myr=t_read,
        h_pc=h_pc,
        band_pc=a.shift_h * h_pc,
        front_bin_pc=a.front_bin_pc,
        run_front_pc=run_front,
        stored_light_front_pc=ref_front,
        analytic_light_front_pc=analytic_front,
        shift_vs_stored_h=(run_front - ref_front) / h_pc,
        shift_vs_analytic_h=(run_front - analytic_front) / h_pc,
        dust_to_gas=dust,
        light_field=last["light_field"],
        star_factor=factor,
        n_h=n_h,
        t_atomic=t_atomic,
        sigma_lw=sigma_lw,
        light_times_myr=times,
        q_read_profile=dict(
            depth_pc=(centres / ref.PC).tolist(), q=q_rows[-1].tolist()
        ),
        stored_light_loss=loss,
        profile=dict(depth_pc=zc.tolist(), run_2x2=prof.tolist()),
        model=dict(
            depth_pc=zpc.tolist(),
            stored_2x2=(2 * x_stored[half]).tolist(),
            analytic_2x2=(2 * x_analytic[half]).tolist(),
        ),
    )
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)
    summary = {
        k: v for k, v in out.items() if k not in ("profile", "model", "q_read_profile")
    }
    print(json.dumps(summary, indent=1))
    print(
        "SHEET_LOSS stored over exact light, mean over particles: "
        + ", ".join(f"{k} pc {v:.4f}" for k, v in loss["read"]["shells"].items())
        + f" at {loss['read']['time_myr']:.2f} Myr"
    )
    if not np.isfinite(ref_front):
        raise State(EXIT_REF_NO_FRONT, "the stored-light reference has no front")
    if prof[0] >= 0.5:
        raise State(
            EXIT_MOLECULAR_SHEET, "failed: the gas at the sheet is already molecular"
        )
    if not np.isfinite(run_front):
        raise State(EXIT_NO_FRONT, "failed: the run has no front")
    shift = finite("front shift", run_front - ref_front)
    ok = abs(float(shift)) <= a.shift_h * h_pc
    print(
        f"SHEET_RESULT {'PASS' if ok else 'FAIL'} {a.run}: front {run_front:.4f} pc, stored-light "
        f"reference {ref_front:.4f} pc, shift {float(shift) / h_pc:+.3f} h, bar {a.shift_h} h; "
        f"analytic-light reference {analytic_front:.4f} pc, shift {out['shift_vs_analytic_h']:+.3f} h"
    )
    return EXIT_PASS if ok else EXIT_FAIL


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--run", required=True, help="run directory of the leg")
    p.add_argument(
        "--table",
        default="PopII_parsec_spectral.hdf5",
        help="radiation table of the run",
    )
    p.add_argument(
        "--geajay-lib",
        default=os.environ.get("GEAJAY_LIB", "libgeajay.so.3"),
        help="geajay shared library, for its dust temperature routine",
    )
    p.add_argument(
        "--read-snapshot",
        type=int,
        help="index of the snapshot read, the last by default",
    )
    p.add_argument(
        "--light-every",
        type=int,
        default=4,
        help="read the stored light every N snapshots",
    )
    p.add_argument(
        "--loss-snapshot",
        type=int,
        default=4,
        help="snapshot index of the early stored-light loss",
    )
    p.add_argument(
        "--shift-h", type=float, default=0.5, help="bar on the front shift, in h"
    )
    p.add_argument("--front-bin-pc", type=float, default=0.05)
    p.add_argument(
        "--dz-pc", type=float, default=0.01, help="grid spacing of the 1D model"
    )
    p.add_argument("--json", help="write the numbers and profiles to this file")
    p.add_argument(
        "--plant-front-shift-h", type=float, help="move the run front (self-test)"
    )
    p.add_argument(
        "--plant-light", type=float, help="multiply the stored light (self-test)"
    )
    p.add_argument(
        "--plant-atomic", action="store_true", help="make the run atomic (self-test)"
    )
    p.add_argument(
        "--plant-molecular",
        action="store_true",
        help="make the run molecular (self-test)",
    )
    p.add_argument(
        "--plant-nan", action="store_true", help="make one Q value NaN (self-test)"
    )
    a = p.parse_args()
    try:
        return judge(a)
    except State as err:
        print(f"SHEET_STATE {err.code} {err.message}")
        return err.code
    except chk.GateExit as err:
        print(f"SHEET_STATE {EXIT_MISSING} {err.message}")
        return EXIT_MISSING
    except Exception as err:  # noqa: BLE001  a crash must not read as a failed leg
        print(
            f"SHEET_STATE {EXIT_READER_ERROR} reader error: {type(err).__name__}: {err}"
        )
        return EXIT_READER_ERROR


if __name__ == "__main__":
    sys.exit(main())
