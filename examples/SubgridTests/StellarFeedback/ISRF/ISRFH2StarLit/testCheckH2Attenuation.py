#!/usr/bin/env python3
"""Run checkH2Attenuation.py on synthetic snapshots and print the exit code of each case.

Usage: testCheckH2Attenuation.py WORK_DIR

WORK_DIR is a scratch directory. The script runs the three makeIC.py files in it (random
placement, level 4), builds synthetic snapshots on their gas, and runs the check on a good
case and on every planted error. A planted error must give the exit class named in the table.
The exit code of this script is 0 when every row matches.
"""

import contextlib
import copy
import io
import json
import os
import subprocess
import sys

import h5py
import numpy as np
import scipy.sparse

HERE = os.path.dirname(os.path.abspath(__file__))
SHARED = os.path.join(HERE, "../../../../GEAR_ICs_and_SCRIPTS")
sys.path.insert(0, SHARED)
import checkH2Attenuation as gate  # noqa: E402
import h2_fixture_common as gate_common  # noqa: E402

ROOT = os.path.dirname(HERE)
GOOD_PARAMS = """GeajayCooling:
  h2_self_shielding: transported_column_background_none
GEARFeedback:
  with_photoionization: 0
  HII_couple_ionization_rate: 0
  with_stellar_wind_feedback: 0
  supernovae_efficiency: 0
  ISRF_packet_light_speed: unlimited
  ISRF_cooling_field: kernel_mean
"""
START_UP_LOG = ""
TIMESTEPS = ""
GAS_MASS = 1.0e-11
GAMMA = 1.9364916731
W_ZERO = 21.0 / (2.0 * np.pi * GAMMA**3)
KERNELS = {}
GATES = ("starlit", "twosource", "velocity", "merge")
ROWS = []
U_L = 3.0856775814913673e21


def run_gate(argv):
    if argv[0] in GATES and "--startup-log" not in argv:
        argv = [*argv, "--startup-log", START_UP_LOG]
    if argv[0] in ("starlit", "twosource") and "--timesteps" not in argv:
        argv = [*argv, "--timesteps", TIMESTEPS]
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = gate.main(argv)
    return code, out.getvalue()


def record(name, expect, argv, key):
    code, text = run_gate(argv)
    lines = [
        ln for ln in text.splitlines() if ln.startswith(("FAIL", "PASS", "INFO N2"))
    ]
    detail = next((ln for ln in lines if key in ln), lines[0] if lines else "")
    ROWS.append((name, expect, code, detail[:110]))


def kernel_matrix(pos, h, box, variant):
    """Return the sparse weight matrix W[i, j] of a kernel mean, for the code or a planted error.

    code: m_j W(r_ij / h_i) with the self term. noself: the diagonal dropped. hj: the
    kernel of the neighbour's h_j in place of h_i. W is the Wendland C2 form with its
    support at gamma h and the code's W(0); the normalisation cancels in a mean but sets which
    terms fall below FLT_MIN.
    """
    key = (variant, id(pos), id(h))
    if key in KERNELS:
        return KERNELS[key]
    n = len(pos)
    rows, cols, vals = [], [], []
    for lo in range(0, n, 256):
        d = pos[None, :, :] - pos[lo : lo + 256, None, :]
        d -= box * np.round(d / box)
        r = np.sqrt((d * d).sum(axis=2))
        scale = h[None, :] if variant == "hj" else h[lo : lo + 256, None]
        x = np.minimum(r / scale / GAMMA, 1.0)
        w = GAS_MASS * W_ZERO * (1.0 - x) ** 4 * (1.0 + 4.0 * x)
        w[x >= 1.0] = 0.0
        if variant == "noself":
            w[np.arange(w.shape[0]), lo + np.arange(w.shape[0])] = 0.0
        i, j = np.nonzero(w)
        rows.append(i + lo)
        cols.append(j)
        vals.append(w[i, j])
    mat = scipy.sparse.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n, n),
    )
    KERNELS[key] = mat
    return mat


def kernel_fields(pos, h, box, own_e, own_d, variant="code", fmax=1.0):
    """Return (E_mean, D_mean, T) as the force loop closes them, D capped at fmax E."""
    mat = kernel_matrix(pos, h, box, variant)
    norm = np.asarray(mat.sum(axis=1)).ravel()
    e_mean = (mat @ own_e) / norm
    d_mean = np.minimum((mat @ own_d) / norm, fmax * e_mean)
    t = np.where(e_mean > 0.0, d_mean / np.where(e_mean > 0.0, e_mean, 1.0), 1.0)
    return e_mean, d_mean, t


def tier_row(name, argv, want1, want2=None, want3=None, want_code=None):
    """Record a row that names the verdict of each kernel-mean tier; None leaves a tier unasserted.

    The expected exit code follows the tiers, unless want_code names it: a row whose data fail
    other lines of the check by construction.
    """
    code, text = run_gate(argv)
    lines = text.splitlines()
    verdict = []
    for tag in ("(tier 1)", "(tier 2)", "(tier 3)"):
        line = next((ln for ln in lines if tag in ln), "")
        verdict.append((line.split() or ["-"])[0])
    wants = (want1, want2, want3)
    ok = all(w is None or v == w for v, w in zip(verdict, wants))
    want = 0 if all(w in ("PASS", "INFO", None) for w in wants) else 1
    want = want if want_code is None else want_code
    margin = next((ln for ln in lines if "(tier 2)" in ln), "")
    margin = margin.split("worst margin ")[-1].split(" of the bar")[0]
    if verdict[1] == "INFO":
        margin = "not applicable"
    ROWS.append(
        (
            name,
            want,
            code if ok else 99,
            f"tier 1 {verdict[0]}, tier 2 {verdict[1]}, tier 3 {verdict[2]} (margin {margin})",
        )
    )


def make_ic(work, name, level=4, extra=(), subdir=None):
    d = os.path.join(work, subdir or name)
    os.makedirs(d, exist_ok=True)
    script = (
        os.path.join(SHARED, "makeH2StarLitIC.py")
        if name == "StarLit"
        else os.path.join(ROOT, f"ISRFH2{name}", "makeIC.py")
    )
    subprocess.run(
        [sys.executable, script, "--level", str(level), *extra],
        cwd=d,
        check=True,
        capture_output=True,
    )
    ic = [f for f in os.listdir(d) if f.startswith("ICs")][0]
    with h5py.File(os.path.join(d, ic), "r") as f:
        pos = f["PartType0/Coordinates"][:]
        rho = f["PartType0/Densities"][:].astype(float)
        h = f["PartType0/SmoothingLength"][:].astype(float)
        box = float(f["Header"].attrs["BoxSize"][0])
    return d, pos, rho, h, box


def write_snap(
    path,
    pos,
    rho,
    h,
    box,
    temp,
    x_h2,
    lw,
    ratio,
    ids=None,
    drop=(),
    time=8.0,
    column=None,
    mean=None,
    velocities=None,
    kernel="Wendland C2",
    cell_width=None,
):
    """Write a synthetic snapshot; fields in drop are left out.

    kernel None leaves out the kernel name; the cell width defaults to a third of the box.
    """
    n = len(pos)
    ids = np.arange(n) if ids is None else ids
    species = {k: np.full(n, 1e-20) for k in gate.SPECIES_MASS_NUMBER}
    species.update(HI=np.full(n, 0.76), HeI=np.full(n, 0.24), HII=np.full(n, 7.6e-9))
    species["H2I"] = x_h2
    n_per_mass = sum(species[k] / a for k, a in gate.SPECIES_MASS_NUMBER.items())
    n_per_mass = n_per_mass + sum(
        c * species[k] for k, c in gate.ELECTRONS_PER_MASS.items()
    )
    energy = (
        1.5
        * gate.K_B
        * temp
        * n_per_mass
        / gate.M_H
        / (3.0856775814913673e21 / 3.0856775814913673e16) ** 2
    )
    fields = {
        **species,
        "ParticleIDs": ids,
        "Coordinates": pos,
        "SmoothingLengths": h,
        "Densities": rho,
        "InternalEnergies": energy,
        "H2I": x_h2,
        "LWSpecificEnergies": lw,
        "LWDissociatingSpecificEnergies": lw * ratio,
        "LWLineTransmissions": ratio,
        "LWOwnSpecificEnergies": lw,
        "LWOwnDissociatingSpecificEnergies": lw * ratio,
        "LWLineH2ColumnDensities": np.full(n, 1e17) if column is None else column,
        "Masses": np.full(n, GAS_MASS),
        "Velocities": np.zeros((n, 3)) if velocities is None else velocities,
    }
    if mean is not None:
        (
            fields["LWSpecificEnergies"],
            fields["LWDissociatingSpecificEnergies"],
            fields["LWLineTransmissions"],
        ) = mean
    with h5py.File(path, "w") as f:
        hdr = f.create_group("Header")
        hdr.attrs["BoxSize"] = [box, box, box]
        hdr.attrs["Time"] = [time]
        if kernel is not None:
            f.create_group("HydroScheme").attrs["Kernel function"] = np.bytes_(kernel)
        cells = f.create_group("Cells/Meta-data")
        width = box / 3.0 if cell_width is None else cell_width
        cells.attrs["size"] = [width, width, width]
        u = f.create_group("Units")
        u.attrs["Unit length in cgs (U_L)"] = 3.0856775814913673e21
        u.attrs["Unit mass in cgs (U_M)"] = 1.988409870698051e43
        u.attrs["Unit time in cgs (U_t)"] = 3.0856775814913673e16
        g = f.create_group("PartType0")
        for k, v in fields.items():
            if k not in drop:
                g.create_dataset(k, data=v)


def tool_args(cmd, d, last, first, params, extra=()):
    return [
        cmd,
        "--first",
        first,
        "--last",
        last,
        "--fixture",
        os.path.join(d, "fixture.json"),
        "--params",
        params,
        *extra,
    ]


def write_timesteps(d, n_gas, updates=None, name="timesteps.txt", step=1.0):
    """Write a timesteps.txt of 8 steps of length step, each updating all gas."""
    path = os.path.join(d, name)
    with open(path, "w") as f:
        f.write("#   Step  Time Scale-factor Redshift Time-step Time-bins Updates\n")
        for k in range(9):
            f.write(
                f"{k:7d} {k * step:.6e} 1.0 0.0 {step:.6e} 1 1 "
                f"{n_gas if updates is None else updates} 0 0\n"
            )
    return path


def starlit_cases(work):
    global TIMESTEPS
    d, pos, rho, h, box = make_ic(work, "StarLit")
    h = h * (1.0 + 0.15 * np.random.default_rng(3).uniform(-1.0, 1.0, len(h)))
    TIMESTEPS = write_timesteps(d, len(pos))
    fix = json.load(open(os.path.join(d, "fixture.json")))
    snap = {
        "Units": {
            "unit_length": 3.0856775814913673e21,
            "unit_mass": 1.988409870698051e43,
        }
    }
    star = np.array(fix["star_kpc"])
    dd = pos - star
    dd -= box * np.round(dd / box)
    r = np.linalg.norm(dd, axis=1) * 3.0856775814913673e21
    rho_cgs = rho * 1.988409870698051e43 / 3.0856775814913673e21**3
    temp = np.full(len(pos), 50.0)
    rng = np.random.default_rng(7)
    x_h2 = np.full(len(pos), 2.0 * fix["h2_ratio"] * 0.76) * (
        1.0 + 0.03 * rng.uniform(-1.0, 1.0, len(pos))
    )
    n_h2 = rho_cgs * x_h2 / (2.0 * gate.M_H)
    dens = rho_cgs / gate.M_H
    lw = 1.0 / np.maximum(r, 1e18) ** 2 * 1e36
    good = gate.transmission(n_h2 * r, temp, dens)
    params = os.path.join(d, "used_parameters.yml")
    open(params, "w").write(GOOD_PARAMS)
    counters = os.path.join(d, "counters.json")
    json.dump(
        {"mean_hop_path_cm": float(np.mean(h) * 3.0856775814913673e21)},
        open(counters, "w"),
    )
    first = os.path.join(d, "s0.hdf5")
    write_snap(first, pos, rho, h, box, temp, x_h2, lw, good, time=1.0)

    def snap_with(name, ratio, variant="code", mean_fn=None, **kw):
        p = os.path.join(d, name)
        kw["column"] = kw.get("column", n_h2 * r) * U_L**2  # stored in U_L^-2
        own = kw.pop("lw", lw)
        mean = kernel_fields(
            pos, h, box, own, own * ratio, variant, kw.pop("fmax", 1.0)
        )
        if mean_fn is not None:
            mean = mean_fn(mean, own, kernel_matrix(pos, h, box, variant))
        write_snap(
            p,
            pos,
            rho,
            h,
            box,
            kw.pop("temp", temp),
            kw.pop("x_h2", x_h2),
            own,
            ratio,
            mean=mean,
            **kw,
        )
        return p

    def args(last, p=params, extra=("--counters", counters)):
        return tool_args("starlit", d, last, first, p, extra)

    record(
        "S1 good run", 0, args(snap_with("good.hdf5", good)), "PASS  own transmission"
    )
    f_pop = 1.2876
    f_max = 1.40299
    pop_log = _write(
        d,
        "start_up_pop.log",
        "h2_transported_lw_rate_shielding = 1\n"
        "ISRF LW population dissociation factor (tables)            = ON\n"
        f"ISRF LW dissociation factor bound                          = {f_max:.6g}\n",
        text=True,
    )

    def pop_args(last, f):
        return args(
            last,
            extra=(
                "--counters",
                counters,
                "--startup-log",
                pop_log,
                "--population-factor",
                str(f),
            ),
        )

    pop = snap_with("pop.hdf5", f_pop * good, fmax=f_max)
    record(
        "F1 population factor f, given to the check",
        0,
        pop_args(pop, f_pop),
        "PASS  own transmission",
    )
    record(
        "F2 population factor f, not given to the check",
        1,
        args(pop),
        "FAIL  own transmission",
    )
    record(
        "F3 population factor f, the log does not report the factor on",
        2,
        args(pop, extra=("--counters", counters, "--population-factor", str(f_pop))),
        "",
    )
    record(
        "F4 population factor f above the bound in the log",
        4,
        pop_args(pop, 1.5),
        "",
    )
    # Own ratios above F_MAX: every kernel mean reaches the cap of the code.
    capped = np.full_like(good, 1.6)
    tier_row(
        "F5 kernel means at the F_MAX cap of the code: tiers 1 and 3 pass",
        pop_args(snap_with("pop_cap.hdf5", capped, fmax=f_max), f_max),
        "PASS",
        "FAIL",
        "PASS",
    )
    tier_row(
        "F6 kernel means capped at 1, not at F_MAX: tiers 1 and 3 fail",
        pop_args(snap_with("pop_cap1.hdf5", capped, fmax=1.0), f_max),
        "FAIL",
        None,
        "FAIL",
    )
    h_cm = h * 3.0856775814913673e21
    mask = (r > 0.0) & (r < 0.5 * box * 3.0856775814913673e21 - 2.0 * h_cm)
    nudged = good * np.exp(0.4 * gate.column_spread_bar(r, n_h2, mask, temp, dens))
    record(
        "S2 inside the n_H2 spread bar (0.4 of it)",
        0,
        args(snap_with("nudge.hdf5", np.minimum(nudged, 1.0))),
        "transmission",
    )
    record(
        "C1 carried column field doubled",
        1,
        args(snap_with("c1.hdf5", good, column=2.0 * n_h2 * r)),
        "FAIL  carried column",
    )
    record(
        "C2 carried column field halved",
        1,
        args(snap_with("c2.hdf5", good, column=0.5 * n_h2 * r)),
        "FAIL  carried column",
    )
    n_lo, n_hi = float(n_h2[mask].min()), float(n_h2[mask].max())
    record(
        "C3 carried column field 0.5 per cent off, clipped to the n_H2 range",
        0,
        args(snap_with("c3.hdf5", good, column=np.clip(1.005 * n_h2, n_lo, n_hi) * r)),
        "PASS  carried column",
    )
    bad_col = n_h2 * r
    bad_col[5] = np.nan
    record(
        "C4 carried column field non-finite",
        3,
        args(snap_with("c4.hdf5", good, column=bad_col)),
        "non-finite",
    )
    record(
        "N1 switch off: line fields absent",
        2,
        args(
            snap_with(
                "n1.hdf5",
                good,
                drop=(
                    "LWLineTransmissions",
                    "LWDissociatingSpecificEnergies",
                    "LWOwnSpecificEnergies",
                    "LWOwnDissociatingSpecificEnergies",
                ),
            )
        ),
        "lacks",
    )
    n2 = gate.transmission(2.0 * n_h2 * r, temp, dens)
    record(
        "N2 doubled n_H2 in the hop",
        1,
        args(snap_with("n2.hdf5", n2)),
        "FAIL  own transmission",
    )
    bad = good.copy()
    bad[5] = np.nan
    record("NaN in the ratio", 3, args(snap_with("nan.hdf5", bad)), "non-finite")
    record(
        "L3 t = 1 everywhere on lit probes (no transported column)",
        1,
        args(snap_with("void.hdf5", np.ones(len(pos)))),
        "FAIL  count of lit",
    )
    # Light front: every probe at r < (hops - 1) h_min is lit; the snapshots are 8 hops apart.
    in_dom = np.where(mask)[0]
    r_full = 7.0 * float(h_cm[mask].min())
    inside = in_dom[r[in_dom] < r_full]
    r_full3 = 2.0 * float(h_cm[mask].min())
    reach2 = 2.0 * gate.KERNEL_GAMMA * float(h_cm[mask].max())
    ROWS.append(
        (
            "L0 the domain holds probes beyond r_full (3 hops) and beyond the reach (2 hops)",
            0,
            0 if (r[in_dom] >= r_full3).any() and (r[in_dom] > reach2).any() else 1,
            f"r_full {r_full3:.3g}, reach {reach2:.3g}, max r {r[in_dom].max():.3g} cm",
        )
    )
    few = np.where(r < 0.5 * r_full, lw, 0.0)
    record(
        "L1 lit count too small (only r < r_full / 2 lit)",
        1,
        args(snap_with("few.hdf5", good, lw=few)),
        "FAIL  lit count",
    )
    hole = lw.copy()
    hole[inside[len(inside) // 2]] = 0.0
    record(
        "L2 one probe inside the front unlit",
        1,
        args(snap_with("hole.hdf5", good, lw=hole)),
        "FAIL  lit set complete",
    )
    record(
        "L4 3 hops, probes beyond the front unlit: not read as t = 1",
        0,
        args(
            snap_with("beyond.hdf5", good, lw=np.where(r < r_full3, lw, 0.0), time=3.0)
        ),
        "PASS  lit set complete",
    )
    record(
        "L5 2 hops, a probe lit beyond the reach",
        1,
        args(snap_with("reach.hdf5", good, time=2.0)),
        "FAIL  lit count",
    )
    half = write_timesteps(d, len(pos), name="timesteps_half.txt", step=0.5)
    t_first, t_last = {"time": 1.0}, {"time": 3.0}
    ROWS.append(
        (
            "H1 step 0.5, snapshots at 1 and 3: the timesteps file gives 6 hops",
            6,
            gate.light_hops(t_first, t_last, half),
            "step number of the row that ends at the snapshot time",
        )
    )
    ROWS.append(
        (
            "H2 same run, time ratio of the snapshots (old fallback): 3 hops, wrong",
            3,
            gate.light_hops(t_first, t_last),
            "ratio of the snapshot times",
        )
    )
    record(
        "H3 step 0.5, 6 hops, only the 3-hop ball lit: incomplete",
        1,
        [
            *args(
                snap_with(
                    "half.hdf5", good, lw=np.where(r < r_full3, lw, 0.0), time=3.0
                )
            ),
            "--timesteps",
            half,
        ],
        "FAIL  lit set complete",
    )
    try:
        with contextlib.redirect_stderr(io.StringIO()):
            gate.main(
                [
                    "starlit",
                    "--first",
                    first,
                    "--last",
                    first,
                    "--fixture",
                    os.path.join(d, "fixture.json"),
                    "--params",
                    params,
                ]
            )
        missing = 0
    except SystemExit as e:
        missing = e.code
    ROWS.append(("H4 starlit without --timesteps", 2, missing, "required option"))
    record(
        "void run: no LW light",
        4,
        args(snap_with("nolw.hdf5", good, lw=np.zeros(len(pos)))),
        "no gas particle",
    )
    p_hii = os.path.join(d, "hii.yml")
    open(p_hii, "w").write(
        GOOD_PARAMS.replace("with_photoionization: 0", "with_photoionization: 1")
    )
    record(
        "void run: HII feedback on",
        4,
        args(snap_with("good.hdf5", good), p_hii),
        "premise",
    )
    x_wide = x_h2 * 10.0 ** rng.uniform(-1.0, 1.0, len(pos))
    n_wide = rho_cgs * x_wide / (2.0 * gate.M_H)
    good_wide = gate.transmission(n_wide * r, temp, dens)
    first_wide = os.path.join(d, "s0_wide.hdf5")
    write_snap(first_wide, pos, rho, h, box, temp, x_wide, lw, good_wide, time=1.0)
    record(
        "N2 not detectable (n_H2 spread of 100, bar far larger)",
        4,
        tool_args(
            "starlit",
            d,
            snap_with("wide.hdf5", good_wide, x_h2=x_wide),
            first_wide,
            params,
            ("--counters", counters),
        ),
        "doubled",
    )
    moved = snap_with("moved.hdf5", good, x_h2=x_h2 * 1.01)
    record("H2 not frozen (1 per cent change)", 4, args(moved), "H2 changed")
    p_t = os.path.join(d, "t50.yml")
    open(p_t, "w").write(GOOD_PARAMS + "SPH:\n  initial_temperature: 50\n")
    record(
        "S3 temperature scale from SPH:initial_temperature",
        0,
        args(snap_with("good.hdf5", good), p_t),
        "PASS  own transmission",
    )
    edge = pos.copy()
    edge[1948 % len(pos), 0] = 0.0
    face = os.path.join(d, "face0.hdf5")
    write_snap(face, edge, rho, h, box, temp, x_h2, lw, good, time=1.0)
    record(
        "E1 a gas particle exactly on a box face",
        4,
        [
            "starlit",
            "--first",
            face,
            "--last",
            os.path.join(d, "good.hdf5"),
            "--fixture",
            os.path.join(d, "fixture.json"),
            "--params",
            params,
            "--counters",
            counters,
        ],
        "box face",
    )
    try:
        gate_common.check_away_from_faces(edge, box, "gas")
        raised = 0
    except RuntimeError:
        raised = 1
    ROWS.append(
        (
            "E2 makeIC refuses a coordinate on a face",
            1,
            raised,
            "RuntimeError from check_away_from_faces",
        )
    )
    startup = _write(
        d, "startup.log", "h2_transported_lw_rate_shielding = 0\n", text=True
    )
    record(
        "start-up log says shielded_sum",
        4,
        [
            "starlit",
            "--first",
            first,
            "--last",
            os.path.join(d, "good.hdf5"),
            "--fixture",
            os.path.join(d, "fixture.json"),
            "--params",
            params,
            "--startup-log",
            startup,
            "--counters",
            counters,
        ],
        "start-up log",
    )
    record(
        "start-up log missing",
        2,
        [
            "starlit",
            "--first",
            first,
            "--last",
            os.path.join(d, "good.hdf5"),
            "--fixture",
            os.path.join(d, "fixture.json"),
            "--params",
            params,
            "--startup-log",
            os.path.join(d, "none.log"),
            "--counters",
            counters,
        ],
        "start-up log",
    )
    # Kernel-mean check. A steep light profile gives an averaging offset above the n_H2 bar.
    steep = lw * (1e18 / np.maximum(r, 1e18)) ** 2
    sign = np.where(rng.uniform(size=len(pos)) < 0.5, -1.0, 1.0)
    own_bar = gate.column_spread_bar(r, n_h2, mask, temp, dens)
    own_ratio = np.minimum(good * np.exp(0.4 * own_bar * sign), 1.0)
    tier = lambda name, snap, w1, w2=None, w3=None: tier_row(
        name, args(snap), w1, w2, w3
    )
    tier(
        "K1 kernel mean of the own fields, steep light",
        snap_with("k1.hdf5", own_ratio, lw=steep),
        "PASS",
        "PASS",
        "PASS",
    )

    def scale_means(fe, fd=None):
        fd = fe if fd is None else fd
        return lambda m, o, w: (m[0] * fe, m[1] * fd, m[2])

    def without_self(m, o, w):
        """E_mean and D_mean closed with a weight sum that lacks the self term; T is unchanged."""
        norm = np.asarray(w.sum(axis=1)).ravel()
        scale = norm / (norm - GAS_MASS * W_ZERO)
        return m[0] * scale, m[1] * scale, m[2]

    lit_mean = np.where(mask)[0][11]

    def one_mean(m, o, w):
        e, dd_ = m[0].copy(), m[1].copy()
        e[lit_mean] *= 1.02
        dd_[lit_mean] *= 1.02
        return e, dd_, m[2]

    tier(
        "K12 E_mean and D_mean x1.3 (a weight-sum defect; T unchanged)",
        snap_with("k12.hdf5", own_ratio, lw=steep, mean_fn=scale_means(1.3)),
        "PASS",
        "PASS",
        "FAIL",
    )
    tier(
        "K13 E_mean and D_mean x1.005",
        snap_with("k13.hdf5", own_ratio, lw=steep, mean_fn=scale_means(1.005)),
        "PASS",
        "PASS",
        "FAIL",
    )
    tier(
        "K14 E_mean only x1.005",
        snap_with("k14.hdf5", own_ratio, lw=steep, mean_fn=scale_means(1.005, 1.0)),
        None,
        None,
        "FAIL",
    )
    tier(
        "K15 weight sum without the self term (E_mean, D_mean; T unchanged)",
        snap_with("k15.hdf5", own_ratio, lw=steep, mean_fn=without_self),
        "PASS",
        "PASS",
        "FAIL",
    )
    tier(
        "K16 one lit probe x1.02 on E_mean and D_mean",
        snap_with("k16.hdf5", own_ratio, lw=steep, mean_fn=one_mean),
        "PASS",
        "PASS",
        "FAIL",
    )
    tier(
        "K2 planted x1.02 on the kernel mean",
        snap_with(
            "k2.hdf5",
            own_ratio,
            lw=steep,
            mean_fn=lambda m, o, w: (m[0], m[1], m[2] * 1.02),
        ),
        "FAIL",
    )
    tier(
        "K3 planted x1.005 (below tier 2)",
        snap_with(
            "k3.hdf5",
            own_ratio,
            lw=steep,
            mean_fn=lambda m, o, w: (m[0], m[1], m[2] * 1.005),
        ),
        "FAIL",
        "PASS",
    )
    tier(
        "K4 no self term",
        snap_with("k4.hdf5", own_ratio, lw=steep, variant="noself"),
        "FAIL",
    )
    tier(
        "K5 kernel of h_j in place of h_i",
        snap_with("k5.hdf5", own_ratio, lw=steep, variant="hj"),
        "FAIL",
    )
    tier(
        "K6 f(n_H2 r) in place of the mean",
        snap_with(
            "k6.hdf5", own_ratio, lw=steep, mean_fn=lambda m, o, w: (m[0], m[1], good)
        ),
        "FAIL",
        "FAIL",
    )
    tier(
        "K7 own ratio in place of the mean",
        snap_with(
            "k7.hdf5",
            own_ratio,
            lw=steep,
            mean_fn=lambda m, o, w: (m[0], m[1], own_ratio),
        ),
        "FAIL",
        "FAIL",
    )
    lit_probe = np.where(mask)[0][7]

    def drop_light(m, o, w):
        e, dd_, t = m[0].copy(), m[1].copy(), m[2].copy()
        e[lit_probe], dd_[lit_probe], t[lit_probe] = 0.0, 0.0, 1.0
        return e, dd_, t

    tier(
        "K8 LW mean of a lit probe is zero",
        snap_with("k8.hdf5", own_ratio, lw=steep, mean_fn=drop_light),
        "FAIL",
    )
    r_cut = 4.5e18
    tiny = float(np.finfo(np.float32).tiny)
    faint = np.where(r < r_cut, steep, 1e-24 * 10.0 ** (-3.0 * (r - r_cut) / 1.5e18))

    def flush(plant=None):
        """Mean as the float accumulator leaves it: terms below FLT_MIN dropped from the E sum."""

        def fn(m, o, w):
            terms = w.multiply(o[None, :]).tocsr()
            full = np.asarray(terms.sum(axis=1)).ravel()
            terms.data[terms.data < tiny] = 0.0
            kept = np.asarray(terms.sum(axis=1)).ravel()
            norm = np.asarray(w.sum(axis=1)).ravel()
            e = kept / norm
            d = np.minimum(m[1], e)
            t = np.where(e > 0.0, d / np.where(e > 0.0, e, 1.0), 1.0)
            share = 1.0 - kept / np.where(full > 0.0, full, 1.0)
            out = (e, d, t, share > 1e-5, kept == 0.0)
            return plant(*out) if plant else out[:3]

        return fn

    def halve_partial(e, d, t, can_lose_light, gone):
        hit = can_lose_light & ~gone
        ROWS.append(
            (
                "(planted particles)",
                0,
                0 if hit.any() else 1,
                f"{int(hit.sum())} partial",
            )
        )
        return e, d, np.where(hit, 0.5 * t, t)

    def light_in_gone(e, d, t, can_lose_light, gone):
        return np.where(gone, 1.0, e), d, t

    def raise_partial(e, d, t, can_lose_light, gone):
        hit = can_lose_light & ~gone
        ROWS.append(
            (
                "(planted particles)",
                0,
                0 if hit.any() else 1,
                f"{int(hit.sum())} partial",
            )
        )
        return e, d, np.where(hit, 1.2 * t, t)

    tier(
        "K9 own-field terms below FLT_MIN flushed to zero (can lose light)",
        snap_with("k9.hdf5", own_ratio, lw=faint, mean_fn=flush()),
        "PASS",
        "PASS",
        "PASS",
    )
    tier(
        "K9c particles that can lose light with T x0.5 (not flushed to zero)",
        snap_with("k9c.hdf5", own_ratio, lw=faint, mean_fn=flush(halve_partial)),
        "FAIL",
    )
    tier(
        "K9e particles that can lose light with T x1.2 (upward error under a flush)",
        snap_with("k9e.hdf5", own_ratio, lw=faint, mean_fn=flush(raise_partial)),
        "FAIL",
    )
    tier(
        "K9d LW energy where every term is below FLT_MIN",
        snap_with("k9d.hdf5", own_ratio, lw=faint, mean_fn=flush(light_in_gone)),
        "FAIL",
    )
    record(
        "K17 snapshot kernel is a cubic spline (void)",
        4,
        args(snap_with("k17.hdf5", own_ratio, lw=steep, kernel="Cubic spline")),
        "kernel",
    )
    record(
        "K18 snapshot lacks the kernel name",
        2,
        args(snap_with("k18.hdf5", own_ratio, lw=steep, kernel=None)),
        "kernel",
    )
    record(
        "K19 cell width 1e9 times the box: no tier-3 bar below 0.5 per cent (void)",
        4,
        args(snap_with("k19.hdf5", own_ratio, lw=steep, cell_width=1e9 * box)),
        "tier-3 bar",
    )
    far = np.where(r > r_full3 + 2.0 * gate.KERNEL_GAMMA * h_cm.max())[0][0]

    def stray(m, o, w):
        e = m[0].copy()
        e[far] = 1.0
        return e, m[1], m[2]

    tier(
        "K10 LW energy where no neighbour is lit",
        snap_with(
            "k10.hdf5",
            own_ratio,
            lw=np.where(r < r_full3, steep, 0.0),
            time=3.0,
            mean_fn=stray,
        ),
        "FAIL",
    )
    record(
        "K11 NaN in the kernel mean",
        3,
        args(
            snap_with(
                "k11.hdf5",
                own_ratio,
                lw=steep,
                mean_fn=lambda m, o, w: (
                    m[0],
                    m[1],
                    np.where(np.arange(len(pos)) == 5, np.nan, m[2]),
                ),
            )
        ),
        "non-finite",
    )
    for cases in (own_transmission_cases, own_field_and_log_mean_cases):
        cases(
            d,
            snap_with,
            args,
            own_ratio,
            steep,
            np.where(r < r_full3, steep, 0.0),
            r,
            (f_max, pop_log),
        )
    ts_short = write_timesteps(d, len(pos) - 1, name="timesteps_short.txt")
    record(
        "V1 not every particle updated in the last step",
        4,
        [*args(snap_with("v1.hdf5", own_ratio, lw=steep)), "--timesteps", ts_short],
        "updated",
    )
    record(
        "V2 positions moved in the last step",
        4,
        args(
            snap_with(
                "v2.hdf5", own_ratio, lw=steep, velocities=np.full((len(pos), 3), 1e-3)
            )
        ),
        "moved",
    )
    record(
        "V3 timesteps file missing",
        2,
        [
            *args(snap_with("v3.hdf5", own_ratio, lw=steep)),
            "--timesteps",
            os.path.join(d, "none.txt"),
        ],
        "timesteps",
    )
    record(
        "V4 Masses absent",
        2,
        args(snap_with("v4.hdf5", own_ratio, lw=steep, drop=("Masses",))),
        "lacks",
    )
    return d, (pos, rho, h, box, lw, good, temp, x_h2)


def _write(d, name, content, text=False):
    p = os.path.join(d, name)
    with open(p, "w") as f:
        f.write(content if text else json.dumps(content))
    return p


def stale_key_cases(work):
    d = os.path.join(work, "stale_key")
    os.makedirs(d, exist_ok=True)
    line = (
        "[0000.1] cooling.c:cooling_init():799: h2_transported_lw_rate_shielding = {}\n"
    )
    ignored = _write(d, "ignored.log", line.format(1), text=True)
    honoured = _write(d, "honoured.log", line.format(0), text=True)
    silent = _write(d, "silent.log", "main: done. Bye.\n", text=True)
    record(
        "N3 stale key ignored: starts, start-up line reports 1",
        0,
        ["stale_key", "--log", ignored, "--exit-status", "0"],
        "SWIFT start-up line reports",
    )
    record(
        "N3 stale key honoured: start-up line reports 0",
        1,
        ["stale_key", "--log", honoured, "--exit-status", "0"],
        "SWIFT start-up line reports",
    )
    record(
        "N3 run stopped at start-up",
        1,
        ["stale_key", "--log", ignored, "--exit-status", "1"],
        "cleanly",
    )
    record(
        "N3 no start-up line in the log",
        1,
        ["stale_key", "--log", silent, "--exit-status", "0"],
        "SWIFT start-up line reports",
    )
    record(
        "N3 log missing",
        2,
        ["stale_key", "--log", os.path.join(d, "none.log"), "--exit-status", "0"],
        "missing",
    )


def parity_cases(work, d, data):
    pos, rho, h, box, lw, good, temp, x_h2 = data
    k = 12.0
    n = len(pos)
    rng = np.random.default_rng(3)
    pa = os.path.join(d, "p_a.hdf5")
    write_snap(pa, pos, rho, h, box, temp, x_h2, lw, good)
    dis = np.exp(rng.uniform(-0.5, 0.5, n) * k * gate.FLOAT32_EPS)
    pb = os.path.join(d, "p_b.hdf5")
    write_snap(pb, pos, rho, h, box, temp, x_h2, lw * dis, good)
    perm = rng.permutation(n)
    pc = os.path.join(d, "p_perm.hdf5")
    write_snap(
        pc,
        pos[perm],
        rho[perm],
        h[perm],
        box,
        temp[perm],
        x_h2[perm],
        lw[perm],
        good[perm],
        ids=perm,
    )
    i = 7
    drop = lw.copy()
    drop[i] *= 1.0 - 1.0 / k
    pd = os.path.join(d, "p_drop.hdf5")
    write_snap(pd, pos, rho, h, box, temp, x_h2, drop, good)
    # Previous snapshot: the faintest tenth is dark (light front), particle i is lit.
    front = lw <= np.quantile(lw, 0.1)
    front[i] = False
    pp = os.path.join(d, "p_prev.hdf5")
    write_snap(
        pp, pos, rho, h, box, temp, x_h2, np.where(front, 0.0, lw), good, time=7.0
    )
    # A front particle 1e-6 of its neighbours, off by 1e-3 of its own value.
    j = int(np.flatnonzero(front)[0])
    fa = lw.copy()
    fa[j] *= 1e-6
    pfa = os.path.join(d, "p_front_a.hdf5")
    write_snap(pfa, pos, rho, h, box, temp, x_h2, fa, good)
    fb = fa.copy()
    fb[j] *= 1.0 + 1e-3
    pf = os.path.join(d, "p_front.hdf5")
    write_snap(pf, pos, rho, h, box, temp, x_h2, fb, good)
    # The same 1e-3 on a front particle as bright as its neighbours.
    fl = lw.copy()
    fl[j] *= 1.0 + 1e-3
    pfl = os.path.join(d, "p_front_lit.hdf5")
    write_snap(pfl, pos, rho, h, box, temp, x_h2, fl, good)
    pn = os.path.join(d, "p_nan.hdf5")
    bad = lw.copy()
    bad[3] = np.nan
    write_snap(pn, pos, rho, h, box, temp, x_h2, bad, good)
    pm = os.path.join(d, "p_nocol.hdf5")
    write_snap(
        pm, pos, rho, h, box, temp, x_h2, lw, good, drop=("LWLineH2ColumnDensities",)
    )
    pt = os.path.join(d, "p_time.hdf5")
    write_snap(pt, pos, rho, h, box, temp, x_h2, lw, good, time=9.0)
    cnt = _write(
        d,
        "pc.json",
        {
            "probes_on_other_rank": 100,
            "foreign_bookings": 500,
            "steps": 9,
            "held_lw_slots_at_restart": 30,
            "refits_after_restart": 20,
        },
    )
    zero = _write(
        d,
        "pz.json",
        {"probes_on_other_rank": 100, "foreign_bookings": 0, "steps": 9},
    )
    nofit = _write(
        d, "pf.json", {"held_lw_slots_at_restart": 30, "refits_after_restart": 0}
    )

    def restart(b, c=cnt, stop=pp):
        return [
            "parity",
            "--a",
            pa,
            "--b",
            b,
            "--mode",
            "restart",
            "--counters",
            c,
            "--stop",
            stop,
        ]

    def ranks(b, c=cnt, a=pa):
        return [
            "parity",
            "--a",
            a,
            "--b",
            b,
            "--mode",
            "ranks",
            "--counters",
            c,
            "--previous",
            pp,
        ]

    p0 = os.path.join(d, "p_first.hdf5")
    write_snap(p0, pos, rho, h, box, temp, x_h2, lw, good, time=1.0)

    def reduced_ranks(b, first=p0, a=pa):
        return [
            "parity",
            "--a",
            a,
            "--b",
            b,
            "--mode",
            "ranks",
            "--previous",
            pp,
            *(("--first", first) if first else ()),
        ]

    record(
        "R1 restart, no counters: reduced",
        5,
        ["parity", "--a", pa, "--b", pa, "--mode", "restart", "--stop", pp],
        "bitwise",
    )
    record("R2 2 ranks, no counters: reduced", 5, reduced_ranks(pb), "round-off")
    record("R3 2 ranks, no counters, dropped booking", 1, reduced_ranks(pd), "FAIL")
    record(
        "R4 2 ranks, no counters, no --first", 2, reduced_ranks(pb, first=None), "needs"
    )
    record("P1 restart: identical", 0, restart(pa), "bitwise")
    record("P2 restart: reordered rows, same values", 0, restart(pc), "bitwise")
    record("P3 restart: one ulp-level change", 1, restart(pb), "bitwise")
    record("P4 2 ranks: round-off within the bar", 0, ranks(pb), "round-off")
    record("D1 drop one booking: restart", 1, restart(pd), "FAIL")
    record("D2 drop one booking: 2 ranks, lit before", 1, ranks(pd), "FAIL")
    record(
        "F1 2 ranks: front particle off by 1e-3 of its own value",
        0,
        ranks(pf, a=pfa),
        "front",
    )
    record("F2 2 ranks: bright front particle off by 1e-3", 1, ranks(pfl), "front")
    record("P5 2 ranks: no foreign booking (void)", 4, ranks(pa, zero), "foreign")
    record(
        "P6 restart: nothing lit after the stop (void)", 4, restart(pa, stop=pa), "lit"
    )
    record(
        "P7 restart: no refit after the stop (void)", 4, restart(pa, nofit), "refits"
    )
    record("P8 2 ranks: column field missing", 2, ranks(pm), "lacks")
    record("P9 2 ranks: non-finite value", 3, ranks(pn), "non-finite")
    record("P10 restart: snapshots at different times (void)", 4, restart(pt), "times")
    # The ratio alone cannot see the dropped booking: both energies drop together.
    ratio_a = good
    ratio_d = (lw * (1 - 1 / k) * good)[i] / drop[i]
    ROWS.append(
        (
            "D3 drop one booking: ratio-only compare (defect A)",
            "pass",
            0 if abs(ratio_d - ratio_a[i]) < 1e-15 else 1,
            f"ratio {ratio_d:.17g} against {ratio_a[i]:.17g}",
        )
    )


RUN_LOG = """ Version : 2026.04
 Revision: unknown, Branch: unknown, Date: unknown
 Compiler: LLVM/Clang, Version: 23.1.1
[00000.1] cooling_print_backend: geajay version = 1.1.0, branch unknown, revision fefbdc86e0a7f28bc2985e7bdd03f289e2ae56d0
[00000.0] feedback_props_print: ISRF packet octant frame rotation (row-major)              = 0.329057 -0.737325 0.589977, 0.739074 0.589977 0.32511, -0.587785 0.329057 0.739074
[00000.0] feedback_props_print: h2_transported_lw_rate_shielding = 1
"""
STEPS = 8


def quadrature_column(star, pos, fix, n_steps=4000, chunk=2000):
    """Return the column in cm^-2 of the nominal gas along the nearest-image ray, by quadrature."""
    box = fix["box_kpc"]
    x0, x1 = fix["slab_x_kpc"]
    out = np.empty(len(pos))
    t = (np.arange(n_steps) + 0.5) / n_steps
    for lo in range(0, len(pos), chunk):
        dv = pos[lo : lo + chunk] - star[None, :]
        dv -= box * np.round(dv / box)
        x = np.mod(star[0] + t[None, :] * dv[:, :1], box)
        n = np.where((x >= x0) & (x <= x1), fix["n_h2_slab_cm3"], fix["n_h2_clear_cm3"])
        out[lo : lo + chunk] = n.mean(axis=1) * np.linalg.norm(dv, axis=1) * U_L
    return out


def twosource_cases(work):
    d, pos, rho, h, box = make_ic(work, "TwoSources", level=5)
    fix = json.load(open(os.path.join(d, "fixture.json")))
    n_gas = len(pos)
    cm = U_L
    dens = rho * 1.988409870698051e43 / cm**3 / gate.M_H
    x_h2 = np.full(n_gas, 2.0 * 3e-4 * 0.76)
    temp = np.full(n_gas, 163.4)
    star_a = np.array(fix["star_a_kpc"])
    star_b0 = np.array(fix["star_b_kpc"])
    h0 = float(h[0])
    cache = {}

    def lit_fields(star, radius):
        """Return the own energy, dissociating energy and column of one star."""
        dv = pos - star[None, :]
        dv -= box * np.round(dv / box)
        r = np.linalg.norm(dv, axis=1)
        energy = np.where(r < radius, 1.0 / np.maximum(r, 1e-12) ** 2, 0.0)
        key = (tuple(np.round(star, 12)), "col")
        if key not in cache:
            cache[key] = 1.014 * quadrature_column(star, pos, fix)
        return energy, cache[key]

    def build(
        case,
        star_b=star_b0,
        col_a=1.0,
        col_b=1.0,
        col_ab=1.0,
        interfere=0.0,
        ab_noise=5e-7,
        repeat_noise=5e-7,
        b_alone_id=None,
        b_log=None,
        x_h2_last=None,
        read_mean="0",
        zero_dis=False,
    ):
        """Write the four runs of a synthetic world and return the check arguments.

        The one-star fields are a model (1 / r^2 energy within a front radius, 1.014
        times the quadrature column, transmission from the fit); the two-star run is
        their sum plus noise. col_a and col_b scale the carried column of that star in
        every run that holds it. col_ab scales the column of the two-star run only. interfere scales the dissociating energy of the two-star
        run at the particles lit by both.
        """
        rng = np.random.default_rng(3)
        root = os.path.join(d, case)
        stars = {"A": star_a, "B": np.asarray(star_b)}
        scale = {"A": col_a, "B": col_b}
        ids_star = {"A": n_gas, "B": n_gas + 1}
        fields = {}
        for snap, radius in (("last", 10.5 * h0), ("prev", 9.5 * h0)):
            for s in "AB":
                e, n_col = lit_fields(stars[s], radius)
                n_col = n_col * scale[s]
                t = np.where(
                    e > 0, gate.transmission(np.maximum(n_col, 1.0), temp, dens), 1.0
                )
                fields[snap, s] = (e, e * t * (not zero_dis), n_col)

        def write(path, e, dis, col, time, star_pos, star_ids, x=x_h2):
            ratio = np.where(e > 0, dis / np.where(e > 0, e, 1.0), 1.0)
            write_snap(
                path,
                pos,
                rho,
                h,
                box,
                temp,
                x,
                e,
                ratio,
                time=time,
                column=col * U_L**2,
            )
            with h5py.File(path, "a") as f:
                g = f.create_group("PartType4")
                g.create_dataset("Coordinates", data=np.array(star_pos))
                g.create_dataset("ParticleIDs", data=np.array(star_ids, dtype=np.int64))

        def run(name, kinds, star_ids, noise, log=RUN_LOG):
            run_dir = os.path.join(root, name)
            os.makedirs(os.path.join(run_dir, "snap"), exist_ok=True)
            open(os.path.join(run_dir, "used_parameters.yml"), "w").write(
                GOOD_PARAMS + f"  ISRF_packet_read_mean_time_Myr: {read_mean}\n"
            )
            open(os.path.join(run_dir, "output.log"), "w").write(log)
            col_sum = None
            for snap, time, num in (("prev", 7.0, 8), ("last", 8.0, 9)):
                e = sum(fields[snap, s][0] for s in kinds)
                dis = sum(fields[snap, s][1] for s in kinds)
                lit_both = np.ones(n_gas, bool)
                for s in kinds:
                    lit_both &= fields[snap, s][0] > 0
                if len(kinds) == 2 and interfere:
                    dis = np.where(lit_both, dis * (1.0 + interfere), dis)
                jit = 1.0 + noise * rng.standard_normal(n_gas)
                w = sum(fields[snap, s][1] for s in kinds)
                col = sum(fields[snap, s][1] * fields[snap, s][2] for s in kinds)
                col = np.where(
                    w > 0, col / np.where(w > 0, w, 1.0), fields[snap, kinds[0]][2]
                )
                if len(kinds) == 2:
                    col = col * col_ab
                xs = x_h2
                if snap == "last" and name == "main" and x_h2_last is not None:
                    xs = x_h2_last
                write(
                    os.path.join(run_dir, "snap", f"snapshot_{num:04d}.hdf5"),
                    e * jit,
                    dis * jit,
                    col,
                    time,
                    [stars[s] for s in kinds],
                    star_ids,
                    xs,
                )
            if name == "main":
                zero = np.zeros(n_gas)
                write(
                    os.path.join(run_dir, "snap", "snapshot_0001.hdf5"),
                    zero,
                    zero,
                    zero,
                    1.0,
                    [stars[s] for s in kinds],
                    star_ids,
                )

        run("main", "AB", [ids_star["A"], ids_star["B"]], ab_noise)
        run("only_a", "A", [ids_star["A"]], 0.0)
        run(
            "only_b",
            "B",
            [b_alone_id or ids_star["B"]],
            0.0,
            RUN_LOG if b_log is None else b_log,
        )
        run("only_a2", "A", [ids_star["A"]], repeat_noise)
        fixture = os.path.join(root, "fixture.json")
        json.dump({**fix, "star_b_kpc": list(map(float, star_b))}, open(fixture, "w"))
        return [
            "twosource",
            "--first",
            os.path.join(root, "main/snap/snapshot_0001.hdf5"),
            "--last",
            os.path.join(root, "main/snap/snapshot_0009.hdf5"),
            "--fixture",
            fixture,
            "--params",
            os.path.join(root, "main/used_parameters.yml"),
            "--startup-log",
            os.path.join(root, "main/output.log"),
            "--only-a",
            os.path.join(root, "only_a"),
            "--only-b",
            os.path.join(root, "only_b"),
            "--repeat-a",
            os.path.join(root, "only_a2"),
            "--slots",
            "12",
        ]

    sum_key = "own dissociating LW energy: two stars equal the sum of the one-star runs, lit before"

    def verdicts(argv):
        """Return the exit class and the passed and failed line counts of the sum check and of each column check."""
        code, text = run_gate(argv)
        lines = text.splitlines()
        counts = {
            what: (
                sum(ln.startswith("PASS") and what in ln for ln in lines),
                sum(ln.startswith("FAIL") and what in ln for ln in lines),
            )
            for what in (
                "equal the sum",
                "column of star A",
                "column of star B",
                "column of the two-star run",
            )
        }
        return code, counts

    # An independent quadrature of the nominal gas checks gate.ray_column. A midpoint rule with
    # n steps errs by at most one step times the jump at each of two faces, relative to n_clear.
    n_quad = 200000
    e_a, _ = lit_fields(star_a, 10.5 * h0)
    sub = np.flatnonzero(e_a > 0)[::40]
    n_ray, _ = gate.ray_column(
        star_a,
        pos[sub],
        box,
        fix["slab_x_kpc"],
        fix["n_h2_clear_cm3"],
        fix["n_h2_slab_cm3"],
        0.0,
    )
    n_quad_col = quadrature_column(star_a, pos[sub], fix, n_steps=n_quad, chunk=20)
    worst = float(np.max(np.abs(n_ray * U_L / n_quad_col - 1.0)))
    bar_quad = 2.0 * fix["n_h2_slab_cm3"] / fix["n_h2_clear_cm3"] / n_quad
    ROWS.append(
        (
            f"T0 ray column of the check against a quadrature of the nominal gas (bar {bar_quad:.2g})",
            0,
            0 if worst < bar_quad else 1,
            f"largest relative difference {worst:.3g} over {len(sub)} particles",
        )
    )

    argv = build("good")
    record(
        "T1 two sources: correct world, sum and ray column",
        0,
        argv,
        "PASS  column of star B",
    )
    bar_line = next(
        ln for ln in run_gate(argv)[1].splitlines() if "round-off bar" in ln
    )
    for what, plant in (("A", {"col_a": 1.5}), ("B", {"col_b": 1.5})):
        argv = build(f"col_{what}", **plant)
        record(
            f"T5 column of star {what} 1.5 times too large",
            1,
            argv,
            f"FAIL  column of star {what}",
        )
        code, counts = verdicts(argv)
        sum_pass, sum_fail = counts["equal the sum"]
        col_pass, col_fail = counts[f"column of star {what}"]
        ROWS.append(
            (
                "T5 the same: all four sum lines pass, the ray check fails",
                0,
                (
                    0
                    if code == 1
                    and (sum_pass, sum_fail) == (4, 0)
                    and (col_pass, col_fail) == (0, 1)
                    else 1
                ),
                f"exit {code}; sum lines passed {sum_pass} failed {sum_fail}; column of star {what} passed {col_pass} failed {col_fail}",
            )
        )
    for size in (1.5, 1.1):
        argv = build(f"col_ab_{size:g}", col_ab=size)
        record(
            f"T5b column of the two-star run {size:g} times too large (the ray check passes it)",
            1,
            argv,
            "FAIL  column of the two-star run",
        )
        code, counts = verdicts(argv)
        ROWS.append(
            (
                f"T5b the same, {size:g}: all four sum lines pass, both ray checks pass, the weighted-mean line fails",
                0,
                (
                    0
                    if code == 1
                    and counts["equal the sum"] == (4, 0)
                    and counts["column of star A"] == (1, 0)
                    and counts["column of star B"] == (1, 0)
                    and counts["column of the two-star run"] == (0, 1)
                    else 1
                ),
                f"exit {code}; {counts}",
            )
        )
    for size, expect, label in (
        (
            1e-4,
            1,
            "T6 interference 1e-4 on the dissociating energy at the particles lit by both",
        ),
        (2e-5, 0, "T6 round-off sized change 2e-5 (below the bar)"),
    ):
        argv = build(f"interfere_{size:g}", interfere=size)
        record(
            f"{label}; bar {bar_line.split('= ')[1].split(';')[0]}",
            expect,
            argv,
            sum_key,
        )
    far_b = np.array([0.17 * box, 0.5 * box, 0.5 * box])
    argv = build("co_slot", star_b=far_b)
    record(
        "T7 star B next to star A: the two lights share slots (void)",
        4,
        argv,
        "void run, ",
    )
    argv = build("star_id", b_alone_id=n_gas)
    record(
        "T8 star B alone with another particle ID (void)",
        4,
        argv,
        "void run, the star of the star B",
    )
    argv = build("build_line", b_log=RUN_LOG.replace("2026.04", "2026.05"))
    record(
        "T9 star B alone from another code version (void)",
        4,
        argv,
        "void run, the four runs differ",
    )
    argv = build("repeat", repeat_noise=1e-3)
    record(
        "T10 two identical runs of star A differ by 1e-3 (bar unfit, void)",
        4,
        argv,
        "void check, two identical runs",
    )
    near_b = np.argsort(np.linalg.norm(pos - star_b0[None, :], axis=1))[:23]
    argv = build("read_mean", read_mean="5")
    record(
        "T4b read mean time 5 Myr: column weights not instantaneous (void)",
        4,
        argv,
        "void run, ISRF_packet_read_mean_time_Myr",
    )
    argv = build("read_mean_zero", read_mean="0.0")
    record("T4b read mean time written as 0.0 (pass)", 0, argv, "PASS")
    argv = build("zero_dis", zero_dis=True)
    record(
        "T5c no dissociating energy at a particle lit by both (void)",
        4,
        argv,
        "no dissociating energy",
    )
    argv = build("zero_col", col_ab=0.0)
    record(
        "T5c zero two-star column with dissociating energy (fail)",
        1,
        argv,
        "FAIL: the two-star column is zero",
    )
    for factor, expect, label in (
        (
            0.9,
            4,
            "T3 two sources: H2 of the 23 gas particles nearest B lowered by 10 per cent (void)",
        ),
        (
            1.0 - 5e-4,
            0,
            "T4 two sources: H2 of the same 23 particles lowered by 5e-4 (inside the 1e-3 slack)",
        ),
    ):
        x_last = x_h2.copy()
        x_last[near_b] *= factor
        argv = build(f"h2_{factor:g}", x_h2_last=x_last)
        record(
            label,
            expect,
            argv,
            "void run, H2 changed" if expect else "PASS  column of star B",
        )


def velocity_cases(work):
    d, pos, rho, h, box = make_ic(work, "VelocityShift", level=5)
    fix = json.load(open(os.path.join(d, "fixture.json")))
    cm = 3.0856775814913673e21
    rho_cgs = rho * 1.988409870698051e43 / cm**3
    temp = np.full(len(pos), 50.0)
    x_h2 = np.full(len(pos), 2.0 * 3e-4 * 0.76)
    dens = rho_cgs / gate.M_H
    n_h2 = rho_cgs * x_h2 / (2.0 * gate.M_H)
    star = np.array(fix["star_kpc"])
    dd = pos - star
    dd -= box * np.round(dd / box)
    r = np.linalg.norm(dd, axis=1) * cm
    h_cm = h * cm
    face = fix["cloud_radius_kpc"][0] * cm
    depth = np.maximum(r - face, 0.0)
    lw = np.ones(len(pos))

    def ratio_of(column):
        return np.array(
            [
                float(gate.transmission(column[k], temp[k], dens[k]))
                for k in range(len(pos))
            ]
        )

    # A correct code carries the in-cloud path within half the resetting hop; the median
    # excess measured on the real run is -0.04 h.
    base = n_h2 * depth
    own = ratio_of(base)
    full = ratio_of(n_h2 * r)
    params = os.path.join(d, "used_parameters.yml")
    open(params, "w").write(GOOD_PARAMS)
    first = os.path.join(d, "s0.hdf5")
    write_snap(first, pos, rho, h, box, temp, x_h2, lw, own)
    slow = dict(fix, cloud_speed_widths=1.0)
    json.dump(slow, open(os.path.join(d, "fixture_slow.json"), "w"))

    def go(name, ratio, expect, fixture, label):
        last = os.path.join(d, name)
        write_snap(last, pos, rho, h, box, temp, x_h2, lw, ratio)
        a = tool_args("velocity", d, last, first, params)
        a[a.index("--fixture") + 1] = os.path.join(d, fixture)
        record(label, expect, a, "cloud probes")

    go("v_reset.hdf5", own, 0, "fixture.json", "V1 ten widths: own column (reset)")
    go(
        "v_noreset.hdf5",
        full,
        1,
        "fixture.json",
        "V2 ten widths: column carried (no reset)",
    )
    go(
        "v_double.hdf5",
        ratio_of(2.0 * base),
        1,
        "fixture.json",
        "V3 ten widths: doubled column",
    )
    go(
        "v_late.hdf5",
        ratio_of(np.maximum(base - n_h2 * h_cm, 0.0)),
        1,
        "fixture.json",
        "V4 ten widths: reset one hop late",
    )
    go(
        "v_x15.hdf5",
        ratio_of(1.5 * base),
        1,
        "fixture.json",
        "V5 ten widths: column 1.5 times too large",
    )
    nan = own.copy()
    nan[int(np.argmax(r * (r > face) * (r < 0.3 * box * cm)))] = np.nan
    go("v_nan.hdf5", nan, 3, "fixture.json", "V6 ten widths: NaN in the ratio")
    go(
        "v_slow.hdf5",
        full,
        0,
        "fixture_slow.json",
        "V7 one width: full column (control)",
    )
    go(
        "v_slow_bad.hdf5",
        own,
        1,
        "fixture_slow.json",
        "V8 one width: reset seen (control broken)",
    )


def cooling_params(d, name, value):
    """Write the good parameters with ISRF_cooling_field set to value (None: absent)."""
    line = "" if value is None else f"  ISRF_cooling_field: {value}\n"
    text = GOOD_PARAMS.replace("  ISRF_cooling_field: kernel_mean\n", line)
    return _write(d, name, text, text=True)


def capped_means(limit):
    """Return the snapshot values of a run whose D / E sits at limit wherever E > 0."""

    def fn(mean, own_e, matrix):
        e = mean[0]
        t = np.where(e > 0.0, limit, 1.0)
        return e, limit * e, t

    return fn


def capped_fixture(own_ratio, cap):
    """Return F_MAX, own ratios above it and the check arguments that set it."""
    f_max, pop_log = cap
    extra = ("--startup-log", pop_log, "--population-factor", str(f_max))
    return f_max, np.full_like(own_ratio, 1.6), extra


def own_transmission_cases(d, snap_with, args, own_ratio, lw, dark_lw, r, cap):
    """Add rows for GEARFeedback:ISRF_cooling_field own_transmission.

    The synthetic dissociating energy follows radiation_packet_couple_field: E_mean times
    the own ratio of the particle, the kernel mean for a particle with no own LW light.
    The rows expect tier 2 to be reported as not applicable (INFO): it compares T with a
    kernel mean, which this input does not form.
    """

    own_params = cooling_params(d, "own.yml", "own_transmission")

    def identity(own, plant=None):
        def fn(mean, own_e, matrix):
            e, d_kernel, t_kernel = mean
            lit = own_e > 0.0
            ratio = (own_e * own_ratio) / np.where(lit, own_e, 1.0)
            dd = np.where(lit, np.minimum(e * ratio, e), d_kernel)
            t = np.where(e > 0.0, dd / np.where(e > 0.0, e, 1.0), 1.0)
            out = (e, dd, np.where(lit, t, t_kernel))
            return plant(*out, lit) if plant else out

        return fn

    def row(
        name,
        plant,
        want1,
        want3,
        light=lw,
        params=own_params,
        mean_fn=None,
        want2="INFO",
    ):
        snap = snap_with(
            f"{name.split()[0]}.hdf5",
            own_ratio,
            lw=light,
            mean_fn=mean_fn or identity(light, plant),
            **({"time": 3.0} if light is dark_lw else {}),
        )
        tier_row(name, args(snap, p=params), want1, want2, want3)

    row(
        "O1 own_transmission, the identity of the code",
        None,
        "PASS",
        "PASS",
        want2="INFO",
    )
    row(
        "O2 kernel means read as own_transmission",
        None,
        "FAIL",
        "FAIL",
        mean_fn=lambda m, o, w: m,
    )
    row(
        "O3 own_transmission values read as kernel_mean",
        None,
        "FAIL",
        "FAIL",
        params=cooling_params(d, "km.yml", "kernel_mean"),
        want2=None,
    )
    row(
        "O4 transmission x(1 + 1e-12) in D and T",
        lambda e, dd, t, lit: (e, dd * (1.0 + 1e-12), t * (1.0 + 1e-12)),
        "FAIL",
        "FAIL",
    )
    row(
        "O5 the transmission of another particle",
        lambda e, dd, t, lit: (
            e,
            np.where(lit, e * np.roll(own_ratio, 1), dd),
            np.where(lit, np.roll(own_ratio, 1), t),
        ),
        "FAIL",
        "FAIL",
    )
    row(
        "O6 D alone x(1 + 1e-12), T intact",
        lambda e, dd, t, lit: (e, dd * (1.0 + 1e-12), t),
        "PASS",
        "FAIL",
    )
    row(
        "O7 E_mean and D x1.005, identity intact",
        lambda e, dd, t, lit: (1.005 * e, 1.005 * dd, t),
        "PASS",
        "FAIL",
    )
    row(
        "O8 own_transmission with unlit particles",
        None,
        "PASS",
        "PASS",
        dark_lw,
        want2="INFO",
    )

    def dark_plant(e, dd, t, lit):
        hit = ~lit & (e > 0.0)
        ROWS.append(
            ("(planted particles)", 0, 0 if hit.any() else 1, f"{int(hit.sum())} dark")
        )
        return e, np.where(hit, 0.5 * dd, dd), np.where(hit, 0.5 * t, t)

    row("O9 particles with no own light: D x0.5", dark_plant, "FAIL", "FAIL", dark_lw)
    one = int(np.argsort(r)[len(r) // 20])
    for name, column in (("O10 NaN in D", 1), ("O11 NaN in T", 2)):

        def nan_plant(*out, column=column):
            values = list(out[:3])
            values[column] = np.where(np.arange(len(r)) == one, np.nan, values[column])
            return tuple(values)

        record(
            name,
            3,
            args(
                snap_with(
                    f"o_nan{column}.hdf5",
                    own_ratio,
                    lw=lw,
                    mean_fn=identity(lw, nan_plant),
                ),
                p=own_params,
            ),
            "non-finite",
        )
    f_max, capped, pop_extra = capped_fixture(own_ratio, cap)
    for name, limit, want in (
        ("O15 own ratios above F_MAX, capped at F_MAX", f_max, "PASS"),
        ("O16 own ratios above F_MAX, capped at 1", 1.0, "FAIL"),
    ):
        snap = snap_with(
            f"{name.split()[0]}.hdf5", capped, lw=lw, mean_fn=capped_means(limit)
        )
        tier_row(
            name,
            args(snap, p=own_params, extra=pop_extra),
            want,
            "INFO",
            want,
            want_code=1,
        )
    good = snap_with("o_good.hdf5", own_ratio, lw=lw, mean_fn=identity(lw))
    for name, value in (
        ("O12 unknown input value (void)", "own_transmision"),
        ("O14 input absent from the parameters (void)", None),
    ):
        record(
            name,
            4,
            args(good, p=cooling_params(d, f"o_{value}.yml", value)),
            "ISRF_cooling_field",
        )


def own_field_and_log_mean_cases(d, snap_with, args, own_ratio, lw, dark_lw, r, cap):
    """Add rows for ISRF_cooling_field own_field and log_mean_transmission.

    The synthetic values follow radiation_packet_couple_field. The rows expect tier 2 to
    be reported as not applicable (INFO).
    """
    f_max, capped, pop_extra = capped_fixture(own_ratio, cap)
    own_field_params = cooling_params(d, "field.yml", "own_field")
    log_params = cooling_params(d, "log.yml", "log_mean_transmission")

    def own_values(plant=None):
        def fn(mean, own_e, matrix):
            d_own = np.minimum(own_e * own_ratio, own_e)
            t = np.where(own_e > 0.0, d_own / np.where(own_e > 0.0, own_e, 1.0), 1.0)
            out = (own_e.copy(), d_own, t)
            return plant(*out) if plant else out

        return fn

    def one_up(column):
        def plant(*out):
            values = [v.copy() for v in out]
            values[column][one] = np.nextafter(values[column][one], np.inf)
            return tuple(values)

        return plant

    one = int(np.argsort(r)[len(r) // 20])

    def log_mean(clip=3.0, of_t=False, self_term=True, ratio=own_ratio):
        def fn(mean, own_e, matrix):
            e, d_kernel, t_kernel = mean
            lit = own_e > 0.0
            ln_own = np.log(np.where(lit, ratio, 1.0))
            exponent = np.zeros(len(e))
            for i in np.flatnonzero(lit):
                row = matrix.getrow(i)
                keep = lit[row.indices] & (self_term | (row.indices != i))
                j, w = row.indices[keep], row.data[keep]
                if of_t:
                    exponent[i] = np.log(w @ np.exp(ln_own[j]) / w.sum())
                else:
                    diff = np.clip(ln_own[j] - ln_own[i], -clip, clip)
                    exponent[i] = ln_own[i] + w @ diff / w.sum()
            dd = np.where(lit, np.minimum(e * np.exp(exponent), e), d_kernel)
            t = np.where(e > 0.0, dd / np.where(e > 0.0, e, 1.0), 1.0)
            return e, dd, np.where(lit, t, t_kernel)

        return fn

    for name, mean_fn, yml, want, light in (
        (
            "OF1 own_field, the identity of the code",
            own_values(),
            own_field_params,
            "PASS",
            lw,
        ),
        (
            "OF2 kernel means read as own_field",
            lambda m, o, w: m,
            own_field_params,
            "FAIL",
            lw,
        ),
        (
            "OF3 own_field, one E one double step up",
            own_values(one_up(0)),
            own_field_params,
            "FAIL",
            lw,
        ),
        (
            "OF4 own_field, one D one double step up",
            own_values(one_up(1)),
            own_field_params,
            "FAIL",
            lw,
        ),
        ("LM1 log_mean, the identity of the code", log_mean(), log_params, "PASS", lw),
        (
            "LM2 own_transmission values (clip 0) read as log_mean",
            log_mean(clip=0.0),
            log_params,
            "FAIL",
            lw,
        ),
        (
            "LM3 log_mean as the mean of t, not of ln t",
            log_mean(of_t=True),
            log_params,
            "FAIL",
            lw,
        ),
        (
            "LM4 log_mean without the self term",
            log_mean(self_term=False),
            log_params,
            "FAIL",
            lw,
        ),
        (
            "LM5 kernel means read as log_mean",
            lambda m, o, w: m,
            log_params,
            "FAIL",
            lw,
        ),
        ("LM6 log_mean with unlit particles", log_mean(), log_params, "PASS", dark_lw),
    ):
        snap = snap_with(
            f"{name.split()[0]}.hdf5",
            own_ratio,
            lw=light,
            mean_fn=mean_fn,
            **({"time": 3.0} if light is dark_lw else {}),
        )
        want1 = None if want == "FAIL" else "PASS"
        tier_row(
            name,
            args(snap, p=yml),
            want1,
            "INFO",
            "PASS" if want == "PASS" else "FAIL",
        )

    def own_field_t_up(e, dd, t):
        return e, dd, np.where(np.arange(len(t)) == one, t * (1.0 + 8.0 * 2.0**-53), t)

    def own_field_capped_at(limit):
        def fn(mean, own_e, matrix):
            t = np.where(own_e > 0.0, limit, 1.0)
            return own_e.copy(), limit * own_e, t

        return fn

    def undecided_wrong(mean, own_e, matrix, tiny):
        """The log mean, with a wrong D wherever a tiny own D is in the kernel."""
        e, dd, t = log_mean()(mean, own_e, matrix)
        near = np.asarray(matrix[:, tiny].sum(axis=1)).ravel() > 0.0
        dd = np.where(near, 0.5 * e, dd)
        return e, dd, np.where(near, 0.5, t)

    # one particle in five far darker than its neighbours, beyond the clip of 3
    split = np.where(np.arange(len(r)) % 5 == 0, own_ratio * np.exp(-6.0), own_ratio)
    tiny = np.arange(len(r)) == one
    dim = np.where(tiny, 1e-300, own_ratio)

    # name, ratio, snapshot values, parameters, tier 1, tier 3, extra arguments
    for name, ratio, mean_fn, yml, want1, want3, extra in (
        ("OF5 own_field, T alone 8 double roundings up", own_ratio,
         own_values(own_field_t_up), own_field_params, "FAIL", "PASS", None),
        ("OF6 own_field above F_MAX, capped at F_MAX", capped,
         own_field_capped_at(f_max), own_field_params, "PASS", "PASS", pop_extra),
        ("OF7 own_field above F_MAX, capped at 1", capped,
         own_field_capped_at(1.0), own_field_params, "PASS", "FAIL", pop_extra),
        ("LM7 log_mean with differences beyond the clip", split,
         log_mean(ratio=split), log_params, "PASS", "PASS", None),
        ("LM8 log_mean without the clip", split,
         log_mean(ratio=split, clip=np.inf), log_params, "FAIL", "FAIL", None),
        ("LM9 log_mean above F_MAX, capped at F_MAX", capped,
         capped_means(f_max), log_params, "PASS", "PASS", pop_extra),
        ("LM10 log_mean above F_MAX, capped at 1", capped,
         capped_means(1.0), log_params, "FAIL", "FAIL", pop_extra),
        ("LM11 log_mean, wrong D only where not decidable", dim,
         lambda m, o, w: undecided_wrong(m, o, w, tiny), log_params, "PASS", "PASS", None),
    ):  # fmt: skip
        snap = snap_with(f"{name.split()[0]}.hdf5", ratio, lw=lw, mean_fn=mean_fn)
        kwargs = {} if extra is None else {"extra": extra}
        # rows with another ratio than the fixture fail the own-transmission check
        code = None if ratio is own_ratio else 1
        tier_row(
            name,
            args(snap, p=yml, **kwargs),
            want1,
            "INFO",
            want3,
            want_code=code,
        )
    dark_all = np.full_like(own_ratio, 1e-300)
    record(
        "LM12 log_mean, no particle decidable (void)",
        4,
        args(
            snap_with("LM12.hdf5", dark_all, lw=lw, mean_fn=log_mean(ratio=dark_all)),
            p=log_params,
        ),
        "decided",
    )

    # one D moved by twice the limit of its particle
    path = os.path.join(d, "LM13.hdf5")
    snap_with("LM13.hdf5", own_ratio, lw=lw, mean_fn=log_mean())
    stored = gate.load_snapshot(
        path,
        ("Coordinates", "SmoothingLengths", "Masses", "LWSpecificEnergies"),
    )
    for i, j, w, rel in gate.kernel_neighbour_weights(stored):
        if i == one:
            keep = lw[j] > 0.0
            exponent, bar, _ = gate.log_mean_exponent(
                np.log(own_ratio), i, j[keep], w[keep], rel[keep]
            )
            break
    with h5py.File(path, "r+") as f:
        gas = f["PartType0"]
        e_one = gas["LWSpecificEnergies"][one]
        gas["LWDissociatingSpecificEnergies"][one] = e_one * np.exp(exponent + 2 * bar)
        gas["LWLineTransmissions"][one] = np.exp(exponent + 2 * bar)
    tier_row(
        "LM13 log_mean, one D moved by twice its limit",
        args(path, p=log_params),
        "FAIL",
        "INFO",
        "FAIL",
    )


def lit_neighbour_fixture(offsets, products):
    """Return a snapshot dict of a dark particle 0 and one lit neighbour per offset.

    The neighbours sit at the signed distances offsets (in units of h of particle 0) along
    x; their own support is too small to reach each other or particle 0. The own LW energy
    of each is set so that its term w E in the sum of particle 0 equals products.
    """
    box, c_over_h = 100.0, 17.4
    n = len(offsets) + 1
    centre = np.array([50.0, 50.0, 50.0])
    pos = np.array([centre] + [centre + [x, 0.0, 0.0] for x in offsets])
    h = np.full(n, 0.01)
    h[0] = 1.0
    u, _ = gate.kernel_weight_with_error(np.abs(offsets), c_over_h)
    e = np.zeros(n)
    e[1:] = np.asarray(products) / u
    return {
        "Coordinates": pos,
        "box": box,
        "SmoothingLengths": h,
        "Masses": np.ones(n),
        "cell_width": c_over_h,
        "LWOwnSpecificEnergies": e,
        "LWOwnDissociatingSpecificEnergies": 0.5 * e,
    }


def run_kernel_mean(base, e_mean, d_mean, t_snap):
    """Run check_kernel_mean on base with the given snapshot means and return its report and tier 1 line."""
    base.update(
        kernel_name=gate.KERNEL_NAME,
        LWSpecificEnergies=e_mean.astype(np.float32),
        LWDissociatingSpecificEnergies=d_mean.astype(np.float32),
        LWLineTransmissions=t_snap,
    )
    n = len(e_mean)
    probes = np.arange(n) > 0
    buf = io.StringIO()
    rep = gate.Report()
    with contextlib.redirect_stdout(buf):
        gate.check_kernel_mean(base, rep, probes, np.full(n, 0.5), np.ones(n))
    line = next(ln for ln in buf.getvalue().splitlines() if "(tier 1)" in ln)
    return rep, line


def lit_neighbour_means(base):
    """Return the kernel mean of E over each particle's own neighbours, and its weights by particle."""
    e = base["LWOwnSpecificEnergies"]
    weights = {i: (j, w, rel) for i, j, w, rel in gate.kernel_neighbour_weights(base)}
    e_mean = np.zeros(len(e))
    for i in range(1, len(e)):
        jj, ww, _ = weights[i]
        e_mean[i] = (ww * e[jj]).sum() / ww.sum()
    return e_mean, weights


def dropped_neighbour_case():
    """Add rows for a lit neighbour whose term lies below FLT_MIN and carries 8 per cent of D.

    Particle 0 has two lit neighbours near the same share of E and D: one normal, one at
    the edge of the support with a term of 0.66 FLT_MIN, which the code dropped. T of the
    snapshot sits at the dropped end of the window and is 2.75e-6 above it.
    """
    tiny = gate.FLOAT32_TINY
    base = lit_neighbour_fixture([0.5, -1.9], [1.0e-37, 0.66 * tiny])
    e, d = base["LWOwnSpecificEnergies"], base["LWOwnDissociatingSpecificEnergies"]
    e_mean, weights = lit_neighbour_means(base)
    j, w, rel = weights[0]
    terms = w * e[j]
    kept = terms[terms >= tiny].sum()
    total = terms.sum()
    d_total = (w * d[j]).sum()
    t_drop = d_total / kept
    e_mean[0] = kept / w.sum()
    d_mean = 0.5 * e_mean
    d_mean[0] = min(d_total, kept) / w.sum()
    t_snap = np.full(3, 0.5)
    t_snap[0] = t_drop * (1.0 + 2.75e-6)
    rep, line = run_kernel_mean(base, e_mean, d_mean, t_snap)
    margin = float(line.split("worst margin ")[1].split()[0])
    old_bar = (len(j) + 2.0) * gate.FLOAT32_EPS + float(
        np.sum(np.abs((w * d[j]) / d_total - terms / total) * rel)
    )
    old_margin = float(np.log(t_snap[0] / t_drop)) / old_bar
    ROWS.append(
        (
            "K20 term below FLT_MIN with 8 per cent of D, dropped by the code: margin well below 1",
            0,
            0 if margin < 0.1 and old_margin > 1.0 and not rep.failed else 1,
            f"margin {margin:.3g}; a bar from the full-sum shares alone gives margin {old_margin:.3g}",
        )
    )


def empty_kept_window_cases():
    """Add rows for a lit neighbour whose term lies within its own error of FLT_MIN.

    Particle 0 has one lit neighbour with a term of FLT_MIN (1 - slack / 2), so no term is
    certainly kept and the term is not certainly dropped. The window of the LW sum is
    [0, total] and a nonzero float sum is at least FLT_MIN, so T lies in [D / total, F_MAX]
    with D / total = 0.5 here. K21 holds T inside it and must pass. K22 gives an E_mean
    10 per cent low with a correct D, so T = D / E_mean = 0.556 lies above the window, and
    must fail.
    """
    _, rel = gate.kernel_weight_with_error(np.array([0.5]), 17.4)
    slack = rel[0] + 2.0 * gate.FLOAT32_EPS
    product = gate.FLOAT32_TINY * (1.0 - 0.5 * slack)
    for name, want, e_factor in (
        ("K21 no term certainly kept, T inside its window: tier 1 passes", 0, 1.0),
        ("K22 no term certainly kept, E_mean 10 per cent low: tier 1 fails", 1, 0.9),
    ):
        base = lit_neighbour_fixture([0.5], [product])
        e_mean, weights = lit_neighbour_means(base)
        j, w, _ = weights[0]
        terms = w * base["LWOwnSpecificEnergies"][j]
        e_mean[0] = e_factor * terms.sum() / w.sum()
        d_mean = 0.5 * terms.sum() / w.sum()
        d_snap = np.array([d_mean, 0.5 * e_mean[1]])
        t_snap = d_snap / np.maximum(e_mean, 1e-300)
        rep, line = run_kernel_mean(base, e_mean, d_snap, t_snap)
        no_kept = not np.any(terms * (1.0 - slack) >= gate.FLOAT32_TINY)
        undecided = np.any(terms * (1.0 + slack) >= gate.FLOAT32_TINY)
        tier1_failed = "FAIL" in line.split()[0]
        ROWS.append(
            (
                name,
                want,
                int(tier1_failed) if no_kept and undecided else -1,
                f"no kept term {no_kept}, undecided {undecided}, tier 1 failed {tier1_failed}",
            )
        )


def merge_cases(work):
    """Run the merge gate on a synthetic in-line world, clean and with each planted error.

    Star B sits 2 d behind star A. Each light is 1 / r^2 within a front radius with the
    transmission of the uniform column; the merged light of the two-star run carries the
    energy-weighted mean of the two transmissions (no merge effect) at even particles and the
    larger of the two, the limit of a merged column equal to the smaller one, at odd particles.
    The H2 of the star A run is 0.5 per cent above the other runs, which sets the float bar e
    near 0.5 per cent as in a real run.
    """
    d, pos, rho, h, box = make_ic(
        work,
        "TwoSources",
        level=5,
        extra=("--contrast", "1", "--in_line_pc", "0.2"),
        subdir="TwoSourcesMerge",
    )
    fix = json.load(open(os.path.join(d, "fixture.json")))
    n_gas = len(pos)
    dens = rho * 1.988409870698051e43 / U_L**3 / gate.M_H
    x_h2 = np.full(n_gas, 2.0 * 3e-6 * 0.76)
    temp = np.full(n_gas, 163.4)
    n_h2_cm3 = float(np.mean(x_h2 * dens / 2.0))
    stars = {"A": np.array(fix["star_a_kpc"]), "B": np.array(fix["star_b_kpc"])}
    ids_star = {"A": n_gas, "B": n_gas + 1}
    h0 = float(h[0])

    def light(star, radius):
        dv = pos - star[None, :]
        dv -= box * np.round(dv / box)
        r = np.linalg.norm(dv, axis=1)
        energy = np.where(r < radius, 1.0 / np.maximum(r, 1e-12) ** 2, 0.0)
        column = n_h2_cm3 * r * U_L
        return energy, gate.transmission(np.maximum(column, 1.0), temp, dens), column

    def write_run(name, kinds, h2_scale=1.0):
        run_dir = os.path.join(d, name)
        os.makedirs(os.path.join(run_dir, "snap"), exist_ok=True)
        open(os.path.join(run_dir, "used_parameters.yml"), "w").write(
            GOOD_PARAMS + "  ISRF_packet_read_mean_time_Myr: 0\n"
        )
        open(os.path.join(run_dir, "output.log"), "w").write(RUN_LOG)
        star_pos = [stars[s] for s in kinds]
        star_ids = [ids_star[s] for s in kinds]
        for time, num, radius in ((7.0, 8, 9.5 * h0), (8.0, 9, 10.5 * h0)):
            lights = [light(stars[s], radius) for s in kinds]
            energy = sum(lt[0] for lt in lights)
            lit = [lt[0] > 0.0 for lt in lights]
            share = sum(lt[0] * np.where(m, lt[1], 0.0) for m, lt in zip(lit, lights))
            share = np.where(
                energy > 0.0, share / np.where(energy > 0.0, energy, 1.0), 0.0
            )
            largest = np.max(
                [np.where(m, lt[1], 0.0) for m, lt in zip(lit, lights)], axis=0
            )
            trans = share + (np.arange(n_gas) % 2) * (largest - share)
            ratio = np.where(energy > 0.0, trans, 1.0)
            snap = os.path.join(run_dir, "snap", f"snapshot_{num:04d}.hdf5")
            write_snap(
                snap,
                pos,
                rho,
                h,
                box,
                temp,
                x_h2 * h2_scale,
                energy,
                ratio,
                time=time,
                column=lights[0][2] * U_L**2,
            )
            with h5py.File(snap, "a") as f:
                g = f.create_group("PartType4")
                g.create_dataset("Coordinates", data=np.array(star_pos))
                g.create_dataset("ParticleIDs", data=np.array(star_ids, dtype=np.int64))
        zero = np.zeros(n_gas)
        write_snap(
            os.path.join(run_dir, "snap", "snapshot_0001.hdf5"),
            pos,
            rho,
            h,
            box,
            temp,
            x_h2,
            zero,
            zero,
            time=1.0,
        )
        with h5py.File(os.path.join(run_dir, "snap", "snapshot_0001.hdf5"), "a") as f:
            g = f.create_group("PartType4")
            g.create_dataset("Coordinates", data=np.array(star_pos))
            g.create_dataset("ParticleIDs", data=np.array(star_ids, dtype=np.int64))

    write_run("merge", "AB")
    write_run("only_a", "A", h2_scale=1.005)
    write_run("only_b", "B")
    argv = [
        "merge",
        "--first", os.path.join(d, "merge/snap/snapshot_0001.hdf5"),
        "--last", os.path.join(d, "merge/snap/snapshot_0009.hdf5"),
        "--fixture", os.path.join(d, "fixture.json"),
        "--params", os.path.join(d, "merge/used_parameters.yml"),
        "--startup-log", os.path.join(d, "merge/output.log"),
        "--timesteps", write_timesteps(d, n_gas),
        "--only-a", os.path.join(d, "only_a"),
        "--only-b", os.path.join(d, "only_b"),
        "--slots", "12",
    ]  # fmt: skip
    for name, want, extra, key in (
        ("M1 merge: correct world", 0, [], "PASS  merged transmission"),
        (
            "M2 merge: transmission x1.02, a bound fails while the controls stay void",
            1,
            ["--plant-transmission", "1.02"],
            "FAIL  merged transmission",
        ),
        (
            "M3 merge: transmission x0.98",
            1,
            ["--plant-transmission", "0.98"],
            "FAIL  merged transmission",
        ),
        (
            "M4 merge: transmission x0.995",
            1,
            ["--plant-transmission", "0.995"],
            "FAIL  merged transmission",
        ),
        (
            "M5 merge: merged column x1.05",
            1,
            ["--plant-column", "1.05"],
            "FAIL  merged transmission",
        ),
        ("M6 merge: NaN in the two-star field", 3, ["--plant-nan"], "FAIL  two-star"),
    ):
        record(name, want, [*argv, *extra], key)


def main(work):
    global START_UP_LOG
    os.makedirs(work, exist_ok=True)
    START_UP_LOG = _write(
        work, "start_up.log", "h2_transported_lw_rate_shielding = 1\n", text=True
    )
    anchor_ok = (
        abs(float(gate.shielding(0, 100, 100)) - 0.99997) < 2e-5
        and abs(float(gate.log_slope(1e18, 100, 100)) - 0.52) < 0.005
        and abs(
            float(gate.shielding(2e18, 100, 100) / gate.shielding(1e18, 100, 100))
            - 0.696
        )
        < 0.002
    )
    ROWS.append(
        (
            "A0 f_sh anchors: f(0)=0.99997, slope 0.52, f(2N)/f(N)=0.696 (design 5.2)",
            0,
            0 if anchor_ok else 1,
            f"slope {float(gate.log_slope(1e18, 100, 100)):.4f}",
        )
    )
    d, data = starlit_cases(work)
    stale_key_cases(work)
    parity_cases(work, d, data)
    twosource_cases(work)
    velocity_cases(work)
    merge_cases(work)
    dropped_neighbour_case()
    empty_kept_window_cases()
    width = max(len(r[0]) for r in ROWS)
    print(f"{'case':<{width}}  want  got  verdict  line the check printed")
    bad = 0
    for name, want, got, detail in ROWS:
        ok = (want == "pass" and got == 0) or want == got
        bad += not ok
        print(
            f"{name:<{width}}  {str(want):>4}  {got:>3}  {'ok' if ok else 'WRONG':<7}  {detail}"
        )
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
