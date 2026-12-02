"""Score one uniform-gas snapshot set: dissociated H2 mass and front error in units of h, against a 1D time-dependent reference.

Reference: one star in uniform gas that starts molecular (x_H2 = x_init), with the light dimmed by dust and by H2
line absorption. Per snapshot, with d_i = (x_init - x2_i) / x_init the dissociated fraction of particle i:
  mass ratio  = sum_i m_i d_i / sum_i m_i d_ref(r_i), over particles inside R = 3 r_ref(t)
  front error = shift delta of the reference profile that gives sum_i m_i d_ref(r_i - delta) = sum_i m_i d_i, in units of h
r_ref(t) is the radius where the reference has x2 = 0.25. Positive delta: the dissociated region is too large.
The front is judged against the bar |delta| <= 0.5 h.

usage:
  h2_front_reader.py read <leg dir> <ref.json> <t_first Myr> <t_last Myr> <out.json>
  h2_front_reader.py selftest <snapshot> <ref.json> <t Myr>
Exit codes: 0 done, 2 missing input, 3 a value is not finite or a scale is out of range.
"""

import glob
import json
import os
import sys

import h5py
import numpy as np
from scipy.optimize import brentq

UNIT_TIME_MYR = 3.0856775814913673e21 / 1e5 / 3.15576e13
PC = 3.0856775814913673e18
L_UNIT = (
    1.988409870698051e43 * 1e10 / (3.0856775814913673e21 / 1e5)
)  # erg/s per code luminosity
BAR_H = 0.5
FRONT_LEVEL = 0.25
WINDOW_R = 3.0


class Reference:
    def __init__(self, fn):
        j = json.load(open(fn))
        self.x0 = float(j["x_init"])
        self.L = float(j["L"])
        self.r = np.array(j["r_cm"])
        self.times = sorted(float(t) for t in j["x2"])
        self.x2 = {float(t): np.array(v) for t, v in j["x2"].items()}
        if not (
            np.all(np.isfinite(self.r))
            and all(np.all(np.isfinite(v)) for v in self.x2.values())
        ):
            raise ValueError("non-finite reference")

    def profile(self, t_myr):
        """x2 of the reference at t_myr, from the stored times (exact match required: no time interpolation)."""
        for t in self.times:
            if abs(t - t_myr) < 1e-3:
                return self.x2[t]
        raise KeyError("reference has no time %.4f Myr" % t_myr)

    def d_ref(self, t_myr, rad):
        d = (self.x0 - self.profile(t_myr)) / self.x0
        return np.interp(rad, self.r, d, left=d[0], right=0.0)

    def front(self, t_myr):
        x = self.profile(t_myr)
        i = np.argmax(x >= FRONT_LEVEL)
        if x[i] < FRONT_LEVEL or i == 0:
            return np.nan
        return float(
            np.exp(np.interp(FRONT_LEVEL, [x[i - 1], x[i]], np.log(self.r[[i - 1, i]])))
        )


def read_snapshot(fn):
    f = h5py.File(fn, "r")
    p, s = f["PartType0"], f["PartType4"]
    box = float(f["Header"].attrs["BoxSize"][0]) * 1e3 * PC
    d = p["Coordinates"][:].astype(float) - s["Coordinates"][0].astype(float)
    d -= float(f["Header"].attrs["BoxSize"][0]) * np.round(
        d / float(f["Header"].attrs["BoxSize"][0])
    )
    X = p["HI"][:].astype(float) + p["HII"][:].astype(float) + p["H2I"][:].astype(float)
    out = dict(
        t=float(f["Header"].attrs["Time"][0]) * UNIT_TIME_MYR,
        box=box,
        r=np.sqrt((d * d).sum(1)) * 1e3 * PC,
        m=p["Masses"][:].astype(float),
        x2=p["H2I"][:].astype(float) / 2.0 / X,
        h=float(np.median(p["SmoothingLengths"][:])) * 1e3 * PC,
        lum=float(s["LWLuminosities"][0]),
    )
    f.close()
    return out


def score(ref, t, r, m, x2, h):
    """Mass ratio and front error of the particles (r, m, x2) at reference time t."""
    rfront = ref.front(t)
    if not np.isfinite(rfront):
        raise ValueError("reference has no front at t=%.3f" % t)
    R = WINDOW_R * rfront
    sel = r < R
    if not np.all(np.isfinite(x2[sel])) or not np.all(np.isfinite(r[sel])):
        raise ValueError("non-finite x2 or r inside the window")
    d_sw = (ref.x0 - x2[sel]) / ref.x0
    msel, rsel = m[sel], r[sel]
    M_sw = float(np.sum(msel * d_sw))
    M_ref = float(np.sum(msel * ref.d_ref(t, rsel)))
    ratio = M_sw / M_ref

    def resid(delta):
        return float(np.sum(msel * ref.d_ref(t, np.maximum(rsel - delta, 0.0)))) - M_sw

    lo, hi = -0.8 * rfront, 1.5 * rfront
    if not (resid(lo) < 0 < resid(hi)):
        raise ValueError(
            "front shift out of bracket (%g, %g): ratio %.3f"
            % (resid(lo), resid(hi), ratio)
        )
    delta = brentq(resid, lo, hi, xtol=1e-4 * h)
    return dict(
        t_myr=t,
        r_ref_pc=rfront / PC,
        n_inside=int(sel.sum()),
        mass_ratio=ratio,
        front_error_h=delta / h,
    )


def read_leg(leg, refj, t0, t1):
    ref = Reference(refj)
    rows, seen = [], set()
    for fn in sorted(glob.glob(leg + "/snap/snapshot_*.hdf5")):
        s = read_snapshot(fn)
        t_ref = round(s["t"] / 0.25) * 0.25
        if not (t0 - 1e-2 <= s["t"] <= t1 + 1e-2) or t_ref in seen:
            continue
        seen.add(t_ref)
        if abs(s["lum"] * L_UNIT - ref.L) > 1e-3 * ref.L:
            raise ValueError(
                "star luminosity %.5e erg/s differs from the reference %.5e"
                % (s["lum"] * L_UNIT, ref.L)
            )
        row = score(ref, t_ref, s["r"], s["m"], s["x2"], s["h"])
        row["file"] = os.path.basename(fn)
        row["lum_code"] = s["lum"]
        rows.append(row)
    return rows


def selftest(snap, refj, t):
    """No-op and planted-fault controls on the positions of a real snapshot, x2 built from the reference."""
    ref = Reference(refj)
    s = read_snapshot(snap)
    r, m, h = s["r"], s["m"], s["h"]
    res = {}
    x_ref = lambda rr: np.interp(
        rr, ref.r, ref.profile(t), left=ref.profile(t)[0], right=ref.x0
    )  # noqa: E731

    def planted(shift_h):
        """Score of the reference profile moved by shift_h h; a shift that empties the window is reported, not hidden."""
        try:
            return score(ref, t, r, m, x_ref(np.maximum(r - shift_h * h, 0.0)), h)
        except ValueError as e:
            return "out of range: %s" % e

    res["noop"] = score(ref, t, r, m, x_ref(r), h)
    for tag, sh in (
        ("plant_front_out_1h", 1.0),
        ("plant_front_in_1h", -1.0),
        ("plant_front_out_0p5h", 0.5),
        ("plant_front_in_0p5h", -0.5),
        ("plant_front_out_0p3h", 0.3),
    ):
        res[tag] = planted(sh)
    x_nan = x_ref(r).copy()
    x_nan[np.flatnonzero(r < ref.front(t))[3]] = np.nan
    try:
        score(ref, t, r, m, x_nan, h)
        res["plant_nan"] = "NOT CAUGHT"
    except ValueError as e:
        res["plant_nan"] = "caught: %s" % e
    return res


if __name__ == "__main__":
    mode = sys.argv[1]
    try:
        if mode == "read":
            leg, refj, t0, t1, out = (
                sys.argv[2],
                sys.argv[3],
                float(sys.argv[4]),
                float(sys.argv[5]),
                sys.argv[6],
            )
            rows = read_leg(leg, refj, t0, t1)
            if not rows:
                print("READER no snapshot in the window")
                sys.exit(2)
            ratio = float(np.median([q["mass_ratio"] for q in rows]))
            front = float(np.median([q["front_error_h"] for q in rows]))
            res = dict(
                rows=rows,
                mass_ratio_median=ratio,
                front_error_h_median=front,
                n_snapshots=len(rows),
                bar_h=BAR_H,
                pass_front=bool(abs(front) <= BAR_H),
            )
            json.dump(res, open(out, "w"), indent=1)
            print(
                "READ %s snapshots=%d mass_ratio=%.4f front_error_h=%.4f bar=%.1f pass=%s"
                % (
                    os.path.basename(leg.rstrip("/")),
                    len(rows),
                    ratio,
                    front,
                    BAR_H,
                    res["pass_front"],
                )
            )
        elif mode == "selftest":
            print(
                json.dumps(
                    selftest(sys.argv[2], sys.argv[3], float(sys.argv[4])), indent=1
                )
            )
        else:
            sys.exit(2)
    except (ValueError, KeyError) as e:
        print("READER_FAIL %s" % e)
        sys.exit(3)
