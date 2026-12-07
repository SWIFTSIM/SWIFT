###############################################################################
# This file is part of SWIFT.
# Copyright (c) 2025 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
#               2025 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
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
##############################################################################
"""Shocked states of the planar impacts against the semi-analytic Hugoniots.

Usage: python3 plotHugoniot.py                  (Hugoniot plots of all runs)
       python3 plotHugoniot.py <case> <v_imp>   (profiles of one run)
"""

import glob
import re
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import hugoniot

plateau_window = (0.4, 0.7)  # Measured layers, as fractions of the shock layer


def load_layers(snapshot, ic):
    """Target quantities averaged over each lattice layer, in initial order."""
    with h5py.File(ic, "r") as f:
        ids_0 = f["PartType0/ParticleIDs"][:].ravel()
        x_0 = f["PartType0/Coordinates"][:, 0]
        alpha_0 = f["PartType0/Distension"][:].ravel()
    x_0 = x_0[np.argsort(ids_0)]
    is_target = alpha_0[np.argsort(ids_0)] > 1

    with h5py.File(snapshot, "r") as f:
        g = f["PartType0"]
        time = f["Header"].attrs["Time"][0]
        order = np.argsort(g["ParticleIDs"][:].ravel())
        fields = {
            "x": g["Coordinates"][:, 0][order],
            "v": g["Velocities"][:, 0][order],
            "rho": g["Densities"][:].ravel()[order],
            "P": g["Pressures"][:].ravel()[order],
            "u": g["InternalEnergies"][:].ravel()[order],
            "alpha": g["Distension"][:].ravel()[order],
        }

    layers, index = np.unique(x_0[is_target], return_inverse=True)
    counts = np.bincount(index)
    out = {k: np.bincount(index, f[is_target]) / counts for k, f in fields.items()}
    out["time"] = time
    return out


def shock_layer(layers, v_p):
    behind = layers["v"] >= 0.5 * v_p
    i = np.argmin(behind)
    if behind[i]:
        raise ValueError("Shock has left the target")
    return i


def measure(case, v_imp, path="."):
    snapshots = sorted(glob.glob(f"{path}/{case}_{v_imp}_[0-9][0-9][0-9][0-9].hdf5"))
    ic = f"{path}/{case}_{v_imp}.hdf5"
    til, ea = hugoniot.load_case(case)
    target, _ = hugoniot.impact(float(v_imp), til, ea)

    layers = load_layers(snapshots[-1], ic)
    v = layers["v"]
    i_s = shock_layer(layers, np.median(v[v > 0.1 * v.max()]))
    plateau = slice(int(plateau_window[0] * i_s), int(plateau_window[1] * i_s))
    i_s = shock_layer(layers, np.median(v[plateau]))
    plateau = slice(int(plateau_window[0] * i_s), int(plateau_window[1] * i_s))
    if plateau.stop - plateau.start < 10:
        raise ValueError(f"{case} {v_imp}: plateau of {plateau.stop - plateau.start} layers")
    state = {k: np.median(layers[k][plateau]) for k in ["rho", "P", "u", "alpha", "v"]}
    state["P_spread"] = np.std(layers["P"][plateau]) / state["P"]
    state["N_plateau"] = plateau.stop - plateau.start

    # Shock speed from the shock positions in the second half of the run
    times, positions = [], []
    for snapshot in snapshots[len(snapshots) // 2 :]:
        s = load_layers(snapshot, ic)
        i = shock_layer(s, state["v"])
        times.append(s["time"])
        positions.append(np.interp(0.5 * state["v"], s["v"][[i, i - 1]], s["x"][[i, i - 1]]))
    state["U_s"] = np.polyfit(times, positions, 1)[0]

    # Jump conditions from the state ahead, the elastic precursor if present
    ref = hugoniot.elastic_limit(til, ea)
    if ref is None or state["P"] <= ref["P"]:
        ref = hugoniot.initial_state(til, ea)
    U = state["U_s"] - ref["v"]
    state["rho_jump"] = ref["rho"] * U / (state["U_s"] - state["v"])
    state["P_jump"] = ref["P"] + ref["rho"] * U * (state["v"] - ref["v"])

    state["H"] = hugoniot.hugoniot_state(state["P"], til, ea)
    state["impact"] = target
    return state


def speeds(case, path="."):
    files = glob.glob(f"{path}/{case}_*_0000.hdf5")
    matches = [re.fullmatch(rf".*/{case}_(\d+)_0000\.hdf5", f) for f in files]
    return sorted([m.group(1) for m in matches if m], key=float)


def plot_hugoniot(case, runs, labels, file_name):
    til, ea = hugoniot.load_case(case)
    P = np.geomspace(1e8, 3e11, 300)

    fig, axs = plt.subplots(1, 2, figsize=(10, 4.5))
    curves = [(case, "Semi-analytic")]
    if case == "fig1":
        curves.append(("fig1_original", "Semi-analytic, original model"))
    for c, label in curves:
        H = hugoniot.hugoniot(P, *hugoniot.load_case(c))
        axs[0].plot(H["rho"] * 1e-3, P * 1e-9, label=label)
        axs[1].plot(P * 1e-9, H["alpha"], label=label)
    for states, label, marker in zip(runs, labels, "osD^v<>"):
        rho = [s["rho"] for s in states]
        P_sph = [s["P"] for s in states]
        alpha = [s["alpha"] for s in states]
        axs[0].plot(np.array(rho) * 1e-3, np.array(P_sph) * 1e-9, marker, mfc="none", label=label)
        axs[1].plot(np.array(P_sph) * 1e-9, alpha, marker, mfc="none", label=label)

    axs[0].set_xlabel(r"Bulk density (g cm$^{-3}$)")
    axs[0].set_ylabel("Pressure (GPa)")
    axs[0].set_yscale("log")
    axs[1].set_xlabel("Pressure (GPa)")
    axs[1].set_ylabel(r"Distension $\alpha$")
    axs[1].set_xscale("log")
    axs[0].legend(fontsize=8)
    axs[0].set_title(rf"{case}, $\alpha_0$ = {ea.alpha_0}")
    fig.tight_layout()
    fig.savefig(file_name, dpi=150)


def plot_profiles(case, v_imp, path="."):
    snapshots = sorted(glob.glob(f"{path}/{case}_{v_imp}_[0-9][0-9][0-9][0-9].hdf5"))
    til, ea = hugoniot.load_case(case)
    target, _ = hugoniot.impact(float(v_imp), til, ea)

    fig, axs = plt.subplots(4, 1, figsize=(7, 9), sharex=True)
    keys = [("rho", 1e-3, r"$\rho$ (g cm$^{-3}$)"), ("P", 1e-9, "P (GPa)"),
            ("alpha", 1, r"$\alpha$"), ("v", 1e-3, r"$v_x$ (km s$^{-1}$)")]
    for snapshot in snapshots[2::2]:
        layers = load_layers(snapshot, f"{path}/{case}_{v_imp}.hdf5")
        for ax, (k, scale, _) in zip(axs, keys):
            ax.plot(layers["x"] * 1e3, layers[k] * scale, lw=1, label=f"{layers['time'] * 1e6:.2f} µs")
    for ax, (k, scale, label) in zip(axs, keys):
        ax.axhline(target[k] * scale, c="k", ls="--", lw=0.8)
        ax.set_ylabel(label)
    axs[0].legend(fontsize=7, ncol=3)
    axs[0].set_title(f"{case}, v_imp = {v_imp} m/s (target layer means; dashed: impedance match)")
    axs[-1].set_xlabel("x (mm)")
    fig.tight_layout()
    fig.savefig(f"profile_{case}_{v_imp}.png", dpi=150)


if __name__ == "__main__":
    if len(sys.argv) == 3:
        plot_profiles(sys.argv[1], sys.argv[2])
        sys.exit()

    for case in ["fig1", "table4", "table2"]:
        cases = [case, "fig1_original"] if case == "fig1" else [case]
        runs, labels = [], []
        for c in cases:
            runs.append([measure(c, v) for v in speeds(c)])
            labels.append(f"SWIFT, {c}")
        plot_hugoniot(case, runs, labels, f"hugoniot_{case}.png")
