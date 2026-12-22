#!/usr/bin/env python3
################################################################################
# Compares SWIFT's own integration of the tracer particle against the
# independent AGAMA reference orbit (reference_orbit.txt, written by
# build_mw_lmc_potential.py) in the same time-dependent potential, and plots
# both the orbit and the relative position error over time.
################################################################################

import argparse
import glob

import h5py
import numpy as np
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser()
parser.add_argument("-o", "--output", default="orbit.png")
args = parser.parse_args()

ref = np.loadtxt("reference_orbit.txt")
t_ref, pos_ref = ref[:, 0], ref[:, 1:4]

snaps = sorted(glob.glob("snap/snapshot_*.hdf5"))
t_swift, pos_swift = [], []
for fname in snaps:
    with h5py.File(fname, "r") as f:
        t_swift.append(float(np.asarray(f["Header"].attrs["Time"]).item()))
        shift = f["Header"].attrs["BoxSize"][0] / 2.0
        pos_swift.append(f["PartType1/Coordinates"][0] - shift)
t_swift = np.array(t_swift)
pos_swift = np.array(pos_swift)

pos_ref_interp = np.column_stack(
    [np.interp(t_swift, t_ref, pos_ref[:, i]) for i in range(3)])
err = np.linalg.norm(pos_swift - pos_ref_interp, axis=1)
rel_err = err / np.linalg.norm(pos_ref_interp, axis=1)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

ax1.plot(pos_ref[:, 0], pos_ref[:, 1], "-", color="C0", label="AGAMA reference")
ax1.plot(pos_swift[:, 0], pos_swift[:, 1], "o", color="C1", ms=3, label="SWIFT")
ax1.set_xlabel("x [kpc]")
ax1.set_ylabel("y [kpc]")
ax1.set_title("Tracer orbit in the moving MW+LMC potential")
ax1.legend()
ax1.set_aspect("equal")

ax2.plot(t_swift, rel_err, "o-", color="C2")
ax2.set_xlabel("time [internal units]")
ax2.set_ylabel("relative position error")
ax2.set_yscale("log")
ax2.set_title(f"max relative error = {rel_err.max():.2e}")

fig.tight_layout()
fig.savefig(args.output, dpi=150)
print(f"wrote {args.output}")
print(f"max relative position error (SWIFT vs. AGAMA reference) = {rel_err.max():.2e}")
