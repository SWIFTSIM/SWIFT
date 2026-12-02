"""
Plot the ratio of the matter power spectra of the decaying dark matter run
and of the reference LCDM run.

Usage: python3 plot_power.py <dcdm run dir> <lcdm run dir>
"""

import sys
import glob
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) != 3:
    print(__doc__)
    sys.exit(1)
dcdm_dir, lcdm_dir = sys.argv[1:3]

files = sorted(glob.glob(f"{dcdm_dir}/power_spectra/power_matter_*.txt"))
fig, ax = plt.subplots(figsize=(6, 4.5))
for f in files:
    g = f.replace(dcdm_dir, lcdm_dir, 1)
    try:
        d1 = np.loadtxt(f)
        d2 = np.loadtxt(g)
    except OSError:
        continue
    z, k, P1 = d1[0, 0], d1[:, 1], d1[:, 2]
    P2 = d2[:, 2]
    if not np.allclose(k, d2[:, 1]):
        continue
    # At early times and small scales the power is dominated by shot noise
    if z > 1.5:
        continue
    sel = k < 10.0
    ax.semilogx(k[sel], P1[sel] / P2[sel], label=f"z = {z:.2f}")

ax.axhline(1.0, color="k", lw=0.5)
ax.set_ylim(0.4, 1.1)
ax.set_xlabel("k [Mpc$^{-1}$]")
ax.set_ylabel("P(k) decaying DM / P(k) LCDM")
ax.set_title("All dark matter decaying, Gamma = 24 km/s/Mpc", fontsize=10)
ax.legend(fontsize=8, ncol=2, loc="lower left")
fig.tight_layout()
fig.savefig("power_ratio.png", dpi=150)
print("Written power_ratio.png")
