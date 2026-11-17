import glob
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
import unyt

# Physical constant
m_p = 1.6726e-24  # grams
folder = "snapshots_bh_mhd"
snaps = sorted(glob.glob(f"{folder}/cluster_*.hdf5"))
d_init = load(snaps[0])
d_final = load(snaps[-1])
time_gyr = float(d_final.metadata.time.to(unyt.Gyr).value)

rho_cgs = d_final.gas.densities.to(unyt.g / (unyt.cm**3)).value
n_H = (rho_cgs * 0.75) / m_p

B = d_final.gas.magnetic_flux_densities.to(unyt.tesla).to(unyt.microgauss)
B_mag = np.linalg.norm(B, axis=1)

mask = (n_H > 0) & (B_mag > 0)
log_nH = np.log10(n_H[mask])
log_B = np.log10(np.asarray(B_mag[mask]))

# Anchor the adiabatic B ~ rho^(2/3) line where the core crosses B0 = 10 uG (log10 n_H = -2.0)
log_nH0_core = -2.0
B0_uG = 10.0  # Initial uniform seed field in microGauss

nH_line = np.linspace(np.min(log_nH), np.max(log_nH), 200)
log_B_adiabatic = np.log10(B0_uG) + (2.0 / 3.0) * (nH_line - log_nH0_core)
fig, ax = plt.subplots(figsize=(8, 6))

h = ax.hist2d(
    log_nH,
    log_B,
    bins=120,
    cmap="viridis",
    norm=colors.LogNorm(),
)
fig.colorbar(h[3], ax=ax, label="Number of Gas Particles")

# Overlay the B ~ rho^(2/3) relation and initial seed level
ax.plot(
    nH_line,
    log_B_adiabatic,
    color="crimson",
    ls="--",
    lw=2.2,
    label=r"($B \propto \rho^{2/3}$)",
)
ax.axhline(
    np.log10(B0_uG),
    color="gray",
    ls=":",
    lw=1.5,
    label=r"Initial seed ($B_0 = 10\,\mu\mathrm{G}$)",
)

ax.set_xlabel(r"$\log_{10}\,n_{\mathrm{H}}\;[\mathrm{cm^{-3}}]$", fontsize=12)
ax.set_ylabel(r"$\log_{10}\,|B|\;[\mu\mathrm{G}]$", fontsize=12)
ax.set_title(
    f"Magnetic Field vs. Gas Density",
    fontsize=13,
)
ax.legend(loc="upper left", frameon=True, fontsize=10)
ax.grid(True, ls=":", alpha=0.5)

plt.tight_layout()
plt.savefig("bfield_vs_density_2dhist.png", dpi=200)
print("Saved bfield_vs_density_2dhist.png successfully!")