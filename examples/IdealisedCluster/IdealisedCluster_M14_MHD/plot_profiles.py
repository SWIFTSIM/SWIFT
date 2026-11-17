import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
import unyt
import glob

snapshots = sorted(glob.glob("cluster_*.hdf5"))
snap_file = snapshots[-1]
print(f"Loading {snap_file}...")
data = load(snap_file)

center = data.metadata.boxsize / 2.0
coords = data.gas.coordinates - center
r = np.sqrt(np.sum(coords**2, axis=1)).to(unyt.kpc)
mass = data.gas.masses.to(unyt.Msun)
temp = data.gas.temperatures.to(unyt.K)

r_bins = np.geomspace(1.0, 1000.0, 35)
bin_centers = np.sqrt(r_bins[:-1] * r_bins[1:])

densities = []
temperatures = []

print("Computing radial bins...")
for r_low, r_high in zip(r_bins[:-1], r_bins[1:]):
    mask = (r.value >= r_low) & (r.value < r_high)
    shell_vol = (4.0 / 3.0) * np.pi * (r_high**3 - r_low**3)

    if np.any(mask):
        m_shell = np.sum(mass[mask].value)
        densities.append(m_shell / shell_vol)
        temperatures.append(np.sum(temp[mask].value * mass[mask].value) / m_shell)
    else:
        densities.append(np.nan)
        temperatures.append(np.nan)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

ax1.loglog(bin_centers, densities, color="#1f77b4", lw=2)
ax1.set_xlabel("Radius [kpc]")
ax1.set_ylabel(r"Gas Density [$\mathrm{M_\odot\,kpc^{-3}}$]")
ax1.set_title("Gas Density Profile")
ax1.grid(True, which="both", ls="--", alpha=0.5)

ax2.loglog(bin_centers, temperatures, color="#d62728", lw=2)
ax2.set_xlabel("Radius [kpc]")
ax2.set_ylabel("Temperature [K]")
ax2.set_title("Temperature Profile")
ax2.grid(True, which="both", ls="--", alpha=0.5)

fig.suptitle(f"Cluster Radial Profiles ($t = {data.metadata.time:.2f}$)", y=1.02)
plt.tight_layout()
plt.savefig("cluster_profiles.png", dpi=200)
print("Saved cluster_profiles.png successfully!")
