import glob
import os
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
from swiftsimio.visualisation.projection import project_gas
import unyt

# 1. Load latest snapshot
folder = "snapshots_mhd"
snaps = sorted(glob.glob(f"{folder}/cluster_*.hdf5"))

snap_path = snaps[-1]
data = load(snap_path)
time_gyr = float(data.metadata.time.to(unyt.Gyr).value)
print(f"Loaded snapshot: {snap_path} (t = {time_gyr:.2f} Gyr)")
center = data.metadata.boxsize / 2.0

# 2. Central 200 kpc zoom
region_width = 200.0 * unyt.kpc
region = [
    center[0] - region_width / 2.0, center[0] + region_width / 2.0,
    center[1] - region_width / 2.0, center[1] + region_width / 2.0,
    center[2] - region_width / 2.0, center[2] + region_width / 2.0,
]

# 3. Calculate |B| magnitude using your exact unyt method
B_vec = data.gas.magnetic_flux_densities.to(unyt.tesla).to(unyt.microgauss)
B_mag_uG = np.linalg.norm(B_vec, axis=1)

# Attach to data.gas for SPH mass-weighted projection
data.gas.mass_weighted_B = data.gas.masses * B_mag_uG

# 4. Generate projections
print("Generating projections (256x256)...")
mass_map = project_gas(data, resolution=256, project="masses", region=region)
mass_b_map = project_gas(data, resolution=256, project="mass_weighted_B", region=region)

# Line-of-sight mass-weighted average: <|B|> = int(rho * |B| dz) / int(rho dz)
mass_safe = np.maximum(mass_map.value, 1e-30)
mean_B_proj_uG = mass_b_map.value / mass_safe

# 5. Plotting
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
extent = [
    -region_width.value / 2.0, region_width.value / 2.0,
    -region_width.value / 2.0, region_width.value / 2.0,
]

# Panel 1: Surface Density
mass_map.convert_to_units(unyt.Msun / (unyt.kpc**2))
im0 = axes[0].imshow(
    mass_map.value,
    norm=colors.LogNorm(vmin=1e6, vmax=2e8),
    extent=extent,
    cmap="viridis",
    origin="lower",
)
fig.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.04, label=r"$\Sigma_{\mathrm{gas}}\;[\mathrm{M_\odot\,kpc^{-2}}]$")
axes[0].set_xlabel("$x$ [kpc]")
axes[0].set_ylabel("$y$ [kpc]")
axes[0].set_title(f"Gas Surface Density ($t = {time_gyr:.2f}$ Gyr)")

# Panel 2: Projected Magnetic Field Strength |B|
b_pos = mean_B_proj_uG[mean_B_proj_uG > 0]
vmin = np.percentile(b_pos, 1) if len(b_pos) > 0 else 1.0
vmax = np.percentile(b_pos, 99) if len(b_pos) > 0 else 50.0

im1 = axes[1].imshow(
    mean_B_proj_uG,
    norm=colors.LogNorm(vmin=vmin, vmax=vmax),
    extent=extent,
    cmap="inferno",
    origin="lower",
)
fig.colorbar(im1, ax=axes[1], fraction=0.046, pad=0.04, label=r"Projected $\langle |B| \rangle\;[\mu\mathrm{G}]$")
axes[1].set_xlabel("$x$ [kpc]")
axes[1].set_ylabel("$y$ [kpc]")
axes[1].set_title(f"Magnetic Field Structure ($t = {time_gyr:.2f}$ Gyr)")

plt.tight_layout()
plt.savefig("mhd_projected_maps_final.png", dpi=200)