import glob
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
from swiftsimio.visualisation.projection import project_gas
import unyt

folder = "snapshots_bh_mhd"
snaps = sorted(glob.glob(f"{folder}/cluster_*.hdf5"))

idx_early = max(1, len(snaps) // 6)
idx_mid = max(2, len(snaps) // 2)
selected_snaps = [snaps[idx_early], snaps[idx_mid], snaps[-1]]

# Rotation matrix to view the XZ plane
rot_xz = np.array([
    [1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.0, -1.0, 0.0],
])

half_w = 40.0 * unyt.kpc
slab_depth = 5.0 * unyt.kpc
res = 512
extent = [-half_w.value, half_w.value, -half_w.value, half_w.value]

fig, axes = plt.subplots(2, 3, figsize=(16, 9.5))

for col, snap_path in enumerate(selected_snaps):
  data = load(snap_path)
  t_gyr = float(data.metadata.time.to(unyt.Gyr).value)
  center = data.metadata.boxsize / 2.0

  region_slab = [
      center[0] - half_w,
      center[0] + half_w,
      center[1] - half_w,
      center[1] + half_w,
      center[2] - slab_depth,
      center[2] + slab_depth,
  ]

  # Mass-weighted temperature for projection
  data.gas.mw_T = data.gas.masses * data.gas.temperatures

  kwargs = dict(
      resolution=res,
      region=region_slab,
      rotation_center=center,
      rotation_matrix=rot_xz,
      periodic=False,
  )

  mass_map = project_gas(data, project="masses", **kwargs)
  mass_T_map = project_gas(data, project="mw_T", **kwargs)

  mass_map.convert_to_units(unyt.Msun / (unyt.kpc**2))
  T_map = (mass_T_map / mass_map).to(unyt.K).value.T
  rho_map = mass_map.value.T

  # Top Row: Gas Surface Density
  ax_rho = axes[0, col]
  pos_rho = rho_map[rho_map > 0]
  im_rho = ax_rho.imshow(
      rho_map,
      norm=colors.LogNorm(
          vmin=np.percentile(pos_rho, 2), vmax=np.percentile(pos_rho, 99.5)
      ),
      extent=extent,
      cmap="viridis",
      origin="lower",
  )
  fig.colorbar(
      im_rho,
      ax=ax_rho,
      fraction=0.046,
      pad=0.04,
      label=r"$\Sigma_{\mathrm{gas}}\;[\mathrm{M_\odot\,kpc^{-2}}]$",
  )
  ax_rho.set_title(f"XZ Density ($t = {t_gyr:.2f}$ Gyr)")
  ax_rho.set_xlabel("$x$ [kpc]")
  ax_rho.set_ylabel("$z$ [kpc]")

  # Bottom Row: Projected Gas Temperature
  ax_T = axes[1, col]
  pos_T = T_map[T_map > 0]
  im_T = ax_T.imshow(
      T_map,
      norm=colors.LogNorm(
          vmin=np.percentile(pos_T, 1), vmax=np.percentile(pos_T, 99.5)
      ),
      extent=extent,
      cmap="magma",
      origin="lower",
  )
  fig.colorbar(
      im_T,
      ax=ax_T,
      fraction=0.046,
      pad=0.04,
      label=r"Projected $T\;[\mathrm{K}]$",
  )
  ax_T.set_title(f"XZ Temperature ($t = {t_gyr:.2f}$ Gyr)")
  ax_T.set_xlabel("$x$ [kpc]")
  ax_T.set_ylabel("$z$ [kpc]")

plt.suptitle(
    f"Gas Density & Temperature Evolution ({folder}, Side-On XZ Slice)",
    fontsize=14,
    fontweight="bold",
)
plt.tight_layout()
out_name = f"density_temp_evolution_{folder}.png"
plt.savefig(out_name, dpi=200, bbox_inches="tight")
print(f"Saved {out_name} successfully!")