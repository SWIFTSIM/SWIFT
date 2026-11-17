import glob
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
from swiftsimio.visualisation.projection import project_gas
import unyt

# 1. Load latest snapshot
folder = "snapshots_bh_mhd"
snap_path = sorted(glob.glob(f"{folder}/cluster_*.hdf5"))[32]
print(f"Loading {snap_path}...")
data = load(snap_path)

time_gyr = float(data.metadata.time.to(unyt.Gyr).value)
center = data.metadata.boxsize / 2.0

# 2. Field of view: [-20, 20] kpc (40 kpc box) with a thin +-5 kpc line-of-sight slab
# (Change half_w to 15.0 or 30.0 if you want to zoom in or out slightly)
half_w = 20.0 * unyt.kpc
slab_half_depth = 5.0 * unyt.kpc
region_slab = [
    center[0] - half_w, center[0] + half_w,
    center[1] - half_w, center[1] + half_w,
    center[2] - slab_half_depth, center[2] + slab_half_depth,
]

# 3. Native unyt conversion to microGauss
B_uG = data.gas.magnetic_flux_densities.to(unyt.tesla).to(unyt.microgauss).value

# Attach the 3 physical components (Bx, By, Bz) for mass-weighted projection
data.gas.mw_Bx = data.gas.masses * B_uG[:, 0]
data.gas.mw_By = data.gas.masses * B_uG[:, 1]
data.gas.mw_Bz = data.gas.masses * B_uG[:, 2]

res = 512

# --- A. Project in Top-Down XY Plane (for the Turbulent Field Lines panel) ---
xy_kwargs = dict(resolution=res, region=region_slab, periodic=False)

mass_xy = project_gas(data, project="masses", **xy_kwargs).value.T
mass_xy_safe = np.maximum(mass_xy, 1e-30)

Bx_xy = project_gas(data, project="mw_Bx", **xy_kwargs).value.T / mass_xy_safe
By_xy = project_gas(data, project="mw_By", **xy_kwargs).value.T / mass_xy_safe
Bz_xy = project_gas(data, project="mw_Bz", **xy_kwargs).value.T / mass_xy_safe

# Combine the 3 separate XY component images to get the total XY image
B_tot_xy = np.sqrt(Bx_xy**2 + By_xy**2 + Bz_xy**2)

# --- B. Project in Rotated XZ Plane (for the Hourglass panel + 3 Component panels) ---
# Row 0 = Horizontal (X), Row 1 = Vertical (Z), Row 2 = Line-of-Sight (-Y)
rot_xz = np.array([
    [1.0,  0.0, 0.0],
    [0.0,  0.0, 1.0],
    [0.0, -1.0, 0.0],
])

xz_kwargs = dict(
    resolution=res,
    region=region_slab,
    rotation_center=center,
    rotation_matrix=rot_xz,
    periodic=False,
)

mass_xz = project_gas(data, project="masses", **xz_kwargs).value.T
mass_xz_safe = np.maximum(mass_xz, 1e-30)

Bx_xz = project_gas(data, project="mw_Bx", **xz_kwargs).value.T / mass_xz_safe
By_xz = project_gas(data, project="mw_By", **xz_kwargs).value.T / mass_xz_safe
Bz_xz = project_gas(data, project="mw_Bz", **xz_kwargs).value.T / mass_xz_safe

# Combine the 3 separate XZ component images to get the total XZ image
B_tot_xz = np.sqrt(Bx_xz**2 + By_xz**2 + Bz_xz**2)

# 4. Plot:
fig = plt.figure(figsize=(16, 10.5))
gs = fig.add_gridspec(2, 6, height_ratios=[1.15, 1.0])

extent = [-half_w.value, half_w.value, -half_w.value, half_w.value]
grid_1d = np.linspace(-half_w.value, half_w.value, res)
U_grid, V_grid = np.meshgrid(grid_1d, grid_1d)

# Shared colorbar range for the two top total-|B| panels
all_pos_b = np.concatenate([B_tot_xy[B_tot_xy > 0], B_tot_xz[B_tot_xz > 0]])
vmin_tot = np.percentile(all_pos_b, 5)
vmax_tot = np.percentile(all_pos_b, 99.5)

# --- TOP-LEFT: Turbulent Field Lines (XY Plane) ---
ax_turb = fig.add_subplot(gs[0, 0:3])
im_turb = ax_turb.imshow(
    B_tot_xy,
    norm=colors.LogNorm(vmin=vmin_tot, vmax=vmax_tot),
    extent=extent,
    cmap="inferno",
    origin="lower",
)
ax_turb.streamplot(
    U_grid, V_grid, Bx_xy, By_xy,
    color="white", linewidth=0.8, density=1.4, arrowsize=1.0,
)
fig.colorbar(im_turb, ax=ax_turb, fraction=0.046, pad=0.04, label=r"Combined $|\langle \mathbf{B} \rangle|\;[\mu\mathrm{G}]$")
ax_turb.set_title("XY Plane (Top-Down) - Time: {:.1f} Gyr".format(time_gyr), fontsize=12, fontweight="bold")
ax_turb.set_xlabel("$x$ [kpc]")
ax_turb.set_ylabel("$y$ [kpc]")

# --- TOP-RIGHT: Hourglass Shape (XZ Plane, Z-axis vertical) ---
ax_hour = fig.add_subplot(gs[0, 3:6])
im_hour = ax_hour.imshow(
    B_tot_xz,
    norm=colors.LogNorm(vmin=vmin_tot, vmax=vmax_tot),
    extent=extent,
    cmap="inferno",
    origin="lower",
)
ax_hour.streamplot(
    U_grid, V_grid, Bx_xz, Bz_xz,
    color="white", linewidth=0.8, density=1.4, arrowsize=1.0,
)
fig.colorbar(im_hour, ax=ax_hour, fraction=0.046, pad=0.04, label=r"Combined $|\langle \mathbf{B} \rangle|\;[\mu\mathrm{G}]$")
ax_hour.set_title("XZ Plane (Side-On) - Time: {:.1f} Gyr".format(time_gyr), fontsize=12, fontweight="bold")
ax_hour.set_xlabel("$x$ [kpc]")
ax_hour.set_ylabel("$z$ [kpc]")

# --- BOTTOM ROW: Separate Bx, By, Bz Component Maps ---
comp_panels = [
    (gs[1, 0:2], Bx_xz, r"$\langle B_x \rangle$ Component"),
    (gs[1, 2:4], By_xz, r"$\langle B_y \rangle$ Component"),
    (gs[1, 4:6], Bz_xz, r"$\langle B_z \rangle$ Component"),
]

for sub_spec, comp_map, title in comp_panels:
    ax = fig.add_subplot(sub_spec)
    vlim = max(np.percentile(np.abs(comp_map), 99.0), 1e-4)
    im = ax.imshow(
        comp_map,
        extent=extent,
        cmap="RdBu_r",
        origin="lower",
        vmin=-vlim,
        vmax=vlim,
    )
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label=r"$\langle B_i \rangle\;[\mu\mathrm{G}]$")
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.set_xlabel("$x$ [kpc]")
    ax.set_ylabel("$z$ [kpc]")

plt.tight_layout()
plt.savefig("mhd_b_fields.png", dpi=200)
print("mhd_b_fields.png successfully!")