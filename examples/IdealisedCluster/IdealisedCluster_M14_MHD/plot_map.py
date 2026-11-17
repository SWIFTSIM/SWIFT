import matplotlib.pyplot as plt
from swiftsimio import load
from swiftsimio.visualisation.projection import project_gas
import unyt
import glob

# Automatically find the latest snapshot
snapshots = sorted(glob.glob("cluster_*.hdf5"))
snap_file = snapshots[-1]
print(f"Loading {snap_file}...")
data = load(snap_file)

# Focus on central 500 kpc
boxsize = data.metadata.boxsize
center = boxsize / 2.0
region_width = 500.0 * unyt.kpc

region = [
    center[0] - region_width / 2.0,
    center[0] + region_width / 2.0,
    center[1] - region_width / 2.0,
    center[1] + region_width / 2.0,
    center[2] - region_width / 2.0,
    center[2] + region_width / 2.0,
]

print("Generating SPH surface density projection...")
mass_map = project_gas(data, resolution=512, project="masses", region=region)
mass_map.convert_to_units(unyt.Msun / (unyt.kpc**2))

fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(
    mass_map.value,
    norm=plt.matplotlib.colors.LogNorm(vmin=1e5, vmax=1e9),
    extent=[
        -region_width.value / 2.0,
        region_width.value / 2.0,
        -region_width.value / 2.0,
        region_width.value / 2.0,
    ],
    cmap="magma",
    origin="lower",
)
cbar = fig.colorbar(im, ax=ax, label=r"Gas Surface Density [$\mathrm{M_\odot\,kpc^{-2}}$]")
ax.set_xlabel(r"$x$ [kpc]")
ax.set_ylabel(r"$y$ [kpc]")
ax.set_title(f"Cluster M14 Gas Surface Density ($t = {data.metadata.time:.2f}$)")

plt.tight_layout()
plt.savefig("cluster_density_map.png", dpi=200)
print("Saved cluster_density_map.png successfully!")
