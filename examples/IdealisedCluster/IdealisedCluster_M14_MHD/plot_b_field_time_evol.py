import glob
import os
import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
import unyt

folder = "snapshots_bh_mhd"
snaps = sorted(glob.glob(os.path.join(folder, "cluster_*.hdf5")))
if not snaps:
    raise FileNotFoundError(f"No snapshots found in {folder}!")

times_gyr = []
b_max_list = []
b_core_mean_list = []
b_global_mean_list = []
b_global_std_list = []

for s in snaps:
    data = load(s)
    t_gyr = float(data.metadata.time.to(unyt.Gyr).value)
    B = data.gas.magnetic_flux_densities.to(unyt.tesla).to(unyt.microgauss)
    B_mag = np.linalg.norm(B.value, axis=1)
        
    times_gyr.append(t_gyr)
    b_max_list.append(np.max(B_mag))
    b_global_mean_list.append(np.mean(B_mag))
    b_global_std_list.append(np.std(B_mag))

times_gyr = np.array(times_gyr)
b_max_list = np.array(b_max_list)
b_global_mean_list = np.array(b_global_mean_list)
b_global_std_list = np.array(b_global_std_list)

# Plotting
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)

# Top Panel: Maximum |B| and Core Mean |B| (shows amplification in the cooling core)
ax1.plot(times_gyr, b_max_list, color="crimson", lw=2.2, label=r"Peak $\max(|B|)$")
ax1.set_ylabel(r"Magnetic Field Strength $[\mu\mathrm{G}]$")
ax1.set_title("Magnetic Field Amplification Over Time")
ax1.grid(True, ls=":", alpha=0.6)
ax1.legend(loc="upper left")

# Bottom Panel: Global Mean |B| with 1-sigma spread
ax2.plot(times_gyr, b_global_mean_list, color="navy", lw=2.0, label=r"Global Mean $\langle |B| \rangle$")
ax2.fill_between(
    times_gyr,
    b_global_mean_list - b_global_std_list,
    b_global_mean_list + b_global_std_list,
    color="navy",
    alpha=0.15,
    label=r"$\pm 1\sigma$ standard deviation",
)
ax2.set_xlabel("Simulation Time [Gyr]")
ax2.set_ylabel(r"Global $\langle |B| \rangle\;[\mu\mathrm{G}]$")
ax2.grid(True, ls=":", alpha=0.6)
ax2.legend(loc="upper left")

plt.tight_layout()
plt.savefig("bfield_time_evolution.png", dpi=200)