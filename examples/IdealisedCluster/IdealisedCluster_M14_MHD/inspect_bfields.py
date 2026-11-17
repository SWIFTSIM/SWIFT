import glob
import os
import h5py
import numpy as np

# ==========================================
# CONFIGURATION
# ==========================================
folders = ["snapshots_mhd"]

# Set to True to print every single snapshot over time.
# Set to False to print only the latest snapshot per folder.
TRACK_ALL = True
# ==========================================

print(
    f"{'Directory':<22} | {'Snapshot':<18} | {'Time':<7} | {'Mean |B|':<12} | {'Max |B|':<12} | {'Min |B|':<12}"
)
print("-" * 96)

for folder in folders:
    snapshot_files = sorted(glob.glob(os.path.join(folder, "cluster_*.hdf5")))

    # Select snapshots to display
    snaps_to_process = snapshot_files if TRACK_ALL else [snapshot_files[-1]]

    for snapshot_file in snaps_to_process:
        try:
            with h5py.File(snapshot_file, "r") as f:
                # Extract scalar float from numpy array
                time = float(f["/Header"].attrs["Time"][0])

                if "MagneticFluxDensities" in f["/PartType0"]:
                    B_field = f["/PartType0/MagneticFluxDensities"][:]
                    B_magnitude = np.linalg.norm(B_field, axis=1)

                    mean_B = float(np.mean(B_magnitude))
                    max_B = float(np.max(B_magnitude))
                    min_B = float(np.min(B_magnitude))
                    mag_B = np.linalg.norm(B_field, axis=1)


                    print(
                        f"{folder:<22} | {os.path.basename(snapshot_file):<18} | {time:<7.4f} | "
                        f"{mean_B:<12.4e} | {max_B:<12.4e} | {min_B:<12.4e}"
                    )
                else:
                    print(
                        f"{folder:<22} | {os.path.basename(snapshot_file):<18} | {time:<7.4f} | "
                        f"{'No B-field':<12} | {'--':<12} | {'--':<12}"
                    )
        except Exception as e:
            print(f"{folder:<22} | Error reading {os.path.basename(snapshot_file)}: {e}")

    # Visual separator between folders when tracking all snapshots
    if TRACK_ALL:
        print("-" * 96)