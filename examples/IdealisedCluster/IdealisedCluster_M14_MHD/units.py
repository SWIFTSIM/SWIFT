import numpy as np
import unyt
from swiftsimio import load
import glob

data = load('snapshots_mhd/cluster_0059.hdf5')
B = data.gas.magnetic_flux_densities.to(unyt.tesla).to(unyt.microgauss)
B_mag = np.linalg.norm(B, axis=1)
B_max = B_mag.max()
print(f"Magnetic field strength: {B_mag.mean()} ± {B_mag.std()}")
print(f"Maximum magnetic field strength: {B_max}")

# B_mag = B_mag.to(unyt.tesla)
# B_mag = B_mag.to(unyt.microgauss)
# print(f"Magnetic field strength: {B_mag.mean()} ± {B_mag.std()}")