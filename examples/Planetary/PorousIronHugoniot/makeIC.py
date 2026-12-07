###############################################################################
# This file is part of SWIFT.
# Copyright (c) 2025 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
#               2025 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
##############################################################################
"""Planar impact of a non-porous iron flyer into a porous iron target.

Usage: python3 makeIC.py <case> <v_imp (m/s)> [N_yz_target]

Equal-mass lattices: the target spacing is alpha_0^(1/3) times the flyer
spacing, with both lattices tiling the same periodic y-z box. The default
numbers of target particles across the box are chosen so that the flyer
spacing is isotropic to within 1%; a larger N_yz_target refines the spacing
with the same physical lengths. Writes
<case>_<v_imp>.hdf5 and prints the end time: shortly before the release wave
from the back of the flyer reaches the target, from the semi-analytic
impedance match.
"""

import sys

import h5py
import numpy as np

import hugoniot

case = sys.argv[1]
v_imp = float(sys.argv[2])
fileOutputName = f"{case}_{sys.argv[2]}.hdf5"

dx_0 = 1.5e-4  # Default target particle spacing (m)
N_target_0 = 300  # Number of target layers at the default spacing
L_gap = 20 * dx_0  # Empty length either side (m)
mat_id = 1000  # Til_custom_0

til, ea = hugoniot.load_case(case)
alpha_0 = ea.alpha_0
rho_flyer = til.rho_0
rho_target = til.rho_0 / alpha_0

# Default numbers of target particles in the y and z directions
N_yz_target_0 = {4.0: 12, 1.82: 18, 1.35: 19}[alpha_0]
N_yz_target = int(sys.argv[3]) if len(sys.argv) > 3 else N_yz_target_0

# Spacings, for equal masses and exact bulk densities
box_yz = N_yz_target_0 * dx_0
dx_target = box_yz / N_yz_target
N_yz_flyer = round(N_yz_target * alpha_0 ** (1 / 3))
dyz_flyer = box_yz / N_yz_flyer
m_part = rho_target * dx_target**3
dx_flyer = m_part / (rho_flyer * dyz_flyer**2)

# Flyer half as thick as the target
N_target = round(N_target_0 * dx_0 / dx_target)
L_target = N_target * dx_target
N_flyer = round(0.5 * L_target / dx_flyer)
L_flyer = N_flyer * dx_flyer


def lattice(N_x, dx, N_yz, x_0):
    x = x_0 + (np.arange(N_x) + 0.5) * dx
    yz = (np.arange(N_yz) + 0.5) * box_yz / N_yz
    gx, gy, gz = np.meshgrid(x, yz, yz, indexing="ij")
    return np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])


pos_flyer = lattice(N_flyer, dx_flyer, N_yz_flyer, L_gap)
pos_target = lattice(N_target, dx_target, N_yz_target, L_gap + L_flyer)
pos = np.append(pos_flyer, pos_target, axis=0)
numPart = len(pos)
is_flyer = np.arange(numPart) < len(pos_flyer)

rho = np.where(is_flyer, rho_flyer, rho_target)
m = np.full(numPart, m_part)
h = 1.487 * np.cbrt(m / rho)
u = np.zeros(numPart)
vel = np.zeros((numPart, 3))
vel[is_flyer, 0] = v_imp
ids = np.arange(1, numPart + 1)
mat = np.full(numPart, mat_id)
distension = np.where(is_flyer, 1.0, alpha_0)

# End time
target, flyer = hugoniot.impact(v_imp, til, ea)
t_release = L_flyer / flyer["U_s"] + L_flyer * til.rho_0 / (
    flyer["rho"] * hugoniot.release_speed(flyer, til)
)
t_end = min(0.9 * t_release, 0.8 * L_target / target["U_s"])
elastic = hugoniot.elastic_limit(til, ea)
if elastic is not None:
    t_end = min(t_end, 0.9 * 2 * L_target / (elastic["U_s"] + target["U_s"]))

with h5py.File(fileOutputName, "w") as fileOutput:
    grp = fileOutput.create_group("Header")
    grp.attrs["BoxSize"] = [L_flyer + L_target + 2 * L_gap, box_yz, box_yz]
    grp.attrs["NumPart_Total"] = [numPart, 0, 0, 0, 0, 0]
    grp.attrs["NumPart_Total_HighWord"] = [0, 0, 0, 0, 0, 0]
    grp.attrs["NumPart_ThisFile"] = [numPart, 0, 0, 0, 0, 0]
    grp.attrs["Time"] = 0.0
    grp.attrs["NumFilesPerSnapshot"] = 1
    grp.attrs["MassTable"] = [0.0] * 6
    grp.attrs["Flag_Entropy_ICs"] = [0] * 6
    grp.attrs["Dimension"] = 3

    grp = fileOutput.create_group("Units")
    grp.attrs["Unit length in cgs (U_L)"] = 100.0
    grp.attrs["Unit mass in cgs (U_M)"] = 1000.0
    grp.attrs["Unit time in cgs (U_t)"] = 1.0
    grp.attrs["Unit current in cgs (U_I)"] = 1.0
    grp.attrs["Unit temperature in cgs (U_T)"] = 1.0

    grp = fileOutput.create_group("PartType0")
    grp.create_dataset("Coordinates", data=pos, dtype="d")
    grp.create_dataset("Velocities", data=vel, dtype="f")
    grp.create_dataset("Masses", data=m.reshape(-1, 1), dtype="f")
    grp.create_dataset("Density", data=rho.reshape(-1, 1), dtype="f")
    grp.create_dataset("SmoothingLength", data=h.reshape(-1, 1), dtype="f")
    grp.create_dataset("InternalEnergy", data=u.reshape(-1, 1), dtype="f")
    grp.create_dataset("ParticleIDs", data=ids.reshape(-1, 1), dtype="i")
    grp.create_dataset("MaterialIDs", data=mat.reshape(-1, 1), dtype="i")
    grp.create_dataset("Distension", data=distension.reshape(-1, 1), dtype="f")

print(f"{t_end:.6e}")
