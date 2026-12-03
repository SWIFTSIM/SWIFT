"""
Rescale the particle masses of initial conditions to a decaying dark matter
cosmology.

The particle masses in the initial conditions must add up to the dark matter
density at the start of the simulation, Omega_cdm + Omega_dcdm(a_begin), plus
Omega_b in a run without hydrodynamics, times the critical density. Initial
conditions generated for a standard cosmology with the same present-day
matter density therefore have to be rescaled, since part of the dark matter
has already decayed by a_begin.

Usage: python3 rescale_ic_masses.py <input ICs> <parameter file> <output ICs>

The particles are assumed to be dark matter only (PartType1), with the
cosmology of the initial conditions given by the Gadget-style header
attributes Omega0 (matter) and HubbleParam.
"""

import sys
import shutil
import h5py
import numpy as np
from dcdm_cosmology import DecayingDMCosmology, read_cosmology_parameters

if len(sys.argv) != 4:
    print(__doc__)
    sys.exit(1)

ic_in, param_file, ic_out = sys.argv[1:4]

cosmo = DecayingDMCosmology(read_cosmology_parameters(param_file))

with h5py.File(ic_in, "r") as f:
    Omega_m_ic = float(f["Header"].attrs["Omega0"])
    num_part = f["Header"].attrs["NumPart_Total"]
if num_part[0] > 0 or num_part[2:].sum() > 0:
    raise ValueError("Only dark-matter-only initial conditions are supported")

# Target density represented by the particles (baryons included: no hydro)
Omega_target = cosmo.particle_density(cosmo.a_begin, baryons_in_dm=True)
factor = Omega_target / Omega_m_ic

print(f"Initial conditions:  Omega_m = {Omega_m_ic:.6f}")
print(f"Decaying DM run:     Omega_dcdm_ini = {cosmo.Omega_dcdm_ini:.6f}")
print(
    f"                     Omega_cdm + Omega_dcdm(a_begin) + Omega_b = "
    f"{Omega_target:.6f} at a_begin = {cosmo.a_begin}"
)
print(f"Rescaling the particle masses by {factor:.8f}")

shutil.copyfile(ic_in, ic_out)
with h5py.File(ic_out, "r+") as f:
    masses = f["PartType1/Masses"][:] * factor
    f["PartType1/Masses"][:] = masses
    table = f["Header"].attrs["MassTable"]
    table[1] *= factor
    f["Header"].attrs["MassTable"] = table
    f["Header"].attrs["Omega0"] = Omega_target
print(f"Written {ic_out}")
