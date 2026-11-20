################################################################################
# Copyright (c) 2022 Patrick Hirling (patrick.hirling@epfl.ch)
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
################################################################################

import itertools
import argparse
import numpy as np
import swiftsimio as sw
import unyt

parser = argparse.ArgumentParser(
    description="Generate 8 particles at the corners of a cube, at rest"
)
parser.add_argument(
    "-M", type=float, default=1.0e-10, help="Total mass (in 10^10 solar masses)"
)
parser.add_argument("-L", type=float, default=1.0, help="Cube side length (in kpc)")
parser.add_argument("-boxsize", type=float, default=4.0, help="Box Size of simulation")
args = parser.parse_args()

fname = "cube.hdf5"
N = 8
M = args.M

# Corners of the cube [-L/2, L/2]^3, centered on the origin
X = 0.5 * args.L * np.array(list(itertools.product([-1.0, 1.0], repeat=3)))
V = np.zeros((N, 3))
m = M / N * np.ones(N)

galactic_units = unyt.UnitSystem(
    "galactic",
    unyt.kpc,
    unyt.unyt_quantity(1e10, units=unyt.Solar_Mass),
    unyt.unyt_quantity(1.0, units=unyt.s * unyt.Mpc / unyt.km).to(unyt.Gyr),
)
boxsize = sw.cosmo_array(
    [args.boxsize, args.boxsize, args.boxsize],
    unyt.kpc,
    comoving=True,
    scale_factor=1,
    scale_exponent=1,
)
wrt = sw.Writer(unit_system=galactic_units, boxsize=boxsize)
wrt.dark_matter.coordinates = sw.cosmo_array(
    X,
    unyt.kpc,
    comoving=True,
    scale_factor=1,
    scale_exponent=1,
)
wrt.dark_matter.velocities = sw.cosmo_array(
    V,
    unyt.km / unyt.s,
    comoving=True,
    scale_factor=1,
    scale_exponent=0,
)
wrt.dark_matter.masses = sw.cosmo_array(
    m * 1e10,
    unyt.msun,
    comoving=True,
    scale_factor=1,
    scale_exponent=0,
)
wrt.dark_matter.particle_ids = sw.cosmo_array(
    1 + np.arange(N),
    unyt.dimensionless,
    comoving=True,
    scale_factor=1,
    scale_exponent=0,
)
wrt.write(fname)
print("Wrote " + fname)
