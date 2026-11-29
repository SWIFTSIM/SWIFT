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
"""
Generate plot of the 3D solid--solid interface.
"""

import h5py
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt


def load_snapshot(snap):
    # Load snapshot
    with h5py.File(f"solid_solid_{snap:04d}.hdf5", "r") as f:
        coords = f["/PartType0/Coordinates"][:]
        rho = f["/PartType0/Densities"][:]
        m = f["/PartType0/Masses"][:]
        mat = f["/PartType0/MaterialIDs"][:]
        ids = f["/PartType0/ParticleIDs"][:]
    return coords, rho, m, mat, ids


def slice_data(coords, rho, m, mat, ids):
    # Extract a central slice in z for 2D visualisation
    z = coords[:, 2]
    z_mid = 0.5 * (z.min() + z.max())
    dz = 0.2 * (z.max() - z.min())
    mask = np.abs(z - z_mid) < 0.5 * dz
    return (
        coords[mask],
        rho[mask],
        m[mask],
        mat[mask],
        ids[mask],
    )


def plot(ax, coords, x_init, is_outer, rho, m, boxsize, cmap, norm):
    # Scatter plot of a 2D slice with particle-size scaling

    x = coords[:, 0]
    y = coords[:, 1]
    size = 5e4 * (m / rho) ** (2 / 3) / boxsize**2

    # Periodic copies in x, so particles crossing the edges are drawn on both
    x = np.concatenate([x - boxsize, x, x + boxsize])
    y = np.tile(y, 3)
    x_init = np.tile(x_init, 3)
    is_outer = np.tile(is_outer, 3)
    size = np.tile(size, 3)

    # Squares for the outer band and circles for the central band, with the
    # squares scaled by pi / 4 to have the same area as the circles
    markers = [(is_outer, "s", np.pi / 4), (~is_outer, "o", 1)]
    for mask, marker, size_factor in markers:
        scatter = ax.scatter(
            x[mask],
            y[mask],
            c=x_init[mask],
            cmap=cmap,
            norm=norm,
            s=size_factor * size[mask],
            marker=marker,
            edgecolors="none",
        )

    ax.set_xlim(0, boxsize)
    ax.set_ylim(0, boxsize)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])

    return scatter


def main():

    # Snapshots to plot (time evolution sequence)
    snaps = [0, 16, 32]
    times = ["0", "16", "32"]

    # Box size, and initial x positions indexed by particle ID
    with h5py.File("solid_solid_0000.hdf5", "r") as f:
        boxsize = f["/Header"].attrs["BoxSize"][0]
    coords, _, _, _, ids = load_snapshot(0)
    x_init_from_id = np.zeros(ids.max() + 1)
    x_init_from_id[ids] = coords[:, 0]

    # Particles in the outer band, indexed by particle ID
    y = coords[:, 1]
    is_outer_from_id = np.zeros(ids.max() + 1, dtype=bool)
    is_outer_from_id[ids] = (y < 0.25 * boxsize) | (y > 0.75 * boxsize)

    # Reference particles in the outer layers, furthest from the interfaces
    is_ref_from_id = np.zeros(ids.max() + 1, dtype=bool)
    is_ref_from_id[ids] = (y < 0.125 * boxsize) | (y > 0.875 * boxsize)

    # Colormap and normalization for the initial x positions
    cmap = plt.get_cmap("viridis")
    norm = mpl.colors.Normalize(vmin=0, vmax=boxsize)

    # Create panel layout
    fig, axs = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True)

    scatter_last = None

    for ax, snap, t in zip(axs, snaps, times):

        # Load and slice snapshot data
        coords, rho, m, mat, ids = load_snapshot(snap)

        # Shift x so that the outer layers stay at their initial positions on
        # average
        dx = coords[:, 0] - x_init_from_id[ids]
        dx -= boxsize * np.round(dx / boxsize)
        coords[:, 0] = np.mod(coords[:, 0] - dx[is_ref_from_id[ids]].mean(), boxsize)

        coords, rho, m, mat, ids = slice_data(coords, rho, m, mat, ids)

        # Plot slice
        scatter = plot(
            ax,
            coords,
            x_init_from_id[ids],
            is_outer_from_id[ids],
            rho,
            m,
            boxsize,
            cmap,
            norm,
        )

        # Annotate time
        ax.text(
            0.5,
            -0.1,
            rf"$t = {t}\,t_{{\rm slip}}$",
            ha="center",
            transform=ax.transAxes,
            fontsize=14,
        )

        # Store last scatter for cbar
        scatter_last = scatter

    # Shared cbar across all panels, matching the height of the last panel
    cax = axs[-1].inset_axes([1.04, 0, 0.05, 1])
    cbar = fig.colorbar(scatter_last, cax=cax)
    cbar.set_label(r"Initial $x$")
    cbar.set_ticks(np.linspace(0, boxsize, 5))

    # Save figure
    plt.savefig("solid_solid.png", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()