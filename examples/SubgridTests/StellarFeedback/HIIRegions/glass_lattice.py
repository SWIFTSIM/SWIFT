"""Glass particle positions for the HII region examples.

A glass is a periodic, pre-relaxed particle arrangement. Placing the gas on it
makes the SPH density at the start equal the mean density of the box, which a
random placement does not (it reads about 1.4 times too high).
"""

import h5py
import numpy as np


def read_glass(path):
    """Return the positions of a periodic glass cube, wrapped to [0, 1)^3, and its side count.

    @param path Glass file, as fetched by getGlass.sh (a unit box of n^3 particles).
    """
    with h5py.File(path, "r") as f:
        box = float(f["/Header"].attrs["BoxSize"][0])
        pos = f["/PartType0/Coordinates"][:, :]
    n_side = int(round(len(pos) ** (1.0 / 3.0)))
    if n_side**3 != len(pos):
        raise ValueError(f"{path} does not hold a cube number of particles")
    return (pos / box) % 1.0, n_side


def tile_glass(pos, n_side, tiles):
    """Repeat a periodic glass `tiles` times along each axis, in the unit cube [0, 1)^3.

    @param pos Glass positions in [0, 1)^3.
    @param n_side Particles per side of the glass.
    @param tiles Repeats per axis.
    """
    shifts = np.stack(
        np.meshgrid(*[np.arange(tiles)] * 3, indexing="ij"), axis=-1
    ).reshape(-1, 3)
    return ((pos[None, :, :] + shifts[:, None, :]) / tiles).reshape(-1, 3)


def glass_for_target(path, n_target):
    """Return unit-cube positions of the tiled glass whose particle number is closest to n_target.

    A glass holds n^3 particles, so the number is a cube of (tiles * n). The caller
    sets the particle mass from the number returned.

    @param path Glass file.
    @param n_target Wanted number of particles in the unit cube.
    """
    pos, n_side = read_glass(path)
    tiles = max(1, int(round(n_target ** (1.0 / 3.0) / n_side)))
    return tile_glass(pos, n_side, tiles), tiles


def glass_sphere(path, radius, particle_mass, density):
    """Return glass positions inside a sphere of the given radius, centred on the origin.

    The glass spacing is set so that one particle of `particle_mass` fills a volume
    of mass / density, which gives the sphere that density. A cube of whole glass
    tiles is scaled to that spacing, centred, and cut to the sphere.

    @param path Glass file.
    @param radius Sphere radius, in code length units.
    @param particle_mass Particle mass, in code mass units.
    @param density Mass density of the sphere, in code units.
    """
    glass_unit, glass_side = read_glass(path)
    spacing = (particle_mass / density) ** (1.0 / 3.0)
    tiles = int(np.ceil(2.0 * radius / (glass_side * spacing)))
    cube_side = tiles * glass_side * spacing
    cand = (tile_glass(glass_unit, glass_side, tiles) - 0.5) * cube_side
    return cand[np.sum(cand**2, axis=1) <= radius**2]
