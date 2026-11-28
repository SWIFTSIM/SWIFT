################################################################################
# This file is part of SWIFT.
# Copyright (c) 2026 Darwin Roduit (darwin.roduit@epfl.ch)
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
"""Generate the ICs of the zoom homogeneous box (see README)."""

import argparse
import sys

import h5py
import numpy as np

# Constants in cgs
M_PROTON = 1.67262192369e-24
G_NEWTON = 6.67430e-8
MSUN = 1.988409870698051e33
KPC = 3.0856775814913673e21
MPC = 1e3 * KPC
PC = 1e-3 * KPC

# Internal units: 1e10 Msun, 1 kpc, 1 km/s
UNIT_MASS = 1e10 * MSUN
UNIT_LENGTH = KPC
UNIT_VELOCITY = 1e5
UNIT_TIME = UNIT_LENGTH / UNIT_VELOCITY

# Wendland C2 kernel and space_stretch (src/space.h)
ETA_RESOLUTION = 1.2348
KERNEL_GAMMA = 1.936492
SPACE_STRETCH = 1.1
GAS_GAMMA = 5.0 / 3.0

# Gravity defaults (src/gravity_properties.h)
A_SMOOTH = 1.25
R_CUT_MAX = 4.5

# Limits of zoom_region_init() (src/zoom_region/zoom_init.c)
ZOOM_REGIONS_ERROR = 64
ZOOM_REGIONS_WARNING = 16

# Smallest zoom region / (region_pad_factor E) accepted without a warning
REGRID_MARGIN = 1.1

# Cosmological runs take --lJ in units of the gas box of this level
JEANS_REFERENCE_LEVEL = 5


def parse_options():
    parser = argparse.ArgumentParser(description=__doc__)
    add = parser.add_argument
    add(
        "--level", "--levelmax", dest="level", type=int, default=5, help="Gas box level"
    )
    add("--levelmin", type=int, help="Coarsest background level (default level - 3)")
    add("--padding", type=int, default=8, help="Cells around each finer level")
    box_group = parser.add_mutually_exclusive_group()
    box_group.add_argument(
        "--box-size", type=float, help="Box side [kpc; comoving Mpc if cosmological]"
    )
    box_group.add_argument("--embed", type=float, help="Box side [gas boxes] (8)")
    add("--lJ", type=float, default=0.25, help="Jeans length [gas box, cosmo: level 5]")
    add("--rho", type=float, default=0.1, help="Gas density [atom/cm^3]")
    add("--mass", type=float, default=50.0, help="Gas particle mass [Msun]")
    add("--dm-ratio", type=float, default=5.36, help="DM / gas density in the gas box")
    add("--delta", type=float, default=0.0, help="rho_in / rho_out - 1")
    add("--transition-width", type=float, default=0.25, help="tanh width [gas box]")
    add("--h-max", type=float, default=0.08, help="SPH:h_max [physical kpc]")
    add("--pad-factor", type=float, default=1.3, help="ZoomRegion:region_pad_factor")
    add("--max-bkg-cdim", type=int, default=91, help="Cap on bkg_top_level_cells")
    add("--max-zoom-cdim", type=int, default=32, help="Cap on zoom cells per axis")
    add("--max-mesh", type=int, default=512, help="Cap on Gravity:mesh_side_length")
    add("--max-background-particles", type=float, default=1e8, help="Cap on PartType2")
    add("--softening-ratio-background", type=float, default=0.05, help="eps / spacing")
    add("--cosmological", action="store_true", help="Comoving ICs for --cosmology")
    add("--omega-m", type=float, default=0.3111, help="Omega_m (cosmological)")
    add("--hubble-param", type=float, default=0.6766, help="h (cosmological)")
    add("--a-end", type=float, default=2.0, help="Cosmology:a_end (cosmological)")
    add("--softening", type=float, default=0.005, help="Gas, PartType1 [kpc] (cosmo)")
    add("--velocity-fraction", type=float, default=0.1, help="sigma_v / c_s (cosmo)")
    add("--seed", type=int, default=1, help="Random seed")
    add("--dry-run", action="store_true", help="Print the layout only")
    add("-o", dest="output", default="ICs_zoom_homogeneous_box.hdf5", help="IC file")
    add("--zoom-params-file", default="zoom_runtime_params.txt", help="swift -P file")
    opt = parser.parse_args()

    if opt.level < 2:
        parser.error("--level must be at least 2")
    if opt.levelmin is None:
        opt.levelmin = opt.level - 3
    if opt.levelmin >= opt.level:
        parser.error("--levelmin must be below --level")
    if opt.padding < 1:
        parser.error("--padding must be at least 1")
    if opt.box_size is None and opt.embed is None:
        opt.embed = 8.0
    if (opt.box_size is not None and opt.box_size <= 0) or (
        opt.embed is not None and opt.embed <= 1
    ):
        parser.error("--box-size must be > 0 and --embed > 1")
    if opt.dm_ratio < 0 or opt.delta < 0 or opt.transition_width <= 0:
        parser.error("--dm-ratio and --delta must be >= 0, the width > 0")
    if opt.velocity_fraction <= 0 and opt.cosmological:
        parser.error("--velocity-fraction must be > 0 with --cosmological")
    return opt


def gas_box(opt):
    """Side, spacing, densities, masses and sqrt(u) of the gas box, in cgs."""
    n_side = 2**opt.level
    N = n_side**3
    rho_gas = opt.rho * M_PROTON
    m_gas = opt.mass * MSUN
    L = (N * m_gas / rho_gas) ** (1.0 / 3.0)
    rho_in = rho_gas * (1.0 + opt.dm_ratio)

    # Velocity dispersion of the original HomogeneousBox example
    L_jeans = L * 2.0 ** (JEANS_REFERENCE_LEVEL - opt.level) if opt.cosmological else L
    k_J = 2.0 * np.pi / (opt.lJ * L_jeans)

    return dict(
        N=N,
        L=L,
        dx=L / n_side,
        jeans_length=opt.lJ * L_jeans,
        rho_gas=rho_gas,
        rho_in=rho_in,
        rho_out=rho_in / (1.0 + opt.delta),
        m_gas=m_gas,
        m_dm=opt.dm_ratio * m_gas,
        sigma=np.sqrt(4.0 * np.pi * G_NEWTON * rho_gas) / k_J,
    )


def gas_and_dm_positions(gas, rng):
    """Paired gas and dark matter positions in [0, L)^3, split as in
    space_generate_gas() (src/space.c)."""
    L, dx = gas["L"], gas["dx"]
    gas_fraction = gas["m_gas"] / (gas["m_gas"] + gas["m_dm"])
    parents = rng.random((gas["N"], 3)) * L
    pos_gas = np.mod(parents - 0.5 * dx * (1.0 - gas_fraction), L)
    if gas["m_dm"] == 0:
        return pos_gas, np.zeros((0, 3))
    return pos_gas, np.mod(parents + 0.5 * dx * gas_fraction, L)


def padding_cells(n_hole, padding):
    """The padding, plus one if needed for a multiple of 4 cells, so that the
    region edges stay on the lattice of the next coarser level."""
    return padding if (n_hole // 2 + padding) % 2 == 0 else padding + 1


def level_layout(opt, L, box_target):
    """Background levels from fine to coarse, nested as in MUSIC; the coarsest
    fills the box. Also returns the levelmin that fills the box."""
    levels = []
    n_inner = 2**opt.level
    level = opt.level - 1
    while True:
        spacing = L / 2**level
        n_hole = n_inner // 2
        n_pad = padding_cells(n_hole, opt.padding)
        n_inner = n_hole + 2 * n_pad
        if n_inner * spacing > box_target * (1.0 + 1e-12):
            break
        if level >= opt.levelmin:
            levels.append(
                dict(level=level, spacing=spacing, n_hole=n_hole, n_pad=n_pad)
            )
        level -= 1

    if not levels:
        raise SystemExit(
            f"Error: the box ({box_target / PC:.1f} pc) is smaller than padded level "
            f"{level} ({n_inner * spacing / PC:.1f} pc): enlarge it or lower --padding"
        )

    outer = levels[-1]
    n_pad = int(round((box_target / outer["spacing"] - outer["n_hole"]) / 2))
    outer["n_pad"] = max(outer["n_pad"], n_pad)
    for lev in levels:
        lev["n_cells"] = lev["n_hole"] + 2 * lev["n_pad"]
        lev["n_part"] = lev["n_cells"] ** 3 - lev["n_hole"] ** 3
    return levels, outer["n_cells"] * outer["spacing"], level + 1


def level_cell_centres(lev):
    """Cell centres of one level outside its hole, relative to the box centre."""
    n_cells = lev["n_cells"]
    idx = (np.arange(n_cells) + 0.5) / n_cells
    gx, gy, gz = np.meshgrid(idx, idx, idx, indexing="ij")
    unit = np.column_stack((gx.ravel(), gy.ravel(), gz.ravel())) - 0.5
    in_hole = np.all(np.abs(unit) < 0.5 * lev["n_hole"] / n_cells, axis=1)
    return unit[~in_hole] * (n_cells * lev["spacing"])


def level_masses(opt, gas, lev, cell_centres):
    """The tanh density profile times the cell volume."""
    L = gas["L"]
    rho_in, rho_out = gas["rho_in"], gas["rho_out"]
    r = np.max(np.abs(cell_centres), axis=1)
    x = (r - 0.5 * L) / (opt.transition_width * L)
    return (rho_out + (rho_in - rho_out) * (1.0 - np.tanh(x))) * lev["spacing"] ** 3


def background_mass(opt, gas, levels):
    """Total PartType2 mass, without drawing the particles."""
    L = gas["L"]
    total = 0.0
    for lev in levels:
        hole_edge = 0.5 * lev["n_hole"] * lev["spacing"] - 0.5 * L
        if gas["rho_in"] == gas["rho_out"] or hole_edge > 20 * opt.transition_width * L:
            total += gas["rho_out"] * (lev["n_part"] * lev["spacing"] ** 3)
        else:
            total += level_masses(opt, gas, lev, level_cell_centres(lev)).sum()
    return total


def background_particles(opt, gas, levels, centre):
    """PartType2 at the cell centres, without jitter: its random pull on the gas
    box grows with the spacing."""
    pos, mass = [], []
    for lev in levels:
        cell_centres = level_cell_centres(lev)
        pos.append(centre + cell_centres)
        mass.append(level_masses(opt, gas, lev, cell_centres))
    return np.concatenate(pos), np.concatenate(mass)


def void_geometry(box_size, padded, bkg_cdim):
    """Zoom region cells, side and zoom regions of zoom_get_void_geometry()."""
    bkg_width = box_size / bkg_cdim
    i_low = np.floor((0.5 * box_size - 0.5 * padded) / bkg_width)
    i_up = np.floor((0.5 * box_size + 0.5 * padded) / bkg_width)
    k = int(i_up - i_low + 1)
    region = k * bkg_width
    return k, region, int(np.ceil(region / padded))


def zoom_grid(opt, box_size, extent, h_max, max_mesh_cell=None):
    """Background cdim, zoom depth and mesh, mirroring zoom_region_init()."""
    errors, warnings = [], []
    padded = opt.pad_factor * extent

    # zoom_optimise_bkg_cells() without its floor of 8, odd, capped
    bkg_cdim = int(np.floor(box_size / padded))
    if bkg_cdim % 2 == 0:
        bkg_cdim -= 1
    width = box_size / bkg_cdim
    if np.floor((0.5 * box_size - 0.5 * padded) / width) != np.floor(
        (0.5 * box_size + 0.5 * padded) / width
    ):
        bkg_cdim -= 2
    bkg_cdim = min(
        bkg_cdim, opt.max_bkg_cdim if opt.max_bkg_cdim % 2 else opt.max_bkg_cdim - 1
    )
    if bkg_cdim < 3:
        raise SystemExit(
            f"Error: the box is only {box_size / padded:.2f} padded zoom regions "
            "wide, fewer than 3 background cells: enlarge it"
        )
    bkg_width = box_size / bkg_cdim

    k, region, nr_regions = void_geometry(box_size, padded, bkg_cdim)
    if nr_regions >= ZOOM_REGIONS_ERROR:
        needed = bkg_cdim + 2
        while void_geometry(box_size, padded, needed)[2] >= ZOOM_REGIONS_ERROR:
            needed += 2
        errors.append(
            f"{nr_regions} zoom regions in the void region (SWIFT stops at "
            f"{ZOOM_REGIONS_ERROR}): raise --max-bkg-cdim to {needed} or more"
        )
    elif nr_regions >= ZOOM_REGIONS_WARNING:
        warnings.append(f"{nr_regions} zoom regions in the void region")

    # Deepest zoom grid with cells wider than SPH:h_max needs, within the caps
    min_zoom_width = SPACE_STRETCH * KERNEL_GAMMA * h_max
    depth = 0
    while (
        bkg_width / 2 ** (depth + 1) > min_zoom_width
        and k * 2 ** (depth + 1) <= opt.max_zoom_cdim
        and bkg_cdim * 2 ** (depth + 1) <= opt.max_mesh
    ):
        depth += 1
    if depth < 1:
        errors.append(
            f"no zoom cells wider than 1.1 kernel_gamma h_max = "
            f"{min_zoom_width / PC:.1f} pc (background cell {bkg_width / PC:.1f} pc)"
        )
        depth = 1
    if region < extent:
        errors.append("zoom region smaller than the high-resolution particles")
    if region / extent < REGRID_MARGIN * opt.pad_factor:
        growth = 100 * (region / (opt.pad_factor * extent) - 1)
        warnings.append(f"the zoom region regrids after {growth:.1f} % extent growth")
    if region / extent >= 2.0 * opt.pad_factor:
        warnings.append(f"real padding {region / extent:.2f} >= 2 region_pad_factor")

    # Mesh cells not wider than a zoom cell (space_regrid() stops otherwise) and
    # r_cut_max within a background cell
    mesh = 16
    while (
        R_CUT_MAX * A_SMOOTH * box_size / mesh > bkg_width or mesh < bkg_cdim * 2**depth
    ):
        mesh *= 2
    if mesh > opt.max_mesh:
        mesh = opt.max_mesh
        warnings.append(f"mesh capped at {mesh}: r_cut_max exceeds a background cell")
    # A coarse mesh makes r_cut_max large, so the tree does most of the work
    if max_mesh_cell is not None:
        while 2 * mesh <= opt.max_mesh and box_size / mesh > max_mesh_cell * 1.001:
            mesh *= 2

    for w in warnings:
        print(f"Warning: {w}")
    for e in errors:
        print(f"Error: {e}", file=sys.stderr)
    return dict(
        bkg_cdim=bkg_cdim,
        bkg_width=bkg_width,
        k=k,
        region=region,
        depth=depth,
        zoom_width=bkg_width / 2**depth,
        mesh=mesh,
        failed=bool(errors),
    )


def rho_crit_0(opt):
    H0 = 100.0 * opt.hubble_param * 1e5 / MPC
    return 3.0 * H0**2 / (8.0 * np.pi * G_NEWTON)


def physical_box_target(opt, gas):
    """Requested physical box side in cgs."""
    L = gas["L"]
    if opt.embed is not None:
        return opt.embed * L
    if not opt.cosmological:
        return opt.box_size * KPC

    # Mean density of the box = Omega_m rho_crit_0 at a_begin, box comoving
    B = opt.box_size * MPC
    excess = (gas["rho_in"] - gas["rho_out"]) * (L / B) ** 3
    a3 = (opt.omega_m * rho_crit_0(opt) - excess) / gas["rho_out"]
    if a3 <= 0:
        raise SystemExit("Error: the comoving box is too small for this overdensity")
    return a3 ** (1.0 / 3.0) * B


def print_levels(opt, gas, levels, rho_mean):
    dx = gas["dx"]
    for lev in levels:
        m = lev["spacing"] ** 3 * gas["rho_out"]
        eps = opt.softening_ratio_background * (m / rho_mean) ** (1.0 / 3.0)
        print(
            f"Level {lev['level']:3d}: spacing {lev['spacing'] / dx:g} d, "
            f"{lev['n_cells']} cells ({lev['n_cells'] * lev['spacing'] / gas['L']:g} L,"
            f" padding {lev['n_pad']}), {lev['n_part']} PartType2 of "
            f"{m / MSUN:.4g} Msun, softening {eps / PC:.3g} pc"
        )


def particle_groups(gas, h, a, sigma_v, rng, pos_gas, pos_dm, pos_bg, m_bg):
    """Comoving fields per particle type in internal units, IDs in type order."""
    N, N_dm, N_bg = gas["N"], len(pos_dm), len(m_bg)
    to_mass = 1.0 / UNIT_MASS
    to_length = 1.0 / UNIT_LENGTH

    def velocities(n):
        return rng.normal(0.0, sigma_v, (n, 3)) if sigma_v > 0 else np.zeros((n, 3))

    groups = {
        0: {
            "Coordinates": pos_gas * to_length / a,
            "Velocities": velocities(N),
            "Masses": np.full(N, gas["m_gas"] * to_mass),
            "ParticleIDs": np.arange(1, N + 1),
            "SmoothingLength": np.full(N, h * to_length / a),
            "InternalEnergy": np.full(N, gas["sigma"] ** 2 / UNIT_VELOCITY**2),
            "Densities": np.full(N, gas["rho_gas"] * to_mass / to_length**3 * a**3),
        },
    }
    if N_dm > 0:
        groups[1] = {
            "Coordinates": pos_dm * to_length / a,
            "Velocities": velocities(N_dm),
            "Masses": np.full(N_dm, gas["m_dm"] * to_mass),
            "ParticleIDs": np.arange(N + 1, N + N_dm + 1),
        }
    groups[2] = {
        "Coordinates": pos_bg * to_length / a,
        "Velocities": velocities(N_bg),
        "Masses": m_bg * to_mass,
        "ParticleIDs": np.arange(N + N_dm + 1, N + N_dm + N_bg + 1),
    }
    return groups


def write_ics(filename, groups, box_size, time):
    n_part = [0] * 6
    for ptype, fields in groups.items():
        n_part[ptype] = len(fields["ParticleIDs"])

    with h5py.File(filename, "w") as f:
        grp = f.create_group("/Header")
        grp.attrs["BoxSize"] = [box_size] * 3
        grp.attrs["NumPart_Total"] = n_part
        grp.attrs["NumPart_Total_HighWord"] = [0] * 6
        grp.attrs["NumPart_ThisFile"] = n_part
        grp.attrs["Time"] = time
        grp.attrs["NumFileOutputsPerSnapshot"] = 1
        grp.attrs["MassTable"] = [0.0] * 6
        grp.attrs["Flag_Entropy_ICs"] = [0] * 6
        grp.attrs["Dimension"] = 3

        grp = f.create_group("/Units")
        grp.attrs["Unit length in cgs (U_L)"] = UNIT_LENGTH
        grp.attrs["Unit mass in cgs (U_M)"] = UNIT_MASS
        grp.attrs["Unit time in cgs (U_t)"] = UNIT_TIME
        grp.attrs["Unit current in cgs (U_I)"] = 1.0
        grp.attrs["Unit temperature in cgs (U_T)"] = 1.0

        for ptype, fields in groups.items():
            grp = f.create_group(f"/PartType{ptype}")
            for name, values in fields.items():
                dtype = {"Coordinates": "d", "ParticleIDs": "L"}.get(name, "f")
                grp.create_dataset(name, data=values, dtype=dtype)


def runtime_parameters(opt, grid, a):
    params = [
        f"ZoomRegion:bkg_top_level_cells:{grid['bkg_cdim']}",
        f"ZoomRegion:zoom_top_level_depth:{grid['depth']}",
        f"ZoomRegion:region_pad_factor:{opt.pad_factor}",
        f"Gravity:mesh_side_length:{grid['mesh']}",
        f"Gravity:softening_ratio_background:{opt.softening_ratio_background}",
    ]
    if opt.cosmological:
        omega_b = opt.omega_m / (1.0 + opt.dm_ratio)
        params += [
            f"Cosmology:Omega_cdm:{opt.omega_m - omega_b:.8f}",
            f"Cosmology:Omega_b:{omega_b:.8f}",
            f"Cosmology:Omega_lambda:{1.0 - opt.omega_m:.8f}",
            f"Cosmology:h:{opt.hubble_param}",
            f"Cosmology:a_begin:{a:.8e}",
            f"Cosmology:a_end:{opt.a_end:.8e}",
            f"Gravity:comoving_DM_softening:{opt.softening / a:.8e}",
            f"Gravity:comoving_baryon_softening:{opt.softening / a:.8e}",
            f"SPH:h_max:{opt.h_max / a:.8e}",
            f"Snapshots:scale_factor_first:{a:.8e}",
            f"Statistics:scale_factor_first:{a:.8e}",
            "Statistics:delta_time:1.01",
        ]
    return params


def main():
    opt = parse_options()
    rng = np.random.default_rng(opt.seed)

    gas = gas_box(opt)
    L, N, dx = gas["L"], gas["N"], gas["dx"]
    levels, box_size, levelmin_fill = level_layout(
        opt, L, physical_box_target(opt, gas)
    )
    n_bg = sum(lev["n_part"] for lev in levels)
    h_max = opt.h_max * KPC
    h = min(ETA_RESOLUTION * dx, h_max)

    if n_bg > opt.max_background_particles:
        print_levels(opt, gas, levels, gas["rho_out"])
        raise SystemExit(
            f"Error: {n_bg:.3e} PartType2 particles, above "
            f"--max-background-particles; --levelmin {levelmin_fill} fills this box"
        )

    M_hires = N * (gas["m_gas"] + gas["m_dm"])
    if opt.dry_run:
        extent = L
        M_total = M_hires + background_mass(opt, gas, levels)
    else:
        centre = 0.5 * box_size
        pos_gas, pos_dm = gas_and_dm_positions(gas, rng)
        pos_gas += centre - 0.5 * L
        pos_dm += centre - 0.5 * L
        pos_bg, m_bg = background_particles(opt, gas, levels, centre)
        hires = np.concatenate((pos_gas, pos_dm))
        extent = np.max(hires.max(axis=0) - hires.min(axis=0))
        M_total = M_hires + m_bg.sum()

    rho_mean = M_total / box_size**3
    if opt.cosmological:
        a = (opt.omega_m * rho_crit_0(opt) / rho_mean) ** (1.0 / 3.0)
        print(
            f"Comoving ICs  : a_begin {a:.6e} (z {1 / a - 1:.2f}), box "
            f"{box_size / a / MPC:.6g} comoving Mpc = {box_size / KPC:.6g} kpc"
        )
    else:
        a = 1.0
        print(f"Physical ICs  : box {box_size / KPC:.6g} kpc")
    c_s = np.sqrt(GAS_GAMMA * (GAS_GAMMA - 1.0)) * gas["sigma"]
    print(
        f"Gas box       : L {L / PC:.2f} pc (box {box_size / L:.6g} L), "
        f"d {dx / PC:.3f} pc, h {h / PC:.3f} pc, {N} gas and "
        f"{N if gas['m_dm'] > 0 else 0} PartType1 particles"
    )
    print(
        f"Gas           : Jeans length {gas['jeans_length'] / PC:.2f} pc, sound speed "
        f"{c_s / 1e5:.4f} km/s, rho_in {gas['rho_in'] / M_PROTON:.4g}, mean "
        f"{rho_mean / M_PROTON:.4g} m_p/cm^3 (physical)"
    )
    print_levels(opt, gas, levels, rho_mean)
    print(f"PartType2     : {n_bg}, levelmin that fills this box {levelmin_fill}")

    # Cosmological runs: mesh cells of at most one gas spacing, up to --max-mesh
    grid = zoom_grid(opt, box_size, extent, h_max, dx if opt.cosmological else None)
    print(
        f"Zoom grid     : extent {extent / PC:.2f} pc, bkg_top_level_cells "
        f"{grid['bkg_cdim']} ({grid['bkg_width'] / PC:.6g} pc), zoom region "
        f"{grid['k']} cells (real padding {grid['region'] / extent:.3f}), "
        f"zoom_top_level_depth {grid['depth']} ({grid['zoom_width'] / PC:.6g} pc), "
        f"mesh_side_length {grid['mesh']}"
    )
    if grid["failed"]:
        raise SystemExit("Error: SWIFT would reject this zoom grid (see above)")
    if opt.dry_run:
        return

    # SWIFT stops on a zero RMS velocity in cosmological runs
    # (engine_recompute_displacement_constraint)
    sigma_v = opt.velocity_fraction * c_s / UNIT_VELOCITY if opt.cosmological else 0.0
    groups = particle_groups(gas, h, a, sigma_v, rng, pos_gas, pos_dm, pos_bg, m_bg)
    time = a if opt.cosmological else 0.0
    write_ics(opt.output, groups, box_size * (1.0 / UNIT_LENGTH) / a, time)
    if opt.cosmological:
        print(f"Velocities    : Gaussian, {sigma_v:.4g} km/s per component")

    with open(opt.zoom_params_file, "w") as f:
        f.write(" ".join(f"-P {p}" for p in runtime_parameters(opt, grid, a)) + "\n")
    print(f"Wrote {opt.output} and {opt.zoom_params_file}")


if __name__ == "__main__":
    main()
