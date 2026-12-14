#!/usr/bin/env python3
################################################################################
# Builds a time-dependent MW + LMC AGAMA potential for SWIFT's AGAMA external
# potential backend (src/potential/agama/potential.h), and a reference
# test-particle orbit to verify SWIFT reproduces the same dynamics.
#
# This is deliberately built as closely as possible to AGAMA's own vendored
# worked example, `py/example_lmc_mw_interaction.py` (written by the AGAMA
# author, E. Vasiliev), rather than from independently-chosen literature
# values: the Milky Way model, the LMC's heliocentric astrometry, its mass/
# profile, and the dynamical-friction prescription below are all taken
# unchanged from that script. Only two things are added on top of it: (a) the
# past-orbit integration there is extended forward in time past "today" (the
# vendored example only integrates backward, since it only needs the past
# trajectory for its own purposes), and (b) the resulting composite potential
# is written out to a hand-assembled AGAMA .ini file that SWIFT's C interface
# can load, rather than being used directly in-process.
#
# A note on *why* it is hand-assembled rather than produced with AGAMA's own
# potential.export(): that was tried first and found to silently discard
# exactly the time-dependent information this whole exercise needs --
# export() re-expands a `center=`-shifted or `UniformAcceleration` component
# into a plain static multipole snapshot (and drops the UniformAcceleration's
# `file=` parameter entirely, printing "other parameters are not stored").
# Round-tripping a moving/evolving potential through export() produces a
# perfectly valid-looking but silently *wrong* (time-frozen) .ini file. The
# hand-assembled approach below -- writing the `center=<file>` and
# `type=UniformAcceleration,file=<file>` keys directly into the .ini text --
# was verified separately to round-trip exactly (zero relative error at
# several times) when reloaded from disk.
#
# The Small Magellanic Cloud is deliberately NOT included. AGAMA's own
# vendored example does not include it either (it is a genuine two-body
# MW-LMC treatment), and a physically honest SMC treatment would need the
# SMC integrated under both MW *and* LMC gravity (it is tidally bound to/
# perturbed by the LMC, not an independent MW satellite) -- a real structural
# addition this example does not attempt. Given the LMC's gravitational
# influence on the MW dominates the SMC's by roughly an order of magnitude in
# mass, MW+LMC alone is the right scope for this test.
#
# Units: kpc, 1 Msun, km/s -- matching AGAMA's own vendored example exactly
# (agama.setUnits(length=1, velocity=1, mass=1)). SWIFT's internal time unit
# is UnitLength/UnitVelocity, which under this convention equals AGAMA's own
# internal time unit, so no time conversion factor is needed anywhere in this
# pipeline or in the SWIFT backend (see potential.h).
################################################################################

import argparse
import os

import agama
import h5py
import numpy as np
import scipy.integrate
import scipy.special

HERE = os.path.dirname(os.path.abspath(__file__))

agama.setUnits(length=1, velocity=1, mass=1)  # 1 kpc, 1 km/s, 1 Msun

GYR_IN_TIMEUNIT = 1.0 / 0.9778  # 1 Gyr, expressed in kpc/(km/s) time units

# ---------------------------------------------------------------------------
# Time span. Trewind is how far back the vendored example integrates (-4 Gyr
# before "today"); T_FWD_GYR is this script's own extension, forward past
# "today", added so there is a long enough tabulated trajectory to launch a
# multi-Gyr satellite test on (see build_satellite_test.py).
# ---------------------------------------------------------------------------
T_BACK_GYR = 4.0
T_FWD_GYR = 2.5
N_STEPS_BACK = 4000
N_STEPS_FWD = 4000
Trewind = -T_BACK_GYR * GYR_IN_TIMEUNIT
Tcurr = 0.0
Tend = T_FWD_GYR * GYR_IN_TIMEUNIT

# ---------------------------------------------------------------------------
# LMC heliocentric astrometry, unchanged from AGAMA's example_lmc_mw_interaction.py:
#   proper motion   -- Luri et al. (2021), Gaia EDR3
#   distance        -- Pietrzynski et al. (2019), eclipsing binaries
#   centre/systemic-velocity convention -- van der Marel et al. (2002)
# ---------------------------------------------------------------------------
ra, dec, dist, pmra, pmdec, vlos = 81.28, -69.78, 49.6, 1.858, 0.385, 262.2
l, b, pml, pmb = agama.transformCelestialCoords(
    agama.fromICRStoGalactic, ra * np.pi / 180, dec * np.pi / 180, pmra, pmdec)
posvelLMC = agama.getGalactocentricFromGalactic(l, b, dist, pml * 4.74, pmb * 4.74, vlos)
print(f"LMC today (Galactocentric, kpc/km/s): "
      f"pos=({posvelLMC[0]:.3f},{posvelLMC[1]:.3f},{posvelLMC[2]:.3f}), "
      f"vel=({posvelLMC[3]:.2f},{posvelLMC[4]:.2f},{posvelLMC[5]:.2f})")

# ---------------------------------------------------------------------------
# Milky Way: a simple bulge + disk + spherical halo, unchanged from the same
# vendored example (not McMillan17 -- these specific parameters are paired
# with the dynamical-friction Coulomb-logarithm calibration below).
# ---------------------------------------------------------------------------
paramBulge = dict(type="Spheroid", mass=1.2e10, scaleRadius=0.2,
                   outerCutoffRadius=1.8, gamma=0.0, beta=1.8)
paramDisk = dict(type="Disk", mass=5.0e10, scaleRadius=3.0, scaleHeight=-0.4)
paramHalo = dict(type="Spheroid", densityNorm=1.35e7, scaleRadius=14,
                  outerCutoffRadius=300, cutoffStrength=4, gamma=1, beta=3)
densMWhalo = agama.Density(paramHalo)
potMW = agama.Potential(paramBulge, paramDisk, paramHalo)

# Sphericalized MW potential + isotropic halo DF, used only to compute the
# velocity-dispersion profile sigma(r) that the dynamical-friction formula
# below needs (same procedure as the vendored example).
potMWsph = agama.Potential(type="Multipole", potential=potMW, lmax=0, rmin=0.01, rmax=1000)
gmHalo = agama.GalaxyModel(potMWsph, agama.DistributionFunction(
    type="quasispherical", density=densMWhalo, potential=potMWsph))
rgrid = np.logspace(1, 3, 16)
xyzgrid = np.column_stack([rgrid, rgrid * 0, rgrid * 0])
sigmafnc = agama.Spline(rgrid, gmHalo.moments(xyzgrid, dens=False, vel=False, vel2=True)[:, 0] ** 0.5)

# ---------------------------------------------------------------------------
# LMC: a spherical truncated profile (gamma=1, beta=3) with mass and radius
# related exactly as in the vendored example, reproducing the enclosed-mass
# profile of Fig. 3 of Vasiliev, Belokurov & Erkal (2021, "Tango for three").
# ---------------------------------------------------------------------------
massLMC = 1.5e11
radiusLMC = (massLMC / 1e11) ** 0.6 * 8.5
bminCouLog = radiusLMC * 2.0
potLMC = agama.Potential(type="spheroid", mass=massLMC, scaleradius=radiusLMC,
                          outercutoffradius=radiusLMC * 10, gamma=1, beta=3)
print(f"LMC: mass={massLMC:.3e} Msun, scale radius={radiusLMC:.2f} kpc")

# ---------------------------------------------------------------------------
# Past-and-future orbit of the MW-LMC system under mutual gravity, with
# Chandrasekhar dynamical friction acting on the LMC (not on the MW),
# using a distance-dependent Coulomb logarithm "calibrated against full
# N-body simulations" (vendored example's own description). This is the
# exact same ODE as example_lmc_mw_interaction.py; only the time span
# integrated is extended (forward past "today", not just backward from it).
# ---------------------------------------------------------------------------
def difeq(varvec, t):
    x0 = varvec[0:3]
    v0 = varvec[3:6]
    x1 = varvec[6:9]
    v1 = varvec[9:12]
    dx = x1 - x0
    dv = v1 - v0
    dist_ = sum(dx ** 2) ** 0.5
    vmag = sum(dv ** 2) ** 0.5
    f0 = potLMC.force(-dx)
    f1 = potMW.force(dx)
    rho = potMW.density(dx)
    sigma = sigmafnc(dist_)
    couLog = max(0, np.log(dist_ / bminCouLog) ** 0.5)
    X = vmag / (sigma * 2 ** 0.5)
    drag = -(4 * np.pi * rho * dv / vmag *
             (scipy.special.erf(X) - 2 / np.pi ** 0.5 * X * np.exp(-X * X)) *
             massLMC * agama.G ** 2 / vmag ** 2 * couLog)
    return np.hstack((v0, f0, v1, f1 + drag))


print("Integrating the past and future orbits of the Milky Way and the LMC")
ic_today = np.hstack((np.zeros(6), posvelLMC))

tgrid_back = np.linspace(Trewind, Tcurr, N_STEPS_BACK + 1)
sol_back = scipy.integrate.odeint(difeq, ic_today, tgrid_back[::-1])[::-1]

tgrid_fwd = np.linspace(Tcurr, Tend, N_STEPS_FWD + 1)
sol_fwd = scipy.integrate.odeint(difeq, ic_today, tgrid_fwd)

# stitch together (today appears once, at the end of "back" and the start of
# "fwd"; drop the duplicate)
tgrid = np.concatenate([tgrid_back, tgrid_fwd[1:]])
sol = np.concatenate([sol_back, sol_fwd[1:]])

print(f"  trajectory spans t = [{tgrid[0]/GYR_IN_TIMEUNIT:+.3f}, "
      f"{tgrid[-1]/GYR_IN_TIMEUNIT:+.3f}] Gyr relative to \"today\"")

# ---------------------------------------------------------------------------
# Transform to the non-inertial, MW-centred reference frame: the LMC's
# trajectory relative to the (moving) MW centre, and the MW's own
# acceleration (so a UniformAcceleration component can correct for the
# frame's non-inertial motion -- this is the Milky Way's reflex motion).
# ---------------------------------------------------------------------------
trajLMC = np.column_stack([tgrid, sol[:, 6:12] - sol[:, 0:6]])
trajMWx = agama.Spline(tgrid, sol[:, 0], der=sol[:, 3])
trajMWy = agama.Spline(tgrid, sol[:, 1], der=sol[:, 4])
trajMWz = agama.Spline(tgrid, sol[:, 2], der=sol[:, 5])
accMW = np.column_stack([tgrid, -trajMWx(tgrid, 2), -trajMWy(tgrid, 2), -trajMWz(tgrid, 2)])

lmc_traj_path = os.path.join(HERE, "lmc_trajectory.txt")
mw_reflex_path = os.path.join(HERE, "mw_reflex.txt")
np.savetxt(lmc_traj_path, trajLMC,
           header="t x y z vx vy vz  (LMC trajectory in the MW-centric frame)")
np.savetxt(mw_reflex_path, accMW,
           header="t ax ay az  (Milky Way reflex acceleration)")
print(f"wrote {lmc_traj_path}")
print(f"wrote {mw_reflex_path}")

# ---------------------------------------------------------------------------
# Hand-assemble the composite .ini file. NOTE: deliberately not using
# agama.Potential(...).export() -- see the module docstring above for why.
# ---------------------------------------------------------------------------
ini_path = os.path.join(HERE, "mw_lmc_potential.ini")
with open(ini_path, "w") as f:
    f.write(
        "# Time-dependent MW + LMC potential, built to match AGAMA's own\n"
        "# vendored example (py/example_lmc_mw_interaction.py).\n"
        "# Units: 1 Msun, 1 kpc, 1 km/s\n\n"
        "[Potential bulge]\n"
        f"type=Spheroid\n"
        f"mass={paramBulge['mass']:.6e}\n"
        f"scaleRadius={paramBulge['scaleRadius']:.6f}\n"
        f"outerCutoffRadius={paramBulge['outerCutoffRadius']:.6f}\n"
        f"gamma={paramBulge['gamma']:.6f}\n"
        f"beta={paramBulge['beta']:.6f}\n\n"
        "[Potential disk]\n"
        f"type=Disk\n"
        f"mass={paramDisk['mass']:.6e}\n"
        f"scaleRadius={paramDisk['scaleRadius']:.6f}\n"
        f"scaleHeight={paramDisk['scaleHeight']:.6f}\n\n"
        "[Potential halo]\n"
        f"type=Spheroid\n"
        f"densityNorm={paramHalo['densityNorm']:.6e}\n"
        f"scaleRadius={paramHalo['scaleRadius']:.6f}\n"
        f"outerCutoffRadius={paramHalo['outerCutoffRadius']:.6f}\n"
        f"cutoffStrength={paramHalo['cutoffStrength']:.6f}\n"
        f"gamma={paramHalo['gamma']:.6f}\n"
        f"beta={paramHalo['beta']:.6f}\n\n"
        "[Potential LMC]\n"
        f"type=Spheroid\n"
        f"mass={massLMC:.6e}\n"
        f"scaleRadius={radiusLMC:.6f}\n"
        f"outerCutoffRadius={radiusLMC * 10:.6f}\n"
        f"gamma=1\n"
        f"beta=3\n"
        f"center=lmc_trajectory.txt\n\n"
        "[Potential MW_reflex]\n"
        f"type=UniformAcceleration\n"
        f"file=mw_reflex.txt\n"
    )
print(f"wrote {ini_path}")

# ---------------------------------------------------------------------------
# Sanity check: reload the hand-assembled .ini (mirroring exactly what
# SWIFT's potential_init_backend() does, file=...,G=...) and confirm it
# reproduces the in-memory composite potential's force/potential at several
# times -- this is the round-trip check described in the module docstring,
# repeated here on the real potential rather than a toy example.
# ---------------------------------------------------------------------------
potLMCmoving = agama.Potential(potential=potLMC, center=trajLMC[:, 0:4])
potAcc = agama.Potential(type="UniformAcceleration", file=mw_reflex_path)
potTotal_mem = agama.Potential(potMW, potLMCmoving, potAcc)
potReload = agama.Potential(file=ini_path)

print("\nRound-trip check (in-memory composite vs. reloaded .ini):")
maxrel = 0.0
test_point = np.array([8.0, 0.0, 0.0])
for tt in np.linspace(tgrid[0], tgrid[-1], 7):
    f_mem = np.array(potTotal_mem.force(test_point, t=tt))
    f_re = np.array(potReload.force(test_point, t=tt))
    rel = np.linalg.norm(f_mem - f_re) / np.linalg.norm(f_mem)
    maxrel = max(maxrel, rel)
    print(f"  t={tt/GYR_IN_TIMEUNIT:+.2f} Gyr  relative force error = {rel:.2e}")
print(f"max relative error over round-trip check: {maxrel:.2e}")
assert maxrel < 1e-10, "Round-trip of the hand-assembled .ini does not match the in-memory potential!"

# ---------------------------------------------------------------------------
# General-purpose orbit integration: given a starting position (and, if you
# want one, a velocity) at some time t0, integrate the corresponding orbit
# through the same composite MW+LMC potential and return the full
# trajectory (t, x, y, z, vx, vy, vz).
#
# If no velocity is supplied, one is picked automatically: the local
# circular speed at (x0,y0,z0,t0), scaled by sqrt(1-ecc) (ecc=0 -> circular),
# directed azimuthally about the z axis (the same convention the disk/halo
# components already assume). This is the same recipe the original
# D_START=70, EC=0.5 demo used -- just generalized off the x axis.
# ---------------------------------------------------------------------------
def circular_velocity_vector(pos, t0, ecc=0.0):
    pos = np.asarray(pos, dtype=float)
    r = np.linalg.norm(pos)
    r_hat = pos / r
    force = np.array(potTotal_mem.force(pos, t=t0))
    v_circ = np.sqrt(r * abs(np.dot(force, r_hat)))
    z_hat = np.array([0.0, 0.0, 1.0])
    phi_hat = np.cross(z_hat, r_hat)
    phi_norm = np.linalg.norm(phi_hat)
    if phi_norm < 1e-12:  # pos is (anti)parallel to the z axis: fall back to x
        phi_hat = np.array([1.0, 0.0, 0.0])
    else:
        phi_hat /= phi_norm
    return v_circ * np.sqrt(max(0.0, 1.0 - ecc)) * phi_hat, v_circ


def integrate_orbit(x0, y0, z0, t0_gyr=0.0, duration_gyr=None, ecc=0.0, vel=None):
    """Integrate one test-particle orbit through potTotal_mem.

    x0,y0,z0: starting position [kpc], at time t0_gyr [Gyr] relative to
    "today" (t=0, matching this script's own timeline).
    vel: optional explicit (vx,vy,vz) [km/s]; if omitted, a circular (or
    ecc-scaled) velocity is computed automatically at (x0,y0,z0,t0_gyr).
    duration_gyr: how long to integrate forward from t0_gyr; defaults to
    everything remaining up to Tend.

    Returns (times, traj): times in internal units, traj columns x,y,z,vx,vy,vz.
    """
    t0 = t0_gyr * GYR_IN_TIMEUNIT
    if duration_gyr is None:
        t1 = Tend
    else:
        t1 = t0 + duration_gyr * GYR_IN_TIMEUNIT
    # duration_gyr may be negative (integrate backward), so t1 can be on
    # either side of t0 -- check both endpoints against the tabulated range.
    if min(t0, t1) < Trewind or max(t0, t1) > Tend:
        raise ValueError(
            f"Requested span t=[{min(t0, t1) / GYR_IN_TIMEUNIT:.3f}, "
            f"{max(t0, t1) / GYR_IN_TIMEUNIT:.3f}] Gyr falls outside the tabulated "
            f"LMC trajectory's range "
            f"[{Trewind / GYR_IN_TIMEUNIT:.3f}, {Tend / GYR_IN_TIMEUNIT:.3f}] Gyr.")

    pos0 = np.array([x0, y0, z0], dtype=float)
    if vel is None:
        vel0, v_circ = circular_velocity_vector(pos0, t0, ecc=ecc)
        print(f"  no velocity given: using circular v_circ={v_circ:.2f} km/s "
              f"(ecc={ecc:.2f}) -> v=({vel0[0]:.2f},{vel0[1]:.2f},{vel0[2]:.2f}) km/s")
    else:
        vel0 = np.asarray(vel, dtype=float)
    ic6 = np.hstack([pos0, vel0])

    times, traj = agama.orbit(potential=potTotal_mem, ic=ic6, time=t1 - t0,
                               timestart=t0, trajsize=2001, dtype="double")
    return times, traj


def write_orbit_and_ic(times, traj, out_prefix, boxsize=600.0, ic_name=None):
    """Write the trajectory to <prefix>_orbit.txt and a one-particle SWIFT
    IC (at the trajectory's starting point) to <prefix>_particle.hdf5 (or
    to ic_name, if given -- used to keep the shipped test_particle.hdf5
    name for the default demo orbit, matching params.yml)."""
    orbit_path = os.path.join(HERE, f"{out_prefix}_orbit.txt")
    with open(orbit_path, "w") as fh:
        fh.write("# t  x  y  z  vx  vy  vz  (AGAMA agama.orbit() reference, internal units)\n")
        for row in np.column_stack([times, traj]):
            fh.write(" ".join(f"{v:.10e}" for v in row) + "\n")
    print(f"wrote {orbit_path}")

    shift = boxsize / 2.0
    ic0 = traj[0]
    r_max = np.max(np.linalg.norm(traj[:, :3], axis=1))
    ic_path = os.path.join(HERE, ic_name if ic_name else f"{out_prefix}_particle.hdf5")
    with h5py.File(ic_path, "w") as fh:
        header = fh.create_group("Header")
        header.attrs["BoxSize"] = np.array([boxsize] * 3, dtype=np.float64)
        header.attrs["Flag_Entropy_ICs"] = np.zeros(7, dtype=np.int32)
        numpart = np.zeros(7, dtype=np.int64)
        numpart[1] = 1
        header.attrs["NumPart_Total"] = numpart
        header.attrs["NumPart_Total_HighWord"] = np.zeros(7, dtype=np.int64)
        header.attrs["NumPart_ThisFile"] = numpart
        header.attrs["NumFilesPerSnapshot"] = np.int32(1)
        header.attrs["Dimension"] = np.int32(3)
        header.attrs["MassTable"] = np.zeros(7, dtype=np.float64)
        header.attrs["Time"] = np.float64(times[0])
        grp = fh.create_group("PartType1")
        grp.create_dataset("Coordinates", data=(ic0[:3] + shift).reshape(1, 3))
        grp.create_dataset("Velocities", data=ic0[3:].reshape(1, 3))
        grp.create_dataset("Masses", data=np.array([1.0]))
        grp.create_dataset("ParticleIDs", data=np.array([1], dtype=np.int64))
    print(f"wrote {ic_path}")
    print(f"  AGAMAPotential:position should be [{shift},{shift},{shift}] "
          f"(needs BoxSize >= {2 * r_max:.1f} kpc to hold the whole orbit; used {boxsize:.1f})")
    print(f"  TimeIntegration: time_begin={times[0]:.6f}, time_end={times[-1]:.6f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Integrate a test-particle orbit through the composite MW+LMC "
                    "potential, starting from a given position (and optionally "
                    "velocity) at a given time.")
    parser.add_argument("--x", type=float, default=None, help="starting x [kpc]")
    parser.add_argument("--y", type=float, default=0.0, help="starting y [kpc]")
    parser.add_argument("--z", type=float, default=0.0, help="starting z [kpc]")
    parser.add_argument("--vx", type=float, default=None, help="starting vx [km/s]")
    parser.add_argument("--vy", type=float, default=None, help="starting vy [km/s]")
    parser.add_argument("--vz", type=float, default=None, help="starting vz [km/s]")
    parser.add_argument("--t0", type=float, default=0.0,
                        help="time of the given position/velocity [Gyr, relative to \"today\"]")
    parser.add_argument("--duration", type=float, default=None,
                        help="how long to integrate forward [Gyr] (default: up to Tend)")
    parser.add_argument("--ecc", type=float, default=None,
                        help="eccentricity-like scaling of the auto-computed circular "
                             "velocity (ignored if --vx/--vy/--vz are given)")
    parser.add_argument("--out-prefix", type=str, default=None,
                        help="output files are <prefix>_orbit.txt and <prefix>_particle.hdf5")
    args = parser.parse_args()

    if args.x is None:
        # Default demo: reproduces the original D_START=70, EC=0.5 single-particle
        # verification test exactly (reference_orbit.txt / test_particle.hdf5).
        print("\nNo --x given: running the default demo orbit (D_START=70 kpc, ecc=0.5).")
        times, traj = integrate_orbit(70.0, 0.0, 0.0, t0_gyr=0.0, duration_gyr=None,
                                       ecc=0.5 if args.ecc is None else args.ecc)
        write_orbit_and_ic(times, traj, args.out_prefix or "reference",
                           ic_name="test_particle.hdf5")
    else:
        vel = None
        if None not in (args.vx, args.vy, args.vz):
            vel = (args.vx, args.vy, args.vz)
        print(f"\nIntegrating a custom orbit from (x,y,z)=({args.x},{args.y},{args.z}) kpc "
              f"at t0={args.t0:.3f} Gyr.")
        times, traj = integrate_orbit(args.x, args.y, args.z, t0_gyr=args.t0,
                                       duration_gyr=args.duration,
                                       ecc=0.0 if args.ecc is None else args.ecc, vel=vel)
        write_orbit_and_ic(times, traj, args.out_prefix or "custom")
