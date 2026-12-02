"""
Checks of the decaying dark matter example.

Usage: python3 check_masses.py <parameter file> <ICs> <run dir>

The particle masses in the snapshots must follow the mean dark matter density
evaluated at the middle of the mesh time-step that contains the snapshot (the
masses are updated on the mesh steps), stay within the tolerance
TimeIntegration:dcdm_max_mass_error of the continuous law, and be identical
for all particles. The cosmology attributes of the snapshots are checked for
closure and for the decay law.
"""

import sys
import glob
import re
import h5py
import numpy as np
from dcdm_cosmology import DecayingDMCosmology, read_cosmology_parameters

MESH_STEP_FLAG = 256


def read_parameter(filename, section, key, default):
    """Read one scalar parameter from a SWIFT parameter file."""
    in_section = False
    for line in open(filename):
        line = line.split("#")[0].rstrip()
        if not line.strip():
            continue
        if not line.startswith(" "):
            in_section = line.startswith(section + ":")
            continue
        if in_section:
            m = re.match(r"\s*" + key + r":\s*(\S+)", line)
            if m:
                return float(m.group(1))
    return default


def mesh_step_scale_factors(run_dir):
    """Scale-factors of the mesh steps from the timesteps file."""
    files = glob.glob(f"{run_dir}/timesteps*.txt")
    if not files:
        raise FileNotFoundError(f"No timesteps file in {run_dir}")
    a, props = [], []
    for f in files:
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            r = line.split()
            a.append(float(r[2]))
            props.append(int(r[-2]))
    a, props = np.array(a), np.array(props)
    return np.unique(a[(props & MESH_STEP_FLAG) > 0])


def mid_step_scale_factor(a, a_mesh, a_end):
    """Scale-factor at the middle of the mesh step containing a."""
    # The last update, at the end of the run, is clamped to a_end
    if a >= a_end * (1.0 - 1e-9):
        return a_end
    k = np.searchsorted(a_mesh, a, side="right") - 1
    if k + 1 < len(a_mesh):
        return np.sqrt(a_mesh[k] * a_mesh[k + 1])
    # Last step: the code assumes the same length as the previous one, but
    # clamps the update to the end of the run
    return min(a_mesh[k] * np.sqrt(a_mesh[k] / a_mesh[k - 1]), a_end)


def check_run(cosmo, tolerance, mass_ic, run_dir):
    """Check the snapshots of one run. Returns the number of failures."""
    print(f"\n=== {run_dir} (tolerance {tolerance:.1e}) ===")
    a_mesh = mesh_step_scale_factors(run_dir)
    files = sorted(glob.glob(f"{run_dir}/snap_*.hdf5"))
    if not files:
        print("No snapshot found!")
        return 1
    failures = 0
    print(
        f"{'snapshot':14s} {'a':>8s} {'a_mid':>8s} {'m/m_ic':>10s} "
        f"{'vs mid-step':>11s} {'vs law(a)':>10s} {'scatter':>8s}"
    )
    for f in files:
        with h5py.File(f, "r") as h:
            c = h["Cosmology"].attrs
            a = float(c["Scale-factor"][0])
            m = h["PartType1/Masses"][:]
            Omega_dcdm = float(c["Omega_dcdm"][0])
            Gamma = float(c["Gamma_dcdm [internal units]"][0])
            t = float(c["Universe age [internal units]"][0])
            # Omega_m includes the present-day decaying dark matter density
            closure = sum(
                float(c[k][0])
                for k in ("Omega_m", "Omega_dr_0", "Omega_lambda", "Omega_r", "Omega_k")
            )
        a_mid = mid_step_scale_factor(a, a_mesh, cosmo.a_end)
        ratio = m.mean() / mass_ic
        err_mid = ratio / cosmo.mass_factor(a_mid, cosmo.a_begin) - 1.0
        err_law = ratio / cosmo.mass_factor(a, cosmo.a_begin) - 1.0
        scatter = m.max() / m.min() - 1.0
        print(
            f"{f.split('/')[-1]:14s} {a:8.5f} {a_mid:8.5f} {ratio:10.6f} "
            f"{err_mid:11.1e} {err_law:10.1e} {scatter:8.1e}"
        )
        # The masses follow the law at the middle of the mesh step (up to
        # the accuracy of the two ODE integrations)
        if abs(err_mid) > 1e-5:
            print("  FAIL: masses do not follow the mid-step law")
            failures += 1
        if abs(err_law) > tolerance:
            print("  FAIL: masses outside the tolerance")
            failures += 1
        if scatter > 1e-6:
            print("  FAIL: particle masses differ")
            failures += 1
        # Snapshot cosmology: closure and decay law
        if abs(closure - 1.0) > 1e-8:
            print(f"  FAIL: densities do not close (sum = {closure})")
            failures += 1
        if abs(Omega_dcdm / cosmo.Omega_dcdm(a) - 1.0) > 1e-5:
            print(f"  FAIL: Omega_dcdm attribute {Omega_dcdm} != {cosmo.Omega_dcdm(a)}")
            failures += 1
        law = Omega_dcdm * np.exp(Gamma * t)
        if abs(law / cosmo.Omega_dcdm_ini - 1.0) > 1e-5:
            print(f"  FAIL: Omega_dcdm exp(Gamma t) = {law} != {cosmo.Omega_dcdm_ini}")
            failures += 1
    print("Mesh steps:", len(a_mesh), "- largest spacing in ln(a): %.2e, last: %.2e"
          % (np.diff(np.log(a_mesh)).max(), np.diff(np.log(a_mesh))[-1]))
    return failures


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)
    param_file, ic_file, run_dir = sys.argv[1:4]

    cosmo = DecayingDMCosmology(read_cosmology_parameters(param_file))
    tolerance = read_parameter(param_file, "TimeIntegration", "dcdm_max_mass_error", 1e-3)
    with h5py.File(ic_file, "r") as h:
        mass_ic = h["PartType1/Masses"][:].mean()
        # Gadget-style ICs carry a factor 1/h in the masses, removed at read time
        if read_parameter(param_file, "InitialConditions", "cleanup_h_factors", 0):
            mass_ic /= float(h["Header"].attrs["HubbleParam"])

    failures = check_run(cosmo, tolerance, mass_ic, run_dir)

    print("\nALL CHECKS PASSED" if failures == 0 else f"\n{failures} CHECK(S) FAILED")
    sys.exit(1 if failures else 0)
