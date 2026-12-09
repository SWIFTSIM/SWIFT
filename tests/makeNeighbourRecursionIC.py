"""
Initial conditions for testNeighbourRecursion.sh: a random (Poisson)
distribution of gas particles in a periodic unit box, with internal energies
spread over two decades so that the particles sit on several time-step bins.
The smoothing lengths are solved for here (cubic-spline kernel, 48 neighbours) so that SWIFT's
first density iteration starts from converged values.
"""
import h5py
import numpy as np

N_side = 16
N = N_side**3
N_ngb = 47.995  # resolution_eta = 1.2348 with the cubic spline
gamma_k = 1.825742  # Cubic spline H/h

rng = np.random.default_rng(1234)
x = rng.random((N, 3))


def w(q):
    """Cubic spline kernel in units of the support radius H (3D)."""
    return (8.0 / np.pi) * np.where(
        q < 0.5,
        1.0 - 6.0 * q**2 + 6.0 * q**3,
        np.where(q < 1.0, 2.0 * (1.0 - q) ** 3, 0.0),
    )


# Solve (4 pi / 3) sum_j w(r_ij / H_i) = N_ngb for H_i by bisection
H = np.empty(N)
chunk = 512
for start in range(0, N, chunk):
    xi = x[start : start + chunk]
    d = xi[:, None, :] - x[None, :, :]
    d -= np.rint(d)  # periodic wrap
    r = np.sqrt((d**2).sum(axis=2))
    # Only the closest particles can be within the kernel
    r = np.partition(r, 200, axis=1)[:, :200]
    lo = np.full(len(xi), 0.01)
    hi = np.full(len(xi), 0.5)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        n = (4.0 * np.pi / 3.0) * w(r / mid[:, None]).sum(axis=1)
        lo = np.where(n < N_ngb, mid, lo)
        hi = np.where(n < N_ngb, hi, mid)
    H[start : start + chunk] = 0.5 * (lo + hi)

with h5py.File("neighbourRecursion.hdf5", "w") as f:
    g = f.create_group("Header")
    g.attrs["BoxSize"] = [1.0, 1.0, 1.0]
    g.attrs["NumPart_Total"] = [N, 0, 0, 0, 0, 0, 0]
    g.attrs["NumPart_Total_HighWord"] = [0] * 7
    g.attrs["NumPart_ThisFile"] = [N, 0, 0, 0, 0, 0, 0]
    g.attrs["Time"] = 0.0
    g.attrs["NumFilesPerSnapshot"] = 1
    g.attrs["MassTable"] = [0.0] * 7
    g.attrs["Flag_Entropy_ICs"] = 0
    g.attrs["Dimension"] = 3
    u = f.create_group("Units")
    u.attrs["Unit length in cgs (U_L)"] = 1.0
    u.attrs["Unit mass in cgs (U_M)"] = 1.0
    u.attrs["Unit time in cgs (U_t)"] = 1.0
    u.attrs["Unit current in cgs (U_I)"] = 1.0
    u.attrs["Unit temperature in cgs (U_T)"] = 1.0
    p = f.create_group("PartType0")
    p["Coordinates"] = x
    p["Velocities"] = np.zeros((N, 3))
    p["Masses"] = np.full(N, 1.0 / N)
    p["SmoothingLength"] = H / gamma_k
    p["InternalEnergy"] = 10.0 ** rng.uniform(-1.0, 1.0, N)
    p["ParticleIDs"] = np.arange(1, N + 1)

print(f"{N} particles, h/h_mean in [{H.min()/H.mean():.2f}, {H.max()/H.mean():.2f}]")
