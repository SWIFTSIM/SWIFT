import glob
import argparse
import numpy as np
import yaml
import h5py
from matplotlib import pyplot as plt

parser = argparse.ArgumentParser(
    description="Plot x(t) of the centre of mass against the time periodic potential prediction"
)
parser.add_argument(
    "files",
    nargs="*",
    help="snapshot files to read (default: snapshot_*.hdf5)",
)
parser.add_argument("--notex", action="store_true", help="Flag to not use LaTeX markup")
parser.add_argument(
    "-params", default="params.yml", help="Parameter file used for the run"
)
parser.add_argument("-o", default="x_vs_time.png", help="Output figure")

args = parser.parse_args()
fnames = sorted(args.files if args.files else glob.glob("snapshot_*.hdf5"))
if not fnames:
    raise ValueError("No snapshot file found.")

tex = not args.notex
if tex:
    plt.rcParams.update({"text.usetex": tex, "font.size": 14, "font.family": "serif"})
else:
    plt.rcParams.update({"font.size": 12})
figsize = 7

# Parameters of the run
with open(args.params) as f:
    params = yaml.safe_load(f)
amplitude = np.array(params["TimePeriodicLinear"]["amplitude"], dtype=float)  # kpc
period = float(params["TimePeriodicLinear"]["period"])  # Myr
shift = np.array(params["InitialConditions"].get("shift", [0.0, 0.0, 0.0]))
omega = 2.0 * np.pi / period  # Myr^-1

# Same year as SWIFT (physical_constants_cgs.h)
Myr_cgs = 1e6 * 3.15569251e7

# Centre of mass of all particles
time, x = [], []
for fname in fnames:
    with h5py.File(fname, "r") as f:
        mass = f["DMParticles"]["Masses"][:].astype(float)
        pos = f["DMParticles"]["Coordinates"][:].astype(float) - shift
        pos = np.sum(mass[:, None] * pos, axis=0) / mass.sum()
        t = f["Header"].attrs["Time"][0] * f["Units"].attrs["Unit time in cgs (U_t)"][0]
        unit_length = f["Units"].attrs["Unit length in cgs (U_L)"][0]
    time.append(t / Myr_cgs)
    x.append(pos[0] * unit_length / 3.085677581e21)
time = np.array(time)
x = np.array(x)

# Integrates a(t) = A Omega^2 cos(Omega t) from rest at x0
x0 = x[np.argmin(time)]
t_th = np.linspace(0.0, time.max(), 1000)
x_th = x0 + amplitude[0] * (1.0 - np.cos(omega * t_th))

x_th_at_t = x0 + amplitude[0] * (1.0 - np.cos(omega * time))

fig, (ax, axr) = plt.subplots(
    2,
    1,
    figsize=(1.2 * figsize, figsize),
    sharex=True,
    gridspec_kw={"height_ratios": [1, 1], "hspace": 0.05},
)
ax.plot(t_th, x_th, c="black", label="Prediction")
ax.plot(time, x, "o", c="C3", label="SWIFT")
ax.set_ylabel("x [kpc]")
ax.legend()
ax.set_title(
    r"Time periodic potential: $A_x = {:.2g}$ kpc, $P = {:.3g}$ Myr".format(
        amplitude[0], period
    )
)
axr.axhline(0.0, c="black", lw=0.8)
axr.plot(time, 100.0 * (x_th_at_t - x) / abs(amplitude[0]), "o", c="C3", ms=3)
axr.set_xlabel("t [Myr]")
axr.set_ylabel(r"diff. / $A_x$ [\%]" if tex else "diff. / A_x [%]")
axr.set_ylim(-0.1, 0.1)
plt.savefig(args.o, bbox_inches="tight")
