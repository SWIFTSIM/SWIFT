import glob
import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
import unyt

# 1. Grab all snapshots and sample ~15-20 across the 8 Gyr history
all_snaps = sorted(glob.glob("snapshots_baseline/cluster_*.hdf5"))
print(f"Found {len(all_snaps)} total snapshots.")
# Sample evenly spaced snapshots
stride = max(1, len(all_snaps) // 20)
sampled_snaps = all_snaps[::stride]
if all_snaps[-1] not in sampled_snaps:
  sampled_snaps.append(all_snaps[-1])

print(f"Analyzing {len(sampled_snaps)} snapshots across time...")

r_bins = np.geomspace(1.0, 1000.0, 35)
bin_centers = np.sqrt(r_bins[:-1] * r_bins[1:])
log_r = np.log10(bin_centers)

all_log_nH = []
all_log_T = []
all_log_K = []

m_p = 1.6726e-24  # grams

for s in sampled_snaps:
  try:
    d = load(s)
    center = d.metadata.boxsize / 2.0
    coords = d.gas.coordinates - center
    r_kpc = np.sqrt(np.sum(coords**2, axis=1)).to(unyt.kpc).value
    m_val = d.gas.masses.to(unyt.Msun).value
    T_val = d.gas.temperatures.to(unyt.K).value
    rho_cgs = d.gas.densities.to(unyt.g / (unyt.cm**3)).value

    # Paper units:
    # 1. n_H [cm^-3] (hydrogen fraction X_H ~ 0.75)
    n_H = (rho_cgs * 0.75) / m_p
    # 2. k_B * T in keV (1 keV = 1.16045e7 K)
    kBT_keV = T_val / 1.16045e7
    # 3. Entropy K = k_B * T / n_e^(2/3) in keV cm^2 (n_e ~ rho / (1.14 * m_p))
    n_e = rho_cgs / (1.14 * m_p)
    K_keV_cm2 = kBT_keV / (n_e ** (2.0 / 3.0))

    snap_nH, snap_T, snap_K = [], [], []
    for r_lo, r_hi in zip(r_bins[:-1], r_bins[1:]):
      mask = (r_kpc >= r_lo) & (r_kpc < r_hi)
      if np.any(mask):
        m_tot = np.sum(m_val[mask])
        snap_nH.append(np.sum(n_H[mask] * m_val[mask]) / m_tot)
        snap_T.append(np.sum(kBT_keV[mask] * m_val[mask]) / m_tot)
        snap_K.append(np.sum(K_keV_cm2[mask] * m_val[mask]) / m_tot)
      else:
        snap_nH.append(np.nan)
        snap_T.append(np.nan)
        snap_K.append(np.nan)

    all_log_nH.append(np.log10(snap_nH))
    all_log_T.append(np.log10(snap_T))
    all_log_K.append(np.log10(snap_K))
  except Exception as e:
    print(f"Skipping {s} due to error: {e}")

# Compute median/mean and 1-sigma across all sampled epochs
mean_nH = np.nanmedian(all_log_nH, axis=0)
std_nH = np.nanstd(all_log_nH, axis=0)

mean_T = np.nanmedian(all_log_T, axis=0)
std_T = np.nanstd(all_log_T, axis=0)

mean_K = np.nanmedian(all_log_K, axis=0)
std_K = np.nanstd(all_log_K, axis=0)

# Final snapshot values
final_nH = all_log_nH[-1]
final_T = all_log_T[-1]
final_K = all_log_K[-1]

# Plotting in exact style of Huško et al. Figure 5
fig, axes = plt.subplots(3, 1, figsize=(6, 9), sharex=True)

# 1. Density: log10 n_H [cm^-3]
axes[0].plot(log_r, mean_nH, color="black", lw=2, label="Mean (All Snaps)")
axes[0].plot(
    log_r, mean_nH + std_nH, color="black", ls="--", lw=1.2, label=r"$1\sigma$"
)
axes[0].plot(log_r, mean_nH - std_nH, color="black", ls="--", lw=1.2)
axes[0].plot(
    log_r,
    final_nH,
    color="crimson",
    lw=1.5,
    alpha=0.7,
    label=r"Final ($t \approx 8.2\,\mathrm{Gyr}$)",
)
axes[0].set_ylabel(r"$\log_{10}\,n_{\mathrm{H}}\;[\mathrm{cm^{-3}}]$")
axes[0].set_ylim(-6.5, 2.0)
axes[0].grid(True, ls=":", alpha=0.6)
axes[0].legend(loc="upper right", fontsize=8)
axes[0].set_title(r"$M_{200} = 10^{14}\,\mathrm{M_\odot}$ Cluster Evolution")

# 2. Temperature: log10 k_B T [keV]
axes[1].plot(log_r, mean_T, color="black", lw=2)
axes[1].plot(log_r, mean_T + std_T, color="black", ls="--", lw=1.2)
axes[1].plot(log_r, mean_T - std_T, color="black", ls="--", lw=1.2)
axes[1].plot(log_r, final_T, color="crimson", lw=1.5, alpha=0.7)
axes[1].set_ylabel(r"$\log_{10}\,k_{\mathrm{B}}T\;[\mathrm{keV}]$")
axes[1].set_ylim(-2.0, 1.5)
axes[1].grid(True, ls=":", alpha=0.6)

# 3. Entropy: log10 K [keV cm^2]
axes[2].plot(log_r, mean_K, color="black", lw=2)
axes[2].plot(log_r, mean_K + std_K, color="black", ls="--", lw=1.2)
axes[2].plot(log_r, mean_K - std_K, color="black", ls="--", lw=1.2)
axes[2].plot(log_r, final_K, color="crimson", lw=1.5, alpha=0.7)
axes[2].axhline(
    np.log10(50.0),
    color="gray",
    ls=":",
    lw=1.5,
    label=r"$50\,\mathrm{keV\,cm^2}$ threshold",
)
axes[2].set_ylabel(r"$\log_{10}\,K\;[\mathrm{keV\,cm^2}]$")
axes[2].set_xlabel(r"$\log_{10}\,r\;[\mathrm{kpc}]$")
axes[2].set_xlim(0.0, 3.0)
axes[2].set_ylim(-0.5, 3.5)
axes[2].grid(True, ls=":", alpha=0.6)
axes[2].legend(loc="upper left", fontsize=8)

plt.tight_layout()
plt.savefig("paper_fig5_exact_comparison.png", dpi=200)
print("Saved paper_fig5_exact_comparison.png successfully!")