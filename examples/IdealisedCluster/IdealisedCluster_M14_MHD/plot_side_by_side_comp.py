import glob
import os
import matplotlib.pyplot as plt
import numpy as np
from swiftsimio import load
import unyt

# Physical constants
m_p = 1.6726e-24  # grams

# 35 radial bins from 1 to 1000 kpc
r_bins = np.geomspace(1.0, 1000.0, 35)
bin_centers = np.sqrt(r_bins[:-1] * r_bins[1:])
log_r = np.log10(bin_centers)

def process_folder(folder):
    snaps = sorted(glob.glob(os.path.join(folder, "cluster_*.hdf5")))
    if not snaps:
        print(f"Warning: No snapshots found in {folder}")
        return None
               
    all_nH, all_T, all_K, all_B = [], [], [], []
    snap_times = []
    
    for s in snaps:
        try:
            d = load(s)
            t_val = float(d.metadata.time.to(unyt.Gyr).value)
            snap_times.append(t_val)
            
            center = d.metadata.boxsize / 2.0
            coords = d.gas.coordinates - center
            r_kpc = np.sqrt(np.sum(coords**2, axis=1)).to(unyt.kpc).value
            m_val = d.gas.masses.to(unyt.Msun).value
            T_val = d.gas.temperatures.to(unyt.K).value
            rho_cgs = d.gas.densities.to(unyt.g / (unyt.cm**3)).value
            
            # Paper conversions
            n_H = (rho_cgs * 0.75) / m_p
            kBT_keV = T_val / 1.16045e7
            n_e = rho_cgs / (1.14 * m_p)
            K_keV_cm2 = kBT_keV / np.maximum(n_e ** (2.0 / 3.0), 1e-30)
            
            # Native unyt conversion: Internal -> Tesla -> microGauss
            if hasattr(d.gas, "magnetic_flux_densities"):
                B_uG = d.gas.magnetic_flux_densities.to(unyt.tesla).to(unyt.microgauss)
                B_mag = np.linalg.norm(B_uG.value, axis=1)
            else:
                B_mag = np.zeros_like(m_val)
                
            snap_nH, snap_T, snap_K, snap_B = [], [], [], []
            for r_lo, r_hi in zip(r_bins[:-1], r_bins[1:]):
                mask = (r_kpc >= r_lo) & (r_kpc < r_hi)
                if np.any(mask):
                    m_tot = np.sum(m_val[mask])
                    snap_nH.append(np.sum(n_H[mask] * m_val[mask]) / m_tot)
                    snap_T.append(np.sum(kBT_keV[mask] * m_val[mask]) / m_tot)
                    snap_K.append(np.sum(K_keV_cm2[mask] * m_val[mask]) / m_tot)
                    b_sh = np.sum(B_mag[mask] * m_val[mask]) / m_tot
                    snap_B.append(b_sh if b_sh > 0 else np.nan)
                else:
                    snap_nH.append(np.nan)
                    snap_T.append(np.nan)
                    snap_K.append(np.nan)
                    snap_B.append(np.nan)
                    
            all_nH.append(np.log10(snap_nH))
            all_T.append(np.log10(snap_T))
            all_K.append(np.log10(snap_K))
            all_B.append(np.log10(snap_B))
        except Exception as e:
            print(f"Error loading {s}: {e}")
            
    all_nH = np.array(all_nH)
    all_T = np.array(all_T)
    all_K = np.array(all_K)
    all_B = np.array(all_B)
    
    return {
        "times": snap_times,
        "initial": (all_nH[0], all_T[0], all_K[0], all_B[0]),
        "latest": (all_nH[-1], all_T[-1], all_K[-1], all_B[-1]),
        "median": (
            np.nanmedian(all_nH, axis=0),
            np.nanmedian(all_T, axis=0),
            np.nanmedian(all_K, axis=0),
            np.nanmedian(all_B, axis=0)
        ),
        "std": (
            np.nanstd(all_nH, axis=0),
            np.nanstd(all_T, axis=0),
            np.nanstd(all_K, axis=0),
            np.nanstd(all_B, axis=0)
        ),
        "raw_B": all_B
    }

null_data = process_folder("snapshots_bh_nulltest")
mhd_data = process_folder("snapshots_bh_mhd")

# Setup 4x2 grid of subplots
fig, axes = plt.subplots(4, 2, figsize=(13, 11), sharex=True)

runs = [
    ("Null-Test ($B_0 = 0$)", null_data, axes[:, 0]),
    (r"Magnetized Run ($B_0 = 10\,\mu\mathrm{G}$)", mhd_data, axes[:, 1])
]

for col_idx, (title, data, col_axes) in enumerate(runs):
    if data is None:
        continue
        
    t_end = data["times"][-1]
    col_axes[0].set_title(f"{title}\n($t = 0.0 \\to {t_end:.2f}$ Gyr)", fontsize=11, fontweight="bold")
    
    # 4 rows: Density, Temperature, Entropy, B-field
    for row_idx in range(4):
        ax = col_axes[row_idx]
        init_val = data["initial"][row_idx]
        med_val = data["median"][row_idx]
        std_val = data["std"][row_idx]
        late_val = data["latest"][row_idx]
        
        # Initial conditions
        ax.plot(log_r, init_val, color="gray", ls="--", lw=1.5, label="Initial ($t=0$)")
        # Median over time
        ax.plot(log_r, med_val, color="black", ls="-", lw=1.8, label="Median over time")
        # 1-sigma scatter as a shaded band
        ax.fill_between(log_r, med_val - std_val, med_val + std_val, color="black", alpha=0.15, label=r"$\pm 1\sigma$ scatter")
        # Latest snapshot
        ax.plot(log_r, late_val, color="crimson", ls="-", lw=1.8, label=f"Latest ($t={t_end:.2f}$ Gyr)")
        
        ax.grid(True, ls=":", alpha=0.5)
        ax.set_xlim(0.0, 3.0)

    # Column 0 labels (left-most only)
    if col_idx == 0:
        col_axes[0].set_ylabel(r"$\log_{10}\,n_{\mathrm{H}}\;[\mathrm{cm^{-3}}]$")
        col_axes[1].set_ylabel(r"$\log_{10}\,k_{\mathrm{B}}T\;[\mathrm{keV}]$")
        col_axes[2].set_ylabel(r"$\log_{10}\,K\;[\mathrm{keV\,cm^2}]$")
        col_axes[3].set_ylabel(r"$\log_{10}\,|B|\;[\mu\mathrm{G}]$")
        col_axes[0].legend(loc="upper right", fontsize=8, framealpha=0.9)

    # Consistent y-limits for thermodynamics across both columns
    col_axes[0].set_ylim(-5.5, 1.0)
    col_axes[1].set_ylim(-1.5, 1.2)
    col_axes[2].set_ylim(-0.5, 3.5)
    col_axes[3].set_xlabel(r"$\log_{10}\,r\;[\mathrm{kpc}]$")

# Auto-scale row 3 (B-field in microGauss) for each specific physics regime
if null_data is not None:
    valid_null_b = null_data["raw_B"][np.isfinite(null_data["raw_B"])]
    if len(valid_null_b) > 0:
        axes[3, 0].set_ylim(np.percentile(valid_null_b, 1) - 0.5, np.percentile(valid_null_b, 99) + 0.5)
    else:
        axes[3, 0].set_ylim(-20.0, -10.0)

if mhd_data is not None:
    valid_b = mhd_data["raw_B"][np.isfinite(mhd_data["raw_B"])]
    if len(valid_b) > 0:
        axes[3, 1].set_ylim(np.percentile(valid_b, 1) - 0.3, np.percentile(valid_b, 99) + 0.3)

plt.tight_layout()
output_filename = "nulltest_vs_mhd_side_by_side.png"
plt.savefig(output_filename, dpi=200)
print(f"Saved {output_filename} successfully!")