"""One-dimensional H2 chemistry of a periodic sheet of stars, with the exact line-shielded rate.

The gas is uniform and at rest. The H2 fraction x = n_H2 / n_H follows
dx/dt = R n_H (1 - 2 x) - k x at each depth z below the sheet. The rate k is the plane
mean of the light of an infinite sheet of surface LW luminosity sigma_L, with dust and
H2 line absorption along every slanted ray, from the sheet and its three nearest images
along z:

    k(z) = Q(z, t) kappa_LW sigma_L / 2 sum_s int_0^1 dmu / mu exp(-kappa d_s / mu) f(N_s / mu)

with d_s the distance to image s and N_s the H2 column between it and the receiver.
Q = 1 is the analytic light. A depth profile Q(z, t) feeds the model with the light that
a run stores, so that only the chemistry and the shielding are scored.
The shielding factor f (Wolcott-Greene and Haiman 2019), the H2 formation rate on dust
(Omukai 2000) and the dust temperature are those of the geajay library; the dust
temperature is computed by the library routine itself, loaded at run time.
"""

import ctypes

import h5py
import numpy as np
from scipy.integrate import solve_ivp

K_B = 1.380649e-16
M_H = 1.6735575e-24
M_PROTON = 1.67262192369e-24
C_LIGHT = 2.99792458e10
PC = 3.0856775814913673e18
MYR = 3.15576e13
X_H = 0.76
KAPPA_LW = 1.4425206587e-07  # sigma_H2 / E_LW, cm^2 / erg
SIGMA_DUST_LW = 1.5e-21  # cm^2 per H nucleon at a Milky-Way dust-to-gas ratio
SIGMA_DUST_PE = 9e-22
MU_H = 1.4
HABING_FLUX = 1.6e-3  # erg cm^-2 s^-1
DUST_SCALE_RATIO = 0.009387
GEAJAY_FGR = 0.009387
GEAJAY_MH = 1.67262171e-24
T_CMB = 2.725


def mean_weight(x2):
    """Mean molecular weight of neutral H and He gas with H2 fraction x2."""
    y_he = (1.0 - X_H) / (4.0 * X_H)
    return (1.0 + 4.0 * y_he) / ((1.0 - 2.0 * x2) + x2 + y_he)


def shielding(n_h2, temp, n_part):
    """H2 self-shielding factor of Wolcott-Greene and Haiman 2019, Eq. 7 and 8."""
    x = n_h2 / 5e14
    b5 = 1e-5 * np.sqrt(K_B * temp / M_H)
    lt = np.log10(np.clip(temp, 1e2, 8e3))
    alpha = (0.8711 * lt - 1.928) * np.exp(
        -0.2856 * np.log10(np.minimum(n_part, 1e7))
    ) + (-0.9639 * lt + 3.892)
    f = 0.965 / (1.0 + x / b5) ** alpha + 0.035 * np.exp(
        -8.5e-4 * np.sqrt(1.0 + x)
    ) / np.sqrt(1.0 + x)
    return np.minimum(f, 1.0)


def formation_rate(temp, t_dust, dust):
    """H2 formation rate on dust of Omukai 2000, cm^3 s^-1, scaled by the dust-to-gas ratio."""
    stick = 1.0 / (1.0 + np.exp(7.5e2 * (1.0 / 75.0 - 1.0 / t_dust)))
    rest = 1.0 / (1.0 + 4e-2 * np.sqrt(temp + t_dust) + 2e-3 * temp + 8e-6 * temp**2)
    return 6.0e-17 * np.sqrt(temp / 300.0) * stick * rest * dust


class DustTemperature:
    """Equilibrium dust temperature of the geajay routine geajay_solve_dust_temperature."""

    def __init__(self, library):
        self.lib = ctypes.CDLL(library)
        self.lib.geajay_solve_dust_temperature.restype = ctypes.c_double
        self.lib.geajay_solve_dust_temperature.argtypes = [ctypes.c_double] * 5

    def __call__(self, temp, n_h, g0):
        gasgr = (
            1.2e-31
            * 1e3**-0.5
            * temp**0.5
            * (1.0 - 0.8 * np.exp(-75.0 / temp))
            / GEAJAY_MH
        )
        gam = g0 * 3.9e-24 / GEAJAY_MH / GEAJAY_FGR
        return np.array(
            [
                self.lib.geajay_solve_dust_temperature(temp, n_h, gasgr, g, T_CMB)
                for g in np.atleast_1d(gam)
            ]
        )


def mu_nodes(n=96, mu_min=1e-4):
    """Gauss-Legendre nodes in ln mu on [ln mu_min, 0], with the weights of dmu / mu."""
    x, w = np.polynomial.legendre.leggauss(n)
    a = np.log(mu_min)
    t = 0.5 * (0.0 - a) * x + 0.5 * a
    return np.exp(t), 0.5 * (0.0 - a) * w


def dust_only_sheet_light(depth, kappa, sigma_l, period, mu, wmu):
    """Plane-mean LW energy density of the sheet and its images, dust only, erg cm^-3."""
    total = np.zeros_like(depth)
    for d in (depth, period - depth, period + depth, 2.0 * period - depth):
        e = np.exp(-kappa * d[:, None] / mu[None, :])
        total += np.sum(wmu[None, :] * e, axis=1)
    return sigma_l / (2.0 * C_LIGHT) * total


def star_factor(table, mass_msun, metal_fraction):
    """L_LW_dissociating / L_LW (1 if the table has no L_LW_dissociating) and L_LW of the radiation table.

    Log interpolation in mass and metallicity.
    """
    with h5py.File(table, "r") as f:
        rad = f["Data/Radiation"]
        mass = np.log10(rad["Mass"][:] / 1.988409870698051e33)
        log_z = np.log10(rad["Metallicity"][:])
        keys = (
            ("L_LW", "L_LW_dissociating") if "L_LW_dissociating" in rad else ("L_LW",)
        )
        out = []
        for key in keys:
            a = np.log10(np.maximum(rad[key][:], 1e-300))
            row = [
                np.interp(np.log10(mass_msun), mass, a[i]) for i in range(len(log_z))
            ]
            out.append(10 ** np.interp(np.log10(metal_fraction), log_z, row))
    return (out[1] / out[0] if len(out) == 2 else 1.0), out[0]


class Sheet:
    """The chemistry of the gas between the sheet at z = 0 and its image at z = period.

    Parameters
    ----------
    n_h : float
        Hydrogen number density, cm^-3.
    dust : float
        Dust-to-gas ratio relative to the Milky Way.
    t_atomic : float
        Gas temperature of atomic gas, K. The internal energy stays fixed, so T scales
        with the mean molecular weight.
    sigma_l : float
        Dissociating surface luminosity of the sheet, erg s^-1 cm^-2.
    pe_over_lw : float
        PE over LW luminosity of the stars, for the dust temperature of the analytic light.
    period : float
        Distance between the sheet and its image, cm.
    sigma_light : float
        LW surface luminosity of the light, erg s^-1 cm^-2, for the dust temperature of
        the analytic light; sigma_l if None.
    dz : float
        Grid spacing, cm.
    """

    def __init__(
        self,
        n_h,
        dust,
        t_atomic,
        sigma_l,
        pe_over_lw,
        period,
        dz,
        dust_temperature,
        sigma_light=None,
    ):
        self.n_h, self.dust, self.t_atomic = n_h, dust, t_atomic
        self.sigma_l, self.period = sigma_l, period
        self.sigma_light = sigma_l if sigma_light is None else sigma_light
        n = int(round(period / dz))
        self.z = (np.arange(n) + 0.5) * period / n
        self.dz = np.full(n, period / n)
        self.n = n
        rho = n_h * M_H / X_H
        self.rho = rho
        self.kappa = SIGMA_DUST_LW * dust * rho / (MU_H * M_PROTON)
        self.kappa_pe = SIGMA_DUST_PE * dust * rho / (MU_H * M_PROTON)
        self.mu, self.wmu = mu_nodes()
        col = n_h * self.dz
        self.lower = np.tril(np.ones((n, n))) * col[None, :]
        self.lower[np.diag_indices(n)] *= 0.5
        self.upper = np.triu(np.ones((n, n))) * col[None, :]
        self.upper[np.diag_indices(n)] *= 0.5
        self.full = np.ones((n, n)) * col[None, :]
        self.distances = [
            self.z,
            period - self.z,
            period + self.z,
            2.0 * period - self.z,
        ]
        self.light_times = None
        self.light_factor = np.ones((1, n))
        self.dust_temperature = dust_temperature
        self.pe_over_lw = pe_over_lw
        self.set_g0(None, None)

    def depth(self):
        """Depth of each grid point below the nearer of the two sheets, cm."""
        return np.minimum(self.z, self.period - self.z)

    def set_light(self, times_myr, depth_cm, q):
        """Use Q(depth, t) of a run: q has shape (len(times_myr), len(depth_cm))."""
        zz = self.depth()
        self.light_times = np.asarray(times_myr, float) * MYR
        self.light_factor = np.array([np.interp(zz, depth_cm, row) for row in q])

    def set_g0(self, times_myr, g0_rows, depth_cm=None):
        """Dust temperature from the Habing G0 of a run, or from the analytic light if None."""
        zz = self.depth()
        temp = self.t_atomic
        if g0_rows is None:
            u_lw = dust_only_sheet_light(
                zz, self.kappa, self.sigma_light, self.period, self.mu, self.wmu
            )
            u_pe = dust_only_sheet_light(
                zz,
                self.kappa_pe,
                self.sigma_light * self.pe_over_lw,
                self.period,
                self.mu,
                self.wmu,
            )
            g0 = C_LIGHT * (u_lw + u_pe) / HABING_FLUX
            self.g0_times = None
            self.t_dust = self.dust_temperature(temp, self.n_h, g0)[None, :]
            return
        self.g0_times = np.asarray(times_myr, float) * MYR
        self.t_dust = np.array(
            [
                self.dust_temperature(temp, self.n_h, np.interp(zz, depth_cm, row))
                for row in g0_rows
            ]
        )

    def _rows(self, times, rows, t):
        if times is None or len(rows) == 1:
            return rows[0]
        k = np.searchsorted(times, t)
        if k <= 0:
            return rows[0]
        if k >= len(times):
            return rows[-1]
        w = (t - times[k - 1]) / (times[k] - times[k - 1])
        return (1.0 - w) * rows[k - 1] + w * rows[k]

    def temperature(self, x):
        return self.t_atomic * mean_weight(x) / mean_weight(0.0)

    def formation(self, x, t):
        return formation_rate(
            self.temperature(x), self._rows(self.g0_times, self.t_dust, t), self.dust
        )

    def columns(self, x):
        up = self.lower @ x
        down = self.upper @ x
        total = np.sum(self.n_h * self.dz * x)
        return [up, down, total + up, total + down]

    def rate(self, x, t, cols=None):
        cols = self.columns(x) if cols is None else cols
        temp = self.temperature(x)
        n_part = self.rho / (mean_weight(x) * M_H)
        k = np.zeros(self.n)
        for d, n_col in zip(self.distances, cols):
            e = np.exp(-self.kappa * d[:, None] / self.mu[None, :])
            f = shielding(
                n_col[:, None] / self.mu[None, :], temp[:, None], n_part[:, None]
            )
            k += np.sum(self.wmu[None, :] * e * f, axis=1)
        q = self._rows(self.light_times, self.light_factor, t)
        return q * KAPPA_LW * self.sigma_l / 2.0 * k

    def rhs(self, t, x):
        x = np.clip(x, 1e-14, 0.5)
        return self.formation(x, t) * self.n_h * (1.0 - 2.0 * x) - self.rate(x, t) * x

    def jac(self, t, x):
        x = np.clip(x, 1e-14, 0.5)
        eps = 1e-6
        r = self.formation(x, t)
        dr = (self.formation(x * (1 + eps), t) - self.formation(x * (1 - eps), t)) / (
            2 * eps * x
        )
        k0 = self.rate(x, t)
        jac = np.diag(dr * self.n_h * (1.0 - 2.0 * x) - 2.0 * r * self.n_h - k0)
        cols = self.columns(x)
        mats = [self.lower, self.upper, self.full + self.lower, self.full + self.upper]
        jk = np.zeros((self.n, self.n))
        for s, mat in enumerate(mats):
            dn = 1e-4 * np.maximum(cols[s], 1e12)
            shifted = list(cols)
            shifted[s] = cols[s] + dn
            jk += ((self.rate(x, t, shifted) - k0) / dn)[:, None] * mat
        return jac - x[:, None] * jk

    def solve(self, x_init, times_myr, rtol=1e-6):
        t = np.asarray(times_myr, float) * MYR
        x0 = np.full(self.n, x_init)
        sol = solve_ivp(
            self.rhs,
            (0.0, t[-1]),
            x0,
            method="BDF",
            jac=self.jac,
            t_eval=t,
            rtol=rtol,
            atol=1e-14,
        )
        if sol.status != 0:
            raise RuntimeError(sol.message)
        return sol.y.T


def first_crossing(depth, value, level):
    """Depth where value first reaches level from below, log-linear; NaN if none or at the first point."""
    above = np.flatnonzero(value >= level)
    if above.size == 0 or above[0] == 0:
        return float("nan")
    j = above[0]
    return float(
        np.exp(
            np.interp(
                level,
                [value[j - 1], value[j]],
                [np.log(depth[j - 1]), np.log(depth[j])],
            )
        )
    )
