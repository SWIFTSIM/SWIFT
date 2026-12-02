"""
Background evolution of a decaying cold dark matter cosmology, solving the
same equations as SWIFT (see the documentation of the model).

The densities of the decaying dark matter (dcdm) and of its decay products,
the dark radiation (dr), follow

  d(rho_dcdm)/dt = -3 H rho_dcdm - Gamma rho_dcdm,
  d(rho_dr)/dt   = -4 H rho_dr   + Gamma rho_dcdm,

with H the Hubble rate including both species. The initial dcdm density is
found by shooting such that Omega_dcdm(a=1) + Omega_dr(a=1) = Omega_dcdmdr_0.
As in SWIFT, Omega_dcdm(a) and Omega_dr(a) denote the densities relative to
the present-day critical density rescaled by a^3 and a^4 respectively.
"""

import re
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# Start of the integration (no dark radiation yet), as in SWIFT
A_START = 1e-5


def read_cosmology_parameters(filename):
    """Read the Cosmology section of a SWIFT parameter file."""
    params = {}
    in_section = False
    for line in open(filename):
        line = line.split("#")[0].rstrip()
        if not line.strip():
            continue
        if not line.startswith(" "):
            in_section = line.startswith("Cosmology:")
            continue
        if in_section:
            m = re.match(r"\s*(\w+):\s*(\S+)", line)
            if m:
                params[m.group(1)] = float(m.group(2))
    return params


class DecayingDMCosmology:
    """Background of a decaying dark matter cosmology (H0 = 1 units)."""

    def __init__(self, params):
        self.Omega_cdm = params.get("Omega_cdm", 0.0)
        self.Omega_b = params["Omega_b"]
        self.Omega_lambda = params["Omega_lambda"]
        self.Omega_r = params.get("Omega_r", 0.0)
        self.Omega_dcdmdr_0 = params.get("Omega_dcdmdr_0", 0.0)
        self.h = params["h"]
        self.a_begin = params["a_begin"]
        self.a_end = params["a_end"]
        # Decay rate in units of H0 (the parameter is in km/s/Mpc)
        self.Gamma = params.get("Gamma_dcdm", 0.0) / (100.0 * self.h)
        # Closure, as in SWIFT
        self.Omega_k = 1.0 - (
            self.Omega_cdm
            + self.Omega_b
            + self.Omega_r
            + self.Omega_lambda
            + self.Omega_dcdmdr_0
        )

        if self.Omega_dcdmdr_0 > 0.0:
            self.Omega_dcdm_ini = brentq(
                lambda O: self._closure(O), 0.0, 10.0, xtol=1e-13
            )
            self._sol = self._integrate(self.Omega_dcdm_ini, dense=True)
        else:
            self.Omega_dcdm_ini = 0.0
            self._sol = None

    def _E(self, a, Omega_dcdm, Omega_dr):
        Omega_m = self.Omega_cdm + self.Omega_b + Omega_dcdm
        Omega_rad = self.Omega_r + Omega_dr
        return np.sqrt(
            Omega_m * a**-3
            + Omega_rad * a**-4
            + self.Omega_k * a**-2
            + self.Omega_lambda
        )

    def _rhs(self, log_a, y):
        a = np.exp(log_a)
        E = self._E(a, y[0] * a**3, y[1] * a**4)
        g = self.Gamma / E
        return [-(3.0 + g) * y[0], -4.0 * y[1] + g * y[0]]

    def _integrate(self, Omega_dcdm_ini, dense=False):
        return solve_ivp(
            self._rhs,
            (np.log(A_START), 0.0),
            [Omega_dcdm_ini / A_START**3, 0.0],
            method="DOP853",
            rtol=1e-12,
            atol=1e-30,
            dense_output=dense,
        )

    def _closure(self, Omega_dcdm_ini):
        sol = self._integrate(Omega_dcdm_ini)
        return sol.y[0, -1] + sol.y[1, -1] - self.Omega_dcdmdr_0

    def Omega_dcdm(self, a):
        """Decaying dark matter density parameter (times a^3) at a."""
        if self._sol is None:
            return np.zeros_like(np.asarray(a, dtype=float))
        a = np.clip(np.asarray(a, dtype=float), A_START, 1.0)
        return self._sol.sol(np.log(a))[0] * a**3

    def Omega_dr(self, a):
        """Dark radiation density parameter (times a^4) at a."""
        if self._sol is None:
            return np.zeros_like(np.asarray(a, dtype=float))
        a = np.clip(np.asarray(a, dtype=float), A_START, 1.0)
        return self._sol.sol(np.log(a))[1] * a**4

    def E(self, a):
        """Hubble rate in units of H0."""
        return self._E(a, self.Omega_dcdm(a), self.Omega_dr(a))

    def particle_density(self, a, baryons_in_dm=True):
        """Density parameter represented by the dark matter particles."""
        return (
            self.Omega_cdm
            + self.Omega_dcdm(a)
            + (self.Omega_b if baryons_in_dm else 0.0)
        )

    def mass_factor(self, a, a_ref, baryons_in_dm=True):
        """Ratio of the dark matter particle masses at a and at a_ref."""
        return self.particle_density(a, baryons_in_dm) / self.particle_density(
            a_ref, baryons_in_dm
        )
