###############################################################################
# This file is part of SWIFT.
# Copyright (c) 2025 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
#               2025 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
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
##############################################################################
"""Semi-analytic Hugoniots of porous Tillotson iron with the epsilon-alpha model.

Rankine-Hugoniot jump conditions with the bulk pressure P = P_s(alpha rho, u) /
alpha and alpha(eps_m), eps_m = ln(rho_00 / rho) - Gamma_s0 / c_s0^2 u, as in
SWIFT. SI units, initial state at rest with P = u = 0.
"""

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
import yaml
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ALPHA_0 = {"fig1": 4.0, "fig1_original": 4.0, "table4": 1.82, "table2": 1.35}


@dataclass(frozen=True)
class Tillotson:
    rho_0: float
    a: float
    b: float
    A: float
    B: float
    u_0: float
    u_iv: float
    u_cv: float
    alpha: float
    beta: float
    eta_min: float
    eta_zero: float


@dataclass(frozen=True)
class EpsilonAlpha:
    alpha_0: float
    eps_e: float
    kappa: float
    alpha_X: float
    chi: float
    c_s0: float
    Gamma_s0: float


def load_tillotson(file_name):
    with open(file_name) as f:
        params = yaml.safe_load(f)["Tillotson"]
    return Tillotson(
        **{k: float(params[k]) for k in Tillotson.__dataclass_fields__}
    )


def load_epsilon_alpha(file_name, alpha_0):
    with open(file_name) as f:
        params = yaml.safe_load(f)["PorosityEpsilonAlpha"]
    return EpsilonAlpha(
        alpha_0=alpha_0,
        eps_e=float(params["eps_e"]),
        kappa=float(params["kappa"]),
        alpha_X=float(params["alpha_X"]),
        chi=float(params.get("chi", -1)),
        c_s0=float(params["c_s0"]),
        Gamma_s0=float(params["Gamma_s0"]),
    )


def load_case(case):
    return (
        load_tillotson("Til_iron_eos_params.yml"),
        load_epsilon_alpha(f"Til_iron_mat_params_{case}.yml", ALPHA_0[case]),
    )


def til_pressure(rho, u, til):
    eta = rho / til.rho_0
    mu = eta - 1
    nu = 1 / eta - 1
    w = u / (til.u_0 * eta**2) + 1

    P_c = (til.a + til.b / w) * rho * u + til.A * mu + til.B * mu**2
    P_c = np.where(eta < til.eta_zero, 0.0, P_c)
    P_c = np.where(
        (til.eta_zero <= eta) & (eta < til.eta_min),
        P_c * (eta - til.eta_zero) / (til.eta_min - til.eta_zero),
        P_c,
    )

    P_e = til.a * rho * u + (
        til.b * rho * u / w + til.A * mu * np.exp(-til.beta * nu)
    ) * np.exp(-til.alpha * nu**2)

    P_h = ((u - til.u_iv) * P_e + (til.u_cv - u) * P_c) / (til.u_cv - til.u_iv)
    return np.where(
        (eta > 1) | (u < til.u_iv), P_c, np.where(til.u_cv < u, P_e, P_h)
    )


@lru_cache
def elastic_solution(ea):
    def rhs(_, alpha):
        c_ratio = 1 + (alpha - 1) / (ea.alpha_0 - 1) * (ea.chi - 1)
        return alpha * (1 - c_ratio**2)

    return solve_ivp(
        rhs, (0, ea.eps_e), [ea.alpha_0], rtol=1e-12, atol=1e-14, dense_output=True
    ).sol


def distension(eps, ea):
    eps = np.asarray(eps, dtype=float)
    if ea.alpha_0 == 1:
        return np.ones_like(eps)

    alpha_e = ea.alpha_0
    alpha_elastic = np.full_like(eps, ea.alpha_0)
    if ea.eps_e < 0:
        sol = elastic_solution(ea)
        alpha_e = sol(ea.eps_e)[0]
        alpha_elastic = sol(np.clip(eps, ea.eps_e, 0))[0]
    if alpha_e <= ea.alpha_X:
        raise ValueError("alpha_e must exceed alpha_X")

    eps_X = ea.eps_e + np.log(ea.alpha_X / alpha_e) / ea.kappa
    alpha_exp = alpha_e * np.exp(ea.kappa * (eps - ea.eps_e))
    if ea.alpha_X == 1:
        alpha_pow = np.ones_like(eps)
    else:
        s = np.sqrt(ea.alpha_X - 1) + ea.kappa * ea.alpha_X * (eps - eps_X) / (
            2 * np.sqrt(ea.alpha_X - 1)
        )
        alpha_pow = np.where(s > 0, 1 + s**2, 1.0)
    return np.where(
        eps > ea.eps_e, alpha_elastic, np.where(eps >= eps_X, alpha_exp, alpha_pow)
    )


def bulk_state(rho, u, til, ea):
    rho_00 = til.rho_0 / ea.alpha_0
    eps = np.log(rho_00 / rho) - ea.Gamma_s0 / ea.c_s0**2 * u
    alpha = np.clip(distension(eps, ea), 1.0, ea.alpha_0)
    return np.maximum(til_pressure(alpha * rho, u, til) / alpha, 0.0), alpha


def rayleigh_state(rho, P, ref, til, ea):
    u = ref["u"] + 0.5 * (P + ref["P"]) * (1 / ref["rho"] - 1 / rho)
    P_model, alpha = bulk_state(rho, u, til, ea)
    return P_model, alpha, u


def jump(P, ref, til, ea):
    """State behind a shock of pressure P running into the state ref."""
    rhos = ref["rho"] * (1 + np.geomspace(1e-9, 3 * til.rho_0 / ref["rho"], 20000))
    g = rayleigh_state(rhos, P, ref, til, ea)[0] - P
    i = np.argmax(g >= 0)
    if g[i] < 0:
        raise ValueError(f"No Hugoniot state at P = {P:g} Pa")
    rho = brentq(
        lambda r: rayleigh_state(r, P, ref, til, ea)[0] - P,
        rhos[i - 1] if i > 0 else ref["rho"],
        rhos[i],
        xtol=1e-12 * ref["rho"],
    )
    _, alpha, u = rayleigh_state(rho, P, ref, til, ea)
    dV = 1 / ref["rho"] - 1 / rho
    return {
        "rho": rho,
        "P": P,
        "u": u,
        "alpha": alpha,
        "v": ref["v"] + np.sqrt((P - ref["P"]) * dV),
        "U_s": ref["v"] + np.sqrt((P - ref["P"]) / dV) / ref["rho"],
    }


def initial_state(til, ea):
    return {"rho": til.rho_0 / ea.alpha_0, "P": 0.0, "u": 0.0, "v": 0.0, "alpha": ea.alpha_0}


def elastic_limit(til, ea):
    """Elastic precursor state at eps_m = eps_e, or None without an elastic regime."""
    if ea.eps_e == 0:
        return None
    ref = initial_state(til, ea)
    rho_00 = ref["rho"]

    def u_of_rho(rho):
        dV = 1 / rho_00 - 1 / rho
        return brentq(lambda u: u - 0.5 * bulk_state(rho, u, til, ea)[0] * dV, 0, 1e6)

    def strain(rho):
        return np.log(rho_00 / rho) - ea.Gamma_s0 / ea.c_s0**2 * u_of_rho(rho) - ea.eps_e

    rho = brentq(strain, rho_00 * (1 + 1e-6), rho_00 * np.exp(-2 * ea.eps_e))
    u = u_of_rho(rho)
    return jump(2 * u / (1 / rho_00 - 1 / rho), ref, til, ea)


def hugoniot_state(P, til, ea):
    """Shocked state at pressure P, with a two-wave structure when the elastic
    precursor outruns the compaction shock."""
    ref = initial_state(til, ea)
    elastic = elastic_limit(til, ea)
    if elastic is None or P <= elastic["P"]:
        return jump(P, ref, til, ea)
    state = jump(P, elastic, til, ea)
    if state["U_s"] < elastic["U_s"]:
        return state
    return jump(P, ref, til, ea)


def hugoniot(P, til, ea):
    states = [hugoniot_state(p, til, ea) for p in P]
    return {k: np.array([s[k] for s in states]) for k in states[0]}


def release_speed(state, til):
    """Isentropic sound speed of the shocked non-porous flyer."""
    rho, u, d = state["rho"], state["u"], 1e-6
    dP_drho = (til_pressure(rho * (1 + d), u, til) - til_pressure(rho * (1 - d), u, til)) / (2 * d * rho)
    du = d * max(u, 1e3)
    dP_du = (til_pressure(rho, u + du, til) - til_pressure(rho, u - du, til)) / (2 * du)
    return np.sqrt(dP_drho + state["P"] / rho**2 * dP_du)


def impact(v_imp, til, ea):
    """Impedance match of a non-porous flyer at speed v_imp into the target."""
    flyer = replace(ea, alpha_0=1.0)
    flyer_ref = initial_state(til, flyer)

    def mismatch(P):
        return hugoniot_state(P, til, ea)["v"] + jump(P, flyer_ref, til, flyer)["v"] - v_imp

    P = brentq(mismatch, 1e6, 1e12, xtol=1e2)
    return hugoniot_state(P, til, ea), jump(P, flyer_ref, til, flyer)
