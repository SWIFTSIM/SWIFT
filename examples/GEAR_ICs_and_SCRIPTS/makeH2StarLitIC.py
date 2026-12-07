"""Initial conditions of the star-lit molecular box: one star in a uniform periodic box."""

import argparse

import numpy as np

import h2_fixture_common as common

X_H = 0.76  # hydrogen mass fraction


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--level", type=int, default=5, help="N = (2**level)**3 gas particles"
    )
    p.add_argument("--rho", type=float, default=1e3, help="Density in atom/cm3")
    p.add_argument(
        "--n_hydrogen",
        type=float,
        default=None,
        help="Hydrogen density in cm^-3 (X_H = 0.76); replaces --rho",
    )
    p.add_argument("--mass", type=float, default=0.1, help="Gas particle mass in Msun")
    p.add_argument("--star_mass", type=float, default=29.7, help="Star mass in Msun")
    p.add_argument(
        "--shift",
        type=float,
        default=0.0,
        help="Shift of the gas in glass cells, to sample other particle positions around the star",
    )
    p.add_argument("--h2_ratio", type=float, default=3e-4, help="nH2 / nH of the gas")
    p.add_argument("-o", dest="out", default="ICs_isrf_h2_star_lit.hdf5")
    p.add_argument(
        "--fixture",
        default="fixture.json",
        help="Fixture file to write; empty for none",
    )
    o = p.parse_args()

    rho_atom = o.rho if o.n_hydrogen is None else o.n_hydrogen / X_H
    box, pos, n = common.box_positions(o.level, o.mass, rho_atom)
    # The shift runs along a generic direction, not along a box axis.
    pos = (pos + o.shift * box / 2**o.level * np.array([1.0, 0.37, 0.71])) % box
    m = o.mass * common.MSUN_CGS / common.UNIT_MASS_CGS
    rho = rho_atom * common.M_PROTON_CGS * common.KPC_CGS**3 / common.UNIT_MASS_CGS
    star = np.full([1, 3], box / 2)
    common.write_ic(
        o.out,
        box,
        pos,
        np.full(n, m),
        np.full(n, rho),
        np.zeros([n, 3]),
        star,
        o.star_mass,
    )
    n_h = X_H * rho_atom
    if o.fixture:
        common.write_fixture(
            o.fixture,
            kind="star_lit",
            box_kpc=box,
            star_kpc=star[0].tolist(),
            n_hydrogen_cm3=n_h,
            n_h2_cm3=o.h2_ratio * n_h,
            h2_ratio=o.h2_ratio,
            n_gas=n,
        )
    print(f"Box {box:.4f} kpc, {n} gas particles, n_H2 = {o.h2_ratio * n_h:.3g} cm^-3")


if __name__ == "__main__":
    main()
