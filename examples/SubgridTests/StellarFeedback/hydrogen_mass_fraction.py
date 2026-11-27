"""Hydrogen mass fraction of a run, shared by the HII region check scripts."""

import math

# Keys of the cooling module that hold the hydrogen mass fraction, in the order tried.
HYDROGEN_FRACTION_KEYS = (
    "GrackleCooling:HydrogenFractionByMass",
    "GeajayCooling:hydrogen_mass_fraction",
)

# The library value of geajay modes 1 to 4, and the value of the Grackle examples.
DEFAULT_HYDROGEN_MASS_FRACTION = 0.76


def _checked_fraction(value, origin):
    """Return value as a float after checking that it is a finite fraction in (0, 1].

    @param value Value to check.
    @param origin Where the value was read, for the error message.
    """
    fraction = float(value)
    if not math.isfinite(fraction) or not 0.0 < fraction <= 1.0:
        raise ValueError(
            f"hydrogen mass fraction {value!r} from {origin} is not in (0, 1]"
        )
    return fraction


def read_hydrogen_mass_fraction(parameters, override=None):
    """Return (X_H, source) of the cooling module of the run.

    A key left at a negative value (geajay: "take the library's value") or absent
    gives DEFAULT_HYDROGEN_MASS_FRACTION. A value that is not a finite number
    stops the script: a NaN must never turn into the default.

    @param parameters Snapshot parameter dictionary (metadata.parameters).
    @param override X_H given on the command line, or None.
    """
    if override is not None:
        return (
            _checked_fraction(override, "--hydrogen-mass-fraction"),
            "--hydrogen-mass-fraction",
        )
    for key in HYDROGEN_FRACTION_KEYS:
        raw = parameters.get(key)
        if raw is None:
            continue
        value = float(raw)
        if math.isfinite(value) and value < 0.0:
            continue
        return _checked_fraction(value, key), key
    return (
        DEFAULT_HYDROGEN_MASS_FRACTION,
        f"default {DEFAULT_HYDROGEN_MASS_FRACTION} (the snapshot records no hydrogen mass fraction)",
    )
