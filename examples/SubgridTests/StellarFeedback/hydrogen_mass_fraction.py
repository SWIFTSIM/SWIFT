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


def _model_name(cooling_model):
    """Return the cooling model attribute as a plain string, or "" when absent."""
    if cooling_model is None:
        return ""
    if isinstance(cooling_model, bytes):
        return cooling_model.decode()
    return str(cooling_model)


def read_hydrogen_mass_fraction(parameters, cooling_model, override=None):
    """Return (X_H, source) of the cooling module of the run.

    A key recorded as -1 means "take the library's value". The library
    gives 0.76 in geajay modes 1 to 4. In geajay mode 0 it gives the hydrogen
    fraction of the Cloudy table, which this script cannot read, so the script
    stops and asks for --hydrogen-mass-fraction. A value that is not a finite
    number stops the script: a NaN must never turn into the default.

    @param parameters Snapshot parameter dictionary (metadata.parameters).
    @param cooling_model "Cooling Model" attribute of the SubgridScheme group
           ("geajay" for mode 0, "geajay1" to "geajay4", or a Grackle name).
    @param override X_H given on the command line, or None.
    """
    if override is not None:
        return (
            _checked_fraction(override, "--hydrogen-mass-fraction"),
            "--hydrogen-mass-fraction",
        )
    model = _model_name(cooling_model)
    recorded_negative = False
    for key in HYDROGEN_FRACTION_KEYS:
        raw = parameters.get(key)
        if raw is None:
            continue
        value = float(raw)
        if math.isfinite(value) and value < 0.0:
            recorded_negative = True
            continue
        return _checked_fraction(value, key), key
    if model == "geajay":
        raise ValueError(
            "geajay mode 0 snapshot: the library takes the hydrogen mass fraction of "
            "the Cloudy table, which this script cannot read (the snapshot records "
            "-1 or no value). Give it with --hydrogen-mass-fraction."
        )
    if recorded_negative:
        origin = (
            f"the snapshot records -1, the library takes {DEFAULT_HYDROGEN_MASS_FRACTION} "
            f"in {model or 'this cooling model'}"
        )
    else:
        origin = f"no hydrogen mass fraction key in the snapshot, cooling model {model or 'unknown'}"
    return (
        DEFAULT_HYDROGEN_MASS_FRACTION,
        f"default {DEFAULT_HYDROGEN_MASS_FRACTION} ({origin})",
    )
