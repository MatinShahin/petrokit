"""Unit handling.

Every petrokit function works in oilfield units (psia, °F, ft, md, cp, bbl,
STB, scf, ppg, gpm and so on) and accepts plain floats. Each argument's unit is
stated in the docstring.

A :mod:`pint` quantity may be passed instead of a float. Functions decorated
with :func:`field_units` convert it to the expected oilfield unit and raise
``DimensionalityError`` when the dimension is wrong (for example, a length
passed as a pressure).

>>> from petrokit import Q_
>>> from petrokit.drilling import hydrostatic_pressure
>>> hydrostatic_pressure(Q_(1.44, "g/cm**3"), Q_(3000, "m"))   # doctest: +ELLIPSIS
6150.6...

Results are returned as plain floats, or dicts of floats, in oilfield units.
They can therefore be printed, tabulated and serialised directly, including
through the MCP server.
"""
from __future__ import annotations

import functools
import inspect

try:
    import pint

    ureg = pint.UnitRegistry()
    # Oilfield units that pint does not define out of the box
    ureg.define("ppg = pound / gallon")
    ureg.define("STB = barrel")
    ureg.define("rb = barrel")
    ureg.define("scf = foot ** 3")
    ureg.define("Mscf = 1000 * scf")
    ureg.define("MMscf = 1000000 * scf")
    ureg.define("lbf_per_100ft2 = pound_force / (100 * foot ** 2)")
    ureg.define("gpm = gallon / minute")
    ureg.define("BPD = barrel / day")
    Q_ = ureg.Quantity
except ImportError:  # pragma: no cover (pint is a required dependency; keep the module importable)
    pint = None
    ureg = None
    Q_ = None


def _to_magnitude(value, unit: str):
    if pint is not None and isinstance(value, pint.Quantity):
        return value.to(unit).magnitude
    return value


def field_units(**units: str):
    """Decorator: convert pint quantities given for the named arguments.

    ``@field_units(p="psi", T="degF")`` means that if ``p`` arrives as a pint
    quantity it is converted to psi, and ``T`` to °F. Plain floats pass through
    unchanged and are assumed to already be in those units.
    """

    def decorator(func):
        sig = inspect.signature(func)
        for name in units:
            if name not in sig.parameters:
                raise ValueError(f"{func.__name__} has no argument {name!r}")

        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            bound = sig.bind(*args, **kwargs)
            for name, unit in units.items():
                if name in bound.arguments:
                    bound.arguments[name] = _to_magnitude(bound.arguments[name], unit)
            return func(*bound.args, **bound.kwargs)

        wrapper.__field_units__ = dict(units)
        return wrapper

    return decorator


# Common conversions used across the package
R_FIELD = 10.7316  # psia ft3 / (lbmol °R)
DEG_R = 459.67  # offset from °F to °R
