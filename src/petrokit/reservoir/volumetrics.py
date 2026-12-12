"""Volumetric hydrocarbons in place (Ahmed, *Reservoir Engineering Handbook*).

Units: area acres, thickness ft, porosity and saturation fractions,
Boi rb/STB, Bgi ft3/scf.
"""
from __future__ import annotations

from ..units import field_units


@field_units(area="acre", h="ft")
def ooip(area: float, h: float, porosity: float, swi: float, Boi: float) -> float:
    """Original oil in place, STB.

    N = 7758 · A · h · φ · (1 - Swi) / Boi

    Args:
        area: drainage area, acres.
        h: net pay thickness, ft.
        porosity: porosity, fraction.
        swi: initial water saturation, fraction.
        Boi: initial oil FVF, rb/STB.
    """
    return 7758.0 * area * h * porosity * (1.0 - swi) / Boi


@field_units(area="acre", h="ft")
def ogip(area: float, h: float, porosity: float, swi: float, Bgi: float) -> float:
    """Original gas in place, scf.

    G = 43560 · A · h · φ · (1 - Swi) / Bgi

    Args:
        area: drainage area, acres.
        h: net pay thickness, ft.
        porosity: porosity, fraction.
        swi: initial water saturation, fraction.
        Bgi: initial gas FVF, ft3/scf.
    """
    return 43560.0 * area * h * porosity * (1.0 - swi) / Bgi


def gas_recovery_factor_volumetric(Bgi: float, Bga: float) -> float:
    """Recovery factor of a volumetric (no water drive) gas reservoir.

    RF = 1 - Bgi / Bga

    Args:
        Bgi: gas FVF at initial pressure, ft3/scf.
        Bga: gas FVF at abandonment pressure, ft3/scf.
    """
    return 1.0 - Bgi / Bga
