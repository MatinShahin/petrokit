"""Additional black-oil correlations: Glaso (1980), Petrosky & Farshad (1993)
and Al-Marhoun (1988). Useful for North Sea, Gulf of Mexico and Middle East
crudes respectively (McCain, *The Properties of Petroleum Fluids*; Ahmed,
*Reservoir Engineering Handbook*).

Units: pressure psia, temperature °F, Rs scf/STB, Bo rb/STB.
"""
from __future__ import annotations

import math

from ..units import field_units
from .oil import api_to_sg


@field_units(T="degF")
def bubble_point_glaso(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Bubble-point pressure, Glaso (1980), psia.

    pb* = (Rs/γg)^0.816 T^0.172 / API^0.989
    log pb = 1.7669 + 1.7447 log pb* - 0.30218 (log pb*)²

    Args:
        Rs: solution GOR at the bubble point, scf/STB.
        gamma_g: gas specific gravity.
        api: oil gravity, °API.
        T: temperature, °F.
    """
    pstar = (Rs / gamma_g) ** 0.816 * T**0.172 / api**0.989
    lp = math.log10(pstar)
    return 10.0 ** (1.7669 + 1.7447 * lp - 0.30218 * lp * lp)


@field_units(T="degF")
def oil_fvf_glaso(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Saturated oil FVF, Glaso (1980), rb/STB.

    Bob* = Rs (γg/γo)^0.526 + 0.968 T
    log(Bo - 1) = -6.58511 + 2.91329 log Bob* - 0.27683 (log Bob*)²
    """
    bstar = Rs * (gamma_g / api_to_sg(api)) ** 0.526 + 0.968 * T
    lb = math.log10(bstar)
    return 1.0 + 10.0 ** (-6.58511 + 2.91329 * lb - 0.27683 * lb * lb)


@field_units(T="degF")
def bubble_point_petrosky_farshad(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Bubble-point pressure, Petrosky & Farshad (1993), psia (Gulf of Mexico crudes).

    pb = 112.727 [Rs^0.5774 / γg^0.8439 · 10^X - 12.340],
    X = 4.561e-5 T^1.3911 - 7.916e-4 API^1.5410
    """
    x = 4.561e-5 * T**1.3911 - 7.916e-4 * api**1.5410
    return 112.727 * (Rs**0.5774 / gamma_g**0.8439 * 10.0**x - 12.340)


@field_units(T="degF")
def oil_fvf_petrosky_farshad(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Saturated oil FVF, Petrosky & Farshad (1993), rb/STB.

    Bo = 1.0113 + 7.2046e-5 [Rs^0.3738 (γg^0.2914 / γo^0.6265) + 0.24626 T^0.5371]^3.0936
    """
    go = api_to_sg(api)
    return 1.0113 + 7.2046e-5 * (Rs**0.3738 * gamma_g**0.2914 / go**0.6265 + 0.24626 * T**0.5371) ** 3.0936


@field_units(T="degF")
def bubble_point_al_marhoun(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Bubble-point pressure, Al-Marhoun (1988), psia (Middle East crudes).

    pb = 5.38088e-3 Rs^0.715082 γg^-1.87784 γo^3.1437 T_R^1.32657
    """
    return 5.38088e-3 * Rs**0.715082 * gamma_g**-1.87784 * api_to_sg(api) ** 3.1437 * (T + 459.67) ** 1.32657


@field_units(T="degF")
def oil_fvf_al_marhoun(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Saturated oil FVF, Al-Marhoun (1988), rb/STB.

    F = Rs^0.74239 γg^0.323294 γo^-1.20204
    Bo = 0.497069 + 0.862963e-3 T_R + 0.182594e-2 F + 0.318099e-5 F²
    """
    f = Rs**0.74239 * gamma_g**0.323294 * api_to_sg(api) ** -1.20204
    return 0.497069 + 0.862963e-3 * (T + 459.67) + 0.182594e-2 * f + 0.318099e-5 * f * f
