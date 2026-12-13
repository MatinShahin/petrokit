"""Black-oil properties.

Correlations covered in McCain, *The Properties of Petroleum Fluids*, and in
Ahmed, *Reservoir Engineering Handbook* (crude-oil properties chapter).

Units: pressure psia, temperature °F, solution GOR scf/STB, Bo rb/STB,
viscosity cp, density lbm/ft3.
"""
from __future__ import annotations

import math

from ..units import field_units


def api_to_sg(api: float) -> float:
    """Oil specific gravity (water = 1) from API gravity."""
    return 141.5 / (api + 131.5)


def sg_to_api(gamma_o: float) -> float:
    """API gravity from oil specific gravity (water = 1)."""
    return 141.5 / gamma_o - 131.5


# ---------------------------------------------------------------- Standing (1947)
@field_units(T="degF")
def bubble_point_standing(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Bubble-point pressure, Standing (1947), psia.

    Args:
        Rs: solution GOR at the bubble point, scf/STB.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    a = 0.00091 * T - 0.0125 * api
    return 18.2 * ((Rs / gamma_g) ** 0.83 * 10.0**a - 1.4)


@field_units(p="psi", T="degF")
def solution_gor_standing(p: float, gamma_g: float, api: float, T: float) -> float:
    """Solution gas-oil ratio below the bubble point, Standing (1947), scf/STB.

    Args:
        p: pressure, psia (at or below the bubble point).
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    x = 0.0125 * api - 0.00091 * T
    return gamma_g * ((p / 18.2 + 1.4) * 10.0**x) ** 1.2048


@field_units(T="degF")
def oil_fvf_standing(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Saturated oil formation volume factor, Standing (1947), rb/STB.

    Args:
        Rs: solution GOR, scf/STB.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    gamma_o = api_to_sg(api)
    return 0.9759 + 0.000120 * (Rs * (gamma_g / gamma_o) ** 0.5 + 1.25 * T) ** 1.2


# ---------------------------------------------------------------- Vasquez & Beggs (1980)
def _vb_constants(api):
    if api <= 30:
        return (0.0362, 1.0937, 25.7240), (4.677e-4, 1.751e-5, -1.811e-8)
    return (0.0178, 1.1870, 23.9310), (4.670e-4, 1.100e-5, 1.337e-9)


@field_units(p="psi", T="degF")
def solution_gor_vasquez_beggs(p: float, gamma_g: float, api: float, T: float) -> float:
    """Solution GOR below the bubble point, Vasquez & Beggs (1980), scf/STB.

    ``gamma_g`` should be the gas gravity corrected to a 100 psig separator.

    Args:
        p: pressure, psia.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    (c1, c2, c3), _ = _vb_constants(api)
    return c1 * gamma_g * p**c2 * math.exp(c3 * api / (T + 459.67))


@field_units(T="degF")
def bubble_point_vasquez_beggs(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Bubble-point pressure, Vasquez & Beggs (1980) inverted, psia.

    Args:
        Rs: solution GOR at the bubble point, scf/STB.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    (c1, c2, c3), _ = _vb_constants(api)
    return (Rs / (c1 * gamma_g * math.exp(c3 * api / (T + 459.67)))) ** (1.0 / c2)


@field_units(T="degF")
def oil_fvf_vasquez_beggs(Rs: float, gamma_g: float, api: float, T: float) -> float:
    """Saturated oil FVF, Vasquez & Beggs (1980), rb/STB.

    Args:
        Rs: solution GOR, scf/STB.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    _, (c1, c2, c3) = _vb_constants(api)
    return 1.0 + c1 * Rs + (T - 60.0) * (api / gamma_g) * (c2 + c3 * Rs)


@field_units(p="psi", T="degF")
def oil_compressibility_vasquez_beggs(p: float, Rsb: float, gamma_g: float, api: float, T: float) -> float:
    """Undersaturated oil compressibility, Vasquez & Beggs (1980), 1/psi.

    Args:
        p: pressure, psia (above the bubble point).
        Rsb: solution GOR at the bubble point, scf/STB.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    return (-1433.0 + 5.0 * Rsb + 17.2 * T - 1180.0 * gamma_g + 12.61 * api) / (1e5 * p)


@field_units(p="psi", pb="psi", T="degF")
def oil_fvf_undersaturated(p: float, pb: float, Bob: float, Rsb: float, gamma_g: float,
                           api: float, T: float) -> float:
    """Oil FVF above the bubble point, rb/STB.

    Bo = Bob · exp(A · ln(pb / p)), A = 1e-5 (-1433 + 5 Rsb + 17.2 T - 1180 γg + 12.61 API)

    The Vasquez-Beggs compressibility varies as 1/p, so for near-dead oils with
    a very low bubble point (pb below a few hundred psia) taken to high
    pressure it over-compresses the oil and Bo can fall slightly below 1.0.
    In that case pass a measured compressibility to :func:`oil_properties`
    (argument ``co``).

    Args:
        p: pressure, psia (>= pb).
        pb: bubble-point pressure, psia.
        Bob: oil FVF at the bubble point, rb/STB.
        Rsb: solution GOR at the bubble point, scf/STB.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    a = 1e-5 * (-1433.0 + 5.0 * Rsb + 17.2 * T - 1180.0 * gamma_g + 12.61 * api)
    return Bob * math.exp(a * math.log(pb / p))


# ---------------------------------------------------------------- viscosity
@field_units(T="degF")
def dead_oil_viscosity_beggs_robinson(api: float, T: float) -> float:
    """Dead (gas-free) oil viscosity, Beggs & Robinson (1975), cp.

    Args:
        api: stock-tank oil gravity, °API.
        T: temperature, °F.
    """
    z = 3.0324 - 0.02023 * api
    x = 10.0**z * T**-1.163
    return 10.0**x - 1.0


def live_oil_viscosity_beggs_robinson(mu_od: float, Rs: float) -> float:
    """Saturated (live) oil viscosity, Beggs & Robinson (1975), cp.

    Args:
        mu_od: dead-oil viscosity, cp.
        Rs: solution GOR, scf/STB.
    """
    a = 10.715 * (Rs + 100.0) ** -0.515
    b = 5.44 * (Rs + 150.0) ** -0.338
    return a * mu_od**b


@field_units(p="psi", pb="psi")
def undersaturated_oil_viscosity_vasquez_beggs(p: float, pb: float, mu_ob: float) -> float:
    """Oil viscosity above the bubble point, Vasquez & Beggs (1980), cp.

    Args:
        p: pressure, psia (>= pb).
        pb: bubble-point pressure, psia.
        mu_ob: oil viscosity at the bubble point, cp.
    """
    m = 2.6 * p**1.187 * math.exp(-11.513 - 8.98e-5 * p)
    return mu_ob * (p / pb) ** m


def oil_density(Rs: float, gamma_g: float, api: float, Bo: float) -> float:
    """Reservoir oil density by mass balance, lbm/ft3.

    ρo = (62.4 γo + 0.0136 Rs γg) / Bo

    Args:
        Rs: solution GOR, scf/STB.
        gamma_g: gas specific gravity (air = 1).
        api: stock-tank oil gravity, °API.
        Bo: oil FVF, rb/STB.
    """
    return (62.4 * api_to_sg(api) + 0.0136 * Rs * gamma_g) / Bo


# ---------------------------------------------------------------- one-call summary
@field_units(p="psi", T="degF")
def oil_properties(p: float, T: float, api: float, gamma_g: float, Rsb: float,
                   method: str = "standing", co: float | None = None) -> dict:
    """Black-oil properties at one pressure, saturated or undersaturated.

    The bubble point is computed from ``Rsb``. Below it, Rs and Bo come from the
    chosen correlation; above it, Rs = Rsb and Bo, viscosity are extended with
    Vasquez-Beggs undersaturated relations.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        api: stock-tank oil gravity, °API.
        gamma_g: gas specific gravity (air = 1).
        Rsb: solution GOR at the bubble point (initial GOR), scf/STB.
        method: ``"standing"`` or ``"vasquez_beggs"`` for pb, Rs and Bo.
        co: measured undersaturated oil compressibility, 1/psi (optional). When
            given, Bo above pb is Bob·exp(-co (p - pb)) instead of the
            Vasquez-Beggs relation.

    Returns:
        dict with pb, Rs, Bo, co (above pb only), viscosity and density.
    """
    if method == "standing":
        pb_fn, rs_fn, bo_fn = bubble_point_standing, solution_gor_standing, oil_fvf_standing
    elif method == "vasquez_beggs":
        pb_fn, rs_fn, bo_fn = bubble_point_vasquez_beggs, solution_gor_vasquez_beggs, oil_fvf_vasquez_beggs
    else:
        raise ValueError("method must be 'standing' or 'vasquez_beggs'")

    pb = pb_fn(Rsb, gamma_g, api, T)
    mu_od = dead_oil_viscosity_beggs_robinson(api, T)
    if p <= pb:
        rs = rs_fn(p, gamma_g, api, T)
        bo = bo_fn(rs, gamma_g, api, T)
        mu = live_oil_viscosity_beggs_robinson(mu_od, rs)
        co = None
        state = "saturated"
    else:
        rs = Rsb
        bob = bo_fn(Rsb, gamma_g, api, T)
        if co is not None:
            bo = bob * math.exp(-co * (p - pb))
        else:
            bo = oil_fvf_undersaturated(p, pb, bob, Rsb, gamma_g, api, T)
        mu_ob = live_oil_viscosity_beggs_robinson(mu_od, Rsb)
        mu = undersaturated_oil_viscosity_vasquez_beggs(p, pb, mu_ob)
        co = co if co is not None else oil_compressibility_vasquez_beggs(p, Rsb, gamma_g, api, T)
        state = "undersaturated"
    return {
        "state": state,
        "pb_psia": pb,
        "Rs_scf_STB": rs,
        "Bo_rb_STB": bo,
        "co_1_psi": co,
        "mu_od_cp": mu_od,
        "mu_o_cp": mu,
        "density_lbm_ft3": oil_density(rs, gamma_g, api, bo),
    }
