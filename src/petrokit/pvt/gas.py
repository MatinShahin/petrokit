"""Natural-gas properties.

Methods covered in McCain, *The Properties of Petroleum Fluids*, and in
Ahmed, *Reservoir Engineering Handbook* (gas properties chapter).

Units: pressure psia, temperature °F, density lbm/ft3, viscosity cp.
"""
from __future__ import annotations

import math

from scipy.optimize import brentq

from ..units import DEG_R, R_FIELD, field_units

AIR_MW = 28.9625


def _check_positive(**kw):
    for k, v in kw.items():
        if v <= 0:
            raise ValueError(f"{k} must be positive, got {v}")


# ---------------------------------------------------------------- pseudo-criticals
def pseudocritical_sutton(gamma_g: float) -> dict:
    """Pseudo-critical properties from gas specific gravity (Sutton, 1985).

    Args:
        gamma_g: gas specific gravity (air = 1).

    Returns:
        dict with ``Tpc_R`` (°R) and ``Ppc_psia`` (psia).
    """
    _check_positive(gamma_g=gamma_g)
    tpc = 169.2 + 349.5 * gamma_g - 74.0 * gamma_g**2
    ppc = 756.8 - 131.0 * gamma_g - 3.6 * gamma_g**2
    return {"Tpc_R": tpc, "Ppc_psia": ppc}


def pseudocritical_standing(gamma_g: float, condensate: bool = False) -> dict:
    """Pseudo-critical properties from gas gravity (Standing, 1977).

    Args:
        gamma_g: gas specific gravity (air = 1).
        condensate: use the gas-condensate (wet gas) curve instead of the
            natural-gas (dry gas) curve.

    Returns:
        dict with ``Tpc_R`` (°R) and ``Ppc_psia`` (psia).
    """
    _check_positive(gamma_g=gamma_g)
    if condensate:
        tpc = 187.0 + 330.0 * gamma_g - 71.5 * gamma_g**2
        ppc = 706.0 - 51.7 * gamma_g - 11.1 * gamma_g**2
    else:
        tpc = 168.0 + 325.0 * gamma_g - 12.5 * gamma_g**2
        ppc = 677.0 + 15.0 * gamma_g - 37.5 * gamma_g**2
    return {"Tpc_R": tpc, "Ppc_psia": ppc}


def wichert_aziz(Tpc_R: float, Ppc_psia: float, y_h2s: float = 0.0, y_co2: float = 0.0) -> dict:
    """Correct pseudo-criticals for sour gas (Wichert & Aziz, 1972).

    Args:
        Tpc_R: pseudo-critical temperature, °R.
        Ppc_psia: pseudo-critical pressure, psia.
        y_h2s: mole fraction H2S.
        y_co2: mole fraction CO2.

    Returns:
        ``{"Tpc_R", "Ppc_psia", "epsilon_R"}`` (corrected values).
    """
    a = y_h2s + y_co2
    b = y_h2s
    eps = 120.0 * (a**0.9 - a**1.6) + 15.0 * (b**0.5 - b**4.0)
    tpc = Tpc_R - eps
    ppc = Ppc_psia * tpc / (Tpc_R + b * (1.0 - b) * eps)
    return {"Tpc_R": tpc, "Ppc_psia": ppc, "epsilon_R": eps}


# ---------------------------------------------------------------- z-factor
_DAK = (0.3265, -1.0700, -0.5339, 0.01569, -0.05165, 0.5475, -0.7361, 0.1844, 0.1056, 0.6134, 0.7210)


def z_factor_dak(Tpr: float, Ppr: float) -> float:
    """Gas compressibility factor, Dranchuk & Abou-Kassem (1975).

    An 11-constant fit of the Standing-Katz chart, solved here for the reduced
    density with Brent's method. Valid roughly for 1.0 < Tpr <= 3.0 and
    0.2 <= Ppr < 30. Least reliable next to the critical point
    (Tpr < 1.1 with 1 < Ppr < 2), where the chart is steepest and DAK and
    Hall-Yarborough can differ by more than 10%; reservoir gases are rarely
    there (Tpr is usually above 1.3).

    Args:
        Tpr: pseudo-reduced temperature.
        Ppr: pseudo-reduced pressure.

    Returns:
        z, dimensionless.
    """
    _check_positive(Tpr=Tpr)
    if Ppr <= 0:
        return 1.0
    A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11 = _DAK
    t = Tpr
    c1 = A1 + A2 / t + A3 / t**3 + A4 / t**4 + A5 / t**5
    c2 = A6 + A7 / t + A8 / t**2
    c3 = A9 * (A7 / t + A8 / t**2)

    def z_of_rho(rho):
        return (
            1.0
            + c1 * rho
            + c2 * rho**2
            - c3 * rho**5
            + A10 * (1.0 + A11 * rho**2) * (rho**2 / t**3) * math.exp(-A11 * rho**2)
        )

    # Solve for the reduced density rho_r = 0.27 Ppr / (z Tpr).
    def f(rho):
        return z_of_rho(rho) * rho - 0.27 * Ppr / t

    rho = brentq(f, 1e-12, 3.0, xtol=1e-14, maxiter=500)
    return float(z_of_rho(rho))


def z_factor_hall_yarborough(Tpr: float, Ppr: float) -> float:
    """Gas compressibility factor, Hall & Yarborough (1973).

    Based on the Starling-Carnahan equation of state, solved for the reduced
    density parameter Y. Like DAK, least reliable for Tpr < 1.1 with
    1 < Ppr < 2 (see :func:`z_factor_dak`).

    Args:
        Tpr: pseudo-reduced temperature.
        Ppr: pseudo-reduced pressure.

    Returns:
        z, dimensionless.
    """
    _check_positive(Tpr=Tpr)
    if Ppr <= 0:
        return 1.0
    t = 1.0 / Tpr
    A = 0.06125 * t * math.exp(-1.2 * (1.0 - t) ** 2)
    B = 14.76 * t - 9.76 * t**2 + 4.58 * t**3
    C = 90.7 * t - 242.2 * t**2 + 42.4 * t**3
    D = 2.18 + 2.82 * t

    def f(y):
        return -A * Ppr + (y + y**2 + y**3 - y**4) / (1.0 - y) ** 3 - B * y**2 + C * y**D

    y = brentq(f, 1e-12, 0.999, xtol=1e-14, maxiter=500)
    return float(A * Ppr / y)


@field_units(p="psi", T="degF")
def z_factor(p: float, T: float, gamma_g: float, y_h2s: float = 0.0, y_co2: float = 0.0,
             method: str = "dak") -> float:
    """Gas z-factor from pressure, temperature and gas gravity.

    Uses Sutton pseudo-criticals, the Wichert-Aziz sour-gas correction, then
    the chosen z-factor correlation.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        gamma_g: gas specific gravity (air = 1).
        y_h2s: mole fraction H2S.
        y_co2: mole fraction CO2.
        method: ``"dak"`` (Dranchuk-Abou-Kassem) or ``"hy"`` (Hall-Yarborough).

    Returns:
        z, dimensionless.
    """
    pc = pseudocritical_sutton(gamma_g)
    if y_h2s or y_co2:
        pc = wichert_aziz(pc["Tpc_R"], pc["Ppc_psia"], y_h2s, y_co2)
    tpr = (T + DEG_R) / pc["Tpc_R"]
    ppr = p / pc["Ppc_psia"]
    if method == "dak":
        return z_factor_dak(tpr, ppr)
    if method in ("hy", "hall_yarborough"):
        return z_factor_hall_yarborough(tpr, ppr)
    raise ValueError("method must be 'dak' or 'hy'")


# ---------------------------------------------------------------- derived properties
@field_units(p="psi", T="degF")
def gas_fvf(p: float, T: float, z: float, unit: str = "ft3/scf") -> float:
    """Gas formation volume factor Bg.

    Bg = 0.02827 z T / p  (ft3/scf), with T in °R.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        z: gas compressibility factor.
        unit: ``"ft3/scf"`` or ``"bbl/scf"``.

    Returns:
        Bg in the requested unit.
    """
    _check_positive(p=p)
    bg = 0.02827 * z * (T + DEG_R) / p
    if unit == "ft3/scf":
        return bg
    if unit == "bbl/scf":
        return bg / 5.614583
    raise ValueError("unit must be 'ft3/scf' or 'bbl/scf'")


@field_units(p="psi", T="degF")
def gas_density(p: float, T: float, gamma_g: float, z: float) -> float:
    """Gas density from the real-gas law, lbm/ft3.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        gamma_g: gas specific gravity (air = 1).
        z: gas compressibility factor.
    """
    ma = AIR_MW * gamma_g
    return p * ma / (z * R_FIELD * (T + DEG_R))


@field_units(p="psi", T="degF")
def gas_viscosity_lge(p: float, T: float, gamma_g: float, z: float) -> float:
    """Gas viscosity, Lee, Gonzalez & Eakin (1966), cp.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        gamma_g: gas specific gravity (air = 1).
        z: gas compressibility factor.
    """
    t_r = T + DEG_R
    ma = AIR_MW * gamma_g
    rho = gas_density(p, T, gamma_g, z) / 62.428  # g/cm3
    k = (9.4 + 0.02 * ma) * t_r**1.5 / (209.0 + 19.0 * ma + t_r)
    x = 3.5 + 986.0 / t_r + 0.01 * ma
    y = 2.4 - 0.2 * x
    return 1e-4 * k * math.exp(x * rho**y)


@field_units(p="psi", T="degF")
def gas_compressibility(p: float, T: float, gamma_g: float, y_h2s: float = 0.0,
                        y_co2: float = 0.0) -> float:
    """Isothermal gas compressibility cg = 1/p - (1/z)(dz/dp), 1/psi.

    dz/dp is taken by central difference on the DAK z-factor.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        gamma_g: gas specific gravity (air = 1).
        y_h2s: mole fraction H2S.
        y_co2: mole fraction CO2.
    """
    h = max(1e-3 * p, 0.5)
    z0 = z_factor(p, T, gamma_g, y_h2s, y_co2)
    dz = (z_factor(p + h, T, gamma_g, y_h2s, y_co2) - z_factor(p - h, T, gamma_g, y_h2s, y_co2)) / (2 * h)
    return 1.0 / p - dz / z0


@field_units(p="psi", T="degF")
def gas_properties(p: float, T: float, gamma_g: float, y_h2s: float = 0.0, y_co2: float = 0.0) -> dict:
    """All main gas properties at one pressure and temperature.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        gamma_g: gas specific gravity (air = 1).
        y_h2s: mole fraction H2S.
        y_co2: mole fraction CO2.

    Returns:
        dict with z, Bg (ft3/scf and bbl/scf), density (lbm/ft3),
        viscosity (cp) and compressibility (1/psi).
    """
    z = z_factor(p, T, gamma_g, y_h2s, y_co2)
    return {
        "z": z,
        "Bg_ft3_scf": gas_fvf(p, T, z),
        "Bg_bbl_scf": gas_fvf(p, T, z, unit="bbl/scf"),
        "density_lbm_ft3": gas_density(p, T, gamma_g, z),
        "viscosity_cp": gas_viscosity_lge(p, T, gamma_g, z),
        "cg_1_psi": gas_compressibility(p, T, gamma_g, y_h2s, y_co2),
    }


def wet_gas_gravity(gamma_g_sep: float, R_scf_STB: float, api: float) -> float:
    """Reservoir (wet) gas gravity from separator gas and condensate,
    recombination formula (Craft & Hawkins; McCain).

    γw = (R γg + 4600 γo) / (R + 133300 γo / Mo), Mo = 5954 / (API - 8.811)

    Args:
        gamma_g_sep: separator gas gravity.
        R_scf_STB: producing gas-condensate ratio, scf/STB.
        api: condensate gravity, °API.
    """
    go = 141.5 / (api + 131.5)
    mo = 5954.0 / (api - 8.811)
    return (R_scf_STB * gamma_g_sep + 4600.0 * go) / (R_scf_STB + 133300.0 * go / mo)
