"""Drilling hydraulics (Bourgoyne et al., *Applied Drilling Engineering*,
drilling-hydraulics chapter).

Units: flow rate gpm, diameter in, density ppg, viscosity cp, yield point
lbf/100 ft², velocity ft/s, length ft, pressure psi.

Flow regime: laminar if the Reynolds number is below 2100. In laminar flow the
Bingham-plastic slot/pipe equations are used. In turbulent flow the Fanning
friction factor comes from the Blasius relation f = 0.0791 / NRe^0.25
(smooth pipe), with the Reynolds number based on the plastic viscosity. This
is the simplified textbook treatment; it does not use the Hedstrom-number
transition criterion.
"""
from __future__ import annotations

import math

from ..units import field_units


def pipe_velocity(q: float, d: float) -> float:
    """Mean velocity in a pipe, ft/s.  v = q / (2.448 d²)."""
    return q / (2.448 * d * d)


def annular_velocity(q: float, d_hole: float, d_pipe: float) -> float:
    """Mean annular velocity, ft/s.  v = q / (2.448 (d2² - d1²))."""
    return q / (2.448 * (d_hole**2 - d_pipe**2))


def _blasius(nre):
    return 0.0791 / nre**0.25


def _no_flow(length):
    return {"velocity_ft_s": 0.0, "NRe": 0.0, "regime": "no flow", "dp_dL_psi_ft": 0.0, "dp_psi": 0.0}


# ---------------------------------------------------------------- Newtonian
@field_units(q="gpm", rho="ppg", mu="cP", length="ft")
def newtonian_pipe_loss(q: float, d: float, rho: float, mu: float, length: float) -> dict:
    """Frictional pressure loss of a Newtonian fluid in a pipe.

    Args:
        q: flow rate, gpm.
        d: pipe inside diameter, in.
        rho: fluid density, ppg.
        mu: viscosity, cp.
        length: pipe length, ft.

    Returns:
        dict with velocity, Reynolds number, regime, dp/dL (psi/ft), dp (psi).
    """
    if q <= 0:
        return _no_flow(length)
    v = pipe_velocity(q, d)
    nre = 928.0 * rho * v * d / mu
    if nre < 2100:
        grad = mu * v / (1500.0 * d * d)
        regime = "laminar"
    else:
        grad = _blasius(nre) * rho * v * v / (25.8 * d)
        regime = "turbulent"
    return {"velocity_ft_s": v, "NRe": nre, "regime": regime, "dp_dL_psi_ft": grad, "dp_psi": grad * length}


# ---------------------------------------------------------------- Bingham plastic
@field_units(q="gpm", rho="ppg", pv="cP", length="ft")
def bingham_pipe_loss(q: float, d: float, rho: float, pv: float, yp: float, length: float) -> dict:
    """Frictional pressure loss of a Bingham-plastic mud inside a pipe.

    Laminar:   dp/dL = μp v / (1500 d²) + τy / (225 d)
    Turbulent: dp/dL = f ρ v² / (25.8 d)

    Args:
        q: flow rate, gpm.
        d: pipe inside diameter, in.
        rho: mud density, ppg.
        pv: plastic viscosity, cp.
        yp: yield point, lbf/100 ft².
        length: pipe length, ft.

    Returns:
        dict with velocity, apparent viscosity, Reynolds number, regime,
        dp/dL (psi/ft) and dp (psi).
    """
    if q <= 0:
        return _no_flow(length)
    v = pipe_velocity(q, d)
    mu_a = pv + 6.66 * yp * d / v
    nre_lam = 928.0 * rho * v * d / mu_a
    if nre_lam < 2100:
        grad = pv * v / (1500.0 * d * d) + yp / (225.0 * d)
        regime, nre = "laminar", nre_lam
    else:
        nre = 928.0 * rho * v * d / pv
        grad = _blasius(nre) * rho * v * v / (25.8 * d)
        regime = "turbulent"
    return {"velocity_ft_s": v, "mu_apparent_cp": mu_a, "NRe": nre, "regime": regime,
            "dp_dL_psi_ft": grad, "dp_psi": grad * length}


@field_units(q="gpm", rho="ppg", pv="cP", length="ft")
def bingham_annulus_loss(q: float, d_hole: float, d_pipe: float, rho: float, pv: float, yp: float,
                         length: float) -> dict:
    """Frictional pressure loss of a Bingham-plastic mud in a concentric annulus
    (slot-flow approximation).

    Laminar:   dp/dL = μp v / (1000 (d2-d1)²) + τy / (200 (d2-d1))
    Turbulent: dp/dL = f ρ v² / (21.1 (d2-d1))

    Args:
        q: flow rate, gpm.
        d_hole: hole or casing inside diameter, in.
        d_pipe: pipe outside diameter, in.
        rho: mud density, ppg.
        pv: plastic viscosity, cp.
        yp: yield point, lbf/100 ft².
        length: annular section length, ft.
    """
    if q <= 0:
        return _no_flow(length)
    v = annular_velocity(q, d_hole, d_pipe)
    dh = d_hole - d_pipe
    mu_a = pv + 5.0 * yp * dh / v
    nre_lam = 757.0 * rho * v * dh / mu_a
    if nre_lam < 2100:
        grad = pv * v / (1000.0 * dh * dh) + yp / (200.0 * dh)
        regime, nre = "laminar", nre_lam
    else:
        nre = 757.0 * rho * v * dh / pv
        grad = _blasius(nre) * rho * v * v / (21.1 * dh)
        regime = "turbulent"
    return {"velocity_ft_s": v, "mu_apparent_cp": mu_a, "NRe": nre, "regime": regime,
            "dp_dL_psi_ft": grad, "dp_psi": grad * length}


@field_units(rho="ppg", annular_loss="psi", depth="ft")
def ecd(rho: float, annular_loss: float, depth: float) -> float:
    """Equivalent circulating density, ppg.  ECD = ρ + Δp_annulus / (0.052 D).

    Args:
        rho: static mud density, ppg.
        annular_loss: annular frictional pressure loss above the point, psi.
        depth: true vertical depth of the point, ft.
    """
    return rho + annular_loss / (0.052 * depth)


# ---------------------------------------------------------------- bit hydraulics
def nozzle_area(nozzles_32nds: list[float]) -> float:
    """Total flow area of bit nozzles given in 32nds of an inch, in².

    Example: three 12/32 nozzles → ``nozzle_area([12, 12, 12])``.
    """
    return sum(math.pi / 4.0 * (n / 32.0) ** 2 for n in nozzles_32nds)


@field_units(q="gpm", rho="ppg")
def bit_hydraulics(q: float, rho: float, nozzles_32nds: list[float], Cd: float = 0.95,
                   bit_diameter_in: float | None = None, pump_pressure_psi: float | None = None) -> dict:
    """Pressure drop and hydraulic power at the bit.

    Δp_bit = 8.311e-5 ρ q² / (Cd² At²)
    vn     = q / (3.117 At)
    HHP    = Δp q / 1714
    Fj     = 0.01823 Cd q √(ρ Δp)

    Args:
        q: flow rate, gpm.
        rho: mud density, ppg.
        nozzles_32nds: nozzle sizes, 32nds of an inch.
        Cd: nozzle discharge coefficient (0.95).
        bit_diameter_in: bit size, in (optional, for HSI).
        pump_pressure_psi: standpipe pressure, psi (optional, for % at bit).

    Returns:
        dict with At (in²), Δp_bit (psi), nozzle velocity (ft/s), bit HHP,
        jet impact force (lbf), and HSI / percent of pump pressure when the
        optional inputs are given.
    """
    at = nozzle_area(nozzles_32nds)
    dp = 8.311e-5 * rho * q * q / (Cd * Cd * at * at)
    out = {
        "At_in2": at,
        "dp_bit_psi": dp,
        "nozzle_velocity_ft_s": q / (3.117 * at),
        "HHP_bit": dp * q / 1714.0,
        "jet_impact_force_lbf": 0.01823 * Cd * q * math.sqrt(rho * dp),
    }
    if bit_diameter_in:
        out["HSI_hp_in2"] = out["HHP_bit"] / (math.pi / 4.0 * bit_diameter_in**2)
    if pump_pressure_psi:
        out["pct_pump_pressure_at_bit"] = 100.0 * dp / pump_pressure_psi
    return out


def nozzle_area_for_dp(q: float, rho: float, dp_bit: float, Cd: float = 0.95) -> float:
    """Total nozzle area that gives a target bit pressure drop, in².

    Args:
        q: flow rate, gpm.
        rho: mud density, ppg.
        dp_bit: desired pressure drop across the bit, psi.
        Cd: discharge coefficient.
    """
    return math.sqrt(8.311e-5 * rho * q * q / (Cd * Cd * dp_bit))
