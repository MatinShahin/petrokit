"""Well hydrostatics, mud weighting and well control (Bourgoyne, Millheim,
Chenevert & Young, *Applied Drilling Engineering*).

Units: mud density ppg (lbm/gal), depth ft (true vertical), pressure psi,
volume bbl, mass lbm.
"""
from __future__ import annotations

from ..units import field_units

BARITE_PPG = 35.0  # specific gravity 4.2
STEEL_PPG = 65.5


@field_units(rho="ppg", depth="ft")
def hydrostatic_pressure(rho: float, depth: float, surface_pressure: float = 0.0) -> float:
    """Hydrostatic pressure of a static mud column, psi.

    p = 0.052 ρ D + p_surface

    Args:
        rho: mud density, ppg.
        depth: true vertical depth, ft.
        surface_pressure: pressure applied at surface, psi.
    """
    return 0.052 * rho * depth + surface_pressure


@field_units(pressure="psi", depth="ft")
def equivalent_mud_weight(pressure: float, depth: float) -> float:
    """Mud density that would balance ``pressure`` at ``depth``, ppg.

    Args:
        pressure: pressure, psi.
        depth: true vertical depth, ft.
    """
    return pressure / (0.052 * depth)


@field_units(rho_mud="ppg")
def buoyancy_factor(rho_mud: float, rho_steel: float = STEEL_PPG) -> float:
    """Buoyancy factor for steel tubulars, BF = 1 - ρm/ρsteel.

    Args:
        rho_mud: mud density, ppg.
        rho_steel: steel density, ppg (65.5).
    """
    return 1.0 - rho_mud / rho_steel


@field_units(rho1="ppg", rho2="ppg")
def barite_to_weight_up(V1: float, rho1: float, rho2: float, rho_b: float = BARITE_PPG,
                        final_volume_fixed: bool = False) -> dict:
    """Barite needed to raise mud density from ρ1 to ρ2 (ideal mixing).

    If ``final_volume_fixed`` is False, ``V1`` is the starting volume and the
    system grows. If True, ``V1`` is the required final volume and part of the
    old mud must be discarded first.

    Args:
        V1: mud volume, bbl (see above).
        rho1: initial mud density, ppg.
        rho2: target mud density, ppg.
        rho_b: barite density, ppg (35.0).
        final_volume_fixed: keep the final volume equal to V1.

    Returns:
        dict with barite mass (lbm and 100-lbm sacks), barite volume (bbl),
        final volume (bbl) and mud to discard (bbl).
    """
    if not rho1 < rho2 < rho_b:
        raise ValueError("need rho1 < rho2 < rho_b")
    if final_volume_fixed:
        v_final = V1
        v_start = V1 * (rho_b - rho2) / (rho_b - rho1)
        v_barite = V1 - v_start
        discard = V1 - v_start
    else:
        v_barite = V1 * (rho2 - rho1) / (rho_b - rho2)
        v_final = V1 + v_barite
        discard = 0.0
    mass = v_barite * 42.0 * rho_b
    return {"barite_lbm": mass, "sacks_100lb": mass / 100.0, "barite_bbl": v_barite,
            "final_volume_bbl": v_final, "discard_bbl": discard}


# ---------------------------------------------------------------- well control
@field_units(rho_mud="ppg", sidpp="psi", depth="ft")
def kill_mud_weight(rho_mud: float, sidpp: float, depth: float, trip_margin_ppg: float = 0.0) -> float:
    """Kill mud density after a kick, ppg.

    ρkill = ρm + SIDPP / (0.052 D) + margin

    Args:
        rho_mud: current mud density, ppg.
        sidpp: shut-in drill-pipe pressure, psi.
        depth: true vertical depth of the bit, ft.
        trip_margin_ppg: optional safety margin, ppg.
    """
    return rho_mud + sidpp / (0.052 * depth) + trip_margin_ppg


@field_units(rho_mud="ppg", sidpp="psi", depth="ft")
def formation_pressure_from_kick(rho_mud: float, sidpp: float, depth: float) -> float:
    """Formation pressure from shut-in drill-pipe pressure, psi.

    Args:
        rho_mud: mud density in the drill string, ppg.
        sidpp: shut-in drill-pipe pressure, psi.
        depth: true vertical depth of the bit, ft.
    """
    return 0.052 * rho_mud * depth + sidpp


@field_units(rho_mud="ppg", sicp="psi", sidpp="psi", kick_length="ft")
def kick_density(rho_mud: float, sicp: float, sidpp: float, kick_length: float) -> dict:
    """Kick-fluid density from shut-in pressures, and its likely type.

    ρk = ρm - (SICP - SIDPP) / (0.052 Lk)

    Args:
        rho_mud: mud density, ppg.
        sicp: shut-in casing pressure, psi.
        sidpp: shut-in drill-pipe pressure, psi.
        kick_length: height of the kick in the annulus, ft.

    Returns:
        ``{"rho_kick_ppg", "likely_fluid"}`` (gas < 4 ppg, oil/mixed 4-8.5,
        salt water > 8.5; rule of thumb).
    """
    rho_k = rho_mud - (sicp - sidpp) / (0.052 * kick_length)
    if rho_k < 4.0:
        kind = "gas"
    elif rho_k < 8.5:
        kind = "oil or gas/liquid mixture"
    else:
        kind = "salt water"
    return {"rho_kick_ppg": rho_k, "likely_fluid": kind}


def kick_length_from_volume(kick_volume_bbl: float, annular_capacity_bbl_ft: float) -> float:
    """Height of a kick in the annulus, ft (pit gain / annular capacity)."""
    return kick_volume_bbl / annular_capacity_bbl_ft


def annular_capacity(hole_diameter_in: float, pipe_od_in: float) -> float:
    """Annular capacity, bbl/ft = (dh² - dp²) / 1029.4."""
    return (hole_diameter_in**2 - pipe_od_in**2) / 1029.4
