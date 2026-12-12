"""Mud rheology, power-law hydraulics and bit-nozzle optimisation
(Bourgoyne et al., *Applied Drilling Engineering*, drilling-hydraulics chapter).

Units: Fann dial readings (deg), flow rate gpm, diameters in, density ppg,
consistency index K in equivalent cp, pressure psi.
"""
from __future__ import annotations

import math

from scipy.optimize import brentq

from .hydraulics import _no_flow, annular_velocity, nozzle_area_for_dp, pipe_velocity


def fann_rheology(theta600: float, theta300: float) -> dict:
    """Bingham and power-law parameters from a two-speed Fann viscometer.

    PV = θ600 - θ300 (cp); YP = θ300 - PV (lbf/100 ft²);
    n = 3.32 log10(θ600/θ300); K = 510 θ300 / 511^n (eq. cp).

    Returns:
        ``{"PV_cp", "YP_lbf_100ft2", "n", "K_eqcp", "AV_cp"}``
    """
    pv = theta600 - theta300
    n = 3.32 * math.log10(theta600 / theta300)
    return {"PV_cp": pv, "YP_lbf_100ft2": theta300 - pv, "n": n,
            "K_eqcp": 510.0 * theta300 / 511.0**n, "AV_cp": theta600 / 2.0}


def _dodge_metzner(nre, n):
    def g(f):
        return 1.0 / math.sqrt(f) - (4.0 / n**0.75) * math.log10(nre * f ** (1.0 - n / 2.0)) + 0.395 / n**1.2

    return brentq(g, 1e-5, 0.1)


def power_law_pipe_loss(q: float, d: float, rho: float, n: float, K: float, length: float) -> dict:
    """Frictional loss of a power-law fluid inside a pipe.

    Laminar: dp/dL = K v^n ((3 + 1/n)/0.0416)^n / (144000 d^(1+n))
    Turbulent (NRe > 3470 - 1370 n): Dodge-Metzner friction factor,
    dp/dL = f ρ v² / (25.8 d).

    Args:
        q: flow rate, gpm.
        d: pipe inside diameter, in.
        rho: mud density, ppg.
        n: flow-behaviour index.
        K: consistency index, eq. cp.
        length: pipe length, ft.
    """
    if q <= 0:
        return _no_flow(length)
    v = pipe_velocity(q, d)
    nre = 89100.0 * rho * v ** (2 - n) / K * (0.0416 * d / (3.0 + 1.0 / n)) ** n
    if nre < 3470.0 - 1370.0 * n:
        grad = K * v**n * ((3.0 + 1.0 / n) / 0.0416) ** n / (144000.0 * d ** (1.0 + n))
        regime = "laminar"
    else:
        grad = _dodge_metzner(nre, n) * rho * v * v / (25.8 * d)
        regime = "turbulent"
    return {"velocity_ft_s": v, "NRe": nre, "regime": regime, "dp_dL_psi_ft": grad, "dp_psi": grad * length}


def power_law_annulus_loss(q: float, d_hole: float, d_pipe: float, rho: float, n: float, K: float,
                           length: float) -> dict:
    """Frictional loss of a power-law fluid in a concentric annulus (slot model).

    Laminar: dp/dL = K v^n ((2 + 1/n)/0.0208)^n / (144000 (d2-d1)^(1+n))
    Turbulent: Dodge-Metzner, dp/dL = f ρ v² / (21.1 (d2-d1)).
    """
    if q <= 0:
        return _no_flow(length)
    v = annular_velocity(q, d_hole, d_pipe)
    dh = d_hole - d_pipe
    nre = 109000.0 * rho * v ** (2 - n) / K * (0.0208 * dh / (2.0 + 1.0 / n)) ** n
    if nre < 3470.0 - 1370.0 * n:
        grad = K * v**n * ((2.0 + 1.0 / n) / 0.0208) ** n / (144000.0 * dh ** (1.0 + n))
        regime = "laminar"
    else:
        grad = _dodge_metzner(nre, n) * rho * v * v / (21.1 * dh)
        regime = "turbulent"
    return {"velocity_ft_s": v, "NRe": nre, "regime": regime, "dp_dL_psi_ft": grad, "dp_psi": grad * length}


def optimize_bit_hydraulics(p_max: float, q_ref: float, dp_parasitic_ref: float, rho: float,
                            m: float = 1.75, criterion: str = "hhp", q_min: float = 0.0,
                            q_max: float = float("inf"), n_nozzles: int = 3, Cd: float = 0.95) -> dict:
    """Optimum flow rate and nozzle size (graphical method of Applied Drilling
    Engineering, done analytically).

    Parasitic (non-bit) losses follow Δpd = c q^m, calibrated from one
    reference point. The optimum parasitic loss is p_max/(m+1) for maximum
    bit hydraulic horsepower, or 2 p_max/(m+2) for maximum jet impact force;
    the rate is then limited to [q_min, q_max].

    Args:
        p_max: maximum allowable surface pressure, psi.
        q_ref: reference flow rate, gpm.
        dp_parasitic_ref: parasitic loss at q_ref (pump pressure minus bit
            pressure drop), psi.
        rho: mud density, ppg.
        m: flow exponent of the parasitic losses (1.75 typical, turbulent).
        criterion: ``"hhp"`` or ``"impact"``.
        q_min: minimum rate for hole cleaning, gpm.
        q_max: maximum pump rate, gpm.
        n_nozzles: number of equal nozzles to size.
        Cd: discharge coefficient.

    Returns:
        dict with q_opt, Δp_parasitic, Δp_bit, total nozzle area, equal nozzle
        size (exact and rounded to 32nds) and bit HHP.
    """
    c = dp_parasitic_ref / q_ref**m
    if criterion == "hhp":
        dpd = p_max / (m + 1.0)
    elif criterion == "impact":
        dpd = 2.0 * p_max / (m + 2.0)
    else:
        raise ValueError("criterion must be 'hhp' or 'impact'")
    q = (dpd / c) ** (1.0 / m)
    q = min(max(q, q_min), q_max)
    dpd = c * q**m
    dpb = p_max - dpd
    at = nozzle_area_for_dp(q, rho, dpb, Cd)
    size = math.sqrt(at / n_nozzles / (math.pi / 4.0)) * 32.0
    return {"q_opt_gpm": q, "dp_parasitic_psi": dpd, "dp_bit_psi": dpb, "At_in2": at,
            "nozzle_size_32nds": size, "nozzle_size_32nds_rounded": round(size),
            "HHP_bit": dpb * q / 1714.0}
