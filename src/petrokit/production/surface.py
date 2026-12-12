"""Chokes and gas-well liquid loading (Guo, Lyons & Ghalambor, *Petroleum
Production Engineering*, choke performance and well deliverability chapters).
"""
from __future__ import annotations

import math

_CHOKE = {"gilbert": (10.0, 0.546, 1.89), "ros": (17.40, 0.500, 2.00),
          "baxendell": (9.56, 0.546, 1.93), "achong": (3.82, 0.650, 1.88)}


def choke_wellhead_pressure(q_liquid: float, glr: float, choke_64ths: float, method: str = "gilbert") -> float:
    """Upstream (wellhead) pressure for critical two-phase flow through a choke, psia.

    p_wh = a · q · R^b / S^c, with R in scf/STB and S in 64ths of an inch
    (Gilbert's original 435 constant corresponds to R in Mscf/STB):

    =========  =====  =====  =====
    method       a      b      c
    =========  =====  =====  =====
    gilbert    10.0   0.546  1.89
    ros        17.40  0.500  2.00
    baxendell   9.56  0.546  1.93
    achong      3.82  0.650  1.88
    =========  =====  =====  =====

    Args:
        q_liquid: gross liquid rate, STB/d.
        glr: gas-liquid ratio, scf/STB.
        choke_64ths: bean size, 64ths of an inch.
        method: correlation name.
    """
    a, b, c = _CHOKE[method]
    return a * q_liquid * glr**b / choke_64ths**c


def choke_rate(p_wh: float, glr: float, choke_64ths: float, method: str = "gilbert") -> float:
    """Liquid rate through a choke in critical flow (inverse of
    :func:`choke_wellhead_pressure`), STB/d."""
    a, b, c = _CHOKE[method]
    return p_wh * choke_64ths**c / (a * glr**b)


def critical_unloading_velocity(rho_l: float, rho_g: float, sigma: float, method: str = "turner") -> float:
    """Minimum gas velocity to lift liquid droplets, ft/s.

    v = K σ^¼ (ρL - ρg)^¼ / ρg^½ ; K = 1.912 (Turner et al., 1969, with the 20%
    upward adjustment) or 1.593 (Coleman et al., 1991).

    Args:
        rho_l: liquid density, lbm/ft3.
        rho_g: gas density at wellhead conditions, lbm/ft3.
        sigma: surface tension, dyne/cm (≈ 60 water, 20 condensate).
        method: ``"turner"`` or ``"coleman"``.
    """
    k = {"turner": 1.912, "coleman": 1.593}[method]
    return k * sigma**0.25 * (rho_l - rho_g) ** 0.25 / rho_g**0.5


def critical_gas_rate(p: float, T: float, z: float, d_in: float, v_crit: float) -> float:
    """Gas rate that keeps the well unloaded, MMscf/d.

    q = 3.06 p v A / (T z), A in ft², T in °R.

    Args:
        p: flowing pressure at the point, psia.
        T: temperature, °F.
        z: gas z-factor.
        d_in: tubing inside diameter, in.
        v_crit: critical velocity, ft/s (from :func:`critical_unloading_velocity`).
    """
    area = math.pi / 4.0 * (d_in / 12.0) ** 2
    return 3.06 * p * v_crit * area / ((T + 459.67) * z)
