"""Analytical well-test models and automatic type-curve matching.

- Infinite-acting radial flow with wellbore storage and skin (Agarwal, Al-Hussainy
  & Ramey, 1970), inverted from Laplace space with Stehfest's algorithm.
- Image-well superposition for a sealing fault.
- Non-linear regression of k, skin and C to measured pressure data.

Units: time hours, pressure psi, rate STB/d, C bbl/psi.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import least_squares
from scipy.special import exp1, kve

from ..reservoir.aquifer import _V  # Stehfest weights (N = 12)


def pwd_wbs_skin(tD: float, CD: float, skin: float) -> float:
    """Dimensionless wellbore pressure pwD(tD) with storage CD and skin
    (infinite-acting radial flow), by Stehfest inversion of

    p̄wD = [K0(√s) + S√s K1(√s)] / (s [√s K1(√s) + CD s (K0(√s) + S√s K1(√s))])
    """
    if tD <= 0:
        return 0.0
    a = math.log(2.0) / tD
    total = 0.0
    for i, v in enumerate(_V):
        s = (i + 1) * a
        r = math.sqrt(s)
        k0k1 = kve(0, r) / kve(1, r)
        num = k0k1 + skin * r
        total += v * num / (s * (r + CD * s * num))
    return float(a * total)


def wbs_skin_pressure(t: list[float], q: float, mu: float, Bo: float, k: float, h: float, porosity: float,
                      ct: float, rw: float, skin: float, C: float) -> list[float]:
    """Pressure change Δp(t) for a constant-rate drawdown with wellbore storage
    and skin, psi.

    Δp = 141.2 q Bo μ / (k h) · pwD(tD, CD, S),
    tD = 0.0002637 k t / (φ μ ct rw²), CD = 0.8936 C / (φ ct h rw²)
    """
    cd = 0.8936 * C / (porosity * ct * h * rw * rw)
    fac = 141.2 * q * Bo * mu / (k * h)
    td_fac = 0.0002637 * k / (porosity * mu * ct * rw * rw)
    return [fac * pwd_wbs_skin(td_fac * x, cd, skin) for x in np.asarray(t, float)]


def fit_wbs_skin(t: list[float], dp: list[float], q: float, mu: float, Bo: float, h: float, porosity: float,
                 ct: float, rw: float, k0: float | None = None, skin0: float | None = None,
                 C0: float | None = None) -> dict:
    """Automatic type-curve match: regress k, skin and C so the storage-and-skin
    model reproduces measured Δp(t) (least squares on log Δp).

    For a buildup, pass Agarwal equivalent time and Δp = pws - pwf(Δt=0).

    Args:
        t: times, hours.
        dp: pressure changes, psi (positive).
        q, mu, Bo, h, porosity, ct, rw: rate, fluid and rock data.
        k0, skin0, C0: optional starting values (estimated from the data if omitted).

    Returns:
        ``{"k_md", "skin", "C_bbl_psi", "CD", "rms_log10", "dp_model"}``
    """
    t = np.asarray(t, float)
    dp = np.asarray(dp, float)
    m = (t > 0) & (dp > 0)
    t, dp = t[m], dp[m]
    if C0 is None:
        C0 = q * Bo * t[0] / (24.0 * dp[0])
    if k0 is None:  # semilog slope over the last third
        n3 = max(len(t) // 3, 2)
        slope = np.polyfit(np.log10(t[-n3:]), dp[-n3:], 1)[0]
        k0 = 162.6 * q * Bo * mu / (max(slope, 1e-6) * h)
    if skin0 is None:
        skin0 = 0.0

    def resid(x):
        k, s, c = 10.0 ** x[0], x[1], 10.0 ** x[2]
        model = np.asarray(wbs_skin_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, s, c))
        return np.log10(np.maximum(model, 1e-9)) - np.log10(dp)

    x0 = [math.log10(k0), skin0, math.log10(C0)]
    sol = least_squares(resid, x0, bounds=([-3, -6, -6], [5, 100, 2]), x_scale=[1, 5, 1])
    k, s, c = 10.0 ** sol.x[0], sol.x[1], 10.0 ** sol.x[2]
    return {"k_md": float(k), "skin": float(s), "C_bbl_psi": float(c),
            "CD": float(0.8936 * c / (porosity * ct * h * rw * rw)),
            "rms_log10": float(np.sqrt(np.mean(sol.fun**2))),
            "dp_model": wbs_skin_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, s, c)}


def pressure_with_sealing_fault(t: float, q: float, pi: float, mu: float, Bo: float, k: float, h: float,
                                porosity: float, ct: float, rw: float, fault_distance: float,
                                skin: float = 0.0) -> float:
    """Flowing pressure of a well near one sealing fault (image well at twice
    the distance), line-source solution, psia.

    pwf = pi - 70.6 q Bo μ/(k h) [E1(948 φ μ ct rw²/(k t)) + 2s + E1(948 φ μ ct (2L)²/(k t))]

    On a semilog plot the slope doubles once the fault is felt.
    """
    c = 948.0 * porosity * mu * ct / (k * t)
    return float(pi - 70.6 * q * Bo * mu / (k * h) *
                 (exp1(c * rw * rw) + 2.0 * skin + exp1(c * (2.0 * fault_distance) ** 2)))


def fault_distance_from_slope_change(k: float, t_intersect: float, porosity: float, mu: float, ct: float) -> float:
    """Distance to a sealing fault from the time where the two semilog
    straight lines (slope m and 2m) intersect, ft.

    L = √(0.000148 k t_x / (φ μ ct))
    """
    return math.sqrt(0.000148 * k * t_intersect / (porosity * mu * ct))
