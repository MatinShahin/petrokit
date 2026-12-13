"""Nodal analysis at the bottom hole: intersect the inflow (IPR) with the
outflow (VLP) to find the well's operating point (Guo, Lyons & Ghalambor,
*Petroleum Production Engineering*, well deliverability chapter).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from ..reservoir.flow import composite_ipr
from .multiphase import tubing_pressure_traverse


def ipr_pwf(q: float, p_avg: float, J: float, pb: float | None = None) -> float:
    """Flowing bottom-hole pressure for a rate on a composite IPR, psia.

    Straight line above pb, Vogel below (pb = None or pb >= p_avg gives a
    saturated Vogel well with qmax = J p̄ / 1.8).

    Args:
        q: oil rate, STB/d.
        p_avg: average reservoir pressure, psia.
        J: productivity index (above pb), STB/d/psi.
        pb: bubble-point pressure, psia.
    """
    pb = p_avg if pb is None or pb >= p_avg else pb
    qb = J * (p_avg - pb)
    if q <= qb:
        return p_avg - q / J
    qv = (q - qb) / (J * pb / 1.8)  # 1 - 0.2 r - 0.8 r^2
    if qv >= 1.0:
        return 0.0
    r = (-0.2 + math.sqrt(0.04 + 3.2 * (1.0 - qv))) / 1.6
    return r * pb


def nodal_analysis(p_avg: float, J: float, p_wh: float, gor: float, api: float, gamma_g: float,
                   T_wh: float, T_bh: float, depth: float, d_in: float, pb: float | None = None,
                   water_cut: float = 0.0, n_points: int = 25) -> dict:
    """Operating point of an oil well from a composite IPR and a Beggs-Brill VLP.

    Args:
        p_avg: average reservoir pressure, psia.
        J: productivity index, STB/d/psi.
        p_wh: flowing wellhead pressure, psia.
        gor: producing GOR, scf/STB.
        api: oil gravity, °API.
        gamma_g: gas specific gravity.
        T_wh: wellhead temperature, °F.
        T_bh: bottom-hole temperature, °F.
        depth: depth to mid-perforations, ft.
        d_in: tubing inside diameter, in.
        pb: bubble-point pressure, psia (None = saturated).
        water_cut: water fraction of liquid.
        n_points: points on each curve.

    Returns:
        dict with ``q_op_STB_d``, ``pwf_op_psia`` (None if the well cannot
        flow) and the curves ``q``, ``pwf_ipr``, ``pwf_vlp``.
    """
    pbe = p_avg if pb is None or pb >= p_avg else pb
    aof = J * (p_avg - pbe) + J * pbe / 1.8
    q = np.linspace(aof * 0.01, aof * 0.98, n_points)

    def vlp(qq):
        return tubing_pressure_traverse(p_wh, qq, gor, api, gamma_g, T_wh, T_bh, depth, d_in,
                                        water_cut=water_cut, n_steps=30)["pwf_psia"]

    ipr = np.array([ipr_pwf(x, p_avg, J, pb) for x in q])
    out = np.array([vlp(x) for x in q])
    diff = ipr - out
    q_op = pwf_op = None
    idx = np.where(np.diff(np.sign(diff)) < 0)[0]
    if len(idx):
        i = idx[-1]  # stable (right-hand) intersection
        q_op = brentq(lambda x: ipr_pwf(x, p_avg, J, pb) - vlp(x), q[i], q[i + 1], xtol=0.5)
        pwf_op = ipr_pwf(q_op, p_avg, J, pb)
    return {"q_op_STB_d": q_op, "pwf_op_psia": pwf_op, "AOF_STB_d": aof, "q": q.tolist(),
            "pwf_ipr": ipr.tolist(), "pwf_vlp": out.tolist()}


def ipr_curve(p_avg: float, J: float, pb: float | None = None, n_points: int = 30) -> dict:
    """Composite IPR curve for plotting. Returns a dict with the lists ``pwf`` and ``q``."""
    pbe = p_avg if pb is None or pb >= p_avg else pb
    pwf = np.linspace(p_avg, 0.0, n_points)
    return {"pwf": pwf.tolist(), "q": [composite_ipr(x, p_avg, pbe, J) if pbe < p_avg else
                                      J * p_avg / 1.8 * (1 - 0.2 * x / p_avg - 0.8 * (x / p_avg) ** 2)
                                      for x in pwf]}


def fetkovich_ipr_fit(p_avg: float, pwf: list[float], q: list[float]) -> dict:
    """Fit Fetkovich's (1973) oil-well IPR q = C (p̄² - pwf²)^n to a multi-rate
    test. Returns ``{"C", "n", "AOF"}`` (AOF at pwf = 0)."""
    dp2 = p_avg**2 - np.asarray(pwf, float) ** 2
    n, logc = np.polyfit(np.log10(dp2), np.log10(np.asarray(q, float)), 1)
    c = 10.0**logc
    return {"C": float(c), "n": float(n), "AOF": float(c * p_avg ** (2 * n))}


def fetkovich_ipr_rate(pwf: float, p_avg: float, C: float, n: float, p_avg_future: float | None = None) -> float:
    """Oil rate from Fetkovich's IPR, optionally at a future average pressure
    (C scales with p̄f/p̄p, Fetkovich 1973), STB/d."""
    if p_avg_future is None:
        return C * (p_avg**2 - pwf**2) ** n
    cf = C * p_avg_future / p_avg
    return cf * max(p_avg_future**2 - pwf**2, 0.0) ** n


def vogel_future_qmax(qmax_present: float, p_avg_present: float, p_avg_future: float) -> float:
    """Future Vogel AOF by Fetkovich's approximation, qmax,f = qmax,p (p̄f/p̄p)³."""
    return qmax_present * (p_avg_future / p_avg_present) ** 3


def jones_blount_glaze_fit(p_avg: float, pwf: list[float], q: list[float]) -> dict:
    """Fit the Jones, Blount & Glaze (1976) IPR (p̄ - pwf)/q = C + D q to a
    multi-rate test. C is the laminar (Darcy) coefficient, D the turbulence
    coefficient; a large D/C points to completion damage from non-Darcy flow.

    Returns ``{"C", "D", "AOF", "turbulence_fraction_at_max_rate"}``.
    """
    q = np.asarray(q, float)
    y = (p_avg - np.asarray(pwf, float)) / q
    D, C = np.polyfit(q, y, 1)
    aof = (-C + math.sqrt(C * C + 4 * D * p_avg)) / (2 * D) if D > 0 else p_avg / C
    qm = q.max()
    return {"C": float(C), "D": float(D), "AOF": float(aof),
            "turbulence_fraction_at_max_rate": float(D * qm / (C + D * qm))}


def jones_blount_glaze_rate(pwf: float, p_avg: float, C: float, D: float) -> float:
    """Rate from the Jones-Blount-Glaze IPR (positive root of D q² + C q - Δp = 0)."""
    dp = p_avg - pwf
    return (-C + math.sqrt(C * C + 4 * D * dp)) / (2 * D) if D > 0 else dp / C
