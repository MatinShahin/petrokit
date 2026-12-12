"""Gas-well deliverability (Ahmed, *Reservoir Engineering Handbook*; Guo et
al., *Petroleum Production Engineering*).

Units: pressure psia, rate Mscf/d (any consistent unit works for the fits).
"""
from __future__ import annotations

import math

import numpy as np


def backpressure_fit(p_avg: float, pwf: list[float], q: list[float]) -> dict:
    """Fit the Rawlins-Schellhardt back-pressure equation q = C (p̄² - pwf²)^n
    to a multi-rate test (log-log straight line).

    Returns ``{"C", "n", "AOF"}`` (AOF at pwf = 14.7 psia).
    """
    dp2 = p_avg**2 - np.asarray(pwf, float) ** 2
    n, logc = np.polyfit(np.log10(dp2), np.log10(np.asarray(q, float)), 1)
    c = 10.0**logc
    return {"C": float(c), "n": float(n), "AOF": float(c * (p_avg**2 - 14.7**2) ** n)}


def backpressure_rate(p_avg: float, pwf: float, C: float, n: float) -> float:
    """Gas rate from the back-pressure equation, q = C (p̄² - pwf²)^n."""
    return C * (p_avg**2 - pwf**2) ** n


def lit_fit(p_avg: float, pwf: list[float], q: list[float]) -> dict:
    """Fit the laminar-inertial-turbulent (Forchheimer) equation
    p̄² - pwf² = a q + b q² to a multi-rate test.

    Returns ``{"a", "b", "AOF"}``.
    """
    q = np.asarray(q, float)
    y = (p_avg**2 - np.asarray(pwf, float) ** 2) / q
    b, a = np.polyfit(q, y, 1)
    dp2 = p_avg**2 - 14.7**2
    aof = (-a + math.sqrt(a * a + 4 * b * dp2)) / (2 * b) if b > 0 else dp2 / a
    return {"a": float(a), "b": float(b), "AOF": float(aof)}


def lit_rate(p_avg: float, pwf: float, a: float, b: float) -> float:
    """Gas rate from the LIT equation (positive root)."""
    dp2 = p_avg**2 - pwf**2
    return (-a + math.sqrt(a * a + 4 * b * dp2)) / (2 * b) if b > 0 else dp2 / a


def gas_rate_radial_pss(k: float, h: float, p_avg: float, pwf: float, T: float, mu_avg: float,
                        z_avg: float, re: float, rw: float, skin: float = 0.0, D: float = 0.0,
                        q_guess: float = 0.0) -> float:
    """Pseudo-steady-state gas rate with the pressure-squared approach, Mscf/d.

    q = k h (p̄² - pwf²) / [1422 T μ̄ z̄ (ln(re/rw) - 0.75 + s + D q)]

    Args:
        k: permeability, md.
        h: thickness, ft.
        p_avg: average pressure, psia.
        pwf: flowing pressure, psia.
        T: temperature, °F.
        mu_avg: gas viscosity at average pressure, cp.
        z_avg: z-factor at average pressure.
        re: drainage radius, ft.
        rw: wellbore radius, ft.
        skin: mechanical skin.
        D: non-Darcy coefficient, 1/(Mscf/d) (solved iteratively if > 0).
    """
    t = T + 459.67
    q = q_guess
    for _ in range(50):
        q_new = k * h * (p_avg**2 - pwf**2) / (1422.0 * t * mu_avg * z_avg *
                                              (math.log(re / rw) - 0.75 + skin + D * q))
        if abs(q_new - q) < 1e-6 * max(q_new, 1.0):
            return q_new
        q = q_new
    return q
