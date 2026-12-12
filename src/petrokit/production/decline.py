"""Arps decline-curve analysis (Arps, 1945; Ahmed, *Reservoir Engineering
Handbook*; Guo et al., *Petroleum Production Engineering*).

Rates in any volume per day; time in days unless stated; Di is nominal
decline per day (``nominal_decline_from_effective`` converts annual effective).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import curve_fit


def arps_rate(t: float, qi: float, Di: float, b: float) -> float:
    """Arps rate q(t).

    exponential (b = 0): q = qi e^(-Di t);  hyperbolic: q = qi / (1 + b Di t)^(1/b)

    Args:
        t: time, days.
        qi: initial rate.
        Di: initial nominal decline, 1/day.
        b: Arps exponent (0 exponential, 1 harmonic).
    """
    t = np.asarray(t, float)
    q = qi * np.exp(-Di * t) if b == 0 else qi / (1.0 + b * Di * t) ** (1.0 / b)
    return float(q) if q.ndim == 0 else q.tolist()


def arps_cumulative(t: float, qi: float, Di: float, b: float) -> float:
    """Arps cumulative production Np(t), in rate-unit × days.

    exponential: (qi - q)/Di;  harmonic: qi/Di ln(qi/q);
    hyperbolic: qi^b (qi^(1-b) - q^(1-b)) / ((1-b) Di)
    """
    q = np.asarray(arps_rate(t, qi, Di, b), float)
    if b == 0:
        np_ = (qi - q) / Di
    elif abs(b - 1.0) < 1e-12:
        np_ = qi / Di * np.log(qi / q)
    else:
        np_ = qi**b * (qi ** (1 - b) - q ** (1 - b)) / ((1 - b) * Di)
    return float(np_) if np_.ndim == 0 else np_.tolist()


def arps_eur(qi: float, Di: float, b: float, q_limit: float, t_max_days: float | None = None) -> dict:
    """Estimated ultimate recovery to an economic-limit rate.

    Returns ``{"EUR", "t_limit_days"}`` (cumulative in rate-unit × days).
    """
    if b == 0:
        t = math.log(qi / q_limit) / Di
    else:
        t = ((qi / q_limit) ** b - 1.0) / (b * Di)
    if t_max_days is not None:
        t = min(t, t_max_days)
    return {"EUR": arps_cumulative(t, qi, Di, b), "t_limit_days": t}


def nominal_decline_from_effective(De_annual: float, b: float = 0.0) -> float:
    """Nominal decline per day from an effective annual decline fraction."""
    if b == 0:
        return -math.log(1.0 - De_annual) / 365.25
    return ((1.0 - De_annual) ** (-b) - 1.0) / (b * 365.25)


def fit_arps(t: list[float], q: list[float], b_bounds: tuple[float, float] = (0.0, 2.0)) -> dict:
    """Least-squares fit of qi, Di, b to rate history (log-rate residuals).

    Args:
        t: times, days.
        q: rates (positive).
        b_bounds: allowed range of b.

    Returns:
        ``{"qi", "Di", "b", "r2"}``
    """
    t = np.asarray(t, float)
    q = np.asarray(q, float)

    def model(tt, qi, di, b):
        b = max(b, 1e-6)
        return np.log(qi) - np.log1p(b * di * tt) / b

    p0 = (q[0], max((np.log(q[0]) - np.log(q[-1])) / (t[-1] - t[0] + 1e-9), 1e-5), 0.5)
    popt, _ = curve_fit(model, t, np.log(q), p0=p0,
                        bounds=([q[0] * 0.2, 1e-7, max(b_bounds[0], 1e-6)], [q[0] * 5, 1.0, b_bounds[1]]),
                        maxfev=20000)
    pred = model(t, *popt)
    r2 = 1 - np.sum((np.log(q) - pred) ** 2) / np.sum((np.log(q) - np.log(q).mean()) ** 2)
    b = float(popt[2])
    return {"qi": float(popt[0]), "Di": float(popt[1]), "b": 0.0 if b < 1e-4 else b, "r2": float(r2)}


def modified_hyperbolic_rate(t: float, qi: float, Di: float, b: float, D_min: float) -> float:
    """Modified hyperbolic decline (Robertson, 1988): hyperbolic until the
    instantaneous decline falls to ``D_min`` (1/day), then exponential at D_min.
    Standard for shale and tight wells where b ≥ 1.

    Args:
        t: time, days (scalar or list).
        qi, Di, b: hyperbolic parameters (Di in 1/day).
        D_min: terminal nominal decline, 1/day.
    """
    t = np.asarray(t, float)
    t_sw = (Di / D_min - 1.0) / (b * Di) if Di > D_min else 0.0
    q_sw = qi / (1.0 + b * Di * t_sw) ** (1.0 / b)
    q = np.where(t <= t_sw, qi / (1.0 + b * Di * t) ** (1.0 / b), q_sw * np.exp(-D_min * (t - t_sw)))
    return float(q) if q.ndim == 0 else q.tolist()


def modified_hyperbolic_cumulative(t: float, qi: float, Di: float, b: float, D_min: float) -> float:
    """Cumulative production for :func:`modified_hyperbolic_rate` (rate × days)."""
    t_sw = (Di / D_min - 1.0) / (b * Di) if Di > D_min else 0.0
    q_sw = qi / (1.0 + b * Di * t_sw) ** (1.0 / b)
    if t <= t_sw:
        return arps_cumulative(t, qi, Di, b)
    np_sw = arps_cumulative(t_sw, qi, Di, b) if t_sw > 0 else 0.0
    return np_sw + q_sw / D_min * (1.0 - math.exp(-D_min * (t - t_sw)))
