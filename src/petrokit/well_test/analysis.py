"""Pressure-transient (well test) analysis for slightly compressible fluids:
semilog drawdown, Horner and MDH buildup, Bourdet derivative, wellbore
storage, superposition (Lee, Rollins & Spivey, *Pressure Transient Testing*;
Ahmed, *Reservoir Engineering Handbook*, well-testing chapter).

Units: pressure psia, time hours, rate STB/d, viscosity cp, Bo rb/STB,
thickness ft, compressibility 1/psi, radius ft, permeability md.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import exp1


def _arr(x):
    return np.asarray(x, dtype=float)


def _fit_line(x, y, window):
    x, y = _arr(x), _arr(y)
    mask = np.ones_like(x, bool) if window is None else (x >= window[0]) & (x <= window[1])
    if mask.sum() < 2:
        raise ValueError("need at least two points in the fit window")
    m, b = np.polyfit(x[mask], y[mask], 1)
    pred = m * x[mask] + b
    ss = np.sum((y[mask] - y[mask].mean()) ** 2) or 1.0
    return float(m), float(b), float(1 - np.sum((y[mask] - pred) ** 2) / ss), int(mask.sum())


def _auto_radial_window(t, p, frac=0.1):
    """Pick the radial-flow region: times where the Bourdet derivative is within
    ``frac`` of its median over the last half of the data."""
    t, p = _arr(t), _arr(p)
    d = np.asarray(bourdet_derivative(t, p)["derivative"])
    half = d[len(d) // 2:]
    med = np.nanmedian(half)
    ok = np.abs(d - med) <= frac * abs(med)
    ok &= np.arange(len(t)) >= len(t) // 4
    if ok.sum() < 3:
        return (t[len(t) // 2], t[-1])
    return (float(t[ok].min()), float(t[ok].max()))


def semilog_drawdown_analysis(t: list[float], pwf: list[float], pi: float, q: float, mu: float, Bo: float,
                              h: float, porosity: float, ct: float, rw: float,
                              window: list[float] | None = None) -> dict:
    """Constant-rate drawdown, semilog (MTR) analysis.

    pwf = p1hr + m log t ; k = 162.6 q Bo μ / (|m| h)
    s = 1.151 [(pi - p1hr)/|m| - log(k/(φ μ ct rw²)) + 3.23]

    Args:
        t: times, hours.
        pwf: flowing pressures, psia.
        pi: initial pressure, psia.
        q: rate, STB/d.
        mu, Bo, h, porosity, ct, rw: fluid and rock data.
        window: [t_start, t_end] of the straight line in hours; automatic
            (flat derivative) when omitted.

    Returns:
        dict with slope m (psi/cycle), k (md), skin, p1hr, Δp_skin, r2 and window.
    """
    t, pwf = _arr(t), _arr(pwf)
    window = window or _auto_radial_window(t, pi - pwf)
    m, b, r2, n = _fit_line(np.log10(t), pwf, (math.log10(window[0]), math.log10(window[1])))
    am = abs(m)
    k = 162.6 * q * Bo * mu / (am * h)
    p1 = b
    s = 1.151 * ((pi - p1) / am - math.log10(k / (porosity * mu * ct * rw * rw)) + 3.23)
    return {"m_psi_cycle": m, "k_md": k, "kh_md_ft": k * h, "skin": s, "p1hr_psia": p1,
            "dp_skin_psi": 0.869 * am * s, "r2": r2, "n_points": n, "window_hr": list(window)}


def horner_analysis(dt: list[float], pws: list[float], tp: float, pwf_shutin: float, q: float, mu: float,
                    Bo: float, h: float, porosity: float, ct: float, rw: float,
                    window: list[float] | None = None) -> dict:
    """Pressure buildup, Horner method.

    pws = p* - m log((tp + Δt)/Δt) ; k = 162.6 q Bo μ / (m h)
    s = 1.151 [(p1hr - pwf)/m - log(k/(φ μ ct rw²)) + 3.23]

    Args:
        dt: shut-in times Δt, hours.
        pws: shut-in pressures, psia.
        tp: equivalent producing time before shut-in, hours (Np/q × 24).
        pwf_shutin: flowing pressure at the moment of shut-in, psia.
        q: rate before shut-in, STB/d.
        mu, Bo, h, porosity, ct, rw: fluid and rock data.
        window: [Δt_start, Δt_end] of the straight line in hours; automatic
            when omitted.

    Returns:
        dict with m, k, skin, p* (extrapolated pressure), p1hr, Δp_skin,
        flow efficiency, radius of investigation, r2 and window.
    """
    dt, pws = _arr(dt), _arr(pws)
    if window is None:
        te = tp * dt / (tp + dt)  # Agarwal equivalent time for the derivative
        window = _auto_radial_window(te, pws - pwf_shutin)
        # convert equivalent-time window back to Δt
        window = [w * tp / (tp - w) if w < tp else dt.max() for w in window]
    x = np.log10((tp + dt) / dt)
    mask_lo, mask_hi = math.log10((tp + window[1]) / window[1]), math.log10((tp + window[0]) / window[0])
    m, b, r2, n = _fit_line(x, pws, (mask_lo, mask_hi))
    m = -m  # Horner slope is reported positive
    k = 162.6 * q * Bo * mu / (m * h)
    p_star = b
    p1 = p_star - m * math.log10(tp + 1.0)
    s = 1.151 * ((p1 - pwf_shutin) / m - math.log10(k / (porosity * mu * ct * rw * rw)) + 3.23)
    dps = 0.869 * m * s
    fe = (p_star - pwf_shutin - dps) / (p_star - pwf_shutin)
    return {"m_psi_cycle": m, "k_md": k, "kh_md_ft": k * h, "skin": s, "p_star_psia": p_star,
            "p1hr_psia": p1, "dp_skin_psi": dps, "flow_efficiency": fe,
            "r_investigation_ft": 0.0325 * math.sqrt(k * window[1] / (porosity * mu * ct)),
            "r2": r2, "n_points": n, "window_hr": list(window)}


def mdh_analysis(dt: list[float], pws: list[float], pwf_shutin: float, q: float, mu: float, Bo: float,
                 h: float, porosity: float, ct: float, rw: float, window: list[float] | None = None) -> dict:
    """Pressure buildup, Miller-Dyes-Hutchinson method (pws vs log Δt; for tp ≫ Δt).

    Returns m, k, skin, p1hr, r2 and window.
    """
    dt, pws = _arr(dt), _arr(pws)
    window = window or _auto_radial_window(dt, pws - pwf_shutin)
    m, b, r2, n = _fit_line(np.log10(dt), pws, (math.log10(window[0]), math.log10(window[1])))
    k = 162.6 * q * Bo * mu / (m * h)
    s = 1.151 * ((b - pwf_shutin) / m - math.log10(k / (porosity * mu * ct * rw * rw)) + 3.23)
    return {"m_psi_cycle": m, "k_md": k, "skin": s, "p1hr_psia": b, "r2": r2, "n_points": n,
            "window_hr": list(window)}


def bourdet_derivative(t: list[float], dp: list[float], L: float = 0.1) -> dict:
    """Bourdet et al. (1989) pressure derivative dΔp/d ln t with log-smoothing.

    Args:
        t: elapsed time (or equivalent time for buildups), hours.
        dp: pressure change Δp, psi.
        L: smoothing window in log10-cycles (0 = three-point).

    Returns:
        dict with the lists ``t``, ``dp`` and ``derivative`` (NaN where the
        window cannot be filled).
    """
    t, dp = _arr(t), _arr(dp)
    lt = np.log(t)
    n = len(t)
    der = np.full(n, np.nan)
    Ln = L * math.log(10.0)
    for i in range(1, n - 1):
        j = i - 1
        while j > 0 and lt[i] - lt[j] < Ln:
            j -= 1
        k = i + 1
        while k < n - 1 and lt[k] - lt[i] < Ln:
            k += 1
        d1, d2 = lt[i] - lt[j], lt[k] - lt[i]
        if d1 <= 0 or d2 <= 0:
            continue
        der[i] = ((dp[i] - dp[j]) / d1 * d2 + (dp[k] - dp[i]) / d2 * d1) / (d1 + d2)
    return {"t": t.tolist(), "dp": dp.tolist(), "derivative": der.tolist()}


def wellbore_storage_coefficient(q: float, Bo: float, t: float, dp: float) -> float:
    """Wellbore storage coefficient from a point on the unit-slope line, bbl/psi.

    C = q Bo t / (24 Δp)
    """
    return q * Bo * t / (24.0 * dp)


def dimensionless_storage(C: float, porosity: float, ct: float, h: float, rw: float) -> float:
    """CD = 0.8936 C / (φ ct h rw²)."""
    return 0.8936 * C / (porosity * ct * h * rw * rw)


def end_of_storage_time(C: float, k: float, h: float, mu: float, skin: float = 0.0) -> float:
    """Approximate start of radial flow after wellbore storage, hours.

    t ≈ (200000 + 12000 s) C / (k h / μ)
    """
    return (200000.0 + 12000.0 * skin) * C / (k * h / mu)


def superposition_pwf(t: float, rates: list[float], rate_times: list[float], pi: float, mu: float,
                      Bo: float, k: float, h: float, porosity: float, ct: float, rw: float,
                      skin: float = 0.0) -> float:
    """Bottom-hole pressure under a variable-rate history (superposition in
    time of the line-source solution with skin), psia.

    Args:
        t: evaluation time, hours.
        rates: rate of each period, STB/d (0 for shut-in).
        rate_times: start time of each period, hours (first = 0).
        pi: initial pressure, psia.
        mu, Bo, k, h, porosity, ct, rw, skin: reservoir and well data.
    """
    dp = 0.0
    q_prev = 0.0
    for q, t0 in zip(rates, rate_times):
        if t <= t0:
            break
        dt = t - t0
        x = 948.0 * porosity * mu * ct * rw * rw / (k * dt)
        dp += (q - q_prev) * 70.6 * mu * Bo / (k * h) * (exp1(x) + 2.0 * skin)
        q_prev = q
    return float(pi - dp)


def agarwal_equivalent_time(dt: float, tp: float) -> float:
    """Agarwal (1980) equivalent drawdown time for a buildup, hours."""
    return tp * dt / (tp + dt)
