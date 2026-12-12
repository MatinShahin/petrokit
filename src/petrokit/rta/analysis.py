"""Rate transient analysis (RTA): production data analysed with flowing
pressures, for wells producing at variable rate and pressure.

Methods: material-balance time (Palacio & Blasingame, 1993), Blasingame
normalised rate with integral and integral-derivative, normalised pressure
integral (NPI), flowing material balance for slightly compressible oil
(Mattar & McNeil, 1998) and square-root-of-time linear-flow analysis for
fractured wells (Wattenbarger et al., 1998).

Units: rate STB/d, pressure psia, time days unless stated, compressibility 1/psi.
"""
from __future__ import annotations

import math

import numpy as np


def _arr(x):
    return np.asarray(x, dtype=float)


def _cumtrapz(y, x):
    return np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))])


def _log_derivative(x, y, L=0.2):
    """Bourdet-style derivative dy/d ln x with log-window smoothing."""
    lx = np.log(x)
    n = len(x)
    out = np.full(n, np.nan)
    Ln = L * math.log(10.0)
    for i in range(1, n - 1):
        j = i - 1
        while j > 0 and lx[i] - lx[j] < Ln:
            j -= 1
        k = i + 1
        while k < n - 1 and lx[k] - lx[i] < Ln:
            k += 1
        d1, d2 = lx[i] - lx[j], lx[k] - lx[i]
        if d1 > 0 and d2 > 0:
            out[i] = ((y[i] - y[j]) / d1 * d2 + (y[k] - y[i]) / d2 * d1) / (d1 + d2)
    return out


def _clean(a):
    return [None if not np.isfinite(v) else float(v) for v in np.asarray(a, float)]


def cumulative_production(t: list[float], q: list[float]) -> list[float]:
    """Cumulative production by trapezoidal integration of rate (rate × time units).

    Args:
        t: times, days (first value usually 0).
        q: rates at those times, STB/d.
    """
    return _cumtrapz(_arr(q), _arr(t)).tolist()


def material_balance_time(q: list[float], Np: list[float]) -> list[float]:
    """Material-balance (superposition) time tc = Np / q, days.

    Converts a variable-rate history into an equivalent constant-rate time, so
    constant-rate type curves and diagnostics apply.

    Args:
        q: rates, STB/d.
        Np: cumulative production at the same times, STB.
    """
    q, Np = _arr(q), _arr(Np)
    with np.errstate(divide="ignore", invalid="ignore"):
        return _clean(np.where(q > 0, Np / q, np.nan))


def blasingame_variables(t: list[float], q: list[float], pwf: list[float], pi: float,
                         Np: list[float] | None = None, smoothing: float = 0.2) -> dict:
    """Blasingame diagnostic functions versus material-balance time.

    q/Δp (normalised rate), its integral (1/tc)∫₀^tc q/Δp dτ, and the integral
    derivative -d(integral)/d ln tc. In boundary-dominated flow the normalised
    rate follows q/Δp = 1/(b_pss + tc/(N ct)) (a harmonic stem on log-log
    axes) and the integral follows (N ct/tc) ln(1 + tc/(N ct b_pss)); the
    smoother integral functions are what is matched to Blasingame type curves.

    Args:
        t: times, days.
        q: rates, STB/d.
        pwf: flowing pressures, psia.
        pi: initial pressure, psia.
        Np: cumulative production, STB (integrated from q when omitted).
        smoothing: derivative window, log10 cycles.

    Returns:
        dict of lists: ``tc``, ``q_over_dp``, ``q_over_dp_integral``,
        ``q_over_dp_integral_derivative`` (None where undefined).
    """
    t, q, pwf = _arr(t), _arr(q), _arr(pwf)
    Np = _cumtrapz(q, t) if Np is None else _arr(Np)
    dp = pi - pwf
    m = (q > 0) & (dp > 0) & (Np > 0)
    tc = Np[m] / q[m]
    qn = q[m] / dp[m]
    order = np.argsort(tc)
    tc, qn = tc[order], qn[order]
    integral = _cumtrapz(qn, tc)
    # start the integral with the first point treated as constant from 0
    integral = (integral + qn[0] * tc[0]) / tc
    der = -_log_derivative(tc, integral, smoothing)
    return {"tc": _clean(tc), "q_over_dp": _clean(qn), "q_over_dp_integral": _clean(integral),
            "q_over_dp_integral_derivative": _clean(der)}


def npi_variables(t: list[float], q: list[float], pwf: list[float], pi: float, Np: list[float] | None = None,
                  smoothing: float = 0.2) -> dict:
    """Normalised pressure integral (NPI) diagnostics versus material-balance time.

    Δp/q, its integral (1/tc)∫₀^tc Δp/q dτ and the integral derivative
    d(integral)/d ln tc. Infinite-acting radial flow gives a flat derivative;
    boundary-dominated flow gives a unit slope.

    Args:
        t, q, pwf, pi, Np: as in :func:`blasingame_variables`.
        smoothing: derivative window, log10 cycles.

    Returns:
        dict of lists ``tc``, ``dp_over_q``, ``npi``, ``npi_derivative``.
    """
    t, q, pwf = _arr(t), _arr(q), _arr(pwf)
    Np = _cumtrapz(q, t) if Np is None else _arr(Np)
    dp = pi - pwf
    m = (q > 0) & (dp > 0) & (Np > 0)
    tc = Np[m] / q[m]
    pn = dp[m] / q[m]
    order = np.argsort(tc)
    tc, pn = tc[order], pn[order]
    integral = (_cumtrapz(pn, tc) + pn[0] * tc[0]) / tc
    der = _log_derivative(tc, integral, smoothing)
    return {"tc": _clean(tc), "dp_over_q": _clean(pn), "npi": _clean(integral), "npi_derivative": _clean(der)}


def flowing_material_balance(q: list[float], pwf: list[float], Np: list[float], pi: float, ct: float,
                             fit_from_index: int = 0) -> dict:
    """Flowing material balance for a slightly compressible (undersaturated)
    oil reservoir in boundary-dominated flow.

    With p̄ = pi - Np/(N ct) and p̄ - pwf = q b_pss:
    q/Δp = 1/b_pss - [Np/(ct Δp)] / (N b_pss)
    A straight line of y = q/Δp against x = Np/(ct Δp) has x-intercept N (OOIP,
    in STB when Bo ≈ Boi) and y-intercept 1/b_pss (productivity index, STB/d/psi).

    Args:
        q: rates, STB/d.
        pwf: flowing pressures, psia.
        Np: cumulative production, STB.
        pi: initial pressure, psia.
        ct: total compressibility, 1/psi.
        fit_from_index: first point of the boundary-dominated straight line.

    Returns:
        ``{"N_STB", "b_pss_psi_per_STB_d", "PI_STB_d_psi", "r2", "x", "y"}``
    """
    q, pwf, Np = _arr(q), _arr(pwf), _arr(Np)
    dp = pi - pwf
    x = Np / (ct * dp)
    y = q / dp
    sel = slice(fit_from_index, None)
    slope, intercept = np.polyfit(x[sel], y[sel], 1)
    pred = slope * x[sel] + intercept
    r2 = 1 - np.sum((y[sel] - pred) ** 2) / np.sum((y[sel] - y[sel].mean()) ** 2)
    return {"N_STB": float(-intercept / slope), "b_pss_psi_per_STB_d": float(1.0 / intercept),
            "PI_STB_d_psi": float(intercept), "r2": float(r2), "x": x.tolist(), "y": y.tolist()}


def linear_flow_analysis(t_hours: list[float], dp: list[float], q: list[float], Bo: float, mu: float, h: float,
                         porosity: float, ct: float, window: list[float] | None = None) -> dict:
    """Square-root-of-time analysis of linear flow to a hydraulic fracture
    (infinite conductivity, constant rate or rate-normalised data).

    Δp/q = (4.064 Bo / (h xf)) √(μ t / (k φ ct)) + intercept  (t in hours)
    so  xf √k = 4.064 Bo / (h m) √(μ / (φ ct)), m = slope of Δp/q vs √t.

    Args:
        t_hours: times, hours (use material-balance time for variable rate).
        dp: pressure drops pi - pwf, psi.
        q: rates, STB/d.
        Bo, mu, h, porosity, ct: fluid and rock data.
        window: [t_start, t_end] of the straight line, hours (default all points).

    Returns:
        ``{"slope", "intercept", "xf_sqrt_k_ft_md05", "r2"}`` and, from the
        intercept, the apparent skin-like term in psi/(STB/d).
    """
    t, dpq = _arr(t_hours), _arr(dp) / _arr(q)
    sel = np.ones_like(t, bool) if window is None else (t >= window[0]) & (t <= window[1])
    x = np.sqrt(t[sel])
    slope, intercept = np.polyfit(x, dpq[sel], 1)
    pred = slope * x + intercept
    r2 = 1 - np.sum((dpq[sel] - pred) ** 2) / np.sum((dpq[sel] - dpq[sel].mean()) ** 2)
    xfk = 4.064 * Bo / (h * slope) * math.sqrt(mu / (porosity * ct))
    return {"slope": float(slope), "intercept": float(intercept), "xf_sqrt_k_ft_md05": float(xfk), "r2": float(r2)}


def linear_flow_pressure(t_hours: float, q: float, Bo: float, mu: float, h: float, porosity: float, ct: float,
                         k: float, xf: float) -> float:
    """Pressure drop during linear flow to an infinite-conductivity fracture, psi.

    Δp = 4.064 q Bo / (h xf) · √(μ t / (k φ ct))

    Args:
        t_hours: time, hours.
        q: rate, STB/d.
        Bo, mu, h, porosity, ct: fluid and rock data.
        k: permeability, md.
        xf: fracture half-length, ft.
    """
    return 4.064 * q * Bo / (h * xf) * math.sqrt(mu * t_hours / (k * porosity * ct))
