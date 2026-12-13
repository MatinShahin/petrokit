"""Water influx from aquifers (Ahmed, *Reservoir Engineering Handbook*, water
influx chapter): Schilthuis steady state, van Everdingen-Hurst unsteady state
(radial, infinite or finite) and Fetkovich pseudo-steady state.

Units: pressure psia, time days, permeability md, viscosity cp,
compressibility 1/psi, radius and thickness ft, influx rb.
"""
from __future__ import annotations

import math

import numpy as np
import cmath

from .._laplace import K_ratio, ive_full, kve_full, talbot


def _refine_history(times, pressures, substeps):
    """Split each interval into ``substeps`` with linearly interpolated pressure."""
    t = np.asarray(times, float)
    p = np.asarray(pressures, float)
    if substeps <= 1 or len(t) < 2:
        return t, p, np.arange(len(t))
    tt = np.concatenate([np.linspace(t[i], t[i + 1], substeps + 1)[:-1] for i in range(len(t) - 1)] + [t[-1:]])
    idx = np.arange(len(t)) * substeps
    return tt, np.interp(tt, t, p), idx


# ---------------------------------------------------------------- Laplace-space solutions
def _wd_laplace(s, reD):
    """Laplace-space dimensionless cumulative influx (constant terminal pressure)."""
    r = cmath.sqrt(s)
    if reD is None or not math.isfinite(reD):
        return K_ratio(1, 0, r) / (s**1.5)
    a = reD * r
    e = cmath.exp(2.0 * (r - a))
    num = ive_full(1, a) * kve_full(1, r) - kve_full(1, a) * ive_full(1, r) * e
    den = s**1.5 * (ive_full(0, r) * kve_full(1, a) * e + kve_full(0, r) * ive_full(1, a))
    return num / den


def van_everdingen_hurst_wd(tD: float, reD: float | None = None) -> float:
    """Dimensionless cumulative influx WD(tD) for a radial aquifer
    (constant-terminal-pressure solution), by numerical (fixed-Talbot)
    inversion of the Laplace-space solution.

    Args:
        tD: dimensionless time.
        reD: aquifer-to-reservoir radius ratio (None = infinite aquifer).
    """
    if tD <= 0:
        return 0.0
    if reD is not None and tD > 50 * reD**2:
        return (reD**2 - 1.0) / 2.0  # fully depleted finite aquifer
    return talbot(lambda s: _wd_laplace(s, reD), tD)


def aquifer_constant(porosity: float, ct: float, re: float, h: float, theta_deg: float = 360.0) -> float:
    """van Everdingen-Hurst aquifer constant U = 1.119 φ ct re² h (θ/360), bbl/psi."""
    return 1.119 * porosity * ct * re**2 * h * theta_deg / 360.0


def dimensionless_time(t_days: float, k: float, porosity: float, mu_w: float, ct: float, re: float) -> float:
    """tD = 0.006328 k t / (φ μw ct re²), t in days."""
    return 0.006328 * k * t_days / (porosity * mu_w * ct * re**2)


def influx_van_everdingen_hurst(times_days: list[float], pressures: list[float], k: float, porosity: float,
                                mu_w: float, ct: float, re: float, h: float, theta_deg: float = 360.0,
                                reD: float | None = None, substeps: int = 10) -> dict:
    """Cumulative water influx by superposition of pressure steps at the
    reservoir-aquifer boundary (van Everdingen & Hurst, 1949).

    The boundary pressure history is discretised with the usual averaging:
    Δp_0 = (pi - p1)/2, Δp_j = (p_{j-1} - p_{j+1})/2.

    Args:
        times_days: times, days (first = 0 at initial pressure).
        pressures: boundary pressure at each time, psia.
        k, porosity, mu_w, ct: aquifer properties.
        re: reservoir (inner aquifer) radius, ft.
        h: aquifer thickness, ft.
        theta_deg: encroachment angle, degrees.
        reD: aquifer outer/inner radius ratio (None = infinite).
        substeps: each interval is split into this many steps with linearly
            interpolated pressure. With the default 10 the result is within
            about 0.5% of the fully converged convolution; 1 reproduces the
            classic hand calculation (coarse, up to ~20% low at the first step).

    Returns:
        dict with the lists ``t_days`` and ``We_rb`` at the input times, and
        the aquifer constant ``U_bbl_psi``.
    """
    t0 = np.asarray(times_days, float)
    t, p, keep = _refine_history(times_days, pressures, substeps)
    U = aquifer_constant(porosity, ct, re, h, theta_deg)
    n = len(t)
    dps = np.zeros(n)
    dps[0] = (p[0] - p[1]) / 2.0 if n > 1 else 0.0
    for j in range(1, n - 1):
        dps[j] = (p[j - 1] - p[j + 1]) / 2.0
    # superposition, vectorised over the unique time differences
    dt_mat = t[:, None] - t[None, :]
    lower = np.tril(np.ones((n, n), bool), k=-1)
    keys = np.round(dt_mat[lower], 8)
    uniq, inv = np.unique(keys, return_inverse=True)
    wd_vals = np.array([van_everdingen_hurst_wd(dimensionless_time(x, k, porosity, mu_w, ct, re), reD) for x in uniq])
    W = np.zeros((n, n))
    W[lower] = wd_vals[inv]
    we = (U * (W @ dps)).tolist()
    return {"t_days": t0.tolist(), "We_rb": [float(we[i]) for i in keep], "U_bbl_psi": float(U)}


def influx_fetkovich(times_days: list[float], pressures: list[float], k: float, porosity: float, mu_w: float,
                     ct: float, re: float, ra: float, h: float, theta_deg: float = 360.0) -> dict:
    """Cumulative water influx, Fetkovich (1971) pseudo-steady-state aquifer.

    Wei = ct Wi pi, Wi = π (ra² - re²) h φ (θ/360) / 5.615
    J = 0.00708 k h (θ/360) / (μw (ln(ra/re) - 0.75))
    ΔWe_n = Wei/pi (p̄a,n-1 - p̄n)(1 - exp(-J pi Δt / Wei))

    Args:
        times_days, pressures: boundary pressure history (first = initial).
        k, porosity, mu_w, ct: aquifer properties.
        re: reservoir radius, ft.
        ra: aquifer outer radius, ft.
        h: thickness, ft.
        theta_deg: encroachment angle.

    Returns:
        ``{"t_days", "We_rb", "Wei_rb", "J_bbl_d_psi"}``
    """
    t = np.asarray(times_days, float)
    p = np.asarray(pressures, float)
    f = theta_deg / 360.0
    pi = p[0]
    wi = math.pi * (ra**2 - re**2) * h * porosity * f / 5.615
    wei = ct * wi * pi
    J = 0.00708 * k * h * f / (mu_w * (math.log(ra / re) - 0.75))
    we, pa = [0.0], pi
    for n in range(1, len(t)):
        dt = t[n] - t[n - 1]
        pbar = 0.5 * (p[n - 1] + p[n])
        dwe = wei / pi * (pa - pbar) * (1.0 - math.exp(-J * pi * dt / wei))
        we.append(we[-1] + dwe)
        pa = pi * (1.0 - we[-1] / wei)
    return {"t_days": t.tolist(), "We_rb": we, "Wei_rb": wei, "J_bbl_d_psi": J}


def influx_schilthuis(times_days: list[float], pressures: list[float], C: float) -> dict:
    """Steady-state influx, Schilthuis (1936): We = C ∫ (pi - p) dt.

    Args:
        times_days, pressures: boundary pressure history (first = initial).
        C: influx constant, bbl/day/psi.
    """
    t = np.asarray(times_days, float)
    dp = np.asarray(pressures, float)[0] - np.asarray(pressures, float)
    we = np.concatenate([[0.0], np.cumsum(0.5 * (dp[1:] + dp[:-1]) * np.diff(t))]) * C
    return {"t_days": t.tolist(), "We_rb": we.tolist()}


# ---------------------------------------------------------------- Carter-Tracy
def _pd_laplace(s):
    r = cmath.sqrt(s)
    return K_ratio(0, 1, r) / (s * r)


def dimensionless_pressure_infinite(tD: float) -> float:
    """Constant-rate dimensionless pressure pD(tD) at the inner boundary of an
    infinite radial aquifer (fixed-Talbot inversion), used by Carter-Tracy."""
    if tD <= 0:
        return 0.0
    return talbot(_pd_laplace, tD)


def influx_carter_tracy(times_days: list[float], pressures: list[float], k: float, porosity: float,
                        mu_w: float, ct: float, re: float, h: float, theta_deg: float = 360.0,
                        substeps: int = 10) -> dict:
    """Cumulative water influx, Carter & Tracy (1960) approximation of the
    van Everdingen-Hurst solution, infinite radial aquifer. No superposition is
    needed, so it is fast for long histories.

    We_n = We_{n-1} + (tD_n - tD_{n-1}) [U Δp_n - We_{n-1} pD'(tD_n)] / [pD(tD_n) - tD_{n-1} pD'(tD_n)]

    Accuracy: Carter-Tracy assumes a constant influx rate within each step, so
    its error depends on the shape of the pressure history and does not vanish
    with smaller steps: about +4% for a sudden pressure drop, about -7% for a
    linear decline, and 15-35% low when the decline accelerates late in the
    history or only a few widely spaced points are given (checked against the
    exact van Everdingen-Hurst convolution).
    Sub-stepping (default 10 per interval) removes the extra error of long
    steps. :func:`influx_van_everdingen_hurst` is exact and, in petrokit, fast;
    use it for history matching and keep Carter-Tracy for comparison with
    simulators that use it.

    Args: as in :func:`influx_van_everdingen_hurst`; ``substeps`` splits each
    interval with linearly interpolated pressure (1 = classic form).

    Returns:
        ``{"t_days", "We_rb", "U_bbl_psi"}`` at the input times.
    """
    t0 = np.asarray(times_days, float)
    t, p, keep = _refine_history(times_days, pressures, substeps)
    U = aquifer_constant(porosity, ct, re, h, theta_deg)
    we = [0.0]
    for n in range(1, len(t)):
        td_n = dimensionless_time(t[n], k, porosity, mu_w, ct, re)
        td_m = dimensionless_time(t[n - 1], k, porosity, mu_w, ct, re)
        pd = dimensionless_pressure_infinite(td_n)
        hstep = max(td_n * 1e-4, 1e-8)
        dpd = (dimensionless_pressure_infinite(td_n + hstep) - dimensionless_pressure_infinite(td_n - hstep)) / (2 * hstep)
        dp = p[0] - p[n]
        we.append(we[-1] + (td_n - td_m) * (U * dp - we[-1] * dpd) / (pd - td_m * dpd))
    return {"t_days": t0.tolist(), "We_rb": [float(we[i]) for i in keep], "U_bbl_psi": float(U)}
