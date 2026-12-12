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


def _chen_moody(nre, rel):
    a = rel / 3.7065 - 5.0452 / nre * math.log10(rel**1.1098 / 2.8257 + (7.149 / nre) ** 0.8981)
    return 1.0 / (-2.0 * math.log10(a)) ** 2


def gas_well_static_bhp(p_wh: float, tvd: float, gamma_g: float, T_wh: float, T_bh: float) -> float:
    """Static bottom-hole pressure of a gas well, average temperature and
    z-factor method, psia.

    pws = pts exp(0.01875 γg D / (z̄ T̄)), iterating on z̄ at the average pressure.
    """
    from ..pvt.gas import z_factor

    t_avg = 0.5 * (T_wh + T_bh)
    p = p_wh * (1 + 0.0000347 * gamma_g * tvd)
    for _ in range(50):
        z = z_factor(0.5 * (p_wh + p), t_avg, gamma_g)
        p_new = p_wh * math.exp(0.01875 * gamma_g * tvd / (z * (t_avg + 459.67)))
        if abs(p_new - p) < 0.01:
            break
        p = p_new
    return p_new


def gas_well_flowing_bhp(p_wh: float, q_gas: float, md: float, tvd: float, d_in: float, gamma_g: float,
                         T_wh: float, T_bh: float, roughness_in: float = 0.0006) -> dict:
    """Flowing bottom-hole pressure of a dry-gas well, average temperature and
    z-factor method (Guo et al., gas well deliverability).

    pwf² = e^s pwh² + 6.67e-4 (e^s - 1) f q² z̄² T̄² / (d⁵ cos θ),
    s = 0.0375 γg TVD / (z̄ T̄), Moody friction factor from Chen's equation,
    NRe = 20.09 γg q / (d μ̄).

    Args:
        p_wh: flowing wellhead pressure, psia.
        q_gas: gas rate, Mscf/d.
        md, tvd: measured and true vertical depth, ft.
        d_in: tubing ID, in.
        gamma_g: gas gravity.
        T_wh, T_bh: wellhead and bottom-hole temperatures, °F.
        roughness_in: absolute roughness, in.

    Returns:
        ``{"pwf_psia", "z_avg", "f_moody", "NRe"}``
    """
    from ..pvt.gas import gas_viscosity_lge, z_factor

    t_avg = 0.5 * (T_wh + T_bh)
    t_r = t_avg + 459.67
    cos_t = tvd / md
    p = gas_well_static_bhp(p_wh, tvd, gamma_g, T_wh, T_bh)
    for _ in range(50):
        pa = 0.5 * (p_wh + p)
        z = z_factor(pa, t_avg, gamma_g)
        mu = gas_viscosity_lge(pa, t_avg, gamma_g, z)
        nre = 20.09 * gamma_g * q_gas / (d_in * mu)
        f = _chen_moody(nre, roughness_in / d_in)
        s = 0.0375 * gamma_g * tvd / (z * t_r)
        p2 = math.exp(s) * p_wh**2 + 6.67e-4 * (math.exp(s) - 1.0) * f * q_gas**2 * z**2 * t_r**2 / (d_in**5 * cos_t)
        p_new = math.sqrt(p2)
        if abs(p_new - p) < 0.01:
            p = p_new
            break
        p = p_new
    return {"pwf_psia": p, "z_avg": z, "f_moody": f, "NRe": nre}
