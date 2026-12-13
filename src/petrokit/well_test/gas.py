"""Real-gas pseudo-pressure (Al-Hussainy, Ramey & Crawford, 1966), used to
analyse gas-well tests and to compute gas inflow at high pressure.
"""
from __future__ import annotations

import numpy as np

from ..pvt.gas import gas_viscosity_lge, z_factor
from ..units import field_units


@field_units(p="psi", T="degF")
def pseudo_pressure(p: float, T: float, gamma_g: float, y_h2s: float = 0.0, y_co2: float = 0.0,
                    p_ref: float = 14.7, n: int = 200) -> float:
    """Real-gas pseudo-pressure m(p) = 2 ∫ p/(μ z) dp, psia²/cp.

    Integrated with the trapezoidal rule on ``n`` points using DAK z-factor and
    Lee-Gonzalez-Eakin viscosity.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        gamma_g: gas specific gravity.
        y_h2s, y_co2: sour-gas mole fractions.
        p_ref: lower integration limit, psia.
        n: integration points.
    """
    ps = np.linspace(p_ref, p, n)
    f = []
    for x in ps:
        z = z_factor(x, T, gamma_g, y_h2s, y_co2)
        f.append(2.0 * x / (gas_viscosity_lge(x, T, gamma_g, z) * z))
    return float(np.trapezoid(f, ps) if hasattr(np, "trapezoid") else np.trapz(f, ps))


def pseudo_pressure_table(p_max: float, T: float, gamma_g: float, n_points: int = 30,
                          y_h2s: float = 0.0, y_co2: float = 0.0) -> dict:
    """Table of m(p) from 14.7 psia to ``p_max``, cumulative trapezoid.

    Returns a dict with the lists ``p_psia`` and ``m_psia2_cp``.
    """
    ps = np.linspace(14.7, p_max, max(n_points * 5, 50))
    f = np.array([2 * x / (gas_viscosity_lge(x, T, gamma_g, z) * z)
                  for x, z in ((x, z_factor(x, T, gamma_g, y_h2s, y_co2)) for x in ps)])
    m = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(ps))])
    idx = np.linspace(0, len(ps) - 1, n_points).astype(int)
    return {"p_psia": ps[idx].tolist(), "m_psia2_cp": m[idx].tolist()}


def gas_rate_pseudo_pressure(k: float, h: float, m_avg: float, m_wf: float, T: float, re: float, rw: float,
                             skin: float = 0.0) -> float:
    """Pseudo-steady-state gas rate in pseudo-pressure form, Mscf/d.

    q = k h [m(p̄) - m(pwf)] / [1422 T (ln(re/rw) - 0.75 + s)]
    """
    import math

    return k * h * (m_avg - m_wf) / (1422.0 * (T + 459.67) * (math.log(re / rw) - 0.75 + skin))


def gas_horner_analysis(dt: list[float], pws: list[float], tp: float, pwf_shutin: float, q_gas: float,
                        T: float, gamma_g: float, h: float, porosity: float, rw: float,
                        window: list[float] | None = None) -> dict:
    """Gas-well buildup, Horner analysis in real-gas pseudo-pressure.

    k = 1637 q T / (m h), with q in Mscf/d, T in °R and m in psia²/cp per cycle;
    s' = 1.151 [(m1hr - mwf)/m - log(k/(φ μi cti rw²)) + 3.23] (apparent skin,
    includes any rate-dependent skin). μi and cti are evaluated at p*.

    Args:
        dt: shut-in times, hours.
        pws: shut-in pressures, psia.
        tp: producing time, hours.
        pwf_shutin: flowing pressure at shut-in, psia.
        q_gas: gas rate before shut-in, Mscf/d.
        T: reservoir temperature, °F.
        gamma_g: gas gravity.
        h, porosity, rw: rock and well data.
        window: [Δt_start, Δt_end] of the straight line (default: last half of the points).

    Returns:
        dict with m (psia²/cp/cycle), k, apparent skin, p* and m(p*).
    """
    import math

    from ..pvt.gas import gas_compressibility, gas_viscosity_lge, z_factor

    dt = np.asarray(dt, float)
    pws = np.asarray(pws, float)
    tab = pseudo_pressure_table(float(max(pws.max(), pwf_shutin) * 1.3), T, gamma_g, n_points=120)
    mp = lambda p: np.interp(p, tab["p_psia"], tab["m_psia2_cp"])
    m_ws, m_wf = mp(pws), float(mp(pwf_shutin))
    x = np.log10((tp + dt) / dt)
    if window is None:
        sel = np.arange(len(dt)) >= len(dt) // 2
    else:
        sel = (dt >= window[0]) & (dt <= window[1])
    slope, intercept = np.polyfit(x[sel], m_ws[sel], 1)
    m = -slope
    k = 1637.0 * q_gas * (T + 459.67) / (m * h)
    m_star = intercept
    p_star = float(np.interp(m_star, tab["m_psia2_cp"], tab["p_psia"]))
    z = z_factor(p_star, T, gamma_g)
    mu_i = gas_viscosity_lge(p_star, T, gamma_g, z)
    ct_i = gas_compressibility(p_star, T, gamma_g)
    m1 = m_star - m * math.log10(tp + 1.0)
    s = 1.151 * ((m1 - m_wf) / m - math.log10(k / (porosity * mu_i * ct_i * rw * rw)) + 3.23)
    return {"m_psia2_cp_cycle": float(m), "k_md": float(k), "skin_apparent": float(s), "p_star_psia": p_star,
            "m_star_psia2_cp": float(m_star), "mu_i_cp": mu_i, "ct_i_1_psi": ct_i}
