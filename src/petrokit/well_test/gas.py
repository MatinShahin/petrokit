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

    Returns ``{"p_psia": [...], "m_psia2_cp": [...]}``.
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
