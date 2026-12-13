"""Hole cleaning, rate of penetration and triaxial pipe stress (Bourgoyne et
al., *Applied Drilling Engineering*: hydraulics, rotary drilling and casing
design chapters).

Units: diameters in, velocity ft/s, density ppg, consistency K eq. cp,
pressure psi, stress psi.
"""
from __future__ import annotations

import math

import numpy as np

from .hydraulics import annular_velocity


def cuttings_slip_velocity(q: float, d_hole: float, d_pipe: float, rho_mud: float, n: float, K: float,
                           cutting_diameter_in: float = 0.25, rho_cuttings: float = 21.0) -> dict:
    """Cuttings slip velocity and transport ratio, Moore's correlation.

    Apparent viscosity of the power-law mud in the annulus:
    μa = (K/144) ((d2-d1)/va)^(1-n) ((2 + 1/n)/0.0208)^n
    Slip velocity by particle Reynolds number (NRe = 928 ρf vs ds / μa):
    NRe > 300: vs = 1.54 √(ds (ρs-ρf)/ρf); 3-300: vs = 2.90 ds (ρs-ρf)^0.667 / (ρf^0.333 μa^0.333);
    NRe < 3: vs = 82.87 ds² (ρs-ρf) / μa.

    Args:
        q: flow rate, gpm.
        d_hole, d_pipe: hole and pipe OD, in.
        rho_mud: mud density, ppg.
        n, K: power-law parameters (K in eq. cp), e.g. from :func:`fann_rheology`.
        cutting_diameter_in: equivalent cutting diameter, in.
        rho_cuttings: cuttings density, ppg (sandstone ≈ 21.7, shale ≈ 20).

    Returns:
        annular velocity, apparent viscosity, slip velocity, net cuttings
        velocity and transport ratio (> 0.5 is usually adequate).
    """
    va = annular_velocity(q, d_hole, d_pipe)
    mua = K / 144.0 * ((d_hole - d_pipe) / va) ** (1 - n) * ((2 + 1 / n) / 0.0208) ** n
    ds, dr = cutting_diameter_in, rho_cuttings - rho_mud
    vs = 1.54 * math.sqrt(ds * dr / rho_mud)
    regime = "turbulent"
    if 928.0 * rho_mud * vs * ds / mua < 300:
        vs = 2.90 * ds * dr**0.667 / (rho_mud**0.333 * mua**0.333)
        regime = "intermediate"
        if 928.0 * rho_mud * vs * ds / mua < 3:
            vs = 82.87 * ds * ds * dr / mua
            regime = "laminar"
    return {"annular_velocity_ft_s": va, "mu_apparent_cp": mua, "slip_velocity_ft_s": vs, "slip_regime": regime,
            "cuttings_velocity_ft_s": va - vs, "transport_ratio": 1.0 - vs / va}


def bourgoyne_young_rop(a: list[float], depth: float, pore_gradient_ppg: float, ecd_ppg: float,
                        wob_per_in: float, rpm: float, tooth_wear: float, jet_impact_term: float,
                        threshold_wob_per_in: float = 0.0) -> float:
    """Rate of penetration, Bourgoyne & Young (1974) eight-term model, ft/h.

    ln R = a1 + Σ (j = 2 to 8) aj xj, with
    x2 = 10000 - D, x3 = D^0.69 (gp - 9), x4 = D (gp - ρc),
    x5 = ln[((W/d) - (W/d)t) / (4 - (W/d)t)], x6 = ln(N/60), x7 = -h,
    x8 = jet-impact term (e.g. Fj/1000 normalised, as used to fit a1..a8).

    Args:
        a: coefficients [a1..a8].
        depth: true vertical depth, ft.
        pore_gradient_ppg: pore pressure gradient, ppg.
        ecd_ppg: equivalent circulating density, ppg.
        wob_per_in: weight on bit per inch of bit diameter, 1000 lbf/in.
        rpm: rotary speed.
        tooth_wear: fractional tooth dullness h (0 new, 1 worn).
        jet_impact_term: hydraulics term x8.
        threshold_wob_per_in: threshold bit weight, 1000 lbf/in.
    """
    x = _by_terms(depth, pore_gradient_ppg, ecd_ppg, wob_per_in, rpm, tooth_wear, jet_impact_term,
                  threshold_wob_per_in)
    return float(math.exp(a[0] + float(np.dot(a[1:], x))))


def _by_terms(D, gp, ecd, w, N, h, x8, wt):
    return np.array([10000.0 - D, D**0.69 * (gp - 9.0), D * (gp - ecd),
                     math.log((w - wt) / (4.0 - wt)), math.log(N / 60.0), -h, x8])


def fit_bourgoyne_young(rop: list[float], depth: list[float], pore_gradient_ppg: list[float], ecd_ppg: list[float],
                        wob_per_in: list[float], rpm: list[float], tooth_wear: list[float],
                        jet_impact_term: list[float], threshold_wob_per_in: float = 0.0) -> dict:
    """Least-squares fit of the eight Bourgoyne-Young coefficients to offset-well
    data (multiple linear regression on ln R). Needs at least 8 points with
    varied parameters (30+ recommended).

    Returns:
        dict with the coefficient list ``a`` (a1 to a8) and ``r2``.
    """
    X = np.array([_by_terms(*row, threshold_wob_per_in) for row in
                  zip(depth, pore_gradient_ppg, ecd_ppg, wob_per_in, rpm, tooth_wear, jet_impact_term)])
    A = np.column_stack([np.ones(len(X)), X])
    y = np.log(np.asarray(rop, float))
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    r2 = 1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2)
    return {"a": coef.tolist(), "r2": float(r2)}


def triaxial_stress(od: float, wall: float, p_internal: float, p_external: float, axial_force_lbf: float,
                    yield_psi: float, bending_stress_psi: float = 0.0) -> dict:
    """Von Mises equivalent (triaxial) stress at the inner and outer wall of a
    pipe, Lamé thick-wall solution (ISO 10400 / API TR 5C3 approach).

    Args:
        od, wall: pipe OD and wall thickness, in.
        p_internal, p_external: internal and external pressure, psi.
        axial_force_lbf: axial force (tension positive), lbf.
        yield_psi: minimum yield strength, psi.
        bending_stress_psi: additional axial bending stress at the wall, psi.

    Returns:
        radial, hoop and axial stresses and the VME stress at both walls, and
        the triaxial safety factor (yield / max VME).
    """
    ro, ri = od / 2.0, od / 2.0 - wall
    area = math.pi * (ro**2 - ri**2)
    sa = axial_force_lbf / area + bending_stress_psi
    out = {}
    for name, r in (("inner", ri), ("outer", ro)):
        A = (p_internal * ri**2 - p_external * ro**2) / (ro**2 - ri**2)
        B = (p_internal - p_external) * ri**2 * ro**2 / (ro**2 - ri**2)
        sr = A - B / r**2
        sh = A + B / r**2
        vme = math.sqrt(0.5 * ((sa - sh) ** 2 + (sh - sr) ** 2 + (sr - sa) ** 2))
        out[name] = {"radial_psi": sr, "hoop_psi": sh, "axial_psi": sa, "vme_psi": vme}
    vmax = max(out["inner"]["vme_psi"], out["outer"]["vme_psi"])
    out["SF_triaxial"] = yield_psi / vmax if vmax > 0 else math.inf
    return out
