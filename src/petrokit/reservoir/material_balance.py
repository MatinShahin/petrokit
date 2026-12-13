"""Material balance (Ahmed, *Reservoir Engineering Handbook*; Havlena & Odeh
straight-line method).

Units: pressure psia, Np STB, Gp and Rp scf (scf/STB), Wp STB, Bo and Bw rb/STB,
Bg rb/scf (note: **bbl per scf**, not ft3), compressibility 1/psi.
"""
from __future__ import annotations

import numpy as np


def _arr(x):
    return np.asarray(x, dtype=float)


def havlena_odeh_terms(p: list[float], Np: list[float], Rp: list[float], Bo: list[float],
                       Rs: list[float], Bg: list[float], Boi: float, Rsi: float, Bgi: float,
                       Wp: list[float] | None = None, Bw: float = 1.0, m: float = 0.0,
                       cw: float = 0.0, cf: float = 0.0, swi: float = 0.0) -> dict:
    """Underground withdrawal F and expansion terms Eo, Eg, Ef,w for an oil
    reservoir, at each pressure step.

    F    = Np [Bo + (Rp - Rs) Bg] + Wp Bw
    Eo   = (Bo - Boi) + (Rsi - Rs) Bg
    Eg   = Boi (Bg / Bgi - 1)
    Efw  = (1 + m) Boi (cw Swi + cf) Δp / (1 - Swi)

    Args:
        p: reservoir pressures, psia (first value = initial pressure).
        Np: cumulative oil, STB.
        Rp: cumulative produced GOR, scf/STB.
        Bo: oil FVF at each pressure, rb/STB (two-phase FVF ok above pb with Rs = Rsi).
        Rs: solution GOR at each pressure, scf/STB.
        Bg: gas FVF at each pressure, rb/scf.
        Boi, Rsi, Bgi: initial values.
        Wp: cumulative water, STB (default zeros).
        Bw: water FVF, rb/STB.
        m: initial gas-cap to oil-zone volume ratio.
        cw, cf: water and formation compressibility, 1/psi.
        swi: initial water saturation, fraction.

    Returns:
        dict of lists: F, Eo, Eg, Efw, Et (= Eo + m Eg + Efw).
    """
    p, Np, Rp, Bo, Rs, Bg = map(_arr, (p, Np, Rp, Bo, Rs, Bg))
    Wp = np.zeros_like(Np) if Wp is None else _arr(Wp)
    dp = p[0] - p
    F = Np * (Bo + (Rp - Rs) * Bg) + Wp * Bw
    Eo = (Bo - Boi) + (Rsi - Rs) * Bg
    Eg = Boi * (Bg / Bgi - 1.0)
    Efw = (1.0 + m) * Boi * (cw * swi + cf) * dp / (1.0 - swi) if swi < 1 else np.zeros_like(p)
    Et = Eo + m * Eg + Efw
    return {k: v.tolist() for k, v in dict(F=F, Eo=Eo, Eg=Eg, Efw=Efw, Et=Et).items()}


def ooip_havlena_odeh(F: list[float], Et: list[float], through_origin: bool = True) -> dict:
    """Estimate N from the straight line F = N · Et (no water influx).

    Args:
        F: underground withdrawal, rb.
        Et: total expansion per STB, rb/STB.
        through_origin: force the line through (0, 0), as theory requires.

    Returns:
        ``{"N_STB", "intercept", "r2"}``
    """
    F, Et = _arr(F), _arr(Et)
    mask = Et > 0
    F, Et = F[mask], Et[mask]
    if through_origin:
        N = float(np.sum(F * Et) / np.sum(Et * Et))
        b = 0.0
    else:
        N, b = (float(v) for v in np.polyfit(Et, F, 1))
    pred = N * Et + b
    ss_res = float(np.sum((F - pred) ** 2))
    ss_tot = float(np.sum((F - F.mean()) ** 2)) or 1.0
    return {"N_STB": N, "intercept": b, "r2": 1.0 - ss_res / ss_tot}


def drive_indices(Np: float, Rp: float, Bo: float, Rs: float, Bg: float, Boi: float, Rsi: float,
                  Bgi: float, N: float, m: float = 0.0, We: float = 0.0, Wp: float = 0.0,
                  Bw: float = 1.0) -> dict:
    """Drive indices (depletion, gas-cap, water) at one time step; they sum to 1
    when rock and water expansion are negligible.

    Args: as in :func:`havlena_odeh_terms`; ``N`` is OOIP (STB) and ``We`` the
    cumulative water influx (rb).
    """
    A = Np * (Bo + (Rp - Rs) * Bg)
    ddi = N * ((Bo - Boi) + (Rsi - Rs) * Bg) / A
    sdi = N * m * Boi * (Bg / Bgi - 1.0) / A
    wdi = (We - Wp * Bw) / A
    return {"DDI": float(ddi), "SDI": float(sdi), "WDI": float(wdi), "sum": float(ddi + sdi + wdi)}


def p_over_z_ogip(p: list[float], z: list[float], Gp: list[float]) -> dict:
    """Gas in place from the p/z plot of a volumetric gas reservoir.

    p/z = pi/zi · (1 - Gp / G), a straight line whose x-intercept is G.

    Args:
        p: reservoir pressures, psia.
        z: z-factors at those pressures.
        Gp: cumulative gas produced, scf.

    Returns:
        ``{"G_scf", "pi_over_zi", "slope", "r2"}``
    """
    y = _arr(p) / _arr(z)
    x = _arr(Gp)
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    r2 = 1.0 - float(np.sum((y - pred) ** 2)) / (float(np.sum((y - y.mean()) ** 2)) or 1.0)
    return {"G_scf": float(-intercept / slope), "pi_over_zi": float(intercept),
            "slope": float(slope), "r2": r2}


def campbell_plot_data(F: list[float], Et: list[float]) -> dict:
    """Campbell plot (F/Et vs F) for an oil reservoir. A horizontal line at N
    indicates a volumetric reservoir; a rising trend indicates water influx or
    an underestimated gas cap.

    Returns a dict with the lists ``x_F`` and ``y_F_over_Et`` and the
    ``trend_slope`` of y against x.
    """
    F, Et = _arr(F), _arr(Et)
    m = Et > 0
    y = F[m] / Et[m]
    slope = float(np.polyfit(F[m], y, 1)[0]) if m.sum() > 1 else 0.0
    return {"x_F": F[m].tolist(), "y_F_over_Et": y.tolist(), "trend_slope": slope}


def cole_plot_data(Gp: list[float], Bg: list[float], Bgi: float, Wp: list[float] | None = None,
                   Bw: float = 1.0) -> dict:
    """Cole plot for a gas reservoir: (Gp Bg + Wp Bw) / (Bg - Bgi) vs Gp.
    Constant = volumetric (equals G); rising = water drive.

    Args:
        Gp: cumulative gas, scf.
        Bg: gas FVF at each step, rb/scf (any consistent unit with Bgi and Bw).
        Bgi: initial gas FVF.
        Wp: cumulative water produced (default zero).
        Bw: water FVF.

    Returns:
        dict with the lists ``x_Gp`` and ``y`` and the ``trend_slope``.
    """
    Gp, Bg = _arr(Gp), _arr(Bg)
    Wp = np.zeros_like(Gp) if Wp is None else _arr(Wp)
    m = Bg > Bgi
    y = (Gp[m] * Bg[m] + Wp[m] * Bw) / (Bg[m] - Bgi)
    slope = float(np.polyfit(Gp[m], y, 1)[0]) if m.sum() > 1 else 0.0
    return {"x_Gp": Gp[m].tolist(), "y": y.tolist(), "trend_slope": slope}
