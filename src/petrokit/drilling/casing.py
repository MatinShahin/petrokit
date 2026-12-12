"""Casing strength and design checks (API Bulletin 5C3 / ISO 10400 formulas,
as presented in Bourgoyne et al., *Applied Drilling Engineering*, casing
design chapter).

Units: diameters and wall thickness in, yield strength psi, pressure psi,
force lbf.
"""
from __future__ import annotations

import math

GRADE_YIELD_PSI = {"H40": 40000, "J55": 55000, "K55": 55000, "N80": 80000, "L80": 80000, "C90": 90000,
                   "C95": 95000, "T95": 95000, "P110": 110000, "Q125": 125000}


def _yp(grade_or_yield):
    if isinstance(grade_or_yield, str):
        return GRADE_YIELD_PSI[grade_or_yield.upper()]
    return float(grade_or_yield)


def _collapse_constants(yp):
    A = 2.8762 + 0.10679e-5 * yp + 0.21301e-10 * yp**2 - 0.53132e-16 * yp**3
    B = 0.026233 + 0.50609e-6 * yp
    C = -465.93 + 0.030867 * yp - 0.10483e-7 * yp**2 + 0.36989e-13 * yp**3
    ba = B / A
    x = 3.0 * ba / (2.0 + ba)
    F = 46.95e6 * x**3 / (yp * (x - ba) * (1.0 - x) ** 2)
    G = F * ba
    return A, B, C, F, G


def collapse_rating(od: float, wall: float, grade: str | float) -> dict:
    """API 5C3 minimum collapse resistance, with the governing regime.

    Regimes by D/t: yield, plastic, transition, elastic.

    Args:
        od: outside diameter, in.
        wall: nominal wall thickness, in.
        grade: API grade (``"N80"``) or minimum yield strength, psi.

    Returns:
        ``{"collapse_psi", "regime", "D_over_t"}`` (rounded to 10 psi as in the API tables).
    """
    yp = _yp(grade)
    A, B, C, F, G = _collapse_constants(yp)
    dt = od / wall
    dt_yp = (math.sqrt((A - 2.0) ** 2 + 8.0 * (B + C / yp)) + (A - 2.0)) / (2.0 * (B + C / yp))
    dt_pt = yp * (A - F) / (C + yp * (B - G))
    dt_te = (2.0 + B / A) / (3.0 * B / A)
    if dt <= dt_yp:
        p, regime = 2.0 * yp * (dt - 1.0) / dt**2, "yield"
    elif dt <= dt_pt:
        p, regime = yp * (A / dt - B) - C, "plastic"
    elif dt <= dt_te:
        p, regime = yp * (F / dt - G), "transition"
    else:
        p, regime = 46.95e6 / (dt * (dt - 1.0) ** 2), "elastic"
    return {"collapse_psi": round(p / 10.0) * 10.0, "regime": regime, "D_over_t": dt}


def burst_rating(od: float, wall: float, grade: str | float, tolerance: float = 0.875) -> float:
    """API internal-yield (burst) pressure, Barlow: p = 0.875 · 2 Yp t / D, psi
    (rounded to 10 psi)."""
    p = tolerance * 2.0 * _yp(grade) * wall / od
    return round(p / 10.0) * 10.0


def body_yield_strength(od: float, wall: float, grade: str | float) -> float:
    """Pipe-body yield strength in tension, lbf: Fy = π/4 (D² - d²) Yp."""
    d = od - 2.0 * wall
    return math.pi / 4.0 * (od**2 - d**2) * _yp(grade)


def casing_design_check(od: float, wall: float, grade: str | float, collapse_load_psi: float,
                        burst_load_psi: float, tension_load_lbf: float, sf_collapse: float = 1.125,
                        sf_burst: float = 1.1, sf_tension: float = 1.8) -> dict:
    """Uniaxial design check of one casing string against given loads.

    Args:
        od, wall, grade: pipe.
        collapse_load_psi: maximum net external pressure, psi.
        burst_load_psi: maximum net internal pressure, psi.
        tension_load_lbf: maximum axial load (buoyed weight + overpull), lbf.
        sf_collapse, sf_burst, sf_tension: required design factors.

    Returns:
        ratings, actual safety factors and pass/fail for each load.
    """
    c = collapse_rating(od, wall, grade)["collapse_psi"]
    b = burst_rating(od, wall, grade)
    t = body_yield_strength(od, wall, grade)
    sfc, sfb, sft = c / collapse_load_psi, b / burst_load_psi, t / tension_load_lbf
    return {"collapse_rating_psi": c, "burst_rating_psi": b, "tension_rating_lbf": t,
            "SF_collapse": sfc, "SF_burst": sfb, "SF_tension": sft,
            "collapse_ok": sfc >= sf_collapse, "burst_ok": sfb >= sf_burst, "tension_ok": sft >= sf_tension}


def biaxial_collapse_factor(axial_stress_psi: float, yield_psi: float) -> float:
    """Reduction of the collapse yield strength under axial tension
    (API 5C3 equivalent-grade formula), Yp_a / Yp.

    Yp_a = Yp [√(1 - 0.75 (σa/Yp)²) - 0.5 σa/Yp]
    """
    r = axial_stress_psi / yield_psi
    return math.sqrt(1.0 - 0.75 * r * r) - 0.5 * r
