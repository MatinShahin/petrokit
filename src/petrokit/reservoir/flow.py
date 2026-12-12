"""Radial flow, well inflow and transient pressure (Ahmed, *Reservoir
Engineering Handbook*, fluid-flow and oil-well-performance chapters).

Units: permeability md, thickness ft, pressure psia, rate STB/d, viscosity cp,
Bo rb/STB, radius ft, time hours, total compressibility 1/psi.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import exp1

from ..units import field_units


# ---------------------------------------------------------------- steady / pseudo-steady state
@field_units(k="millidarcy", h="ft", pe="psi", pwf="psi", mu="cP", re="ft", rw="ft")
def radial_rate_steady(k: float, h: float, pe: float, pwf: float, mu: float, Bo: float,
                       re: float, rw: float, skin: float = 0.0) -> float:
    """Steady-state radial oil rate (Darcy), STB/d.

    q = 0.00708 k h (pe - pwf) / [μ Bo (ln(re/rw) + s)]

    Args:
        k: permeability, md.
        h: net thickness, ft.
        pe: pressure at the external boundary, psia.
        pwf: flowing bottom-hole pressure, psia.
        mu: oil viscosity, cp.
        Bo: oil FVF, rb/STB.
        re: drainage radius, ft.
        rw: wellbore radius, ft.
        skin: skin factor.
    """
    return 0.00708 * k * h * (pe - pwf) / (mu * Bo * (math.log(re / rw) + skin))


@field_units(k="millidarcy", h="ft", p_avg="psi", pwf="psi", mu="cP", re="ft", rw="ft")
def radial_rate_pseudosteady(k: float, h: float, p_avg: float, pwf: float, mu: float, Bo: float,
                             re: float, rw: float, skin: float = 0.0) -> float:
    """Pseudo-steady-state radial oil rate, bounded circular drainage area, STB/d.

    q = 0.00708 k h (p̄ - pwf) / [μ Bo (ln(re/rw) - 0.75 + s)]

    Args:
        k: permeability, md.
        h: net thickness, ft.
        p_avg: average reservoir pressure, psia.
        pwf: flowing bottom-hole pressure, psia.
        mu: oil viscosity, cp.
        Bo: oil FVF, rb/STB.
        re: drainage radius, ft.
        rw: wellbore radius, ft.
        skin: skin factor.
    """
    return 0.00708 * k * h * (p_avg - pwf) / (mu * Bo * (math.log(re / rw) - 0.75 + skin))


def productivity_index(q: float, p_avg: float, pwf: float) -> float:
    """Productivity index J = q / (p̄ - pwf), STB/d/psi."""
    return q / (p_avg - pwf)


# ---------------------------------------------------------------- IPR
def vogel_ipr(pwf: float, p_avg: float, qmax: float) -> float:
    """Vogel (1968) IPR for a saturated (solution-gas drive) oil well, STB/d.

    q / qmax = 1 - 0.2 (pwf/p̄) - 0.8 (pwf/p̄)²

    Args:
        pwf: flowing bottom-hole pressure, psia.
        p_avg: average reservoir pressure, psia.
        qmax: absolute open flow (rate at pwf = 0), STB/d.

    Returns 0 when pwf >= p̄ (no inflow).
    """
    if pwf >= p_avg:
        return 0.0
    r = pwf / p_avg
    return qmax * (1.0 - 0.2 * r - 0.8 * r * r)


def vogel_qmax(q_test: float, pwf_test: float, p_avg: float) -> float:
    """AOF (qmax) from one Vogel well test, STB/d.

    Args:
        q_test: tested rate, STB/d.
        pwf_test: flowing pressure during the test, psia.
        p_avg: average reservoir pressure, psia.
    """
    r = pwf_test / p_avg
    return q_test / (1.0 - 0.2 * r - 0.8 * r * r)


def composite_ipr(pwf: float, p_avg: float, pb: float, J: float) -> float:
    """Generalised IPR for an undersaturated reservoir: straight line above pb,
    Vogel below pb. STB/d.

    Args:
        pwf: flowing bottom-hole pressure, psia.
        p_avg: average reservoir pressure, psia (> pb).
        pb: bubble-point pressure, psia.
        J: productivity index above the bubble point, STB/d/psi.

    Returns 0 when pwf >= p̄ (no inflow).
    """
    if pwf >= p_avg:
        return 0.0
    qb = J * (p_avg - pb)
    if pwf >= pb:
        return J * (p_avg - pwf)
    r = pwf / pb
    return qb + J * pb / 1.8 * (1.0 - 0.2 * r - 0.8 * r * r)


# ---------------------------------------------------------------- transient (line source)
@field_units(pi="psi", q="BPD", mu="cP", k="millidarcy", h="ft", ct="1/psi", r="ft", t="hour")
def pressure_line_source(pi: float, q: float, mu: float, Bo: float, k: float, h: float,
                         porosity: float, ct: float, r: float, t: float) -> float:
    """Transient pressure at radius r and time t, infinite-acting reservoir
    (exponential-integral solution of the radial diffusivity equation), psia.

    p(r,t) = pi + 70.6 q μ Bo / (k h) · Ei(-948 φ μ ct r² / (k t))

    Args:
        pi: initial pressure, psia.
        q: constant oil rate, STB/d (positive = production).
        mu: oil viscosity, cp.
        Bo: oil FVF, rb/STB.
        k: permeability, md.
        h: net thickness, ft.
        porosity: porosity, fraction.
        ct: total compressibility, 1/psi.
        r: distance from the well, ft.
        t: time since the rate began, hours.
    """
    x = 948.0 * porosity * mu * ct * r * r / (k * t)
    # Ei(-x) = -E1(x)
    return float(pi - 70.6 * q * mu * Bo / (k * h) * exp1(x))


def pressure_profile_line_source(pi: float, q: float, mu: float, Bo: float, k: float, h: float,
                                 porosity: float, ct: float, radii: list[float], t: float) -> list[float]:
    """Vectorised :func:`pressure_line_source` over a list of radii, psia."""
    r = np.asarray(radii, dtype=float)
    x = 948.0 * porosity * mu * ct * r * r / (k * t)
    return (pi - 70.6 * q * mu * Bo / (k * h) * exp1(x)).tolist()


@field_units(pi="psi", q="BPD", mu="cP", k="millidarcy", h="ft", ct="1/psi", rw="ft", t="hour")
def pwf_log_approximation(pi: float, q: float, mu: float, Bo: float, k: float, h: float,
                          porosity: float, ct: float, rw: float, t: float, skin: float = 0.0) -> float:
    """Flowing well pressure, semilog approximation of the Ei solution, psia.

    pwf = pi - 162.6 q Bo μ/(k h) · [log(k t / (φ μ ct rw²)) - 3.23 + 0.87 s]

    Valid once 948 φ μ ct rw² / (k t) < 0.01 (a few seconds to minutes).

    Args:
        pi: initial pressure, psia.
        q: oil rate, STB/d.
        mu: oil viscosity, cp.
        Bo: oil FVF, rb/STB.
        k: permeability, md.
        h: net thickness, ft.
        porosity: porosity, fraction.
        ct: total compressibility, 1/psi.
        rw: wellbore radius, ft.
        t: time, hours.
        skin: skin factor.
    """
    return pi - 162.6 * q * Bo * mu / (k * h) * (
        math.log10(k * t / (porosity * mu * ct * rw * rw)) - 3.23 + 0.87 * skin
    )


@field_units(k="millidarcy", t="hour", mu="cP", ct="1/psi")
def radius_of_investigation(k: float, t: float, porosity: float, mu: float, ct: float) -> float:
    """Radius of investigation, ft.  ri = 0.0325 √(k t / (φ μ ct))

    Args:
        k: permeability, md.
        t: time, hours.
        porosity: porosity, fraction.
        mu: viscosity, cp.
        ct: total compressibility, 1/psi.
    """
    return 0.0325 * math.sqrt(k * t / (porosity * mu * ct))


def skin_pressure_drop(q: float, mu: float, Bo: float, k: float, h: float, skin: float) -> float:
    """Additional pressure drop across the skin zone, psi.

    Δp_skin = 141.2 q Bo μ s / (k h)
    """
    return 141.2 * q * Bo * mu * skin / (k * h)
