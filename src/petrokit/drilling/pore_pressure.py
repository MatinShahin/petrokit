"""Pore pressure and fracture gradient (Bourgoyne et al., *Applied Drilling
Engineering*, formation pore pressure and fracture resistance chapter).

Units: depth ft, pressure psi, gradients psi/ft, drilling rate ft/h,
rotary speed rpm, bit weight 1000 lbf, bit diameter in.
"""
from __future__ import annotations

import math


def d_exponent(rop_ft_hr: float, rpm: float, wob_klbf: float, bit_diameter_in: float) -> float:
    """Drilling exponent d (Jorden & Shirley, 1966).

    d = log10(R / 60N) / log10(12 W / (1000 db)), with W in 1000 lbf.

    Args:
        rop_ft_hr: penetration rate, ft/h.
        rpm: rotary speed, rpm.
        wob_klbf: weight on bit, 1000 lbf.
        bit_diameter_in: bit diameter, in.
    """
    return math.log10(rop_ft_hr / (60.0 * rpm)) / math.log10(12.0 * wob_klbf / (1000.0 * bit_diameter_in))


def corrected_d_exponent(d: float, normal_gradient_ppg: float, mud_density_ppg: float) -> float:
    """Mud-weight-corrected d-exponent, dc = d · (ρn / ρe).

    Args:
        d: d-exponent.
        normal_gradient_ppg: normal pore-pressure gradient as equivalent density, ppg.
        mud_density_ppg: equivalent circulating density in use, ppg.
    """
    return d * normal_gradient_ppg / mud_density_ppg


def eaton_pore_pressure(depth: float, observed: float, normal: float, overburden_grad: float = 1.0,
                        normal_grad: float = 0.465, method: str = "sonic", exponent: float | None = None) -> dict:
    """Pore pressure from a log or drilling parameter, Eaton (1975).

    pp/D = S/D - (S/D - pn/D) · ratio^n

    where ratio is Δt_n/Δt_obs (sonic, n = 3), R_obs/R_n (resistivity,
    n = 1.2) or dc_obs/dc_n (d-exponent, n = 1.2).

    Args:
        depth: true vertical depth, ft.
        observed: observed value at depth (Δt µs/ft, resistivity ohm·m or dc).
        normal: value on the normal-compaction trend at the same depth.
        overburden_grad: overburden gradient, psi/ft.
        normal_grad: normal pore-pressure gradient, psi/ft.
        method: ``"sonic"``, ``"resistivity"`` or ``"dexp"``.
        exponent: override Eaton's exponent.

    Returns:
        ``{"pore_pressure_psi", "gradient_psi_ft", "emw_ppg"}``
    """
    if method == "sonic":
        ratio, n = normal / observed, 3.0
    elif method in ("resistivity", "dexp"):
        ratio, n = observed / normal, 1.2
    else:
        raise ValueError("method must be 'sonic', 'resistivity' or 'dexp'")
    if exponent is not None:
        n = exponent
    g = overburden_grad - (overburden_grad - normal_grad) * ratio**n
    return {"pore_pressure_psi": g * depth, "gradient_psi_ft": g, "emw_ppg": g / 0.052}


def fracture_gradient_hubbert_willis(pore_grad: float, overburden_grad: float = 1.0) -> dict:
    """Fracture gradient range, Hubbert & Willis (1957), psi/ft.

    Minimum: (1/3)(σob/D + 2 pp/D); maximum: (1/2)(σob/D + pp/D).

    Args:
        pore_grad: pore-pressure gradient, psi/ft.
        overburden_grad: overburden gradient, psi/ft.
    """
    fmin = (overburden_grad + 2.0 * pore_grad) / 3.0
    fmax = (overburden_grad + pore_grad) / 2.0
    return {"min_psi_ft": fmin, "max_psi_ft": fmax, "min_ppg": fmin / 0.052, "max_ppg": fmax / 0.052}


def fracture_gradient_eaton(pore_grad: float, poisson: float, overburden_grad: float = 1.0) -> dict:
    """Fracture gradient, Eaton (1969), psi/ft.

    F = ν/(1-ν) · (σob/D - pp/D) + pp/D

    Args:
        pore_grad: pore-pressure gradient, psi/ft.
        poisson: Poisson's ratio of the formation.
        overburden_grad: overburden gradient, psi/ft.
    """
    f = poisson / (1.0 - poisson) * (overburden_grad - pore_grad) + pore_grad
    return {"gradient_psi_ft": f, "emw_ppg": f / 0.052}


def matthews_kelly_fracture_gradient(pore_grad: float, Ki: float, overburden_grad: float = 1.0) -> dict:
    """Fracture gradient, Matthews & Kelly (1967), psi/ft.

    F = Ki (σob/D - pp/D) + pp/D, Ki = matrix-stress coefficient read from
    the published chart at the depth of normal matrix stress.
    """
    f = Ki * (overburden_grad - pore_grad) + pore_grad
    return {"gradient_psi_ft": f, "emw_ppg": f / 0.052}
