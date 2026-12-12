"""Numerical Laplace inversion and overflow-safe Bessel ratios used by the
aquifer and well-test models.

Fixed-Talbot inversion (Abate & Valkó, 2004): the Bromwich integral is taken
along a deformed contour, which is stable for the smooth but sharply varying
solutions of pressure-transient problems (dual porosity, closed boundaries,
very small or very large dimensionless times) where the Gaver-Stehfest
method can oscillate.
"""
from __future__ import annotations

import cmath
import math

import numpy as np
from scipy.special import ive, kve


def talbot(F, t: float, M: int = 32) -> float:
    """Invert the Laplace transform F(s) at time t > 0 (fixed Talbot, M nodes)."""
    r = 2.0 * M / (5.0 * t)
    total = 0.5 * F(complex(r, 0.0)).real * math.exp(r * t)
    for k in range(1, M):
        th = k * math.pi / M
        cot = math.cos(th) / math.sin(th)
        s = complex(r * th * cot, r * th)
        sigma = th + (th * cot - 1.0) * cot
        total += (cmath.exp(t * s) * F(s) * complex(1.0, sigma)).real
    return float(r / M * total)


def K_ratio(v_num: int, v_den: int, z):
    """K_vnum(z) / K_vden(z) without underflow (Re z >= 0)."""
    return kve(v_num, z) / kve(v_den, z)


def ive_full(v: int, z):
    """I_v(z) · e^{-z} (scipy's ive scales by e^{-|Re z|} only)."""
    return ive(v, z) * np.exp(-1j * np.imag(z)) if np.iscomplexobj(z) else ive(v, z)


def kve_full(v: int, z):
    """K_v(z) · e^{z}."""
    return kve(v, z)
