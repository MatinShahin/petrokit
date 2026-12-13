"""Reservoir heterogeneity measures (Ahmed, *Reservoir Engineering Handbook*,
oil-recovery mechanisms chapter; Dykstra & Parsons, 1950; Lorenz)."""
from __future__ import annotations

import numpy as np


def dykstra_parsons_coefficient(permeabilities: list[float]) -> float:
    """Dykstra-Parsons permeability variation V = (k50 - k84.1) / k50.

    Computed from the log-normal fit of the samples: V = 1 - exp(-σ_ln k).
    V = 0 is homogeneous; values approaching 1 are extremely heterogeneous.

    Args:
        permeabilities: core or layer permeabilities, md (positive).
    """
    lk = np.log(np.asarray(permeabilities, float))
    return float(1.0 - np.exp(-np.std(lk, ddof=1)))


def lorenz_coefficient(permeabilities: list[float], thicknesses: list[float],
                       porosities: list[float] | None = None) -> float:
    """Lorenz coefficient from layer data (0 = homogeneous, 1 = maximum
    heterogeneity): twice the area between the flow-capacity vs storage-capacity
    curve (layers sorted by k/φ, descending) and the diagonal.

    Args:
        permeabilities: layer permeabilities, md.
        thicknesses: layer thicknesses, ft.
        porosities: layer porosities (default equal).
    """
    k = np.asarray(permeabilities, float)
    h = np.asarray(thicknesses, float)
    phi = np.ones_like(k) if porosities is None else np.asarray(porosities, float)
    order = np.argsort(-(k / phi))
    kh = (k * h)[order]
    ph = (phi * h)[order]
    F = np.concatenate([[0], np.cumsum(kh) / kh.sum()])
    C = np.concatenate([[0], np.cumsum(ph) / ph.sum()])
    area = np.trapezoid(F, C) if hasattr(np, "trapezoid") else np.trapz(F, C)
    return float(2.0 * (area - 0.5))
