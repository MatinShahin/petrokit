"""Formation-water properties (McCain, *The Properties of Petroleum Fluids*).

Units: pressure psia, temperature °F.
"""
from __future__ import annotations

from ..units import field_units


@field_units(p="psi", T="degF")
def water_fvf_mccain(p: float, T: float) -> float:
    """Water formation volume factor, McCain correlation, rb/STB.

    Bw = (1 + ΔVwp)(1 + ΔVwT). Valid to about 260 °F and 5,000 psia;
    salinity has little effect and is ignored.

    Args:
        p: pressure, psia.
        T: temperature, °F.
    """
    dvt = -1.0001e-2 + 1.33391e-4 * T + 5.50654e-7 * T**2
    dvp = -1.95301e-9 * p * T - 1.72834e-13 * p**2 * T - 3.58922e-7 * p - 2.25341e-10 * p**2
    return (1.0 + dvp) * (1.0 + dvt)


def water_density_from_salinity(salinity_wt_pct: float) -> float:
    """Stock-tank brine density from total dissolved solids, lbm/ft3 (McCain).

    ρw = 62.368 + 0.438603 S + 1.60074e-3 S², S in weight percent.

    Args:
        salinity_wt_pct: total dissolved solids, weight percent.
    """
    s = salinity_wt_pct
    return 62.368 + 0.438603 * s + 1.60074e-3 * s**2
