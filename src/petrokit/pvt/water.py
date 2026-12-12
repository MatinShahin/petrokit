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


@field_units(p="psi", T="degF")
def water_viscosity_mccain(p: float, T: float, salinity_wt_pct: float = 0.0) -> float:
    """Brine viscosity, McCain (1990), cp.

    μw1 = A T^-B at atmospheric pressure (A, B polynomials in salinity S, wt%),
    then μw / μw1 = 0.9994 + 4.0295e-5 p + 3.1062e-9 p². Valid 100-400 °F,
    S < 26 wt%.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        salinity_wt_pct: total dissolved solids, weight percent.
    """
    s = salinity_wt_pct
    a = 109.574 - 8.40564 * s + 0.313314 * s**2 + 8.72213e-3 * s**3
    b = 1.12166 - 2.63951e-2 * s + 6.79461e-4 * s**2 + 5.47119e-5 * s**3 - 1.55586e-6 * s**4
    mu1 = a * T**-b
    return mu1 * (0.9994 + 4.0295e-5 * p + 3.1062e-9 * p * p)


@field_units(p="psi", T="degF")
def water_compressibility_osif(p: float, T: float, salinity_g_per_l: float = 0.0) -> float:
    """Isothermal compressibility of gas-free brine, Osif (1988), 1/psi.

    cw = 1 / (7.033 p + 541.5 C - 537 T + 403300), C in g/L NaCl.

    Args:
        p: pressure, psia.
        T: temperature, °F.
        salinity_g_per_l: NaCl concentration, g/L (1 wt% ≈ 10 g/L).
    """
    return 1.0 / (7.033 * p + 541.5 * salinity_g_per_l - 537.0 * T + 403300.0)
