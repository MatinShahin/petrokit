"""Black-oil PVT tables and their export to reservoir-simulator keywords
(ECLIPSE / OPM Flow / tNavigator ``PVTO``, ``PVDG``, ``PVTW``, FIELD units).
"""
from __future__ import annotations

import numpy as np

from . import gas as _gas
from . import oil as _oil
from . import water as _water
from ..units import field_units


@field_units(T="degF", p_max="psi")
def black_oil_table(T: float, api: float, gamma_g: float, Rsb: float, p_max: float, n_sat: int = 12,
                    n_undersat: int = 6, method: str = "standing") -> dict:
    """Black-oil table from correlations.

    Saturated rows run from 14.7 psia to the bubble point; undersaturated rows
    extend from pb to ``p_max`` at Rs = Rsb.

    Args:
        T: reservoir temperature, °F.
        api: oil gravity, °API.
        gamma_g: gas specific gravity.
        Rsb: solution GOR at the bubble point, scf/STB.
        p_max: highest pressure in the table, psia.
        n_sat: number of saturated rows.
        n_undersat: number of undersaturated rows.
        method: ``"standing"`` or ``"vasquez_beggs"``.

    Returns:
        dict with ``pb_psia`` and lists ``saturated`` (p, Rs, Bo, μo, Bg, μg) and
        ``undersaturated`` (p, Bo, μo).
    """
    pb = _oil.oil_properties(14.7, T, api, gamma_g, Rsb, method)["pb_psia"]
    sat = []
    for p in np.linspace(14.7, pb, n_sat):
        o = _oil.oil_properties(float(p), T, api, gamma_g, Rsb, method)
        g = _gas.gas_properties(float(p), T, gamma_g)
        sat.append({"p": float(p), "Rs": o["Rs_scf_STB"], "Bo": o["Bo_rb_STB"], "mu_o": o["mu_o_cp"],
                    "Bg_rb_scf": g["Bg_bbl_scf"], "mu_g": g["viscosity_cp"]})
    sat[-1]["Rs"] = Rsb
    und = []
    for p in np.linspace(pb, max(p_max, pb * 1.01), n_undersat + 1)[1:]:
        o = _oil.oil_properties(float(p), T, api, gamma_g, Rsb, method)
        und.append({"p": float(p), "Bo": o["Bo_rb_STB"], "mu_o": o["mu_o_cp"]})
    return {"pb_psia": pb, "saturated": sat, "undersaturated": und}


def eclipse_pvto(table: dict) -> str:
    """ECLIPSE ``PVTO`` keyword (FIELD: Rs Mscf/STB, p psia, Bo rb/STB, μ cp)
    from :func:`black_oil_table`. Undersaturated rows hang off the last
    (bubble-point) record."""
    lines = ["PVTO", "-- Rs(Mscf/stb)  P(psia)   Bo(rb/stb)  Vo(cp)"]
    sat = table["saturated"]
    for i, r in enumerate(sat):
        row = f"  {r['Rs'] / 1000:10.5f}  {r['p']:9.2f}  {r['Bo']:10.5f}  {r['mu_o']:8.4f}"
        if i < len(sat) - 1:
            lines.append(row + " /")
        else:
            lines.append(row)
            for u in table["undersaturated"]:
                lines.append(f"  {'':10s}  {u['p']:9.2f}  {u['Bo']:10.5f}  {u['mu_o']:8.4f}")
            lines[-1] += " /"
    lines.append("/")
    return "\n".join(lines) + "\n"


def eclipse_pvdg(table: dict) -> str:
    """ECLIPSE ``PVDG`` keyword (FIELD: p psia, Bg rb/Mscf, μg cp) from
    :func:`black_oil_table` (rows with p > 14.7 psia)."""
    lines = ["PVDG", "-- P(psia)   Bg(rb/Mscf)   Vg(cp)"]
    for r in table["saturated"]:
        if r["p"] > 14.7 + 1e-6:
            lines.append(f"  {r['p']:9.2f}  {r['Bg_rb_scf'] * 1000:11.5f}  {r['mu_g']:9.6f}")
    lines.append("/")
    return "\n".join(lines) + "\n"


@field_units(p_ref="psi", T="degF")
def eclipse_pvtw(p_ref: float, T: float, salinity_wt_pct: float = 3.0) -> str:
    """ECLIPSE ``PVTW`` keyword from McCain water correlations
    (p_ref psia, Bw rb/STB, cw 1/psi, μw cp, viscosibility 0)."""
    bw = _water.water_fvf_mccain(p_ref, T)
    cw = _water.water_compressibility_osif(p_ref, T, salinity_wt_pct * 10.0 * 1.0)
    mu = _water.water_viscosity_mccain(p_ref, T, salinity_wt_pct)
    return f"PVTW\n-- Pref(psia)  Bw(rb/stb)  Cw(1/psi)   Vw(cp)  Cvw\n  {p_ref:9.2f}  {bw:9.5f}  {cw:.4e}  {mu:7.4f}  0.0 /\n"
