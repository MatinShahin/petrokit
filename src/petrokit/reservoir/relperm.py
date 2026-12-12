"""Relative-permeability models and simulator tables (Corey; Lomeland, Ebeltoft
& Thomas LET, 2005) with export to ECLIPSE ``SWOF`` and ``SGOF``.
"""
from __future__ import annotations

import numpy as np


def let_relperm(sw: float, swc: float, sor: float, krw_max: float = 0.4, kro_max: float = 1.0,
                Lw: float = 2.0, Ew: float = 1.0, Tw: float = 2.0, Lo: float = 2.0, Eo: float = 1.0,
                To: float = 2.0) -> dict:
    """LET water-oil relative permeability.

    krw = krw_max Swn^Lw / (Swn^Lw + Ew (1-Swn)^Tw)
    kro = kro_max (1-Swn)^Lo / ((1-Swn)^Lo + Eo Swn^To)

    Args:
        sw: water saturation (scalar or list).
        swc, sor: connate water and residual oil saturations.
        krw_max, kro_max: end points.
        Lw, Ew, Tw, Lo, Eo, To: LET shape parameters.

    Returns:
        ``{"krw", "kro"}``
    """
    swn = np.clip((np.asarray(sw, float) - swc) / (1.0 - swc - sor), 0.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        krw = krw_max * swn**Lw / (swn**Lw + Ew * (1 - swn) ** Tw)
        kro = kro_max * (1 - swn) ** Lo / ((1 - swn) ** Lo + Eo * swn**To)
    krw, kro = np.nan_to_num(krw), np.nan_to_num(kro)
    if np.ndim(krw) == 0:
        return {"krw": float(krw), "kro": float(kro)}
    return {"krw": krw.tolist(), "kro": kro.tolist()}


def swof_table(swc: float, sor: float, krw_max: float = 0.4, kro_max: float = 1.0, nw: float = 2.0,
               no: float = 2.0, n_rows: int = 15, pc_max: float = 0.0, pc_exponent: float = 2.0,
               model: str = "corey", let_params: dict | None = None) -> dict:
    """Water-oil saturation table (Sw, krw, krow, Pcow).

    Capillary pressure follows Pc = pc_max (1 - Swn)^pc_exponent.

    Args:
        swc, sor: end-point saturations.
        krw_max, kro_max, nw, no: Corey parameters.
        n_rows: number of rows (from Swc to 1).
        pc_max: capillary pressure at Swc, psi.
        pc_exponent: capillary-pressure shape exponent.
        model: ``"corey"`` or ``"let"`` (then ``let_params`` holds Lw, Ew, Tw, Lo, Eo, To).

    Returns:
        dict of lists ``Sw``, ``krw``, ``krow``, ``Pcow``.
    """
    sw = np.concatenate([np.linspace(swc, 1.0 - sor, n_rows - 1), [1.0]])
    swn = np.clip((sw - swc) / (1 - swc - sor), 0, 1)
    if model == "corey":
        krw = krw_max * swn**nw
        kro = kro_max * (1 - swn) ** no
    elif model == "let":
        kr = let_relperm(sw, swc, sor, krw_max, kro_max, **(let_params or {}))
        krw, kro = np.asarray(kr["krw"]), np.asarray(kr["kro"])
    else:
        raise ValueError("model must be 'corey' or 'let'")
    krw[-1] = 1.0  # Sw = 1: water alone flows at full permeability
    kro[-2:] = 0.0
    pc = pc_max * (1 - swn) ** pc_exponent
    return {"Sw": sw.tolist(), "krw": krw.tolist(), "krow": kro.tolist(), "Pcow": pc.tolist()}


def sgof_table(swc: float, sgc: float, sorg: float, krg_max: float = 0.8, kro_max: float = 1.0,
               ng: float = 2.0, nog: float = 2.0, n_rows: int = 15) -> dict:
    """Gas-oil saturation table (Sg, krg, krog, Pcog = 0), Corey model, with
    connate water present.

    Args:
        swc: connate water saturation.
        sgc: critical gas saturation.
        sorg: residual oil saturation to gas.
        krg_max, kro_max, ng, nog: Corey parameters.
        n_rows: number of rows.
    """
    sg_max = 1.0 - swc - sorg
    sg = np.concatenate([[0.0], np.linspace(sgc, sg_max, n_rows - 1)])
    sgn = np.clip((sg - sgc) / (sg_max - sgc), 0, 1)
    son = np.clip((1 - swc - sg - sorg) / (1 - swc - sorg), 0, 1)
    krg = krg_max * sgn**ng
    kro = kro_max * son**nog
    return {"Sg": sg.tolist(), "krg": krg.tolist(), "krog": kro.tolist(), "Pcog": [0.0] * len(sg)}


def eclipse_swof(table: dict) -> str:
    """Format :func:`swof_table` as an ECLIPSE ``SWOF`` keyword."""
    rows = ["SWOF", "-- Sw       krw        krow       Pcow(psi)"]
    rows += [f"  {a:.4f}  {b:.6f}  {c:.6f}  {d:.4f}" for a, b, c, d in
             zip(table["Sw"], table["krw"], table["krow"], table["Pcow"])]
    return "\n".join(rows) + "\n/\n"


def eclipse_sgof(table: dict) -> str:
    """Format :func:`sgof_table` as an ECLIPSE ``SGOF`` keyword."""
    rows = ["SGOF", "-- Sg       krg        krog       Pcog(psi)"]
    rows += [f"  {a:.4f}  {b:.6f}  {c:.6f}  {d:.4f}" for a, b, c, d in
             zip(table["Sg"], table["krg"], table["krog"], table["Pcog"])]
    return "\n".join(rows) + "\n/\n"
