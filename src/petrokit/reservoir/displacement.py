"""Immiscible displacement: Corey relative permeability, fractional flow and
Buckley-Leverett / Welge frontal advance (Ahmed, *Reservoir Engineering
Handbook*, oil-recovery mechanisms chapter).
"""
from __future__ import annotations

import numpy as np


def corey_relperm(sw: float, swc: float, sor: float, krw_max: float = 0.3, kro_max: float = 0.8,
                  nw: float = 2.0, no: float = 2.0) -> dict:
    """Corey water-oil relative permeabilities.

    Args:
        sw: water saturation, fraction.
        swc: connate water saturation.
        sor: residual oil saturation.
        krw_max, kro_max: end-point relative permeabilities.
        nw, no: Corey exponents.

    Returns:
        ``{"krw", "kro"}``
    """
    swn = np.clip((np.asarray(sw, float) - swc) / (1.0 - swc - sor), 0.0, 1.0)
    krw = krw_max * swn**nw
    kro = kro_max * (1.0 - swn) ** no
    if np.ndim(krw) == 0:
        return {"krw": float(krw), "kro": float(kro)}
    return {"krw": krw.tolist(), "kro": kro.tolist()}


def fractional_flow(sw: float, mu_w: float, mu_o: float, swc: float, sor: float,
                    krw_max: float = 0.3, kro_max: float = 0.8, nw: float = 2.0, no: float = 2.0) -> float:
    """Water fractional flow (horizontal, no capillary pressure).

    fw = 1 / (1 + (kro μw) / (krw μo))
    """
    kr = corey_relperm(sw, swc, sor, krw_max, kro_max, nw, no)
    krw, kro = np.asarray(kr["krw"]), np.asarray(kr["kro"])
    with np.errstate(divide="ignore", invalid="ignore"):
        fw = np.where(krw > 0, 1.0 / (1.0 + kro * mu_w / (krw * mu_o)), 0.0)
    return float(fw) if np.ndim(fw) == 0 else fw.tolist()


def welge_tangent(mu_w: float, mu_o: float, swc: float, sor: float, krw_max: float = 0.3,
                  kro_max: float = 0.8, nw: float = 2.0, no: float = 2.0, n: int = 4001) -> dict:
    """Welge tangent construction for a waterflood.

    The tangent from (Swc, 0) to the fw curve gives the shock-front saturation
    Swf; its intersection with fw = 1 gives the average saturation behind the
    front at breakthrough, and the reciprocal of its slope is the pore volumes
    injected at breakthrough.

    Returns:
        ``{"Swf", "fw_front", "Sw_avg_bt", "PVi_bt", "Ed_bt"}`` where Ed_bt is
        the displacement efficiency at breakthrough.
    """
    sw = np.linspace(swc + 1e-6, 1.0 - sor, n)
    fw = np.asarray(fractional_flow(sw, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no))
    slope = fw / (sw - swc)
    i = int(np.argmax(slope))
    swf, fwf, s = float(sw[i]), float(fw[i]), float(slope[i])
    sw_bt = swc + 1.0 / s
    return {"Swf": swf, "fw_front": fwf, "Sw_avg_bt": sw_bt, "PVi_bt": 1.0 / s,
            "Ed_bt": (sw_bt - swc) / (1.0 - swc)}


def buckley_leverett_profile(pv_injected: float, mu_w: float, mu_o: float, swc: float, sor: float,
                             krw_max: float = 0.3, kro_max: float = 0.8, nw: float = 2.0,
                             no: float = 2.0, n: int = 400) -> dict:
    """Water-saturation profile versus dimensionless distance x_D at a given
    number of pore volumes injected (before breakthrough the front is at x_D < 1).

    x_D(Sw) = PVi · dfw/dSw, valid for Sw >= Swf; ahead of the front Sw = Swc.

    Returns:
        dict with the lists ``xD`` and ``Sw`` and the front position ``front_xD``.
    """
    w = welge_tangent(mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no)
    sw = np.linspace(1.0 - sor, w["Swf"], n)
    h = 1e-5
    dfw = (np.asarray(fractional_flow(sw + h, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no))
           - np.asarray(fractional_flow(sw - h, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no))) / (2 * h)
    xd = pv_injected * dfw
    front = float(xd[-1])
    xd = np.concatenate([xd, [front, max(front, 1.0) * 1.2]])
    sw = np.concatenate([sw, [swc, swc]])
    return {"xD": xd.tolist(), "Sw": sw.tolist(), "front_xD": front}
