"""Well-control calculations: kill sheet (driller's and wait-and-weight
methods), kick tolerance, and surge/swab pressures (Bourgoyne et al.,
*Applied Drilling Engineering*, well control and hydraulics chapters; IWCF
kill-sheet practice).

Units: depth ft, density ppg, pressure psi, volume bbl, pump output bbl/stroke.
"""
from __future__ import annotations

import numpy as np

from .hydraulics import bingham_annulus_loss
from .hydrostatics import annular_capacity


def kill_sheet(tvd: float, mud_ppg: float, sidpp: float, sicp: float, scr_pressure: float,
               pump_output_bbl_stk: float, string_volume_bbl: float, annulus_volume_bbl: float,
               trip_margin_ppg: float = 0.0, n_steps: int = 10) -> dict:
    """Kill-sheet numbers for a vertical well.

    KMW = MW + SIDPP / (0.052 TVD) + margin
    ICP = SCR + SIDPP;  FCP = SCR × KMW / MW

    Args:
        tvd: true vertical depth of the bit, ft.
        mud_ppg: original mud weight, ppg.
        sidpp: shut-in drill-pipe pressure, psi.
        sicp: shut-in casing pressure, psi.
        scr_pressure: slow-circulating-rate pump pressure at the kill rate, psi.
        pump_output_bbl_stk: pump displacement, bbl/stroke.
        string_volume_bbl: drill-string internal volume, bbl.
        annulus_volume_bbl: annular volume bit to surface, bbl.
        trip_margin_ppg: safety margin added to KMW.
        n_steps: number of steps in the drill-pipe pressure schedule.

    Returns:
        dict with KMW, ICP, FCP, strokes to bit and bit to surface, formation
        pressure, and the wait-and-weight step-down schedule (strokes, DPP).
    """
    kmw = mud_ppg + sidpp / (0.052 * tvd) + trip_margin_ppg
    icp = scr_pressure + sidpp
    fcp = scr_pressure * kmw / mud_ppg
    stk_bit = string_volume_bbl / pump_output_bbl_stk
    stk_ann = annulus_volume_bbl / pump_output_bbl_stk
    strokes = np.linspace(0, stk_bit, n_steps + 1)
    dpp = icp - (icp - fcp) * strokes / stk_bit
    return {"KMW_ppg": kmw, "ICP_psi": icp, "FCP_psi": fcp, "formation_pressure_psi": 0.052 * mud_ppg * tvd + sidpp,
            "strokes_surface_to_bit": stk_bit, "strokes_bit_to_surface": stk_ann,
            "total_strokes": stk_bit + stk_ann, "influx_gradient_hint_psi": sicp - sidpp,
            "schedule_strokes": strokes.tolist(), "schedule_dpp_psi": dpp.tolist()}


def kick_tolerance(shoe_tvd: float, well_tvd: float, frac_gradient_ppg: float, mud_ppg: float,
                   kick_intensity_ppg: float, influx_ppg: float = 2.0, hole_diameter_in: float | None = None,
                   pipe_od_in: float | None = None) -> dict:
    """Maximum influx height and volume that can be shut in and circulated
    without fracturing the casing shoe (influx at the bottom, no expansion,
    single-bubble model).

    H_max = [(FG - MW) D_shoe - KI · D] / (MW - ρ_influx)

    Args:
        shoe_tvd: casing-shoe TVD, ft.
        well_tvd: current hole TVD, ft.
        frac_gradient_ppg: fracture gradient at the shoe, ppg (LOT/FIT EMW).
        mud_ppg: mud weight, ppg.
        kick_intensity_ppg: formation pressure above mud weight, ppg.
        influx_ppg: influx density, ppg (gas ≈ 1-3).
        hole_diameter_in, pipe_od_in: to convert the height to a volume.

    Returns:
        ``{"max_influx_height_ft", "max_influx_volume_bbl", "MAASP_psi"}``
    """
    h = ((frac_gradient_ppg - mud_ppg) * shoe_tvd - kick_intensity_ppg * well_tvd) / (mud_ppg - influx_ppg)
    h = max(h, 0.0)
    vol = h * annular_capacity(hole_diameter_in, pipe_od_in) if hole_diameter_in and pipe_od_in else None
    return {"max_influx_height_ft": h, "max_influx_volume_bbl": vol,
            "MAASP_psi": 0.052 * (frac_gradient_ppg - mud_ppg) * shoe_tvd}


def surge_swab_pressure(pipe_speed_ft_min: float, d_hole: float, d_pipe_od: float, d_pipe_id: float,
                        rho: float, pv: float, yp: float, length: float, depth_tvd: float,
                        closed_end: bool = True, clinging_constant: float = 0.45) -> dict:
    """Surge (running in) or swab (pulling out) pressure, Bingham-plastic mud,
    steady-state model with the mud clinging constant (Burkhardt, 1961).

    Equivalent annular velocity:
    closed end: v = vp [dp² / (dh² - dp²) + Kc]
    open end:   v = vp [(dp² - di²) / (dh² - dp² + di²) + Kc]

    Args:
        pipe_speed_ft_min: tripping speed, ft/min.
        d_hole: hole or casing ID, in.
        d_pipe_od, d_pipe_id: pipe OD and ID, in.
        rho, pv, yp: mud density (ppg), plastic viscosity (cp), yield point (lbf/100 ft²).
        length: length of pipe in the hole (annular section), ft.
        depth_tvd: TVD of the point of interest, ft.
        closed_end: float or bit nozzles plugged.
        clinging_constant: Kc (0.45 typical in laminar flow).

    Returns:
        surge/swab pressure (psi), the equivalent density when running in
        (MW + Δp) and pulling out (MW - Δp), and the flow regime.
    """
    vp = abs(pipe_speed_ft_min) / 60.0
    if vp == 0:
        return {"equivalent_velocity_ft_s": 0.0, "pressure_psi": 0.0, "regime": "static",
                "surge_emw_ppg": rho, "swab_emw_ppg": rho}
    if closed_end:
        v = vp * (d_pipe_od**2 / (d_hole**2 - d_pipe_od**2) + clinging_constant)
    else:
        v = vp * ((d_pipe_od**2 - d_pipe_id**2) / (d_hole**2 - d_pipe_od**2 + d_pipe_id**2) + clinging_constant)
    q_equiv = v * 2.448 * (d_hole**2 - d_pipe_od**2)
    loss = bingham_annulus_loss(q_equiv, d_hole, d_pipe_od, rho, pv, yp, length)
    dp = loss["dp_psi"]
    return {"equivalent_velocity_ft_s": v, "pressure_psi": dp, "regime": loss["regime"],
            "surge_emw_ppg": rho + dp / (0.052 * depth_tvd), "swab_emw_ppg": rho - dp / (0.052 * depth_tvd)}
