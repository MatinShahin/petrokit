"""Artificial lift design: continuous gas lift (injection point and gas
requirement) and electrical submersible pump sizing (Brown's TDH method).
Guo, Lyons & Ghalambor, *Petroleum Production Engineering*, gas lift and
ESP chapters; Brown, *The Technology of Artificial Lift Methods*.

Units: pressure psia, depth ft (vertical), rates STB/d, GOR scf/STB,
temperature °F, tubing ID in.
"""
from __future__ import annotations

import math

import numpy as np

from ..pvt.gas import z_factor
from .multiphase import march_pressure
from .nodal import ipr_pwf


def gas_column_pressure(p_surface: float, depth: float, gamma_g: float, T_avg: float) -> float:
    """Static pressure at depth in a gas column (casing), psia.

    p = p_s exp(0.01875 γg D / (z̄ T̄)), z̄ evaluated iteratively at the average
    pressure and T̄ (°F input, °R in the formula).
    """
    t_r = T_avg + 459.67
    p = p_surface
    for _ in range(30):
        z = z_factor(0.5 * (p_surface + p), T_avg, gamma_g)
        p_new = p_surface * math.exp(0.01875 * gamma_g * depth / (z * t_r))
        if abs(p_new - p) < 0.01:
            return p_new
        p = p_new
    return p


def gas_lift_design(p_avg: float, J: float, q_target: float, p_wh: float, gor_formation: float, api: float,
                    gamma_g: float, T_wh: float, T_bh: float, depth: float, d_in: float, p_inj_surface: float,
                    pb: float | None = None, water_cut: float = 0.0, gamma_inj: float = 0.65,
                    dp_valve: float = 100.0, n_steps: int = 40) -> dict:
    """Continuous gas-lift design for a target oil rate.

    1. pwf at the target rate from the composite IPR.
    2. Flowing pressure below the injection point, traversed upward from pwf
       with the formation GOR (Beggs-Brill).
    3. Casing gas pressure versus depth from the surface injection pressure.
    4. Injection point: where casing pressure minus the valve differential
       meets the tubing pressure.
    5. Total GOR above the injection point that makes the wellhead-down traverse
       reach that tubing pressure; injection gas = q (GOR_total - GOR_formation).

    Args:
        p_avg: average reservoir pressure, psia.
        J: productivity index, STB/d/psi.
        q_target: desired oil rate, STB/d.
        p_wh: flowing wellhead pressure, psia.
        gor_formation: formation GOR, scf/STB.
        api, gamma_g: oil gravity and produced-gas gravity.
        T_wh, T_bh: wellhead and bottom-hole temperatures, °F.
        depth: depth of perforations, ft.
        d_in: tubing ID, in.
        p_inj_surface: available surface injection (casing) pressure, psia.
        pb: bubble point, psia (None = saturated).
        water_cut: water cut of liquid.
        gamma_inj: injection gas gravity.
        dp_valve: pressure differential across the operating valve, psi.
        n_steps: traverse steps.

    Returns:
        dict with pwf, injection depth and pressures, total GOR, injection gas
        rate (Mscf/d) and the tubing / casing profiles, or ``feasible: False``
        with a reason.
    """
    pwf = ipr_pwf(q_target, p_avg, J, pb)
    if pwf <= 14.7:
        return {"feasible": False, "reason": "target rate exceeds the well's AOF"}
    common = dict(q_oil=q_target, api=api, gamma_g=gamma_g, T_wh=T_wh, T_bh=T_bh, total_depth=depth,
                  d_in=d_in, water_cut=water_cut, n_steps=n_steps)
    lower = march_pressure(pwf, depth, 0.0, gor=gor_formation, **common)
    z_low = np.asarray(lower["depth_ft"])
    p_low = np.asarray(lower["p_psia"])
    T_avg = 0.5 * (T_wh + T_bh)
    p_cas = np.array([gas_column_pressure(p_inj_surface, z, gamma_inj, T_avg) for z in z_low]) - dp_valve
    diff = p_cas - p_low  # positive near surface, negative deep if lift is needed
    if diff[0] > 0:  # at perforations the casing gas can already enter
        z_inj = depth
    else:
        idx = np.where(np.sign(diff[:-1]) != np.sign(diff[1:]))[0]
        if not len(idx):
            return {"feasible": False, "reason": "injection pressure too low to reach the tubing"}
        i = idx[0]
        f = diff[i] / (diff[i] - diff[i + 1])
        z_inj = float(z_low[i] + f * (z_low[i + 1] - z_low[i]))
    p_inj_tubing = float(np.interp(z_inj, z_low[::-1], p_low[::-1]))

    def p_at_inj(gor_total):
        return march_pressure(p_wh, 0.0, z_inj, gor=gor_total, **common)["p_end"] - p_inj_tubing

    if p_at_inj(gor_formation) <= 0:
        return {"feasible": True, "pwf_psia": pwf, "injection_depth_ft": z_inj, "p_injection_tubing_psia": p_inj_tubing,
                "gor_total_scf_STB": gor_formation, "q_inj_Mscf_d": 0.0,
                "note": "the well flows naturally at this rate"}
    grid = np.geomspace(max(gor_formation, 50.0), 20000.0, 16)
    vals = [p_at_inj(g) for g in grid]
    j = next((k for k in range(len(vals) - 1) if vals[k] > 0 >= vals[k + 1]), None)
    if j is None:
        return {"feasible": False, "reason": "no injection GOR reaches the target rate (friction-dominated)",
                "pwf_psia": pwf, "injection_depth_ft": z_inj}
    from scipy.optimize import brentq

    gor_total = brentq(p_at_inj, grid[j], grid[j + 1], xtol=1.0)
    upper = march_pressure(p_wh, 0.0, z_inj, gor=gor_total, **common)
    return {"feasible": True, "pwf_psia": pwf, "injection_depth_ft": z_inj,
            "p_injection_tubing_psia": p_inj_tubing,
            "p_injection_casing_psia": float(np.interp(z_inj, z_low[::-1], (p_cas + dp_valve)[::-1])),
            "gor_total_scf_STB": float(gor_total),
            "q_inj_Mscf_d": float(q_target * (gor_total - gor_formation) / 1000.0),
            "tubing_upper": {"depth_ft": upper["depth_ft"], "p_psia": upper["p_psia"]},
            "tubing_lower": {"depth_ft": lower["depth_ft"], "p_psia": lower["p_psia"]},
            "casing": {"depth_ft": z_low.tolist(), "p_psia": (p_cas + dp_valve).tolist()}}


def hazen_williams_friction(q_bpd: float, d_in: float, C: float = 120.0) -> float:
    """Tubing friction head for water-like liquid, ft per 1000 ft (Hazen-Williams).

    F = 2.083 (100/C)^1.852 q_gpm^1.852 / d^4.8655  (×10 from ft/100 ft)
    """
    q_gpm = q_bpd / 34.286
    return 10.0 * 0.2083 * (100.0 / C) ** 1.852 * q_gpm**1.852 / d_in**4.8655


def esp_design(q_liquid: float, p_avg: float, J: float, pump_depth: float, perf_depth: float, p_wh: float,
               fluid_sg: float, tubing_id_in: float, head_per_stage_ft: float, hp_per_stage: float,
               pb: float | None = None, hazen_c: float = 120.0, p_casing: float = 0.0) -> dict:
    """ESP sizing by total dynamic head (Brown's method), for a low-GOR well.

    TDH = net lift (dynamic fluid level) + tubing friction + wellhead head.

    Args:
        q_liquid: design liquid rate, STB/d.
        p_avg: average reservoir pressure, psia.
        J: productivity index (liquid), STB/d/psi.
        pump_depth: pump setting depth, ft.
        perf_depth: mid-perforation depth, ft.
        p_wh: wellhead pressure, psia.
        fluid_sg: produced-fluid specific gravity (water = 1).
        tubing_id_in: tubing ID, in.
        head_per_stage_ft: pump head per stage at the design rate, ft (pump curve).
        hp_per_stage: brake horsepower per stage at the design rate (water), hp.
        pb: bubble point (None = straight-line IPR via composite logic).
        hazen_c: Hazen-Williams coefficient (120 for new steel tubing).
        p_casing: casing-head pressure, psia (gauge-like, above the fluid level).

    Returns:
        pwf, pump intake pressure, fluid level, TDH components, stages and motor hp.
    """
    grad = 0.433 * fluid_sg
    pwf = ipr_pwf(q_liquid, p_avg, J, pb)
    if pwf <= 0:
        return {"feasible": False, "reason": "design rate exceeds the well's absolute open flow", "pwf_psia": 0.0}
    pip = pwf - grad * (perf_depth - pump_depth)
    if pip <= 0:
        return {"feasible": False, "reason": "pump is set above the producing fluid level at this rate",
                "pwf_psia": pwf}
    fluid_level = pump_depth - (pip - p_casing) / grad
    friction = hazen_williams_friction(q_liquid, tubing_id_in, hazen_c) * pump_depth / 1000.0
    wh_head = p_wh / grad
    tdh = fluid_level + friction + wh_head
    stages = math.ceil(tdh / head_per_stage_ft)
    return {"feasible": True, "pwf_psia": pwf, "pump_intake_psia": pip, "fluid_level_ft": fluid_level,
            "submergence_ft": pump_depth - fluid_level, "friction_head_ft": friction,
            "wellhead_head_ft": wh_head, "TDH_ft": tdh, "stages": stages,
            "brake_hp": stages * hp_per_stage * fluid_sg}


def gas_lift_valve_spacing(p_kickoff_surface: float, p_wh: float, kill_fluid_gradient: float,
                           unloading_gradient: float, injection_depth: float, gamma_inj: float = 0.65,
                           T_avg: float = 150.0, casing_drop_per_valve: float = 25.0,
                           safety_dp: float = 50.0, min_spacing: float = 250.0, max_valves: int = 15) -> dict:
    """Unloading-valve depths for continuous gas lift, graphical design done
    analytically (Brown; Guo et al., gas-lift chapter).

    The first valve sits where the kick-off casing pressure balances the kill
    fluid column with the wellhead pressure on top of it. Each lower valve is
    placed where the casing pressure (reduced by ``casing_drop_per_valve`` per
    valve and a ``safety_dp`` margin) can push the kill fluid down from the
    tubing pressure at the valve above, which lies on the unloading gradient
    line from the wellhead.

    Args:
        p_kickoff_surface: surface kick-off (available) injection pressure, psia.
        p_wh: flowing wellhead pressure, psia.
        kill_fluid_gradient: static gradient of the kill / completion fluid, psi/ft.
        unloading_gradient: design flowing gradient in the tubing above the valves, psi/ft.
        injection_depth: operating-valve depth from the design, ft.
        gamma_inj: injection gas gravity.
        T_avg: average temperature, °F (gas column weight).
        casing_drop_per_valve: casing-pressure decrease from one valve to the next, psi.
        safety_dp: design margin, psi.
        min_spacing: smallest allowed spacing, ft.
        max_valves: limit on the number of valves.

    Returns:
        dict with the lists ``valve_depths_ft``, ``casing_pressures_psia`` and
        ``tubing_pressures_psia``, and the flag ``reaches_injection_depth``.
    """
    depths, pcs, pts = [], [], []
    pc_surf = p_kickoff_surface - safety_dp
    # valve 1: pc(D) = p_wh + G_kill · D  (solve with the gas column)
    d = (pc_surf - p_wh) / kill_fluid_gradient
    for _ in range(30):
        d_new = (gas_column_pressure(pc_surf, d, gamma_inj, T_avg) - p_wh) / kill_fluid_gradient
        if abs(d_new - d) < 0.5:
            break
        d = d_new
    i = 0
    while d < injection_depth and i < max_valves:
        depths.append(d)
        pc = gas_column_pressure(pc_surf - i * casing_drop_per_valve, d, gamma_inj, T_avg)
        pt = p_wh + unloading_gradient * d
        pcs.append(pc)
        pts.append(pt)
        i += 1
        pc_next_surf = pc_surf - i * casing_drop_per_valve
        step = (pc - casing_drop_per_valve - pt) / kill_fluid_gradient
        if step < min_spacing:
            step = min_spacing
        d = d + step
        # refine with the gas column at the new depth
        for _ in range(20):
            pcd = gas_column_pressure(pc_next_surf, d, gamma_inj, T_avg)
            d_new = depths[-1] + (pcd - pt) / kill_fluid_gradient
            d_new = max(d_new, depths[-1] + min_spacing)
            if abs(d_new - d) < 0.5:
                break
            d = d_new
    reached = bool(depths) and (d >= injection_depth or depths[-1] >= injection_depth)
    if reached and (not depths or depths[-1] < injection_depth):
        depths.append(injection_depth)
        pcs.append(gas_column_pressure(pc_surf - i * casing_drop_per_valve, injection_depth, gamma_inj, T_avg))
        pts.append(p_wh + unloading_gradient * injection_depth)
    return {"valve_depths_ft": depths, "casing_pressures_psia": pcs, "tubing_pressures_psia": pts,
            "reaches_injection_depth": reached}
