"""Torque and drag, soft-string model (Johancsik, Friesen & Dawson, 1984).

The string is a cable lying on the low side of the hole; each survey interval
is one element. Units: depth ft, angles degrees, weight lb/ft, force lbf,
torque ft·lbf, mud ppg.
"""
from __future__ import annotations

import math

import numpy as np

from .hydrostatics import buoyancy_factor


def torque_drag(md: list[float], inc: list[float], azi: list[float], pipe_weight_lb_ft: float,
                pipe_od_in: float, mud_ppg: float, friction_factor: float = 0.25, mode: str = "pickup",
                wob_klbf: float = 0.0, bit_torque_ftlbf: float = 0.0, block_weight_lbf: float = 0.0) -> dict:
    """Hook load and surface torque along a well path, soft-string model.

    For each element (from the bit upward):
        N = √[(F Δα sin θ̄)² + (F Δθ + W sin θ̄)²]
        pickup:   F_top = F + W cos θ̄ + μN
        slackoff: F_top = F + W cos θ̄ - μN
        rotating: F_top = F + W cos θ̄, torque += μ N r

    Args:
        md, inc, azi: survey (ft, degrees); the string runs from md[0] to md[-1].
        pipe_weight_lb_ft: nominal weight of the string in air, lb/ft (one
            value; use an average for mixed strings).
        pipe_od_in: tool-joint / pipe OD for the torque radius, in.
        mud_ppg: mud weight, ppg (buoyancy).
        friction_factor: cased/open-hole friction coefficient (0.15-0.4).
        mode: ``"pickup"``, ``"slackoff"``, ``"rotating"`` (off bottom) or
            ``"drilling"`` (rotating on bottom with WOB and bit torque).
        wob_klbf: weight on bit for ``"drilling"``, 1000 lbf.
        bit_torque_ftlbf: torque at the bit for ``"drilling"``, ft·lbf.
        block_weight_lbf: travelling-block weight added to the hook load.

    Returns:
        dict with hook load (lbf), surface torque (ft·lbf) and the axial-force
        and torque profiles (top to bottom).
    """
    md, inc, azi = (np.asarray(x, float) for x in (md, inc, azi))
    I, A = np.radians(inc), np.radians(azi)
    bf = buoyancy_factor(mud_ppg)
    r = pipe_od_in / 2.0 / 12.0
    mu = friction_factor
    rotating = mode in ("rotating", "drilling")
    F = -wob_klbf * 1000.0 if mode == "drilling" else 0.0
    T = bit_torque_ftlbf if mode == "drilling" else 0.0
    forces, torques = [F], [T]
    for i in range(len(md) - 1, 0, -1):
        dl = md[i] - md[i - 1]
        w = pipe_weight_lb_ft * bf * dl
        th = 0.5 * (I[i] + I[i - 1])
        dth = I[i] - I[i - 1]
        dal = A[i] - A[i - 1]
        dal = (dal + math.pi) % (2 * math.pi) - math.pi
        n = math.sqrt((F * dal * math.sin(th)) ** 2 + (F * dth + w * math.sin(th)) ** 2)
        if mode == "pickup":
            F = F + w * math.cos(th) + mu * n
        elif mode == "slackoff":
            F = F + w * math.cos(th) - mu * n
        elif rotating:
            F = F + w * math.cos(th)
            T = T + mu * n * r
        else:
            raise ValueError("mode must be pickup, slackoff, rotating or drilling")
        forces.append(F)
        torques.append(T)
    return {"hook_load_lbf": F + block_weight_lbf, "surface_torque_ftlbf": T,
            "buoyed_weight_lbf": float(pipe_weight_lb_ft * bf * (md[-1] - md[0])),
            "md": md.tolist(), "axial_force_lbf": forces[::-1], "torque_ftlbf": torques[::-1]}
