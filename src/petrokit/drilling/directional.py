"""Directional survey calculations (Bourgoyne et al., *Applied Drilling
Engineering*, directional drilling chapter).

Units: measured depth ft, inclination and azimuth degrees.
"""
from __future__ import annotations

import math

import numpy as np


def survey_trajectory(md: list[float], inc: list[float], azi: list[float], method: str = "minimum_curvature",
                      vs_azimuth: float | None = None) -> dict:
    """Wellbore trajectory from survey stations.

    Args:
        md: measured depths, ft (first station usually at surface).
        inc: inclinations, degrees.
        azi: azimuths, degrees from north.
        method: ``"minimum_curvature"``, ``"balanced_tangential"`` or
            ``"radius_of_curvature"``.
        vs_azimuth: vertical-section azimuth, degrees (default: azimuth of the
            last station's closure).

    Returns:
        dict of lists: TVD, north, east, dogleg severity (°/100 ft),
        vertical section, plus closure distance and azimuth at TD.
    """
    md, inc, azi = (np.asarray(x, float) for x in (md, inc, azi))
    I, A = np.radians(inc), np.radians(azi)
    n = len(md)
    tvd, north, east, dls = (np.zeros(n) for _ in range(4))
    for i in range(1, n):
        dmd = md[i] - md[i - 1]
        i1, i2, a1, a2 = I[i - 1], I[i], A[i - 1], A[i]
        cosb = math.cos(i2 - i1) - math.sin(i1) * math.sin(i2) * (1.0 - math.cos(a2 - a1))
        beta = math.acos(max(-1.0, min(1.0, cosb)))
        dls[i] = math.degrees(beta) * 100.0 / dmd if dmd > 0 else 0.0
        if method == "minimum_curvature":
            rf = 1.0 if beta < 1e-9 else 2.0 / beta * math.tan(beta / 2.0)
            dn = dmd / 2 * (math.sin(i1) * math.cos(a1) + math.sin(i2) * math.cos(a2)) * rf
            de = dmd / 2 * (math.sin(i1) * math.sin(a1) + math.sin(i2) * math.sin(a2)) * rf
            dv = dmd / 2 * (math.cos(i1) + math.cos(i2)) * rf
        elif method == "balanced_tangential":
            dn = dmd / 2 * (math.sin(i1) * math.cos(a1) + math.sin(i2) * math.cos(a2))
            de = dmd / 2 * (math.sin(i1) * math.sin(a1) + math.sin(i2) * math.sin(a2))
            dv = dmd / 2 * (math.cos(i1) + math.cos(i2))
        elif method == "radius_of_curvature":
            di, da = i2 - i1, a2 - a1
            if abs(di) < 1e-9:
                hz = dmd * math.sin(i1)
                dv = dmd * math.cos(i1)
            else:
                hz = dmd * (math.cos(i1) - math.cos(i2)) / di
                dv = dmd * (math.sin(i2) - math.sin(i1)) / di
            if abs(da) < 1e-9:
                dn, de = hz * math.cos(a1), hz * math.sin(a1)
            else:
                dn = hz * (math.sin(a2) - math.sin(a1)) / da
                de = hz * (math.cos(a1) - math.cos(a2)) / da
        else:
            raise ValueError("unknown method")
        tvd[i], north[i], east[i] = tvd[i - 1] + dv, north[i - 1] + dn, east[i - 1] + de
    closure = float(math.hypot(north[-1], east[-1]))
    closure_az = float(math.degrees(math.atan2(east[-1], north[-1])) % 360.0)
    vaz = math.radians(closure_az if vs_azimuth is None else vs_azimuth)
    vs = north * math.cos(vaz) + east * math.sin(vaz)
    return {"md": md.tolist(), "tvd": tvd.tolist(), "north": north.tolist(), "east": east.tolist(),
            "dls_deg_100ft": dls.tolist(), "vertical_section": vs.tolist(),
            "closure_ft": closure, "closure_azimuth_deg": closure_az}


def build_hold_profile(kop: float, build_rate_deg_100ft: float, target_tvd: float, target_departure: float) -> dict:
    """Design a build-and-hold (type I) well to a target.

    Args:
        kop: kick-off point TVD, ft.
        build_rate_deg_100ft: build-up rate, °/100 ft.
        target_tvd: target true vertical depth, ft.
        target_departure: target horizontal departure, ft.

    Returns:
        hold inclination, end-of-build MD/TVD/departure and total MD.
    """
    from scipy.optimize import brentq

    r = 18000.0 / (math.pi * build_rate_deg_100ft)  # radius of curvature, ft
    x3, d = target_departure, target_tvd - kop

    def miss(th):  # horizontal miss distance at target TVD
        return r * (1.0 - math.cos(th)) + (d - r * math.sin(th)) * math.tan(th) - x3

    th_max = min(math.asin(min(d / r, 1.0)) if d < r else math.pi / 2, math.pi / 2) - 1e-9
    if miss(th_max) < 0:
        raise ValueError("target cannot be reached with this build rate")
    theta = brentq(miss, 0.0, th_max, xtol=1e-12)
    inc = math.degrees(theta)
    md_eob = kop + inc / build_rate_deg_100ft * 100.0
    tvd_eob = kop + r * math.sin(theta)
    dep_eob = r * (1.0 - math.cos(theta))
    hold = (target_tvd - tvd_eob) / math.cos(theta)
    return {"radius_ft": r, "hold_inclination_deg": inc, "eob_md_ft": md_eob, "eob_tvd_ft": tvd_eob,
            "eob_departure_ft": dep_eob, "total_md_ft": md_eob + hold}
