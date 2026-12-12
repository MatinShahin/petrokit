"""Open-hole log interpretation (Asquith & Krygowski, *Basic Well Log
Analysis*; Archie, 1942; Simandoux, 1963; Poupon & Leveaux, 1971; Timur, 1968).

Every function accepts a scalar or an array (list) and returns the same
shape, so it works point by point or on a whole log.

Units: porosity and saturations fractions, resistivity ohm·m, density g/cc,
sonic transit time µs/ft, temperature °F, gamma ray API.
"""
from __future__ import annotations

import numpy as np


def _out(x):
    x = np.asarray(x, dtype=float)
    return float(x) if x.ndim == 0 else x.tolist()


def _a(x):
    return np.asarray(x, dtype=float)


# ---------------------------------------------------------------- shale volume
def gamma_ray_index(gr, gr_clean: float, gr_shale: float):
    """IGR = (GR - GRclean) / (GRshale - GRclean), clipped to [0, 1]."""
    return _out(np.clip((_a(gr) - gr_clean) / (gr_shale - gr_clean), 0.0, 1.0))


def vshale(gr, gr_clean: float, gr_shale: float, method: str = "linear"):
    """Shale volume from gamma ray.

    Methods: ``linear`` (Vsh = IGR), ``larionov_tertiary``
    0.083(2^(3.7 IGR) - 1), ``larionov_older`` 0.33(2^(2 IGR) - 1),
    ``clavier`` 1.7 - √(3.38 - (IGR + 0.7)²), ``steiber`` IGR / (3 - 2 IGR).

    Args:
        gr: gamma ray, API.
        gr_clean: clean-sand baseline, API.
        gr_shale: shale baseline, API.
        method: see above.
    """
    i = _a(gamma_ray_index(gr, gr_clean, gr_shale))
    if method == "linear":
        v = i
    elif method == "larionov_tertiary":
        v = 0.083 * (2.0 ** (3.7 * i) - 1.0)
    elif method == "larionov_older":
        v = 0.33 * (2.0 ** (2.0 * i) - 1.0)
    elif method == "clavier":
        v = 1.7 - np.sqrt(3.38 - (i + 0.7) ** 2)
    elif method == "steiber":
        v = i / (3.0 - 2.0 * i)
    else:
        raise ValueError("unknown method")
    return _out(np.clip(v, 0.0, 1.0))


# ---------------------------------------------------------------- porosity
def porosity_density(rhob, rho_matrix: float = 2.65, rho_fluid: float = 1.0):
    """Density porosity φD = (ρma - ρb) / (ρma - ρf).

    Matrix: sandstone 2.65, limestone 2.71, dolomite 2.87 g/cc.
    """
    return _out((rho_matrix - _a(rhob)) / (rho_matrix - rho_fluid))


def porosity_sonic(dt, dt_matrix: float = 55.5, dt_fluid: float = 189.0, method: str = "wyllie",
                   compaction: float = 1.0, c_rhg: float = 0.67):
    """Sonic porosity.

    ``wyllie``: φ = (Δt - Δtma) / (Δtf - Δtma) / Cp ;
    ``rhg`` (Raymer-Hunt-Gardner, simplified): φ = C (Δt - Δtma) / Δt.

    Matrix Δt: sandstone 55.5, limestone 47.6, dolomite 43.5 µs/ft.
    """
    dt = _a(dt)
    if method == "wyllie":
        phi = (dt - dt_matrix) / (dt_fluid - dt_matrix) / compaction
    elif method == "rhg":
        phi = c_rhg * (dt - dt_matrix) / dt
    else:
        raise ValueError("method must be 'wyllie' or 'rhg'")
    return _out(phi)


def porosity_neutron_density(phi_n, phi_d, gas: bool = False):
    """Combined neutron-density porosity: arithmetic mean, or root-mean-square
    √((φN² + φD²)/2) in gas zones."""
    n, d = _a(phi_n), _a(phi_d)
    return _out(np.sqrt((n * n + d * d) / 2.0) if gas else (n + d) / 2.0)


def effective_porosity(phi_total, vsh, phi_shale: float):
    """Shale-corrected (effective) porosity, φe = φt - Vsh φsh, floored at 0."""
    return _out(np.maximum(_a(phi_total) - _a(vsh) * phi_shale, 0.0))


# ---------------------------------------------------------------- water saturation
def archie_sw(rt, phi, rw: float, a: float = 1.0, m: float = 2.0, n: float = 2.0):
    """Archie water saturation Sw = (a Rw / (φ^m Rt))^(1/n), clipped to [0, 1].

    Args:
        rt: true formation resistivity, ohm·m.
        phi: porosity.
        rw: formation-water resistivity at formation temperature, ohm·m.
        a, m, n: tortuosity, cementation and saturation exponents.
    """
    rt, phi = _a(rt), _a(phi)
    with np.errstate(divide="ignore", invalid="ignore"):
        sw = (a * rw / (np.maximum(phi, 1e-9) ** m * rt)) ** (1.0 / n)
    return _out(np.clip(sw, 0.0, 1.0))


def simandoux_sw(rt, phi, vsh, rw: float, rsh: float, a: float = 1.0, m: float = 2.0):
    """Simandoux (1963) shaly-sand water saturation (n = 2), clipped to [0, 1].

    Sw = (a Rw / 2φ^m) [√((Vsh/Rsh)² + 4φ^m/(a Rw Rt)) - Vsh/Rsh]
    """
    rt, phi, vsh = _a(rt), np.maximum(_a(phi), 1e-9), _a(vsh)
    c = a * rw / (2.0 * phi**m)
    sw = c * (np.sqrt((vsh / rsh) ** 2 + 4.0 * phi**m / (a * rw * rt)) - vsh / rsh)
    return _out(np.clip(sw, 0.0, 1.0))


def indonesia_sw(rt, phi, vsh, rw: float, rsh: float, a: float = 1.0, m: float = 2.0, n: float = 2.0):
    """Indonesia equation (Poupon & Leveaux, 1971), clipped to [0, 1].

    1/√Rt = [Vsh^(1 - Vsh/2)/√Rsh + φ^(m/2)/√(a Rw)] Sw^(n/2)
    """
    rt, phi, vsh = _a(rt), np.maximum(_a(phi), 1e-9), _a(vsh)
    term = vsh ** (1.0 - vsh / 2.0) / np.sqrt(rsh) + phi ** (m / 2.0) / np.sqrt(a * rw)
    sw = (1.0 / (np.sqrt(rt) * term)) ** (2.0 / n)
    return _out(np.clip(sw, 0.0, 1.0))


def bulk_volume_water(phi, sw):
    """Bulk volume water, BVW = φ Sw (fraction of rock volume)."""
    return _out(_a(phi) * _a(sw))


# ---------------------------------------------------------------- resistivity helpers
def rw_at_temperature(rw1: float, t1: float, t2: float) -> float:
    """Arps (1953) temperature correction of water resistivity (°F):
    R2 = R1 (T1 + 6.77) / (T2 + 6.77)."""
    return rw1 * (t1 + 6.77) / (t2 + 6.77)


def formation_temperature(depth, surface_temp: float = 70.0, gradient_f_per_100ft: float = 1.5):
    """Formation temperature from a linear geothermal gradient, °F."""
    return _out(surface_temp + gradient_f_per_100ft * _a(depth) / 100.0)


def rwa(rt, phi, a: float = 1.0, m: float = 2.0):
    """Apparent water resistivity Rwa = Rt φ^m / a (equals Rw in water zones)."""
    return _out(_a(rt) * _a(phi) ** m / a)


def rw_from_sp(sp_mv: float, rmf: float, temp_f: float) -> float:
    """Rw from the static SP (clean sand, NaCl), SSP = -K log(Rmf_e/Rw_e),
    K = 61 + 0.133 T(°F), taking Rmf_e ≈ 0.85 Rmf and Rw_e ≈ Rw. Valid for
    moderately saline waters (Rw > ~0.1 ohm·m)."""
    k = 61.0 + 0.133 * temp_f
    rmfe = 0.85 * rmf
    return rmfe / 10.0 ** (-sp_mv / k)


# ---------------------------------------------------------------- permeability
def permeability_timur(phi, swi):
    """Timur (1968) permeability, md: k = 8581 φ^4.4 / Swi² (fractions)."""
    return _out(8581.0 * _a(phi) ** 4.4 / np.maximum(_a(swi), 1e-6) ** 2)


def permeability_coates(phi, swi, c: float = 100.0):
    """Coates (1981) permeability, md: k = [c φ² (1 - Swi) / Swi]²."""
    phi, swi = _a(phi), np.maximum(_a(swi), 1e-6)
    return _out((c * phi**2 * (1.0 - swi) / swi) ** 2)


# ---------------------------------------------------------------- v0.3 additions
def pickett_fit(rt, phi, a: float = 1.0) -> dict:
    """Pickett plot regression in a water-bearing interval (Sw = 1):
    log Rt = log(a Rw) - m log φ.

    Args:
        rt: true resistivity in the water zone, ohm·m.
        phi: porosity in the water zone.
        a: tortuosity factor used to split a·Rw.

    Returns:
        ``{"m", "aRw", "Rw", "r2"}``
    """
    x = np.log10(_a(phi))
    y = np.log10(_a(rt))
    ok = np.isfinite(x) & np.isfinite(y)
    slope, b = np.polyfit(x[ok], y[ok], 1)
    pred = slope * x[ok] + b
    r2 = 1 - np.sum((y[ok] - pred) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2)
    return {"m": float(-slope), "aRw": float(10**b), "Rw": float(10**b / a), "r2": float(r2)}


def juhasz_b(temp_c: float, rw: float) -> float:
    """Equivalent counter-ion conductance B for Waxman-Smits, Juhasz (1981),
    (mho/m)/(meq/cc).

    B = (-1.28 + 0.225 T - 0.0004059 T²) / (1 + Rw^1.23 (0.045 T - 0.27)), T in °C.
    """
    t = temp_c
    return (-1.28 + 0.225 * t - 0.0004059 * t * t) / (1.0 + rw**1.23 * (0.045 * t - 0.27))


def waxman_smits_sw(rt, phi, rw: float, qv, B: float, a: float = 1.0, m_star: float = 2.0,
                    n_star: float = 2.0):
    """Waxman-Smits (1968) shaly-sand water saturation, solved numerically.

    1/Rt = (φ^m* / a) Sw^n* (1/Rw + B Qv / Sw)

    Args:
        rt: true resistivity, ohm·m.
        phi: total porosity.
        rw: formation-water resistivity, ohm·m.
        qv: cation-exchange capacity per unit pore volume, meq/cc.
        B: equivalent counter-ion conductance (see :func:`juhasz_b`).
        a, m_star, n_star: clay-corrected Archie parameters.
    """
    from scipy.optimize import brentq

    rt, phi, qv = np.broadcast_arrays(_a(rt), _a(phi), _a(qv))
    out = np.empty(rt.shape)
    for idx in np.ndindex(rt.shape):
        f = phi[idx] ** m_star / a

        def g(sw, f=f, q=float(qv[idx]), r=float(rt[idx])):
            return f * sw**n_star * (1.0 / rw + B * q / sw) - 1.0 / r

        if g(1.0) <= 0:
            out[idx] = 1.0
        elif g(1e-4) >= 0:
            out[idx] = 1e-4
        else:
            out[idx] = brentq(g, 1e-4, 1.0)
    return _out(out)



def dual_water_sw(rt, phi_t, rw: float, rwb: float, swb, a: float = 1.0, m: float = 2.0, n: float = 2.0):
    """Dual-water model (Clavier, Coates & Dumanoir, 1984) total water
    saturation, solved numerically; clipped to [swb, 1].

    1/Rt = φt^m Swt^n / a · [1/Rw + (Swb/Swt)(1/Rwb - 1/Rw)]

    Args:
        rt: true resistivity, ohm·m.
        phi_t: total porosity.
        rw: free-water resistivity, ohm·m.
        rwb: bound-water resistivity (from a pure shale), ohm·m.
        swb: bound-water saturation (fraction of total porosity).
        a, m, n: Archie parameters.

    Returns:
        total water saturation Swt (effective Swe = (Swt - Swb)/(1 - Swb)).
    """
    from scipy.optimize import brentq

    rt, phi, swb = np.broadcast_arrays(_a(rt), _a(phi_t), _a(swb))
    out = np.empty(rt.shape)
    for idx in np.ndindex(rt.shape):
        f = phi[idx] ** m / a
        sb = float(swb[idx])

        def g(sw, f=f, sb=sb, r=float(rt[idx])):
            return f * sw**n * (1.0 / rw + sb / sw * (1.0 / rwb - 1.0 / rw)) - 1.0 / r

        lo = max(sb, 1e-4)
        if g(1.0) <= 0:
            out[idx] = 1.0
        elif g(lo) >= 0:
            out[idx] = lo
        else:
            out[idx] = brentq(g, lo, 1.0)
    return _out(out)


def depth_match(ref_depth, ref_curve, depth, curve, max_shift: float = 20.0, step: float | None = None) -> dict:
    """Bulk depth shift that best aligns ``curve`` to ``ref_curve`` (e.g. a
    repeat or LWD GR to the wireline GR), by maximising the correlation
    coefficient over shifts in [-max_shift, max_shift].

    Args:
        ref_depth, ref_curve: reference log.
        depth, curve: log to shift (same units).
        max_shift: largest shift tested, ft.
        step: shift increment (default: reference sampling).

    Returns:
        ``{"shift_ft", "correlation"}``; add ``shift_ft`` to ``depth``.
    """
    rd, rc, d, c = (np.asarray(x, float) for x in (ref_depth, ref_curve, depth, curve))
    ok = np.isfinite(rc)
    rd, rc = rd[ok], rc[ok]
    ok2 = np.isfinite(c)
    d, c = d[ok2], c[ok2]
    step = step or float(np.median(np.diff(rd)))
    best = (0.0, -2.0)
    for sh in np.arange(-max_shift, max_shift + step / 2, step):
        moved = np.interp(rd, d + sh, c, left=np.nan, right=np.nan)
        m = np.isfinite(moved)
        if m.sum() < 10:
            continue
        r = np.corrcoef(rc[m], moved[m])[0, 1]
        if r > best[1]:
            best = (float(sh), float(r))
    return {"shift_ft": best[0], "correlation": best[1]}
