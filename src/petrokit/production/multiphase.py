"""Multiphase flow in pipes and the tubing pressure traverse (vertical lift
performance).

Beggs & Brill (1973) with the Payne et al. (1979) holdup corrections, as
presented in Guo, Lyons & Ghalambor, *Petroleum Production Engineering*, and
Brill & Mukherjee, *Multiphase Flow in Wells*.

Units: velocity ft/s, density lbm/ft3, viscosity cp, surface tension dyne/cm,
diameter in, pressure psia, temperature °F, depth ft, rates STB/d and scf/STB.
"""
from __future__ import annotations

import math

from ..pvt import gas as _gas
from ..pvt import oil as _oil
from ..units import field_units

G = 32.174  # ft/s2 (= gc numerically)


def _moody_smooth(nre: float) -> float:
    """Moody friction factor for smooth pipe (Drew, Koo & McAdams form used by Beggs & Brill)."""
    if nre < 2000:
        return 64.0 / max(nre, 1e-9)
    return 1.0 / (2.0 * math.log10(nre / (4.5223 * math.log10(nre) - 3.8215))) ** 2


def _moody_rough(nre: float, rel_rough: float) -> float:
    """Moody friction factor with roughness (Chen, 1979, explicit Colebrook)."""
    if nre < 2000:
        return 64.0 / max(nre, 1e-9)
    if rel_rough <= 0:
        return _moody_smooth(nre)
    a = rel_rough / 3.7065 - 5.0452 / nre * math.log10(rel_rough**1.1098 / 2.8257 + (7.149 / nre) ** 0.8981)
    return 1.0 / (-2.0 * math.log10(a)) ** 2


def beggs_brill_flow_pattern(vsl: float, vsg: float, d_in: float) -> dict:
    """Beggs-Brill horizontal flow pattern (revised map).

    Args:
        vsl: superficial liquid velocity, ft/s.
        vsg: superficial gas velocity, ft/s.
        d_in: pipe inside diameter, in.

    Returns:
        ``{"pattern", "lambda_L", "N_Fr", "L1", "L2", "L3", "L4"}``
    """
    vm = vsl + vsg
    lam = vsl / vm
    nfr = vm * vm / (G * d_in / 12.0)
    lam_c = max(lam, 1e-10)
    L1 = 316.0 * lam_c**0.302
    L2 = 0.0009252 * lam_c**-2.4684
    L3 = 0.10 * lam_c**-1.4516
    L4 = 0.5 * lam_c**-6.738
    if (lam < 0.01 and nfr < L1) or (lam >= 0.01 and nfr < L2):
        pattern = "segregated"
    elif lam >= 0.01 and L2 <= nfr <= L3:
        pattern = "transition"
    elif (0.01 <= lam < 0.4 and L3 < nfr <= L1) or (lam >= 0.4 and L3 < nfr <= L4):
        pattern = "intermittent"
    else:
        pattern = "distributed"
    return {"pattern": pattern, "lambda_L": lam, "N_Fr": nfr, "L1": L1, "L2": L2, "L3": L3, "L4": L4}


_HL0 = {"segregated": (0.98, 0.4846, 0.0868), "intermittent": (0.845, 0.5351, 0.0173),
        "distributed": (1.065, 0.5824, 0.0609)}
_C_UP = {"segregated": (0.011, -3.768, 3.539, -1.614), "intermittent": (2.96, 0.305, -0.4473, 0.0978)}
_C_DOWN = (4.70, -0.3692, 0.1244, -0.5056)


def _holdup(pattern, lam, nfr, nlv, theta_deg, payne):
    a, b, c = _HL0[pattern]
    hl0 = max(a * lam**b / nfr**c, lam)
    if theta_deg >= 0:
        if pattern == "distributed":
            C = 0.0
        else:
            d, e, f, g = _C_UP[pattern]
            C = (1.0 - lam) * math.log(d * lam**e * nlv**f * nfr**g)
    else:
        d, e, f, g = _C_DOWN
        C = (1.0 - lam) * math.log(d * lam**e * nlv**f * nfr**g)
    C = max(C, 0.0)
    th = math.radians(theta_deg)
    psi = 1.0 + C * (math.sin(1.8 * th) - 0.333 * math.sin(1.8 * th) ** 3)
    hl = hl0 * psi
    if payne:
        hl *= 0.924 if theta_deg > 0 else (0.685 if theta_deg < 0 else 1.0)
    return min(max(hl, lam), 1.0)


def beggs_brill_gradient(vsl: float, vsg: float, rho_l: float, rho_g: float, mu_l: float, mu_g: float,
                         sigma: float, d_in: float, angle_deg: float = 90.0, p: float = 1000.0,
                         roughness_in: float = 0.0006, payne: bool = True) -> dict:
    """Pressure gradient of gas-liquid flow in a pipe, Beggs & Brill (1973).

    Args:
        vsl: superficial liquid velocity, ft/s.
        vsg: superficial gas velocity, ft/s.
        rho_l: liquid density, lbm/ft3.
        rho_g: gas density, lbm/ft3.
        mu_l: liquid viscosity, cp.
        mu_g: gas viscosity, cp.
        sigma: gas-liquid surface tension, dyne/cm.
        d_in: pipe inside diameter, in.
        angle_deg: inclination from horizontal, degrees (+90 = vertical upflow).
        p: pressure, psia (for the kinetic-energy term).
        roughness_in: absolute pipe roughness, in.
        payne: apply the Payne et al. holdup corrections.

    Returns:
        dict with flow pattern, liquid holdup, two-phase friction factor and
        the elevation, friction and total gradients in psi/ft.
    """
    d_ft = d_in / 12.0
    vm = vsl + vsg
    if vsg <= 1e-12:  # single-phase liquid
        nre = 1488.0 * rho_l * vm * d_ft / mu_l
        f = _moody_rough(nre, roughness_in / d_in)
        el = rho_l * math.sin(math.radians(angle_deg)) / 144.0
        fr = f * rho_l * vm * vm / (2.0 * G * d_ft) / 144.0
        return {"pattern": "single-phase liquid", "holdup": 1.0, "f_tp": f, "dpdz_elev_psi_ft": el,
                "dpdz_fric_psi_ft": fr, "dpdz_total_psi_ft": el + fr}
    fp = beggs_brill_flow_pattern(vsl, vsg, d_in)
    lam, nfr, pattern = fp["lambda_L"], fp["N_Fr"], fp["pattern"]
    lam_c = max(lam, 1e-10)
    nlv = 1.938 * vsl * (rho_l / sigma) ** 0.25
    if pattern == "transition":
        A = (fp["L3"] - nfr) / (fp["L3"] - fp["L2"])
        hl = A * _holdup("segregated", lam_c, nfr, nlv, angle_deg, payne) + \
            (1 - A) * _holdup("intermittent", lam_c, nfr, nlv, angle_deg, payne)
    else:
        hl = _holdup(pattern, lam_c, nfr, nlv, angle_deg, payne)

    rho_s = rho_l * hl + rho_g * (1.0 - hl)
    rho_n = rho_l * lam + rho_g * (1.0 - lam)
    mu_n = mu_l * lam + mu_g * (1.0 - lam)
    nre = 1488.0 * rho_n * vm * d_ft / mu_n
    fn = _moody_rough(nre, roughness_in / d_in) if roughness_in > 0 else _moody_smooth(nre)
    y = lam_c / hl**2
    if 1.0 < y < 1.2:
        s = math.log(2.2 * y - 1.2)
    else:
        ly = math.log(y)
        s = ly / (-0.0523 + 3.182 * ly - 0.8725 * ly**2 + 0.01853 * ly**4)
    ftp = fn * math.exp(s)
    el = rho_s * math.sin(math.radians(angle_deg)) / 144.0
    fr = ftp * rho_n * vm * vm / (2.0 * G * d_ft) / 144.0
    ek = rho_s * vm * vsg / (G * p * 144.0)
    total = (el + fr) / (1.0 - min(ek, 0.95))
    return {"pattern": pattern, "holdup": hl, "f_tp": ftp, "dpdz_elev_psi_ft": el,
            "dpdz_fric_psi_ft": fr, "Ek": ek, "dpdz_total_psi_ft": total}


def _insitu(p, T, q_oil, q_water, gor, api, gamma_g, gamma_w, d_in, sigma):
    """In-situ velocities and properties at one point (black-oil model)."""
    pb = max(_oil.bubble_point_standing(gor, gamma_g, api, T), 14.7)
    rs = gor if p >= pb else _oil.solution_gor_standing(p, gamma_g, api, T)
    rs = min(rs, gor)
    if p >= pb:
        bob = _oil.oil_fvf_standing(gor, gamma_g, api, T)
        bo = _oil.oil_fvf_undersaturated(p, pb, bob, gor, gamma_g, api, T)
    else:
        bo = _oil.oil_fvf_standing(rs, gamma_g, api, T)
    mu_od = _oil.dead_oil_viscosity_beggs_robinson(api, T)
    mu_o = _oil.live_oil_viscosity_beggs_robinson(mu_od, rs)
    rho_o = _oil.oil_density(rs, gamma_g, api, bo)
    rho_w = 62.4 * gamma_w
    mu_w = 0.5  # cp, typical at reservoir temperature
    area = math.pi / 4.0 * (d_in / 12.0) ** 2
    qo_cfs = q_oil * bo * 5.6146 / 86400.0
    qw_cfs = q_water * 1.0 * 5.6146 / 86400.0
    free_gas_scf = max(q_oil * (gor - rs), 0.0)
    if free_gas_scf > 0:
        z = _gas.z_factor(p, T, gamma_g)
        bg = _gas.gas_fvf(p, T, z)
        rho_g = _gas.gas_density(p, T, gamma_g, z)
        mu_g = _gas.gas_viscosity_lge(p, T, gamma_g, z)
    else:
        bg, rho_g, mu_g = 0.0, 0.0, 0.0
    qg_cfs = free_gas_scf * bg / 86400.0
    ql = qo_cfs + qw_cfs
    fo = qo_cfs / ql if ql > 0 else 1.0
    return {
        "vsl": ql / area, "vsg": qg_cfs / area,
        "rho_l": fo * rho_o + (1 - fo) * rho_w, "rho_g": max(rho_g, 1e-6),
        "mu_l": fo * mu_o + (1 - fo) * mu_w, "mu_g": max(mu_g, 0.01),
        "sigma": sigma, "Rs": rs, "Bo": bo,
    }


@field_units(p_wh="psi", T_wh="degF", T_bh="degF", depth="ft")
def tubing_pressure_traverse(p_wh: float, q_oil: float, gor: float, api: float, gamma_g: float,
                             T_wh: float, T_bh: float, depth: float, d_in: float,
                             water_cut: float = 0.0, gamma_w: float = 1.07, angle_deg: float = 90.0,
                             sigma: float = 30.0, roughness_in: float = 0.0006, n_steps: int = 50,
                             method: str = "beggs_brill") -> dict:
    """Flowing pressure down a well from the wellhead, Beggs-Brill (default)
    or Hagedorn-Brown (``method="hagedorn_brown"``), with a
    black-oil fluid model (Standing, Beggs-Robinson, DAK, Lee-Gonzalez-Eakin).

    Temperature varies linearly with depth. The traverse is integrated with
    a predictor-corrector step.

    Args:
        p_wh: flowing wellhead pressure, psia.
        q_oil: oil rate, STB/d.
        gor: producing gas-oil ratio, scf/STB.
        api: oil gravity, °API.
        gamma_g: gas specific gravity.
        T_wh: wellhead temperature, °F.
        T_bh: bottom-hole temperature, °F.
        depth: measured depth of the traverse, ft.
        d_in: tubing inside diameter, in.
        water_cut: water fraction of the liquid rate.
        gamma_w: water specific gravity.
        angle_deg: well inclination from horizontal, degrees (90 = vertical).
        sigma: surface tension, dyne/cm.
        roughness_in: tubing roughness, in.
        n_steps: number of depth increments.
        method: ``"beggs_brill"`` or ``"hagedorn_brown"``.

    Returns:
        dict with ``pwf_psia`` and the profile lists ``depth_ft``, ``p_psia``,
        ``holdup`` and ``pattern``.
    """
    prof = march_pressure(p_wh, 0.0, depth, q_oil, gor, api, gamma_g, T_wh, T_bh, depth, d_in, water_cut,
                          gamma_w, angle_deg, sigma, roughness_in, n_steps, method)
    p, depths, ps, hls, pats = prof["p_end"], prof["depth_ft"], prof["p_psia"], prof["holdup"], prof["pattern"]
    return {"pwf_psia": p, "depth_ft": depths, "p_psia": ps, "holdup": hls, "pattern": pats}


def march_pressure(p_start: float, z_start: float, z_end: float, q_oil: float, gor: float, api: float,
                   gamma_g: float, T_wh: float, T_bh: float, total_depth: float, d_in: float,
                   water_cut: float = 0.0, gamma_w: float = 1.07, angle_deg: float = 90.0, sigma: float = 30.0,
                   roughness_in: float = 0.0006, n_steps: int = 50, method: str = "beggs_brill") -> dict:
    """Integrate the multiphase gradient between two depths, downward
    (z_end > z_start) or upward (z_end < z_start).

    ``method`` is ``"beggs_brill"`` (any inclination) or ``"hagedorn_brown"``
    (upflow, vertical to moderately deviated; hydrostatic term projected with sin θ).

    Temperature is linear between T_wh at z = 0 and T_bh at ``total_depth``.

    Returns:
        ``{"p_end", "depth_ft", "p_psia", "holdup", "pattern"}``
    """
    q_water = q_oil * water_cut / (1.0 - water_cut) if water_cut < 1 else 0.0
    dz = (z_end - z_start) / n_steps

    def grad(pp, zz):
        T = T_wh + (T_bh - T_wh) * zz / total_depth
        st = _insitu(max(pp, 14.7), T, q_oil, q_water, gor, api, gamma_g, gamma_w, d_in, sigma)
        if method == "hagedorn_brown":
            return hagedorn_brown_gradient(st["vsl"], st["vsg"], st["rho_l"], st["rho_g"], st["mu_l"],
                                           st["mu_g"], st["sigma"], d_in, max(pp, 14.7), roughness_in, angle_deg)
        return beggs_brill_gradient(st["vsl"], st["vsg"], st["rho_l"], st["rho_g"], st["mu_l"], st["mu_g"],
                                    st["sigma"], d_in, angle_deg, max(pp, 14.7), roughness_in)

    if method not in ("beggs_brill", "hagedorn_brown"):
        raise ValueError("method must be 'beggs_brill' or 'hagedorn_brown'")
    p, z = p_start, z_start
    depths, ps, hls, pats = [z], [p], [], []
    for _ in range(n_steps):
        g1 = grad(p, z)
        p_pred = p + g1["dpdz_total_psi_ft"] * dz
        g2 = grad(p_pred, z + dz)
        p = p + 0.5 * (g1["dpdz_total_psi_ft"] + g2["dpdz_total_psi_ft"]) * dz
        z += dz
        depths.append(z)
        ps.append(p)
        hls.append(g1["holdup"])
        pats.append(g1.get("pattern", g1.get("regime")))
    return {"p_end": p, "depth_ft": depths, "p_psia": ps, "holdup": hls, "pattern": pats}


def hagedorn_brown_gradient(vsl: float, vsg: float, rho_l: float, rho_g: float, mu_l: float, mu_g: float,
                            sigma: float, d_in: float, p: float = 1000.0, roughness_in: float = 0.0006,
                            angle_deg: float = 90.0) -> dict:
    """Pressure gradient in upflow, modified Hagedorn & Brown (1965) with the
    Griffith (1961) bubble-flow correction.

    Deviated wells: the correlation was developed for vertical wells. As in
    common nodal-analysis practice, holdup and friction are computed along the
    pipe and the hydrostatic term is projected with sin θ (θ from horizontal).
    Use it from vertical down to about 30° from horizontal; for flatter, horizontal
    or downhill pipe use :func:`beggs_brill_gradient`, which models inclination
    in the holdup itself (a ``ValueError`` is raised below 0°).

    Holdup comes from the three Hagedorn-Brown charts, using the curve fits
    given in Guo, Lyons & Ghalambor, *Petroleum Production Engineering*:

    CNL = (0.0019 + 0.0322 NL - 0.6642 NL² + 4.9951 NL³) / (1 - 10.0147 NL + 33.8696 NL² + 277.2817 NL³)
    φ  = NvL / NvG^0.575 · (p/14.7)^0.1 · CNL / ND
    HL/ψ = √[(0.0047 + 1123.32 φ + 729489.64 φ²) / (1 + 1097.1566 φ + 722153.97 φ²)]
    φ2 = NvG NL^0.38 / ND^2.14
    ψ  = (1.0886 - 69.9473 φ2 + 2334.3497 φ2² - 12896.683 φ2³) / (1 - 53.4401 φ2 + 1517.9369 φ2² - 8419.8115 φ2³)

    Args: as :func:`beggs_brill_gradient`; ``angle_deg`` is the inclination from
    horizontal (90 = vertical, must be > 0).

    Returns:
        dict with regime, holdup, friction factor and gradients, psi/ft.
    """
    if angle_deg <= 0:
        raise ValueError("Hagedorn-Brown is for upflow; use beggs_brill_gradient for horizontal or downhill pipe")
    sin_t = math.sin(math.radians(angle_deg))
    d_ft = d_in / 12.0
    vm = vsl + vsg
    lam = vsl / vm
    if vsg <= 1e-12:
        return beggs_brill_gradient(vsl, 0.0, rho_l, rho_g, mu_l, mu_g, sigma, d_in, angle_deg, p, roughness_in)
    lb = max(1.071 - 0.2218 * vm * vm / d_ft, 0.13)
    if vsg / vm < lb:  # Griffith bubble flow
        vs = 0.8
        hl = 1.0 - 0.5 * (1.0 + vm / vs - math.sqrt((1.0 + vm / vs) ** 2 - 4.0 * vsg / vs))
        regime = "bubble (Griffith)"
        vl = vsl / hl
        nre = 1488.0 * rho_l * vl * d_ft / mu_l
        f = _moody_rough(nre, roughness_in / d_in)
        rho_s = rho_l * hl + rho_g * (1 - hl)
        el = rho_s * sin_t / 144.0
        fr = f * rho_l * vl * vl / (2.0 * G * d_ft) / 144.0
        return {"regime": regime, "holdup": hl, "f": f, "dpdz_elev_psi_ft": el, "dpdz_fric_psi_ft": fr,
                "dpdz_total_psi_ft": el + fr}
    c = (rho_l / sigma) ** 0.25
    nvl = 1.938 * vsl * c
    nvg = 1.938 * vsg * c
    nd = 120.872 * d_ft * math.sqrt(rho_l / sigma)
    nl = 0.15726 * mu_l * (1.0 / (rho_l * sigma**3)) ** 0.25
    cnl = (0.0019 + 0.0322 * nl - 0.6642 * nl**2 + 4.9951 * nl**3) / (
        1.0 - 10.0147 * nl + 33.8696 * nl**2 + 277.2817 * nl**3)
    phi = nvl / nvg**0.575 * (p / 14.7) ** 0.1 * cnl / nd
    hl_psi = math.sqrt((0.0047 + 1123.32 * phi + 729489.64 * phi**2) / (1.0 + 1097.1566 * phi + 722153.97 * phi**2))
    phi2 = nvg * nl**0.380 / nd**2.14
    psi = (1.0886 - 69.9473 * phi2 + 2334.3497 * phi2**2 - 12896.683 * phi2**3) / (
        1.0 - 53.4401 * phi2 + 1517.9369 * phi2**2 - 8419.8115 * phi2**3)
    hl = min(max(hl_psi * max(psi, 1.0), lam), 1.0)
    rho_s = rho_l * hl + rho_g * (1 - hl)
    rho_n = rho_l * lam + rho_g * (1 - lam)
    mu_s = mu_l**hl * mu_g ** (1 - hl)
    nre = 1488.0 * rho_n * vm * d_ft / mu_s
    f = _moody_rough(nre, roughness_in / d_in)
    el = rho_s * sin_t / 144.0
    fr = f * rho_n**2 * vm * vm / (2.0 * G * rho_s * d_ft) / 144.0
    return {"regime": "Hagedorn-Brown", "holdup": hl, "f": f, "dpdz_elev_psi_ft": el, "dpdz_fric_psi_ft": fr,
            "dpdz_total_psi_ft": el + fr}
