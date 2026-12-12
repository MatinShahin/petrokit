"""Reservoir performance prediction: Stiles layered waterflood and Muskat
solution-gas-drive depletion (Ahmed, *Reservoir Engineering Handbook*, oil
recovery and performance-prediction chapters; Craft & Hawkins).
"""
from __future__ import annotations

import numpy as np

from ..pvt import gas as _gas
from ..pvt import oil as _oil
from .displacement import corey_relperm


def stiles_waterflood(permeabilities: list[float], thicknesses: list[float], mobility_ratio_factor: float,
                      swi: float, sor: float) -> dict:
    """Stiles (1949) layered waterflood: piston-like displacement in
    non-communicating layers that break through in order of decreasing
    permeability.

    After layer j breaks through:
    vertical coverage  Cv = (Σ_{i≤j} h_i + Σ_{i>j} k_i h_i / k_j) / Σ h
    water cut (surface) fw = A C_j / (A C_j + (C_t - C_j)), C_j = Σ_{i≤j} k_i h_i,
    A = (krw μo Bo) / (kro μw Bw)  (``mobility_ratio_factor``)

    Args:
        permeabilities: layer permeabilities, md.
        thicknesses: layer thicknesses, ft.
        mobility_ratio_factor: A as defined above.
        swi: initial water saturation.
        sor: residual oil saturation.

    Returns:
        dict of lists per breakthrough: layer permeability, vertical coverage,
        fraction of movable oil recovered, recovery factor of OOIP and surface
        water cut.
    """
    k = np.asarray(permeabilities, float)
    h = np.asarray(thicknesses, float)
    order = np.argsort(-k)
    k, h = k[order], h[order]
    ht, ct = h.sum(), (k * h).sum()
    ed = (1.0 - swi - sor) / (1.0 - swi)
    cov, fw = [], []
    for j in range(len(k)):
        c = (h[: j + 1].sum() + (k[j + 1:] * h[j + 1:]).sum() / k[j]) / ht
        cj = (k[: j + 1] * h[: j + 1]).sum()
        cov.append(float(c))
        fw.append(float(mobility_ratio_factor * cj / (mobility_ratio_factor * cj + (ct - cj))))
    cov_a = np.asarray(cov)
    return {"layer_k_md": k.tolist(), "vertical_coverage": cov, "movable_oil_recovered": cov,
            "recovery_factor_OOIP": (cov_a * ed).tolist(), "water_cut": fw}


def muskat_depletion(pi: float, p_end: float, T: float, api: float, gamma_g: float, Rsb: float, swi: float,
                     sgc: float = 0.05, krg_max: float = 0.8, kro_max: float = 1.0, ng: float = 2.0,
                     no: float = 2.0, sorg: float = 0.15, n_steps: int = 60) -> dict:
    """Muskat (1945) prediction of a solution-gas-drive reservoir below the
    bubble point, with black-oil PVT from petrokit (Standing, DAK, LGE,
    Beggs-Robinson) and Corey gas-oil relative permeability.

    dSo/dp = [So λ + So ξ ψ + (1 - Sw - So) η] / (1 + (μo/μg) ψ)
    λ = (Bg/Bo) dRs/dp, ξ = (1/Bo)(μo/μg) dBo/dp, η = Bg d(1/Bg)/dp, ψ = krg/kro

    Recovery Np/N = 1 - (Boi/Bo)(So/(1 - Swi)); producing GOR
    R = Rs + (krg μo Bo)/(kro μg Bg).

    Args:
        pi: starting pressure (normally the bubble point), psia.
        p_end: final pressure, psia.
        T: reservoir temperature, °F.
        api, gamma_g, Rsb: oil gravity, gas gravity and solution GOR at pb.
        swi: connate water saturation.
        sgc: critical gas saturation.
        krg_max, kro_max, ng, no, sorg: Corey gas-oil parameters.
        n_steps: pressure steps (Runge-Kutta 4).

    Returns:
        dict of lists: pressure, So, Sg, Np/N, producing GOR (scf/STB).
    """
    def pvt_at(p):
        o = _oil.oil_properties(p, T, api, gamma_g, Rsb)
        z = _gas.z_factor(p, T, gamma_g)
        bg = _gas.gas_fvf(p, T, z, unit="bbl/scf")
        mug = _gas.gas_viscosity_lge(p, T, gamma_g, z)
        return o["Rs_scf_STB"], o["Bo_rb_STB"], o["mu_o_cp"], bg, mug

    def kr(so):
        sg = 1.0 - swi - so
        sgn = np.clip((sg - sgc) / (1.0 - swi - sorg - sgc), 0, 1)
        son = np.clip((so - sorg) / (1.0 - swi - sorg), 0, 1)
        return krg_max * sgn**ng, kro_max * son**no

    def deriv(p, so):
        h = max(1.0, 1e-3 * p)
        rs1, bo1, _, bg1, _ = pvt_at(p - h)
        rs2, bo2, _, bg2, _ = pvt_at(p + h)
        rs, bo, muo, bg, mug = pvt_at(p)
        drs, dbo, dinvbg = (rs2 - rs1) / (2 * h), (bo2 - bo1) / (2 * h), (1 / bg2 - 1 / bg1) / (2 * h)
        krg, kro = kr(so)
        psi = krg / max(kro, 1e-12)
        lam = bg / bo * drs
        xi = muo / (mug * bo) * dbo
        eta = bg * dinvbg
        return (so * lam + so * xi * psi + (1 - swi - so) * eta) / (1 + muo / mug * psi)

    ps = np.linspace(pi, p_end, n_steps + 1)
    so = 1.0 - swi
    boi = pvt_at(pi)[1]
    out_p, out_so, out_np, out_gor = [], [], [], []
    for i, p in enumerate(ps):
        if i > 0:
            dp = ps[i] - ps[i - 1]
            p0 = ps[i - 1]
            k1 = deriv(p0, so)
            k2 = deriv(p0 + dp / 2, so + dp / 2 * k1)
            k3 = deriv(p0 + dp / 2, so + dp / 2 * k2)
            k4 = deriv(p0 + dp, so + dp * k3)
            so = so + dp / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            so = min(so, 1.0 - swi)
        rs, bo, muo, bg, mug = pvt_at(p)
        krg, kro = kr(so)
        out_p.append(float(p))
        out_so.append(float(so))
        out_np.append(float(1.0 - boi / bo * so / (1.0 - swi)))
        out_gor.append(float(rs + krg * muo * bo / (max(kro, 1e-12) * mug * bg)))
    return {"p_psia": out_p, "So": out_so, "Sg": [1 - swi - s for s in out_so], "Np_over_N": out_np,
            "GOR_scf_STB": out_gor}
