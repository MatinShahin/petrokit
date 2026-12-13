"""Analytical well-test models and automatic type-curve matching.

- Infinite-acting radial flow with wellbore storage and skin (Agarwal, Al-Hussainy
  & Ramey, 1970), inverted from Laplace space numerically (fixed Talbot).
- Image-well superposition for a sealing fault.
- Non-linear regression of k, skin and C to measured pressure data.

Units: time hours, pressure psi, rate STB/d, C bbl/psi.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import least_squares
import cmath

from scipy.special import exp1

from .._laplace import K_ratio, ive_full, kve_full, talbot


def pwd_wbs_skin(tD: float, CD: float, skin: float) -> float:
    """Dimensionless wellbore pressure pwD(tD) with storage CD and skin
    (infinite-acting radial flow), by numerical (fixed-Talbot) inversion of

    p̄wD = [K0(√s) + S√s K1(√s)] / (s [√s K1(√s) + CD s (K0(√s) + S√s K1(√s))])
    """
    return pwd_model(tD, CD, skin, "infinite")


def wbs_skin_pressure(t: list[float], q: float, mu: float, Bo: float, k: float, h: float, porosity: float,
                      ct: float, rw: float, skin: float, C: float) -> list[float]:
    """Pressure change Δp(t) for a constant-rate drawdown with wellbore storage
    and skin, psi.

    Δp = 141.2 q Bo μ / (k h) · pwD(tD, CD, S),
    tD = 0.0002637 k t / (φ μ ct rw²), CD = 0.8936 C / (φ ct h rw²)
    """
    cd = 0.8936 * C / (porosity * ct * h * rw * rw)
    fac = 141.2 * q * Bo * mu / (k * h)
    td_fac = 0.0002637 * k / (porosity * mu * ct * rw * rw)
    return [fac * pwd_wbs_skin(td_fac * x, cd, skin) for x in np.asarray(t, float)]


def fit_wbs_skin(t: list[float], dp: list[float], q: float, mu: float, Bo: float, h: float, porosity: float,
                 ct: float, rw: float, k0: float | None = None, skin0: float | None = None,
                 C0: float | None = None) -> dict:
    """Automatic type-curve match: regress k, skin and C so the storage-and-skin
    model reproduces measured Δp(t) (least squares on log Δp).

    For a buildup, pass Agarwal equivalent time and Δp = pws - pwf(Δt=0).

    Args:
        t: times, hours.
        dp: pressure changes, psi (positive).
        q, mu, Bo, h, porosity, ct, rw: rate, fluid and rock data.
        k0, skin0, C0: optional starting values (estimated from the data if omitted).

    Returns:
        ``{"k_md", "skin", "C_bbl_psi", "CD", "rms_log10", "dp_model"}``
    """
    t = np.asarray(t, float)
    dp = np.asarray(dp, float)
    m = (t > 0) & (dp > 0)
    t, dp = t[m], dp[m]
    if C0 is None:
        C0 = q * Bo * t[0] / (24.0 * dp[0])
    if k0 is None:  # semilog slope over the last third
        n3 = max(len(t) // 3, 2)
        slope = np.polyfit(np.log10(t[-n3:]), dp[-n3:], 1)[0]
        k0 = 162.6 * q * Bo * mu / (max(slope, 1e-6) * h)
    if skin0 is None:
        skin0 = 0.0

    def resid(x):
        k, s, c = 10.0 ** x[0], x[1], 10.0 ** x[2]
        model = np.asarray(wbs_skin_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, s, c))
        return np.log10(np.maximum(model, 1e-9)) - np.log10(dp)

    x0 = [math.log10(k0), skin0, math.log10(C0)]
    sol = least_squares(resid, x0, bounds=([-3, -6, -6], [5, 100, 2]), x_scale=[1, 5, 1])
    k, s, c = 10.0 ** sol.x[0], sol.x[1], 10.0 ** sol.x[2]
    return {"k_md": float(k), "skin": float(s), "C_bbl_psi": float(c),
            "CD": float(0.8936 * c / (porosity * ct * h * rw * rw)),
            "rms_log10": float(np.sqrt(np.mean(sol.fun**2))),
            "dp_model": wbs_skin_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, s, c)}


def pressure_with_sealing_fault(t: float, q: float, pi: float, mu: float, Bo: float, k: float, h: float,
                                porosity: float, ct: float, rw: float, fault_distance: float,
                                skin: float = 0.0) -> float:
    """Flowing pressure of a well near one sealing fault (image well at twice
    the distance), line-source solution, psia.

    pwf = pi - 70.6 q Bo μ/(k h) [E1(948 φ μ ct rw²/(k t)) + 2s + E1(948 φ μ ct (2L)²/(k t))]

    On a semilog plot the slope doubles once the fault is felt.
    """
    c = 948.0 * porosity * mu * ct / (k * t)
    return float(pi - 70.6 * q * Bo * mu / (k * h) *
                 (exp1(c * rw * rw) + 2.0 * skin + exp1(c * (2.0 * fault_distance) ** 2)))


def fault_distance_from_slope_change(k: float, t_intersect: float, porosity: float, mu: float, ct: float) -> float:
    """Distance to a sealing fault from the time where the two semilog
    straight lines (slope m and 2m) intersect, ft.

    L = √(0.000148 k t_x / (φ μ ct))
    """
    return math.sqrt(0.000148 * k * t_intersect / (porosity * mu * ct))



# ---------------------------------------------------------------- v0.4: reservoir models
def _spd_reservoir(s, model, reD, omega, lam):
    """s · p̄D(s) of the reservoir alone (line source at the well radius, no skin, no storage)."""
    if model == "dual_porosity":
        f = (omega * (1 - omega) * s + lam) / ((1 - omega) * s + lam)
        u = cmath.sqrt(s * f)
        return K_ratio(0, 1, u) / u
    r = cmath.sqrt(s)
    if model == "infinite":
        return K_ratio(0, 1, r) / r
    if model == "closed_circle":
        a = reD * r
        e = cmath.exp(2.0 * (r - a))
        num = kve_full(1, a) * ive_full(0, r) * e + ive_full(1, a) * kve_full(0, r)
        den = ive_full(1, a) * kve_full(1, r) - kve_full(1, a) * ive_full(1, r) * e
        return num / (r * den)
    raise ValueError("model must be 'infinite', 'closed_circle' or 'dual_porosity'")


def pwd_model(tD: float, CD: float = 0.0, skin: float = 0.0, model: str = "infinite", reD: float = 1000.0,
              omega: float = 0.1, lam: float = 1e-6) -> float:
    """Dimensionless wellbore pressure for a vertical well with storage and skin
    in one of three reservoir models (fixed-Talbot numerical inversion):

    - ``"infinite"``: homogeneous, infinite-acting.
    - ``"closed_circle"``: homogeneous, no-flow circular boundary at reD = re/rw.
    - ``"dual_porosity"``: Warren & Root (1963) pseudo-steady interporosity
      flow, storativity ratio ω and interporosity coefficient λ.

    Storage and skin are added in Laplace space (van Everdingen-Hurst):
    p̄wD = (s p̄D + S) / (s [1 + CD s (s p̄D + S)])

    Negative skin uses the effective-wellbore-radius form rwa = rw e^(-S)
    (tD is replaced by tD e^(2S), CD by CD e^(2S), reD by reD e^(S), λ by λ e^(-2S) and S by 0), which
    gives the same late-time answer and keeps early-time pressures physical.
    """
    if tD <= 0:
        return 0.0
    if skin < 0:
        f = math.exp(2.0 * skin)
        tD, CD, reD, lam, skin = tD * f, CD * f, reD * math.exp(skin), lam / f, 0.0

    def F(s):
        spd = _spd_reservoir(s, model, reD, omega, lam) + skin
        return spd / (s * (1.0 + CD * s * spd))

    return talbot(F, tD)


def model_pressure(t: list[float], q: float, mu: float, Bo: float, k: float, h: float, porosity: float,
                   ct: float, rw: float, skin: float = 0.0, C: float = 0.0, model: str = "infinite",
                   re: float | None = None, omega: float = 0.1, lam: float = 1e-6) -> list[float]:
    """Dimensional Δp(t) for :func:`pwd_model`, psi (constant-rate drawdown).

    Args:
        t: times, hours.
        q, mu, Bo, k, h, porosity, ct, rw: rate, fluid, rock and well data.
        skin: skin factor.
        C: wellbore storage, bbl/psi.
        model: ``"infinite"``, ``"closed_circle"`` or ``"dual_porosity"``.
        re: drainage radius for ``"closed_circle"``, ft.
        omega, lam: Warren-Root parameters for ``"dual_porosity"`` (ct is the total system compressibility).
    """
    cd = 0.8936 * C / (porosity * ct * h * rw * rw)
    fac = 141.2 * q * Bo * mu / (k * h)
    tdf = 0.0002637 * k / (porosity * mu * ct * rw * rw)
    reD = (re / rw) if re else 1000.0
    return [fac * pwd_model(tdf * x, cd, skin, model, reD, omega, lam) for x in np.asarray(t, float)]


def fit_model(t: list[float], dp: list[float], q: float, mu: float, Bo: float, h: float, porosity: float,
              ct: float, rw: float, model: str = "infinite", k0: float | None = None, skin0: float = 0.0,
              C0: float | None = None, re0: float | None = None, omega0: float = 0.1, lam0: float = 1e-6,
              fit_storage: bool = True) -> dict:
    """Non-linear regression of a well-test model to Δp(t) data.

    Fits k, skin and (optionally) C, plus re for ``"closed_circle"`` or ω and λ
    for ``"dual_porosity"``. Least squares on log Δp.

    Returns:
        dict with the fitted parameters, RMS of log10 residuals and the model curve.
    """
    t = np.asarray(t, float)
    dp = np.asarray(dp, float)
    m = (t > 0) & (dp > 0)
    t, dp = t[m], dp[m]
    if C0 is None:
        C0 = max(q * Bo * t[0] / (24.0 * dp[0]), 1e-5)
    if k0 is None:
        n3 = max(len(t) // 3, 2)
        mid = slice(len(t) // 3, len(t) // 3 + n3)
        slope = np.polyfit(np.log10(t[mid]), dp[mid], 1)[0]
        k0 = 162.6 * q * Bo * mu / (max(slope, 1e-6) * h)
    x0 = [math.log10(k0), skin0]
    lo, hi = [-3, -6], [5, 100]
    if fit_storage:
        x0.append(math.log10(C0)); lo.append(-6); hi.append(2)
    if model == "closed_circle":
        x0.append(math.log10(re0 or 1000.0)); lo.append(1.0); hi.append(5.0)
    if model == "dual_porosity":
        x0 += [math.log10(omega0), math.log10(lam0)]; lo += [-4, -10]; hi += [0, -2]

    def unpack(x):
        i = 2
        c = 10 ** x[i] if fit_storage else 0.0
        i += int(fit_storage)
        re = 10 ** x[i] if model == "closed_circle" else None
        om, la = (10 ** x[i], 10 ** x[i + 1]) if model == "dual_porosity" else (0.1, 1e-6)
        return 10 ** x[0], x[1], c, re, om, la

    def resid(x):
        k, s, c, re, om, la = unpack(x)
        mdl = np.asarray(model_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, s, c, model, re, om, la))
        return np.log10(np.maximum(mdl, 1e-9)) - np.log10(dp)

    sol = least_squares(resid, x0, bounds=(lo, hi))
    k, s, c, re, om, la = unpack(sol.x)
    out = {"model": model, "k_md": float(k), "skin": float(s), "C_bbl_psi": float(c),
           "rms_log10": float(np.sqrt(np.mean(sol.fun**2)))}
    if model == "closed_circle":
        out["re_ft"] = float(re)
    if model == "dual_porosity":
        out["omega"], out["lambda"] = float(om), float(la)
    out["dp_model"] = model_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, s, c, model, re, om, la)
    return out
