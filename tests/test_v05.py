"""Tests for v0.5: rate transient analysis and economics."""
import math

import numpy as np
import pytest

from petrokit import economics as ec
from petrokit import rta

N_TRUE, CT, B_PSS, PI = 2e6, 1.5e-5, 1.0, 4000.0


def _pss_well():
    """Boundary-dominated oil well with declining pwf, built from the material
    balance p̄ = pi - Np/(N ct) and p̄ - pwf = q b_pss (Crank-Nicolson steps)."""
    t = np.linspace(0, 1000, 201)
    pwf = 1500 + 300 * np.exp(-t / 300)
    q = np.zeros_like(t)
    Np = np.zeros_like(t)
    q[0] = (PI - pwf[0]) / B_PSS
    for i in range(1, len(t)):
        dt = t[i] - t[i - 1]
        q[i] = (PI - (Np[i - 1] + 0.5 * q[i - 1] * dt) / (N_TRUE * CT) - pwf[i]) / (B_PSS + 0.5 * dt / (N_TRUE * CT))
        Np[i] = Np[i - 1] + 0.5 * (q[i - 1] + q[i]) * dt
    return t[1:], q[1:], pwf[1:], Np[1:]


# ---------------------------------------------------------------- RTA
def test_cumulative_and_material_balance_time():
    t = [0, 10, 20]
    q = [100, 100, 100]
    np_ = rta.cumulative_production(t, q)
    assert np_ == pytest.approx([0, 1000, 2000])
    assert rta.material_balance_time([100, 50], [1000, 1500]) == pytest.approx([10, 30])
    assert rta.material_balance_time([0], [100]) == [None]


def test_flowing_material_balance_recovers_ooip_and_pi():
    t, q, pwf, Np = _pss_well()
    f = rta.flowing_material_balance(q, pwf, Np, PI, CT)
    assert f["N_STB"] == pytest.approx(N_TRUE, rel=1e-6)
    assert f["b_pss_psi_per_STB_d"] == pytest.approx(B_PSS, rel=1e-6)
    assert f["r2"] == pytest.approx(1.0)


def test_blasingame_normalised_rate_and_integral_follow_pss_solution():
    t, q, pwf, Np = _pss_well()
    bl = rta.blasingame_variables(t, q, pwf, PI, Np)
    tc = np.array(bl["tc"])
    a = N_TRUE * CT
    assert np.allclose(bl["q_over_dp"], 1 / (B_PSS + tc / a), rtol=1e-6)
    late = slice(len(tc) // 2, None)
    exact_int = a / tc * np.log(1 + tc / (a * B_PSS))
    assert np.allclose(np.array(bl["q_over_dp_integral"])[late], exact_int[late], rtol=0.01)
    der = np.array([np.nan if v is None else v for v in bl["q_over_dp_integral_derivative"]])
    exact_der = -(-a / tc * np.log(1 + tc / (a * B_PSS)) + 1 / (B_PSS * (1 + tc / (a * B_PSS))))
    ok = np.isfinite(der) & (np.arange(len(der)) > len(der) // 2)
    assert np.allclose(der[ok], exact_der[ok], rtol=0.03)


def test_npi_unit_slope_in_boundary_dominated_flow():
    t, q, pwf, Np = _pss_well()
    n = rta.npi_variables(t, q, pwf, PI, Np, smoothing=0.05)
    tc = np.array(n["tc"])
    assert np.allclose(n["dp_over_q"], B_PSS + tc / (N_TRUE * CT), rtol=1e-6)
    # NPI = b + tc/(2 N ct) for this linear Δp/q; derivative = tc/(2 N ct)
    late = slice(len(tc) // 2, -1)
    assert np.allclose(np.array(n["npi"])[late], B_PSS + tc[late] / (2 * N_TRUE * CT), rtol=0.01)
    # a 0.05-cycle window biases d/dln(tc) of a linear trend by sinh(h)/h - 1 ≈ 0.2 %
    assert np.allclose(np.array(n["npi_derivative"], dtype=float)[late], tc[late] / (2 * N_TRUE * CT), rtol=0.01)


def test_linear_flow_recovers_xf_sqrt_k():
    th = np.geomspace(1, 2000, 40)
    kw = dict(Bo=1.2, mu=0.5, h=100, porosity=0.08, ct=1e-5)
    dp = [rta.linear_flow_pressure(x, 200, k=0.001, xf=300, **kw) for x in th]
    out = rta.linear_flow_analysis(th, dp, [200] * 40, **kw)
    assert out["xf_sqrt_k_ft_md05"] == pytest.approx(300 * math.sqrt(0.001))
    assert out["r2"] == pytest.approx(1.0)


# ---------------------------------------------------------------- economics
CF = [-1000, 300, 400, 500, 200]


def test_npv_hand_calculation():
    assert ec.npv(CF, 0.10) == pytest.approx(-1000 + 300 / 1.1 + 400 / 1.21 + 500 / 1.331 + 200 / 1.4641)
    assert ec.npv(CF, 0.0) == pytest.approx(sum(CF))


def test_monthly_discounting_and_mid_period():
    df = ec.discount_factors(13, 0.10, 12)
    assert df[12] == pytest.approx(1 / 1.1)
    mid = ec.discount_factors(3, 0.10, 12, mid_period=True)
    assert mid[0] == 1.0 and mid[1] == pytest.approx(1.1 ** (-0.5 / 12))


def test_irr_zero_npv_and_edge_cases():
    r = ec.irr(CF)
    assert ec.npv(CF, r) == pytest.approx(0, abs=1e-6)
    assert ec.irr([100, 100]) is None
    monthly = [-1000] + [100] * 12
    rm = ec.irr(monthly, 12)
    assert ec.npv(monthly, rm, 12) == pytest.approx(0, abs=1e-6)


def test_payout_and_profitability_index():
    assert ec.payout_period(CF) == pytest.approx(2.6)
    assert ec.payout_period([-100, 10, 10]) is None
    assert ec.payout_period([50, 10]) == 0.0
    assert ec.profitability_index(CF, 0.10) == pytest.approx(1 + ec.npv(CF, 0.10) / 1000)


def test_arps_monthly_volumes_sum_to_cumulative():
    from petrokit.production import arps_cumulative

    v = ec.monthly_volumes_from_arps(800, 1.2, 1.1, 120)
    assert sum(v) == pytest.approx(arps_cumulative(3652.5, 800, 1.2 / 365.25, 1.1))
    assert all(b < a for a, b in zip(v, v[1:]))


def test_well_cashflow_accounting():
    oil = [3000.0] * 12
    w = ec.well_cashflow(oil, oil_price=60, working_interest=1.0, net_revenue_interest=0.8, severance_tax_oil=0.05,
                         fixed_opex_per_month=10000, variable_opex_per_boe=5, water_disposal_per_bbl=0,
                         capex=1e6, discount_rate=0.0)
    month = 3000 * 60 * 0.8 * (1 - 0.05) - (10000 + 5 * 3000)
    assert w["net_cash_flow"][1] == pytest.approx(month)
    assert w["net_cash_flow"][0] == -1e6
    assert w["summary"]["NPV"] == pytest.approx(-1e6 + 12 * month)
    assert w["summary"]["payout_months"] == pytest.approx(1e6 / month)


def test_economic_limit_truncates_uneconomic_tail():
    oil = np.linspace(3000, 50, 60)
    w = ec.well_cashflow(oil, capex=0, fixed_opex_per_month=20000)
    life = w["summary"]["economic_life_months"]
    assert 0 < life < 60
    assert all(v == 0 for v in w["net_cash_flow"][life + 1:])
    full = ec.well_cashflow(oil, capex=0, fixed_opex_per_month=20000, economic_limit=False)
    assert w["summary"]["NPV"] > full["summary"]["NPV"]


def test_working_interest_scales_net_cash():
    oil = ec.monthly_volumes_from_arps(500, 1.0, 1.0, 120)
    full = ec.well_cashflow(oil, working_interest=1.0, net_revenue_interest=0.8)
    half = ec.well_cashflow(oil, working_interest=0.5, net_revenue_interest=0.4)
    assert half["summary"]["NPV"] == pytest.approx(0.5 * full["summary"]["NPV"], rel=1e-9)


def test_breakeven_price_gives_zero_npv():
    oil = ec.monthly_volumes_from_arps(800, 1.2, 1.1, 240)
    p = ec.breakeven_oil_price(oil, options={"capex": 8e6})
    assert ec.well_cashflow(oil, oil_price=p, capex=8e6)["summary"]["NPV"] == pytest.approx(0, abs=2000)
    assert ec.breakeven_oil_price([1.0] * 3, options={"capex": 1e9}) is None


def test_tornado_ordering_and_base():
    oil = ec.monthly_volumes_from_arps(800, 1.2, 1.1, 240)
    t = ec.cashflow_tornado(oil, change=0.2)
    swings = [b["swing"] for b in t["bars"]]
    assert swings == sorted(swings, reverse=True)
    assert t["base_NPV"] == pytest.approx(ec.well_cashflow(oil)["summary"]["NPV"])
    capex_bar = next(b for b in t["bars"] if b["variable"] == "capex")
    assert capex_bar["swing"] == pytest.approx(2 * 0.2 * 8e6 * 1.0, rel=1e-9)  # capex is undiscounted at t=0
    with pytest.raises(ValueError):
        ec.cashflow_tornado(oil, variables=["not_a_field"])
