import math

import numpy as np
import pytest

from petrokit import production as pr


def test_single_phase_liquid_gradient_is_hydrostatic_plus_friction():
    g = pr.beggs_brill_gradient(3.0, 0.0, 62.4, 0.0, 1.0, 0.01, 70, 2.441)
    assert g["dpdz_elev_psi_ft"] == pytest.approx(62.4 / 144)
    assert g["dpdz_fric_psi_ft"] > 0


def test_flow_patterns():
    assert pr.beggs_brill_flow_pattern(0.1, 30.0, 2.441)["pattern"] == "distributed" or \
        pr.beggs_brill_flow_pattern(0.1, 30.0, 2.441)["pattern"] in {"intermittent", "transition"}
    assert pr.beggs_brill_flow_pattern(0.05, 0.2, 6.0)["pattern"] == "segregated"
    assert pr.beggs_brill_flow_pattern(10.0, 1.0, 2.441)["pattern"] == "distributed"


def test_holdup_bounds_and_gas_lightens_column():
    liquid = pr.beggs_brill_gradient(3, 0, 50, 5, 2, 0.015, 30, 2.441)
    two_phase = pr.beggs_brill_gradient(3, 5, 50, 5, 2, 0.015, 30, 2.441)
    assert 0.375 <= two_phase["holdup"] <= 1.0  # holdup >= no-slip fraction
    assert two_phase["dpdz_elev_psi_ft"] < liquid["dpdz_elev_psi_ft"]


def test_traverse_increases_with_depth_and_rate_effect():
    base = dict(p_wh=200, gor=800, api=35, gamma_g=0.75, T_wh=100, T_bh=200, depth=8000, d_in=2.441,
                water_cut=0.3)
    r = pr.tubing_pressure_traverse(q_oil=1000, **base)
    assert all(b > a for a, b in zip(r["p_psia"], r["p_psia"][1:]))
    # dead oil (no gas) gives a heavier column than gassy oil
    heavy = pr.tubing_pressure_traverse(q_oil=1000, **{**base, "gor": 1e-3})
    assert heavy["pwf_psia"] > r["pwf_psia"]


def test_nodal_operating_point_is_on_both_curves():
    n = pr.nodal_analysis(3000, 2.0, 200, 800, 35, 0.75, 100, 200, 8000, 2.441, pb=2400, water_cut=0.3)
    assert n["q_op_STB_d"] is not None
    assert pr.ipr_pwf(n["q_op_STB_d"], 3000, 2.0, 2400) == pytest.approx(n["pwf_op_psia"])
    vlp = pr.tubing_pressure_traverse(200, n["q_op_STB_d"], 800, 35, 0.75, 100, 200, 8000, 2.441,
                                      water_cut=0.3, n_steps=30)["pwf_psia"]
    assert vlp == pytest.approx(n["pwf_op_psia"], abs=5)


def test_ipr_pwf_inverts_composite():
    from petrokit.reservoir import composite_ipr

    for pwf in (2800, 2400, 1500, 300):
        q = composite_ipr(pwf, 3000, 2400, 2.0)
        assert pr.ipr_pwf(q, 3000, 2.0, 2400) == pytest.approx(pwf, abs=1e-6)


def test_choke_roundtrip_and_gilbert_value():
    p = pr.choke_wellhead_pressure(1000, 800, 32)
    # Gilbert original form 435 R^0.546 q / S^1.89 with R in Mscf/STB
    assert p == pytest.approx(435 * 0.8**0.546 * 1000 / 32**1.89, rel=3e-3)
    assert pr.choke_rate(p, 800, 32) == pytest.approx(1000)


def test_turner_vs_coleman():
    t = pr.critical_unloading_velocity(67, 0.5, 60, "turner")
    c = pr.critical_unloading_velocity(67, 0.5, 60, "coleman")
    assert t / c == pytest.approx(1.912 / 1.593)


@pytest.mark.parametrize("b", [0.0, 0.5, 1.0])
def test_arps_cumulative_is_integral_of_rate(b):
    t = np.linspace(0, 2000, 20001)
    q = np.asarray(pr.arps_rate(t, 1000, 0.002, b))
    num = np.trapezoid(q, t) if hasattr(np, "trapezoid") else np.trapz(q, t)
    assert pr.arps_cumulative(2000, 1000, 0.002, b) == pytest.approx(num, rel=1e-6)


def test_arps_fit_recovers_parameters():
    t = np.linspace(0, 1500, 40)
    q = np.asarray(pr.arps_rate(t, 850, 0.0025, 0.7))
    fit = pr.fit_arps(t, q)
    assert fit["qi"] == pytest.approx(850, rel=1e-4)
    assert fit["b"] == pytest.approx(0.7, rel=1e-3)


def test_eur_rate_at_limit():
    e = pr.arps_eur(1000, 0.002, 0.5, 50)
    assert pr.arps_rate(e["t_limit_days"], 1000, 0.002, 0.5) == pytest.approx(50)


def test_backpressure_and_lit_fits_recover_inputs():
    p = 3000.0
    pwf = np.array([2800, 2500, 2100, 1600])
    q = 0.01 * (p**2 - pwf**2) ** 0.8
    bp = pr.backpressure_fit(p, pwf, q)
    assert bp["n"] == pytest.approx(0.8) and bp["C"] == pytest.approx(0.01, rel=1e-6)
    a, b = 500.0, 0.2
    qq = np.array([500, 1000, 1500, 2000.0])
    pw = np.sqrt(p**2 - (a * qq + b * qq**2))
    lit = pr.lit_fit(p, pw, qq)
    assert lit["a"] == pytest.approx(a) and lit["b"] == pytest.approx(b)
    assert pr.lit_rate(p, pw[1], a, b) == pytest.approx(1000)
