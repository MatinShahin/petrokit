import math

import pytest

from petrokit import Q_, drilling as d


def test_hydrostatic_and_emw_roundtrip():
    p = d.hydrostatic_pressure(12.0, 10000)
    assert p == pytest.approx(6240.0)
    assert d.equivalent_mud_weight(p, 10000) == pytest.approx(12.0)


def test_hydrostatic_metric_input():
    # 1.2 SG mud, 1000 m -> about 1706 psi
    p = d.hydrostatic_pressure(Q_(1.2, "g/cm**3"), Q_(1000, "m"))
    assert p == pytest.approx(0.052 * 1.2 * 8.3454 * 3280.84, rel=2e-3)


def test_barite_mass_balance():
    out = d.barite_to_weight_up(800, 10.0, 12.0)
    # mass and volume balance of the mixture
    final_mass = 800 * 10.0 + out["barite_bbl"] * 35.0
    assert final_mass / out["final_volume_bbl"] == pytest.approx(12.0)
    fixed = d.barite_to_weight_up(800, 10.0, 12.0, final_volume_fixed=True)
    assert fixed["final_volume_bbl"] == pytest.approx(800)
    start = 800 - fixed["discard_bbl"]
    assert (start * 10.0 + fixed["barite_bbl"] * 35.0) / 800 == pytest.approx(12.0)


def test_kill_mud_balances_formation():
    rho, sidpp, D = 10.0, 520.0, 10000
    pf = d.formation_pressure_from_kick(rho, sidpp, D)
    kmw = d.kill_mud_weight(rho, sidpp, D)
    assert d.hydrostatic_pressure(kmw, D) == pytest.approx(pf)


def test_kick_density_classification():
    k = d.kick_density(12.0, sicp=860, sidpp=600, kick_length=500)
    assert k["rho_kick_ppg"] == pytest.approx(12.0 - 260 / (0.052 * 500))
    assert k["likely_fluid"] == "gas"
    assert d.kick_density(12.0, 620, 600, 500)["likely_fluid"] == "salt water"


def test_buoyancy():
    assert d.buoyancy_factor(65.5) == pytest.approx(0.0)
    assert d.buoyancy_factor(10.0) == pytest.approx(0.8473, rel=1e-3)


def test_bingham_reduces_to_newtonian_with_zero_yield():
    b = d.bingham_pipe_loss(50, 4.276, 9.0, 30.0, 0.0, 1000)
    n = d.newtonian_pipe_loss(50, 4.276, 9.0, 30.0, 1000)
    assert b["regime"] == n["regime"] == "laminar"
    assert b["dp_psi"] == pytest.approx(n["dp_psi"])


def test_turbulent_flow_at_high_rate():
    assert d.bingham_pipe_loss(600, 3.826, 12, 20, 15, 1000)["regime"] == "turbulent"


def test_bit_hydraulics_consistency():
    out = d.bit_hydraulics(400, 12.0, [12, 12, 12], pump_pressure_psi=3000)
    at = 3 * math.pi / 4 * (12 / 32) ** 2
    assert out["At_in2"] == pytest.approx(at)
    assert out["HHP_bit"] == pytest.approx(out["dp_bit_psi"] * 400 / 1714)
    # inverse: area for that dp gives back the nozzle area
    assert d.nozzle_area_for_dp(400, 12.0, out["dp_bit_psi"]) == pytest.approx(at)


def test_ecd_above_static():
    assert d.ecd(12.0, 300, 10000) == pytest.approx(12.0 + 300 / 520)


def test_d_exponent_typical_range():
    assert 1.0 < d.d_exponent(50, 100, 30, 8.5) < 2.5


def test_eaton_normal_trend_gives_normal_pressure():
    out = d.eaton_pore_pressure(10000, observed=100, normal=100, normal_grad=0.465)
    assert out["gradient_psi_ft"] == pytest.approx(0.465)


def test_fracture_gradient_bounds():
    hw = d.fracture_gradient_hubbert_willis(0.465)
    assert hw["min_psi_ft"] < hw["max_psi_ft"] < 1.0
    e = d.fracture_gradient_eaton(0.465, 0.25)
    assert e["gradient_psi_ft"] == pytest.approx(hw["min_psi_ft"])  # ν = 0.25 ↔ 1/3 ratio
