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


# ---------------------------------------------------------------- v0.2: casing, surveys, rheology
@pytest.mark.parametrize("od,wall,grade,collapse,burst", [
    (9.625, 0.472, "N80", 4750, 6870),   # 9-5/8" 47 lb/ft
    (7.0, 0.362, "N80", 5410, 7240),     # 7" 26 lb/ft
    (13.375, 0.380, "J55", 1130, 2730),  # 13-3/8" 54.5 lb/ft
    (9.625, 0.545, "P110", 7950, 10900), # 9-5/8" 53.5 lb/ft
])
def test_casing_ratings_match_api_tables(od, wall, grade, collapse, burst):
    assert d.collapse_rating(od, wall, grade)["collapse_psi"] == pytest.approx(collapse, abs=10)
    assert d.burst_rating(od, wall, grade) == pytest.approx(burst, abs=10)


def test_collapse_regimes_progress_with_d_over_t():
    regimes = [d.collapse_rating(9.625, w, "N80")["regime"] for w in (1.2, 0.5, 0.35, 0.2)]
    assert regimes == ["yield", "plastic", "transition", "elastic"]


def test_minimum_curvature_constant_build_arc():
    import math
    md = [0, 1000] + [1000 + 10 * i for i in range(1, 301)]
    inc = [0, 0] + [min(0.3 * i, 90) for i in range(1, 301)]
    t = d.survey_trajectory(md, inc, [45] * len(md))
    R = 18000 / math.pi / 3  # 3°/100 ft
    assert t["tvd"][-1] - 1000 == pytest.approx(R, rel=1e-9)
    assert t["closure_ft"] == pytest.approx(R, rel=1e-9)
    assert t["closure_azimuth_deg"] == pytest.approx(45)
    assert max(t["dls_deg_100ft"]) == pytest.approx(3.0)


def test_build_hold_hits_target():
    import math
    p = d.build_hold_profile(2000, 2.0, 10000, 3000)
    th = math.radians(p["hold_inclination_deg"])
    hold = p["total_md_ft"] - p["eob_md_ft"]
    assert p["eob_departure_ft"] + hold * math.sin(th) == pytest.approx(3000, rel=1e-6)


def test_power_law_reduces_to_newtonian():
    pl = d.power_law_pipe_loss(50, 4.276, 9.0, 1.0, 30.0, 1000)
    nw = d.newtonian_pipe_loss(50, 4.276, 9.0, 30.0, 1000)
    assert pl["dp_psi"] == pytest.approx(nw["dp_psi"], rel=0.005)


def test_fann_rheology():
    f = d.fann_rheology(60, 40)
    assert f["PV_cp"] == 20 and f["YP_lbf_100ft2"] == 20
    assert f["n"] == pytest.approx(3.32 * math.log10(1.5))


def test_bit_optimisation_criteria():
    hhp = d.optimize_bit_hydraulics(4000, 400, 1500, 12, criterion="hhp")
    imp = d.optimize_bit_hydraulics(4000, 400, 1500, 12, criterion="impact")
    assert hhp["dp_parasitic_psi"] == pytest.approx(4000 / 2.75)
    assert imp["dp_parasitic_psi"] == pytest.approx(8000 / 3.75)
    assert imp["q_opt_gpm"] > hhp["q_opt_gpm"]


def test_cement_volume_components():
    v = d.cement_volume(12.25, 9.625, 8.681, 1000, shoe_track_ft=0, excess=0)
    assert v["total_bbl"] == pytest.approx((12.25**2 - 9.625**2) / 1029.4 * 1000)


def test_cost_per_foot():
    assert d.cost_per_foot(20000, 1000, 50, 5, 10, 1000) == pytest.approx(85.0)


# ---------------------------------------------------------------- Hedstrom / Hanks transition
@pytest.mark.parametrize("he,rec", [(0.0, 2100), (1e4, 3300), (1e5, 6900), (1e6, 15500)])
def test_hanks_critical_reynolds_matches_chart(he, rec):
    assert d.critical_reynolds_bingham(he) == pytest.approx(rec, rel=0.07)


def test_critical_reynolds_increases_with_hedstrom():
    vals = [d.critical_reynolds_bingham(h) for h in (1e2, 1e3, 1e4, 1e5, 1e6)]
    assert all(b > a for a, b in zip(vals, vals[1:]))


def test_yield_stress_delays_turbulence():
    # same flow: NRe above 2100, but a high-yield mud stays laminar per Hedstrom
    out = d.bingham_annulus_loss(400, 8.5, 4.5, 12, 20, 15, 9000)
    assert out["NRe"] > 2100 and out["regime"] == "laminar"
    assert out["NRe_critical"] > out["NRe"]
    # a much faster rate does become turbulent
    assert d.bingham_annulus_loss(800, 8.5, 4.5, 12, 20, 15, 9000)["regime"] == "turbulent"
