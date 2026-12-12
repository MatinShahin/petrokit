"""Direct checks for every public function not exercised by name elsewhere.

Each assertion is an identity, a limiting case, a hand calculation or a
published value, so a regression in any function is caught on its own.
"""
import math

import numpy as np
import pytest

from petrokit import drilling as d
from petrokit import petrophysics as pp
from petrokit import production as pr
from petrokit import pvt
from petrokit import reservoir as r
from petrokit import well_test as wt


# ---------------------------------------------------------------- PVT
@pytest.mark.parametrize("pb_fn,bo_fn", [
    (pvt.bubble_point_glaso, pvt.oil_fvf_glaso),
    (pvt.bubble_point_petrosky_farshad, pvt.oil_fvf_petrosky_farshad),
    (pvt.bubble_point_al_marhoun, pvt.oil_fvf_al_marhoun),
    (pvt.bubble_point_vasquez_beggs, pvt.oil_fvf_vasquez_beggs),
])
def test_regional_correlations_trends(pb_fn, bo_fn):
    # pb rises with Rs and falls with API; Bo rises with Rs and temperature
    assert pb_fn(700, 0.75, 35, 200) > pb_fn(500, 0.75, 35, 200)
    assert pb_fn(600, 0.75, 45, 200) < pb_fn(600, 0.75, 25, 200)
    assert bo_fn(700, 0.75, 35, 200) > bo_fn(500, 0.75, 35, 200) > 1.0
    assert bo_fn(600, 0.75, 35, 250) > bo_fn(600, 0.75, 35, 150)


def test_gas_density_ideal_check():
    # air (γ = 1) at standard conditions, z = 1: ρ = p M / (R T) ≈ 0.0764 lbm/ft3
    assert pvt.gas_density(14.696, 60.0, 1.0, 1.0) == pytest.approx(0.0764, rel=5e-3)


def test_live_oil_viscosity_limits():
    assert pvt.live_oil_viscosity_beggs_robinson(2.0, 0.0) == pytest.approx(10.715 * 100**-0.515 * 2.0 ** (5.44 * 150**-0.338))
    assert pvt.live_oil_viscosity_beggs_robinson(2.0, 800) < pvt.live_oil_viscosity_beggs_robinson(2.0, 100)


def test_undersaturated_oil_relations():
    co = pvt.oil_compressibility_vasquez_beggs(4000, 600, 0.75, 35, 200)
    assert 5e-6 < co < 3e-5
    assert pvt.oil_fvf_undersaturated(2500, 2500, 1.35, 600, 0.75, 35, 200) == pytest.approx(1.35)
    assert pvt.oil_fvf_undersaturated(4000, 2500, 1.35, 600, 0.75, 35, 200) < 1.35
    assert pvt.undersaturated_oil_viscosity_vasquez_beggs(2500, 2500, 0.6) == pytest.approx(0.6)
    assert pvt.undersaturated_oil_viscosity_vasquez_beggs(4000, 2500, 0.6) > 0.6


def test_pseudocritical_standing_vs_sutton():
    s = pvt.pseudocritical_standing(0.7)
    su = pvt.pseudocritical_sutton(0.7)
    assert s["Tpc_R"] == pytest.approx(168 + 325 * 0.7 - 12.5 * 0.49)
    assert s["Tpc_R"] == pytest.approx(su["Tpc_R"], rel=0.05)
    c = pvt.pseudocritical_standing(0.7, condensate=True)
    assert c["Tpc_R"] == pytest.approx(187 + 330 * 0.7 - 71.5 * 0.49)
    assert c["Ppc_psia"] == pytest.approx(706 - 51.7 * 0.7 - 11.1 * 0.49)


def test_brine_density():
    assert pvt.water_density_from_salinity(0.0) == pytest.approx(62.368)
    assert pvt.water_density_from_salinity(10.0) > 66


# ---------------------------------------------------------------- reservoir
def test_aquifer_constant_and_dimensionless_time():
    assert r.aquifer_constant(0.2, 1e-5, 1000, 50) == pytest.approx(1.119 * 0.2 * 1e-5 * 1e6 * 50)
    assert r.aquifer_constant(0.2, 1e-5, 1000, 50, 180) == pytest.approx(r.aquifer_constant(0.2, 1e-5, 1000, 50) / 2)
    assert r.dimensionless_time(100, 200, 0.2, 0.5, 1e-5, 5000) == pytest.approx(0.006328 * 200 * 100 / (0.2 * 0.5 * 1e-5 * 2.5e7))


def test_corey_and_fractional_flow():
    kr = r.corey_relperm([0.2, 0.5, 0.8], swc=0.2, sor=0.2, krw_max=0.3, kro_max=0.8)
    assert kr["krw"] == pytest.approx([0.0, 0.3 * 0.25, 0.3]) and kr["kro"] == pytest.approx([0.8, 0.2, 0.0])
    assert r.fractional_flow(0.2, 0.5, 2.0, 0.2, 0.2) == 0.0
    assert r.fractional_flow(0.8, 0.5, 2.0, 0.2, 0.2) == pytest.approx(1.0)


def test_gas_recovery_factor():
    assert r.gas_recovery_factor_volumetric(0.005, 0.02) == pytest.approx(0.75)


def test_pressure_profile_matches_pointwise():
    args = (4000, 300, 1.5, 1.3, 60, 30, 0.15, 15e-6)
    prof = r.pressure_profile_line_source(*args, [1.0, 50.0, 500.0], 10.0)
    for rr, p in zip([1.0, 50.0, 500.0], prof):
        assert p == pytest.approx(r.pressure_line_source(*args, r=rr, t=10.0))


def test_pi_ri_skin_helpers():
    assert r.productivity_index(500, 3000, 2000) == pytest.approx(0.5)
    assert r.radius_of_investigation(100, 24, 0.2, 1.0, 1e-5) == pytest.approx(0.0325 * math.sqrt(100 * 24 / (0.2 * 1e-5)))
    assert r.skin_pressure_drop(500, 1.0, 1.2, 50, 40, 5) == pytest.approx(141.2 * 500 * 1.2 * 5 / 2000)


# ---------------------------------------------------------------- production
def test_backpressure_rate_and_radial_gas():
    assert pr.backpressure_rate(3000, 3000, 0.01, 0.8) == 0.0
    q = pr.gas_rate_radial_pss(10, 50, 3000, 2000, 200, 0.02, 0.9, 1490, 0.3)
    assert q == pytest.approx(10 * 50 * (3000**2 - 2000**2) / (1422 * 659.67 * 0.02 * 0.9 * (math.log(1490 / 0.3) - 0.75)))
    assert pr.gas_rate_radial_pss(10, 50, 3000, 2000, 200, 0.02, 0.9, 1490, 0.3, D=1e-4) < q


def test_critical_gas_rate_formula():
    area = math.pi / 4 * (2.441 / 12) ** 2
    assert pr.critical_gas_rate(500, 100, 0.9, 2.441, 10) == pytest.approx(3.06 * 500 * 10 * area / (559.67 * 0.9))


def test_gas_column_pressure():
    assert pr.gas_column_pressure(1000, 0, 0.65, 150) == pytest.approx(1000)
    p = pr.gas_column_pressure(1000, 8000, 0.65, 150)
    assert 1150 < p < 1300  # ≈ 2-3 psi per 100 ft at this pressure


def test_hazen_williams_scaling():
    f1 = pr.hazen_williams_friction(1000, 2.992)
    assert pr.hazen_williams_friction(2000, 2.992) == pytest.approx(f1 * 2**1.852)
    assert pr.hazen_williams_friction(1000, 2.441) > f1


def test_ipr_curve_end_points():
    c = pr.ipr_curve(3000, 2.0)
    assert c["q"][0] == pytest.approx(0, abs=1e-9) and c["q"][-1] == pytest.approx(2.0 * 3000 / 1.8)
    c2 = pr.ipr_curve(3000, 2.0, pb=2000)
    assert c2["q"][-1] == pytest.approx(2.0 * 1000 + 2.0 * 2000 / 1.8)


def test_nominal_decline_conversion():
    di = pr.nominal_decline_from_effective(0.3)
    assert math.exp(-di * 365.25) == pytest.approx(0.7)
    dh = pr.nominal_decline_from_effective(0.3, b=0.5)
    assert pr.arps_rate(365.25, 1.0, dh, 0.5) == pytest.approx(0.7)


# ---------------------------------------------------------------- drilling
def test_geometry_helpers():
    assert d.annular_capacity(8.5, 5.0) == pytest.approx((72.25 - 25) / 1029.4)
    assert d.kick_length_from_volume(20, 0.05) == pytest.approx(400)
    assert d.pipe_velocity(400, 4.0) == pytest.approx(400 / (2.448 * 16))
    assert d.annular_velocity(400, 8.5, 5.0) == pytest.approx(400 / (2.448 * 47.25))
    assert d.nozzle_area([32]) == pytest.approx(math.pi / 4)


def test_bingham_annulus_laminar_formula():
    out = d.bingham_annulus_loss(200, 8.5, 5.0, 10, 20, 10, 1000)
    v = 200 / (2.448 * 47.25)
    assert out["regime"] == "laminar"
    assert out["dp_dL_psi_ft"] == pytest.approx(20 * v / (1000 * 3.5**2) + 10 / (200 * 3.5))


def test_power_law_annulus_newtonian_limit():
    # laminar case (at 200 gpm both are just turbulent and use different friction factors)
    pl = d.power_law_annulus_loss(100, 8.5, 5.0, 10, 1.0, 20.0, 1000)
    bg = d.bingham_annulus_loss(100, 8.5, 5.0, 10, 20, 0.0, 1000)
    assert pl["regime"] == bg["regime"] == "laminar"
    assert pl["dp_psi"] == pytest.approx(bg["dp_psi"], rel=0.005)


def test_casing_helpers():
    assert d.body_yield_strength(9.625, 0.472, "N80") == pytest.approx(math.pi / 4 * (9.625**2 - 8.681**2) * 80000)
    assert d.biaxial_collapse_factor(0, 80000) == pytest.approx(1.0)
    assert d.biaxial_collapse_factor(20000, 80000) < 1.0
    chk = d.casing_design_check(9.625, 0.472, "N80", 3900, 5600, 480000)
    assert chk["collapse_ok"] and chk["burst_ok"] and chk["tension_ok"]
    assert not d.casing_design_check(9.625, 0.472, "N80", 4500, 5600, 480000)["collapse_ok"]


def test_pore_pressure_helpers():
    assert d.corrected_d_exponent(1.5, 9.0, 12.0) == pytest.approx(1.125)
    mk = d.matthews_kelly_fracture_gradient(0.465, 0.5)
    assert mk["gradient_psi_ft"] == pytest.approx(0.5 * (1 - 0.465) + 0.465)


def test_operations_helpers():
    assert d.displacement_volume(8.681, 1000) == pytest.approx(8.681**2 / 1029.4 * 1000)
    assert d.trip_time_estimate(9300) == pytest.approx(2 * 100 * 2 / 60)


# ---------------------------------------------------------------- well testing
def test_well_test_helpers():
    assert wt.end_of_storage_time(0.01, 50, 40, 1.0) == pytest.approx(200000 * 0.01 / 2000)
    L = wt.fault_distance_from_slope_change(25, 50, 0.15, 1.0, 1e-5)
    assert L == pytest.approx(math.sqrt(0.000148 * 25 * 50 / (0.15 * 1e-5)))
    q = wt.gas_rate_pseudo_pressure(10, 50, 8e8, 4e8, 200, 1490, 0.3)
    assert q == pytest.approx(10 * 50 * 4e8 / (1422 * 659.67 * (math.log(1490 / 0.3) - 0.75)))


def test_mdh_on_long_producing_time():
    """MDH is exact in the limit tp >> Δt."""
    res = dict(mu=0.8, Bo=1.25, k=35.0, h=40.0, porosity=0.16, ct=12e-6, rw=0.35)
    tp = 1e6
    dt = np.geomspace(0.05, 50, 50)
    pwf = wt.superposition_pwf(tp, [600], [0], pi=4500, skin=4, **res)
    pws = [wt.superposition_pwf(tp + x, [600, 0], [0, tp], pi=4500, skin=4, **res) for x in dt]
    out = wt.mdh_analysis(dt, pws, pwf, 600, mu=0.8, Bo=1.25, h=40, porosity=0.16, ct=12e-6, rw=0.35)
    assert out["k_md"] == pytest.approx(35, rel=0.01) and out["skin"] == pytest.approx(4, abs=0.1)


# ---------------------------------------------------------------- petrophysics
def test_petrophysics_helpers():
    assert pp.bulk_volume_water(0.2, 0.5) == pytest.approx(0.1)
    assert pp.effective_porosity(0.25, 0.3, 0.1) == pytest.approx(0.22)
    assert pp.effective_porosity(0.02, 1.0, 0.1) == 0.0
    assert pp.formation_temperature(10000, 70, 1.5) == pytest.approx(220)
    assert pp.gamma_ray_index([30, 70, 110], 30, 110) == pytest.approx([0, 0.5, 1])
    assert pp.porosity_neutron_density(0.3, 0.2) == pytest.approx(0.25)
    assert pp.porosity_neutron_density(0.3, 0.2, gas=True) == pytest.approx(math.sqrt(0.065))


def test_rw_from_sp():
    # SSP = 0 means Rw = Rmf_e
    assert pp.rw_from_sp(0.0, 0.5, 150) == pytest.approx(0.425)
    # more negative SP -> saltier (lower Rw) formation water
    assert pp.rw_from_sp(-80, 0.5, 150) < pp.rw_from_sp(-40, 0.5, 150) < 0.425


# ---------------------------------------------------------------- edge cases found in review
def test_ipr_returns_zero_above_reservoir_pressure():
    assert r.vogel_ipr(3500, 3000, 1000) == 0.0
    assert r.composite_ipr(3500, 3000, 2000, 1.0) == 0.0


@pytest.mark.parametrize("call", [
    lambda: d.newtonian_pipe_loss(0, 4, 10, 20, 1000),
    lambda: d.bingham_pipe_loss(0, 4, 10, 20, 10, 1000),
    lambda: d.bingham_annulus_loss(0, 8.5, 5, 10, 20, 10, 1000),
    lambda: d.power_law_pipe_loss(0, 4, 10, 0.6, 400, 1000),
    lambda: d.power_law_annulus_loss(0, 8.5, 5, 10, 0.6, 400, 1000),
])
def test_zero_flow_gives_zero_loss(call):
    out = call()
    assert out["dp_psi"] == 0.0 and out["regime"] == "no flow"


def test_surge_swab_static_pipe():
    s = d.surge_swab_pressure(0, 8.5, 5, 4.276, 12, 20, 15, 9000, 9000)
    assert s["pressure_psi"] == 0 and s["surge_emw_ppg"] == 12


def test_esp_rate_above_aof_reason():
    e = pr.esp_design(10000, 1500, 3.0, 6000, 7000, 150, 1.05, 2.992, 25, 0.25)
    assert not e["feasible"] and "open flow" in e["reason"]


# ---------------------------------------------------------------- branches found by coverage in the final review
def test_radius_of_curvature_exact_on_constant_build_arc():
    import math as _m
    md = [0, 1000] + [1000 + 10 * i for i in range(1, 301)]
    inc = [0, 0] + [min(0.3 * i, 90) for i in range(1, 301)]
    R = 18000 / _m.pi / 3
    roc = d.survey_trajectory(md, inc, [45] * len(md), method="radius_of_curvature")
    assert roc["tvd"][-1] - 1000 == pytest.approx(R, rel=1e-9)
    assert roc["closure_ft"] == pytest.approx(R, rel=1e-9)
    bt = d.survey_trajectory(md, inc, [45] * len(md), method="balanced_tangential")
    assert bt["closure_ft"] == pytest.approx(R, rel=1e-4)  # small chords: nearly exact
    # pure turn at constant inclination: radius of curvature is exact for the helix
    turn = d.survey_trajectory([0, 100, 200], [30, 30, 30], [0, 10, 20], method="radius_of_curvature")
    s30, dA = _m.sin(_m.radians(30)), _m.radians(20)
    assert turn["north"][-1] == pytest.approx(s30 * 200 / dA * _m.sin(dA), rel=1e-9)
    assert turn["east"][-1] == pytest.approx(s30 * 200 / dA * (1 - _m.cos(dA)), rel=1e-9)
    mc = d.survey_trajectory([0, 100, 200], [30, 30, 30], [0, 10, 20])
    assert mc["north"][-1] == pytest.approx(turn["north"][-1], rel=0.005)  # arc vs helix: close, not identical
    with pytest.raises(ValueError):
        d.survey_trajectory([0, 100], [0, 10], [0, 0], method="tangential")


def test_eaton_resistivity_and_dexp_branches():
    r = d.eaton_pore_pressure(10000, observed=0.8, normal=1.6, method="resistivity")
    assert r["gradient_psi_ft"] == pytest.approx(1.0 - (1.0 - 0.465) * 0.5**1.2)
    x = d.eaton_pore_pressure(10000, observed=1.2, normal=1.5, method="dexp", exponent=1.5)
    assert x["gradient_psi_ft"] == pytest.approx(1.0 - (1.0 - 0.465) * 0.8**1.5)
    with pytest.raises(ValueError):
        d.eaton_pore_pressure(10000, 1, 1, method="density")


def test_power_law_turbulent_branch():
    out = d.power_law_pipe_loss(800, 3.826, 12, 0.6, 200, 1000)
    assert out["regime"] == "turbulent" and out["dp_psi"] > 0
    lam = d.power_law_pipe_loss(50, 3.826, 12, 0.6, 200, 1000)
    assert lam["regime"] == "laminar"
    ann = d.power_law_annulus_loss(900, 8.5, 6.5, 12, 0.6, 200, 1000)
    assert ann["regime"] == "turbulent"
    with pytest.raises(ValueError):
        d.optimize_bit_hydraulics(4000, 400, 1500, 12, criterion="max_rop")


def test_swof_let_and_invalid_model():
    t = r.swof_table(0.2, 0.25, model="let", let_params={"Lw": 2.5, "Ew": 2.0, "Tw": 1.5}, n_rows=8)
    assert t["krw"][0] == 0 and t["krw"][-1] == 1.0 and t["krow"][-1] == 0
    assert all(b >= a for a, b in zip(t["krw"], t["krw"][1:]))
    with pytest.raises(ValueError):
        r.swof_table(0.2, 0.25, model="brooks")
