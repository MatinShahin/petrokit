"""Tests for the v0.4 additions."""
import math

import numpy as np
import pytest

from petrokit import drilling as d
from petrokit import petrophysics as pp
from petrokit import production as pr
from petrokit import pvt
from petrokit import reservoir as r
from petrokit import well_test as wt

WELL = dict(p_wh=250, gor=700, api=35, gamma_g=0.75, T_wh=110, T_bh=210, depth=8500, d_in=2.441, water_cut=0.25)


# ---------------------------------------------------------------- production
def test_hagedorn_brown_single_phase_matches_beggs_brill():
    hb = pr.hagedorn_brown_gradient(3, 0, 62.4, 0, 1, 0.01, 70, 2.441)
    bb = pr.beggs_brill_gradient(3, 0, 62.4, 0, 1, 0.01, 70, 2.441)
    assert hb["dpdz_total_psi_ft"] == pytest.approx(bb["dpdz_total_psi_ft"])


def test_hagedorn_brown_bubble_flow_and_holdup_bounds():
    g = pr.hagedorn_brown_gradient(5, 0.5, 55, 4, 2, 0.015, 30, 2.441, 2000)
    assert g["regime"].startswith("bubble")
    g2 = pr.hagedorn_brown_gradient(2, 10, 55, 4, 2, 0.015, 30, 2.441, 1000)
    assert 2 / 12 <= g2["holdup"] <= 1


def test_hagedorn_brown_traverse_close_to_beggs_brill():
    for q in (1200, 3000):
        bb = pr.tubing_pressure_traverse(q_oil=q, **WELL)["pwf_psia"]
        hb = pr.tubing_pressure_traverse(q_oil=q, method="hagedorn_brown", **WELL)["pwf_psia"]
        assert hb == pytest.approx(bb, rel=0.2)


def test_traverse_rejects_unknown_method():
    with pytest.raises(ValueError):
        pr.tubing_pressure_traverse(q_oil=500, method="duns_ros", **WELL)


def test_jones_blount_glaze_roundtrip():
    C, D = 0.5, 0.0004
    pwf = np.array([2800, 2500, 2100])
    q = [pr.jones_blount_glaze_rate(x, 3000, C, D) for x in pwf]
    fit = pr.jones_blount_glaze_fit(3000, pwf, q)
    assert fit["C"] == pytest.approx(C) and fit["D"] == pytest.approx(D)
    assert pr.jones_blount_glaze_rate(0, 3000, C, D) == pytest.approx(fit["AOF"])


def test_gas_lift_valves_descend_to_injection_depth():
    v = pr.gas_lift_valve_spacing(1100, 150, 0.465, 0.12, 6000)
    z = v["valve_depths_ft"]
    assert v["reaches_injection_depth"] and z[-1] == pytest.approx(6000)
    assert all(b > a for a, b in zip(z, z[1:]))
    # spacing shrinks with depth (classic design)
    gaps = np.diff(z[:-1])
    assert all(b <= a + 1e-6 for a, b in zip(gaps, gaps[1:]))
    # first valve: casing gas column balances kill fluid + wellhead pressure
    assert v["casing_pressures_psia"][0] == pytest.approx(150 + 0.465 * z[0], abs=1.0)


def test_wet_gas_gravity_above_separator_gas():
    w = pvt.wet_gas_gravity(0.65, 20000, 50)
    assert 0.65 < w < 1.0
    assert pvt.wet_gas_gravity(0.65, 1e9, 50) == pytest.approx(0.65, rel=1e-3)


# ---------------------------------------------------------------- reservoir
def test_stiles_end_points():
    s = r.stiles_waterflood([320, 150, 85, 40, 18, 7], [8, 12, 10, 15, 9, 6], 2.0, 0.25, 0.25)
    assert s["vertical_coverage"][-1] == pytest.approx(1.0)
    assert s["water_cut"][-1] == pytest.approx(1.0)
    assert s["recovery_factor_OOIP"][-1] == pytest.approx((1 - 0.25 - 0.25) / (1 - 0.25))
    assert all(b > a for a, b in zip(s["water_cut"], s["water_cut"][1:]))


def test_stiles_homogeneous_layers_full_coverage_at_first_breakthrough():
    s = r.stiles_waterflood([100, 100, 100], [10, 10, 10], 1.5, 0.2, 0.3)
    assert s["vertical_coverage"][0] == pytest.approx(1.0)


def test_muskat_depletion_physics():
    pb = pvt.bubble_point_standing(650, 0.75, 35, 200)
    m = r.muskat_depletion(pb, 500, 200, 35, 0.75, 650, 0.25, n_steps=30)
    assert m["Np_over_N"][0] == pytest.approx(0.0, abs=1e-9)
    assert all(b >= a for a, b in zip(m["Np_over_N"], m["Np_over_N"][1:]))
    assert 0.05 < m["Np_over_N"][-1] < 0.35  # typical solution-gas-drive recovery
    assert m["GOR_scf_STB"][0] == pytest.approx(650, rel=0.01)
    assert max(m["GOR_scf_STB"]) > 3 * 650  # GOR rises once gas becomes mobile


# ---------------------------------------------------------------- well testing
def test_closed_circle_pseudo_steady_state():
    reD, tD = 500.0, 5e6
    assert wt.pwd_model(tD, 0, 0, "closed_circle", reD) == pytest.approx(2 * tD / reD**2 + math.log(reD) - 0.75,
                                                                          rel=1e-4)


def test_dual_porosity_limits():
    # omega = 1 -> homogeneous
    assert wt.pwd_model(1e4, 0, 0, "dual_porosity", omega=1.0, lam=1e-5) == pytest.approx(wt.pwd_model(1e4), rel=1e-6)
    # early (fissure-only) and late (total system) semilog lines are parallel, offset by ln(1/ω)/2
    om, la = 0.05, 1e-7
    early = wt.pwd_model(1e3, 0, 0, "dual_porosity", omega=om, lam=la)
    homog_fissure = 0.5 * (math.log(1e3 / om) + 0.80907)
    assert early == pytest.approx(homog_fissure, rel=0.01)
    late = wt.pwd_model(1e11, 0, 0, "dual_porosity", omega=om, lam=la)
    assert late == pytest.approx(0.5 * (math.log(1e11) + 0.80907), rel=0.01)


def test_pwd_model_matches_v03_storage_skin():
    assert wt.pwd_model(500, 100, 2) == pytest.approx(wt.pwd_wbs_skin(500, 100, 2), rel=1e-9)


@pytest.mark.parametrize("model,truth,extra", [
    ("closed_circle", {"re_ft": 1500}, {"re0": 800}),
    ("dual_porosity", {"omega": 0.05, "lambda": 1e-6}, {}),
])
def test_fit_model_recovers_parameters(model, truth, extra):
    kw = dict(q=500, mu=1.0, Bo=1.2, h=50, porosity=0.15, ct=1e-5, rw=0.3)
    t = np.geomspace(0.01, 2000, 60)
    gen = dict(k=30, skin=2, C=0.01, model=model)
    if model == "closed_circle":
        gen["re"] = 1500
    else:
        gen.update(omega=0.05, lam=1e-6)
    dp = wt.model_pressure(t, **gen, **kw)
    f = wt.fit_model(t, dp, model=model, **extra, **kw)
    assert f["k_md"] == pytest.approx(30, rel=1e-3)
    assert f["skin"] == pytest.approx(2, abs=0.01)
    for key, val in truth.items():
        assert f[key] == pytest.approx(val, rel=1e-2)


# ---------------------------------------------------------------- drilling
def test_cuttings_transport_ratio_falls_with_lower_velocity():
    f = d.fann_rheology(60, 40)
    fast = d.cuttings_slip_velocity(400, 8.5, 5, 10, f["n"], f["K_eqcp"])
    slow = d.cuttings_slip_velocity(250, 12.25, 5, 10, f["n"], f["K_eqcp"])
    assert 0 < slow["transport_ratio"] < fast["transport_ratio"] < 1
    assert fast["cuttings_velocity_ft_s"] == pytest.approx(fast["annular_velocity_ft_s"] - fast["slip_velocity_ft_s"])


def test_bourgoyne_young_fit_recovers_coefficients():
    a = [3.5, 1e-4, 5e-5, 3e-5, 0.8, 0.5, 0.4, 0.3]
    rng = np.random.default_rng(0)
    n = 40
    D = rng.uniform(5000, 12000, n)
    gp = rng.uniform(9, 13, n)
    ecd = gp + rng.uniform(0.3, 1.5, n)
    w = rng.uniform(1, 3.5, n)
    N = rng.uniform(60, 180, n)
    h = rng.uniform(0, 0.8, n)
    x8 = rng.uniform(0.5, 1.5, n)
    rop = [d.bourgoyne_young_rop(a, *row) for row in zip(D, gp, ecd, w, N, h, x8)]
    fit = d.fit_bourgoyne_young(rop, D, gp, ecd, w, N, h, x8)
    assert np.allclose(fit["a"], a, rtol=1e-6, atol=1e-10)


def test_triaxial_lame_identities():
    t = d.triaxial_stress(9.625, 0.472, 5000, 0, 0, 80000)
    assert t["inner"]["radial_psi"] == pytest.approx(-5000)
    assert t["outer"]["radial_psi"] == pytest.approx(0, abs=1e-6)
    # hydrostatic loading (pi = pe) gives equal radial and hoop stress = -p
    h = d.triaxial_stress(9.625, 0.472, 3000, 3000, 0, 80000)
    assert h["inner"]["hoop_psi"] == pytest.approx(-3000) and h["outer"]["radial_psi"] == pytest.approx(-3000)
    # pure tension: VME = axial stress
    area = math.pi / 4 * (9.625**2 - (9.625 - 2 * 0.472) ** 2)
    ten = d.triaxial_stress(9.625, 0.472, 0, 0, 500000, 80000)
    assert ten["inner"]["vme_psi"] == pytest.approx(500000 / area)


# ---------------------------------------------------------------- petrophysics
def test_dual_water_reduces_to_archie():
    assert pp.dual_water_sw(20, 0.2, 0.05, 0.2, 0.0) == pytest.approx(pp.archie_sw(20, 0.2, 0.05), rel=1e-6)
    assert pp.dual_water_sw(20, 0.25, 0.05, 0.2, 0.2) >= 0.2


def test_depth_match_finds_shift():
    z = np.arange(0, 500, 0.5)
    gr = np.sin(z / 7) + np.sin(z / 23)
    res = pp.depth_match(z, gr, z, np.interp(z - 3.5, z, gr))
    assert res["shift_ft"] == pytest.approx(-3.5)
    assert res["correlation"] > 0.999


# ---------------------------------------------------------------- Hagedorn-Brown in deviated wells
def test_hagedorn_brown_inclination_projects_hydrostatic_term():
    v = pr.hagedorn_brown_gradient(3, 5, 50, 5, 2, 0.015, 30, 2.441, 1500)
    d30 = pr.hagedorn_brown_gradient(3, 5, 50, 5, 2, 0.015, 30, 2.441, 1500, angle_deg=30)
    assert d30["dpdz_elev_psi_ft"] == pytest.approx(0.5 * v["dpdz_elev_psi_ft"])
    assert d30["dpdz_fric_psi_ft"] == pytest.approx(v["dpdz_fric_psi_ft"])
    assert pr.hagedorn_brown_gradient(3, 5, 50, 5, 2, 0.015, 30, 2.441, 1500, angle_deg=90) == v


def test_hagedorn_brown_rejects_horizontal_and_downhill():
    with pytest.raises(ValueError):
        pr.hagedorn_brown_gradient(3, 5, 50, 5, 2, 0.015, 30, 2.441, 1500, angle_deg=0)


@pytest.mark.parametrize("angle", [90, 60, 45])
def test_deviated_traverse_hb_close_to_bb(angle):
    w = dict(WELL, depth=12000)
    hb = pr.tubing_pressure_traverse(q_oil=1200, method="hagedorn_brown", angle_deg=angle, **w)["pwf_psia"]
    bb = pr.tubing_pressure_traverse(q_oil=1200, angle_deg=angle, **w)["pwf_psia"]
    assert hb == pytest.approx(bb, rel=0.15)
    if angle < 90:
        vert = pr.tubing_pressure_traverse(q_oil=1200, method="hagedorn_brown", **w)["pwf_psia"]
        assert hb < vert  # less hydrostatic head along an inclined path


def test_negative_skin_uses_effective_wellbore_radius():
    # late time: identical to the skin-zone form 0.5(ln tD + 0.80907) + S
    assert wt.pwd_model(1e9, 0, -3) == pytest.approx(0.5 * (math.log(1e9) + 0.80907) - 3, rel=1e-4)
    # early time stays positive and increasing
    vals = [wt.pwd_model(t, 0, -3, m) for m in ("infinite", "closed_circle", "dual_porosity") for t in (0.05, 1.0)]
    assert all(v > 0 for v in vals)
    assert wt.pwd_model(1.0, 0, -3) > wt.pwd_model(0.05, 0, -3)
