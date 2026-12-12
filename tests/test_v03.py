"""Tests for the v0.3 additions across all modules."""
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
@pytest.mark.parametrize("name", ["glaso", "petrosky_farshad", "al_marhoun"])
def test_new_oil_correlations_close_to_standing(name):
    pb_s = pvt.bubble_point_standing(600, 0.75, 35, 200)
    bo_s = pvt.oil_fvf_standing(600, 0.75, 35, 200)
    pb = getattr(pvt, f"bubble_point_{name}")(600, 0.75, 35, 200)
    bo = getattr(pvt, f"oil_fvf_{name}")(600, 0.75, 35, 200)
    assert pb == pytest.approx(pb_s, rel=0.25)
    assert bo == pytest.approx(bo_s, rel=0.05)


@pytest.mark.parametrize("name", ["glaso", "petrosky_farshad", "al_marhoun"])
def test_new_correlations_monotonic_in_rs(name):
    pb = getattr(pvt, f"bubble_point_{name}")
    bo = getattr(pvt, f"oil_fvf_{name}")
    assert pb(800, 0.75, 35, 200) > pb(400, 0.75, 35, 200)
    assert bo(800, 0.75, 35, 200) > bo(400, 0.75, 35, 200)


def test_water_viscosity_and_compressibility():
    mu_hot = pvt.water_viscosity_mccain(14.7, 200, 0)
    assert 0.25 < mu_hot < 0.35  # fresh water ≈ 0.30 cp at 200 °F
    assert pvt.water_viscosity_mccain(14.7, 100, 0) > mu_hot
    assert pvt.water_viscosity_mccain(14.7, 200, 10) > mu_hot  # brine more viscous
    cw = pvt.water_compressibility_osif(3000, 200, 30)
    assert 2e-6 < cw < 4e-6


def test_black_oil_table_and_eclipse_text():
    t = pvt.black_oil_table(200, 35, 0.75, 600, 5000, n_sat=6, n_undersat=3)
    rs = [x["Rs"] for x in t["saturated"]]
    assert all(b > a for a, b in zip(rs, rs[1:])) and rs[-1] == 600
    pvto = pvt.eclipse_pvto(t)
    assert pvto.startswith("PVTO") and pvto.strip().endswith("/")
    assert pvto.count(" /") == 6  # one per saturated record
    assert "PVDG" in pvt.eclipse_pvdg(t) and "PVTW" in pvt.eclipse_pvtw(3000, 200)


# ---------------------------------------------------------------- reservoir
def test_carter_tracy_close_to_veh_late_time():
    t = [0, 182.5, 365, 547.5, 730, 912.5, 1095]
    p = [3000, 2956, 2917, 2877, 2844, 2811, 2791]
    aq = dict(k=200, porosity=0.2, mu_w=0.55, ct=7e-6, re=9200, h=100, theta_deg=140)
    ref = r.influx_van_everdingen_hurst(t, p, substeps=60, **aq)["We_rb"]
    veh = r.influx_van_everdingen_hurst(t, p, **aq)["We_rb"]
    ct = r.influx_carter_tracy(t, p, **aq)["We_rb"]
    for a, b, c in zip(ref[1:], veh[1:], ct[1:]):
        assert b == pytest.approx(a, rel=0.01)   # sub-stepped VEH is converged
        assert c == pytest.approx(a, rel=0.08)   # Carter-Tracy inherent accuracy, early times included
    # the classic coarse forms differ far more at the first step
    assert r.influx_carter_tracy(t, p, substeps=1, **aq)["We_rb"][1] > 1.2 * ref[1]


def test_carter_tracy_step_drop_accuracy():
    aq = dict(k=200, porosity=0.2, mu_w=0.55, ct=7e-6, re=9200, h=100)
    t = np.linspace(0, 1000, 101).tolist()
    p = [3000] + [2900] * 100
    exact = r.aquifer_constant(0.2, 7e-6, 9200, 100) * 100 * r.van_everdingen_hurst_wd(
        r.dimensionless_time(1000, 200, 0.2, 0.55, 7e-6, 9200))
    assert r.influx_carter_tracy(t, p, substeps=1, **aq)["We_rb"][-1] == pytest.approx(exact, rel=0.04)


def test_pd_infinite_late_time_log_approximation():
    assert r.dimensionless_pressure_infinite(1000) == pytest.approx(0.5 * (math.log(1000) + 0.80907), rel=2e-3)


def test_let_reduces_to_corey_like_end_points():
    kr = r.let_relperm([0.2, 0.75], swc=0.2, sor=0.25)
    assert kr["krw"] == [0.0, 0.4] and kr["kro"] == [1.0, 0.0]


def test_swof_sgof_tables():
    sw = r.swof_table(0.2, 0.25, n_rows=8, pc_max=5)
    assert sw["Sw"][0] == 0.2 and sw["Sw"][-1] == 1.0 and sw["krw"][-1] == 1.0
    assert all(b >= a for a, b in zip(sw["krw"], sw["krw"][1:]))
    assert "SWOF" in r.eclipse_swof(sw)
    sg = r.sgof_table(0.2, 0.05, 0.15, n_rows=6)
    assert sg["krg"][0] == 0 and sg["krog"][-1] == pytest.approx(0)
    assert "SGOF" in r.eclipse_sgof(sg)


def test_heterogeneity_measures():
    assert r.lorenz_coefficient([100, 100, 100], [10, 10, 10]) == pytest.approx(0.0)
    assert r.lorenz_coefficient([1000, 1, 1, 1], [1, 1, 1, 1]) > 0.7
    assert r.dykstra_parsons_coefficient([50, 50.0001, 49.9999]) == pytest.approx(0.0, abs=1e-4)
    assert 0 < r.dykstra_parsons_coefficient([10, 50, 100, 200, 500]) < 1


def test_campbell_flat_for_volumetric():
    Et = np.array([0.01, 0.02, 0.04, 0.06])
    c = r.campbell_plot_data(30e6 * Et, Et)
    assert c["trend_slope"] == pytest.approx(0, abs=1e-6)
    cole = r.cole_plot_data([1e9, 2e9, 3e9], [0.0011, 0.0012, 0.0014], 0.001)
    assert len(cole["y"]) == 3


# ---------------------------------------------------------------- production
def test_gas_well_static_and_flowing_bhp():
    ps = pr.gas_well_static_bhp(2000, 10000, 0.7, 100, 240)
    assert 2400 < ps < 2700
    low = pr.gas_well_flowing_bhp(800, 100, 10000, 10000, 2.441, 0.7, 100, 240)["pwf_psia"]
    high = pr.gas_well_flowing_bhp(800, 5000, 10000, 10000, 2.441, 0.7, 100, 240)["pwf_psia"]
    static = pr.gas_well_static_bhp(800, 10000, 0.7, 100, 240)
    assert static == pytest.approx(low, rel=0.01) and high > low  # friction adds pressure


def test_march_pressure_up_and_down_consistent():
    kw = dict(q_oil=800, gor=500, api=33, gamma_g=0.75, T_wh=100, T_bh=200, total_depth=8000, d_in=2.441,
              water_cut=0.3, n_steps=60)
    down = pr.march_pressure(200, 0, 8000, **kw)["p_end"]
    up = pr.march_pressure(down, 8000, 0, **kw)["p_end"]
    assert up == pytest.approx(200, abs=5)


def test_gas_lift_design_feasible_case():
    g = pr.gas_lift_design(p_avg=2600, J=3.0, q_target=1000, p_wh=150, gor_formation=300, api=32, gamma_g=0.75,
                           T_wh=100, T_bh=200, depth=8000, d_in=2.992, p_inj_surface=1200, water_cut=0.5)
    assert g["feasible"]
    assert 0 < g["injection_depth_ft"] < 8000 and g["q_inj_Mscf_d"] > 0
    # the upper traverse with the solved GOR lands on the injection-point pressure
    upper = pr.march_pressure(150, 0, g["injection_depth_ft"], 1000, g["gor_total_scf_STB"], 32, 0.75, 100,
                              200, 8000, 2.992, 0.5, n_steps=40)["p_end"]
    assert upper == pytest.approx(g["p_injection_tubing_psia"], abs=5)


def test_esp_design_head_balance():
    e = pr.esp_design(2000, 2500, 3.0, 6500, 7000, 150, 1.03, 2.992, 25, 0.25)
    assert e["TDH_ft"] == pytest.approx(e["fluid_level_ft"] + e["friction_head_ft"] + e["wellhead_head_ft"])
    assert e["stages"] == math.ceil(e["TDH_ft"] / 25)


def test_fetkovich_ipr_and_future():
    pwf = np.array([2500, 2000, 1500])
    q = 0.002 * (3000**2 - pwf**2) ** 0.9
    fit = pr.fetkovich_ipr_fit(3000, pwf, q)
    assert fit["n"] == pytest.approx(0.9) and fit["C"] == pytest.approx(0.002, rel=1e-6)
    assert pr.fetkovich_ipr_rate(1000, 3000, fit["C"], fit["n"], p_avg_future=2500) < \
        pr.fetkovich_ipr_rate(1000, 3000, fit["C"], fit["n"])
    assert pr.vogel_future_qmax(1000, 3000, 1500) == pytest.approx(125)


def test_modified_hyperbolic_switches_to_exponential():
    qi, di, b, dmin = 1000, 0.01, 1.2, 0.0002
    t_sw = (di / dmin - 1) / (b * di)
    t = np.array([t_sw + 100, t_sw + 200])
    q = np.asarray(pr.modified_hyperbolic_rate(t, qi, di, b, dmin))
    assert -np.log(q[1] / q[0]) / 100 == pytest.approx(dmin)
    trap = getattr(np, "trapezoid", None) or np.trapz
    num = trap(pr.modified_hyperbolic_rate(np.linspace(0, 5000, 50001), qi, di, b, dmin), np.linspace(0, 5000, 50001))
    assert pr.modified_hyperbolic_cumulative(5000, qi, di, b, dmin) == pytest.approx(num, rel=1e-5)


# ---------------------------------------------------------------- well testing
def test_wbs_skin_limits():
    assert wt.pwd_wbs_skin(1e5, 0, 3) == pytest.approx(0.5 * (math.log(1e5) + 0.80907) + 3, rel=1e-4)
    assert wt.pwd_wbs_skin(10, 1e4, 5) == pytest.approx(10 / 1e4, rel=1e-3)  # unit slope


def test_type_curve_fit_recovers_parameters():
    t = np.geomspace(0.001, 100, 60)
    kw = dict(q=500, mu=1.0, Bo=1.2, h=50, porosity=0.15, ct=1e-5, rw=0.3)
    dp = np.array(wt.wbs_skin_pressure(t, k=25, skin=3, C=0.02, **kw))
    f = wt.fit_wbs_skin(t, dp, **kw)
    assert f["k_md"] == pytest.approx(25, rel=0.01)
    assert f["skin"] == pytest.approx(3, abs=0.05)
    assert f["C_bbl_psi"] == pytest.approx(0.02, rel=0.01)


def test_sealing_fault_doubles_slope():
    kw = dict(q=500, pi=4000, mu=1.0, Bo=1.2, k=50, h=40, porosity=0.2, ct=1e-5, rw=0.3, fault_distance=200)
    early = [wt.pressure_with_sealing_fault(t, **kw) for t in (0.01, 0.1)]
    late = [wt.pressure_with_sealing_fault(t, **kw) for t in (1000, 10000)]
    m_early = early[0] - early[1]
    m_late = late[0] - late[1]
    assert m_late == pytest.approx(2 * m_early, rel=0.02)


def test_gas_horner_recovers_k():
    """Synthetic gas buildup in pseudo-pressure, built from the Horner line itself."""
    T, gg, h, k_true, q = 200.0, 0.65, 30.0, 10.0, 3000.0
    tab = wt.pseudo_pressure_table(6000, T, gg, n_points=200)
    m_slope = 1637 * q * (T + 459.67) / (k_true * h)
    m_star = float(np.interp(4500, tab["p_psia"], tab["m_psia2_cp"]))
    tp = 1000.0
    dt = np.geomspace(1, 100, 20)
    m_ws = m_star - m_slope * np.log10((tp + dt) / dt)
    pws = np.interp(m_ws, tab["m_psia2_cp"], tab["p_psia"])
    res = wt.gas_horner_analysis(dt, pws, tp, 2500, q, T, gg, h, 0.15, 0.3)
    assert res["k_md"] == pytest.approx(k_true, rel=0.01)
    assert res["p_star_psia"] == pytest.approx(4500, abs=5)


# ---------------------------------------------------------------- drilling
def test_kill_sheet_numbers():
    k = d.kill_sheet(10000, 10, 520, 700, 800, 0.1, 180, 600)
    assert k["KMW_ppg"] == pytest.approx(11.0)
    assert k["ICP_psi"] == 1320 and k["FCP_psi"] == pytest.approx(880)
    assert k["strokes_surface_to_bit"] == pytest.approx(1800)
    assert k["schedule_dpp_psi"][0] == 1320 and k["schedule_dpp_psi"][-1] == pytest.approx(880)


def test_kick_tolerance_shoe_balance():
    kt = d.kick_tolerance(5000, 10000, 14.5, 10.5, 0.5, 2.0)
    H = kt["max_influx_height_ft"]
    # shoe pressure with an influx of height H at bottom equals the fracture pressure
    p_form = 0.052 * 11.0 * 10000
    p_shoe = p_form - 0.052 * 2.0 * H - 0.052 * 10.5 * (10000 - 5000 - H)
    assert p_shoe == pytest.approx(0.052 * 14.5 * 5000)


def test_surge_swab_symmetry():
    s = d.surge_swab_pressure(90, 8.5, 5, 4.276, 12, 20, 15, 9000, 9000)
    assert s["surge_emw_ppg"] - 12 == pytest.approx(12 - s["swab_emw_ppg"])
    faster = d.surge_swab_pressure(180, 8.5, 5, 4.276, 12, 20, 15, 9000, 9000)
    assert faster["pressure_psi"] > s["pressure_psi"]


def test_torque_drag_vertical_and_friction():
    v = d.torque_drag([0, 10000], [0, 0], [0, 0], 21.9, 6.5, 10, 0.3, "pickup")
    assert v["hook_load_lbf"] == pytest.approx(v["buoyed_weight_lbf"])
    md, inc = [0, 2000, 3000, 4000, 5000, 7000, 9000], [0, 0, 30, 60, 90, 90, 90]
    pu = d.torque_drag(md, inc, [0] * 7, 21.9, 6.5, 10, 0.25, "pickup")["hook_load_lbf"]
    so = d.torque_drag(md, inc, [0] * 7, 21.9, 6.5, 10, 0.25, "slackoff")["hook_load_lbf"]
    rot = d.torque_drag(md, inc, [0] * 7, 21.9, 6.5, 10, 0.25, "rotating")
    assert so < rot["hook_load_lbf"] < pu and rot["surface_torque_ftlbf"] > 0
    nofric = d.torque_drag(md, inc, [0] * 7, 21.9, 6.5, 10, 0.0, "pickup")["hook_load_lbf"]
    assert nofric == pytest.approx(rot["hook_load_lbf"])


# ---------------------------------------------------------------- petrophysics
def test_pickett_recovers_m_and_rw():
    phi = np.linspace(0.1, 0.3, 12)
    f = pp.pickett_fit(0.05 / phi**2.1, phi)
    assert f["m"] == pytest.approx(2.1) and f["Rw"] == pytest.approx(0.05)


def test_waxman_smits_reduces_to_archie_and_clay_lowers_sw():
    assert pp.waxman_smits_sw(20, 0.2, 0.05, 0.0, 4.0) == pytest.approx(pp.archie_sw(20, 0.2, 0.05), rel=1e-6)
    assert pp.waxman_smits_sw(20, 0.2, 0.05, 0.3, 4.0) < pp.archie_sw(20, 0.2, 0.05)
    assert pp.juhasz_b(90, 0.05) > pp.juhasz_b(25, 0.05) > 0


def test_veh_influx_inverts_back_to_pressure_with_pd():
    """Independent check: van Everdingen-Hurst influx (constant-pressure solution),
    re-superposed with the constant-rate solution pD, returns the input pressures."""
    k = 200
    aq = dict(k=k, porosity=0.2, mu_w=0.55, ct=7e-6, re=9200, h=100)
    U = r.aquifer_constant(0.2, 7e-6, 9200, 100)
    t = np.linspace(0, 1095, 121)
    p = 3000 - 100 * t / 365 - 40 * (t / 1095) ** 2
    we = np.array(r.influx_van_everdingen_hurst(t.tolist(), p.tolist(), substeps=1, **aq)["We_rb"])
    tD = np.array([r.dimensionless_time(x, k, 0.2, 0.55, 7e-6, 9200) for x in t])
    qd = np.diff(we) / np.diff(tD)
    dq = np.diff(np.concatenate([[0], qd]))
    for n in (30, 60, 120):
        dp = sum(dq[j] * r.dimensionless_pressure_infinite(tD[n] - tD[j]) for j in range(n)) / U
        assert dp == pytest.approx(3000 - p[n], rel=0.005)


def test_wd_matches_edwardson_polynomial():
    def edwardson(t):
        return (1.12838 * t**0.5 + 1.19328 * t + 0.269872 * t**1.5 + 0.00855294 * t**2) / (1 + 0.616599 * t**0.5 + 0.0413008 * t)

    for td in (1e-6, 1e-3, 0.1, 1.0, 10.0, 100.0):
        assert r.van_everdingen_hurst_wd(td) == pytest.approx(edwardson(td), rel=2e-3)
    assert r.van_everdingen_hurst_wd(1000) == pytest.approx((-4.29881 + 2.02566 * 1000) / np.log(1000), rel=2e-3)
