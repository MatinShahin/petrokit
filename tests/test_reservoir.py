import math

import numpy as np
import pytest

from petrokit import reservoir as r


def test_ooip_constant():
    # 1 acre-ft of pore volume = 7758 bbl
    assert r.ooip(1, 1, 1.0, 0.0, 1.0) == pytest.approx(7758.0)
    assert r.ogip(1, 1, 1.0, 0.0, 1.0) == pytest.approx(43560.0)


def test_steady_vs_pseudosteady():
    args = dict(k=50, h=40, mu=1.2, Bo=1.25, re=745, rw=0.3)
    q_ss = r.radial_rate_steady(pe=3000, pwf=2000, **args)
    q_pss = r.radial_rate_pseudosteady(p_avg=3000, pwf=2000, **args)
    assert q_pss > q_ss  # smaller log term
    assert q_ss == pytest.approx(0.00708 * 50 * 40 * 1000 / (1.2 * 1.25 * math.log(745 / 0.3)))


def test_skin_lowers_rate():
    base = dict(k=50, h=40, pe=3000, pwf=2000, mu=1.2, Bo=1.25, re=745, rw=0.3)
    assert r.radial_rate_steady(skin=5, **base) < r.radial_rate_steady(**base)


def test_vogel_end_points_and_roundtrip():
    assert r.vogel_ipr(0, 3000, 1000) == pytest.approx(1000)
    assert r.vogel_ipr(3000, 3000, 1000) == pytest.approx(0)
    qmax = r.vogel_qmax(600, 1500, 3000)
    assert r.vogel_ipr(1500, 3000, qmax) == pytest.approx(600)


def test_composite_ipr_continuous_at_pb():
    J, pr, pb = 1.5, 4000, 2500
    above = r.composite_ipr(pb + 1e-6, pr, pb, J)
    below = r.composite_ipr(pb - 1e-6, pr, pb, J)
    assert above == pytest.approx(below, rel=1e-6)


def test_line_source_matches_log_approximation():
    args = dict(pi=4000, q=300, mu=1.5, Bo=1.3, k=60, h=30, porosity=0.15, ct=15e-6)
    p_ei = r.pressure_line_source(r=0.3, t=10, **args)
    p_log = r.pwf_log_approximation(rw=0.3, t=10, **args)
    assert p_ei == pytest.approx(p_log, abs=0.5)


def test_line_source_far_field_undisturbed():
    p = r.pressure_line_source(4000, 300, 1.5, 1.3, 60, 30, 0.15, 15e-6, r=5000, t=1)
    assert p == pytest.approx(4000, abs=1e-6)


def test_havlena_odeh_recovers_known_N():
    # synthesize data from a known N and check the straight line gives it back
    N_true, Boi, Rsi, Bgi = 50e6, 1.40, 700.0, 0.0008
    p = np.array([3500, 3200, 2900, 2600, 2300])
    Bo = np.array([1.40, 1.37, 1.34, 1.31, 1.28])
    Rs = np.array([700, 640, 580, 520, 460.0])
    Bg = np.array([0.0008, 0.00088, 0.00098, 0.00110, 0.00125])
    Eo = (Bo - Boi) + (Rsi - Rs) * Bg
    Rp = np.array([700, 800, 950, 1100, 1250.0])
    Np = N_true * Eo / (Bo + (Rp - Rs) * Bg)
    t = r.havlena_odeh_terms(p, Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi)
    fit = r.ooip_havlena_odeh(t["F"], t["Et"])
    assert fit["N_STB"] == pytest.approx(N_true, rel=1e-9)
    assert fit["r2"] == pytest.approx(1.0)


def test_drive_indices_sum_to_one_depletion():
    N, Boi, Rsi, Bgi = 50e6, 1.40, 700.0, 0.0008
    Bo, Rs, Bg, Rp = 1.31, 520.0, 0.0011, 1100.0
    Np = N * ((Bo - Boi) + (Rsi - Rs) * Bg) / (Bo + (Rp - Rs) * Bg)
    di = r.drive_indices(Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi, N)
    assert di["sum"] == pytest.approx(1.0)


def test_p_over_z():
    G = 10e9
    Gp = np.array([0, 1e9, 2e9, 3e9])
    pz = 5000 * (1 - Gp / G)
    z = np.full(4, 0.9)
    out = r.p_over_z_ogip(pz * z, z, Gp)
    assert out["G_scf"] == pytest.approx(G, rel=1e-9)


def test_welge_tangent_properties():
    w = r.welge_tangent(mu_w=0.5, mu_o=2.0, swc=0.2, sor=0.2)
    assert 0.2 < w["Swf"] < w["Sw_avg_bt"] < 0.8
    assert 0 < w["fw_front"] < 1
    # unfavourable mobility ratio -> earlier breakthrough
    w2 = r.welge_tangent(mu_w=0.5, mu_o=20.0, swc=0.2, sor=0.2)
    assert w2["PVi_bt"] < w["PVi_bt"]


def test_buckley_leverett_front_position():
    w = r.welge_tangent(0.5, 2.0, 0.2, 0.2)
    prof = r.buckley_leverett_profile(w["PVi_bt"], 0.5, 2.0, 0.2, 0.2)
    assert prof["front_xD"] == pytest.approx(1.0, rel=1e-3)  # front reaches the producer at breakthrough


# ---------------------------------------------------------------- v0.2: aquifers
@pytest.mark.parametrize("tD,table", [(0.1, 0.404), (1.0, 1.571), (10.0, 7.411), (100.0, 43.01)])
def test_veh_infinite_matches_published_table(tD, table):
    assert r.van_everdingen_hurst_wd(tD) == pytest.approx(table, rel=0.005)


def test_veh_finite_aquifer_limit():
    assert r.van_everdingen_hurst_wd(1e4, reD=5) == pytest.approx(12.0, rel=1e-3)
    # finite aquifer gives less influx than infinite at late time
    assert r.van_everdingen_hurst_wd(30, reD=3) < r.van_everdingen_hurst_wd(30)


def test_influx_models_positive_and_increasing():
    t = [0, 182.5, 365, 547.5, 730]
    p = [3000, 2950, 2880, 2820, 2760]
    veh = r.influx_van_everdingen_hurst(t, p, k=200, porosity=0.2, mu_w=0.55, ct=7e-6, re=9200, h=100,
                                        theta_deg=140)
    fet = r.influx_fetkovich(t, p, k=200, porosity=0.2, mu_w=0.55, ct=7e-6, re=9200, ra=46000, h=100,
                             theta_deg=140)
    sch = r.influx_schilthuis(t, p, C=10)
    for res in (veh, fet, sch):
        we = res["We_rb"]
        assert we[0] == 0 and all(b > a for a, b in zip(we, we[1:]))
    assert fet["We_rb"][-1] < fet["Wei_rb"]
