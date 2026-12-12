import numpy as np
import pytest

from petrokit import well_test as wt

RES = dict(mu=0.8, Bo=1.25, k=35.0, h=40.0, porosity=0.16, ct=12e-6, rw=0.35)
PI, Q, SKIN, TP = 4500.0, 600.0, 4.0, 500.0


def _pwf(t, rates, starts):
    return wt.superposition_pwf(t, rates, starts, pi=PI, skin=SKIN, **RES)


def _fluid():
    return dict(mu=RES["mu"], Bo=RES["Bo"], h=RES["h"], porosity=RES["porosity"], ct=RES["ct"], rw=RES["rw"])


def test_drawdown_semilog_recovers_k_and_skin():
    t = np.geomspace(0.01, 100, 60)
    pwf = [_pwf(x, [Q], [0]) for x in t]
    r = wt.semilog_drawdown_analysis(t, pwf, PI, Q, **_fluid())
    assert r["k_md"] == pytest.approx(35.0, rel=0.005)
    assert r["skin"] == pytest.approx(SKIN, abs=0.05)


def test_horner_recovers_k_skin_pstar():
    dt = np.geomspace(0.01, 200, 70)
    pwfs = _pwf(TP, [Q], [0])
    pws = [_pwf(TP + x, [Q, 0], [0, TP]) for x in dt]
    r = wt.horner_analysis(dt, pws, TP, pwfs, Q, **_fluid())
    assert r["k_md"] == pytest.approx(35.0, rel=0.005)
    assert r["skin"] == pytest.approx(SKIN, abs=0.05)
    assert r["p_star_psia"] == pytest.approx(PI, abs=1.0)  # infinite-acting: p* = pi
    assert 0 < r["flow_efficiency"] < 1


def test_bourdet_derivative_flat_in_radial_flow():
    t = np.geomspace(0.1, 100, 80)
    dp = PI - np.array([_pwf(x, [Q], [0]) for x in t])
    d = np.asarray(wt.bourdet_derivative(t, dp)["derivative"])
    expected = 70.6 * Q * RES["Bo"] * RES["mu"] / (RES["k"] * RES["h"])
    assert np.nanmedian(d[10:-10]) == pytest.approx(expected, rel=0.01)


def test_storage_helpers():
    C = wt.wellbore_storage_coefficient(q=500, Bo=1.2, t=0.1, dp=50)
    assert C == pytest.approx(500 * 1.2 * 0.1 / (24 * 50))
    assert wt.dimensionless_storage(C, 0.2, 1e-5, 50, 0.3) > 0
    assert wt.agarwal_equivalent_time(10, 10) == pytest.approx(5)


def test_pseudo_pressure_low_pressure_limit():
    # at low pressure m(p) ≈ (p² - p_ref²)/(μ z) with z ≈ 1
    from petrokit.pvt import gas_viscosity_lge
    m = wt.pseudo_pressure(200, 150, 0.65)
    mu = gas_viscosity_lge(100, 150, 0.65, 1.0)
    assert m == pytest.approx((200**2 - 14.7**2) / mu, rel=0.03)


def test_pseudo_pressure_table_monotonic():
    t = wt.pseudo_pressure_table(4000, 200, 0.7, n_points=10)
    assert all(b > a for a, b in zip(t["m_psia2_cp"], t["m_psia2_cp"][1:]))
