import math

import numpy as np
import pytest

from petrokit import Q_, pvt


# ---------------------------------------------------------------- gas
@pytest.mark.parametrize("tpr", [1.2, 1.5, 2.0, 2.5])
@pytest.mark.parametrize("ppr", [0.5, 1.0, 2.0, 4.0, 8.0])
def test_dak_and_hall_yarborough_agree(tpr, ppr):
    """Two independent fits of the Standing-Katz chart should agree closely."""
    z1 = pvt.z_factor_dak(tpr, ppr)
    z2 = pvt.z_factor_hall_yarborough(tpr, ppr)
    assert z1 == pytest.approx(z2, rel=0.02)


def test_z_tends_to_one_at_low_pressure():
    assert pvt.z_factor_dak(1.5, 1e-4) == pytest.approx(1.0, abs=1e-4)
    assert pvt.z_factor_hall_yarborough(1.5, 1e-4) == pytest.approx(1.0, abs=1e-4)


def test_z_minimum_near_critical():
    # Standing-Katz: at Tpr = 1.5 the curve has its minimum (~0.8) near Ppr = 2-3
    zs = [pvt.z_factor_dak(1.5, p) for p in np.linspace(0.5, 6, 23)]
    assert 0.75 < min(zs) < 0.85


def test_sour_gas_correction_reduces_pseudocriticals():
    pc = pvt.pseudocritical_sutton(0.8)
    c = pvt.wichert_aziz(pc["Tpc_R"], pc["Ppc_psia"], y_h2s=0.1, y_co2=0.05)
    assert c["epsilon_R"] > 0
    assert c["Tpc_R"] < pc["Tpc_R"]


def test_bg_ideal_gas_limit():
    # z = 1, standard conditions -> Bg = 1 ft3/scf (by definition of 0.02827 ≈ 14.65/519.67)
    assert pvt.gas_fvf(14.65, 60.0, 1.0) == pytest.approx(1.0, rel=5e-3)


def test_gas_compressibility_ideal_limit():
    # at low pressure cg -> 1/p
    assert pvt.gas_compressibility(50.0, 150.0, 0.65) == pytest.approx(1 / 50.0, rel=0.02)


def test_gas_viscosity_range():
    mu = pvt.gas_properties(2000, 180, 0.7)["viscosity_cp"]
    assert 0.012 < mu < 0.025


# ---------------------------------------------------------------- oil
def test_api_sg_roundtrip():
    assert pvt.sg_to_api(pvt.api_to_sg(35.0)) == pytest.approx(35.0)
    assert pvt.api_to_sg(10.0) == pytest.approx(1.0)


@pytest.mark.parametrize("pair", [
    (pvt.bubble_point_standing, pvt.solution_gor_standing),
    (pvt.bubble_point_vasquez_beggs, pvt.solution_gor_vasquez_beggs),
])
def test_bubble_point_inverts_solution_gor(pair):
    pb_fn, rs_fn = pair
    pb = pb_fn(600.0, 0.75, 35.0, 200.0)
    # Standing's published pb and Rs forms are rounded inverses (1/0.83 ≈ 1.2048)
    assert rs_fn(pb, 0.75, 35.0, 200.0) == pytest.approx(600.0, rel=5e-4)


def test_bo_is_max_at_bubble_point():
    props = [pvt.oil_properties(p, 200, 35, 0.75, 600) for p in (1000, 2000, 2569, 3500, 5000)]
    bos = [x["Bo_rb_STB"] for x in props]
    pb = props[0]["pb_psia"]
    bob = pvt.oil_properties(pb, 200, 35, 0.75, 600)["Bo_rb_STB"]
    assert all(b <= bob + 1e-9 for b in bos)
    assert bos[0] < bos[1] < bob and bos[3] > bos[4]


def test_viscosity_minimum_at_bubble_point():
    pb = pvt.bubble_point_standing(600, 0.75, 35, 200)
    mu = lambda p: pvt.oil_properties(p, 200, 35, 0.75, 600)["mu_o_cp"]
    assert mu(pb * 0.5) > mu(pb * 0.999)
    assert mu(pb * 1.5) > mu(pb * 1.001)


def test_dead_oil_viscosity_decreases_with_temperature():
    assert pvt.dead_oil_viscosity_beggs_robinson(30, 120) > pvt.dead_oil_viscosity_beggs_robinson(30, 220)


def test_oil_density_stock_tank():
    # Rs = 0, Bo = 1 -> density = 62.4 * gamma_o
    assert pvt.oil_density(0.0, 0.7, 10.0, 1.0) == pytest.approx(62.4)


# ---------------------------------------------------------------- water
def test_water_fvf_close_to_one():
    assert pvt.water_fvf_mccain(14.7, 60.0) == pytest.approx(1.0, abs=2e-3)
    assert 1.0 < pvt.water_fvf_mccain(3000, 200) < 1.06


# ---------------------------------------------------------------- units
def test_pint_quantities_are_converted():
    a = pvt.z_factor(2000.0, 180.0, 0.7)
    b = pvt.z_factor(Q_(2000.0, "psi"), Q_(82.2222222, "degC"), 0.7)
    assert a == pytest.approx(b, rel=1e-6)


def test_wrong_dimension_raises():
    import pint
    with pytest.raises(pint.DimensionalityError):
        pvt.z_factor(Q_(100, "m"), 180.0, 0.7)


def test_measured_co_option_for_undersaturated_oil():
    base = pvt.oil_properties(5000, 265, 54, 1.1, 20)
    meas = pvt.oil_properties(5000, 265, 54, 1.1, 20, co=1.2e-5)
    bob = pvt.oil_properties(base["pb_psia"], 265, 54, 1.1, 20)["Bo_rb_STB"]
    assert meas["Bo_rb_STB"] == pytest.approx(bob * math.exp(-1.2e-5 * (5000 - base["pb_psia"])))
    assert meas["co_1_psi"] == 1.2e-5 and meas["Bo_rb_STB"] > 1.0
