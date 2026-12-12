import pathlib

import numpy as np
import pytest

from petrokit import petrophysics as pp

LAS = pathlib.Path(__file__).resolve().parents[1] / "examples" / "data" / "synthetic_well.las"


def test_vshale_methods_order():
    # for the same IGR, Larionov tertiary < Steiber < linear
    lin = pp.vshale(70, 30, 110, "linear")
    assert pp.vshale(70, 30, 110, "larionov_tertiary") < lin
    assert pp.vshale(70, 30, 110, "steiber") < lin
    assert pp.vshale([20, 120], 30, 110) == [0.0, 1.0]


def test_density_porosity_exact():
    assert pp.porosity_density(2.65 - 0.2 * 1.65) == pytest.approx(0.2)


def test_sonic_wyllie_end_points():
    assert pp.porosity_sonic(55.5) == pytest.approx(0.0)
    assert pp.porosity_sonic(189.0) == pytest.approx(1.0)


def test_archie_roundtrip_and_water_zone():
    sw = pp.archie_sw(20.0, 0.2, 0.05)
    assert sw == pytest.approx(0.25)
    # in a water zone Rt = Rw / phi^m -> Sw = 1 and Rwa = Rw
    assert pp.archie_sw(0.05 / 0.2**2, 0.2, 0.05) == pytest.approx(1.0)
    assert pp.rwa(0.05 / 0.2**2, 0.2) == pytest.approx(0.05)


def test_shaly_sand_models_reduce_to_archie_when_clean():
    a = pp.archie_sw(20.0, 0.2, 0.05)
    assert pp.simandoux_sw(20.0, 0.2, 0.0, 0.05, 3.0) == pytest.approx(a)
    assert pp.indonesia_sw(20.0, 0.2, 0.0, 0.05, 3.0) == pytest.approx(a)
    # shale conductivity lowers computed Sw
    assert pp.simandoux_sw(20.0, 0.2, 0.3, 0.05, 3.0) < a


def test_arps_temperature_correction_roundtrip():
    r2 = pp.rw_at_temperature(0.1, 75, 200)
    assert pp.rw_at_temperature(r2, 200, 75) == pytest.approx(0.1)
    assert r2 < 0.1


def test_permeability_increases_with_porosity():
    assert pp.permeability_timur(0.25, 0.2) > pp.permeability_timur(0.15, 0.2)
    assert pp.permeability_coates(0.25, 0.2) > pp.permeability_coates(0.15, 0.2)


def test_read_las_and_quicklook_find_the_oil_sand():
    las = pp.read_las(str(LAS))
    c = las["curves"]
    assert las["well"]["WELL"] == "SYNTHETIC-1"
    assert np.isnan(c["GR"][0])  # NULL replaced
    r = pp.quicklook(c["DEPT"], c["GR"], c["RT"], c["RHOB"], c["NPHI"], rw=0.05)
    s = r["summary"]
    assert s["net_pay_ft"] == pytest.approx(90.0, abs=2.0)  # oil sand 8200-8290 ft
    assert s["net_reservoir_ft"] == pytest.approx(150.0, abs=3.0)  # both sands
    assert 0.2 < s["phi_avg_pay"] < 0.25
    assert s["sw_avg_pay"] < 0.3
