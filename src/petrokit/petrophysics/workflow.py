"""LAS file reading and a complete quick-look interpretation workflow:
shale volume, porosity, water saturation, permeability and net pay.
"""
from __future__ import annotations

import math
import re

import numpy as np

from . import core


def read_las(path: str) -> dict:
    """Read a LAS 2.0 file without extra dependencies.

    Handles the ~Version, ~Well, ~Curve and ~ASCII sections, unwrapped data,
    and replaces the NULL value with NaN. For LAS 3.0 or wrapped files,
    install ``lasio``; this function uses it automatically when available.

    Args:
        path: path to the .las file.

    Returns:
        ``{"well": {mnemonic: value}, "units": {curve: unit},
        "curves": {curve: [values]}}``
    """
    try:
        import lasio

        las = lasio.read(path)
        return {"well": {i.mnemonic: i.value for i in las.well},
                "units": {c.mnemonic: c.unit for c in las.curves},
                "curves": {c.mnemonic: np.asarray(c.data, float).tolist() for c in las.curves}}
    except ImportError:
        pass

    well, units, names, rows = {}, {}, [], []
    section = None
    null = -999.25
    with open(path, encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("~"):
                section = line[1].upper()
                continue
            if section in ("V", "W", "C", "P"):
                m = re.match(r"^([^.\s]+)\s*\.(\S*)\s+(.*?):(.*)$", line)
                if not m:
                    continue
                mnem, unit, value = m.group(1).strip(), m.group(2).strip(), m.group(3).strip()
                if section == "W":
                    well[mnem] = value
                    if mnem.upper() == "NULL":
                        try:
                            null = float(value)
                        except ValueError:
                            pass
                elif section == "C":
                    names.append(mnem)
                    units[mnem] = unit
            elif section == "A":
                rows.extend(float(v) for v in line.split())
    data = np.asarray(rows, float).reshape(-1, len(names))
    data[np.isclose(data, null)] = np.nan
    return {"well": well, "units": units, "curves": {n: data[:, i].tolist() for i, n in enumerate(names)}}


def quicklook(depth: list[float], gr: list[float], rt: list[float], rhob: list[float],
              nphi: list[float] | None = None, gr_clean: float | None = None, gr_shale: float | None = None,
              rw: float = 0.05, rsh: float = 3.0, rho_matrix: float = 2.65, rho_fluid: float = 1.0,
              phi_shale: float = 0.10, a: float = 1.0, m: float = 2.0, n: float = 2.0,
              vsh_method: str = "larionov_tertiary", sw_method: str = "simandoux",
              vsh_cutoff: float = 0.4, phi_cutoff: float = 0.08, sw_cutoff: float = 0.6) -> dict:
    """Deterministic quick-look interpretation of a well log.

    The workflow computes Vsh from gamma ray, total porosity from density (or
    the neutron-density average when NPHI is given), effective porosity, Sw
    (Archie, Simandoux or Indonesia) and Timur permeability, then flags net
    reservoir and net pay with cutoffs and summarises the pay.

    Args:
        depth: depth, ft (uniform or not).
        gr: gamma ray, API.
        rt: deep resistivity, ohm·m.
        rhob: bulk density, g/cc.
        nphi: neutron porosity, fraction (limestone units), optional.
        gr_clean, gr_shale: GR baselines; default 5th and 95th percentiles.
        rw: water resistivity at formation temperature, ohm·m.
        rsh: shale resistivity, ohm·m.
        rho_matrix, rho_fluid: density parameters, g/cc.
        phi_shale: shale porosity for the effective-porosity correction.
        a, m, n: Archie parameters.
        vsh_method: see :func:`petrokit.petrophysics.vshale`.
        sw_method: ``"archie"``, ``"simandoux"`` or ``"indonesia"``.
        vsh_cutoff, phi_cutoff, sw_cutoff: net-pay cutoffs.

    Returns:
        dict with the computed curves (``vsh``, ``phit``, ``phie``, ``sw``,
        ``perm_md``, ``net_res``, ``net_pay``) and ``summary`` (gross, net
        reservoir, net pay thickness, N/G, pay-averaged φ and Sw, HCPV in ft).
    """
    depth, gr, rt, rhob = map(lambda x: np.asarray(x, float), (depth, gr, rt, rhob))
    gc = np.nanpercentile(gr, 5) if gr_clean is None else gr_clean
    gs = np.nanpercentile(gr, 95) if gr_shale is None else gr_shale
    vsh = np.asarray(core.vshale(gr, gc, gs, vsh_method))
    phid = np.clip(np.asarray(core.porosity_density(rhob, rho_matrix, rho_fluid)), 0, 0.5)
    phit = phid if nphi is None else np.clip(np.asarray(core.porosity_neutron_density(nphi, phid)), 0, 0.5)
    phie = np.asarray(core.effective_porosity(phit, vsh, phi_shale))
    if sw_method == "archie":
        sw = np.asarray(core.archie_sw(rt, phie, rw, a, m, n))
    elif sw_method == "simandoux":
        sw = np.asarray(core.simandoux_sw(rt, phie, vsh, rw, rsh, a, m))
    elif sw_method == "indonesia":
        sw = np.asarray(core.indonesia_sw(rt, phie, vsh, rw, rsh, a, m, n))
    else:
        raise ValueError("sw_method must be 'archie', 'simandoux' or 'indonesia'")
    perm = np.asarray(core.permeability_timur(phie, np.clip(sw, 0.05, 1.0)))
    net_res = (vsh <= vsh_cutoff) & (phie >= phi_cutoff)
    net_pay = net_res & (sw <= sw_cutoff)

    # thickness of each sample (midpoint rule)
    dz = np.gradient(depth) if len(depth) > 1 else np.array([0.0])
    dz = np.abs(dz)
    gross = float(dz.sum())
    h_res = float(dz[net_res].sum())
    h_pay = float(dz[net_pay].sum())

    def avg(x, mask, w):
        return float(np.sum(x[mask] * w[mask]) / np.sum(w[mask])) if mask.any() else math.nan

    summary = {
        "gross_ft": gross, "net_reservoir_ft": h_res, "net_pay_ft": h_pay,
        "net_to_gross": h_res / gross if gross else math.nan,
        "phi_avg_pay": avg(phie, net_pay, dz),
        "sw_avg_pay": avg(sw, net_pay, dz * phie),  # pore-volume weighted
        "hcpv_ft": float(np.sum((phie * (1 - sw) * dz)[net_pay])),
        "gr_clean": float(gc), "gr_shale": float(gs),
    }
    clean = lambda x: [None if not np.isfinite(v) else float(v) for v in np.asarray(x, float)]
    return {"depth": clean(depth), "vsh": clean(vsh), "phit": clean(phit), "phie": clean(phie),
            "sw": clean(sw), "perm_md": clean(perm), "net_res": net_res.tolist(),
            "net_pay": net_pay.tolist(), "summary": summary}
