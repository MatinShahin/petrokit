"""Argument glossary: one line per argument name, with its unit.

Used by the MCP server to give every tool a complete per-argument description
(docstrings sometimes describe arguments in groups or by symbol), and by the
test-suite to check that no argument is left undocumented. Lookup order:
tool-specific entry, module entry, then the general entry.
"""
from __future__ import annotations

GENERAL = {
    # pressure, psia
    "p": "pressure, psia", "pi": "initial pressure, psia", "pb": "bubble-point pressure, psia",
    "p_avg": "average reservoir pressure, psia", "pwf": "flowing bottom-hole pressure, psia (list for multi-rate tests)",
    "p_wh": "flowing wellhead pressure, psia", "p_ref": "reference pressure, psia", "p_max": "maximum pressure, psia",
    "p_start": "pressure at the starting depth, psia", "p_surface": "surface pressure, psia",
    "p_external": "external pressure, psi", "p_avg_future": "future average reservoir pressure, psia",
    "p_avg_present": "present average reservoir pressure, psia", "pwf_shutin": "flowing pressure at shut-in, psia",
    "pws": "shut-in pressures, psia (list)", "pressures": "boundary pressure at each time, psia (list, first = initial)",
    # temperature
    "T": "temperature, °F", "T_avg": "average temperature, °F", "T_wh": "wellhead temperature, °F",
    "T_bh": "bottom-hole temperature, °F", "t1": "temperature of the known value, °F", "t2": "target temperature, °F",
    "temp_c": "temperature, °C", "temp_f": "temperature, °F", "surface_temp": "surface temperature, °F",
    "gradient_f_per_100ft": "geothermal gradient, °F per 100 ft",
    # fluids
    "api": "oil gravity, °API", "gamma_g": "gas specific gravity (air = 1)", "gamma_o": "oil specific gravity (water = 1)",
    "gamma_w": "water specific gravity", "Rs": "solution gas-oil ratio, scf/STB", "Rsb": "solution GOR at the bubble point, scf/STB",
    "Rsi": "initial solution GOR, scf/STB", "Rp": "cumulative produced GOR, scf/STB", "gor": "producing gas-oil ratio, scf/STB",
    "glr": "gas-liquid ratio, scf/STB", "Bo": "oil formation volume factor, rb/STB", "Boi": "initial oil FVF, rb/STB",
    "Bw": "water FVF, rb/STB", "Bg": "gas FVF, rb/scf", "Bgi": "initial gas FVF, rb/scf",
    "mu": "viscosity, cp", "mu_o": "oil viscosity, cp", "mu_w": "water viscosity, cp", "mu_g": "gas viscosity, cp",
    "mu_l": "liquid viscosity, cp", "salinity_wt_pct": "total dissolved solids, weight percent",
    "y_h2s": "H2S mole fraction", "y_co2": "CO2 mole fraction", "sigma": "gas-liquid surface tension, dyne/cm",
    "rho_l": "liquid density, lbm/ft3", "rho_g": "gas density, lbm/ft3", "water_cut": "water fraction of the liquid rate",
    # rock and reservoir
    "k": "permeability, md", "h": "net thickness, ft", "porosity": "porosity, fraction", "phi": "porosity, fraction",
    "ct": "total compressibility, 1/psi", "cf": "formation compressibility, 1/psi", "co": "oil compressibility, 1/psi", "rw": "wellbore radius, ft",
    "re": "outer (drainage or reservoir) radius, ft", "skin": "skin factor (dimensionless)", "swi": "initial water saturation, fraction",
    "swc": "connate water saturation, fraction", "sor": "residual oil saturation, fraction",
    "sorg": "residual oil saturation to gas, fraction", "sw": "water saturation, fraction (scalar or list)",
    "krw_max": "water relative-permeability end point", "kro_max": "oil relative-permeability end point",
    "nw": "Corey water exponent", "no": "Corey oil exponent", "nog": "Corey oil exponent in gas-oil flow",
    "To": "LET oil T parameter", "let_params": "LET parameters {Lw, Ew, Tw, Lo, Eo, To} when model is 'let'", "theta_deg": "aquifer encroachment angle, degrees", "times_days": "times, days (list, first = 0)",
    "t_days": "time, days", "N": "original oil in place, STB", "Np": "cumulative oil produced, STB",
    "We": "cumulative water influx, rb", "Wp": "cumulative water produced, STB", "F": "underground withdrawal, rb (list)",
    "Et": "total expansion per STB, rb/STB (list)", "pv_injected": "pore volumes of water injected",
    "J": "productivity index, STB/d/psi", "tD": "dimensionless time", "reD": "dimensionless outer radius re/rw",
    "radii": "distances from the well, ft (list)",
    "substeps": "sub-steps per input interval (pressure interpolated linearly)",
    # rates and time
    "q": "rate, STB/d (gpm in drilling tools; list for multi-rate tests)", "q_oil": "oil rate, STB/d", "q_bpd": "liquid rate, STB/d",
    "q_guess": "starting guess for the rate (iteration), Mscf/d", "q_limit": "economic-limit rate (same unit as qi)",
    "qi": "initial rate", "qmax_present": "present absolute open flow, STB/d", "t": "time, hours (days in decline-curve tools)",
    "t_max_days": "optional cap on the forecast time, days", "t_intersect": "time where the two semilog lines intersect, hours",
    "tp": "producing time before shut-in, hours", "dt": "shut-in time Δt, hours", "dp": "pressure change Δp, psi",
    "Di": "initial nominal decline, 1/day", "D_min": "terminal nominal decline, 1/day", "De_annual": "effective annual decline, fraction",
    "b": "Arps decline exponent", "n_points": "number of points to return", "n_steps": "number of integration steps",
    # production
    "d_in": "tubing / pipe inside diameter, in", "roughness_in": "absolute pipe roughness, in",
    "angle_deg": "inclination from horizontal, degrees (90 = vertical)", "vsl": "superficial liquid velocity, ft/s",
    "vsg": "superficial gas velocity, ft/s", "choke_64ths": "choke (bean) size, 64ths of an inch",
    "z_start": "starting depth, ft", "z_end": "ending depth, ft", "total_depth": "depth where T = T_bh, ft",
    "depth": "depth, ft", "tvd": "true vertical depth, ft", "m_avg": "pseudo-pressure at average pressure, psia²/cp",
    "m_wf": "pseudo-pressure at flowing pressure, psia²/cp",
    # drilling
    "rho": "mud density, ppg", "d": "pipe inside diameter, in", "d_hole": "hole or casing inside diameter, in",
    "d_pipe": "pipe outside diameter, in", "d_pipe_id": "pipe inside diameter, in", "od": "pipe outside diameter, in",
    "wall": "wall thickness, in", "grade": "API grade, e.g. 'N80', or minimum yield strength in psi",
    "tolerance": "wall-thickness tolerance factor (0.875 for API)", "length": "length, ft", "K": "power-law consistency index, eq. cp",
    "n": "flow-behaviour index (power-law); Archie saturation exponent in log tools; deliverability exponent in IPR tools",
    "nozzles_32nds": "nozzle sizes, 32nds of an inch (list)", "hole_diameter_in": "hole diameter, in",
    "pipe_od_in": "pipe outside diameter, in", "casing_id_in": "casing inside diameter, in",
    "depth_to_float_collar_ft": "depth to the float collar, ft", "kick_volume_bbl": "pit gain, bbl",
    "annular_capacity_bbl_ft": "annular capacity, bbl/ft", "bit_cost": "bit cost, $", "rig_cost_per_hr": "rig cost, $/h",
    "rotating_hr": "rotating time, h", "connection_hr": "connection time, h", "trip_hr": "trip time, h",
    "footage_ft": "footage drilled, ft", "depth_ft": "depth, ft", "stand_length_ft": "stand length, ft",
    "minutes_per_stand": "minutes per stand", "theta600": "Fann reading at 600 rpm, deg", "theta300": "Fann reading at 300 rpm, deg",
    "axial_stress_psi": "axial tensile stress, psi", "yield_psi": "minimum yield strength, psi",
    "pore_grad": "pore-pressure gradient, psi/ft", "overburden_grad": "overburden gradient, psi/ft",
    "Ki": "Matthews-Kelly matrix-stress coefficient", "rop": "rate of penetration, ft/h (list)",
    "pore_gradient_ppg": "pore-pressure gradient, ppg", "ecd_ppg": "equivalent circulating density, ppg",
    "wob_per_in": "weight on bit per inch of bit diameter, 1000 lbf/in", "rpm": "rotary speed, rpm",
    "tooth_wear": "fractional tooth wear (0-1)", "jet_impact_term": "Bourgoyne-Young hydraulics term x8",
    "threshold_wob_per_in": "threshold bit weight, 1000 lbf/in", "sf_tension": "required tension design factor",
    "azi": "azimuths, degrees from north (list)", "fault_distance": "distance to the sealing fault, ft",
    # well testing
    "C": "wellbore storage coefficient, bbl/psi", "CD": "dimensionless wellbore storage", "C0": "starting value of C, bbl/psi",
    "k0": "starting value of k, md", "skin0": "starting value of skin", "re0": "starting value of re, ft",
    "omega": "Warren-Root storativity ratio ω", "omega0": "starting value of ω", "lam": "Warren-Root interporosity coefficient λ",
    "lam0": "starting value of λ", "fit_storage": "also fit wellbore storage (true/false)",
    "model": "'infinite', 'closed_circle' or 'dual_porosity'", "window": "[start, end] of the straight-line window, hours",
    # petrophysics
    "gr": "gamma ray, API (scalar or list)", "gr_clean": "clean-sand gamma ray, API", "gr_shale": "shale gamma ray, API",
    "rt": "true resistivity, ohm·m", "rsh": "shale resistivity, ohm·m", "rw1": "known water resistivity, ohm·m",
    "rmf": "mud-filtrate resistivity, ohm·m", "sp_mv": "static SP, mV", "vsh": "shale volume, fraction",
    "phi_d": "density porosity, fraction", "phi_n": "neutron porosity, fraction", "phi_total": "total porosity, fraction",
    "phi_shale": "shale porosity, fraction", "rhob": "bulk density, g/cc", "rho_matrix": "matrix density, g/cc",
    "rho_fluid": "fluid density, g/cc", "dt_matrix": "matrix transit time, µs/ft", "dt_fluid": "fluid transit time, µs/ft",
    "compaction": "Wyllie compaction factor", "c_rhg": "Raymer-Hunt-Gardner constant", "c": "Coates constant (100)",
    "gas": "true in gas zones (root-mean-square average)", "a": "Archie tortuosity factor", "m": "Archie cementation exponent",
    "n_star": "clay-corrected saturation exponent", "sw_cutoff": "maximum Sw for net pay", "curve": "log values to shift (list)",
    "ref_curve": "reference log values (list)", "table": "table dict returned by the matching table function",
    "method": "method name (see description)",
}

MODULE = {
    "production": {"C": "IPR coefficient (back-pressure or Fetkovich), or Hazen-Williams C",
                   "D": "Jones-Blount-Glaze turbulence coefficient, psi/(STB/d)²",
                   "a": "LIT laminar coefficient, psia²/(Mscf/d)", "q": "rates, STB/d or Mscf/d (list)",
                   "depth": "depth, ft", "p": "pressure, psia"},
    "drilling": {"q": "flow rate, gpm", "depth": "true vertical depth, ft (list for fitting)"},
    "reservoir": {"m": "gas-cap to oil-zone volume ratio", "q": "oil rate, STB/d"},
    "well_test": {"q": "rate before shut-in or during the test, STB/d", "dt": "shut-in times Δt, hours (list)",
                  "t": "times, hours", "dp": "pressure changes Δp, psi"},
    "petrophysics": {"dt": "sonic transit time, µs/ft", "depth": "depth, ft (scalar or list)", "rw": "water resistivity, ohm·m",
                     "b": "not used"},
}

TOOL = {
    "production_lit_rate": {"b": "LIT turbulence coefficient, psia²/(Mscf/d)²"},
    "production_hazen_williams_friction": {"C": "Hazen-Williams coefficient (120 new steel)"},
    "well_test_gas_rate_pseudo_pressure": {"T": "reservoir temperature, °F"},
}


def describe(tool: str, module: str, name: str) -> str | None:
    """Glossary text for argument ``name`` of ``tool`` in ``module``."""
    for table in (TOOL.get(tool, {}), MODULE.get(module, {}), GENERAL):
        if name in table:
            return table[name]
    return None
