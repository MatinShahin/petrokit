"""Build the example notebooks in examples/ (one per discipline).

    python scripts/build_notebooks.py          # write notebooks
    jupyter nbconvert --execute --inplace examples/*.ipynb

The worked examples use illustrative input data.
"""
from __future__ import annotations

import pathlib

import nbformat as nbf

OUT = pathlib.Path(__file__).resolve().parents[1] / "examples"
OUT.mkdir(exist_ok=True)


def nb(cells):
    book = nbf.v4.new_notebook()
    book.cells = [nbf.v4.new_markdown_cell(c[3:]) if c.startswith("md:") else nbf.v4.new_code_cell(c)
                  for c in cells]
    book.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    return book


MCCAIN = [
    "md:# PVT: gas, oil and water properties\n\n"
    "Gas z-factor, gas properties and black-oil properties with `petrokit.pvt`. "
    "The input values are illustrative.",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import pvt, Q_",
    "md:## 1. Sweet gas at reservoir conditions\nA 0.70-gravity gas at 2,500 psia and 190 °F.",
    "props = pvt.gas_properties(p=2500, T=190, gamma_g=0.70)\nfor k, v in props.items():\n    print(f'{k:18s} {v:.5g}')",
    "md:## 2. Sour gas: Wichert-Aziz correction\nSame gas with 8% H2S and 5% CO2. The correction lowers the pseudo-critical temperature, which changes z.",
    "sweet = pvt.z_factor(2500, 190, 0.70)\nsour = pvt.z_factor(2500, 190, 0.70, y_h2s=0.08, y_co2=0.05)\nprint(f'z sweet = {sweet:.4f}, z sour (corrected) = {sour:.4f}')",
    "md:## 3. Two independent z-factor fits of the Standing-Katz chart",
    "ppr = np.linspace(0.2, 10, 120)\nfig, ax = plt.subplots(figsize=(7, 4.5))\nfor tpr in (1.2, 1.5, 2.0, 3.0):\n    ax.plot(ppr, [pvt.z_factor_dak(tpr, p) for p in ppr], label=f'DAK, Tpr={tpr}')\n    ax.plot(ppr, [pvt.z_factor_hall_yarborough(tpr, p) for p in ppr], 'k:', lw=1)\nax.set_xlabel('pseudo-reduced pressure'); ax.set_ylabel('z'); ax.legend(); ax.set_title('DAK (colour) vs Hall-Yarborough (dotted)')\nplt.show()",
    "md:## 4. Black oil: properties above and below the bubble point\n35 °API oil, 0.75 gas gravity, initial GOR 650 scf/STB, 210 °F.",
    "p = np.linspace(200, 5000, 100)\nrows = [pvt.oil_properties(x, 210, 35, 0.75, 650) for x in p]\npb = rows[0]['pb_psia']\nprint(f'bubble point (Standing) = {pb:.0f} psia')\nfig, axs = plt.subplots(1, 3, figsize=(12, 3.6))\nfor ax, key, lab in zip(axs, ['Rs_scf_STB', 'Bo_rb_STB', 'mu_o_cp'], ['Rs, scf/STB', 'Bo, rb/STB', 'μo, cp']):\n    ax.plot(p, [r[key] for r in rows]); ax.axvline(pb, ls='--', c='gray'); ax.set_xlabel('p, psia'); ax.set_ylabel(lab)\nplt.tight_layout(); plt.show()",
    "md:## 5. Standing compared with Vasquez-Beggs",
    "for m in ('standing', 'vasquez_beggs'):\n    r = pvt.oil_properties(2000, 210, 35, 0.75, 650, method=m)\n    print(f\"{m:14s} pb={r['pb_psia']:7.0f}  Rs={r['Rs_scf_STB']:6.1f}  Bo={r['Bo_rb_STB']:.4f}\")",
    "md:## 6. Regional correlations compared\nStanding, Vasquez-Beggs, Glaso (North Sea), Petrosky-Farshad (Gulf of Mexico), Al-Marhoun (Middle East).",
    "for m in ('standing', 'vasquez_beggs', 'glaso', 'petrosky_farshad', 'al_marhoun'):\n    pb = getattr(pvt, 'bubble_point_' + m)(650, 0.75, 35, 210)\n    bo = getattr(pvt, 'oil_fvf_' + m)(650, 0.75, 35, 210)\n    print(f'{m:17s} pb = {pb:6.0f} psia   Bob = {bo:.4f} rb/STB')",
    "md:## 7. Simulator-ready PVT tables (ECLIPSE / OPM Flow)",
    "tab = pvt.black_oil_table(T=210, api=35, gamma_g=0.75, Rsb=650, p_max=5000, n_sat=8, n_undersat=4)\nprint(pvt.eclipse_pvto(tab))\nprint(pvt.eclipse_pvdg(tab))\nprint(pvt.eclipse_pvtw(p_ref=3500, T=210, salinity_wt_pct=5))",
    "md:## 8. SI inputs with pint\nPass quantities in any unit; petrokit converts them.",
    "pvt.z_factor(Q_(17.2, 'MPa'), Q_(88, 'degC'), 0.70)",
]

AHMED = [
    "md:# Reservoir engineering\n\n"
    "Volumetrics, radial flow, IPR, transient pressure, material balance and waterflood "
    "displacement with `petrokit.reservoir`. The input values are illustrative.",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import reservoir as res, pvt",
    "md:## 1. Volumetric oil in place\n320 acres, 45 ft net pay, 19% porosity, 24% water saturation, Boi = 1.32 rb/STB.",
    "N = res.ooip(area=320, h=45, porosity=0.19, swi=0.24, Boi=1.32)\nprint(f'OOIP = {N/1e6:.2f} MMSTB')",
    "md:## 2. Steady-state and pseudo-steady-state rate, effect of skin",
    "base = dict(k=80, h=45, mu=0.9, Bo=1.32, re=1490, rw=0.354)\nfor s in (-2, 0, 5, 10):\n    q = res.radial_rate_pseudosteady(p_avg=3200, pwf=2200, skin=s, **base)\n    print(f'skin {s:>3}: q = {q:7.0f} STB/d')",
    "md:## 3. Vogel IPR from one well test\nTest: 900 STB/d at pwf = 1,600 psia; average pressure 2,800 psia (saturated).",
    "qmax = res.vogel_qmax(900, 1600, 2800)\npwf = np.linspace(0, 2800, 60)\nplt.plot([res.vogel_ipr(x, 2800, qmax) for x in pwf], pwf)\nplt.xlabel('q, STB/d'); plt.ylabel('pwf, psia'); plt.title(f'Vogel IPR, AOF = {qmax:.0f} STB/d'); plt.show()",
    "md:## 4. Transient drawdown: Ei solution compared with the semilog approximation",
    "args = dict(pi=4200, q=500, mu=1.1, Bo=1.3, k=40, h=35, porosity=0.17, ct=14e-6)\nfor t in (0.1, 1, 10, 100):\n    print(f't={t:>6} h  Ei: {res.pressure_line_source(r=0.33, t=t, **args):7.1f}  log: {res.pwf_log_approximation(rw=0.33, t=t, **args):7.1f} psia')",
    "md:## 5. Havlena-Odeh material balance\nSynthetic production history of a solution-gas-drive reservoir, built with petrokit PVT, then solved back for N.",
    "p = np.array([3000, 2700, 2400, 2100, 1800, 1500])\nT, api, gg, rsb = 200, 33, 0.78, 560\nprops = [pvt.oil_properties(x, T, api, gg, rsb) for x in p]\nBo = np.array([x['Bo_rb_STB'] for x in props]); Rs = np.array([x['Rs_scf_STB'] for x in props])\nBg = np.array([pvt.gas_fvf(x, T, pvt.z_factor(x, T, gg), unit='bbl/scf') for x in p])\nN_true = 30e6\nRp = np.array([560, 700, 900, 1150, 1400, 1700])\nEo = (Bo - Bo[0]) + (Rs[0] - Rs) * Bg\nNp = N_true * Eo / (Bo + (Rp - Rs) * Bg)\nterms = res.havlena_odeh_terms(p, Np, Rp, Bo, Rs, Bg, Bo[0], Rs[0], Bg[0])\nfit = res.ooip_havlena_odeh(terms['F'], terms['Et'])\nprint(f\"N recovered = {fit['N_STB']/1e6:.2f} MMSTB (true 30.00), r² = {fit['r2']:.4f}\")",
    "md:## 6. Waterflood: Welge tangent and breakthrough",
    "for mu_o in (1, 3, 10, 30):\n    w = res.welge_tangent(mu_w=0.5, mu_o=mu_o, swc=0.2, sor=0.25)\n    print(f\"μo={mu_o:>3} cp  Swf={w['Swf']:.3f}  PV at breakthrough={w['PVi_bt']:.3f}  Ed={w['Ed_bt']:.3f}\")",
    "md:## 7. Aquifer influx: van Everdingen-Hurst compared with Fetkovich",
    "t = [0, 182.5, 365, 547.5, 730, 912.5, 1095]\np = [3000, 2956, 2917, 2877, 2844, 2811, 2791]\naq = dict(k=200, porosity=0.2, mu_w=0.55, ct=7e-6, re=9200, h=100, theta_deg=140)\nveh = res.influx_van_everdingen_hurst(t, p, **aq)\nfet = res.influx_fetkovich(t, p, ra=46000, **aq)\nfor ti, a, b in zip(t, veh['We_rb'], fet['We_rb']):\n    print(f'{ti:7.1f} d   VEH {a/1e3:8.1f} Mbbl   Fetkovich {b/1e3:8.1f} Mbbl')",
    "md:## 8. Carter-Tracy aquifer (no superposition needed)",
    "ct = res.influx_carter_tracy(t, p, **aq)\nprint([round(x / 1e3) for x in ct['We_rb']], 'Mbbl')",
    "md:## 9. Relative permeability tables for the simulator",
    "print(res.eclipse_swof(res.swof_table(swc=0.2, sor=0.25, nw=2.5, no=2.0, n_rows=10, pc_max=4)))\nprint(res.eclipse_sgof(res.sgof_table(swc=0.2, sgc=0.05, sorg=0.15, n_rows=8)))",
    "md:## 10. Heterogeneity: Dykstra-Parsons and Lorenz",
    "k_layers = [320, 150, 85, 40, 18, 7]\nh_layers = [8, 12, 10, 15, 9, 6]\nprint('V =', round(res.dykstra_parsons_coefficient(k_layers), 3), '  Lorenz =', round(res.lorenz_coefficient(k_layers, h_layers), 3))",
    "md:## 11. Stiles layered waterflood",
    "st = res.stiles_waterflood(k_layers, h_layers, mobility_ratio_factor=2.0, swi=0.25, sor=0.25)\nfor k, rf, fw in zip(st['layer_k_md'], st['recovery_factor_OOIP'], st['water_cut']):\n    print(f'layer {k:5.0f} md broken through: RF {rf:.3f}, water cut {fw:.3f}')",
    "md:## 12. Muskat prediction of solution-gas drive",
    "from petrokit import pvt as _pvt\npb = _pvt.bubble_point_standing(650, 0.75, 35, 200)\nmk = res.muskat_depletion(pi=pb, p_end=500, T=200, api=35, gamma_g=0.75, Rsb=650, swi=0.25, n_steps=40)\nfig, ax = plt.subplots(1, 2, figsize=(10, 3.6))\nax[0].plot(mk['p_psia'], mk['Np_over_N']); ax[0].invert_xaxis(); ax[0].set_xlabel('p, psia'); ax[0].set_ylabel('Np/N')\nax[1].plot(mk['p_psia'], mk['GOR_scf_STB']); ax[1].invert_xaxis(); ax[1].set_xlabel('p, psia'); ax[1].set_ylabel('GOR, scf/STB')\nplt.tight_layout(); plt.show()\nprint(f\"recovery at 500 psia: {mk['Np_over_N'][-1]:.1%}\")"
]

ADE = [
    "md:# Drilling engineering\n\n"
    "Hydrostatics, mud weighting, well control, hydraulics, bit hydraulics and pore/fracture "
    "pressure with `petrokit.drilling`. The input values are illustrative.",
    "from petrokit import drilling as dr",
    "md:## 1. Hydrostatics and buoyancy",
    "print(f'10.5 ppg mud at 9,500 ft: {dr.hydrostatic_pressure(10.5, 9500):.0f} psi')\nprint(f'buoyancy factor in 10.5 ppg mud: {dr.buoyancy_factor(10.5):.3f}')",
    "md:## 2. Weighting up 900 bbl of 10.5 ppg mud to 12.0 ppg with barite",
    "for fixed in (False, True):\n    r = dr.barite_to_weight_up(900, 10.5, 12.0, final_volume_fixed=fixed)\n    print('final volume fixed' if fixed else 'volume grows    ', {k: round(v, 1) for k, v in r.items()})",
    "md:## 3. Kick analysis\nShut in at 11,200 ft TVD with 11.0 ppg mud: SIDPP 420 psi, SICP 610 psi, pit gain 22 bbl, 8.5 in hole, 6.5 in drill collars.",
    "cap = dr.annular_capacity(8.5, 6.5)\nLk = dr.kick_length_from_volume(22, cap)\nprint(f'kick height       {Lk:.0f} ft')\nprint('kick fluid       ', dr.kick_density(11.0, sicp=610, sidpp=420, kick_length=Lk))\nprint(f'formation pressure {dr.formation_pressure_from_kick(11.0, 420, 11200):.0f} psi')\nprint(f'kill mud weight    {dr.kill_mud_weight(11.0, 420, 11200):.2f} ppg')",
    "md:## 4. Circulating system: Bingham plastic losses and ECD\n12 ppg mud, PV 22 cp, YP 14 lbf/100ft², 420 gpm.",
    "pipe = dr.bingham_pipe_loss(420, d=3.826, rho=12, pv=22, yp=14, length=10500)\nann = dr.bingham_annulus_loss(420, d_hole=8.5, d_pipe=4.5, rho=12, pv=22, yp=14, length=10500)\nprint('drill pipe:', pipe['regime'], f\"{pipe['dp_psi']:.0f} psi\")\nprint('annulus:   ', ann['regime'], f\"{ann['dp_psi']:.0f} psi\")\nprint(f\"ECD at TD: {dr.ecd(12, ann['dp_psi'], 10500):.2f} ppg\")",
    "md:## 5. Bit hydraulics: three 13/32 nozzles",
    "dr.bit_hydraulics(420, 12, [13, 13, 13], bit_diameter_in=8.5, pump_pressure_psi=3200)",
    "md:## 5b. Optimum flow rate and nozzles (max hydraulic horsepower)\nPump limit 4,000 psi; parasitic loss measured 1,450 psi at 400 gpm.",
    "dr.optimize_bit_hydraulics(p_max=4000, q_ref=400, dp_parasitic_ref=1450, rho=12, q_min=350, q_max=600)",
    "md:## 5c. Rheology from Fann readings: Bingham compared with power law",
    "f = dr.fann_rheology(theta600=62, theta300=40)\nprint(f)\nprint('power-law annulus:', dr.power_law_annulus_loss(420, 8.5, 4.5, 12, f['n'], f['K_eqcp'], 10500)['dp_psi'])",
    "md:## 6. Pore pressure from sonic (Eaton) and fracture gradient",
    "pp = dr.eaton_pore_pressure(depth=11000, observed=118, normal=92)\nfg = dr.fracture_gradient_eaton(pp['gradient_psi_ft'], poisson=0.33, overburden_grad=0.98)\nprint(f\"pore pressure {pp['emw_ppg']:.2f} ppg, fracture gradient {fg['emw_ppg']:.2f} ppg\")",
    "md:## 7. Casing check: 9-5/8 in 47 lb/ft N-80 (API 5C3)",
    "dr.casing_design_check(9.625, 0.472, 'N80', collapse_load_psi=3900, burst_load_psi=5600, tension_load_lbf=480000)",
    "md:## 8. Directional survey (minimum curvature) and a build-and-hold design",
    "import numpy as np\nmd = [0, 2000, 2300, 2600, 2900, 3200, 3500, 4500, 6000]\ninc = [0, 0, 6, 12, 18, 24, 28, 28, 28]\nazi = [0, 0, 40, 41, 42, 42, 43, 43, 43]\nt = dr.survey_trajectory(md, inc, azi)\nprint('    MD      TVD    North     East   DLS')\nfor row in zip(md, t['tvd'], t['north'], t['east'], t['dls_deg_100ft']):\n    print('{:6.0f} {:8.1f} {:8.1f} {:8.1f} {:5.2f}'.format(*row))\nprint('closure', round(t['closure_ft'], 1), 'ft at', round(t['closure_azimuth_deg'], 1), 'deg')\ndr.build_hold_profile(kop=2000, build_rate_deg_100ft=2.0, target_tvd=10000, target_departure=3000)",
    "md:## 9. Primary cement job: 9-5/8 in casing in 12-1/4 in hole, 3,000 ft of annulus, 30% excess",
    "dr.cement_volume(12.25, 9.625, 8.681, annular_length_ft=3000, excess=0.3)",
    "md:## 10. Kill sheet (wait-and-weight)",
    "ks = dr.kill_sheet(tvd=11200, mud_ppg=11.0, sidpp=420, sicp=610, scr_pressure=750, pump_output_bbl_stk=0.102, string_volume_bbl=195, annulus_volume_bbl=640)\n{k: (round(v, 1) if isinstance(v, float) else v) for k, v in ks.items() if not k.startswith('schedule')}",
    "md:## 11. Kick tolerance and surge/swab",
    "print(dr.kick_tolerance(shoe_tvd=6000, well_tvd=11200, frac_gradient_ppg=15.2, mud_ppg=11.0, kick_intensity_ppg=0.5, hole_diameter_in=8.5, pipe_od_in=5))\nprint(dr.surge_swab_pressure(pipe_speed_ft_min=90, d_hole=8.5, d_pipe_od=5, d_pipe_id=4.276, rho=11, pv=22, yp=14, length=11000, depth_tvd=11200))",
    "md:## 12. Torque and drag along the survey (soft string)",
    "md = [0, 2000, 2300, 2600, 2900, 3200, 3500, 4500, 6000]\nfor mode in ('pickup', 'slackoff', 'rotating'):\n    r = dr.torque_drag(md, [0, 0, 6, 12, 18, 24, 28, 28, 28], [0, 0, 40, 41, 42, 42, 43, 43, 43], pipe_weight_lb_ft=21.9, pipe_od_in=6.5, mud_ppg=11, friction_factor=0.25, mode=mode)\n    print(f\"{mode:9s} hook load {r['hook_load_lbf']:8.0f} lbf   torque {r['surface_torque_ftlbf']:6.0f} ft-lbf\")",
    "md:## 13. Hole cleaning (Moore slip velocity)",
    "f = dr.fann_rheology(60, 40)\nfor q, dh in ((420, 8.5), (650, 12.25), (900, 17.5)):\n    c = dr.cuttings_slip_velocity(q, dh, 5.0, 10.5, f['n'], f['K_eqcp'])\n    print(f\"{dh:5.2f} in hole, {q} gpm: transport ratio {c['transport_ratio']:.2f}\")",
    "md:## 14. Triaxial check of the production casing",
    "tri = dr.triaxial_stress(od=7.0, wall=0.362, p_internal=6500, p_external=3000, axial_force_lbf=250000, yield_psi=80000)\nprint('VME inner wall:', round(tri['inner']['vme_psi']), 'psi;  triaxial SF:', round(tri['SF_triaxial'], 2))"
]

PRODUCTION = [
    "md:# Production engineering\n\nMultiphase flow in tubing (Beggs-Brill), nodal analysis, chokes, liquid loading, decline curves and gas-well deliverability with `petrokit.production`. The input values are illustrative.",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import production as pr",
    "md:## 1. Tubing pressure traverse\n1,200 STB/d, GOR 700 scf/STB, 25% water cut, 2-7/8 in tubing (2.441 in ID), 8,500 ft, 250 psia wellhead.",
    "well = dict(p_wh=250, gor=700, api=35, gamma_g=0.75, T_wh=110, T_bh=210, depth=8500, d_in=2.441, water_cut=0.25)\nr = pr.tubing_pressure_traverse(q_oil=1200, **well)\nprint(f\"pwf = {r['pwf_psia']:.0f} psia; flow patterns: {sorted(set(r['pattern']))}\")\nplt.plot(r['p_psia'], r['depth_ft']); plt.gca().invert_yaxis(); plt.xlabel('p, psia'); plt.ylabel('depth, ft'); plt.title('Pressure traverse'); plt.show()",
    "md:## 2. Nodal analysis and tubing-size sensitivity",
    "for d in (1.995, 2.441, 2.992):\n    n = pr.nodal_analysis(p_avg=3400, J=2.2, pb=2600, d_in=d, **{k: v for k, v in well.items() if k != 'd_in'})\n    print(f\"tubing ID {d} in: q = {n['q_op_STB_d']:.0f} STB/d at pwf {n['pwf_op_psia']:.0f} psia\")",
    "md:## 3. Choke performance (critical flow)",
    "for m in ('gilbert', 'ros', 'baxendell', 'achong'):\n    print(f\"{m:10s} p_wh = {pr.choke_wellhead_pressure(1200, 900, 28, m):6.0f} psia\")",
    "md:## 4. Gas-well liquid loading (Turner)",
    "from petrokit.pvt import z_factor, gas_density\np, T = 400, 120\nz = z_factor(p, T, 0.65)\nv = pr.critical_unloading_velocity(rho_l=67, rho_g=gas_density(p, T, 0.65, z), sigma=60)\nprint(f'critical velocity {v:.1f} ft/s -> minimum rate {pr.critical_gas_rate(p, T, z, 2.441, v):.2f} MMscf/d')",
    "md:## 5. Decline-curve analysis: fit, forecast, EUR",
    "rng = np.random.default_rng(1)\nt = np.arange(0, 720, 30.0)\nq = np.asarray(pr.arps_rate(t, 900, 0.0035, 0.8)) * np.exp(rng.normal(0, 0.03, t.size))\nfit = pr.fit_arps(t, q)\nprint(fit)\neur = pr.arps_eur(fit['qi'], fit['Di'], fit['b'], q_limit=30)\nprint(f\"EUR to 30 STB/d: {eur['EUR']/1e3:.0f} MSTB after {eur['t_limit_days']/365.25:.1f} years\")\ntt = np.linspace(0, eur['t_limit_days'], 300)\nplt.semilogy(t, q, 'o', tt, pr.arps_rate(tt, fit['qi'], fit['Di'], fit['b'])); plt.xlabel('days'); plt.ylabel('STB/d'); plt.show()",
    "md:## 6. Gas-well deliverability from a four-point test",
    "pwf = [3150, 2900, 2550, 2100]; qg = [2100, 3900, 5800, 7600]\nprint('back-pressure:', pr.backpressure_fit(3400, pwf, qg))\nprint('LIT:          ', pr.lit_fit(3400, pwf, qg))",
    "md:## 7. Dry-gas well bottom-hole pressure (average T and z)",
    "for q in (500, 3000, 8000):\n    r = pr.gas_well_flowing_bhp(p_wh=900, q_gas=q, md=10500, tvd=10000, d_in=2.441, gamma_g=0.68, T_wh=110, T_bh=240)\n    print(f\"{q:5d} Mscf/d -> pwf {r['pwf_psia']:6.0f} psia\")",
    "md:## 8. Continuous gas-lift design",
    "g = pr.gas_lift_design(p_avg=2600, J=3.0, q_target=1000, p_wh=150, gor_formation=300, api=32, gamma_g=0.75, T_wh=100, T_bh=200, depth=8000, d_in=2.992, p_inj_surface=1200, water_cut=0.5)\nprint({k: round(v, 1) for k, v in g.items() if isinstance(v, float)})\nplt.plot(g['tubing_lower']['p_psia'], g['tubing_lower']['depth_ft'], label='below injection (formation GOR)')\nplt.plot(g['tubing_upper']['p_psia'], g['tubing_upper']['depth_ft'], label='above injection (total GOR)')\nplt.plot(g['casing']['p_psia'], g['casing']['depth_ft'], label='casing gas')\nplt.gca().invert_yaxis(); plt.xlabel('p, psia'); plt.ylabel('depth, ft'); plt.legend(); plt.show()",
    "md:## 9. ESP sizing (total dynamic head)",
    "pr.esp_design(q_liquid=2000, p_avg=2500, J=3.0, pump_depth=6500, perf_depth=7000, p_wh=150, fluid_sg=1.03, tubing_id_in=2.992, head_per_stage_ft=25, hp_per_stage=0.25)",
    "md:## 10. Modified hyperbolic decline for a tight well",
    "tt = np.linspace(0, 365 * 20, 400)\nplt.semilogy(tt / 365, pr.modified_hyperbolic_rate(tt, 1000, 0.01, 1.3, 0.0002), label='modified hyperbolic')\nplt.semilogy(tt / 365, pr.arps_rate(tt, 1000, 0.01, 1.3), '--', label='pure hyperbolic b=1.3')\nplt.xlabel('years'); plt.ylabel('STB/d'); plt.legend(); plt.show()\nprint('20-yr cumulative, MSTB:', round(pr.modified_hyperbolic_cumulative(7300, 1000, 0.01, 1.3, 0.0002) / 1e3))",
    "md:## 11. Hagedorn-Brown compared with Beggs-Brill",
    "for q in (300, 1200, 3000):\n    bb = pr.tubing_pressure_traverse(q_oil=q, **well)['pwf_psia']\n    hb = pr.tubing_pressure_traverse(q_oil=q, method='hagedorn_brown', **well)['pwf_psia']\n    print(f'{q:5d} STB/d   Beggs-Brill {bb:6.0f} psia   Hagedorn-Brown {hb:6.0f} psia')",
    "md:## 12. Unloading-valve spacing for the gas-lift design",
    "v = pr.gas_lift_valve_spacing(p_kickoff_surface=1100, p_wh=150, kill_fluid_gradient=0.465, unloading_gradient=0.12, injection_depth=g['injection_depth_ft'])\nfor i, (z, pc, pt) in enumerate(zip(v['valve_depths_ft'], v['casing_pressures_psia'], v['tubing_pressures_psia']), 1):\n    print(f'valve {i}: {z:6.0f} ft   casing {pc:6.0f} psia   tubing {pt:6.0f} psia')",
    "md:## 13. Jones-Blount-Glaze: is the completion causing turbulence?",
    "print(pr.jones_blount_glaze_fit(3000, [2780, 2520, 2160], [420, 790, 1180]))"
]

WELL_TEST = [
    "md:# Pressure-transient analysis\n\nA synthetic drawdown followed by a buildup, generated with superposition, then analysed with semilog, Horner and derivative methods using `petrokit.well_test`. The data were generated with k = 35 md and skin = 4, so the results can be checked against these values.",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import well_test as wt",
    "res = dict(mu=0.8, Bo=1.25, k=35.0, h=40.0, porosity=0.16, ct=12e-6, rw=0.35)\npi, q, tp, skin = 4500.0, 600.0, 500.0, 4.0\ndt = np.geomspace(0.01, 200, 70)\npwf_shut = wt.superposition_pwf(tp, [q], [0], pi=pi, skin=skin, **res)\nrng = np.random.default_rng(3)\npws = np.array([wt.superposition_pwf(tp + x, [q, 0], [0, tp], pi=pi, skin=skin, **res) for x in dt]) + rng.normal(0, 0.3, dt.size)",
    "md:## Horner analysis (automatic radial-flow window)",
    "fluid = {k: res[k] for k in ('mu', 'Bo', 'h', 'porosity', 'ct', 'rw')}\nh = wt.horner_analysis(dt, pws, tp, pwf_shut, q, **fluid)\n{k: round(v, 3) if isinstance(v, float) else v for k, v in h.items()}",
    "md:## Log-log diagnostic plot with the Bourdet derivative",
    "te = np.array([wt.agarwal_equivalent_time(x, tp) for x in dt])\nd = wt.bourdet_derivative(te, pws - pwf_shut, L=0.15)\nplt.loglog(te, pws - pwf_shut, 'o', ms=3, label='Δp')\nplt.loglog(te, d['derivative'], 's', ms=3, label=\"Δp' (Bourdet)\")\nplt.xlabel('equivalent time, h'); plt.ylabel('psi'); plt.legend(); plt.title('Buildup diagnostic'); plt.show()",
    "md:## Gas well: real-gas pseudo-pressure",
    "tab = wt.pseudo_pressure_table(p_max=5000, T=220, gamma_g=0.68, n_points=8)\nfor p, m in zip(tab['p_psia'], tab['m_psia2_cp']):\n    print(f'{p:7.0f} psia   m(p) = {m:.4e} psia²/cp')",
    "md:## Automatic type-curve match (wellbore storage + skin)\nA drawdown with storage, matched by non-linear regression of k, skin and C.",
    "kw = dict(q=500, mu=1.0, Bo=1.2, h=50, porosity=0.15, ct=1e-5, rw=0.3)\nt = np.geomspace(0.001, 100, 60)\ndp = np.array(wt.wbs_skin_pressure(t, k=25, skin=3, C=0.02, **kw)) * np.exp(rng.normal(0, 0.01, t.size))\nfit = wt.fit_wbs_skin(t, dp, **kw)\nprint({k: round(v, 4) for k, v in fit.items() if k != 'dp_model'})\nplt.loglog(t, dp, 'o', ms=3, label='data'); plt.loglog(t, fit['dp_model'], label='match'); plt.xlabel('h'); plt.ylabel('Δp, psi'); plt.legend(); plt.show()",
    "md:## Sealing fault: the semilog slope doubles",
    "tt = np.geomspace(0.01, 1000, 80)\np_f = [wt.pressure_with_sealing_fault(x, q=500, pi=4000, mu=1, Bo=1.2, k=50, h=40, porosity=0.2, ct=1e-5, rw=0.3, fault_distance=300) for x in tt]\nplt.semilogx(tt, p_f); plt.xlabel('h'); plt.ylabel('pwf, psia'); plt.title('Drawdown near a fault 300 ft away'); plt.show()",
    "md:## Closed reservoir and dual porosity: model and automatic match",
    "tt = np.geomspace(0.01, 2000, 60)\ndp_c = wt.model_pressure(tt, k=30, skin=2, C=0.01, model='closed_circle', re=1500, **kw)\nfc = wt.fit_model(tt, dp_c, model='closed_circle', re0=800, **kw)\nprint({k: round(v, 4) for k, v in fc.items() if isinstance(v, float)})\ndp_d = wt.model_pressure(tt, k=30, skin=1, C=0.005, model='dual_porosity', omega=0.05, lam=1e-6, **kw)\nfd = wt.fit_model(tt, dp_d, model='dual_porosity', **kw)\nprint({k: (round(v, 4) if v > 1e-3 else v) for k, v in fd.items() if isinstance(v, float)})\nfor y, lab in ((dp_c, 'closed circle'), (dp_d, 'dual porosity')):\n    der = wt.bourdet_derivative(tt, y)['derivative']\n    plt.loglog(tt, der, label=lab + \" (derivative)\")\nplt.xlabel('h'); plt.ylabel('psi'); plt.legend(); plt.title('Diagnostic derivative signatures'); plt.show()"
]

PETRO = [
    "md:# Petrophysics: LAS quick-look\n\nRead a LAS file, compute shale volume, porosity, water saturation and permeability, apply cutoffs and report net pay with `petrokit.petrophysics`. The LAS file is synthetic (`examples/data/synthetic_well.las`).",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import petrophysics as pp",
    "las = pp.read_las('data/synthetic_well.las')\nc = las['curves']\nprint(las['well']['WELL'], list(c), len(c['DEPT']), 'samples')",
    "md:## Pickett-style check of Rw in the water sand (Rwa)",
    "z = np.array(c['DEPT'])\nwater = (z > 8125) & (z < 8175)\nphi = np.array(pp.porosity_neutron_density(np.array(c['NPHI'])[water], pp.porosity_density(np.array(c['RHOB'])[water])))\nprint(f\"median Rwa in water sand = {np.median(pp.rwa(np.array(c['RT'])[water], phi)):.3f} ohm·m\")",
    "md:## Full quick-look with three saturation models",
    "for m in ('archie', 'simandoux', 'indonesia'):\n    s = pp.quicklook(c['DEPT'], c['GR'], c['RT'], c['RHOB'], c['NPHI'], rw=0.05, sw_method=m)['summary']\n    print(f\"{m:10s} net pay {s['net_pay_ft']:5.1f} ft  phi {s['phi_avg_pay']:.3f}  Sw {s['sw_avg_pay']:.3f}  HCPV {s['hcpv_ft']:.2f} ft\")",
    "r = pp.quicklook(c['DEPT'], c['GR'], c['RT'], c['RHOB'], c['NPHI'], rw=0.05)\nfig, axs = plt.subplots(1, 3, figsize=(8, 6), sharey=True)\naxs[0].plot(c['GR'], z, 'g', lw=0.7); axs[0].set_xlabel('GR')\naxs[1].plot(r['phie'], z, lw=0.7); axs[1].set_xlabel('φe')\naxs[2].plot(r['sw'], z, lw=0.7); axs[2].fill_betweenx(z, 0, 1, where=r['net_pay'], alpha=0.3, color='orange'); axs[2].set_xlabel('Sw')\naxs[0].invert_yaxis(); plt.show()",
    "md:## Pickett regression: m and Rw\nPickett needs a water zone with a spread of porosity; the synthetic sand above has nearly constant porosity, so a separate synthetic water-bearing interval is used (Rw = 0.045, m = 2.15).",
    "phi_w = np.random.default_rng(5).uniform(0.08, 0.30, 40)\nrt_w = 0.045 / phi_w**2.15 * np.exp(np.random.default_rng(6).normal(0, 0.05, 40))\nprint(pp.pickett_fit(rt_w, phi_w))",
    "md:## Waxman-Smits (clay-bound conductivity)",
    "B = pp.juhasz_b(temp_c=85, rw=0.05)\nfor qv in (0.0, 0.1, 0.3):\n    print(f'Qv={qv}: Sw = {pp.waxman_smits_sw(rt=20, phi=0.2, rw=0.05, qv=qv, B=B):.3f}')",
    "md:## Dual-water saturation and depth matching",
    "print('dual water Swt:', round(pp.dual_water_sw(rt=12, phi_t=0.22, rw=0.05, rwb=0.25, swb=0.15), 3))\nshifted = np.interp(z - 2.5, z, np.nan_to_num(np.array(c['GR'], float)))\nprint(pp.depth_match(z, np.nan_to_num(np.array(c['GR'], float)), z, shifted, max_shift=10))"
]

RTA_ECON = [
    "md:# Rate transient analysis and well economics\n\nA boundary-dominated oil well produced at declining flowing pressure, analysed with `petrokit.rta`; then a monthly cash-flow model, breakeven price and tornado with `petrokit.economics`. The production data are synthetic and were generated with OOIP = 2.0 MMSTB, which the analysis should recover.",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import rta, economics as ec",
    "N, ct, b, pi = 2e6, 1.5e-5, 1.0, 4000.0\nt = np.linspace(0, 1000, 201)\npwf = 1500 + 300 * np.exp(-t / 300)\nq = np.zeros_like(t); Np = np.zeros_like(t)\nq[0] = (pi - pwf[0]) / b\nfor i in range(1, len(t)):\n    dt = t[i] - t[i - 1]\n    q[i] = (pi - (Np[i - 1] + 0.5 * q[i - 1] * dt) / (N * ct) - pwf[i]) / (b + 0.5 * dt / (N * ct))\n    Np[i] = Np[i - 1] + 0.5 * (q[i - 1] + q[i]) * dt\nrng = np.random.default_rng(2)\nq_obs = q[1:] * np.exp(rng.normal(0, 0.01, t.size - 1))\nt, pwf, Np = t[1:], pwf[1:], rta.cumulative_production(np.r_[0, t[1:]], np.r_[q[0], q_obs])[1:]",
    "md:## Flowing material balance: oil in place without shutting the well in",
    "f = rta.flowing_material_balance(q_obs, pwf, Np, pi, ct)\nprint(f\"OOIP = {f['N_STB']/1e6:.2f} MMSTB, PI = {f['PI_STB_d_psi']:.3f} STB/d/psi, r² = {f['r2']:.4f}\")\nplt.plot(f['x'], f['y'], 'o', ms=3); xs = np.linspace(0, f['N_STB'], 10); plt.plot(xs, f['PI_STB_d_psi'] * (1 - xs / f['N_STB']))\nplt.xlabel('Np / (ct Δp), STB'); plt.ylabel('q / Δp, STB/d/psi'); plt.title('Flowing material balance'); plt.show()",
    "md:## Blasingame diagnostics",
    "bl = rta.blasingame_variables(t, q_obs, pwf, pi, Np)\nplt.loglog(bl['tc'], bl['q_over_dp'], '.', label='q/Δp')\nplt.loglog(bl['tc'], bl['q_over_dp_integral'], label='integral')\nplt.loglog(bl['tc'], [np.nan if v is None else v for v in bl['q_over_dp_integral_derivative']], label='integral derivative')\nplt.xlabel('material-balance time, days'); plt.legend(); plt.show()",
    "md:## Linear flow in a fractured tight well: xf√k from the √t plot",
    "th = np.geomspace(1, 2000, 40)\nkw = dict(Bo=1.2, mu=0.5, h=100, porosity=0.08, ct=1e-5)\ndp = [rta.linear_flow_pressure(x, 200, k=0.001, xf=300, **kw) for x in th]\nprint(rta.linear_flow_analysis(th, dp, [200] * 40, **kw))",
    "md:## Well economics: 20-year monthly cash flow",
    "oil = ec.monthly_volumes_from_arps(qi=800, Di_annual_nominal=1.2, b=1.1, months=240)\ngas = ec.monthly_volumes_from_arps(qi=1500, Di_annual_nominal=1.2, b=1.1, months=240)\nw = ec.well_cashflow(oil, gas, water_bbl=np.array(oil) * 0.5, oil_price=70, gas_price=3, ngl_yield_bbl_per_mmscf=80, capex=8e6, working_interest=1.0, net_revenue_interest=0.8)\n{k: (round(v, 3) if isinstance(v, float) else v) for k, v in w['summary'].items()}",
    "plt.plot(np.array(w['month']) / 12, np.array(w['cumulative_cash_flow']) / 1e6)\nplt.axhline(0, color='gray', lw=0.8); plt.xlabel('years'); plt.ylabel('cumulative cash flow, $MM'); plt.title('Payout'); plt.show()",
    "md:## Breakeven oil price and tornado",
    "print('breakeven oil price: $%.2f/bbl' % ec.breakeven_oil_price(oil, gas, options={'capex': 8e6, 'water_bbl': np.array(oil) * 0.5}))\nt_ = ec.cashflow_tornado(oil, gas, change=0.2)\nfor bar in t_['bars']:\n    print(f\"{bar['variable']:22s} NPV {bar['NPV_low']/1e6:6.2f} to {bar['NPV_high']/1e6:6.2f} $MM\")",
]

if __name__ == "__main__":
    for name, cells in [("01_pvt", MCCAIN), ("02_reservoir", AHMED), ("03_production", PRODUCTION),
                        ("04_drilling", ADE), ("05_well_test", WELL_TEST), ("06_petrophysics", PETRO),
                        ("07_rta_economics", RTA_ECON)]:
        nbf.write(nb(cells), OUT / f"{name}.ipynb")
        print("wrote", name)
