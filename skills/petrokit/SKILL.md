---
name: petrokit
description: Run petroleum engineering calculations with the tested petrokit library rather than by hand. Covers PVT and z-factor, simulator PVT and relative permeability tables, OOIP, IPR, material balance, aquifer influx, Beggs-Brill and Hagedorn-Brown VLP, nodal analysis, gas lift, ESP, chokes, decline curves, gas wells, drilling hydraulics, kill sheet, kick tolerance, casing design, torque and drag, directional surveys, cementing, Horner, derivative and type-curve well-test analysis, rate transient analysis, LAS log interpretation and well economics (NPV, IRR, payout, breakeven).
---

# petrokit: petroleum engineering calculations

Use the `petrokit` Python library, or its MCP tools, for every calculation it
covers. Do not perform engineering arithmetic manually; the library checks
units and is tested against published values.

## Setup

```bash
pip install petrokit
```

When the petrokit MCP server is connected, call its tools (for example
`pvt_z_factor`, `production_nodal_analysis` or `drilling_collapse_rating`)
rather than running Python. The arguments are identical.

## Procedure

1. List the known quantities with their units. petrokit uses oilfield units:
   psia, °F, ft, md, cp, STB/d, rb/STB, scf/STB, ppg, gpm, in and lbf/100 ft²,
   with hours for well tests and days for decline and aquifer calculations.
   Gas FVF in material balance is in rb/scf.
2. Pass SI inputs as pint quantities. They are converted automatically:
   ```python
   from petrokit import Q_
   from petrokit.drilling import hydrostatic_pressure
   hydrostatic_pressure(Q_(1.44, "g/cm**3"), Q_(3000, "m"))  # result in psi
   ```
3. Use the method the user names. When no method is named, use the defaults
   below and state which one was used.
4. Report the method and equation (given in each docstring), the inputs and the
   result with units. Check that the result is physically reasonable: z between
   about 0.3 and 1.2, Bo above 1, kill mud heavier than the current mud, Sw
   between 0 and 1, and safety factors above the design factors.
5. For measured data (well-test pressures, production history, LAS logs), load
   the data and pass complete arrays; the analysis functions accept lists.
6. When a step is outside the library, say so and perform it in plain Python,
   clearly identified as such.

## Default methods

- Gas: Sutton pseudo-criticals, Wichert-Aziz correction when H2S or CO2 is
  given, DAK z-factor and LGE viscosity.
- Oil: Standing pb, Rs and Bo, Beggs-Robinson viscosity and Vasquez-Beggs above
  the bubble point (`pvt.oil_properties`).
- Water: McCain Bw.
- Inflow: composite IPR, linear above pb and Vogel below.
- Outflow: Beggs-Brill with the Payne correction
  (`production.tubing_pressure_traverse`); find the operating point with
  `production.nodal_analysis`. Beggs-Brill applies to deviated wells.
  Hagedorn-Brown is an alternative for vertical oil wells; compare the two when
  the user asks about the uncertainty of the answer.
- Decline: `production.fit_arps` on the rate history, followed by `arps_eur`.
- Well testing: `well_test.horner_analysis` for a buildup or
  `semilog_drawdown_analysis` for a drawdown. The radial-flow window is chosen
  from the Bourdet derivative unless the user supplies one. Always present the
  derivative.
- Well-test model matching: `well_test.fit_model` with `"infinite"`,
  `"closed_circle"` or `"dual_porosity"` when wellbore storage or boundaries
  obscure the semilog straight line. Select the model from the derivative shape
  (a dip indicates dual porosity; a late unit slope indicates a closed boundary)
  and report the fitted parameters with the RMS error of the match.
- Aquifers: van Everdingen-Hurst for history matching and Fetkovich for quick
  forecasts.
- Drilling hydraulics: power law when Fann readings are given
  (`drilling.fann_rheology`), Bingham plastic otherwise.
- Casing: API 5C3 ratings and `casing_design_check` with design factors of
  1.125 (collapse), 1.1 (burst) and 1.8 (tension).
- Artificial lift: `production.gas_lift_design` and `production.esp_design`.
  Report an infeasible case with its stated reason rather than forcing a value.
- Simulator input: `pvt.black_oil_table` followed by `eclipse_pvto` or
  `eclipse_pvdg`; `reservoir.swof_table` followed by `eclipse_swof`.
- Well control: `drilling.kill_sheet` and `kick_tolerance`. For torque and drag,
  use friction factors of 0.2 in cased hole and 0.3 in open hole unless given.
- Rate transient analysis: compute `rta.material_balance_time`, then use
  `rta.flowing_material_balance` for oil in place and productivity index in
  boundary-dominated flow, `rta.blasingame_variables` or `npi_variables` for
  diagnostics, and `rta.linear_flow_analysis` for fractured tight wells.
- Economics: `economics.monthly_volumes_from_arps` followed by
  `economics.well_cashflow`, with monthly mid-period discounting at 10 percent
  unless another rate is given. Report NPV, IRR, payout and the main assumptions
  (prices, WI and NRI, taxes, opex and capex). For investment decisions, add
  `breakeven_oil_price` and `cashflow_tornado`.
- Logs: `petrophysics.read_las` followed by `petrophysics.quicklook`, which uses
  Larionov tertiary Vsh, neutron-density porosity, Simandoux Sw and cutoffs of
  Vsh ≤ 0.4, φ ≥ 0.08 and Sw ≤ 0.6. Ask for Rw when it is not known. An Rwa
  estimate from a clean water-bearing sand is an acceptable fallback.

## Function index

<!-- BEGIN FUNCTION INDEX (generated by scripts/gen_skill_index.py) -->

### `petrokit.pvt`: PVT

- `api_to_sg(api)`: Oil specific gravity (water = 1) from API gravity.
- `black_oil_table(T, api, gamma_g, Rsb, p_max, n_sat, n_undersat, method)`: Black-oil table from correlations.
- `bubble_point_al_marhoun(Rs, gamma_g, api, T)`: Bubble-point pressure, Al-Marhoun (1988), psia (Middle East crudes).
- `bubble_point_glaso(Rs, gamma_g, api, T)`: Bubble-point pressure, Glaso (1980), psia.
- `bubble_point_petrosky_farshad(Rs, gamma_g, api, T)`: Bubble-point pressure, Petrosky & Farshad (1993), psia (Gulf of Mexico crudes).
- `bubble_point_standing(Rs, gamma_g, api, T)`: Bubble-point pressure, Standing (1947), psia.
- `bubble_point_vasquez_beggs(Rs, gamma_g, api, T)`: Bubble-point pressure, Vasquez & Beggs (1980) inverted, psia.
- `dead_oil_viscosity_beggs_robinson(api, T)`: Dead (gas-free) oil viscosity, Beggs & Robinson (1975), cp.
- `eclipse_pvdg(table)`: ECLIPSE ``PVDG`` keyword (FIELD: p psia, Bg rb/Mscf, μg cp) from :func:`black_oil_table` (rows with p > 14.7 psia).
- `eclipse_pvto(table)`: ECLIPSE ``PVTO`` keyword (FIELD: Rs Mscf/STB, p psia, Bo rb/STB, μ cp) from :func:`black_oil_table`. Undersaturated rows hang off the last (bubble-point) record.
- `eclipse_pvtw(p_ref, T, salinity_wt_pct)`: ECLIPSE ``PVTW`` keyword from McCain water correlations (p_ref psia, Bw rb/STB, cw 1/psi, μw cp, viscosibility 0).
- `gas_compressibility(p, T, gamma_g, y_h2s, y_co2)`: Isothermal gas compressibility cg = 1/p - (1/z)(dz/dp), 1/psi.
- `gas_density(p, T, gamma_g, z)`: Gas density from the real-gas law, lbm/ft3.
- `gas_fvf(p, T, z, unit)`: Gas formation volume factor Bg.
- `gas_properties(p, T, gamma_g, y_h2s, y_co2)`: All main gas properties at one pressure and temperature.
- `gas_viscosity_lge(p, T, gamma_g, z)`: Gas viscosity, Lee, Gonzalez & Eakin (1966), cp.
- `live_oil_viscosity_beggs_robinson(mu_od, Rs)`: Saturated (live) oil viscosity, Beggs & Robinson (1975), cp.
- `oil_compressibility_vasquez_beggs(p, Rsb, gamma_g, api, T)`: Undersaturated oil compressibility, Vasquez & Beggs (1980), 1/psi.
- `oil_density(Rs, gamma_g, api, Bo)`: Reservoir oil density by mass balance, lbm/ft3.
- `oil_fvf_al_marhoun(Rs, gamma_g, api, T)`: Saturated oil FVF, Al-Marhoun (1988), rb/STB.
- `oil_fvf_glaso(Rs, gamma_g, api, T)`: Saturated oil FVF, Glaso (1980), rb/STB.
- `oil_fvf_petrosky_farshad(Rs, gamma_g, api, T)`: Saturated oil FVF, Petrosky & Farshad (1993), rb/STB.
- `oil_fvf_standing(Rs, gamma_g, api, T)`: Saturated oil formation volume factor, Standing (1947), rb/STB.
- `oil_fvf_undersaturated(p, pb, Bob, Rsb, gamma_g, api, T)`: Oil FVF above the bubble point, rb/STB.
- `oil_fvf_vasquez_beggs(Rs, gamma_g, api, T)`: Saturated oil FVF, Vasquez & Beggs (1980), rb/STB.
- `oil_properties(p, T, api, gamma_g, Rsb, method, co)`: Black-oil properties at one pressure, saturated or undersaturated.
- `pseudocritical_standing(gamma_g, condensate)`: Pseudo-critical properties from gas gravity (Standing, 1977).
- `pseudocritical_sutton(gamma_g)`: Pseudo-critical properties from gas specific gravity (Sutton, 1985).
- `sg_to_api(gamma_o)`: API gravity from oil specific gravity (water = 1).
- `solution_gor_standing(p, gamma_g, api, T)`: Solution gas-oil ratio below the bubble point, Standing (1947), scf/STB.
- `solution_gor_vasquez_beggs(p, gamma_g, api, T)`: Solution GOR below the bubble point, Vasquez & Beggs (1980), scf/STB.
- `undersaturated_oil_viscosity_vasquez_beggs(p, pb, mu_ob)`: Oil viscosity above the bubble point, Vasquez & Beggs (1980), cp.
- `water_compressibility_osif(p, T, salinity_g_per_l)`: Isothermal compressibility of gas-free brine, Osif (1988), 1/psi.
- `water_density_from_salinity(salinity_wt_pct)`: Stock-tank brine density from total dissolved solids, lbm/ft3 (McCain).
- `water_fvf_mccain(p, T)`: Water formation volume factor, McCain correlation, rb/STB.
- `water_viscosity_mccain(p, T, salinity_wt_pct)`: Brine viscosity, McCain (1990), cp.
- `wet_gas_gravity(gamma_g_sep, R_scf_STB, api)`: Reservoir (wet) gas gravity from separator gas and condensate, recombination formula (Craft & Hawkins; McCain).
- `wichert_aziz(Tpc_R, Ppc_psia, y_h2s, y_co2)`: Correct pseudo-criticals for sour gas (Wichert & Aziz, 1972).
- `z_factor(p, T, gamma_g, y_h2s, y_co2, method)`: Gas z-factor from pressure, temperature and gas gravity.
- `z_factor_dak(Tpr, Ppr)`: Gas compressibility factor, Dranchuk & Abou-Kassem (1975).
- `z_factor_hall_yarborough(Tpr, Ppr)`: Gas compressibility factor, Hall & Yarborough (1973).

### `petrokit.reservoir`: Reservoir engineering

- `aquifer_constant(porosity, ct, re, h, theta_deg)`: van Everdingen-Hurst aquifer constant U = 1.119 φ ct re² h (θ/360), bbl/psi.
- `buckley_leverett_profile(pv_injected, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no, n)`: Water-saturation profile versus dimensionless distance x_D at a given number of pore volumes injected (before breakthrough the front is at x_D < 1).
- `campbell_plot_data(F, Et)`: Campbell plot (F/Et vs F) for an oil reservoir. A horizontal line at N indicates a volumetric reservoir; a rising trend indicates water influx or an underestimated gas cap.
- `cole_plot_data(Gp, Bg, Bgi, Wp, Bw)`: Cole plot for a gas reservoir: (Gp Bg + Wp Bw) / (Bg - Bgi) vs Gp. Constant = volumetric (equals G); rising = water drive.
- `composite_ipr(pwf, p_avg, pb, J)`: Generalised IPR for an undersaturated reservoir: straight line above pb, Vogel below pb. STB/d.
- `corey_relperm(sw, swc, sor, krw_max, kro_max, nw, no)`: Corey water-oil relative permeabilities.
- `dimensionless_pressure_infinite(tD)`: Constant-rate dimensionless pressure pD(tD) at the inner boundary of an infinite radial aquifer (fixed-Talbot inversion), used by Carter-Tracy.
- `dimensionless_time(t_days, k, porosity, mu_w, ct, re)`: tD = 0.006328 k t / (φ μw ct re²), t in days.
- `drive_indices(Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi, N, m, We, Wp, Bw)`: Drive indices (depletion, gas-cap, water) at one time step; they sum to 1 when rock and water expansion are negligible.
- `dykstra_parsons_coefficient(permeabilities)`: Dykstra-Parsons permeability variation V = (k50 - k84.1) / k50.
- `eclipse_sgof(table)`: Format :func:`sgof_table` as an ECLIPSE ``SGOF`` keyword.
- `eclipse_swof(table)`: Format :func:`swof_table` as an ECLIPSE ``SWOF`` keyword.
- `fractional_flow(sw, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no)`: Water fractional flow (horizontal, no capillary pressure).
- `gas_recovery_factor_volumetric(Bgi, Bga)`: Recovery factor of a volumetric (no water drive) gas reservoir.
- `havlena_odeh_terms(p, Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi, Wp, Bw, m, cw, cf, swi)`: Underground withdrawal F and expansion terms Eo, Eg, Ef,w for an oil reservoir, at each pressure step.
- `influx_carter_tracy(times_days, pressures, k, porosity, mu_w, ct, re, h, theta_deg, substeps)`: Cumulative water influx, Carter & Tracy (1960) approximation of the van Everdingen-Hurst solution, infinite radial aquifer. No superposition is needed, so it is fast for long histories.
- `influx_fetkovich(times_days, pressures, k, porosity, mu_w, ct, re, ra, h, theta_deg)`: Cumulative water influx, Fetkovich (1971) pseudo-steady-state aquifer.
- `influx_schilthuis(times_days, pressures, C)`: Steady-state influx, Schilthuis (1936): We = C ∫ (pi - p) dt.
- `influx_van_everdingen_hurst(times_days, pressures, k, porosity, mu_w, ct, re, h, theta_deg, reD, substeps)`: Cumulative water influx by superposition of pressure steps at the reservoir-aquifer boundary (van Everdingen & Hurst, 1949).
- `let_relperm(sw, swc, sor, krw_max, kro_max, Lw, Ew, Tw, Lo, Eo, To)`: LET water-oil relative permeability.
- `lorenz_coefficient(permeabilities, thicknesses, porosities)`: Lorenz coefficient from layer data (0 = homogeneous, 1 = maximum heterogeneity): twice the area between the flow-capacity vs storage-capacity curve (layers sorted by k/φ, descending) and the diagonal.
- `muskat_depletion(pi, p_end, T, api, gamma_g, Rsb, swi, sgc, krg_max, kro_max, ng, no, sorg, n_steps)`: Muskat (1945) prediction of a solution-gas-drive reservoir below the bubble point, with black-oil PVT from petrokit (Standing, DAK, LGE, Beggs-Robinson) and Corey gas-oil relative permeability.
- `ogip(area, h, porosity, swi, Bgi)`: Original gas in place, scf.
- `ooip(area, h, porosity, swi, Boi)`: Original oil in place, STB.
- `ooip_havlena_odeh(F, Et, through_origin)`: Estimate N from the straight line F = N · Et (no water influx).
- `p_over_z_ogip(p, z, Gp)`: Gas in place from the p/z plot of a volumetric gas reservoir.
- `pressure_line_source(pi, q, mu, Bo, k, h, porosity, ct, r, t)`: Transient pressure at radius r and time t, infinite-acting reservoir (exponential-integral solution of the radial diffusivity equation), psia.
- `pressure_profile_line_source(pi, q, mu, Bo, k, h, porosity, ct, radii, t)`: Vectorised :func:`pressure_line_source` over a list of radii, psia.
- `productivity_index(q, p_avg, pwf)`: Productivity index J = q / (p̄ - pwf), STB/d/psi.
- `pwf_log_approximation(pi, q, mu, Bo, k, h, porosity, ct, rw, t, skin)`: Flowing well pressure, semilog approximation of the Ei solution, psia.
- `radial_rate_pseudosteady(k, h, p_avg, pwf, mu, Bo, re, rw, skin)`: Pseudo-steady-state radial oil rate, bounded circular drainage area, STB/d.
- `radial_rate_steady(k, h, pe, pwf, mu, Bo, re, rw, skin)`: Steady-state radial oil rate (Darcy), STB/d.
- `radius_of_investigation(k, t, porosity, mu, ct)`: Radius of investigation, ft. ri = 0.0325 √(k t / (φ μ ct))
- `sgof_table(swc, sgc, sorg, krg_max, kro_max, ng, nog, n_rows)`: Gas-oil saturation table (Sg, krg, krog, Pcog = 0), Corey model, with connate water present.
- `skin_pressure_drop(q, mu, Bo, k, h, skin)`: Additional pressure drop across the skin zone, psi.
- `stiles_waterflood(permeabilities, thicknesses, mobility_ratio_factor, swi, sor)`: Stiles (1949) layered waterflood: piston-like displacement in non-communicating layers that break through in order of decreasing permeability.
- `swof_table(swc, sor, krw_max, kro_max, nw, no, n_rows, pc_max, pc_exponent, model, let_params)`: Water-oil saturation table (Sw, krw, krow, Pcow).
- `van_everdingen_hurst_wd(tD, reD)`: Dimensionless cumulative influx WD(tD) for a radial aquifer (constant-terminal-pressure solution), by numerical (fixed-Talbot) inversion of the Laplace-space solution.
- `vogel_ipr(pwf, p_avg, qmax)`: Vogel (1968) IPR for a saturated (solution-gas drive) oil well, STB/d.
- `vogel_qmax(q_test, pwf_test, p_avg)`: AOF (qmax) from one Vogel well test, STB/d.
- `welge_tangent(mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no, n)`: Welge tangent construction for a waterflood.

### `petrokit.production`: Production engineering

- `arps_cumulative(t, qi, Di, b)`: Arps cumulative production Np(t), in rate-unit × days.
- `arps_eur(qi, Di, b, q_limit, t_max_days)`: Estimated ultimate recovery to an economic-limit rate.
- `arps_rate(t, qi, Di, b)`: Arps rate q(t).
- `backpressure_fit(p_avg, pwf, q)`: Fit the Rawlins-Schellhardt back-pressure equation q = C (p̄² - pwf²)^n to a multi-rate test (log-log straight line).
- `backpressure_rate(p_avg, pwf, C, n)`: Gas rate from the back-pressure equation, q = C (p̄² - pwf²)^n.
- `beggs_brill_flow_pattern(vsl, vsg, d_in)`: Beggs-Brill horizontal flow pattern (revised map).
- `beggs_brill_gradient(vsl, vsg, rho_l, rho_g, mu_l, mu_g, sigma, d_in, angle_deg, p, roughness_in, payne)`: Pressure gradient of gas-liquid flow in a pipe, Beggs & Brill (1973).
- `choke_rate(p_wh, glr, choke_64ths, method)`: Liquid rate through a choke in critical flow (inverse of :func:`choke_wellhead_pressure`), STB/d.
- `choke_wellhead_pressure(q_liquid, glr, choke_64ths, method)`: Upstream (wellhead) pressure for critical two-phase flow through a choke, psia.
- `critical_gas_rate(p, T, z, d_in, v_crit)`: Gas rate that keeps the well unloaded, MMscf/d.
- `critical_unloading_velocity(rho_l, rho_g, sigma, method)`: Minimum gas velocity to lift liquid droplets, ft/s.
- `esp_design(q_liquid, p_avg, J, pump_depth, perf_depth, p_wh, fluid_sg, tubing_id_in, head_per_stage_ft, hp_per_stage, pb, hazen_c, p_casing)`: ESP sizing by total dynamic head (Brown's method), for a low-GOR well.
- `fetkovich_ipr_fit(p_avg, pwf, q)`: Fit Fetkovich's (1973) oil-well IPR q = C (p̄² - pwf²)^n to a multi-rate test. Returns ``{"C", "n", "AOF"}`` (AOF at pwf = 0).
- `fetkovich_ipr_rate(pwf, p_avg, C, n, p_avg_future)`: Oil rate from Fetkovich's IPR, optionally at a future average pressure (C scales with p̄f/p̄p, Fetkovich 1973), STB/d.
- `fit_arps(t, q, b_bounds)`: Least-squares fit of qi, Di, b to rate history (log-rate residuals).
- `gas_column_pressure(p_surface, depth, gamma_g, T_avg)`: Static pressure at depth in a gas column (casing), psia.
- `gas_lift_design(p_avg, J, q_target, p_wh, gor_formation, api, gamma_g, T_wh, T_bh, depth, d_in, p_inj_surface, pb, water_cut, gamma_inj, dp_valve, n_steps)`: Continuous gas-lift design for a target oil rate.
- `gas_lift_valve_spacing(p_kickoff_surface, p_wh, kill_fluid_gradient, unloading_gradient, injection_depth, gamma_inj, T_avg, casing_drop_per_valve, safety_dp, min_spacing, max_valves)`: Unloading-valve depths for continuous gas lift, graphical design done analytically (Brown; Guo et al., gas-lift chapter).
- `gas_rate_radial_pss(k, h, p_avg, pwf, T, mu_avg, z_avg, re, rw, skin, D, q_guess)`: Pseudo-steady-state gas rate with the pressure-squared approach, Mscf/d.
- `gas_well_flowing_bhp(p_wh, q_gas, md, tvd, d_in, gamma_g, T_wh, T_bh, roughness_in)`: Flowing bottom-hole pressure of a dry-gas well, average temperature and z-factor method (Guo et al., gas well deliverability).
- `gas_well_static_bhp(p_wh, tvd, gamma_g, T_wh, T_bh)`: Static bottom-hole pressure of a gas well, average temperature and z-factor method, psia.
- `hagedorn_brown_gradient(vsl, vsg, rho_l, rho_g, mu_l, mu_g, sigma, d_in, p, roughness_in, angle_deg)`: Pressure gradient in upflow, modified Hagedorn & Brown (1965) with the Griffith (1961) bubble-flow correction.
- `hazen_williams_friction(q_bpd, d_in, C)`: Tubing friction head for water-like liquid, ft per 1000 ft (Hazen-Williams).
- `ipr_curve(p_avg, J, pb, n_points)`: Composite IPR curve for plotting. Returns a dict with the lists ``pwf`` and ``q``.
- `ipr_pwf(q, p_avg, J, pb)`: Flowing bottom-hole pressure for a rate on a composite IPR, psia.
- `jones_blount_glaze_fit(p_avg, pwf, q)`: Fit the Jones, Blount & Glaze (1976) IPR (p̄ - pwf)/q = C + D q to a multi-rate test. C is the laminar (Darcy) coefficient, D the turbulence coefficient; a large D/C points to completion damage from non-Darcy flow.
- `jones_blount_glaze_rate(pwf, p_avg, C, D)`: Rate from the Jones-Blount-Glaze IPR (positive root of D q² + C q - Δp = 0).
- `lit_fit(p_avg, pwf, q)`: Fit the laminar-inertial-turbulent (Forchheimer) equation p̄² - pwf² = a q + b q² to a multi-rate test.
- `lit_rate(p_avg, pwf, a, b)`: Gas rate from the LIT equation (positive root).
- `march_pressure(p_start, z_start, z_end, q_oil, gor, api, gamma_g, T_wh, T_bh, total_depth, d_in, water_cut, gamma_w, angle_deg, sigma, roughness_in, n_steps, method)`: Integrate the multiphase gradient between two depths, downward (z_end > z_start) or upward (z_end < z_start).
- `modified_hyperbolic_cumulative(t, qi, Di, b, D_min)`: Cumulative production for :func:`modified_hyperbolic_rate` (rate × days).
- `modified_hyperbolic_rate(t, qi, Di, b, D_min)`: Modified hyperbolic decline (Robertson, 1988): hyperbolic until the instantaneous decline falls to ``D_min`` (1/day), then exponential at D_min. Standard for shale and tight wells where b ≥ 1.
- `nodal_analysis(p_avg, J, p_wh, gor, api, gamma_g, T_wh, T_bh, depth, d_in, pb, water_cut, n_points)`: Operating point of an oil well from a composite IPR and a Beggs-Brill VLP.
- `nominal_decline_from_effective(De_annual, b)`: Nominal decline per day from an effective annual decline fraction.
- `tubing_pressure_traverse(p_wh, q_oil, gor, api, gamma_g, T_wh, T_bh, depth, d_in, water_cut, gamma_w, angle_deg, sigma, roughness_in, n_steps, method)`: Flowing pressure down a well from the wellhead, Beggs-Brill (default) or Hagedorn-Brown (``method="hagedorn_brown"``), with a black-oil fluid model (Standing, Beggs-Robinson, DAK, Lee-Gonzalez-Eakin).
- `vogel_future_qmax(qmax_present, p_avg_present, p_avg_future)`: Future Vogel AOF by Fetkovich's approximation, qmax,f = qmax,p (p̄f/p̄p)³.

### `petrokit.drilling`: Drilling engineering

- `annular_capacity(hole_diameter_in, pipe_od_in)`: Annular capacity, bbl/ft = (dh² - dp²) / 1029.4.
- `annular_velocity(q, d_hole, d_pipe)`: Mean annular velocity, ft/s. v = q / (2.448 (d2² - d1²)).
- `barite_to_weight_up(V1, rho1, rho2, rho_b, final_volume_fixed)`: Barite needed to raise mud density from ρ1 to ρ2 (ideal mixing).
- `biaxial_collapse_factor(axial_stress_psi, yield_psi)`: Reduction of the collapse yield strength under axial tension (API 5C3 equivalent-grade formula), Yp_a / Yp.
- `bingham_annulus_loss(q, d_hole, d_pipe, rho, pv, yp, length)`: Frictional pressure loss of a Bingham-plastic mud in a concentric annulus (slot-flow approximation).
- `bingham_pipe_loss(q, d, rho, pv, yp, length)`: Frictional pressure loss of a Bingham-plastic mud inside a pipe.
- `bit_hydraulics(q, rho, nozzles_32nds, Cd, bit_diameter_in, pump_pressure_psi)`: Pressure drop and hydraulic power at the bit.
- `body_yield_strength(od, wall, grade)`: Pipe-body yield strength in tension, lbf: Fy = π/4 (D² - d²) Yp.
- `bourgoyne_young_rop(a, depth, pore_gradient_ppg, ecd_ppg, wob_per_in, rpm, tooth_wear, jet_impact_term, threshold_wob_per_in)`: Rate of penetration, Bourgoyne & Young (1974) eight-term model, ft/h.
- `build_hold_profile(kop, build_rate_deg_100ft, target_tvd, target_departure)`: Design a build-and-hold (type I) well to a target.
- `buoyancy_factor(rho_mud, rho_steel)`: Buoyancy factor for steel tubulars, BF = 1 - ρm/ρsteel.
- `burst_rating(od, wall, grade, tolerance)`: API internal-yield (burst) pressure, Barlow: p = 0.875 · 2 Yp t / D, psi (rounded to 10 psi).
- `casing_design_check(od, wall, grade, collapse_load_psi, burst_load_psi, tension_load_lbf, sf_collapse, sf_burst, sf_tension)`: Uniaxial design check of one casing string against given loads.
- `cement_volume(hole_diameter_in, casing_od_in, casing_id_in, annular_length_ft, shoe_track_ft, excess, slurry_yield_ft3_sk, open_hole_rathole_ft)`: Primary-cement slurry volume and sacks.
- `collapse_rating(od, wall, grade)`: API 5C3 minimum collapse resistance, with the governing regime.
- `corrected_d_exponent(d, normal_gradient_ppg, mud_density_ppg)`: Mud-weight-corrected d-exponent, dc = d · (ρn / ρe).
- `cost_per_foot(bit_cost, rig_cost_per_hr, rotating_hr, connection_hr, trip_hr, footage_ft)`: Drilling cost per foot, Cf = [Cb + Cr (tb + tc + tt)] / ΔD.
- `critical_reynolds_bingham(hedstrom)`: Critical Reynolds number of a Bingham plastic from the Hedstrom number (Hanks, 1963). Equals 2100 when the yield stress is zero.
- `cuttings_slip_velocity(q, d_hole, d_pipe, rho_mud, n, K, cutting_diameter_in, rho_cuttings)`: Cuttings slip velocity and transport ratio, Moore's correlation.
- `d_exponent(rop_ft_hr, rpm, wob_klbf, bit_diameter_in)`: Drilling exponent d (Jorden & Shirley, 1966).
- `displacement_volume(casing_id_in, depth_to_float_collar_ft)`: Displacement volume to bump the plug, bbl.
- `eaton_pore_pressure(depth, observed, normal, overburden_grad, normal_grad, method, exponent)`: Pore pressure from a log or drilling parameter, Eaton (1975).
- `ecd(rho, annular_loss, depth)`: Equivalent circulating density, ppg. ECD = ρ + Δp_annulus / (0.052 D).
- `equivalent_mud_weight(pressure, depth)`: Mud density that would balance ``pressure`` at ``depth``, ppg.
- `fann_rheology(theta600, theta300)`: Bingham and power-law parameters from a two-speed Fann viscometer.
- `fit_bourgoyne_young(rop, depth, pore_gradient_ppg, ecd_ppg, wob_per_in, rpm, tooth_wear, jet_impact_term, threshold_wob_per_in)`: Least-squares fit of the eight Bourgoyne-Young coefficients to offset-well data (multiple linear regression on ln R). Needs at least 8 points with varied parameters (30+ recommended).
- `formation_pressure_from_kick(rho_mud, sidpp, depth)`: Formation pressure from shut-in drill-pipe pressure, psi.
- `fracture_gradient_eaton(pore_grad, poisson, overburden_grad)`: Fracture gradient, Eaton (1969), psi/ft.
- `fracture_gradient_hubbert_willis(pore_grad, overburden_grad)`: Fracture gradient range, Hubbert & Willis (1957), psi/ft.
- `hydrostatic_pressure(rho, depth, surface_pressure)`: Hydrostatic pressure of a static mud column, psi.
- `kick_density(rho_mud, sicp, sidpp, kick_length)`: Kick-fluid density from shut-in pressures, and its likely type.
- `kick_length_from_volume(kick_volume_bbl, annular_capacity_bbl_ft)`: Height of a kick in the annulus, ft (pit gain / annular capacity).
- `kick_tolerance(shoe_tvd, well_tvd, frac_gradient_ppg, mud_ppg, kick_intensity_ppg, influx_ppg, hole_diameter_in, pipe_od_in)`: Maximum influx height and volume that can be shut in and circulated without fracturing the casing shoe (influx at the bottom, no expansion, single-bubble model).
- `kill_mud_weight(rho_mud, sidpp, depth, trip_margin_ppg)`: Kill mud density after a kick, ppg.
- `kill_sheet(tvd, mud_ppg, sidpp, sicp, scr_pressure, pump_output_bbl_stk, string_volume_bbl, annulus_volume_bbl, trip_margin_ppg, n_steps)`: Kill-sheet numbers for a vertical well.
- `matthews_kelly_fracture_gradient(pore_grad, Ki, overburden_grad)`: Fracture gradient, Matthews & Kelly (1967), psi/ft.
- `newtonian_pipe_loss(q, d, rho, mu, length)`: Frictional pressure loss of a Newtonian fluid in a pipe.
- `nozzle_area(nozzles_32nds)`: Total flow area of bit nozzles given in 32nds of an inch, in².
- `nozzle_area_for_dp(q, rho, dp_bit, Cd)`: Total nozzle area that gives a target bit pressure drop, in².
- `optimize_bit_hydraulics(p_max, q_ref, dp_parasitic_ref, rho, m, criterion, q_min, q_max, n_nozzles, Cd)`: Optimum flow rate and nozzle size (graphical method of Applied Drilling Engineering, done analytically).
- `pipe_velocity(q, d)`: Mean velocity in a pipe, ft/s. v = q / (2.448 d²).
- `power_law_annulus_loss(q, d_hole, d_pipe, rho, n, K, length)`: Frictional loss of a power-law fluid in a concentric annulus (slot model).
- `power_law_pipe_loss(q, d, rho, n, K, length)`: Frictional loss of a power-law fluid inside a pipe.
- `surge_swab_pressure(pipe_speed_ft_min, d_hole, d_pipe_od, d_pipe_id, rho, pv, yp, length, depth_tvd, closed_end, clinging_constant)`: Surge (running in) or swab (pulling out) pressure, Bingham-plastic mud, steady-state model with the mud clinging constant (Burkhardt, 1961).
- `survey_trajectory(md, inc, azi, method, vs_azimuth)`: Wellbore trajectory from survey stations.
- `torque_drag(md, inc, azi, pipe_weight_lb_ft, pipe_od_in, mud_ppg, friction_factor, mode, wob_klbf, bit_torque_ftlbf, block_weight_lbf)`: Hook load and surface torque along a well path, soft-string model.
- `triaxial_stress(od, wall, p_internal, p_external, axial_force_lbf, yield_psi, bending_stress_psi)`: Von Mises equivalent (triaxial) stress at the inner and outer wall of a pipe, Lamé thick-wall solution (ISO 10400 / API TR 5C3 approach).
- `trip_time_estimate(depth_ft, stand_length_ft, minutes_per_stand)`: Round-trip time estimate, hours (out and in).

### `petrokit.well_test`: Pressure-transient analysis

- `agarwal_equivalent_time(dt, tp)`: Agarwal (1980) equivalent drawdown time for a buildup, hours.
- `bourdet_derivative(t, dp, L)`: Bourdet et al. (1989) pressure derivative dΔp/d ln t with log-smoothing.
- `dimensionless_storage(C, porosity, ct, h, rw)`: CD = 0.8936 C / (φ ct h rw²).
- `end_of_storage_time(C, k, h, mu, skin)`: Approximate start of radial flow after wellbore storage, hours.
- `fault_distance_from_slope_change(k, t_intersect, porosity, mu, ct)`: Distance to a sealing fault from the time where the two semilog straight lines (slope m and 2m) intersect, ft.
- `fit_model(t, dp, q, mu, Bo, h, porosity, ct, rw, model, k0, skin0, C0, re0, omega0, lam0, fit_storage)`: Non-linear regression of a well-test model to Δp(t) data.
- `fit_wbs_skin(t, dp, q, mu, Bo, h, porosity, ct, rw, k0, skin0, C0)`: Automatic type-curve match: regress k, skin and C so the storage-and-skin model reproduces measured Δp(t) (least squares on log Δp).
- `gas_horner_analysis(dt, pws, tp, pwf_shutin, q_gas, T, gamma_g, h, porosity, rw, window)`: Gas-well buildup, Horner analysis in real-gas pseudo-pressure.
- `gas_rate_pseudo_pressure(k, h, m_avg, m_wf, T, re, rw, skin)`: Pseudo-steady-state gas rate in pseudo-pressure form, Mscf/d.
- `horner_analysis(dt, pws, tp, pwf_shutin, q, mu, Bo, h, porosity, ct, rw, window)`: Pressure buildup, Horner method.
- `mdh_analysis(dt, pws, pwf_shutin, q, mu, Bo, h, porosity, ct, rw, window)`: Pressure buildup, Miller-Dyes-Hutchinson method (pws vs log Δt; for tp ≫ Δt).
- `model_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, skin, C, model, re, omega, lam)`: Dimensional Δp(t) for :func:`pwd_model`, psi (constant-rate drawdown).
- `pressure_with_sealing_fault(t, q, pi, mu, Bo, k, h, porosity, ct, rw, fault_distance, skin)`: Flowing pressure of a well near one sealing fault (image well at twice the distance), line-source solution, psia.
- `pseudo_pressure(p, T, gamma_g, y_h2s, y_co2, p_ref, n)`: Real-gas pseudo-pressure m(p) = 2 ∫ p/(μ z) dp, psia²/cp.
- `pseudo_pressure_table(p_max, T, gamma_g, n_points, y_h2s, y_co2)`: Table of m(p) from 14.7 psia to ``p_max``, cumulative trapezoid.
- `pwd_model(tD, CD, skin, model, reD, omega, lam)`: Dimensionless wellbore pressure for a vertical well with storage and skin in one of three reservoir models (fixed-Talbot numerical inversion):.
- `pwd_wbs_skin(tD, CD, skin)`: Dimensionless wellbore pressure pwD(tD) with storage CD and skin (infinite-acting radial flow), by numerical (fixed-Talbot) inversion of.
- `semilog_drawdown_analysis(t, pwf, pi, q, mu, Bo, h, porosity, ct, rw, window)`: Constant-rate drawdown, semilog (MTR) analysis.
- `superposition_pwf(t, rates, rate_times, pi, mu, Bo, k, h, porosity, ct, rw, skin)`: Bottom-hole pressure under a variable-rate history (superposition in time of the line-source solution with skin), psia.
- `wbs_skin_pressure(t, q, mu, Bo, k, h, porosity, ct, rw, skin, C)`: Pressure change Δp(t) for a constant-rate drawdown with wellbore storage and skin, psi.
- `wellbore_storage_coefficient(q, Bo, t, dp)`: Wellbore storage coefficient from a point on the unit-slope line, bbl/psi.

### `petrokit.rta`: Rate transient analysis

- `blasingame_variables(t, q, pwf, pi, Np, smoothing)`: Blasingame diagnostic functions versus material-balance time.
- `cumulative_production(t, q)`: Cumulative production by trapezoidal integration of rate (rate × time units).
- `flowing_material_balance(q, pwf, Np, pi, ct, fit_from_index)`: Flowing material balance for a slightly compressible (undersaturated) oil reservoir in boundary-dominated flow.
- `linear_flow_analysis(t_hours, dp, q, Bo, mu, h, porosity, ct, window)`: Square-root-of-time analysis of linear flow to a hydraulic fracture (infinite conductivity, constant rate or rate-normalised data).
- `linear_flow_pressure(t_hours, q, Bo, mu, h, porosity, ct, k, xf)`: Pressure drop during linear flow to an infinite-conductivity fracture, psi.
- `material_balance_time(q, Np)`: Material-balance (superposition) time tc = Np / q, days.
- `npi_variables(t, q, pwf, pi, Np, smoothing)`: Normalised pressure integral (NPI) diagnostics versus material-balance time.

### `petrokit.petrophysics`: Petrophysics and well logs

- `archie_sw(rt, phi, rw, a, m, n)`: Archie water saturation Sw = (a Rw / (φ^m Rt))^(1/n), clipped to [0, 1].
- `bulk_volume_water(phi, sw)`: Bulk volume water, BVW = φ Sw (fraction of rock volume).
- `depth_match(ref_depth, ref_curve, depth, curve, max_shift, step)`: Bulk depth shift that best aligns ``curve`` to ``ref_curve`` (e.g. a repeat or LWD GR to the wireline GR), by maximising the correlation coefficient over shifts in [-max_shift, max_shift].
- `dual_water_sw(rt, phi_t, rw, rwb, swb, a, m, n)`: Dual-water model (Clavier, Coates & Dumanoir, 1984) total water saturation, solved numerically; clipped to [swb, 1].
- `effective_porosity(phi_total, vsh, phi_shale)`: Shale-corrected (effective) porosity, φe = φt - Vsh φsh, floored at 0.
- `formation_temperature(depth, surface_temp, gradient_f_per_100ft)`: Formation temperature from a linear geothermal gradient, °F.
- `gamma_ray_index(gr, gr_clean, gr_shale)`: IGR = (GR - GRclean) / (GRshale - GRclean), clipped to [0, 1].
- `indonesia_sw(rt, phi, vsh, rw, rsh, a, m, n)`: Indonesia equation (Poupon & Leveaux, 1971), clipped to [0, 1].
- `juhasz_b(temp_c, rw)`: Equivalent counter-ion conductance B for Waxman-Smits, Juhasz (1981), (mho/m)/(meq/cc).
- `permeability_coates(phi, swi, c)`: Coates (1981) permeability, md: k = [c φ² (1 - Swi) / Swi]².
- `permeability_timur(phi, swi)`: Timur (1968) permeability, md: k = 8581 φ^4.4 / Swi² (fractions).
- `pickett_fit(rt, phi, a)`: Pickett plot regression in a water-bearing interval (Sw = 1): log Rt = log(a Rw) - m log φ.
- `porosity_density(rhob, rho_matrix, rho_fluid)`: Density porosity φD = (ρma - ρb) / (ρma - ρf).
- `porosity_neutron_density(phi_n, phi_d, gas)`: Combined neutron-density porosity: arithmetic mean, or root-mean-square √((φN² + φD²)/2) in gas zones.
- `porosity_sonic(dt, dt_matrix, dt_fluid, method, compaction, c_rhg)`: Sonic porosity.
- `quicklook(depth, gr, rt, rhob, nphi, gr_clean, gr_shale, rw, rsh, rho_matrix, rho_fluid, phi_shale, a, m, n, vsh_method, sw_method, vsh_cutoff, phi_cutoff, sw_cutoff)`: Deterministic quick-look interpretation of a well log.
- `read_las(path)`: Read a LAS 2.0 file without extra dependencies.
- `rw_at_temperature(rw1, t1, t2)`: Arps (1953) temperature correction of water resistivity (°F): R2 = R1 (T1 + 6.77) / (T2 + 6.77).
- `rw_from_sp(sp_mv, rmf, temp_f)`: Rw from the static SP (clean sand, NaCl), SSP = -K log(Rmf_e/Rw_e), K = 61 + 0.133 T(°F), taking Rmf_e ≈ 0.85 Rmf and Rw_e ≈ Rw. Valid for moderately saline waters (Rw > ~0.1 ohm·m).
- `rwa(rt, phi, a, m)`: Apparent water resistivity Rwa = Rt φ^m / a (equals Rw in water zones).
- `simandoux_sw(rt, phi, vsh, rw, rsh, a, m)`: Simandoux (1963) shaly-sand water saturation (n = 2), clipped to [0, 1].
- `vshale(gr, gr_clean, gr_shale, method)`: Shale volume from gamma ray.
- `waxman_smits_sw(rt, phi, rw, qv, B, a, m_star, n_star)`: Waxman-Smits (1968) shaly-sand water saturation, solved numerically.

### `petrokit.economics`: Economics

- `breakeven_oil_price(oil_bbl, gas_mscf, target_npv, low, high, options)`: Flat oil price at which the well's NPV equals ``target_npv`` (default 0), holding every other input of :func:`well_cashflow` fixed. Gas price stays as given. Returns None if no price in [low, high] reaches the target.
- `cashflow_tornado(oil_bbl, gas_mscf, change, variables, options)`: Tornado sensitivity of NPV to ± ``change`` (fraction) in selected inputs.
- `discount_factors(n_periods, rate, periods_per_year, mid_period)`: Discount factors 1/(1+i)^t for periods 0..n-1.
- `irr(cash_flows, periods_per_year)`: Internal rate of return (annual, effective), the rate where NPV = 0.
- `monthly_volumes_from_arps(qi, Di_annual_nominal, b, months)`: Monthly volumes from an Arps decline (exact difference of cumulative).
- `npv(cash_flows, rate, periods_per_year, mid_period)`: Net present value; the first cash flow is at time 0 (undiscounted).
- `payout_period(cash_flows)`: Payout (payback) time in periods, interpolated within the period where cumulative cash flow turns positive; None if it never pays out.
- `profitability_index(cash_flows, rate, periods_per_year)`: Profitability index = 1 + NPV / |PV of investments| (investments = negative cash flows).
- `well_cashflow(oil_bbl, gas_mscf, water_bbl, oil_price, gas_price, ngl_yield_bbl_per_mmscf, ngl_price_fraction_of_oil, working_interest, net_revenue_interest, severance_tax_oil, severance_tax_gas, ad_valorem_tax, fixed_opex_per_month, variable_opex_per_boe, water_disposal_per_bbl, capex, abandonment_cost, price_escalation_annual, cost_escalation_annual, discount_rate, economic_limit)`: Monthly before-tax cash flow of a well with working interest (WI) and net revenue interest (NRI).
<!-- END FUNCTION INDEX -->

Run `help(petrokit.<module>.<function>)` for full arguments and units.
