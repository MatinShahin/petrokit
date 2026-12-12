# Function index

### `petrokit.pvt`: PVT

- `api_to_sg(api)`: Oil specific gravity (water = 1) from API gravity.
- `bubble_point_standing(Rs, gamma_g, api, T)`: Bubble-point pressure, Standing (1947), psia.
- `bubble_point_vasquez_beggs(Rs, gamma_g, api, T)`: Bubble-point pressure, Vasquez & Beggs (1980) inverted, psia.
- `dead_oil_viscosity_beggs_robinson(api, T)`: Dead (gas-free) oil viscosity, Beggs & Robinson (1975), cp.
- `gas_compressibility(p, T, gamma_g, y_h2s, y_co2)`: Isothermal gas compressibility cg = 1/p - (1/z)(dz/dp), 1/psi.
- `gas_density(p, T, gamma_g, z)`: Gas density from the real-gas law, lbm/ft3.
- `gas_fvf(p, T, z, unit)`: Gas formation volume factor Bg.
- `gas_properties(p, T, gamma_g, y_h2s, y_co2)`: All main gas properties at one pressure and temperature.
- `gas_viscosity_lge(p, T, gamma_g, z)`: Gas viscosity, Lee, Gonzalez & Eakin (1966), cp.
- `live_oil_viscosity_beggs_robinson(mu_od, Rs)`: Saturated (live) oil viscosity, Beggs & Robinson (1975), cp.
- `oil_compressibility_vasquez_beggs(p, Rsb, gamma_g, api, T)`: Undersaturated oil compressibility, Vasquez & Beggs (1980), 1/psi.
- `oil_density(Rs, gamma_g, api, Bo)`: Reservoir oil density by mass balance, lbm/ft3.
- `oil_fvf_standing(Rs, gamma_g, api, T)`: Saturated oil formation volume factor, Standing (1947), rb/STB.
- `oil_fvf_undersaturated(p, pb, Bob, Rsb, gamma_g, api, T)`: Oil FVF above the bubble point, rb/STB.
- `oil_fvf_vasquez_beggs(Rs, gamma_g, api, T)`: Saturated oil FVF, Vasquez & Beggs (1980), rb/STB.
- `oil_properties(p, T, api, gamma_g, Rsb, method)`: Black-oil properties at one pressure, saturated or undersaturated.
- `pseudocritical_standing(gamma_g, condensate)`: Pseudo-critical properties from gas gravity (Standing, 1977).
- `pseudocritical_sutton(gamma_g)`: Pseudo-critical properties from gas specific gravity (Sutton, 1985).
- `sg_to_api(gamma_o)`: API gravity from oil specific gravity (water = 1).
- `solution_gor_standing(p, gamma_g, api, T)`: Solution gas-oil ratio below the bubble point, Standing (1947), scf/STB.
- `solution_gor_vasquez_beggs(p, gamma_g, api, T)`: Solution GOR below the bubble point, Vasquez & Beggs (1980), scf/STB.
- `undersaturated_oil_viscosity_vasquez_beggs(p, pb, mu_ob)`: Oil viscosity above the bubble point, Vasquez & Beggs (1980), cp.
- `water_density_from_salinity(salinity_wt_pct)`: Stock-tank brine density from total dissolved solids, lbm/ft3 (McCain).
- `water_fvf_mccain(p, T)`: Water formation volume factor, McCain correlation, rb/STB.
- `wichert_aziz(Tpc_R, Ppc_psia, y_h2s, y_co2)`: Correct pseudo-criticals for sour gas (Wichert & Aziz, 1972).
- `z_factor(p, T, gamma_g, y_h2s, y_co2, method)`: Gas z-factor from pressure, temperature and gas gravity.
- `z_factor_dak(Tpr, Ppr)`: Gas compressibility factor, Dranchuk & Abou-Kassem (1975).
- `z_factor_hall_yarborough(Tpr, Ppr)`: Gas compressibility factor, Hall & Yarborough (1973).

### `petrokit.reservoir`: Reservoir engineering

- `aquifer_constant(porosity, ct, re, h, theta_deg)`: van Everdingen-Hurst aquifer constant U = 1.119 φ ct re² h (θ/360), bbl/psi.
- `buckley_leverett_profile(pv_injected, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no, n)`: Water-saturation profile versus dimensionless distance x_D at a given
- `composite_ipr(pwf, p_avg, pb, J)`: Generalised IPR for an undersaturated reservoir: straight line above pb,
- `corey_relperm(sw, swc, sor, krw_max, kro_max, nw, no)`: Corey water-oil relative permeabilities.
- `dimensionless_time(t_days, k, porosity, mu_w, ct, re)`: tD = 0.006328 k t / (φ μw ct re²), t in days.
- `drive_indices(Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi, N, m, We, Wp, Bw)`: Drive indices (depletion, gas-cap, water) at one time step; they sum to 1
- `fractional_flow(sw, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no)`: Water fractional flow (horizontal, no capillary pressure).
- `gas_recovery_factor_volumetric(Bgi, Bga)`: Recovery factor of a volumetric (no water drive) gas reservoir.
- `havlena_odeh_terms(p, Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi, Wp, Bw, m, cw, cf, swi)`: Underground withdrawal F and expansion terms Eo, Eg, Ef,w for an oil
- `influx_fetkovich(times_days, pressures, k, porosity, mu_w, ct, re, ra, h, theta_deg)`: Cumulative water influx, Fetkovich (1971) pseudo-steady-state aquifer.
- `influx_schilthuis(times_days, pressures, C)`: Steady-state influx, Schilthuis (1936): We = C ∫ (pi - p) dt.
- `influx_van_everdingen_hurst(times_days, pressures, k, porosity, mu_w, ct, re, h, theta_deg, reD)`: Cumulative water influx by superposition of pressure steps at the
- `ogip(area, h, porosity, swi, Bgi)`: Original gas in place, scf.
- `ooip(area, h, porosity, swi, Boi)`: Original oil in place, STB.
- `ooip_havlena_odeh(F, Et, through_origin)`: Estimate N from the straight line F = N · Et (no water influx).
- `p_over_z_ogip(p, z, Gp)`: Gas in place from the p/z plot of a volumetric gas reservoir.
- `pressure_line_source(pi, q, mu, Bo, k, h, porosity, ct, r, t)`: Transient pressure at radius r and time t, infinite-acting reservoir
- `pressure_profile_line_source(pi, q, mu, Bo, k, h, porosity, ct, radii, t)`: Vectorised :func:`pressure_line_source` over a list of radii, psia.
- `productivity_index(q, p_avg, pwf)`: Productivity index J = q / (p̄ - pwf), STB/d/psi.
- `pwf_log_approximation(pi, q, mu, Bo, k, h, porosity, ct, rw, t, skin)`: Flowing well pressure, semilog approximation of the Ei solution, psia.
- `radial_rate_pseudosteady(k, h, p_avg, pwf, mu, Bo, re, rw, skin)`: Pseudo-steady-state radial oil rate, bounded circular drainage area, STB/d.
- `radial_rate_steady(k, h, pe, pwf, mu, Bo, re, rw, skin)`: Steady-state radial oil rate (Darcy), STB/d.
- `radius_of_investigation(k, t, porosity, mu, ct)`: Radius of investigation, ft.  ri = 0.0325 √(k t / (φ μ ct))
- `skin_pressure_drop(q, mu, Bo, k, h, skin)`: Additional pressure drop across the skin zone, psi.
- `van_everdingen_hurst_wd(tD, reD)`: Dimensionless cumulative influx WD(tD) for a radial aquifer
- `vogel_ipr(pwf, p_avg, qmax)`: Vogel (1968) IPR for a saturated (solution-gas drive) oil well, STB/d.
- `vogel_qmax(q_test, pwf_test, p_avg)`: AOF (qmax) from one Vogel well test, STB/d.
- `welge_tangent(mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no, n)`: Welge tangent construction for a waterflood.

### `petrokit.production`: Production engineering

- `arps_cumulative(t, qi, Di, b)`: Arps cumulative production Np(t), in rate-unit × days.
- `arps_eur(qi, Di, b, q_limit, t_max_days)`: Estimated ultimate recovery to an economic-limit rate.
- `arps_rate(t, qi, Di, b)`: Arps rate q(t).
- `backpressure_fit(p_avg, pwf, q)`: Fit the Rawlins-Schellhardt back-pressure equation q = C (p̄² - pwf²)^n
- `backpressure_rate(p_avg, pwf, C, n)`: Gas rate from the back-pressure equation, q = C (p̄² - pwf²)^n.
- `beggs_brill_flow_pattern(vsl, vsg, d_in)`: Beggs-Brill horizontal flow pattern (revised map).
- `beggs_brill_gradient(vsl, vsg, rho_l, rho_g, mu_l, mu_g, sigma, d_in, angle_deg, p, roughness_in, payne)`: Pressure gradient of gas-liquid flow in a pipe, Beggs & Brill (1973).
- `choke_rate(p_wh, glr, choke_64ths, method)`: Liquid rate through a choke in critical flow (inverse of
- `choke_wellhead_pressure(q_liquid, glr, choke_64ths, method)`: Upstream (wellhead) pressure for critical two-phase flow through a choke, psia.
- `critical_gas_rate(p, T, z, d_in, v_crit)`: Gas rate that keeps the well unloaded, MMscf/d.
- `critical_unloading_velocity(rho_l, rho_g, sigma, method)`: Minimum gas velocity to lift liquid droplets, ft/s.
- `fit_arps(t, q, b_bounds)`: Least-squares fit of qi, Di, b to rate history (log-rate residuals).
- `gas_rate_radial_pss(k, h, p_avg, pwf, T, mu_avg, z_avg, re, rw, skin, D, q_guess)`: Pseudo-steady-state gas rate with the pressure-squared approach, Mscf/d.
- `ipr_curve(p_avg, J, pb, n_points)`: Composite IPR curve, for plotting. Returns ``{"pwf": [...], "q": [...]}``.
- `ipr_pwf(q, p_avg, J, pb)`: Flowing bottom-hole pressure for a rate on a composite IPR, psia.
- `lit_fit(p_avg, pwf, q)`: Fit the laminar-inertial-turbulent (Forchheimer) equation
- `lit_rate(p_avg, pwf, a, b)`: Gas rate from the LIT equation (positive root).
- `nodal_analysis(p_avg, J, p_wh, gor, api, gamma_g, T_wh, T_bh, depth, d_in, pb, water_cut, n_points)`: Operating point of an oil well from a composite IPR and a Beggs-Brill VLP.
- `nominal_decline_from_effective(De_annual, b)`: Nominal decline per day from an effective annual decline fraction.
- `tubing_pressure_traverse(p_wh, q_oil, gor, api, gamma_g, T_wh, T_bh, depth, d_in, water_cut, gamma_w, angle_deg, sigma, roughness_in, n_steps)`: Flowing pressure down a well from the wellhead, Beggs-Brill with a

### `petrokit.drilling`: Drilling engineering

- `annular_capacity(hole_diameter_in, pipe_od_in)`: Annular capacity, bbl/ft = (dh² - dp²) / 1029.4.
- `annular_velocity(q, d_hole, d_pipe)`: Mean annular velocity, ft/s.  v = q / (2.448 (d2² - d1²)).
- `barite_to_weight_up(V1, rho1, rho2, rho_b, final_volume_fixed)`: Barite needed to raise mud density from ρ1 to ρ2 (ideal mixing).
- `biaxial_collapse_factor(axial_stress_psi, yield_psi)`: Reduction of the collapse yield strength under axial tension
- `bingham_annulus_loss(q, d_hole, d_pipe, rho, pv, yp, length)`: Frictional pressure loss of a Bingham-plastic mud in a concentric annulus
- `bingham_pipe_loss(q, d, rho, pv, yp, length)`: Frictional pressure loss of a Bingham-plastic mud inside a pipe.
- `bit_hydraulics(q, rho, nozzles_32nds, Cd, bit_diameter_in, pump_pressure_psi)`: Pressure drop and hydraulic power at the bit.
- `body_yield_strength(od, wall, grade)`: Pipe-body yield strength in tension, lbf: Fy = π/4 (D² - d²) Yp.
- `build_hold_profile(kop, build_rate_deg_100ft, target_tvd, target_departure)`: Design a build-and-hold (type I) well to a target.
- `buoyancy_factor(rho_mud, rho_steel)`: Buoyancy factor for steel tubulars, BF = 1 - ρm/ρsteel.
- `burst_rating(od, wall, grade, tolerance)`: API internal-yield (burst) pressure, Barlow: p = 0.875 · 2 Yp t / D, psi
- `casing_design_check(od, wall, grade, collapse_load_psi, burst_load_psi, tension_load_lbf, sf_collapse, sf_burst, sf_tension)`: Uniaxial design check of one casing string against given loads.
- `cement_volume(hole_diameter_in, casing_od_in, casing_id_in, annular_length_ft, shoe_track_ft, excess, slurry_yield_ft3_sk, open_hole_rathole_ft)`: Primary-cement slurry volume and sacks.
- `collapse_rating(od, wall, grade)`: API 5C3 minimum collapse resistance, with the governing regime.
- `corrected_d_exponent(d, normal_gradient_ppg, mud_density_ppg)`: Mud-weight-corrected d-exponent, dc = d · (ρn / ρe).
- `cost_per_foot(bit_cost, rig_cost_per_hr, rotating_hr, connection_hr, trip_hr, footage_ft)`: Drilling cost per foot, Cf = [Cb + Cr (tb + tc + tt)] / ΔD.
- `d_exponent(rop_ft_hr, rpm, wob_klbf, bit_diameter_in)`: Drilling exponent d (Jorden & Shirley, 1966).
- `displacement_volume(casing_id_in, depth_to_float_collar_ft)`: Displacement volume to bump the plug, bbl.
- `eaton_pore_pressure(depth, observed, normal, overburden_grad, normal_grad, method, exponent)`: Pore pressure from a log or drilling parameter, Eaton (1975).
- `ecd(rho, annular_loss, depth)`: Equivalent circulating density, ppg.  ECD = ρ + Δp_annulus / (0.052 D).
- `equivalent_mud_weight(pressure, depth)`: Mud density that would balance ``pressure`` at ``depth``, ppg.
- `fann_rheology(theta600, theta300)`: Bingham and power-law parameters from a two-speed Fann viscometer.
- `formation_pressure_from_kick(rho_mud, sidpp, depth)`: Formation pressure from shut-in drill-pipe pressure, psi.
- `fracture_gradient_eaton(pore_grad, poisson, overburden_grad)`: Fracture gradient, Eaton (1969), psi/ft.
- `fracture_gradient_hubbert_willis(pore_grad, overburden_grad)`: Fracture gradient range, Hubbert & Willis (1957), psi/ft.
- `hydrostatic_pressure(rho, depth, surface_pressure)`: Hydrostatic pressure of a static mud column, psi.
- `kick_density(rho_mud, sicp, sidpp, kick_length)`: Kick-fluid density from shut-in pressures, and its likely type.
- `kick_length_from_volume(kick_volume_bbl, annular_capacity_bbl_ft)`: Height of a kick in the annulus, ft (pit gain / annular capacity).
- `kill_mud_weight(rho_mud, sidpp, depth, trip_margin_ppg)`: Kill mud density after a kick, ppg.
- `matthews_kelly_fracture_gradient(pore_grad, Ki, overburden_grad)`: Fracture gradient, Matthews & Kelly (1967), psi/ft.
- `newtonian_pipe_loss(q, d, rho, mu, length)`: Frictional pressure loss of a Newtonian fluid in a pipe.
- `nozzle_area(nozzles_32nds)`: Total flow area of bit nozzles given in 32nds of an inch, in².
- `nozzle_area_for_dp(q, rho, dp_bit, Cd)`: Total nozzle area that gives a target bit pressure drop, in².
- `optimize_bit_hydraulics(p_max, q_ref, dp_parasitic_ref, rho, m, criterion, q_min, q_max, n_nozzles, Cd)`: Optimum flow rate and nozzle size (graphical method of Applied Drilling
- `pipe_velocity(q, d)`: Mean velocity in a pipe, ft/s.  v = q / (2.448 d²).
- `power_law_annulus_loss(q, d_hole, d_pipe, rho, n, K, length)`: Frictional loss of a power-law fluid in a concentric annulus (slot model).
- `power_law_pipe_loss(q, d, rho, n, K, length)`: Frictional loss of a power-law fluid inside a pipe.
- `survey_trajectory(md, inc, azi, method, vs_azimuth)`: Wellbore trajectory from survey stations.
- `trip_time_estimate(depth_ft, stand_length_ft, minutes_per_stand)`: Round-trip time estimate, hours (out and in).

### `petrokit.well_test`: Pressure-transient analysis

- `agarwal_equivalent_time(dt, tp)`: Agarwal (1980) equivalent drawdown time for a buildup, hours.
- `bourdet_derivative(t, dp, L)`: Bourdet et al. (1989) pressure derivative dΔp/d ln t with log-smoothing.
- `dimensionless_storage(C, porosity, ct, h, rw)`: CD = 0.8936 C / (φ ct h rw²).
- `end_of_storage_time(C, k, h, mu, skin)`: Approximate start of radial flow after wellbore storage, hours.
- `gas_rate_pseudo_pressure(k, h, m_avg, m_wf, T, re, rw, skin)`: Pseudo-steady-state gas rate in pseudo-pressure form, Mscf/d.
- `horner_analysis(dt, pws, tp, pwf_shutin, q, mu, Bo, h, porosity, ct, rw, window)`: Pressure buildup, Horner method.
- `mdh_analysis(dt, pws, pwf_shutin, q, mu, Bo, h, porosity, ct, rw, window)`: Pressure buildup, Miller-Dyes-Hutchinson method (pws vs log Δt; for tp ≫ Δt).
- `pseudo_pressure(p, T, gamma_g, y_h2s, y_co2, p_ref, n)`: Real-gas pseudo-pressure m(p) = 2 ∫ p/(μ z) dp, psia²/cp.
- `pseudo_pressure_table(p_max, T, gamma_g, n_points, y_h2s, y_co2)`: Table of m(p) from 14.7 psia to ``p_max``, cumulative trapezoid.
- `semilog_drawdown_analysis(t, pwf, pi, q, mu, Bo, h, porosity, ct, rw, window)`: Constant-rate drawdown, semilog (MTR) analysis.
- `superposition_pwf(t, rates, rate_times, pi, mu, Bo, k, h, porosity, ct, rw, skin)`: Bottom-hole pressure under a variable-rate history (superposition in
- `wellbore_storage_coefficient(q, Bo, t, dp)`: Wellbore storage coefficient from a point on the unit-slope line, bbl/psi.

### `petrokit.petrophysics`: Petrophysics and well logs

- `archie_sw(rt, phi, rw, a, m, n)`: Archie water saturation Sw = (a Rw / (φ^m Rt))^(1/n), clipped to [0, 1].
- `bulk_volume_water(phi, sw)`: Bulk volume water, BVW = φ Sw (fraction of rock volume).
- `effective_porosity(phi_total, vsh, phi_shale)`: Shale-corrected (effective) porosity, φe = φt - Vsh φsh, floored at 0.
- `formation_temperature(depth, surface_temp, gradient_f_per_100ft)`: Formation temperature from a linear geothermal gradient, °F.
- `gamma_ray_index(gr, gr_clean, gr_shale)`: IGR = (GR - GRclean) / (GRshale - GRclean), clipped to [0, 1].
- `indonesia_sw(rt, phi, vsh, rw, rsh, a, m, n)`: Indonesia equation (Poupon & Leveaux, 1971), clipped to [0, 1].
- `permeability_coates(phi, swi, c)`: Coates (1981) permeability, md: k = [c φ² (1 - Swi) / Swi]².
- `permeability_timur(phi, swi)`: Timur (1968) permeability, md: k = 8581 φ^4.4 / Swi² (fractions).
- `porosity_density(rhob, rho_matrix, rho_fluid)`: Density porosity φD = (ρma - ρb) / (ρma - ρf).
- `porosity_neutron_density(phi_n, phi_d, gas)`: Combined neutron-density porosity: arithmetic mean, or root-mean-square
- `porosity_sonic(dt, dt_matrix, dt_fluid, method, compaction, c_rhg)`: Sonic porosity.
- `quicklook(depth, gr, rt, rhob, nphi, gr_clean, gr_shale, rw, rsh, rho_matrix, rho_fluid, phi_shale, a, m, n, vsh_method, sw_method, vsh_cutoff, phi_cutoff, sw_cutoff)`: Deterministic quick-look interpretation of a well log.
- `read_las(path)`: Read a LAS 2.0 file without extra dependencies.
- `rw_at_temperature(rw1, t1, t2)`: Arps (1953) temperature correction of water resistivity (°F):
- `rw_from_sp(sp_mv, rmf, temp_f)`: Rw from the static SP (clean sand, NaCl), SSP = -K log(Rmf_e/Rw_e),
- `rwa(rt, phi, a, m)`: Apparent water resistivity Rwa = Rt φ^m / a (equals Rw in water zones).
- `simandoux_sw(rt, phi, vsh, rw, rsh, a, m)`: Simandoux (1963) shaly-sand water saturation (n = 2), clipped to [0, 1].
- `vshale(gr, gr_clean, gr_shale, method)`: Shale volume from gamma ray.
