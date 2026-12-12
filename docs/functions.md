# Function index

### `petrokit.pvt`: PVT (McCain; Ahmed)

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

### `petrokit.reservoir`: Reservoir (Ahmed)

- `buckley_leverett_profile(pv_injected, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no, n)`: Water-saturation profile versus dimensionless distance x_D at a given
- `composite_ipr(pwf, p_avg, pb, J)`: Generalised IPR for an undersaturated reservoir: straight line above pb,
- `corey_relperm(sw, swc, sor, krw_max, kro_max, nw, no)`: Corey water-oil relative permeabilities.
- `drive_indices(Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi, N, m, We, Wp, Bw)`: Drive indices (depletion, gas-cap, water) at one time step; they sum to 1
- `fractional_flow(sw, mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no)`: Water fractional flow (horizontal, no capillary pressure).
- `gas_recovery_factor_volumetric(Bgi, Bga)`: Recovery factor of a volumetric (no water drive) gas reservoir.
- `havlena_odeh_terms(p, Np, Rp, Bo, Rs, Bg, Boi, Rsi, Bgi, Wp, Bw, m, cw, cf, swi)`: Underground withdrawal F and expansion terms Eo, Eg, Ef,w for an oil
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
- `vogel_ipr(pwf, p_avg, qmax)`: Vogel (1968) IPR for a saturated (solution-gas drive) oil well, STB/d.
- `vogel_qmax(q_test, pwf_test, p_avg)`: AOF (qmax) from one Vogel well test, STB/d.
- `welge_tangent(mu_w, mu_o, swc, sor, krw_max, kro_max, nw, no, n)`: Welge tangent construction for a waterflood.

### `petrokit.drilling`: Drilling (Bourgoyne et al.)

- `annular_capacity(hole_diameter_in, pipe_od_in)`: Annular capacity, bbl/ft = (dh² - dp²) / 1029.4.
- `annular_velocity(q, d_hole, d_pipe)`: Mean annular velocity, ft/s.  v = q / (2.448 (d2² - d1²)).
- `barite_to_weight_up(V1, rho1, rho2, rho_b, final_volume_fixed)`: Barite needed to raise mud density from ρ1 to ρ2 (ideal mixing).
- `bingham_annulus_loss(q, d_hole, d_pipe, rho, pv, yp, length)`: Frictional pressure loss of a Bingham-plastic mud in a concentric annulus
- `bingham_pipe_loss(q, d, rho, pv, yp, length)`: Frictional pressure loss of a Bingham-plastic mud inside a pipe.
- `bit_hydraulics(q, rho, nozzles_32nds, Cd, bit_diameter_in, pump_pressure_psi)`: Pressure drop and hydraulic power at the bit.
- `buoyancy_factor(rho_mud, rho_steel)`: Buoyancy factor for steel tubulars, BF = 1 - ρm/ρsteel.
- `corrected_d_exponent(d, normal_gradient_ppg, mud_density_ppg)`: Mud-weight-corrected d-exponent, dc = d · (ρn / ρe).
- `d_exponent(rop_ft_hr, rpm, wob_klbf, bit_diameter_in)`: Drilling exponent d (Jorden & Shirley, 1966).
- `eaton_pore_pressure(depth, observed, normal, overburden_grad, normal_grad, method, exponent)`: Pore pressure from a log or drilling parameter, Eaton (1975).
- `ecd(rho, annular_loss, depth)`: Equivalent circulating density, ppg.  ECD = ρ + Δp_annulus / (0.052 D).
- `equivalent_mud_weight(pressure, depth)`: Mud density that would balance ``pressure`` at ``depth``, ppg.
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
- `pipe_velocity(q, d)`: Mean velocity in a pipe, ft/s.  v = q / (2.448 d²).
