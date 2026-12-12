# Changelog

## 0.5.0 (2026-12-12)

### Added
- **New module `petrokit.rta` (rate transient analysis):** cumulative production, material-balance time, Blasingame normalised rate with integral and integral-derivative, normalised pressure integral (NPI) with derivative, flowing material balance for undersaturated oil (OOIP and productivity index from flowing data), square-root-of-time linear-flow analysis for fractured wells (xf√k) and the linear-flow pressure solution.
- **New module `petrokit.economics`:** discount factors (end- or mid-period), NPV, IRR, payout, profitability index; monthly well cash flow with working and net revenue interest, severance and ad valorem taxes, NGL, fixed/variable opex, water disposal, capex, abandonment, price and cost escalation and economic-limit truncation; monthly volumes from Arps declines; breakeven oil price; tornado sensitivity.
- New notebook `07_rta_economics.ipynb`; 16 new MCP tools (226 total).

### Final review (randomised stress test, 40,000+ cases)
- **Laplace inversion:** aquifer (WD, pD) and well-test models now use the fixed-Talbot method with overflow-safe Bessel ratios instead of Gaver-Stehfest. Stehfest returned NaN at very small dimensionless times (Bessel underflow) and could oscillate at extreme parameters. WD now matches Edwardson's polynomials to four digits from tD = 1e-6 to 1e3.
- **Verification:** van Everdingen-Hurst influx converted back to pressure with the independent constant-rate solution reproduces the input within 0.1% (now a permanent test).
- **Carter-Tracy:** accuracy statement corrected (error depends on the pressure-history shape, 15-35% low for accelerating decline or sparse points); van Everdingen-Hurst recommended.
- z-factor docstrings flag the near-critical region (Tpr < 1.1, 1 < Ppr < 2) where DAK and Hall-Yarborough can differ by more than 10%.
- `oil_properties(..., co=...)` accepts a measured undersaturated compressibility; docstring notes that Vasquez-Beggs can give Bo slightly below 1 for near-dead oils with a very low bubble point at high pressure.
- Negative skin in the well-test models uses the effective-wellbore-radius form (early-time pressures no longer go negative).
- Tests for previously unexercised branches (radius-of-curvature and balanced-tangential surveys, Eaton resistivity/d-exponent, power-law turbulence, LET tables); line coverage 96%; 234 tests; randomised stress tests (170,000+ cases, two seeds) with physical-bound checks pass with warnings treated as errors; tests also pass in random order.

## 0.4.0 (2026-12-12)

### Added
- **Production:** Hagedorn-Brown vertical multiphase correlation with Griffith bubble-flow correction (`method="hagedorn_brown"` in the traverse, nodal and gas-lift functions that march pressure); Jones-Blount-Glaze IPR fit and rate; gas-lift unloading-valve spacing.
- **PVT:** wet-gas (reservoir) gravity by recombination.
- **Reservoir:** Stiles layered-waterflood performance; Muskat solution-gas-drive prediction with petrokit PVT and Corey gas-oil relative permeability.
- **Well testing:** general model with storage and skin for infinite, closed-circle and Warren-Root dual-porosity reservoirs (`pwd_model`, `model_pressure`) and automatic non-linear matching of k, skin, C, re, ω and λ (`fit_model`).
- **Drilling:** Moore cuttings slip velocity and transport ratio; Bourgoyne-Young ROP model and coefficient fitting; triaxial (von Mises) pipe stress with Lamé solution.
- **Petrophysics:** dual-water saturation; correlation-based depth matching.
- 16 new MCP tools (209 total); new notebook sections.

### Release review
- Every public function now has its own test (199 tests); all 209 MCP tools called end to end; README examples executed.
- Every MCP tool description lists every argument with its unit (new argument glossary).
- Fixed: Vogel and composite IPR returned a negative rate when pwf > p̄ (now 0); drilling pressure-loss functions divided by zero at zero flow (now return zero loss); ESP design gave a misleading reason when the rate exceeded the AOF; surge/swab with a static pipe.
- Verified on Python 3.10-3.13 and with the minimum dependency versions (numpy 1.23.5, scipy 1.9.3, pint 0.22); MCP extra now requires `mcp>=1.22` (older SDKs fail to import with current pydantic).
- CI: minimum-dependency job and lint job.

### Method upgrades (from the review)
- **Bingham-plastic regime:** laminar/turbulent transition now uses the Hedstrom number and Hanks' critical Reynolds number (`critical_reynolds_bingham`), as in Applied Drilling Engineering, instead of a fixed NRe = 2100; results report `NHe` and `NRe_critical`.
- **Aquifer influx:** van Everdingen-Hurst and Carter-Tracy split each history interval into sub-steps (`substeps=10`) with interpolated pressure. VEH is now within 0.6% of the converged solution (was up to 17% low at the first step with 6-month steps) and 80× faster on long histories (vectorised superposition). Carter-Tracy no longer overshoots early (+33% before); its documented inherent accuracy is 3-8%. `substeps=1` reproduces the classic hand calculations.
- **Hagedorn-Brown in deviated wells:** `angle_deg` is honoured (hydrostatic term projected with sin θ, holdup and friction along the pipe); a `ValueError` is raised for horizontal or downhill flow, where Beggs-Brill applies.

## 0.3.0 (2026-12-12)

### Added
- **PVT:** Glaso, Petrosky-Farshad and Al-Marhoun bubble point and Bo; McCain water viscosity; Osif water compressibility; black-oil tables with ECLIPSE `PVTO`, `PVDG` and `PVTW` export.
- **Reservoir:** Carter-Tracy aquifer; LET relative permeability; `SWOF` / `SGOF` tables with ECLIPSE export; Dykstra-Parsons and Lorenz coefficients; Campbell and Cole diagnostic plots.
- **Production:** upward and downward pressure marching (`march_pressure`); dry-gas well static and flowing BHP; continuous gas-lift design (injection point and gas requirement); ESP sizing by total dynamic head; Fetkovich IPR fitting and future IPR; modified hyperbolic decline.
- **Well testing:** wellbore-storage-and-skin type curves (Stehfest) with automatic regression of k, skin and C; sealing-fault model and distance from the slope change; gas Horner analysis in pseudo-pressure.
- **Drilling:** kill sheet (ICP, FCP, strokes, step-down schedule); kick tolerance and MAASP; surge and swab pressures; soft-string torque and drag.
- **Petrophysics:** Pickett regression; Waxman-Smits saturation with Juhasz B.
- 48 new MCP tools (193 total); 30 new tests (140 total); new notebook sections.
- Packaging: `petrokit[all]` extra, sdist contents, PyPI publish workflow.

## 0.2.0
- New modules: production (Beggs-Brill, nodal analysis, chokes, liquid loading, decline, gas wells), well testing (Horner, MDH, drawdown, Bourdet derivative, superposition, pseudo-pressure) and petrophysics (LAS reader, Vsh, porosity, Sw, permeability, quick-look).
- Drilling: API 5C3 casing, directional surveys, power-law hydraulics, nozzle optimisation, cementing.
- Reservoir: van Everdingen-Hurst, Fetkovich and Schilthuis aquifers.

## 0.1.0
- First release: PVT, reservoir and drilling core methods, pint units, MCP server, Claude skill.
