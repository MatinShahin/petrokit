# Changelog

## 0.4.0 (2026-12-12)

### Added
- **Production:** Hagedorn-Brown vertical multiphase correlation with Griffith bubble-flow correction (`method="hagedorn_brown"` in the traverse, nodal and gas-lift functions that march pressure); Jones-Blount-Glaze IPR fit and rate; gas-lift unloading-valve spacing.
- **PVT:** wet-gas (reservoir) gravity by recombination.
- **Reservoir:** Stiles layered-waterflood performance; Muskat solution-gas-drive prediction with petrokit PVT and Corey gas-oil relative permeability.
- **Well testing:** general model with storage and skin for infinite, closed-circle and Warren-Root dual-porosity reservoirs (`pwd_model`, `model_pressure`) and automatic non-linear matching of k, skin, C, re, ω and λ (`fit_model`).
- **Drilling:** Moore cuttings slip velocity and transport ratio; Bourgoyne-Young ROP model and coefficient fitting; triaxial (von Mises) pipe stress with Lamé solution.
- **Petrophysics:** dual-water saturation; correlation-based depth matching.
- 16 new MCP tools (209 total); 20 new tests (160 total); new notebook sections.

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
