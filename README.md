<div align="center">

# petrokit

Petroleum engineering calculations in Python for PVT, reservoir, production, drilling, well testing, rate transient analysis, petrophysics and economics, with unit checking and a Model Context Protocol (MCP) server.

[![tests](https://github.com/matinshahin/petrokit/actions/workflows/tests.yml/badge.svg)](https://github.com/matinshahin/petrokit/actions/workflows/tests.yml)
[![docs](https://github.com/matinshahin/petrokit/actions/workflows/docs.yml/badge.svg)](https://matinshahin.github.io/petrokit)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)
![MCP](https://img.shields.io/badge/MCP-226%20tools-orange)

<img src="https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/nodal.gif" width="760" alt="Nodal analysis as the reservoir depletes, computed with petrokit">

</div>

## Overview

petrokit has eight modules and 226 public functions. They cover fluid properties and simulator PVT tables, material balance, aquifer influx and depletion forecasts, nodal analysis with two multiphase correlations, gas lift and ESP design, uniaxial and triaxial casing design, torque and drag, hole cleaning, well-test model matching (homogeneous, closed and dual porosity), rate transient analysis, LAS interpretation, and well economics with NPV, IRR, payout and breakeven price.

Arguments are plain floats in oilfield units. Any argument may also be a [pint](https://pint.readthedocs.io) quantity in another unit; it is converted on entry, and a quantity with the wrong dimension raises an error.

The `petrokit-mcp` command serves every function as an MCP tool, and the bundled Claude skill describes when and how to use them. An AI assistant connected to the server calls the tested functions rather than computing the results itself.

Each docstring gives the equation, the source reference and the unit of every argument. The 234 tests compare results with published API casing ratings, van Everdingen-Hurst tables, exact geometric and analytical solutions, and round trips on synthetic well tests and logs.

## Modules

| Module | What it does |
|---|---|
| `petrokit.pvt` | Pseudo-criticals (Sutton, Standing), Wichert-Aziz, z-factor (DAK, Hall-Yarborough), Bg, gas density, viscosity (LGE), cg; bubble point and Bo by Standing, Vasquez-Beggs, **Glaso, Petrosky-Farshad, Al-Marhoun**; undersaturated Bo and co, oil viscosity, oil density; McCain water Bw, **viscosity**, Osif compressibility; **black-oil tables exported as ECLIPSE PVTO / PVDG / PVTW**; **wet-gas gravity** by recombination |
| `petrokit.reservoir` | OOIP/OGIP, radial flow, skin, PI, Vogel and composite IPR, Ei transient pressure, Havlena-Odeh, drive indices, p/z, **Campbell and Cole diagnostics**, aquifer influx (van Everdingen-Hurst infinite/finite, **Carter-Tracy**, Fetkovich, Schilthuis), Corey and **LET** relative permeability with **ECLIPSE SWOF / SGOF** export, fractional flow, Welge, Buckley-Leverett, **Dykstra-Parsons and Lorenz** heterogeneity, **Stiles** layered waterflood, **Muskat** solution-gas-drive forecast |
| `petrokit.production` | Beggs-Brill and **Hagedorn-Brown** (vertical and deviated) gradients, tubing traverse up or down with black-oil PVT, nodal analysis, Vogel, composite and **Fetkovich and Jones-Blount-Glaze IPR** (with future IPR), **dry-gas well BHP** (static and flowing), **continuous gas-lift design with unloading-valve spacing**, **ESP sizing**, chokes, Turner/Coleman liquid loading, Arps and **modified hyperbolic** decline, gas deliverability (back-pressure, LIT) |
| `petrokit.drilling` | Hydrostatics, barite weight-up, kick analysis, **kill sheet**, **kick tolerance**, **surge and swab**, Bingham (Hedstrom-number transition) and power-law hydraulics, Fann rheology, ECD, bit hydraulics and nozzle optimisation, API 5C3 casing design, directional surveys, build-and-hold design, **torque and drag (soft string)**, **triaxial (von Mises) stress**, **cuttings transport (Moore)**, **Bourgoyne-Young ROP model and fitting**, cementing, cost per foot, d-exponent, Eaton pore pressure, fracture gradient |
| `petrokit.well_test` | Semilog drawdown, Horner and MDH buildup, Bourdet derivative, storage-and-skin type curves, **closed-circle and dual-porosity (Warren-Root) models with automatic matching**, sealing-fault model, superposition, wellbore storage, Agarwal time, pseudo-pressure, **gas Horner in m(p)** |
| `petrokit.rta` | **Rate transient analysis:** material-balance time, Blasingame normalised rate with integral and derivative, normalised pressure integral (NPI), **flowing material balance** (oil in place and PI from production data), **√t linear-flow analysis** for fractured wells (xf√k) |
| `petrokit.petrophysics` | LAS reader, shale volume, porosity, Archie, Simandoux, Indonesia, Waxman-Smits and **dual-water** Sw, **depth matching**, **Pickett regression**, Rwa, Rw from SP, temperature correction, Timur and Coates permeability, quick-look with cutoffs and net pay |
| `petrokit.economics` | Discount factors (end- or mid-period), **NPV, IRR, payout, profitability index**, monthly **well cash flow** with WI/NRI, severance and ad valorem taxes, NGL, fixed and variable opex, escalation and economic limit, monthly volumes from Arps, **breakeven oil price**, **tornado sensitivity** |

## Install

```bash
pip install petrokit            # library
pip install "petrokit[mcp]"     # library and MCP server
pip install "petrokit[all]"     # plotting, lasio and MCP extras
```

## Quick start

```python
from petrokit import pvt, reservoir, production, drilling, well_test, rta, petrophysics, economics, Q_

# Fluids
pvt.oil_properties(p=2000, T=210, api=35, gamma_g=0.75, Rsb=650)

# Where will this well produce?
production.nodal_analysis(p_avg=3400, J=2.2, pb=2600, p_wh=250, gor=700, api=35, gamma_g=0.75,
                          T_wh=110, T_bh=210, depth=8500, d_in=2.441, water_cut=0.25)
# q_op_STB_d = 1759, pwf_op_psia = 2601

# Is 9-5/8" 47# N-80 strong enough?
drilling.casing_design_check(9.625, 0.472, "N80", collapse_load_psi=3900,
                             burst_load_psi=5600, tension_load_lbf=480000)

# Interpret a buildup (dt, pws: shut-in times in hours and pressures in psia)
well_test.horner_analysis(dt, pws, tp=500, pwf_shutin=3720, q=600, mu=0.8, Bo=1.25,
                          h=40, porosity=0.16, ct=12e-6, rw=0.35)

# Net pay from a LAS file
las = petrophysics.read_las("well.las")
c = las["curves"]
petrophysics.quicklook(c["DEPT"], c["GR"], c["RT"], c["RHOB"], c["NPHI"], rw=0.05)["summary"]

# Match well-test data with a dual-porosity model automatically
well_test.fit_model(t, dp, q=500, mu=1.0, Bo=1.2, h=50, porosity=0.15, ct=1e-5, rw=0.3,
                    model="dual_porosity")
# k_md = 30.0, skin = 1.0, C_bbl_psi = 0.005, omega = 0.05, lambda = 1e-06

# Simulator-ready PVT
print(pvt.eclipse_pvto(pvt.black_oil_table(T=210, api=35, gamma_g=0.75, Rsb=650, p_max=5000)))

# Oil in place from production data (flowing material balance)
rta.flowing_material_balance(q, pwf, Np, pi=4000, ct=1.5e-5)        # N_STB = 2.0e6, PI_STB_d_psi = 1.0

# Is the well worth drilling?
oil = economics.monthly_volumes_from_arps(qi=800, Di_annual_nominal=1.2, b=1.1, months=240)
economics.well_cashflow(oil, oil_price=70, capex=8e6, net_revenue_interest=0.8)["summary"]
economics.breakeven_oil_price(oil, options={"capex": 8e6})

# SI input, oilfield output
drilling.hydrostatic_pressure(Q_(1.44, "g/cm**3"), Q_(3000, "m"))   # 6150.6 psi
```

## Gallery

All figures are generated with petrokit by `python scripts/make_gifs.py`.

| Pressure drawdown (well test) | Waterflood front (reservoir) |
|---|---|
| <img src="https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/drawdown.gif" width="420"> | <img src="https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/buckley_leverett.gif" width="420"> |
| LAS quick-look (petrophysics) | Drilling window (drilling) |
| <img src="https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/quicklook.png" width="420"> | <img src="https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/mud_window.gif" width="300"> |

## Notebooks

[`examples/`](https://github.com/matinshahin/petrokit/tree/main/examples) has one executed notebook per discipline: [PVT](https://github.com/matinshahin/petrokit/blob/main/examples/01_pvt.ipynb), [reservoir](https://github.com/matinshahin/petrokit/blob/main/examples/02_reservoir.ipynb), [production](https://github.com/matinshahin/petrokit/blob/main/examples/03_production.ipynb), [drilling](https://github.com/matinshahin/petrokit/blob/main/examples/04_drilling.ipynb), [well testing](https://github.com/matinshahin/petrokit/blob/main/examples/05_well_test.ipynb), [petrophysics](https://github.com/matinshahin/petrokit/blob/main/examples/06_petrophysics.ipynb) and [RTA and economics](https://github.com/matinshahin/petrokit/blob/main/examples/07_rta_economics.ipynb).

## Use with AI assistants

### MCP server

```bash
claude mcp add petrokit -- petrokit-mcp            # Claude Code (after pip install "petrokit[mcp]")
```

Claude Desktop (`claude_desktop_config.json`):

```json
{ "mcpServers": { "petrokit": { "command": "petrokit-mcp" } } }
```

Tools are named `<module>_<function>`, for example `production_nodal_analysis`, `drilling_collapse_rating` or `petrophysics_quicklook`. Each tool description is the function docstring with the unit of every argument.

### Claude skill

[`skills/petrokit/SKILL.md`](https://github.com/matinshahin/petrokit/blob/main/skills/petrokit/SKILL.md) tells Claude when to use petrokit, which method to choose by default and how to report a calculation. To install it, compress the folder to a zip file and upload it as a skill.

## Accuracy and scope

The functions implement engineering correlations and analytical models. Each has a validity range, stated in its docstring. They are intended for screening, design checks and analysis; critical designs should be confirmed against company standards and qualified software. The choice of correlation affects the answer. Beggs-Brill and Hagedorn-Brown, for example, typically differ by 5-20% on the same well, so both should be compared when a result is close to a decision threshold.

## References

Methods follow their original papers and the standard texts, including McCain, *The Properties of Petroleum Fluids*; Ahmed, *Reservoir Engineering Handbook*; Guo, Lyons & Ghalambor, *Petroleum Production Engineering*; Bourgoyne et al., *Applied Drilling Engineering*; Lee, Rollins & Spivey, *Pressure Transient Testing*; Asquith & Krygowski, *Basic Well Log Analysis*; and API Bulletin 5C3. See [docs/references.md](https://github.com/matinshahin/petrokit/blob/main/docs/references.md).

## Development

```bash
pip install -e ".[dev]"
pytest                                # 234 tests
python scripts/make_gifs.py           # animations
python scripts/build_notebooks.py     # notebooks
python scripts/gen_skill_index.py     # refresh skill and docs function index
```

Planned work is listed in [ROADMAP.md](https://github.com/matinshahin/petrokit/blob/main/ROADMAP.md). [CONTRIBUTING.md](https://github.com/matinshahin/petrokit/blob/main/CONTRIBUTING.md) describes how to add a method.

## Author

Matin Shahin, petroleum engineer and AI scientist ([matinshahin.github.io](https://matinshahin.github.io/))

petrokit is released under the MIT License. To cite it, use [CITATION.cff](https://github.com/matinshahin/petrokit/blob/main/CITATION.cff).
