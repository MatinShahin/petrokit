<div align="center">

# petrokit

**An engineering toolkit for the whole well lifecycle: PVT, reservoir, production, drilling, well testing and petrophysics. Unit-safe, tested, and ready for AI assistants through MCP.**

[![tests](https://github.com/matinshahin/petrokit/actions/workflows/tests.yml/badge.svg)](https://github.com/matinshahin/petrokit/actions/workflows/tests.yml)
[![docs](https://github.com/matinshahin/petrokit/actions/workflows/docs.yml/badge.svg)](https://matinshahin.github.io/petrokit)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)
![MCP](https://img.shields.io/badge/MCP-145%20tools-orange)

<img src="assets/nodal.gif" width="760" alt="Nodal analysis as the reservoir depletes, computed with petrokit">

</div>

## Why petrokit

- **Covers the whole lifecycle.** Six modules, 145 functions, from fluid properties to a casing check, a Horner analysis or a LAS quick-look.
- **Unit-safe.** Pass plain floats in oilfield units, or [pint](https://pint.readthedocs.io) quantities in any unit. Wrong dimensions raise an error instead of giving a silently wrong answer.
- **Built for AI assistants.** `petrokit-mcp` serves every function as a Model Context Protocol tool, and a bundled Claude skill teaches the assistant how to use them. The assistant calls tested calculations instead of doing the arithmetic itself.
- **Verifiable.** Every docstring states the equation, the reference and the unit of each argument. Tests check against published API casing ratings, van Everdingen-Hurst tables, exact geometric and analytical solutions, and round trips on synthetic well tests and logs.

## Modules

| Module | What it does |
|---|---|
| `petrokit.pvt` | Pseudo-criticals (Sutton, Standing), Wichert-Aziz, z-factor (DAK, Hall-Yarborough), Bg, gas density, viscosity (LGE), cg; bubble point, Rs, Bo (Standing, Vasquez-Beggs), undersaturated Bo and co, oil viscosity (Beggs-Robinson, Vasquez-Beggs), oil density; McCain water Bw, brine density |
| `petrokit.reservoir` | OOIP/OGIP, steady and pseudo-steady radial flow, skin, PI, Vogel and composite IPR, Ei transient pressure, radius of investigation, Havlena-Odeh material balance, drive indices, p/z, **aquifer influx** (van Everdingen-Hurst infinite and finite, Fetkovich, Schilthuis), Corey relative permeability, fractional flow, Welge, Buckley-Leverett |
| `petrokit.production` | **Beggs-Brill** multiphase gradient and flow pattern, tubing pressure traverse (VLP) with black-oil PVT, **nodal analysis**, choke correlations (Gilbert, Ros, Baxendell, Achong), Turner and Coleman liquid loading, **Arps decline** (rate, cumulative, EUR, fitting), gas-well deliverability (back-pressure, LIT, pseudo-steady state with non-Darcy flow) |
| `petrokit.drilling` | Hydrostatics, barite weight-up, kick analysis and kill mud, Bingham and **power-law** hydraulics, Fann rheology, ECD, bit hydraulics, **nozzle and flow-rate optimisation**, **API 5C3 casing** collapse, burst and tension with design check, **directional surveys** (minimum curvature, balanced tangential, radius of curvature), build-and-hold design, cement volumes, cost per foot, d-exponent, Eaton pore pressure, fracture gradient |
| `petrokit.well_test` | Semilog drawdown, **Horner** and MDH buildup with automatic radial-flow window, **Bourdet derivative**, wellbore storage, variable-rate superposition, Agarwal equivalent time, real-gas pseudo-pressure |
| `petrokit.petrophysics` | **LAS reader**, shale volume (linear, Larionov, Clavier, Steiber), density, sonic and neutron-density porosity, Archie, **Simandoux** and **Indonesia** Sw, Rwa, Rw from SP, Arps temperature correction, Timur and Coates permeability, **quick-look with cutoffs and net-pay summary** |

## Install

```bash
pip install git+https://github.com/matinshahin/petrokit                   # library
pip install "petrokit[mcp] @ git+https://github.com/matinshahin/petrokit"   # + MCP server
```

## Quick start

```python
from petrokit import pvt, reservoir, production, drilling, well_test, petrophysics, Q_

# Fluids
pvt.oil_properties(p=2000, T=210, api=35, gamma_g=0.75, Rsb=650)

# Where will this well produce?
production.nodal_analysis(p_avg=3400, J=2.2, pb=2600, p_wh=250, gor=700, api=35, gamma_g=0.75,
                          T_wh=110, T_bh=210, depth=8500, d_in=2.441, water_cut=0.25)
# {'q_op_STB_d': 1759, 'pwf_op_psia': 2601, ...}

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

# Any units in, oilfield units out
drilling.hydrostatic_pressure(Q_(1.44, "g/cm**3"), Q_(3000, "m"))   # 6150.6 psi
```

## Gallery

Every picture is computed with petrokit (`python scripts/make_gifs.py`).

| Pressure drawdown (well test) | Waterflood front (reservoir) |
|---|---|
| <img src="assets/drawdown.gif" width="420"> | <img src="assets/buckley_leverett.gif" width="420"> |
| **LAS quick-look (petrophysics)** | **Drilling window (drilling)** |
| <img src="assets/quicklook.png" width="420"> | <img src="assets/mud_window.gif" width="300"> |

## Notebooks

[`examples/`](examples) has one executed notebook per discipline: [PVT](examples/01_pvt.ipynb), [reservoir](examples/02_reservoir.ipynb), [production](examples/03_production.ipynb), [drilling](examples/04_drilling.ipynb), [well testing](examples/05_well_test.ipynb) and [petrophysics](examples/06_petrophysics.ipynb).

## Use it from an AI assistant

### MCP server

```bash
claude mcp add petrokit -- petrokit-mcp            # Claude Code
```

Claude Desktop (`claude_desktop_config.json`):

```json
{ "mcpServers": { "petrokit": { "command": "petrokit-mcp" } } }
```

Tools are named `<module>_<function>`, e.g. `production_nodal_analysis`, `drilling_collapse_rating` or `petrophysics_quicklook`. Each tool's description is the function's docstring, with units.

### Claude skill

[`skills/petrokit/SKILL.md`](skills/petrokit/SKILL.md) tells Claude when to reach for petrokit, which methods to default to, and how to present a calculation. Zip the folder and upload it as a skill.

## Accuracy and scope

These are engineering correlations and analytical models, and each has a validity range, given in its docstring. Use them for screening, design checks and analysis, and confirm critical designs with your company's standards and software. Where a method is simplified (for example the Bingham-plastic turbulence criterion), the docstring says so.

## References

Methods follow their original papers and the standard texts, including McCain, *The Properties of Petroleum Fluids*; Ahmed, *Reservoir Engineering Handbook*; Guo, Lyons & Ghalambor, *Petroleum Production Engineering*; Bourgoyne et al., *Applied Drilling Engineering*; Lee, Rollins & Spivey, *Pressure Transient Testing*; Asquith & Krygowski, *Basic Well Log Analysis*; and API Bulletin 5C3. See [docs/references.md](docs/references.md).

## Development

```bash
pip install -e ".[dev]"
pytest                                # 110 tests
python scripts/make_gifs.py           # animations
python scripts/build_notebooks.py     # notebooks
python scripts/gen_skill_index.py     # refresh skill and docs function index
```

[ROADMAP.md](ROADMAP.md) lists what's next; [CONTRIBUTING.md](CONTRIBUTING.md) explains how to add a method.

## Author

**Matin Shahin**, petroleum engineer and AI scientist · [matinshahin.github.io](https://matinshahin.github.io/)

MIT licensed. If petrokit helps your work, please cite it ([CITATION.cff](CITATION.cff)).
