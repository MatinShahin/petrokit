<div align="center">

# petrokit

**Petroleum engineering calculations from the classic textbooks, as a tested Python library, an MCP server and a Claude skill.**

[![tests](https://github.com/matinshahin/petrokit/actions/workflows/tests.yml/badge.svg)](https://github.com/matinshahin/petrokit/actions/workflows/tests.yml)
[![docs](https://github.com/matinshahin/petrokit/actions/workflows/docs.yml/badge.svg)](https://matinshahin.github.io/petrokit)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)

<img src="assets/drawdown.gif" width="820" alt="Pressure drawdown around a producing well, computed with petrokit">

</div>

petrokit turns the methods of three standard petroleum engineering textbooks into small, documented, unit-aware functions:

| Book | Module | Topics covered so far |
|---|---|---|
| W. D. McCain Jr., *The Properties of Petroleum Fluids* | `petrokit.pvt` | pseudo-criticals (Sutton, Standing), Wichert-Aziz sour-gas correction, z-factor (Dranchuk-Abou-Kassem, Hall-Yarborough), Bg, gas density, viscosity (Lee-Gonzalez-Eakin), cg; bubble point, Rs, Bo (Standing, Vasquez-Beggs), undersaturated Bo and co, oil viscosity (Beggs-Robinson, Vasquez-Beggs), oil density; water Bw and brine density |
| T. Ahmed, *Reservoir Engineering Handbook* | `petrokit.reservoir` | OOIP and OGIP, steady and pseudo-steady radial flow, skin, productivity index, Vogel and composite IPR, line-source (Ei) transient pressure, semilog approximation, radius of investigation, Havlena-Odeh material balance, drive indices, p/z plot, Corey relative permeability, fractional flow, Welge tangent, Buckley-Leverett profile |
| A. T. Bourgoyne Jr. et al., *Applied Drilling Engineering* | `petrokit.drilling` | hydrostatic pressure, equivalent mud weight, buoyancy, barite weight-up, kick density, formation pressure, kill mud weight, Newtonian and Bingham-plastic pipe/annulus losses, ECD, bit hydraulics (Δp, HHP, HSI, jet impact force), nozzle sizing, d-exponent, Eaton pore pressure, Hubbert-Willis, Eaton and Matthews-Kelly fracture gradient |

Every function states its equation and the unit of each argument in its docstring, and is covered by tests.

## Install

```bash
pip install git+https://github.com/matinshahin/petrokit            # library
pip install "petrokit[mcp] @ git+https://github.com/matinshahin/petrokit"   # + MCP server
```

## Quick start

```python
from petrokit import pvt, reservoir, drilling, Q_

# Gas z-factor and properties at 2,500 psia, 190 °F, 0.70 gravity, 8% H2S
pvt.gas_properties(p=2500, T=190, gamma_g=0.70, y_h2s=0.08)

# Black oil above or below the bubble point
pvt.oil_properties(p=2000, T=210, api=35, gamma_g=0.75, Rsb=650)
# {'state': 'saturated', 'pb_psia': 2806, 'Rs_scf_STB': 434, 'Bo_rb_STB': 1.27, ...}

# Vogel IPR from one test
qmax = reservoir.vogel_qmax(q_test=900, pwf_test=1600, p_avg=2800)

# Kill mud weight after a kick
drilling.kill_mud_weight(rho_mud=11.0, sidpp=420, depth=11200)   # 11.72 ppg
```

### Units

Functions take **oilfield units** (psia, °F, ft, md, cp, STB/d, ppg, gpm, ...) as plain floats. Pass a [pint](https://pint.readthedocs.io) quantity instead and it is converted for you; a wrong dimension raises an error instead of giving a silently wrong answer:

```python
drilling.hydrostatic_pressure(Q_(1.44, "g/cm**3"), Q_(3000, "m"))   # -> 6150.6 psi
pvt.z_factor(Q_(17.2, "MPa"), Q_(88, "degC"), 0.70)                # -> 0.870
```

## Animations

Every animation is computed with petrokit itself (`python scripts/make_gifs.py`).

| Waterflood front (Ahmed) | Drilling window (Bourgoyne) |
|---|---|
| <img src="assets/buckley_leverett.gif" width="420"> | <img src="assets/mud_window.gif" width="300"> |

## Worked examples

One notebook per book in [`examples/`](examples), using our own input data:

- [`01_pvt_mccain.ipynb`](examples/01_pvt_mccain.ipynb)
- [`02_reservoir_ahmed.ipynb`](examples/02_reservoir_ahmed.ipynb)
- [`03_drilling_bourgoyne.ipynb`](examples/03_drilling_bourgoyne.ipynb)

## Use it from an AI assistant

### MCP server

`petrokit-mcp` exposes all 74 functions as [Model Context Protocol](https://modelcontextprotocol.io) tools (`pvt_z_factor`, `reservoir_vogel_ipr`, `drilling_kill_mud_weight`, ...). An LLM can then call tested calculations instead of doing the arithmetic in its head.

Claude Desktop (`claude_desktop_config.json`):

```json
{
  "mcpServers": {
    "petrokit": { "command": "petrokit-mcp" }
  }
}
```

Claude Code:

```bash
claude mcp add petrokit -- petrokit-mcp
```

### Claude skill

[`skills/petrokit/SKILL.md`](skills/petrokit/SKILL.md) teaches Claude when and how to use the library: unit handling, default methods, and how to present a worked solution. Zip the `skills/petrokit` folder and upload it as a skill.

## About textbook problems

This repository implements the **methods** described in the books. It does not reproduce problem statements, figures, tables or solutions from them, which are the publishers' copyright. Examples use original input data; where a function follows a specific book section, the docstring names the method and its original paper.

## Development

```bash
git clone https://github.com/matinshahin/petrokit && cd petrokit
pip install -e ".[dev]"
pytest                               # tests
python scripts/make_gifs.py          # animations
python scripts/gen_skill_index.py    # refresh the skill and docs function index
```

See [ROADMAP.md](ROADMAP.md) for what's next and [CONTRIBUTING.md](CONTRIBUTING.md) for how to add a method.

## Citation

If petrokit helps your work, please cite it (see [`CITATION.cff`](CITATION.cff)).

## Author

**Matin Shahin**, petroleum engineer and AI scientist · [matinshahin.github.io](https://matinshahin.github.io/)

MIT licensed.
