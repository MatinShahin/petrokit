# petrokit

petrokit is a Python library of petroleum engineering calculations for PVT, reservoir, production, drilling, well testing, rate transient analysis, petrophysics and economics. Inputs are checked for units, and every function is available to AI assistants through an MCP server.

![Nodal analysis](https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/nodal.gif)

```bash
pip install petrokit
```

```python
from petrokit import pvt
pvt.gas_properties(p=2500, T=190, gamma_g=0.70)
```

The [function index](functions.md) lists every public function. The API pages give the full documentation for each module.
