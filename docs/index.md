# petrokit

An engineering toolkit for the whole well lifecycle (PVT, reservoir, production, drilling, well testing and petrophysics), unit-safe, tested and ready for AI assistants through MCP.

![drawdown](https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/nodal.gif)

```bash
pip install git+https://github.com/matinshahin/petrokit
```

```python
from petrokit import pvt
pvt.gas_properties(p=2500, T=190, gamma_g=0.70)
```

Start with the [function index](functions.md) or the API pages.
