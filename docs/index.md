# petrokit

Petroleum engineering calculations from the classic textbooks (McCain, Ahmed, Bourgoyne et al.), as a tested Python library, an MCP server and a Claude skill.

![drawdown](https://raw.githubusercontent.com/matinshahin/petrokit/main/assets/drawdown.gif)

```bash
pip install git+https://github.com/matinshahin/petrokit
```

```python
from petrokit import pvt
pvt.gas_properties(p=2500, T=190, gamma_g=0.70)
```

Start with the [function index](functions.md) or the API pages.
