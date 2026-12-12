# Contributing

Thanks for helping. A new method is welcome if it comes with:

1. **A function** in the right module (`pvt`, `reservoir`, `production`, `drilling`,
   `well_test`, `rta`, `petrophysics`, `economics`) that
   - takes oilfield units as floats,
   - uses `@field_units(...)` for its dimensional arguments so pint quantities work,
   - returns a float, or a dict of floats with the unit in each key name (`"dp_psi"`),
   - has a docstring whose first line names the method and author/year, then the
     equation, then each argument with its unit.
2. **Tests** in `tests/`. Prefer checks that do not depend on reading a chart:
   limiting cases, inverses (pb ↔ Rs), mass or volume balances, agreement between
   independent methods, and published values from the method's *original paper*.
3. **An export** in the module's `__init__.py`. The MCP server picks it up
   automatically. Then run `python scripts/gen_skill_index.py`.

Please do not copy problem statements, tables, figures or solutions from
textbooks into the repository; write your own example inputs.
