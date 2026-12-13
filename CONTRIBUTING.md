# Contributing

New methods are accepted when they include the following.

1. A function in the appropriate module (`pvt`, `reservoir`, `production`,
   `drilling`, `well_test`, `rta`, `petrophysics` or `economics`) that
   - takes oilfield units as floats,
   - applies `@field_units` to its dimensional arguments so that pint quantities are accepted,
   - returns a float, or a dict of floats with the unit in each key name (`"dp_psi"`),
   - has a docstring whose first line names the method and its author and year,
     followed by the equation and each argument with its unit.
2. Tests in `tests/`. Checks that do not depend on reading values from a chart are
   preferred: limiting cases, inverse relations (pb and Rs, for example), mass or
   volume balances, agreement between independent methods, and published values
   from the original paper.
3. An export in the module's `__init__.py`. The MCP server registers exported
   functions automatically. After adding one, run `python scripts/gen_skill_index.py`.

Problem statements, tables, figures and solutions from textbooks must not be
copied into the repository. Use original example inputs.
