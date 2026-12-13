"""MCP server: exposes every petrokit function as a tool for AI assistants.

Run it with ``petrokit-mcp`` (stdio transport) after
``pip install "petrokit[mcp]"``, then add it to Claude Desktop, Claude Code
or any MCP client. Tool names are ``<module>_<function>``, e.g.
``pvt_z_factor`` or ``drilling_kill_mud_weight``; each tool's description is
the function's docstring, with the units of every argument.

Why: an LLM asked a petroleum engineering question can call tested,
textbook-correct functions instead of doing the arithmetic in its head.
"""
from __future__ import annotations

import functools
import inspect
import math

from . import drilling, economics, petrophysics, production, pvt, reservoir, rta, well_test

MODULES = {"pvt": pvt, "reservoir": reservoir, "production": production, "drilling": drilling,
           "well_test": well_test, "rta": rta, "petrophysics": petrophysics, "economics": economics}


def iter_functions():
    """Yield ``(tool_name, function)`` for every public petrokit function."""
    for prefix, mod in MODULES.items():
        for name in sorted(mod.__all__):
            fn = getattr(mod, name)
            if inspect.isfunction(fn):
                yield f"{prefix}_{name}", fn


def _documented_in_args(doc: str, name: str) -> bool:
    """True if the docstring has an ``Args`` line for ``name`` (alone or in a group)."""
    import re

    return bool(re.search(r"^\s*(- )?" + re.escape(name) + r"\b[^\n]*:", doc, re.M)
                or re.search(r"^\s*[\w, ]*\b" + re.escape(name) + r"\b[\w, ]*:", doc, re.M))


def tool_description(tool_name: str, fn) -> str:
    """Docstring plus a per-argument unit line for every argument the docstring
    does not document on its own line (from :mod:`petrokit._glossary`)."""
    from ._glossary import describe

    doc = inspect.getdoc(fn) or ""
    module = tool_name.split("_")[0] if not tool_name.startswith("well_test") else "well_test"
    extra = []
    for name, par in inspect.signature(fn).parameters.items():
        if _documented_in_args(doc, name):
            continue
        text = describe(tool_name, module, name) or "see description"
        default = "" if par.default is inspect._empty else f" (default {par.default!r})"
        extra.append(f"- {name}: {text}{default}")
    if extra:
        doc += "\n\nArguments:\n" + "\n".join(extra)
    return doc


def _clean(value):
    """Make results JSON-safe: convert numpy scalars and arrays to Python types and NaN to None."""
    try:
        import numpy as np

        if isinstance(value, np.ndarray):
            return [_clean(v) for v in value.tolist()]
        if isinstance(value, np.generic):
            value = value.item()
    except ImportError:  # pragma: no cover
        pass
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {k: _clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    return value


def _as_tool(fn):
    @functools.wraps(fn)
    def tool(*args, **kwargs):
        return _clean(fn(*args, **kwargs))

    tool.__signature__ = inspect.signature(fn)
    return tool


def build_server():
    try:  # mcp >= 2
        from mcp.server.mcpserver import MCPServer as Server
    except ImportError:  # mcp 1.x
        from mcp.server.fastmcp import FastMCP as Server

    server = Server(
        "petrokit",
        instructions=(
            "Petroleum engineering calculations: PVT, reservoir (material balance, aquifers, "
            "inflow), production (Beggs-Brill VLP, nodal analysis, chokes, decline curves, gas "
            "wells), drilling (hydraulics, casing, directional, well control), well testing "
            "(Horner, derivative, model matching), rate transient analysis (Blasingame, NPI, flowing "
            "material balance, linear flow), petrophysics (Vsh, porosity, Sw, LAS quick-look) and "
            "economics (NPV, IRR, payout, well cash flow, breakeven, tornado). All "
            "inputs and outputs are oilfield units as stated in each tool description (psia, °F, "
            "ft, md, cp, STB/d, ppg, gpm). Convert user values to these units before calling, and "
            "report the method name with the result."
        ),
    )
    for tool_name, fn in iter_functions():
        server.add_tool(_as_tool(fn), name=tool_name, description=tool_description(tool_name, fn))
    return server


def main():  # pragma: no cover (entry point)
    build_server().run()


if __name__ == "__main__":  # pragma: no cover
    main()
