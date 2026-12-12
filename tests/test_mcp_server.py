import asyncio

import pytest

from petrokit.mcp_server import iter_functions

mcp = pytest.importorskip("mcp")


def test_every_function_has_a_docstring():
    for name, fn in iter_functions():
        assert fn.__doc__ and len(fn.__doc__.strip()) > 20, name


def test_server_lists_and_calls_tools():
    from petrokit.mcp_server import build_server

    server = build_server()

    async def run():
        tools = await server.list_tools()
        names = {t.name for t in tools}
        assert {"pvt_z_factor", "reservoir_vogel_ipr", "drilling_kill_mud_weight"} <= names
        tool = next(t for t in tools if t.name == "pvt_z_factor")
        schema = getattr(tool, "input_schema", None) or tool.inputSchema
        assert {"p", "T", "gamma_g"} <= set(schema["properties"])
        res = await server.call_tool("drilling_kill_mud_weight", {"rho_mud": 10, "sidpp": 520, "depth": 10000})
        return res

    res = asyncio.run(run())
    # mcp 1.x returns (content, structured) or a list; mcp 2.x a CallToolResult
    if hasattr(res, "content"):
        content = res.content
    elif isinstance(res, tuple):
        content = res[0]
    else:
        content = res
    assert float(content[0].text) == pytest.approx(11.0)


def test_every_argument_has_a_described_unit():
    """Each tool argument is documented in the docstring or by the glossary."""
    import inspect

    from petrokit.mcp_server import _documented_in_args, tool_description

    missing = []
    for name, fn in iter_functions():
        desc = tool_description(name, fn)
        for p in inspect.signature(fn).parameters:
            if not _documented_in_args(desc, p) or f"- {p}: see description" in desc:
                missing.append(f"{name}:{p}")
    assert not missing, missing
