# Using petrokit from AI assistants

## MCP server

```bash
pip install "petrokit[mcp]"
claude mcp add petrokit -- petrokit-mcp      # Claude Code
```

For Claude Desktop, add `{"mcpServers": {"petrokit": {"command": "petrokit-mcp"}}}` to `claude_desktop_config.json`.

Each public function is served as a tool named `<module>_<function>`. The tool description is the function docstring, including the unit of every argument.

## Claude skill

The folder `skills/petrokit` holds a `SKILL.md` that tells Claude when to use petrokit, which methods to use by default and how to present a worked solution.
