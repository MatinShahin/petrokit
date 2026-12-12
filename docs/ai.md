# Using petrokit from AI assistants

## MCP server

```bash
pip install "petrokit[mcp] @ git+https://github.com/matinshahin/petrokit"
claude mcp add petrokit -- petrokit-mcp      # Claude Code
```

Claude Desktop: add `{"mcpServers": {"petrokit": {"command": "petrokit-mcp"}}}` to `claude_desktop_config.json`.

Every public function becomes a tool named `<module>_<function>`; its description is the docstring, including units.

## Claude skill

The folder `skills/petrokit` holds a `SKILL.md` that tells Claude when to use petrokit, which default methods to pick, and how to present a worked solution.
