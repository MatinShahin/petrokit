"""Regenerate the function index in skills/petrokit/SKILL.md and docs/functions.md
from the package docstrings. Run after adding functions:

    python scripts/gen_skill_index.py
"""
from __future__ import annotations

import inspect
import pathlib
import re

from petrokit.mcp_server import MODULES

ROOT = pathlib.Path(__file__).resolve().parents[1]
TITLES = {"pvt": "PVT", "reservoir": "Reservoir engineering", "production": "Production engineering",
          "drilling": "Drilling engineering", "well_test": "Pressure-transient analysis", "rta": "Rate transient analysis", "economics": "Economics",
          "petrophysics": "Petrophysics and well logs"}


def index_markdown() -> str:
    lines = []
    for prefix, mod in MODULES.items():
        lines.append(f"\n### `petrokit.{prefix}`: {TITLES[prefix]}\n")
        for name in sorted(mod.__all__):
            fn = getattr(mod, name)
            if not inspect.isfunction(fn):
                continue
            sig = ", ".join(inspect.signature(fn).parameters)
            doc = (inspect.getdoc(fn) or "").split("\n\n")[0]
            first = " ".join(doc.split())
            if not first.endswith((".", ")")):
                first += "."
            lines.append(f"- `{name}({sig})`: {first}")
    return "\n".join(lines) + "\n"


def main():
    idx = index_markdown()
    skill = ROOT / "skills" / "petrokit" / "SKILL.md"
    text = skill.read_text()
    text = re.sub(
        r"(<!-- BEGIN FUNCTION INDEX.*?-->)(.*?)(<!-- END FUNCTION INDEX -->)",
        lambda m: m.group(1) + "\n" + idx + m.group(3),
        text,
        flags=re.S,
    )
    skill.write_text(text)
    (ROOT / "docs" / "functions.md").write_text("# Function index\n" + idx)
    print("updated", skill, "and docs/functions.md")


if __name__ == "__main__":
    main()
