#!/usr/bin/env python3
"""Write src/cm1k/share/cm1k_namelist_groups.inc: every namelist group
CM1 reads and its variables, from cm1-ucla input.F and param.F.

    scripts/gen_namelist_groups.py          # rewrite the file
    scripts/gen_namelist_groups.py --check  # exit 1 if it is stale
"""

import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "src/cm1k/share/cm1k_namelist_groups.inc"
SRC = Path(os.environ.get("CM1_SRC", ROOT / "externals/cm1-ucla/cm1r21.0/src"))


def groups():
    out = {}
    for fname in ("input.F", "param.F"):
        text = (SRC / fname).read_text()
        text = "\n".join(line.split("!")[0] for line in text.splitlines())
        text = re.sub(r"&\s*\n", " ", text)
        for m in re.finditer(r"namelist\s*/\s*(\w+)\s*/([^\n]*)", text, re.I):
            out[m.group(1).lower()] = [
                n.lower() for n in re.split(r"[,\s]+", m.group(2)) if n
            ]
    return out


def render():
    lines = [
        "// Generated from cm1-ucla input.F and param.F by scripts/gen_namelist_groups.py;",
        "// do not edit. One {group, variable} pair per namelist variable CM1 reads.",
    ]
    for g, names in groups().items():
        for n in names:
            lines.append(f'{{"{g}", "{n}"}},')
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    text = render()
    if "--check" in sys.argv[1:]:
        if OUT.read_text() != text:
            sys.exit(f"{OUT} is stale: run {sys.argv[0]}")
    else:
        OUT.write_text(text)
