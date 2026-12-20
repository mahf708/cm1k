#!/usr/bin/env python3
"""Check that every \\impl{file}{function, ...} in sec/*.tex names a file under
src/cm1k/ and functions and quoted kernel labels that occur in it (or in its
.hpp/.cpp sibling). Run from anywhere: python3 docs/techreport/check_refs.py"""
import glob, os, re, sys

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.normpath(os.path.join(here, "..", "..", "src", "cm1k"))
bad, n = [], 0
for tex in sorted(glob.glob(os.path.join(here, "sec", "*.tex"))):
    for m in re.finditer(r"\\impl\{([^}]*)\}\{([^}]*)\}", open(tex).read()):
        path, names = m.group(1), m.group(2)
        f = os.path.normpath(os.path.join(root, path))
        if not os.path.exists(f):
            bad.append(f"{os.path.basename(tex)}: no file {path}")
            continue
        base = os.path.splitext(f)[0]
        text = "".join(open(base + e).read() for e in (".hpp", ".cpp", "_impl.hpp") if os.path.exists(base + e))
        text += open(f).read()
        for k in re.findall(r'"([^"]+)"', names):
            n += 1
            if f'"{k}"' not in text:
                bad.append(f"{os.path.basename(tex)}: kernel \"{k}\" not in {path}")
        for name in (x.strip() for x in re.sub(r"\([^)]*\)", "", names).split(",")):
            if not name:
                continue
            n += 1
            if not re.search(r"\b" + re.escape(name.split("::")[-1]) + r"\b", text):
                bad.append(f"{os.path.basename(tex)}: {name} not in {path}")
print(f"{n} references checked, {len(bad)} not found")
for b in bad:
    print("  " + b)
sys.exit(1 if bad else 0)
