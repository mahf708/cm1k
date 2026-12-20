#!/usr/bin/env python3
"""kt.py STEPS LOG...: ms per step of the kernels and regions in logs of cm1k_run with the simple kernel timer."""
import re, sys
n = int(sys.argv[1]); tabs = []
for p in sys.argv[2:]:
    d = {}; name = None
    for l in open(p):
        if l.startswith('- '): name = l[2:].strip()
        elif name and (m := re.match(r'\s*\((\w+)\)\s+([\d.]+)\s+(\d+)', l)): d[(m[1], name)] = (float(m[2])/n*1e3, int(m[3])/n); name = None
    tabs.append(d)
skip = ('rrtmg', 'View::init', 'lw_', 'sw_', 'init')
for reg in (True, False):
    keys = sorted({k for d in tabs for k in d if (k[0].startswith('REG') == reg)}, key=lambda k: -tabs[0].get(k, (0, 0))[0] if k in tabs[0] else -tabs[-1][k][0])
    for k in keys[:30 if reg else 60]:
        print(f"{k[0]:8} {k[1][:48]:48}", *(f"{d.get(k,(0,0))[0]:9.2f} {d.get(k,(0,0))[1]:6.1f}" for d in tabs))
