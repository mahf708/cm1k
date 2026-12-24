#!/usr/bin/env python3
"""radheat.py > radheat_tv.dat: the radiative tendency of LBA (lba_radiation.txt) as a file for do_radheat_tv, in K/s.

The table starts 10 min after the start and 42.5 m above the ground: its first time and lowest level are used before and below. Above it: zero.
"""
import os

rows = [[float(x) for x in s.split()] for s in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lba_radiation.txt")) if s[0] != "#"]
z = [0.0] + [r[0] for r in rows] + [23000.0, 40000.0]
print("LBA radiative tendency of temperature, Grabowski et al. (2006)")
print(len(z), 37)
print("z dtdt")
for n in range(37):
    print(f"{600.0 * n:.1f}")
    x = [r[max(n, 1)] for r in rows]
    for h, v in zip(z, [x[0]] + x + [0.0, 0.0]):
        print(f"{h:.2f} {v / 86400:.7e}")
