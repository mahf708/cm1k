#!/usr/bin/env python3
"""Largest cloud by time (Raghunathan et al. 2025, section 2.3.1): the largest 4-connected patch with LWP > 0.01 kg/m2; its length is the root of its area.

  cloud_size.py RUN_OR_MONC_FILE OUT.txt     table of all maps; MONC's file is d20200202_diagnostic_2d.nc of the archive
  cloud_size.py --parts FULL_RUN SMALL_RUN   the largest cloud in parts of the full box as wide as the small box, against both boxes:
                                             how much of the growth with the box is sampling

LWP is cloud and rain water in both models. Patches join over the periodic edges, but not in the parts.
OUT.txt: hour, area km2, length km, patches of 4 or more points, cover of LWP > 0.01, mean LWP g/m2, largest LWP kg/m2.
"""
import argparse
import glob

import netCDF4 as nc
import numpy as np
from scipy import ndimage


def patches(mask, periodic):
    """Sizes of the 4-connected patches, in points."""
    label, n = ndimage.label(mask)
    up = np.arange(n + 1)

    def root(i):
        while up[i] != i:
            i = up[i]
        return i
    if periodic:
        for a, b in ((label[0], label[-1]), (label[:, 0], label[:, -1])):
            j = (a > 0) & (b > 0)
            for p, q in zip(a[j], b[j]):
                p, q = root(p), root(q)
                up[max(p, q)] = min(p, q)
    size = np.bincount(label.ravel(), minlength=n + 1)
    size[0] = 0
    size = np.bincount([root(i) for i in range(n + 1)], weights=size).astype(int)
    return size[size > 0]


def length(mask, periodic, dx):
    size = patches(mask, periodic)
    return size.max()**.5*dx if size.size else 0.


def maps(path):
    """Hour, LWP in kg/m2 and grid spacing in km of every map of a cm1k run or of MONC's file."""
    if path.endswith(".nc"):
        with nc.Dataset(path) as d:
            dx = float(d["x"][1] - d["x"][0])/1e3 or .15   # x is empty in the archive's file; dx is 150 m
            for i, t in enumerate(d["time"][:]):
                yield float(t)/3600, np.ma.filled(d["lwp"][i], 0).astype(float) + np.ma.filled(d["rwp"][i], 0), dx
    else:
        for f in sorted(glob.glob(path + "/out/cm1out_[0-9]*[0-9].nc")):
            with nc.Dataset(f) as d:
                yield float(d["time"][0])/3600, np.ma.filled(d["lwp"][0], 0).astype(float), float(d["xf"][1] - d["xf"][0])


def table(path, out):
    rows = []
    for h, lwp, dx in maps(path):
        s = patches(lwp > .01, True)
        area = s.max()*dx*dx if s.size else 0.
        rows.append((h, area, area**.5, (s >= 4).sum(), (lwp > .01).mean(), 1e3*lwp.mean(), lwp.max()))
    np.savetxt(out, rows, fmt="%.2f %.2f %.2f %d %.4f %.2f %.3f", header="hour area_km2 length_km patches cover LWP_g/m2 LWPmax_kg/m2")


def parts(full, small):
    s = np.array([(h, length(m > .01, True, dx), len(m)) for h, m, dx in maps(small)])
    n = int(s[0, 2])
    f = []
    for h, m, dx in maps(full):
        if h > 54:
            c = [length(m[j:j+n, i:i+n] > .01, False, dx) for j in range(0, len(m), n) for i in range(0, len(m), n)]
            f.append((h, length(m > .01, True, dx), np.mean(c), max(c)))
    f = np.array(f)
    print("largest cloud, km, means over the maps\nhours  full box  its parts: mean  largest  small box")
    for a, b in ((54, 60), (60, 66), (66, 72), (72, 78), (78, 84)):
        x, y = f[(f[:, 0] > a) & (f[:, 0] <= b)].mean(0), s[(s[:, 0] > a) & (s[:, 0] <= b)].mean(0)
        print(f"{a}-{b}  {x[1]:8.2f}  {x[2]:15.2f}  {x[3]:7.2f}  {y[1]:9.2f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--parts", action="store_true")
    p.add_argument("first")
    p.add_argument("second")
    a = p.parse_args()
    (parts if a.parts else table)(a.first, a.second)
