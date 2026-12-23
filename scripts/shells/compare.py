#!/usr/bin/env python3
"""Dry season minus wet season over an ensemble, from the files that budget.py writes.

  compare.py --wet WET.npz ... --dry DRY.npz ... [--mask authors]

Each file is one run; the runs of a season differ only in their random numbers. A run counts once, however many
parcels it has, and the ranges are 95% (Student's t over runs, Welch for the difference). `at` is the time of the
highest kinetic energy of the season's mean curve. `all*` is deep and congestus mixed in the paper's proportions
(894 to 254 dry, 489 to 260 wet), which separates a different mix of clouds from different clouds.
"""
import argparse

import numpy as np
from scipy.stats import t as student

TERMS = ("ke", "ke_sum", "ke_b", "ke_vb", "ke_beff", "ke_vl", "ke_vn")
MIX = {"dry": (894, 254), "wet": (489, 260)}


def load(files, mask, kind, season):
    """runs by term by 100 points"""
    runs = []
    for name in files:
        f = np.load(name)
        if kind == "all*":
            d, c = MIX[season]
            runs.append([(d*f[f"{mask}_deep_{n}"]+c*f[f"{mask}_congestus_{n}"])/(d+c) for n in TERMS])
        else:
            runs.append([f[f"{mask}_{kind}_{n}"] for n in TERMS])
    return np.array(runs)


def mean_range(v):
    n = len(v)
    return v.mean(), student.ppf(0.975, n-1)*v.std(ddof=1)/np.sqrt(n) if n > 1 else np.nan


def difference(a, b):
    """mean of a minus mean of b, and half the 95% range"""
    if min(len(a), len(b)) < 2:
        return a.mean()-b.mean(), np.nan
    va, vb = a.var(ddof=1)/len(a), b.var(ddof=1)/len(b)
    if va+vb == 0:
        return a.mean()-b.mean(), 0.0
    dof = (va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1))
    return a.mean()-b.mean(), student.ppf(0.975, dof)*np.sqrt(va+vb)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--wet", nargs="+", required=True); ap.add_argument("--dry", nargs="+", required=True)
    ap.add_argument("--mask", default="authors", choices=("authors", "m200", "m400"))
    a = ap.parse_args()
    for kind in ("deep", "congestus", "all", "all*"):
        r = {"wet": load(a.wet, a.mask, kind, "wet"), "dry": load(a.dry, a.mask, kind, "dry")}
        top = {s: int(v[:, 0].mean(0).argmax()) for s, v in r.items()}
        print(f"{a.mask} {kind}: {len(a.wet)} wet and {len(a.dry)} dry runs; most kinetic energy at {top['wet']/99:.2f} (wet) and {top['dry']/99:.2f} (dry) of the descent; m2/s2")
        print(f"    {'':8s} {'wet at':>14s} {'dry at':>14s} {'dry-wet at':>14s}   {'wet end':>14s} {'dry end':>14s} {'dry-wet end':>14s}")
        for i, n in enumerate(TERMS):
            row = []
            for k in ("at", "end"):
                w, d = (r[s][:, i, top[s] if k == "at" else -1] for s in ("wet", "dry"))
                row += [mean_range(w), mean_range(d), difference(d, w)]
            cell = ["%6.2f +-%5.2f" % v for v in row]
            print(f"    {n:8s} "+" ".join(cell[:3])+"   "+" ".join(cell[3:]))


if __name__ == "__main__":
    main()
