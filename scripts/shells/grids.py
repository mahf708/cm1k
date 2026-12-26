#!/usr/bin/env python3
"""Do the wet and dry runs differ in another way at another grid spacing?

  grids.py CURVES.json [--fine 50m] [--coarse 100m]

From the file of curves.py: per shell width, kind of shell and term the difference dry minus wet at each spacing, and the
change between them, with 95% ranges over the runs (Welch), at the peak (each run at its own largest mean kinetic energy) and
at the end of the descent. The last numbers are the pairs of the fine grid, one by one.
"""
import argparse
import json

import numpy as np
from scipy.stats import t as student

from plot_shells import runs

TERMS = ("ke", "ke_b", "ke_vb", "ke_beff", "ke_vn")


def welch(*groups):
    """sum of sign*mean of the groups (sign, values), and half its 95% range"""
    m = sum(s*x.mean() for s, x in groups)
    v = np.array([x.var(ddof=1)/x.size for _, x in groups])
    df = v.sum()**2/sum(a*a/(x.size-1) for a, (_, x) in zip(v, groups))
    return m, student.ppf(.975, df)*np.sqrt(v.sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("curves")
    ap.add_argument("--fine", default="50m")
    ap.add_argument("--coarse", default="100m")
    a = ap.parse_args()
    with open(a.curves) as f:
        data = json.load(f)
    r = {(s, g): runs(data, s, g) for s in ("dry", "wet") for g in (a.coarse, a.fine)}
    if min(map(len, r.values())) < 2:
        raise SystemExit("needs at least two runs per season and grid")
    for mask in ("m200", "m400", "authors"):
        for kind in ("deep", "congestus"):
            print(f"== {mask} {kind}: dry minus wet, {a.coarse} | {a.fine} | change | pairs at {a.fine}")
            for when in ("peak", "end"):
                for term in TERMS:
                    v = {k: np.array([q[f"{mask}_{kind}"][term][int(np.argmax(q[f"{mask}_{kind}"]["ke"])) if when == "peak" else -1] for q in rr]) for k, rr in r.items()}
                    c, f = ([(1, v["dry", g]), (-1, v["wet", g])] for g in (a.coarse, a.fine))
                    cells = [f"{m:6.2f} ({m-e:5.2f} to {m+e:5.2f})" for m, e in (welch(*c), welch(*f), welch(*f, *((-s, x) for s, x in c)))]
                    pairs = " ".join(f"{d:5.2f}" for d in v["dry", a.fine]-v["wet", a.fine]) if len(r["dry", a.fine]) == len(r["wet", a.fine]) else ""
                    print(f"  {term:7s} {when:4s} ", " | ".join(cells), "|", pairs)


if __name__ == "__main__":
    main()
