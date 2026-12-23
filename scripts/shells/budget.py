#!/usr/bin/env python3
"""Energy along the parcels of subsiding shells, as Fig. 11 of Mulhern et al. (2026).

  budget.py OUT.npz SAMPLE.npz ... [--mean full|theta] [--swap-yz] [--whole]

The samples are those of one run (sample.py) in time order, 30 s apart. The mean of B over the level goes from B to
the pressure: all of it (the paper's text) or the part due to potential temperature (the authors' notebook). Beff
and DN do not depend on that choice.

Selection as in the authors' ShellAnalysis.ipynb: the longest unbroken time in the shell with
w <= -1.5 m/s somewhere and at least 500 m between its highest and lowest point; extended both ways while w < 0;
at least 90% of the descent in the shell; from 5 km or higher (`deep`, their Fig. 14 a to c), from 2 to 5 km
(`congestus`, Fig. 14 d to f) or from 2 km or higher (`all`, Fig. 11: its 1148 and 749 parcels are the sums of the two).
Then the accelerations are integrated along z, and each parcel is put on 100 points of its own time from 0 to 1.
Upward is positive: with dz < 0 a downward acceleration gives positive energy.

The spread is given twice: over parcels, and over clouds (parcels that start within 3 km and 5 minutes of each
other count as one cloud), by resampling clouds. Parcels of one cloud are not independent.
"""
import argparse

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

NAMES = ("w", "b", "vb", "vl", "vn", "db")
MASKS = {"authors": 1, "m200": 2, "m400": 4}


def longest_run(on):
    """first and last index of the longest run of True in each column (0, -1 if there is none)"""
    nt, n = on.shape
    length = np.zeros(n, int); best = np.zeros(n, int); end = np.full(n, -1)
    for t in range(nt):
        length = np.where(on[t], length+1, 0)
        better = length > best
        best[better] = length[better]; end[better] = t
    return end-best+1, end


def clouds(x, y, t, width):
    """labels of parcels linked by chains of starts within 3 km and 300 s"""
    xy = np.column_stack([np.mod(x, width), np.mod(y, width)])
    near = cKDTree(np.where(xy >= width, 0.0, xy), boxsize=width).query_pairs(3000.0, output_type="ndarray")
    near = near[np.abs(t[near[:, 0]]-t[near[:, 1]]) <= 300.0]
    n = x.size
    return connected_components(coo_matrix((np.ones(len(near)), near.T), shape=(n, n)), directed=False)[1]


def select(d, bit, zlo, zhi, whole=False):
    """columns and first and last times of the descents"""
    shell = (d["shell"] & bit) > 0
    w, z = d["w"], d["z"]
    first, last = longest_run(shell)
    out = []
    for p in np.flatnonzero(last >= first):
        a, b = first[p], last[p]
        zz = z[a:b+1, p]
        if zz.max()-zz.min() < 500 or w[a:b+1, p].min() > -1.5:
            continue
        while a > 0 and w[a-1, p] < 0:
            a -= 1
        while b < len(w)-1 and w[b+1, p] < 0:
            b += 1
        if b-a < 2 or shell[a:b+1, p].mean() < 0.9 or not zlo <= z[a, p] < zhi:
            continue
        if whole and (a == 0 or b == len(w)-1):
            continue
        out.append((p, a, b))
    return np.array(out, int).reshape(-1, 3)


def curves(d, sel):
    s = np.linspace(0, 1, 100)
    terms = {"b": lambda c: c["b"]-c["db"], "vb": lambda c: c["vb"]+c["db"], "beff": lambda c: c["b"]+c["vb"], "vl": lambda c: c["vl"], "vn": lambda c: c["vn"],
             "sum": lambda c: c["b"]+c["vb"]+c["vl"]+c["vn"]}
    out = {k: np.empty((len(sel), 100)) for k in ["w", "z", "ke"]+[p+n for p in ("a_", "ke_") for n in terms]}
    for i, (p, a, b) in enumerate(sel):
        c = {n: d[n][a:b+1, p].astype(float) for n in NAMES+("z",)}
        tau = np.linspace(0, 1, b-a+1)
        put = lambda name, v: out[name].__setitem__(i, np.interp(s, tau, v))
        put("w", c["w"]); put("z", c["z"]); put("ke", 0.5*(c["w"]**2-c["w"][0]**2))
        for n, f in terms.items():
            v = f(c)
            put("a_"+n, v)
            put("ke_"+n, np.concatenate([[0], np.cumsum(0.5*(v[1:]+v[:-1])*np.diff(c["z"]))]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out"); ap.add_argument("samples", nargs="+")
    ap.add_argument("--width", type=float, default=200000.0, help="of the domain (m)")
    ap.add_argument("--mean", choices=("full", "theta"), default="full", help="the mean buoyancy moved to the pressure")
    ap.add_argument("--swap-yz", action="store_true", help="pressure terms with y and z exchanged in the cell (sample.py --swap-yz)")
    ap.add_argument("--whole", action="store_true", help="leave out descents cut by the first or last sample")
    ap.add_argument("--first", type=float, default=36030.0, help="the times that the samples must have, in order (s)")
    ap.add_argument("--last", type=float, default=39600.0); ap.add_argument("--every", type=float, default=30.0)
    a = ap.parse_args()
    read = {n: n for n in NAMES+("x", "y", "z", "shell")}
    read["db"] = {"full": "dbm", "theta": "db"}[a.mean]
    if a.swap_yz:
        read.update({n: n+"_yz" for n in ("vb", "vl", "vn")})
    files = [np.load(f) for f in a.samples]
    t = np.array([float(f["time"]) for f in files])
    if any(n not in f.files for f in files for n in read.values()):
        raise SystemExit(f"these samples lack some of {sorted(read.values())}: run sample.py again")
    want = a.first+a.every*np.arange(round((a.last-a.first)/a.every)+1)
    if len(t) != len(want) or np.abs(t-want).max() > 0.51 or len(t) < 3:
        raise SystemExit(f"the {len(t)} samples are not the {len(want)} times from {a.first} to {a.last} s every {a.every} s: {t}")
    if len({f["z"].size for f in files}) != 1:
        raise SystemExit("the samples have different numbers of parcels")
    # only parcels that sink 500 m and reach -1.5 m/s: few, so that all times fit in memory
    lo = np.full(files[0]["z"].shape, np.inf, np.float32); hi = -lo; wm = lo.copy()
    for f in files:
        z = f["z"]
        lo = np.minimum(lo, z); hi = np.maximum(hi, z); wm = np.minimum(wm, f["w"])
    keep = np.flatnonzero((hi-lo >= 500) & (wm <= -1.5))
    d = {n: np.stack([f[m][keep] for f in files]) for n, m in read.items()}
    print(f"{len(t)} times, {t[0]:.0f} to {t[-1]:.0f} s; {lo.size} parcels, {keep.size} sink 500 m and reach -1.5 m/s")
    save = {"time": t}
    rng = np.random.default_rng(1)
    for mask, bit in MASKS.items():
        for kind, zlo, zhi in (("deep", 5000.0, 1e9), ("congestus", 2000.0, 5000.0), ("all", 2000.0, 1e9)):
            sel = select(d, bit, zlo, zhi, a.whole)
            if len(sel) < 2:
                print(f"{mask:8s} {kind:9s} {len(sel)} parcels")
                continue
            c = curves(d, sel)
            p, i0 = sel[:, 0], sel[:, 1]
            lab = clouds(d["x"][i0, p], d["y"][i0, p], t[i0], a.width)
            nc = lab.max()+1
            size = np.bincount(lab)
            tag = f"{mask}_{kind}_"
            save[tag+"parcels"], save[tag+"cloud"] = np.column_stack([keep[p], sel[:, 1:]]), lab
            pick = rng.integers(0, nc, (1000, nc))
            for n, v in c.items():
                per = np.zeros((nc, 100)); np.add.at(per, lab, v)
                boot = per[pick].sum(1)/size[pick].sum(1)[:, None]
                save[tag+n] = v.mean(0)
                save[tag+n+"_se_parcels"] = v.std(0, ddof=1)/np.sqrt(len(v))
                save[tag+n+"_ci_clouds"] = np.percentile(boot, [2.5, 97.5], axis=0)
            m = {n: v.mean(0) for n, v in c.items()}
            print(f"{mask:8s} {kind:9s} {len(sel):6d} parcels {nc:5d} clouds, largest {size.max():4d}; mean of lowest w {np.mean([d['w'][x:y+1, q].min() for q, x, y in sel]):.2f} m/s, lowest mean w {m['w'].min():.2f} m/s, descent {np.mean(d['z'][sel[:, 1], p]-d['z'][sel[:, 2], p]):.0f} m in {np.mean(sel[:, 2]-sel[:, 1])*(t[1]-t[0]):.0f} s")
            for n in ("ke", "ke_sum", "ke_beff", "ke_vb", "ke_b", "ke_vl", "ke_vn"):
                lo_, hi_ = save[tag+n+"_ci_clouds"][:, -1]
                print(f"    {n:8s} peak {m[n].max():6.2f}  low {m[n].min():6.2f}  end {m[n][-1]:6.2f}  [{lo_:.2f}, {hi_:.2f}] m2/s2")
    np.savez(a.out, **save)


if __name__ == "__main__":
    main()
