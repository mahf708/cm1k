"""Compare two per-routine dump directories bit for bit (whole local arrays, halos included).
cmproutine.py A B [--common]     (A, B: directories with index.txt, scalars.txt and .bin files, e.g. .../step_002890/out and a replay's output)
With --common, only the scalars that both hold are compared (arrays must still be the same set).
Exit status 0 only if both hold the same arrays and scalars with identical bits."""
import sys
import numpy as np
def load(d):
    ix = {}
    for l in open(f"{d}/index.txt"):
        t = l.split()
        if t[0][0] != "#": ix[t[0]] = t[1:]
    sc = {t[0]: (t[1], t[3]) for t in (l.split() for l in open(f"{d}/scalars.txt")) if t}
    return ix, sc
def main():
    A, B = sys.argv[1:3]; (ia, sa), (ib, sb) = load(A), load(B); bad = 0
    if "--common" in sys.argv: sa, sb = ({k: s[k] for k in set(sa) & set(sb)} for s in (sa, sb))
    if set(ia) != set(ib) or set(sa) != set(sb): print("different contents:", set(ia) ^ set(ib), set(sa) ^ set(sb)); bad += 1
    for n in sorted(set(ia) & set(ib)):
        if ia[n] != ib[n]: print(f"{n}: shape or kind {ia[n]} vs {ib[n]}"); bad += 1; continue
        k = int(ia[n][0]); x, y = (np.fromfile(f"{d}/{n}.bin", dtype=f"f{k}") for d in (A, B)); u = f"u{k}"
        if x.size != y.size: print(f"{n}: size"); bad += 1; continue
        m = x.view(u) != y.view(u)
        if m.any(): bad += 1; print(f"{n}: {m.sum()}/{m.size} differ, max|d|={np.nanmax(np.abs(x.astype('f8')-y.astype('f8'))):.3e}, max|x|={np.nanmax(np.abs(x)):.3e}")
    for n in sorted(set(sa) & set(sb)):
        if sa[n] != sb[n]: bad += 1; print(f"scalar {n}: {sa[n]} vs {sb[n]}")
    print(f"{len(ia)} arrays, {len(sa)} scalars:", "BIT-IDENTICAL" if not bad else f"{bad} DIFFER"); return bad != 0
sys.exit(main())
