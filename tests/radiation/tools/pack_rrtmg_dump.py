"""Packs a few columns of a merged RRTMG dump into the small files that rrtmg_tests reads.

pack_rrtmg_dump.py <step dir> <out dir> [seed]
Reads <step dir>/{in,lw,sw}. The columns are spread over the range of cloud ice, liquid and snow (the thickest of each
kind first, then random ones), and become a patch of 4 x 4 columns. RRTMG treats every column by itself, so the outputs
of the large run are also right for the patch."""
import os, sys
import numpy as np

IN = "p8w t8w p3d t3d cldfra qv qc qi qs effc effi effs tsk emiss albd xland coszen pbg tbg qbg".split()
src, out, N = sys.argv[1], sys.argv[2], 4
n = N*N
rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 1)

def read(d):
    head, f = [], {}
    for l in open(f"{src}/{d}/index.txt"):
        w = l.split()
        if l[0] == "#": head.append(l.strip()); continue
        prec, nd = int(w[1]), int(w[2])
        b = [(int(w[3 + 2*k]), int(w[4 + 2*k])) for k in range(nd)]
        shape = [hi - lo + 1 for lo, hi in b]
        f[w[0]] = (prec, b, np.fromfile(f"{src}/{d}/{w[0]}.bin", dtype=f"f{prec}").reshape(shape, order="F"))
    return head, f

_, inp = read("in")
ni, nj = inp["tsk"][2].shape[:2]
col = lambda name: inp[name][2].reshape(ni*nj, -1, order="F")
pick = []
for name in "qi qc qs cldfra".split():
    order = np.argsort(-col(name).sum(axis=1), kind="stable")
    cloudy = int((col(name).max(axis=1) > 1e-9).sum())
    for q in (0.0, 0.3, 0.9): pick += [order[int(q*(cloudy - 1))]] if cloudy else []
pick += [int(np.argmin(np.where(col("qi") > 1e-8, col("effi"), 1).min(axis=1))), int(np.argmax(np.where(col("qs") > 1e-8, col("effs"), 0).max(axis=1)))]
pick = list(dict.fromkeys(int(p) for p in pick))
rest = [int(p) for p in rng.permutation(ni*nj) if p not in pick]
pick = (pick[:max(1, n - 2)] + rest)[:n]
for d in ("in", "lw", "sw"):
    head, f = read(d)
    os.makedirs(f"{out}/{d}", exist_ok=True)
    with open(f"{out}/{d}/index.txt", "w") as ix, open(f"{out}/{d}/data.bin", "wb") as data:
        ix.write(head[0] + f"\n#decomp 1 1 1 1 1 {N} 1 {N}\n")
        for name, (prec, b, a) in f.items():
            if d == "in" and name not in IN: continue
            if len(b) > 1:
                a = a.reshape((ni*nj,) + a.shape[2:], order="F")[pick].reshape((N, N) + a.shape[2:], order="F")
                b = [(1, N), (1, N)] + b[2:]
            ix.write(f"{name} {prec} {len(b)} " + " ".join(f"{lo} {hi}" for lo, hi in b) + "\n")
            data.write(a.tobytes(order="F"))
    s = f"{src}/{d}/scalars.txt"
    with open(f"{out}/{d}/scalars.txt", "w") as o:
        for l in open(s) if os.path.exists(s) else []:
            w = l.split()
            new = dict.fromkeys(("ni", "nj", "ie", "je", "nx", "ny"), N).get(w[0])
            o.write(l if new is None else f"{w[0]} {w[1]} {new} {new:08X}\n")
print(out, "columns", [(p % ni + 1, p//ni + 1) for p in pick])
