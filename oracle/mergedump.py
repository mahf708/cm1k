"""Merge the per-rank dumps of one routine step into one global directory, owned cells only (no halos).
mergedump.py <dump root> <routine> <step> <out dir>
Writes <out dir>/{in,out}/ in the same format, with bounds 1:nx, 1:ny. Scalars are copied from rank 0 with the
dimensions rewritten; the double-precision budget sums (tcond tevac tevar train) are summed over the ranks, so a replay of merged data
reproduces them only to rounding. Scalars that differ between ranks are listed one by one in rank_scalars.txt.
Suitable only for routines that read no halo points (morrison, rrtmg; movesfc fills its own halos). Arrays on x or y faces are not supported."""
import glob, os, struct, sys
import numpy as np
root, rt, step, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
assert rt in ("morrison", "movesfc", "rrtmg"), "only routines that read no halo points"
XN, YN, N1 = {"ruh", "uh"}, {"rvh", "vh"}, {"pbg", "tbg", "qbg"}   # N1: the same on every rank
D = sorted(glob.glob(f"{root}/rank_*/routine/{rt}/step_{step:06d}")); assert D, "no per-rank dumps"
def meta(d):
    ix, dc = {}, None
    for l in open(f"{d}/index.txt"):
        t = l.split()
        if t[0] == "#decomp": dc = list(map(int, t[1:]))
        elif t[0][0] != "#": b = list(map(int, t[3:])); ix[t[0]] = (int(t[1]), [(b[2*i], b[2*i+1]) for i in range(int(t[2]))])
    return ix, dc
for io in (("in", "lw", "sw", "out") if rt == "rrtmg" else ("in", "out")):
    P = [(f"{d}/{io}", *meta(f"{d}/{io}")) for d in D]; assert all(list(p[1]) == list(P[0][1]) for p in P)
    nx, ny = max(p[2][5] for p in P), max(p[2][7] for p in P); assert sum((p[2][5]-p[2][4]+1)*(p[2][7]-p[2][6]+1) for p in P) == nx*ny
    o = f"{out}/{io}"; os.makedirs(o); idx = [open(f"{P[0][0]}/index.txt").readline().rstrip(), f"#decomp 1 1 1 1 1 {nx} 1 {ny}"]
    for n, (k, b0) in P[0][1].items():
        G = None
        for d, ix, dc in P:
            k, b = ix[n]; a = np.fromfile(f"{d}/{n}.bin", dtype=f"f{k}").reshape([h-l+1 for l, h in b], order="F"); i1, i2, j1, j2 = dc[4:8]
            sx, sy = slice(1-b[0][0], i2-i1+2-b[0][0]), slice(1-b[0][0], j2-j1+2-b[0][0])
            if len(b) == 1:
                if n in N1: G, gb = a, b; continue
                if G is None: G = np.empty(nx if n in XN else ny, a.dtype); gb = [(1, G.size)]
                if n in XN: G[i1-1:i2] = a[sx]
                elif n in YN: G[j1-1:j2] = a[sy]
                else: raise SystemExit(n)
            else:
                if a.shape[0] < i2-i1+1: raise SystemExit(f"{n} is not a full field")
                if G is None: G = np.empty((nx, ny)+a.shape[2:], a.dtype, order="F"); gb = [(1, nx), (1, ny)]+b[2:]
                G[i1-1:i2, j1-1:j2] = a[sx, slice(1-b[1][0], j2-j1+2-b[1][0])]
        G.ravel(order="F").tofile(f"{o}/{n}.bin"); idx.append(f"{n} {k} {len(gb)} " + " ".join(f"{l} {h}" for l, h in gb))
    open(f"{o}/index.txt", "w").write("\n".join(idx)+"\n")
    S = [open(f"{p[0]}/scalars.txt").read().splitlines() for p in P]; new = dict(ib=1, ie=nx, jb=1, je=ny, ni=nx, nj=ny); ln, rk = [], []
    loc = {t[0]: t[2] for t in (l.split() for l in S[0])}
    for q in ("dt", "dq", "3d", "r"): # bounds of the tdiag, qdiag, out3d and radiation arrays, where these are allocated
        if f"ib{q}" in loc and loc[f"ib{q}"] == loc.get("ib", "x"): new |= {f"ib{q}": 1, f"ie{q}": nx, f"jb{q}": 1, f"je{q}": ny}
    for c in zip(*S):
        n, t = c[0].split()[:2]; assert all(x.split()[0] == n for x in c)
        if len(set(c)) > 1 and n not in new: rk += [f"{r} {x}" for r, x in enumerate(c)]
        if n in ("tcond", "tevac", "tevar", "train"):   # not every r8: in a DP dump dt and the constants are r8 too
            v = sum(struct.unpack(">d", bytes.fromhex(x.split()[3]))[0] for x in c); ln.append(f"{n} r8 {v:.16E} {struct.pack('>d', v).hex().upper()}"); continue
        ln.append(f"{n} i4 {new[n]} {new[n]:08X}" if n in new else c[0])
    open(f"{o}/scalars.txt", "w").write("".join(l+"\n" for l in ln))
    if rk: open(f"{o}/rank_scalars.txt", "w").write("\n".join(rk)+"\n")
    if io == "in": open(f"{o}/constants.txt", "w").write(open(f"{P[0][0]}/constants.txt").read())
print("merged", len(D), "ranks into", out, (nx, ny))
