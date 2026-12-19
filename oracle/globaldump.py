"""Assemble the state and stage dumps of a multi-rank run into the layout of a one-rank run, halos included.
globaldump.py <dump root with rank_RRRR> <out dump root> [step_NNNNNN[.stage] ...]   (default: every step and stage)
Each point comes from the rank that owns it; the outer halos come from the ranks at the domain edge, i.e. they are the Fortran's own.
scalars.txt: array bounds and neighbours are rewritten for one rank, per-rank budget sums (qbudget_*, asq_*, bsq_*) are added up."""
import glob, os, struct, sys
from multiprocessing import Pool
import numpy as np
X1 = set("xh rxh arh1 arh2 uh ruh xf rxf arf1 arf2 uf ruf taus".split()); Y1 = set("yh vh rvh yf vf rvf".split())
XE = "ie iec iet iem iel ni imp".split(); YE = "je jec jet jem jel nj jmp".split()
def index(d):
    head, ix, dc = [], [], None
    for l in open(f"{d}/index.txt"):
        t = l.split()
        if t[0] == "#decomp": dc = list(map(int, t[1:])); head.append(None)
        elif t[0][0] == "#": head.append(l.rstrip("\n"))
        else: b = list(map(int, t[3:])); ix.append((t[0], int(t[1]), [(b[i], b[i+1]) for i in range(0, len(b), 2)]))
    return head, ix, dc
def span(b, n, first, last):
    """local index range [lo,hi] (Fortran) that this rank supplies"""
    return (b[0] if first else 1), (b[1] if last else n)
def one(a):
    root, out, step = a; D = sorted(glob.glob(f"{root}/rank_*/{step}")); R = [(d, *index(d)) for d in D]; o = f"{out}/{step}"; os.makedirs(o)
    nx, ny = max(r[3][5] for r in R), max(r[3][7] for r in R); assert sum((r[3][5]-r[3][4]+1)*(r[3][7]-r[3][6]+1) for r in R) == nx*ny
    for r in R: assert [x[0] for x in r[2]] == [x[0] for x in R[0][2]], r[0]
    lines = [f"#decomp 1 1 1 1 1 {nx} 1 {ny}" if h is None else h for h in R[0][1]]
    ni0, nj0 = R[0][3][5]-R[0][3][4]+1, R[0][3][7]-R[0][3][6]+1
    for m, (n, k, b0) in enumerate(R[0][2]):
        full = len(b0) >= 3 and b0[0][1] >= ni0 and b0[1][1] >= nj0; G = None
        kind = "xy" if full else "x" if len(b0) == 1 and n in X1 and b0[0][1] >= ni0 else "y" if len(b0) == 1 and n in Y1 and b0[0][1] >= nj0 else ""
        gb = [list(x) for x in b0]
        if "x" in kind: gb[0][1] += nx-ni0
        if "y" in kind: gb[-1 if kind == "y" else 1][1] += ny-nj0
        for d, _, ix, dc in R:
            if not kind and G is not None: break
            b = ix[m][2]; v = np.fromfile(f"{d}/{n}.bin", f"<f{k}").reshape([h-l+1 for l, h in b], order="F"); i1, i2, j1, j2 = dc[4:8]
            if not kind: G = v; continue
            if G is None: G = np.full([h-l+1 for l, h in gb], np.nan, v.dtype, order="F")
            s, t = [slice(None)]*len(b), [slice(None)]*len(b)
            if "x" in kind: lo, hi = span(b[0], i2-i1+1, i1 == 1, i2 == nx); s[0] = slice(lo-b[0][0], hi-b[0][0]+1); t[0] = slice(lo+i1-1-gb[0][0], hi+i1-1-gb[0][0]+1)
            if "y" in kind: q = 0 if kind == "y" else 1; lo, hi = span(b[q], j2-j1+1, j1 == 1, j2 == ny); s[q] = slice(lo-b[q][0], hi-b[q][0]+1); t[q] = slice(lo+j1-1-gb[q][0], hi+j1-1-gb[q][0]+1)
            G[tuple(t)] = v[tuple(s)]
        G.ravel(order="F").tofile(f"{o}/{n}.bin"); lines.append(f"{n} {k} {len(gb)} " + " ".join(f"{l} {h}" for l, h in gb))
    open(f"{o}/index.txt", "w").write("\n".join(lines)+"\n")
    if os.path.exists(f"{D[0]}/scalars.txt"):
        S = [[l.split() for l in open(f"{d}/scalars.txt")] for d in D]; v0 = {t[0]: t[2] for t in S[0]}; nk = int(v0.get("nk", 0)); ln = []
        new = {e: int(v0[e])+nx-ni0 for e in XE if e in v0} | {e: int(v0[e])+ny-nj0 for e in YE if e in v0}
        new |= {e: 0 for e in "myid mywest myeast mysouth mynorth mysw mynw myne myse".split()} | dict(ct1we=ny*(nk+1), ct1sn=nx*(nk+1), cs1we=ny*nk, cs1sn=nx*nk)
        for c in zip(*S):
            n, ty = c[0][:2]; assert all(x[0] == n for x in c)
            if n in new: ln.append(f"{n} i4 {new[n]} {new[n]:08X}")
            elif ty == "r8" and n.startswith(("qbudget", "asq_", "bsq_")): v = sum(struct.unpack(">d", bytes.fromhex(x[3]))[0] for x in c); ln.append(f"{n} r8 {v:.16E} {struct.pack('>d', v).hex().upper()}")
            else: assert len({x[3] for x in c}) == 1, (n, "differs between ranks"); ln.append(" ".join(c[0]))
        open(f"{o}/scalars.txt", "w").write("\n".join(ln)+"\n")
    return step
if __name__ == "__main__":
    root, out = sys.argv[1:3]; steps = sys.argv[3:] or sorted(os.path.basename(d) for d in glob.glob(f"{root}/rank_0000/step_*"))
    with Pool(int(os.environ.get("NPAR", "8"))) as p:
        for s in p.imap(one, [(root, out, s) for s in steps]): print("assembled", s, flush=True)
