"""Compare two CM1 state dumps, owned cells only, bit for bit.
cmpdump.py A B [stage]   (A, B: CM1_DUMP_DIR of serial or per-rank layout; stage: s1, s2, mp, s3 or sgs)"""
import os, sys, glob
import numpy as np
ST = '.'+sys.argv[3] if len(sys.argv) > 3 else ''
def index(d):
    out, meta = {}, {}
    for l in open(f"{d}/index.txt"):
        t = l.split()
        if t[0].startswith("#"): meta[t[0]] = t[1:]; continue
        n, kind, nd = t[0], int(t[1]), int(t[2]); b = list(map(int, t[3:])); out[n] = (kind, [(b[2*i], b[2*i+1]) for i in range(nd)])
    return out, meta
def read(d, n, e):
    k, b = e; a = np.fromfile(f"{d}/{n}.bin", dtype=f"f{k}"); sh = [h-l+1 for l, h in b]
    assert a.size == np.prod(sh), (d, n); return a.reshape(sh, order="F")
XN = set("xh rxh uh ruh xf rxf uf ruf".split()); YN = set("yh vh rvh yf vf rvf".split())
XF = set("xf rxf uf ruf u0 ua u3d uten1 gzu rgzu gxu".split()); YF = set("yf vf rvf v0 va v3d vten1 gzv rgzv gyv".split())
def globalise(root, step, name):
    """Owned region on the global grid; faces include the closing face n+1."""
    dirs = sorted(glob.glob(f"{root}/rank_*/step_{step:06d}{ST}")) or [f"{root}/step_{step:06d}{ST}"]
    parts = []
    for d in dirs:
        ix, m = index(d); i1, i2, j1, j2 = map(int, m["#decomp"][4:8]); parts.append((d, ix[name], i1, i2, j1, j2))
    nx = max(p[3] for p in parts); ny = max(p[5] for p in parts); fx, fy = name in XF, name in YF
    nd = len(parts[0][1][1]); G = None; seen = None
    for d, e, i1, i2, j1, j2 in parts:
        a = read(d, name, e); b = e[1]; ni, nj = i2-i1+1, j2-j1+1
        hx = ni + (fx and i2 == nx); hy = nj + (fy and j2 == ny)
        sx = slice(1-b[0][0], hx-b[0][0]+1)
        if nd == 1:
            if name in XN: shape, src, dst = (nx+fx,), a[sx], (slice(i1-1, i1-1+hx),)
            elif name in YN: shape, src, dst = (ny+fy,), a[slice(1-b[0][0], hy-b[0][0]+1)], (slice(j1-1, j1-1+hy),)
            else:
                if G is None: G = a.copy(); seen = np.ones(a.shape, bool)
                elif not np.array_equal(G.view("u%d" % a.itemsize), a.view("u%d" % a.itemsize)): print(f"   {name}: 1-D profile differs between ranks of {root}")
                continue
        else:
            shape = (nx+fx, ny+fy) + a.shape[2:]
            if a.shape[0] < hx or a.shape[1] < hy: return None
            src = a[sx, slice(1-b[1][0], hy-b[1][0]+1)]; dst = (slice(i1-1, i1-1+hx), slice(j1-1, j1-1+hy))
        if G is None: G = np.zeros(shape, a.dtype, order="F"); seen = np.zeros(shape, bool, order="F")
        G[dst] = src; seen[dst] = True
    assert seen.all(), (root, step, name, "uncovered cells"); return G
def steps(root):
    g = "step_" + "[0-9]"*6 + ST; s = glob.glob(f"{root}/rank_0000/{g}") or glob.glob(f"{root}/{g}"); return sorted(int(x.split("step_")[-1][:6]) for x in s)
def names(root, step):
    d = (glob.glob(f"{root}/rank_0000/step_{step:06d}{ST}") or [f"{root}/step_{step:06d}{ST}"])[0]; return list(index(d)[0])
def main():
    A, B = sys.argv[1:3]; sa, sb = steps(A), steps(B); assert sa == sb and sa, (sa, sb); tot = 0
    for s in sa:
        na, nb = names(A, s), names(B, s); assert na == nb; bad = []; skip = []; nf = []
        for n in na:
            x, y = globalise(A, s, n), globalise(B, s, n)
            if x is None or y is None: skip.append(n); continue
            assert x.shape == y.shape and x.dtype == y.dtype, n
            if not np.isfinite(x).all(): nf.append(n)
            u = "u%d" % x.itemsize; d = x.view(u) != y.view(u)
            if d.any():
                z = np.abs(x.astype("f8")-y.astype("f8")); bad.append((n, int(d.sum()), x.size, float(np.nanmax(z)), float(np.nanmax(np.abs(y)))))
        tot += len(bad)
        print(f"step {s}: {len(na)} arrays, {len(na)-len(bad)-len(skip)} bit-identical, {len(bad)} differ; unallocated {skip}; nonfinite {nf}")
        for n, c, sz, m, mx in sorted(bad, key=lambda r: -r[3]/(r[4] or 1)): print(f"   {n:8s} {c}/{sz} cells, max|d|={m:.3e}, max|x|={mx:.3e}")
    print("RESULT", "BIT-IDENTICAL" if tot == 0 else "DIFFERENT"); return tot != 0
sys.exit(main())
