#!/usr/bin/env python3
"""Flight tracks through cm1k cloud fields: what do they say about the extremes of updraft speed and cloud water?

flights.py pack OUT FILE...            3-d snapshots or restarts of one run (netCDF) -> OUT/frame_*.npy, OUT/levels.npz, OUT/meta.json
flights.py fixed OUT -n 500 -o F.npz   straight, level legs from random places in random directions, at a random time, fixed before the clouds are seen
flights.py score OUT TRACK.json...     recorded tracks (piloted or not) against the full field
flights.py plan F.npz                  how far off a set of N flights is by chance, and the smallest bias it can show

Definitions
  in cloud     qc >= QCMIN at the model point nearest to the plane. No interpolation: it would shave the extremes of the track but not of the field.
  sample       every STEP m of flown distance, not every second: a pilot who slows down in a strong cloud must not count it twice.
  full field   all points in cloud between ZLO and ZHI at the times flown, each weighted by its volume.
  same heights the points in cloud at each level and time flown, weighted by the distance the track spent IN CLOUD there: what a pilot who finds clouds, but does
               not tell strong from weak, would meet. Full field -> same heights is the effect of the choice of height, same heights -> track that of clouds.
  percentiles  of the samples of a set of flights together. One flight meets few clouds, so its own 99th percentile is mostly its strongest cloud.
  chance       the tracks moved sideways by random amounts, with the same shapes, heights and times: they meet clouds nobody aimed at. The main test: how often
               does a moved set show a choice of clouds as strong as the real one? Moved tracks spend less time in cloud, so their spread is, if anything, too wide.
               It also shows how far a small set reads low by itself.
  uncertainty  bootstrap over whole flights. Samples of one flight are not independent; nor, strictly, are flights through the same clouds, so this
               is the uncertainty for this cloud field, not for RICO. On a made-up field a 95% range held the truth in 58-73% of cases with 3 flights, 82-86%
               with 6, 86-88% with 10, 90-91% with 20.
Positions are in the model's moving grid (umove, vmove), periodic in x and y. Units: m, s, m/s, g/kg.
"""
import argparse, glob, json, os
import numpy as np

QCMIN, STEP, ZLO, ZHI = 0.01, 20.0, 600.0, 2600.0
W = np.arange(-15, 25.001, 0.05)      # edges of the histogram bins
Q = np.arange(0, 8.0001, 0.01)
QS = (0.50, 0.95, 0.99)
HEIGHTS = (700.0, 1000.0, 1300.0, 1600.0, 1800.0)  # of the fixed legs; the clouds of the RICO field end near 2000 m


def hist(x, edges):
    """Counts per bin; values outside go to the end bins. Faster than np.histogram for even bins."""
    i = np.clip(((x - edges[0]) / (edges[1] - edges[0])).astype(np.int64), 0, len(edges) - 2)
    return np.bincount(i, minlength=len(edges) - 1)


def quant(h, edges, q=QS):
    """Percentiles from (weighted) counts, linear within a bin."""
    c = np.concatenate([[0.0], np.cumsum(h, dtype=float)])
    return np.full(len(q), np.nan) if c[-1] <= 0 else np.interp(np.asarray(q) * c[-1], c, edges)


# ---- fields
def read(path, tname="time"):
    """w at the scalar levels and qc (g/kg) as (z, y, x), heights, dx, time. Reads cm1k snapshots; for restarts give the names in NAMES."""
    import netCDF4
    with netCDF4.Dataset(path) as d:
        d.set_auto_mask(False)
        km = lambda n: 1000.0 if getattr(d[n], "units", "m").startswith("k") else 1.0
        zh, xh = np.asarray(d["zh"][:], float).ravel() * km("zh"), np.asarray(d["xh"][:], float) * km("xh")
        k = int(np.searchsorted(zh, ZHI + 200))
        qc = np.asarray(d["qc"][0, :k], np.float32) * 1000
        w = np.asarray(d["w"][0, :k + 1], np.float32)
        return 0.5 * (w[:-1] + w[1:]), qc, zh[:k], float(xh[1] - xh[0]), float(np.ravel(d[tname][:])[0])


def pack(out, files):
    os.makedirs(out, exist_ok=True)
    t, hw, hq, hn = [], [], [], []
    for i, f in enumerate(sorted(files)):
        w, qc, z, dx, time = read(f)
        np.save(f"{out}/frame_{i:04d}.npy", np.stack([w, qc]).astype(np.float16))
        c = qc >= QCMIN
        hw.append([hist(w[k][c[k]], W) for k in range(len(z))]); hq.append([hist(qc[k][c[k]], Q) for k in range(len(z))]); hn.append(c.mean((1, 2)))
        t.append(time); print(f, time, "cover", round(float(c.any(0).mean()), 3), "max w", w.max(), "max qc", qc.max(), flush=True)
    if any(b <= a for a, b in zip(t, t[1:])): raise SystemExit("times do not increase")
    np.savez_compressed(f"{out}/levels.npz", w=np.array(hw), q=np.array(hq), f=np.array(hn))
    json.dump(dict(t=t, z=list(map(float, z)), dx=dx, n=w.shape[1:]), open(f"{out}/meta.json", "w"))


class Field:
    def __init__(s, d):
        s.m = json.load(open(f"{d}/meta.json")); s.t, s.z, s.dx = np.array(s.m["t"]), np.array(s.m["z"]), s.m["dx"]
        s.ny, s.nx = s.m["n"]; s.box = np.array([s.nx, s.ny]) * s.dx
        L = np.load(f"{d}/levels.npz"); s.hw, s.hq = L["w"], L["q"]
        s.f = [np.load(p, mmap_mode="r") for p in sorted(glob.glob(f"{d}/frame_*.npy"))]
        s.dz = np.gradient(s.z); s.layer = (s.z >= ZLO) & (s.z <= ZHI)
        if len(s.f) != len(s.t): raise SystemExit("frames and times differ in number")

    def when(s, t):
        return np.abs(np.asarray(t)[:, None] - s.t[None]).argmin(1)

    def level(s, z):
        return np.abs(np.asarray(z)[:, None] - s.z[None]).argmin(1)

    def sample(s, t, x, y, z):
        n, k = s.when(t), s.level(z)
        i, j = (np.floor(np.asarray(x) / s.dx).astype(int) % s.nx), (np.floor(np.asarray(y) / s.dx).astype(int) % s.ny)
        o = np.empty((2, len(n)), np.float32)
        for a in np.unique(n): c = n == a; o[:, c] = s.f[a][:, k[c], j[c], i[c]]
        return o[0], o[1], n, k

    def full(s, times=None):
        """Histograms of the full field at the frames given."""
        sel = slice(None) if times is None else np.unique(times); g = (s.dz * s.layer)[None, :, None]
        return (s.hw[sel] * g).sum((0, 1)), (s.hq[sel] * g).sum((0, 1))

    def matched(s, n, k):
        """The same for the levels and times of the samples given (those in cloud), each level's histogram counted as one."""
        m = np.zeros(s.hw.shape[:2]); np.add.at(m, (n, k), 1.0); m /= np.maximum(s.hw.sum(2), 1); a, b = np.nonzero(m)
        return m[a, b] @ s.hw[a, b], m[a, b] @ s.hq[a, b]


# ---- tracks
def even(t, x, y, z):
    """A track at every STEP m of distance; x and y must not be wrapped."""
    s = np.concatenate([[0], np.cumsum(np.sqrt(np.diff(x) ** 2 + np.diff(y) ** 2 + np.diff(z) ** 2))]); keep = np.concatenate([[True], np.diff(s) > 0])
    u = np.arange(0, s[-1], STEP) + STEP / 2; u = u[u < s[-1]]
    return [np.interp(u, s[keep], a[keep]) for a in (t, x, y, z)]


def fixed_track(rng, F, minutes, speed, heights=HEIGHTS):
    """One flight: a level leg at each height, in random order, each from a random place in a random direction. Climbs are not flown."""
    T = min(minutes * 60, F.t[-1] - F.t[0]); t0 = F.t[0] + rng.uniform(0, F.t[-1] - F.t[0] - T)  # clouds stand still if there is one time only
    n = int(minutes * 60 * speed / STEP / len(heights)); out = []
    for a, h in enumerate(rng.permutation(heights)):
        p, d, r = rng.uniform(0, 1, 2) * F.box, rng.uniform(0, 2 * np.pi), (np.arange(n) + 0.5) * STEP
        out.append([t0 + (a * n * STEP + r) / speed * T / (minutes * 60), p[0] + r * np.sin(d), p[1] + r * np.cos(d), np.full(n, h)])
    return np.concatenate(out, 1)


def passes(cloud, breaks=()):
    """Start and end of each stretch in cloud."""
    c = np.concatenate([[False], cloud, [False]]).astype(np.int8); a, b = np.nonzero(np.diff(c) == 1)[0], np.nonzero(np.diff(c) == -1)[0]
    return a, b


def pooled(w, q, l):
    """Percentiles of a set of flights: lists of the samples in cloud."""
    w, q = np.concatenate([w[i] for i in l]), np.concatenate([q[i] for i in l])
    return np.concatenate([np.quantile(w, QS), np.quantile(q, QS)]) if len(w) else np.full(6, np.nan)


NAMES = [f"{v} p{round(100 * a)}" for v in ("w", "qc") for a in QS]
line = lambda a: "  ".join(f"{x:7.2f}" for x in a)


def fixed(d, n, out, minutes, speed, seed):
    F, rng = Field(d), np.random.default_rng(seed); ws, qs, leg, off = [], [], [], [0]
    for _ in range(n):
        w, q, *_x = F.sample(*fixed_track(rng, F, minutes, speed)); c = q >= QCMIN; nleg = len(w) // len(HEIGHTS); L = np.arange(len(w)) // nleg
        ws.append(w[c]); qs.append(q[c]); off.append(off[-1] + c.sum()); a = np.nonzero(c)[0]
        leg.append(np.concatenate([[1], (np.diff(a) > 1) | (np.diff(L[a]) > 0)]) if len(a) else a)  # 1 where a new pass begins
    hw, hq = F.full(); m = (F.level(np.array(HEIGHTS)))
    truth = np.concatenate([quant(hw, W), quant(hq, Q)])
    legs = np.concatenate([quant(F.hw[:, m].sum((0, 1)), W), quant(F.hq[:, m].sum((0, 1)), Q)])
    np.savez_compressed(out, w=np.concatenate(ws), q=np.concatenate(qs), new=np.concatenate(leg), off=off, truth=truth, legs=legs, minutes=minutes, speed=speed)
    plan(out)


def plan(f, seed=1, sets=2000):
    D, rng = np.load(f), np.random.default_rng(seed); off = D["off"]; N = len(off) - 1
    w, q = [np.split(D[k], off[1:-1]) for k in "wq"]; new = np.split(D["new"], off[1:-1])
    npass = np.array([a.sum() for a in new]); secs = np.diff(off) * STEP / float(D["speed"])
    print(f"{N} fixed flights of {float(D['minutes']):.0f} min at {float(D['speed']):.0f} m/s: per flight {npass.mean():.1f} passes through cloud ({np.quantile(npass, .05):.0f} to {np.quantile(npass, .95):.0f}), {secs.mean():.0f} s in cloud")
    print(" " * 34 + "  ".join(f"{a:>7}" for a in NAMES))
    print(f"{'full field':34}{line(D['truth'])}\n{'field at the heights of the legs':34}{line(D['legs'])}\n{'all fixed flights together':34}{line(pooled(w, q, range(N)))}")
    for k in (1, 3, 5, 10, 20, 40):
        s = np.array([pooled(w, q, rng.integers(0, N, k)) for _ in range(sets)]) / D["legs"]
        lo, mid, hi = np.nanquantile(s, (.025, .5, .975), 0)
        print(f"{k:3d} flights / field, median        {line(mid)}\n{'':14}95% of sets, from   {line(lo)}\n{'':14}                to   {line(hi)}")
    # the choice of the larger cloud, as in Field and Furtado (2016): of two passes keep the longer one
    P = [(w[i][a:b], q[i][a:b]) for i in range(N) for c in [np.append(np.nonzero(new[i])[0], len(w[i]))] for a, b in zip(c[:-1], c[1:])]
    ln = np.array([len(a) for a, _ in P]); one = rng.integers(0, len(P), (2, 20000)); big = np.where(ln[one[0]] >= ln[one[1]], one[0], one[1])
    g = lambda s: np.concatenate([np.quantile(np.concatenate([P[i][v] for i in s]), QS) for v in (0, 1)])
    print(f"longer of two passes / any pass   {line(g(big) / g(one[0]))}   (length {ln[big].mean() / ln[one[0]].mean():.2f} times)")


def score(d, files, boots=4000, moves=1000, seed=2):
    F, rng = Field(d), np.random.default_rng(seed); T, S, short = [], [], 0
    def fly(t, x, y, z):
        w, q, n, k = F.sample(t, x, y, z); c = q >= QCMIN; return (w[c], q[c], *F.matched(n[c], k[c])), c, n
    for f in files:
        j = json.load(open(f)); a = np.array(j["track"], float); t, x, y, z = even(a[:, 0], a[:, 1], a[:, 2], a[:, 3])
        if t[0] < F.t[0] - 30 or t[-1] > F.t[-1] + 30: raise SystemExit(f"{f}: flown at {t[0]:.0f} to {t[-1]:.0f} s, outside the field's times")
        in_layer = (z >= ZLO) & (z <= ZHI); p = [v[in_layer] for v in (t, x, y, z)]; s, c, n = fly(*p); T.append(p); S.append((s, n))
        print(f"{os.path.basename(f)}: {len(t) * STEP / 1000:.1f} km, {in_layer.mean():.0%} of it in the layer, {c.sum() * STEP / 1000:.2f} km in cloud, {len(passes(c)[0])} passes, median height {np.median(z):.0f} m")
    times = np.bincount(np.concatenate([n for _, n in S]), minlength=len(F.t)); g = (F.dz * F.layer)  # the layer at the times flown, by distance
    full = np.concatenate([quant(np.einsum("t,k,tkb->b", times, g, F.hw), W), quant(np.einsum("t,k,tkb->b", times, g, F.hq), Q)])
    def stat(l):
        p = pooled([s[0] for s in l], [s[1] for s in l], range(len(l))); m = np.concatenate([quant(sum(s[2] for s in l), W), quant(sum(s[3] for s in l), Q)]); return p, m, p / m, m / full, p / full
    S = [s for s, _ in S]; s = stat(S); print(" " * 34 + "  ".join(f"{n:>7}" for n in NAMES))
    for n, v in zip(("tracks", "field at the same heights"), s): print(f"{n:34}{line(v)}")
    print(f"{'full field':34}{line(full)}")
    B = [stat([S[i] for i in rng.integers(0, len(S), len(S))]) for _ in range(boots)] if len(S) > 2 else None
    for n, i in (("choice of clouds", 2), ("choice of heights", 3), ("both", 4)):
        print(f"{n:34}{line(s[i])}")
        if B: lo, hi = np.nanquantile([b[i] for b in B], (.025, .975), 0); print(f"{'  95%, from':34}{line(lo)}\n{'  to':34}{line(hi)}")
    M = []; dry = 0
    for _ in range(moves):
        l = [fly(t, x + rng.uniform(0, F.box[0]), y + rng.uniform(0, F.box[1]), z)[0] for t, x, y, z in T]; dry += not any(len(a[0]) for a in l)
        if any(len(a[0]) for a in l): M.append(stat(l)[2])
    lo, mid, hi = np.nanquantile(M, (.025, .5, .975), 0); print(f"{'moved tracks, choice of clouds':34}{line(mid)}   ({len(M)} sets, {dry} met no cloud)\n{'  95%, from':34}{line(lo)}\n{'  to':34}{line(hi)}")
    P = (1 + (np.array(M) >= s[2]).sum(0)) / (1 + len(M)); print(f"{'share as strong as the real one':34}{'  '.join(f'{x:7.3f}' for x in P)}")
    if len(files) < 20: print("fewer than 20 flights: the bootstrap ranges are too narrow; trust the moved tracks")
    return s, P


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); s = p.add_subparsers(dest="do", required=True)
    a = s.add_parser("pack"); a.add_argument("out"); a.add_argument("files", nargs="+")
    a = s.add_parser("fixed"); a.add_argument("field"); a.add_argument("-n", type=int, default=500); a.add_argument("-o", default="fixed.npz"); a.add_argument("--minutes", type=float, default=30); a.add_argument("--speed", type=float, default=57); a.add_argument("--seed", type=int, default=1)
    a = s.add_parser("score"); a.add_argument("field"); a.add_argument("tracks", nargs="+")
    a = s.add_parser("plan"); a.add_argument("file")
    o = p.parse_args()
    if o.do == "pack": pack(o.out, o.files)
    elif o.do == "fixed": fixed(o.field, o.n, o.o, o.minutes, o.speed, o.seed)
    elif o.do == "score": score(o.field, o.tracks)
    else: plan(o.file)
