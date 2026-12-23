#!/usr/bin/env python3
"""Histories of resolved air parcels (cm1k iprcl = 1): time in cloud, returns to cloud, and what the bulk rain scheme does along the way.

parcel_tests.py SNAPDIR --dx M --dz M --nd CM3 --irain-run 0|1 --out PREFIX [--snap-glob 'cm1out_0*.nc'] [--parcels PARCELDIR]
parcel_tests.py selftest

Reads parcels_<step>.bin (cm1k_parcels.cpp) and the snapshot of the same time (matched on time, 1 s), gives each parcel the qc, qr, w of its cell. Uniform dz.
A parcel is in cloud when qc > 1e-5. A visit is an unbroken stay; gaps of one snapshot are closed. Reported:
  time in cloud (visits that begin and end inside the record, and all: the first are biased short, the second are cut);
  share of parcels in cloud now that left a cloud earlier in the record (returns), and that sank and then rose >= 200 m, or rose and then sank, while in cloud;
  time in cloud so far of the air in which autoconversion happens, against all cloudy air, and against cloudy air of the same qc (10 bins of equal rate).
READ WITH CARE. These are resolved air parcels: no sub-grid velocity, no fall speed. They are not droplets. The bulk rate has no memory, so if rainy air is
older at the same qc, that is a property of the flow and does not show that age makes drizzle in this model.
"""
import argparse, glob, json, os, sys
import numpy as np
from scale_tests import rates


def read_parcels(path):
    with open(path, "rb") as f:
        if f.read(8) != b"cm1kprcl": raise SystemExit(f"{path}: not a parcel file")
        n = int(np.fromfile(f, "<i8", 1)[0]); t = float(np.fromfile(f, "<f8", 1)[0]); np.fromfile(f, "<i4", 1); b = int(np.fromfile(f, "<i4", 1)[0])
        a = np.fromfile(f, "<f4" if b == 4 else "<f8", 3 * n)
    if a.size != 3 * n: raise SystemExit(f"{path}: cut off")
    return t, a.reshape(3, n)


def close_gaps(c):
    """c: time x parcel, bool. A single False between two True becomes True."""
    c = c.copy(); c[1:-1] |= c[:-2] & c[2:]; return c


def ages(c, dt):
    """Seconds since this visit began, and seconds in cloud since the record began, at every time (0 when clear)."""
    v = np.zeros(c.shape, np.float32); a = np.zeros(c.shape[1], np.float32)
    for i in range(len(c)): a = np.where(c[i], a + dt, 0); v[i] = a
    return v, np.cumsum(c, 0, dtype=np.float32) * dt * c


def visits(c, dt):
    d = np.diff(np.concatenate((np.zeros((1, c.shape[1]), np.int8), c.astype(np.int8), np.zeros((1, c.shape[1]), np.int8))), axis=0)
    s, e = np.nonzero(d.T == 1), np.nonzero(d.T == -1); a, b = s[1], e[1]        # row = parcel, so starts and ends pair up
    whole = (a > 0) & (b < len(c)); return (b - a) * dt, whole


def loops(z, c, h=200.0):
    """True for parcels that, inside one visit, sank >= h and then rose >= h, or rose and then sank."""
    n = z.shape[1]; hit = np.zeros(n, bool); lo = np.full(n, np.inf); hi = np.full(n, -np.inf); state = np.zeros(n, np.int8)    # +1 last move up, -1 down
    for i in range(len(z)):
        new = c[i] & (~c[i - 1] if i else True); lo[new] = hi[new] = z[i][new]; state[new] = 0; on = c[i]
        lo = np.where(on, np.minimum(lo, z[i]), lo); hi = np.where(on, np.maximum(hi, z[i]), hi)
        up = on & (z[i] - lo >= h) & (state != 1); hit |= up & (state == -1); state[up] = 1; hi[up] = z[i][up]
        dn = on & (hi - z[i] >= h) & (state != -1); hit |= dn & (state == 1); state[dn] = -1; lo[dn] = z[i][dn]
    return hit


def main():
    import netCDF4 as nc
    p = argparse.ArgumentParser(); p.add_argument("snapdir"); p.add_argument("--parcels"); p.add_argument("--snap-glob", default="cm1out_0*.nc")
    for a in ("--dx", "--dz", "--nd"): p.add_argument(a, type=float, required=True)
    p.add_argument("--irain-run", type=int, required=True); p.add_argument("--out", required=True); o = p.parse_args()
    pf = {}
    for f in sorted(glob.glob(os.path.join(o.parcels or o.snapdir, "parcels_*.bin"))): t, x = read_parcels(f); pf[round(t)] = (f, t); del x
    snaps = {}
    for f in sorted(glob.glob(os.path.join(o.snapdir, o.snap_glob))):
        with nc.Dataset(f) as d: snaps[round(float(np.ravel(d["time"][:])[0]))] = f
    T = sorted(set(pf) & set(snaps)); dts = np.diff(T)
    if len(T) < 10: raise SystemExit(f"only {len(T)} common times")
    if dts.max() - dts.min() > 1: raise SystemExit(f"uneven times: {dts.min()} to {dts.max()} s")
    dt = float(dts.mean()); au = "sb_au" if o.irain_run == 1 else "kk_au"; Q, Z, A = [], [], []
    for t in T:
        _, x = read_parcels(pf[t][0])
        with nc.Dataset(snaps[t]) as d:
            g = lambda *n: np.asarray(next(d[i][:] for i in n if i in d.variables)).squeeze().astype(np.float32)
            qc, qr, rho = g("qc"), g("qr"), g("rho")
        nz, ny, nx = qc.shape; org = np.array([-0.5 * nx * o.dx, -0.5 * ny * o.dx]) if x[:2].min() < -o.dx else np.zeros(2)
        i = np.floor((x[0] - org[0]) / o.dx).astype(int) % nx; j = np.floor((x[1] - org[1]) / o.dx).astype(int) % ny; k = np.clip((x[2] / o.dz).astype(int), 0, nz - 1)
        q, r, h = qc[k, j, i], qr[k, j, i], rho[k, j, i]; Q.append(q); Z.append(x[2].copy()); A.append(rates(q, r, h, o.nd)[au].astype(np.float32))
    Q, Z, A = np.array(Q), np.array(Z), np.array(A); c = close_gaps(Q > 1e-5); visit, total = ages(c, dt); dur, whole = visits(c, dt)
    last = slice(len(T) // 2, None); m = c[last]; vq, aq = Q[last][m], A[last][m]; vis, tot = visit[last][m], total[last][m]; ret = tot > vis + 0.5 * dt
    lp = loops(Z, c); ever = c.any(0); order = np.argsort(vq); cs = np.cumsum(aq[order], dtype=np.float64); b = np.zeros(vq.size, int)
    b[order] = np.minimum((10 * cs / cs[-1]).astype(int), 9) if cs[-1] > 0 else 0
    same = np.array([tot[b == n].mean() if (b == n).any() else np.nan for n in range(10)]); share = np.array([aq[b == n].sum() for n in range(10)]) / max(aq.sum(), 1e-300)
    R = dict(times=len(T), dt_s=dt, first_h=T[0] / 3600, parcels=int(Q.shape[1]), ever_in_cloud=float(ever.mean()),
             visit_s=dict(whole_median=float(np.median(dur[whole])), whole_p90=float(np.percentile(dur[whole], 90)), all_mean=float(dur.mean()), share_cut=float(1 - whole.mean())),
             second_half=dict(returned_share_of_cloudy=float(ret.mean()), returned_share_of_autoconversion=float(aq[ret].sum() / max(aq.sum(), 1e-300)), time_in_cloud_cloudy_mean_s=float(tot.mean()),
                              time_in_cloud_autoconversion_weighted_s=float((tot * aq).sum() / max(aq.sum(), 1e-300)), time_in_cloud_same_qc_s=float(np.nansum(same * share))),
             loops_200m_share_of_ever_cloudy=float((lp & ever).sum() / max(ever.sum(), 1)))
    print(json.dumps(R, indent=1)); json.dump(R, open(o.out + ".json", "w"), indent=1)


def selftest():
    c = np.array([[0, 1, 1, 0, 1, 1, 0, 0, 1, 1]], bool).T; g = close_gaps(c); assert g[:, 0].tolist() == [0, 1, 1, 1, 1, 1, 0, 0, 1, 1]
    v, a = ages(g, 10.0); assert v[-1, 0] == 20 and a[-1, 0] == 70
    d, w = visits(g, 10.0); assert d.tolist() == [50, 20] and w.tolist() == [True, False]
    z = np.array([[1000, 1250, 1300, 1050, 1000], [1000, 1250, 1300, 1200, 1250], [1500, 1250, 1500, 1500, 1500]], float).T; on = np.ones(z.shape, bool)
    assert loops(z, on).tolist() == [True, False, True], loops(z, on)
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["selftest"] else main()
