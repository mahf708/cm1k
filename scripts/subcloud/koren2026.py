#!/usr/bin/env python3
"""Steady subcloud cells under short-lived clouds: cm1k BOMEX against Koren et al. (2026, doi 10.1038/s41612-026-01427-3).

koren2026.py <run dir/out> <output prefix> [--t0 HOURS] [--window MINUTES] [--windows N] [--title T]

Reads the maps w_z1 (240 m, or the nearest level: the .json says which) and w_z2 (1200 m) of a run with output_maps = 1, saved every minute, on a doubly periodic domain.
Writes <prefix>.json (numbers) and <prefix>.png (figure). One file, needs numpy, scipy, netCDF4, matplotlib.

Definitions (w' = w minus its horizontal mean; <> = horizontal mean)
  moments      variance, skewness, kurtosis (not excess) of all columns and all snapshots of a window pooled.
  spectrum     E(k) = sum of |FFT(w')|^2 / N^4 over rings of |k|, one ring per 1/L; the sum over k is the variance. Reported: the wavelength
               where k E(k) peaks (3-ring running mean), where the ring MEAN of |FFT| peaks (the picture in their Fig. S1), and the
               energy-weighted mean wavelength 1/(sum k E / sum E).
  drift        displacement of the 240 m pattern between neighbouring snapshots, from the peak of their circular cross-correlation, with a
               parabola through the peak for the fraction of a cell. Summed in time. Both heights are moved back by the 240 m drift,
               as in the paper (Fourier shift, so the domain stays periodic and the variance is kept).
  coupling     C(dx,dy) = <a'(x) b'(x+d)> / (s_a s_b): a = w240 at one time, b = w1200 averaged over the window. This is a Pearson
               correlation. The paper's Fig. 4c is scaled so that its peak is about 1, so only its SHAPE compares, not its height.
               The paper's text puts the snapshot at the start of the window, its caption at the middle: both are given.
               Noise: standard deviation of C over displacements of more than 3 km.
  memory       correlation of w240(t0) with w240(t0+lag) after the drift is removed, the largest within 300 m of zero displacement so that
               a small drift error is not counted as decay. Also with both fields smoothed (Gaussian, sigma 250 m), which keeps cells and drops eddies.
  cells        watershed: every column runs down the steepest descent of the smoothed w240 to a minimum; a cell is all columns of one minimum.
               r = sqrt(area/pi). The paper does not give its filter, and r depends on it, so r is given for several sigmas, next to
               the same measure on a field with the same spectrum and random phases (no cells by construction).
Nothing here sees direction: rolls and cells can give the same numbers. Look at the map, or measure x and y apart.
"""
import argparse, glob, json, os, re
import numpy as np

PAPER = dict(var240=0.21, skew240=0.42, kurt240=2.95, var1200=0.14, skew1200=2.90, kurt1200=37.91, cell_km=1.5, r_mean=0.99, r_sd=0.22)
SIGMAS = (100., 150., 200., 250., 300., 400.)


def files(d):
    f = [p for p in glob.glob(os.path.join(d, "cm1out_*.nc")) if re.search(r"cm1out_\d+\.nc$", p)]
    return sorted(f, key=lambda p: int(re.search(r"(\d+)\.nc$", p).group(1)))


def load(d, t0, t1):
    """Times (s) and w at both heights between t0 and t1 (s)."""
    import netCDF4 as nc
    t, a, b, meta = [], [], [], {}
    for p in files(d):
        with nc.Dataset(p) as f:
            s = float(f["time"][0])
            if s < t0 - 1 or s > t1 + 1: continue
            for v in ("w_z1", "w_z2"):
                if v not in f.variables: raise SystemExit(f"{p}: no {v}")
            if not meta:
                km = 1000. if f["xh"].units.startswith("k") else 1.
                meta = dict(dx=float(f["xh"][1] - f["xh"][0]) * km, z1=f["w_z1"].long_name, z2=f["w_z2"].long_name)
            t.append(s)
            for v, o in (("w_z1", a), ("w_z2", b)):
                x = np.ma.filled(f[v][0], np.nan).astype(np.float32)
                if not np.isfinite(x).all(): raise SystemExit(f"{p}: {v} has missing or non-finite values")
                o.append(x)
    if len(t) < 3: raise SystemExit("fewer than three snapshots in the window")
    dt = np.diff(t)
    if np.ptp(dt) > 1: raise SystemExit(f"snapshots are not evenly spaced: {dt.min()} to {dt.max()} s")
    return np.array(t), np.array(a), np.array(b), meta


def anomaly(x): return x - x.mean((-2, -1), keepdims=True, dtype=float)


def moments(x):
    y = anomaly(x).astype(float).ravel(); v = np.mean(y**2)
    return dict(var=v, skew=np.mean(y**3) / v**1.5, kurt=np.mean(y**4) / v**2)


def wavenumbers(n, dx):
    k = np.fft.fftfreq(n, dx)
    return np.hypot(k[:, None], k[None, :])


def spectrum(x, dx):
    """Ring-summed power and ring-mean amplitude, averaged over the snapshots."""
    n = x.shape[-1]; ring = np.rint(wavenumbers(n, dx) * n * dx).astype(int).ravel(); m = n // 2
    p = np.zeros(m + 1); amp = np.zeros(m + 1); num = np.bincount(ring, minlength=m + 1)[:m + 1]
    for y in x:
        F = np.abs(np.fft.fft2(anomaly(y))) / n**2
        p += np.bincount(ring, (F**2).ravel(), m + 1)[:m + 1]; amp += np.bincount(ring, F.ravel(), m + 1)[:m + 1] / num
    k = np.arange(m + 1) / (n * dx)
    p, amp, k = p[1:] / len(x), amp[1:] / len(x), k[1:]
    s = lambda q: np.convolve(q, np.ones(3) / 3, "same")
    pk = lambda q: float(1 / k[1 + np.argmax(s(q)[1:-1])])
    return k, p, dict(peak_kE_m=pk(k * p), peak_amp_m=pk(amp), mean_m=float(p.sum() / (k * p).sum()))


def xcorr(a, b):
    """Circular correlation of a(x) with b(x+d), centred."""
    A, B = np.fft.rfft2(anomaly(a)), np.fft.rfft2(anomaly(b))
    c = np.fft.irfft2(np.conj(A) * B, a.shape) / (a.size * a.std(dtype=float) * b.std(dtype=float))
    return np.fft.fftshift(c)


def peak(c):
    """Displacement (columns, fractional) of the highest point: (dy, dx, value)."""
    n = c.shape[0]; j, i = np.unravel_index(np.argmax(c), c.shape)
    def sub(m, z, p): d = m - 2 * z + p; return 0. if d >= 0 else 0.5 * (m - p) / d
    dj = sub(c[j - 1, i], c[j, i], c[(j + 1) % n, i]); di = sub(c[j, i - 1], c[j, i], c[j, (i + 1) % n])
    return j + dj - n // 2, i + di - n // 2, float(c[j, i])


def shift(x, sy, sx):
    """x moved by (sy, sx) columns: x(j - sy, i - sx)."""
    n = x.shape[0]; ky, kx = np.fft.fftfreq(n), np.fft.rfftfreq(n)
    return np.fft.irfft2(np.fft.rfft2(x) * np.exp(-2j * np.pi * (ky[:, None] * sy + kx[None, :] * sx)), x.shape).astype(np.float32)


def drift(w):
    """Cumulative displacement of the pattern since the first snapshot, and the correlation of each neighbouring pair."""
    s, q = [(0., 0.)], []
    for a, b in zip(w[:-1], w[1:]):
        dy, dx, c = peak(xcorr(a, b)); s.append((s[-1][0] + dy, s[-1][1] + dx)); q.append(c)
    return np.array(s), np.array(q)


def smooth(x, sigma):
    """Periodic Gaussian; sigma in columns."""
    n = x.shape[0]; ky, kx = np.fft.fftfreq(n), np.fft.rfftfreq(n)
    return np.fft.irfft2(np.fft.rfft2(x) * np.exp(-2 * (np.pi * sigma)**2 * (ky[:, None]**2 + kx[None, :]**2)), x.shape)


def radial(c, dx, rmax=3000.):
    n = c.shape[0]; y = np.arange(n) - n // 2; r = np.hypot(y[:, None], y[None, :]); b = np.rint(r).astype(int).ravel(); m = int(rmax / dx)
    return np.arange(m + 1) * dx, (np.bincount(b, c.ravel()) / np.bincount(b))[:m + 1]


def coupling(a, b, dx):
    c = xcorr(a, b); n = c.shape[0]; dy, di, v = peak(c)
    y = np.arange(n) - n // 2; far = np.hypot(y[:, None], y[None, :]) * dx > 3000
    r, p = radial(c, dx); k = int(np.argmin(p)); z = np.flatnonzero(p < 0)
    return c, p, dict(peak=v, at_zero=float(c[n // 2, n // 2]), shift_x_m=di * dx, shift_y_m=dy * dx, noise=float(c[far].std()),
                      highest_far=float(c[far].max()), sign_change_m=float(r[z[0]]) if len(z) and p[0] > 0 else None, ring_min=float(p[k]), ring_min_m=float(r[k]))


def basins(x):
    """Periodic steepest-descent watershed. Returns the area (columns) of each cell and the label of each column."""
    n = x.shape[0]; idx = np.arange(n * n).reshape(n, n); best = np.zeros((n, n)); to = idx.copy()
    for sj in (-1, 0, 1):
        for si in (-1, 0, 1):
            if sj == si == 0: continue
            g = (np.roll(x, (-sj, -si), (0, 1)) - x) / np.hypot(sj, si); m = g < best
            best[m] = g[m]; to[m] = np.roll(idx, (-sj, -si), (0, 1))[m]
    to = to.ravel()
    while True:
        new = to[to]
        if (new == to).all(): break
        to = new
    _, lab, area = np.unique(to, return_inverse=True, return_counts=True)
    return area, lab.reshape(n, n)


def random_phase(x, rng):
    F = np.fft.fft2(x); G = np.fft.fft2(rng.standard_normal(x.shape))
    return np.fft.ifft2(np.abs(F) * G / np.maximum(np.abs(G), 1e-30)).real


def radii(x, dx, sigma):
    r = np.sqrt(basins(smooth(x, sigma / dx))[0] * dx * dx / np.pi) / 1000
    return float(r.mean()), float(r.std())


def one_window(t, a, b, dx, seed=0):
    out, keep = {}, {}
    out["hours"] = [t[0] / 3600, t[-1] / 3600]; out["snapshots"] = len(t)
    out["w240"], out["w1200"] = moments(a), moments(b)
    k, p, out["spectrum240"] = spectrum(a, dx); keep["spec"] = (k, p); k, p, out["spectrum1200"] = spectrum(b, dx); keep["spec1200"] = (k, p)
    s, q = drift(a); dt = t[1] - t[0]
    out["drift"] = dict(u=float(s[-1, 1] * dx / (t[-1] - t[0])), v=float(s[-1, 0] * dx / (t[-1] - t[0])), pair_correlation_min=float(q.min()))
    A = np.array([shift(x, *-d) for x, d in zip(a, s)]); B = np.array([shift(x, *-d) for x, d in zip(b, s)])
    mean = B.mean(0, dtype=float); mid = len(t) // 2; keep.update(A0=A[0], Amid=A[mid], mean=mean)
    out["coupling"] = {}
    for name, x, y in (("start", A[0], mean), ("middle", A[mid], mean), ("mean240", A.mean(0, dtype=float), mean),
                       ("same_time", A[mid], B[mid]), ("start_not_drift_corrected", a[0], b.mean(0, dtype=float))):
        keep["C_" + name], keep["P_" + name], out["coupling"][name] = coupling(x, y, dx)
    y = np.arange(a.shape[1]) - a.shape[1] // 2; near = np.hypot(y[:, None], y[None, :]) * dx <= 300
    sm = [smooth(x, 250. / dx) for x in A]; sb = [smooth(x, 250. / dx) for x in B]
    mem = lambda f: np.array([1.] + [xcorr(f[0], g)[near].max() for g in f[1:]])
    keep["lag"] = t - t[0]; keep["mem"], keep["mem_s"], keep["mem_1200"] = mem(A), mem(sm), mem(sb)
    def fall(m, level):
        j = np.flatnonzero(m < level); return None if not len(j) else float((t[j[0]] - t[0]) / 60)
    at = lambda m, minutes: float(m[int(round(minutes * 60 / dt))]) if minutes * 60 / dt < len(m) else None
    for key, m in (("memory240", keep["mem"]), ("memory240_smoothed", keep["mem_s"]), ("memory1200_smoothed", keep["mem_1200"])):
        out[key] = dict(below_half_min=fall(m, .5), below_1_e_min=fall(m, np.exp(-1)), r10=at(m, 10), r30=at(m, 30), r60=at(m, 60), last=float(m[-1]))
    rng = np.random.default_rng(seed); out["cells"] = {}
    for sg in SIGMAS:
        if sg < dx: continue
        r = radii(A[mid], dx, sg); z = radii(random_phase(A[mid], rng), dx, sg)
        out["cells"][f"{sg:g}"] = dict(r_km=r[0], sd_km=r[1], random_phase_r_km=z[0], random_phase_sd_km=z[1])
    return out, keep


def figure(o, K, dx, path, title):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    navy, sienna, muted, paper = "#22335a", "#b4552d", "#8a8577", "#fbf7ec"
    plt.rcParams.update({"font.size": 10, "axes.facecolor": paper, "figure.facecolor": paper, "savefig.facecolor": paper,
                         "axes.spines.top": False, "axes.spines.right": False, "font.family": "serif"})
    f, ax = plt.subplots(2, 3, figsize=(14, 9)); ax = ax.ravel(); n = K["A0"].shape[0]; m = min(n, int(12800 / dx)); e = m * dx / 1000
    ax[0].imshow(K["Amid"][:m, :m], cmap="Greys_r", vmin=-1, vmax=1, origin="lower", extent=(0, e, 0, e))
    c = (np.arange(m) + .5) * dx / 1000; ax[0].contour(c, c, K["mean"][:m, :m], [0.3], colors=[sienna], linewidths=1)
    ax[0].set(title="w at 240 m; lines: mean w1200 = 0.3 m/s", xlabel="km", ylabel="km")
    for q, col, l in (("spec", navy, "240 m"), ("spec1200", sienna, "1200 m")):
        k, p = K[q]; ax[1].semilogx(1 / k / 1000, k * p / p.sum() * n * dx, color=col, label=l)
    ax[1].axvline(PAPER["cell_km"], color=muted, ls="--", lw=1, label="paper, about 1.5 km"); ax[1].invert_xaxis()
    ax[1].set(title="Spectrum of w, k E(k) / variance", xlabel="wavelength (km)"); ax[1].legend(frameon=False)
    h = int(2500 / dx); C = K["C_start"][n // 2 - h:n // 2 + h + 1, n // 2 - h:n // 2 + h + 1]; lim = np.abs(C).max()
    im = ax[2].imshow(C, cmap="RdBu_r", vmin=-lim, vmax=lim, origin="lower", extent=(-2.5, 2.5, -2.5, 2.5)); plt.colorbar(im, ax=ax[2], shrink=.8)
    ax[2].set(title="Correlation: first w240, mean w1200", xlabel="displacement x (km)", ylabel="y (km)")
    r = np.arange(len(K["P_start"])) * dx / 1000
    for q, col, l in (("start", navy, "snapshot at start"), ("middle", sienna, "snapshot in the middle"), ("start_not_drift_corrected", muted, "start, drift not removed")):
        ax[3].plot(r, K["P_" + q], color=col, label=l)
    ax[3].axhline(0, color=muted, lw=.6); ax[3].set(title="The same, averaged over direction", xlabel="displacement (km)", ylabel="correlation"); ax[3].legend(frameon=False)
    for q, col, l in (("mem", navy, "240 m"), ("mem_s", "#6f86b8", "240 m, smoothed 250 m"), ("mem_1200", sienna, "1200 m, smoothed 250 m")):
        ax[4].plot(K["lag"] / 60, K[q], color=col, label=l)
    ax[4].axhline(0, color=muted, lw=.6); ax[4].set(title="How long the pattern lasts, moving with it", xlabel="lag (min)", ylabel="correlation with the first snapshot"); ax[4].legend(frameon=False)
    s = [float(x) for x in o["cells"]]; g = lambda q: [o["cells"][x][q] for x in o["cells"]]
    ax[5].errorbar(s, g("r_km"), g("sd_km"), color=navy, marker="o", capsize=3, label="cm1k"); ax[5].plot(s, g("random_phase_r_km"), color=sienna, marker="s", ls="--", label="same spectrum, random phases")
    ax[5].axhline(PAPER["r_mean"], color=muted, ls="--", lw=1, label="paper, SAM: 0.99 km"); ax[5].set(title="Watershed radius against the filter", xlabel="smoothing sigma (m)", ylabel="mean radius (km)"); ax[5].legend(frameon=False)
    f.suptitle(title); f.tight_layout(); f.savefig(path, dpi=150)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out"); p.add_argument("prefix"); p.add_argument("--t0", type=float, default=3.); p.add_argument("--window", type=float, default=100.)
    p.add_argument("--windows", type=int, default=3, help="number of consecutive windows"); p.add_argument("--title", default="cm1k BOMEX")
    o = p.parse_args(); res = dict(paper=PAPER, windows=[])
    for i in range(o.windows):
        a = o.t0 * 3600 + i * o.window * 60; t, w1, w2, meta = load(o.out, a, a + o.window * 60)
        if w1.shape[1] != w1.shape[2]: raise SystemExit("the domain must be square")
        r, K = one_window(t, w1, w2, meta["dx"], i); res.update(meta); res["windows"].append(r); print(json.dumps(r, indent=1), flush=True)
        figure(r, K, meta["dx"], f"{o.prefix}_{i + 1}.png", f"{o.title}, hours {a / 3600:.2f} to {a / 3600 + o.window / 60:.2f}")
        with open(o.prefix + ".json", "w") as f: json.dump(res, f, indent=1)


if __name__ == "__main__": main()
