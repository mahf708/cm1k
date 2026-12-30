#!/usr/bin/env python3
"""Checks flights.py on a made-up cloud field: fixed tracks must agree with the field, and a track that aims at strong clouds must not."""
import json, os, tempfile
import numpy as np
import flights as f

rng = np.random.default_rng(5); N, NZ, DX, DZ = 256, 70, 40.0, 40.0
z = (np.arange(NZ) + .5) * DZ; x = (np.arange(N) + .5) * DX; L = N * DX
clouds = [(*rng.uniform(0, L, 2), rng.gamma(2, 130) + 80, rng.uniform(900, 2400)) for _ in range(60)]
w, qc = np.zeros((NZ, N, N), "f4"), np.zeros((NZ, N, N), "f4")
for cx, cy, r, top in clouds:  # wider clouds are stronger
    d = np.hypot((x[None] - cx + L / 2) % L - L / 2, (x[:, None] - cy + L / 2) % L - L / 2)[None]; h = z[:, None, None]
    s = np.clip(1 - (d / r) ** 2, 0, 1) * ((h > 600) & (h < top)); qc = np.maximum(qc, s * (h - 550) / 1000); w = np.where(s > 0, np.maximum(w, s * r / 60), w)
with tempfile.TemporaryDirectory() as d:
    read, f.read = f.read, lambda p: (w, qc, z, DX, float(p[-1]) * 3600)
    f.pack(d + "/a", ["t0"]); f.read = read; F = f.Field(d + "/a")
    # nearest point, periodic in x and y
    a = F.sample([0, 0], [x[7], x[7] + 3 * L], [x[200], x[200] - 2 * L], [z[30], z[30]]); assert np.allclose(a[0], w[30, 200, 7], atol=.01) and np.allclose(a[1], qc[30, 200, 7], atol=.002)
    # percentiles from histograms against numpy
    c = (qc >= f.QCMIN) & F.layer[:, None, None]; full = F.full(); assert np.allclose(f.quant(full[0], f.W), np.quantile(w[c], f.QS), atol=.06); assert np.allclose(f.quant(full[1], f.Q), np.quantile(qc[c], f.QS), atol=.012)
    # many fixed flights agree with the field at their heights
    f.fixed(d + "/a", 800, d + "/f.npz", 30, 57, 1); D = np.load(d + "/f.npz"); p = np.concatenate([np.quantile(D["w"], f.QS), np.quantile(D["q"], f.QS)])
    assert np.all(np.abs(p / D["legs"] - 1) < .05), p / D["legs"]
    # speed does not matter, distance does
    t = np.array([0, 10, 110.]); e = f.even(t, np.array([0, 1000, 2000.]), np.zeros(3), np.full(3, 900.)); assert len(e[0]) == 100 and np.allclose(np.diff(e[1]), f.STEP)
    # aimed at the ten widest clouds: the choice of clouds must show
    best = sorted(clouds, key=lambda c: -c[2])[:10]; names = []
    for m in range(8):
        o = rng.permutation(10); P = [(best[i][0] + s * 500, best[i][1], 1000.) for i in o for s in (-1, 1)]; q = np.array(P); tt = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1)) / 57])
        names.append(f"{d}/p{m}.json"); json.dump(dict(track=np.c_[np.zeros(len(tt)), q].tolist()), open(names[-1], "w"))
    f.score(d + "/a", names)
    A = [json.load(open(n))["track"] for n in names]; s = [F.sample(*f.even(*np.array(a).T)) for a in A]; ws = np.concatenate([a[0][a[1] >= f.QCMIN] for a in s])
    assert np.quantile(ws, .95) > 1.15 * D["legs"][1]
print("all checks passed")
