"""Random but plausible columns as MP_GRAUPEL input dumps, for cases that the reference runs do not reach (ice above all).

make_morrison_inputs.py <template in/ dir> <out root> [--ni 48 --nj 32 --nk 64 --dz 250]

The template is any per-routine dump of the same precision (runs/routine/*/dump/routine/morrison/step_*/in). Writes
<out root>/<case>/in; oracle/replay/replay_morrison.exe <case dir> <case dir>/out then adds the Fortran's answer.
Each column is one of: clear, liquid cloud, mixed phase, ice aloft, heavy precipitation, or everything everywhere. Some
values are slightly negative, below qsmall, or have mass without number and the reverse, so that the limiters act."""
import argparse, os, struct
import numpy as np

CASES = {  # name: ihail irain eqtset radopt dorad dt ndcnst dz factor
    "graupel_kk": (0, 0, 2, 0, False, 5.0, 70.0), "hail_kk": (1, 0, 2, 0, False, 6.0, 250.0),
    "graupel_sb": (0, 1, 2, 2, True, 2.0, 150.0), "hail_sb": (1, 1, 2, 1, True, 1.0, 100.0),
    "longstep": (0, 0, 2, 2, True, 60.0, 100.0), "longstep_sb": (0, 1, 2, 1, True, 30.0, 55.0),
    "eqtset1": (1, 0, 1, 1, True, 6.0, 250.0), "eqtset1_sb": (0, 1, 1, 2, True, 10.0, 100.0)}

def columns(rng, ni, nj, nk, dz, warm_only):
    U = lambda *s: rng.random(s or (ni, nj, nk))
    z = (np.arange(1, nk + 1) - 0.5) * dz
    t = 300.0 - 0.0065 * np.minimum(z, 12000.0) + 4.0 * (U() - 0.5)
    p = 1.0e5 * np.maximum(1.0 - 0.0065 * np.minimum(z, 12000.0) / 300.0, 0.0) ** 5.255
    p = np.where(z > 12000.0, p * np.exp(-(z - 12000.0) * 9.81 / (287.04 * 222.0)), p) * (1.0 + 0.004 * (U() - 0.5))
    es = np.minimum(611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65)), 0.5 * p); qvs = 287.04 / 461.5 * es / (p - es)
    reg = np.broadcast_to(rng.integers(0, 6, (ni, nj, 1)), (ni, nj, nk)); cold = t < 268.0; warm = t > 273.15
    on = lambda f: U() < f
    S = lambda *v: np.select([reg == n for n in range(6)], v)
    O = np.zeros((ni, nj, nk))
    rh = S(np.where(on(.3), .97 + .06 * U(), .3 + .6 * U()), .95 + .1 * U(), .9 + .15 * U(), .6 + .5 * U(), .5 + .5 * U(), .7 + .4 * U())
    qc = S(O, 2e-3 * U(), 1.5e-3 * U(), O, np.where(on(.4), 1e-3 * U(), 0), 1e-3 * U())
    qr = S(O, np.where(on(.3), 1e-4 * U(), 0), np.where(on(.5), 1e-3 * U(), 0), O, np.where(z < 6000, 6e-3 * U(), 0), 2e-3 * U())
    qi = S(O, O, np.where(warm, 0, 5e-4 * U()), np.where(cold, 1e-3 * U(), 0), O, 5e-4 * U())
    qs = S(O, O, np.where(warm, 0, 1e-3 * U()), np.where(cold, 2e-3 * U(), 2e-4 * U()), np.where(z > 3000, 3e-3 * U(), 1e-4 * U()), 1e-3 * U())
    qg = S(O, O, np.where(on(.5), 2e-3 * U(), 0), O, 8e-3 * U(), 2e-3 * U())
    q = [qc, qr, qi, qs, qg]
    r, which = U(), rng.integers(0, 5, (ni, nj, nk))      # odd values in one species of ~11% of the points
    for n in range(5):
        m = which == n
        q[n] = np.where(m & (r < .04), -1e-10 * U(), q[n]); q[n] = np.where(m & (r >= .04) & (r < .08), 1e-15 * U(), q[n])
        q[n] = np.where(m & (r >= .08) & (r < .11), 1e-9 * U(), q[n])
    def num(qx, lo, hi):
        u = U(); v = lo * (hi / lo) ** U()
        return np.where(u < .05, 0.0, np.where(u < .08, v, np.where(qx > 0, v, 0.0)))
    qv = rh * qvs
    return dict(t3d=t, p=p, rho=p / (287.04 * t * (1 + qv * 461.5 / 287.04)), qv=qv, qc=q[0], qr=q[1], qi=q[2], qs=q[3], qg=q[4],
                nni=num(q[2], 1e2, 1e6), ns=num(q[3], 1e2, 1e5), nr=num(q[1], 1e1, 1e5), ng=num(q[4], 1e1, 1e4))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("template"); ap.add_argument("root")
    for n, d in (("ni", 48), ("nj", 32), ("nk", 64), ("dz", 250.0), ("seed", 1), ("halo", 3)): ap.add_argument("--" + n, type=type(d), default=d)
    ap.add_argument("--double", action="store_true", help="write doubles whatever the template holds")
    a = ap.parse_args(); ni, nj, nk = a.ni, a.nj, a.nk; i1, i2, j1, j2 = 1 - a.halo, ni + a.halo, 1 - a.halo, nj + a.halo
    index = [l.split() for l in open(f"{a.template}/index.txt")]; scal = [l.split() for l in open(f"{a.template}/scalars.txt")]
    kind = next(int(t[1]) for t in index if t[0] == "t3d"); 
    if a.double and kind == 4:  # 7 digits give back the decimal literals, rovcp is their ratio
        kind = 8; scal = [[n, "r8", *r] if ty == "r4" else [n, ty, *r] for n, ty, *r in scal]
        fix = {t[0]: float(f"{float(t[2]):.7g}") for t in scal if t[1] == "r8"}; fix.update(tsmall=1e-12, rovcp=287.04 / 1005.7)
    else: fix = {}
    ft = f"f{kind}"
    for c, (name, (ihail, irain, eqtset, radopt, dorad, dt, ndcnst)) in enumerate(CASES.items()):
        rng = np.random.default_rng([a.seed, c]); d = f"{a.root}/{name}/in"; os.makedirs(d, exist_ok=True)
        new = dict(fix, ihail=ihail, irain=irain, eqtset=eqtset, radopt=radopt, dorad=int(dorad), dt=dt, ndcnst=ndcnst, dz=a.dz,
                   getvt=1, getdbz=0, dotbud=0, doqbud=0, ni=ni, nj=nj, nk=nk, nx=ni, ny=nj, ib=i1, ie=i2, jb=j1, je=j2,
                   kb=0, ke=nk + 1, ibr=i1, ier=i2, jbr=j1, jer=j2, kbr=0, ker=nk + 1)
        with open(f"{d}/scalars.txt", "w") as f:
            for n, ty, v, bits in scal:
                if n in new:
                    x = new[n]; v = repr(x)
                    bits = {"i4": lambda: struct.pack(">q", int(x)), "l": lambda: struct.pack(">q", int(x)), "r4": lambda: b"\0" * 4 + struct.pack(">f", x),
                            "r8": lambda: struct.pack(">d", x)}[ty]().hex().upper()
                    if int(x) < 0 and ty == "i4": bits = struct.pack(">i", int(x)).hex().upper().rjust(16, "0")
                f.write(f"{n} {ty} {v} {bits}\n")
        col = columns(rng, ni, nj, nk, a.dz, False)
        col["ddz"] = np.broadcast_to(a.dz * (1 + 0.5 * np.arange(nk) / nk), (ni, nj, nk)); col["rr"] = col["rho"]
        box = dict(i=(i1, i2), j=(j1, j2), k=(0, nk + 1), w=(0, nk + 2))
        with open(f"{d}/index.txt", "w") as f:
            f.write(f"#routine morrison in 1\n#decomp 1 1 1 1 1 {ni} 1 {nj}\n")
            for t in index:
                n = t[0]
                if n[0] == "#": continue
                nd = int(t[2])
                if n in ("ruh", "rvh"): b = [box["i" if n == "ruh" else "j"]]
                elif n in ("rainnc", "prate"): b = [box["i"], box["j"], (1, 1)]
                else: b = [box["i"], box["j"], box["w" if n == "w" else "k"]]
                x = np.zeros([h - l + 1 for l, h in b], dtype=ft, order="F")
                if nd == 1 or n in ("pii", "rmh"): x[...] = 1
                if n in col: x[a.halo:a.halo + ni, a.halo:a.halo + nj, 1:-1] = col[n]
                x.T.tofile(f"{d}/{n}.bin"); f.write(f"{n} {kind} {nd} " + " ".join(f"{l} {h}" for l, h in b) + "\n")
main()
