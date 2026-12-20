#!/usr/bin/env python3
"""Expected GPU memory per rank, counted from the arrays that the code allocates (full MAGPIE-like physics, single precision)."""
import math
# 3-d arrays: state 15+15 (u v w pi th + 10 species, two time levels), rho prs rr rf ppx, 2 TKE, 4 microphysics tendencies; tendencies 16;
# scratch 8, mass fluxes 4, dynamics 8 (thten shares vten); turbulence 11 (tconfig 2); radiation 2 + 3 effective radii
N = 15+15+5+2+4 + 16 + 8+4+8 + 11 + 5
def gib(ni, nj, nk, multi=True):
    a = (ni+6)*(nj+6)*(nk+2)*4*N
    halo = 0
    if multi:   # send + receive, 3 wide: u v w, theta + 10 species, TKE; 1 wide: about 8
        halo = 2*2*(ni+nj)*nk*4*(3*(3+11+1)+8)
    return (a+halo)/2**30, 1.5e9/2**30, 4.0     # fields, Morrison work, RRTMG scratch (set to 4 GiB)
if __name__ == "__main__":
    print("3-d arrays:", N)
    for name, nx, ny, nz in (("A", 5000, 5000, 164), ("B", 10000, 10000, 164), ("C", 10000, 10000, 400), ("D", 20000, 20000, 800)):
        for gpu, cap in (("MI250X GCD 64 GB", 62.0), ("A100 40 GB", 38.5), ("A100 80 GB", 77.5)):
            n = 1
            while True:
                side = math.sqrt(nx*ny/n); f, m, r = gib(side, side, nz)
                if f+m+r <= cap: break
                n += 1
            print(f"{name} {gpu}: at least {n} GPUs, {nx*ny*nz/n/1e6:.0f} M points each")
    for s in (400, 625, 800, 900, 960, 1000, 1030, 1060): print(s, "single rank, MiB:", round(sum(gib(s, s, 164, False))*1024))
