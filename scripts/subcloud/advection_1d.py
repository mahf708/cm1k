#!/usr/bin/env python3
"""Two kinds of advection error when air crosses the grid: a 1-D illustration and a schematic.

A Gaussian is carried by a uniform wind on a periodic 1-D grid with three schemes:
  c2   centred 2nd order
  c6   centred 6th order
  cm1  CM1's 5th-order flux on the first two Runge-Kutta stages and WENO5 on the last
       (advwenos = 2; weights of Borges et al. 2008, as weno5 with siform = 2 in adv_routines.F)
The wind relative to the grid is 7.4 m/s (fixed grid) or 0.8 m/s (grid moving at umove = -8.2 m/s):
the mean grid-relative wind between 500 and 2000 m in the BOMEX runs.

This is an illustration, not model output. Usage: advection_1d.py [out.png]   (default: advection_error_schematic.png)
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

NX, DX, DT, MINUTES, FWHM = 128, 100.0, 6.0, 20, 300.0
U_FIXED, U_MOVING = 7.4, 0.8
C_FIXED, C_MOVING, C_START = "#C4500A", "#0B62A4", "#8A8A8A"


def flux(a, scheme):
    """Value at the interface i+1/2 for flow in +x on a periodic grid."""
    s = lambda k: np.roll(a, -k)
    am2, am1, a0, ap1, ap2, ap3 = s(-2), s(-1), a, s(1), s(2), s(3)
    if scheme == "c2":
        return 0.5 * (a0 + ap1)
    if scheme == "c6":
        return (37 * (a0 + ap1) - 8 * (am1 + ap2) + (am2 + ap3)) / 60.0
    if scheme == "u5":
        return (2 * am2 - 13 * am1 + 47 * a0 + 27 * ap1 - 3 * ap2) / 60.0
    if scheme == "weno5":
        s1, s2, s3, s4, s5 = am2, am1, a0, ap1, ap2
        eps = 100 * np.finfo(np.float32).eps
        b1 = (13 / 12) * (s1 - 2 * s2 + s3) ** 2 + 0.25 * (s1 - 4 * s2 + 3 * s3) ** 2
        b2 = (13 / 12) * (s2 - 2 * s3 + s4) ** 2 + 0.25 * (s2 - s4) ** 2
        b3 = (13 / 12) * (s3 - 2 * s4 + s5) ** 2 + 0.25 * (3 * s3 - 4 * s4 + s5) ** 2
        tau = np.abs(b1 - b3)
        w1 = 0.1 * (1 + np.minimum(1e30, tau / (b1 + eps)) ** 2)
        w2 = 0.6 * (1 + np.minimum(1e30, tau / (b2 + eps)) ** 2)
        w3 = 0.3 * (1 + np.minimum(1e30, tau / (b3 + eps)) ** 2)
        f1 = (2 / 6) * s1 - (7 / 6) * s2 + (11 / 6) * s3
        f2 = -(1 / 6) * s2 + (5 / 6) * s3 + (2 / 6) * s4
        f3 = (2 / 6) * s3 + (5 / 6) * s4 - (1 / 6) * s5
        return (w1 * f1 + w2 * f2 + w3 * f3) / (w1 + w2 + w3)
    raise ValueError(scheme)


def tend(a, u, scheme):
    f = flux(a, scheme)
    return -u * (f - np.roll(f, 1)) / DX


def advect(a, u, nsteps, scheme):
    """Wicker-Skamarock third-order Runge-Kutta."""
    early, last = ("u5", "weno5") if scheme == "cm1" else (scheme, scheme)
    a = a.copy()
    for _ in range(nsteps):
        a1 = a + DT / 3 * tend(a, u, early)
        a2 = a + DT / 2 * tend(a1, u, early)
        a = a + DT * tend(a2, u, last)
    return a


def test(scheme, u):
    """Start, result in the frame that follows the air, and the share of the variance that is kept."""
    x = (np.arange(NX) + 0.5) * DX
    xc = x[NX // 2] - DX / 2
    a0 = np.exp(-0.5 * ((x - xc) / (FWHM / 2.355)) ** 2)
    n = int(MINUTES * 60 / DT)
    a = advect(a0, u, n, scheme)
    k = 2 * np.pi * np.fft.fftfreq(NX, DX)
    a = np.real(np.fft.ifft(np.fft.fft(a) * np.exp(1j * k * u * n * DT)))
    kept = ((a - a.mean()) ** 2).sum() / ((a0 - a0.mean()) ** 2).sum()
    return (x - xc) / 1000.0, a0, a, kept


def make_figure(path):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "savefig.dpi": 400, "savefig.bbox": "tight"})
    res = {(s, g): test(s, u) for s in ("c2", "c6", "cm1") for g, u in (("fixed", U_FIXED), ("moving", U_MOVING))}
    for key, r in res.items():
        print("%-4s %-6s peak %.2f  min %+.2f  variance kept %.0f %%" % (key[0], key[1], r[2].max(), r[2].min(), 100 * r[3]))
    pct = lambda s, g: "%.0f %%" % (100 * res[(s, g)][3])

    fig = plt.figure(figsize=(7.0, 6.15))
    ov = fig.add_axes([0, 0, 1, 1])
    ov.set_axis_off()
    ov.set_xlim(0, 1)
    ov.set_ylim(0, 1)
    cols = [(0.004, 0.216), (0.262, 0.232), (0.536, 0.186), (0.764, 0.232)]   # x0, width
    lanes = [(0.640, 0.172), (0.456, 0.160), (0.164, 0.268)]                  # y0, height

    def box(c, l, body, title=None, sub=None, strong=False):
        (x0, w), (y0, h) = cols[c], lanes[l]
        ov.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.012", fc="#F4F4F2",
                                    ec="#1A1A1A" if strong else "#BDBDBD", lw=1.0 if strong else 0.6))
        y = y0 + h - 0.017
        if title:
            ov.text(x0 + 0.011, y, title, fontsize=9, fontweight="bold", va="top")
            y -= 0.033
        if sub:
            ov.text(x0 + 0.011, y, sub, fontsize=7, color="#6B6B6B", va="top")
            y -= 0.030
        ov.text(x0 + 0.011, y, body, fontsize=8, va="top", linespacing=1.25)

    ov.text(0.004, 0.993, "Two kinds of advection error when air crosses the grid", fontsize=9, fontweight="bold", va="top")
    handles = [Line2D([0], [0], color=C_START, lw=0.9), Line2D([0], [0], color=C_MOVING, lw=1.5, ls="--"),
               Line2D([0], [0], color=C_FIXED, lw=1.5)]
    ov.legend(handles, ["start", "after 20 min on a moving grid (air crosses 0.5 cells a minute)",
                        "after 20 min on a fixed grid (air crosses 4.4 cells a minute)"],
              loc="upper left", bbox_to_anchor=(0.0, 0.957), handlelength=2.6, borderaxespad=0, labelspacing=0.25)
    for c, t in enumerate(("Scheme, leading error", "Idealized 1-D test", "What the test shows", "What the LES showed")):
        ov.text(cols[c][0] + 0.004, 0.823, t, fontsize=8, color="#4A4A4A", va="bottom", fontweight="bold")

    box(0, 0, "Dispersive error: short\nwaves travel too slowly.\nTheir amplitude is kept.", "Centred, 2nd order", "Lamaakel & Matheou")
    box(2, 0, "Ripples. The variance\nis still there, in the\nwrong place (%s\nkept on the fixed\ngrid)." % pct("c2", "fixed"))
    box(3, 0, "RICO at 40 m, no rain:\nthe fixed grid has more\nturbulent energy and\nslightly more liquid\nwater path.")
    box(0, 1, "Same kind of error,\nmuch smaller.", "Centred, 6th order", "Lamaakel & Matheou")
    box(2, 1, "Small ripples only\n(%s kept on the\nfixed grid)." % pct("c6", "fixed"))
    box(3, 1, "RICO at 40 m, no rain:\nfixed and moving grids\nagree.")
    box(0, 2, "Centred 6th order plus\na diffusion term that\ngrows with the speed of\nthe air through the grid.\nDiffusive error: short\nwaves lose amplitude.",
        "5th order + WENO", "CM1 and cm1k", strong=True)
    box(2, 2, "No ripples, but the\nstructure fades:\n%s of its variance\nis kept on the fixed\ngrid, %s on the\nmoving grid. The\nfixed grid has a\nlower effective\nresolution."
        % (pct("cm1", "fixed"), pct("cm1", "moving")), strong=True)
    box(3, 2, "BOMEX at 100 m, cloud\nlayer. Eddies 3 to 4 cells\nlong: vertical-velocity\nvariance along the wind\nis 15 % of that across the\nwind (fixed grid), 88 %\n(moving grid). Liquid\nwater path is 16 to 28 %\nhigher on the moving grid.",
        strong=True)

    ah = 0.120
    for l, s in enumerate(("c2", "c6", "cm1")):
        (x0, w), (y0, h) = cols[1], lanes[l]
        yb = y0 + h - 0.012 - ah
        ax = fig.add_axes([x0 + 0.032, yb, w - 0.040, ah])
        xr, a0, moving, _ = res[(s, "moving")]
        fixed = res[(s, "fixed")][2]
        ax.plot(xr, a0, color=C_START, lw=0.9)
        ax.plot(xr, moving, color=C_MOVING, lw=1.5, ls="--")
        ax.plot(xr, fixed, color=C_FIXED, lw=1.5)
        ax.axhline(0, color="#BDBDBD", lw=0.5, zorder=0)
        ax.set_xlim(-2.6, 1.4)
        ax.set_ylim(-0.42, 1.08)
        ax.set_yticks([0, 1])
        ax.set_xticks([-2, -1, 0, 1])
        if l < 2:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Distance along the wind (km)", fontsize=8)
        for c in (0, 1, 2):
            xa, xb = cols[c][0] + cols[c][1] + 0.007, cols[c + 1][0] - 0.007
            ov.add_patch(FancyArrowPatch((xa, yb + ah / 2), (xb, yb + ah / 2), arrowstyle="-|>", mutation_scale=9,
                                         color="#4A4A4A", lw=0.9, shrinkA=0, shrinkB=0))
    ov.text(0.004, 0.146,
            "The 1-D test is an illustration, not model output: a Gaussian 300 m wide at half height is carried for 20 minutes\n"
            "by a wind of 7.4 m/s (fixed grid) or 0.8 m/s (moving grid) relative to the grid, the two speeds of the BOMEX runs.\n"
            "Cells of 100 m, steps of 6 s, third-order Runge-Kutta; curves are shown in the frame that follows the air. Both errors\n"
            "grow with the speed of the air through the grid, so with either scheme a run depends on the grid velocity (umove).\n"
            "The sign for clouds is not general: SAM has more liquid water on a fixed grid in BOMEX (Wyant et al. 2018).",
            fontsize=7, color="#4A4A4A", va="top", linespacing=1.3)
    fig.savefig(path)
    return fig


if __name__ == "__main__":
    make_figure(sys.argv[1] if len(sys.argv) > 1 else "advection_error_schematic.png")
