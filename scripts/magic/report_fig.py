#!/usr/bin/env python3
"""Figure of the MAGIC report: the cm1k variants, the LES of Zheng et al. (2020) and the observations over 78 h.

    report_fig.py [--data scripts/magic/data] [--track scripts/magic/ship_track.txt] [--out docs/reports/img/25_magic.png]

Reads hourly_means.csv (the runs) and three_hour_means.csv (the published LES and the observations) in the data directory. Lines that begin
with # are comments. Runs that have not reached 78 h are drawn as far as they are and listed under the legend. Needs numpy, matplotlib, pillow.
"""
import argparse
import csv
import datetime as dt
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.patheffects as patheffects
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

START = dt.datetime(2013, 7, 21, 5, 30)     # UTC, hour 0
HOURS = 78.0
INK, MUTED = "#191919", "#666666"

# name in the CSV file, legend, label at the end of the line, colour, line style, width, marker
SERIES = [
    ("observed", "observed", "observed", "#191919", "-", 1.2, "o"),
    ("Zheng LES", "Zheng et al. LES", "LES", "#8a8a8a", "-", 1.6, "s"),
    ("A2", "A2: reference", "A2", "#2a78d6", "-", 2, None),
    ("K2", "K2: 17.5 m cells", "K2", "#eda100", "-", 2, None),
    ("D2", "D2: 17.9 km domain", "D2", "#1baf7a", "-", 2, None),
    ("S2", "S2: deeper start", "S2", "#008300", (0, (4, 1.5)), 2, None),
    ("B2", "B2: 100 droplets/cm³", "B2", "#4a3aa7", (0, (1.2, 1.2)), 2, None),
]
# column, title, lower and upper limit
PANELS = [
    ("cover", "Cloud cover", 0, 1.09),
    ("lwp", "Liquid water path (g m$^{-2}$)", 0, None),
    ("zi", "Inversion height (km)", None, None),
    ("cbase", "Cloud base: lowest level more than half covered (km)", None, None),
    ("lhf", "Latent heat flux (W m$^{-2}$)", None, None),
    ("shf", "Sensible heat flux (W m$^{-2}$)", None, None),
    ("rain", "Surface rain (mm day$^{-1}$)", 0, None),
]


def read_means(path):
    """{series: {column without its unit: array}}; empty cells become nan"""
    series = {}
    with open(path) as f:
        for row in csv.DictReader(line for line in f if not line.startswith("#")):
            columns = series.setdefault(row.get("variant") or row["source"], {})
            for name, value in row.items():
                if name not in ("variant", "source", "time_utc_mid"):
                    columns.setdefault(name.split(" (")[0], []).append(float(value or "nan"))
    return {s: {k: np.array(v) for k, v in columns.items()} for s, columns in series.items()}


def nights(track):
    """list of (start, end) in hours, with the sun more than 0.83 degrees below the horizon at the ship"""
    rows = [line.split() for line in open(track) if line.strip() and not line.startswith("#")]
    t = [(dt.datetime.strptime(r[0], "%Y-%m-%dT%H:%M") - START).total_seconds()/3600 for r in rows]
    h = np.arange(0, HOURS + 0.01, 0.05)
    lat = np.radians(np.interp(h, t, [float(r[1]) for r in rows]))
    lon = np.interp(h, t, [float(r[2]) for r in rows])
    utc = START.hour + START.minute/60 + h
    day = START.timetuple().tm_yday + utc/24
    declination = np.radians(23.44)*np.sin(2*np.pi*(284 + day)/365)
    hour_angle = np.radians(15*(utc % 24 + lon/15 - 6.4/60 - 12))      # equation of time in late July: -6.4 min
    sine = np.sin(lat)*np.sin(declination) + np.cos(lat)*np.cos(declination)*np.cos(hour_angle)
    dark = np.r_[0, (sine < np.sin(np.radians(-0.83))).astype(int), 0]
    edges = np.flatnonzero(np.diff(dark))
    return [(h[i], h[min(j, len(h) - 1)]) for i, j in zip(edges[::2], edges[1::2])]


def time(hour):
    return START + dt.timedelta(hours=float(hour))


def spread(values, gap, low, high):
    """move the sorted label heights apart to at least gap, inside low to high"""
    y = list(values)
    for _ in range(200):
        for i in range(len(y) - 1):
            lack = gap - (y[i + 1] - y[i])
            if lack > 1e-9:
                y[i] -= lack/2
                y[i + 1] += lack/2
        up = max(0, low + gap/3 - y[0])
        y = [v + up for v in y]
        down = max(0, y[-1] - high)
        y = [v - down for v in y]
    return y


def label_ends(ax, ends):
    """names at the ends of the lines: at the right edge, or where a line stops early. ends: (value, label, colour, hour)"""
    low, high = ax.get_ylim()
    groups = []
    for end in sorted((e for e in ends if e[3] <= 70), key=lambda e: e[3]):
        if groups and end[3] - groups[-1][-1][3] < 7:
            groups[-1].append(end)
        else:
            groups.append([end])
    late = [e for e in ends if e[3] > 70]
    for group in ([late] if late else []) + groups:
        group.sort(key=lambda e: e[0])
        edge = HOURS if group[0][3] > 70 else max(e[3] for e in group)
        heights = spread([e[0] for e in group], 0.078*(high - low), low, high)
        for (value, label, colour, hour), y in zip(group, heights):
            ax.annotate("", xy=(time(hour), value), xytext=(time(edge + 1.5), y), annotation_clip=False, zorder=5,
                        arrowprops=dict(arrowstyle="-", color=colour, lw=0.6, ls=(0, (1, 2)), alpha=0.8))
            ax.plot([time(edge + 1.9)], [y], marker="o", ms=5, color=colour, clip_on=False, zorder=6)
            ax.text(time(edge + 2.9), y, label, va="center", fontsize=8.5, clip_on=False, zorder=7,
                    path_effects=[patheffects.withStroke(linewidth=2.5, foreground="white")])


def draw_panel(ax, means, column, title, low, high, dark):
    ends = []
    for name, _, label, colour, style, width, marker in SERIES:
        if name not in means or not np.isfinite(means[name][column]).any():
            continue
        hour, value = means[name]["hour_mid"], means[name][column]
        ax.plot([time(h) for h in hour], value, color=colour, ls=style, lw=width, marker=marker, ms=3.4,
                zorder=3 if marker else 4, solid_capstyle="round")
        last = np.flatnonzero(np.isfinite(value))[-1]
        ends.append((value[last], label, colour, hour[last]))
    ax.set_xlim(START, time(HOURS))
    ax.set_ylim(low, high)
    label_ends(ax, ends)
    for a, b in dark:
        ax.axvspan(time(a), time(b), color="#f0f1f4", zorder=0, lw=0)
    ax.set_title(title, loc="left", fontsize=10.5)
    ax.grid(axis="y", color="#e6e6e6", lw=0.7)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=0)
    ax.xaxis.set_major_locator(mdates.HourLocator(byhour=(0, 12)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H\n%-d Jul"))


def main():
    here = pathlib.Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", type=pathlib.Path, default=here/"data")
    p.add_argument("--track", type=pathlib.Path, default=here/"ship_track.txt")
    p.add_argument("--out", type=pathlib.Path, default=here.parents[1]/"docs/reports/img/25_magic.png")
    a = p.parse_args()

    runs = read_means(a.data/"hourly_means.csv")
    published = {k: v for k, v in read_means(a.data/"three_hour_means.csv").items() if k in ("observed", "Zheng LES")}
    means = {**runs, **published}
    dark = nights(a.track)

    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": "#bbbbbb", "text.color": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    fig, axes = plt.subplots(4, 2, figsize=(12, 12.5))
    for ax, panel in zip(axes.flat, PANELS):
        draw_panel(ax, means, *panel, dark)

    legend = axes.flat[-1]
    legend.axis("off")
    handles = [plt.Line2D([], [], color=c, ls=s, lw=w, marker=m, ms=4) for _, _, _, c, s, w, m in SERIES]
    legend.legend(handles, [s[1] for s in SERIES], loc="upper left", frameon=False, fontsize=10, handlelength=3.2, labelspacing=0.7)
    note = ("Runs: hourly means. Observations and LES: 3-hour means read off the figures\n"
            "of Zheng et al. (2020). Grey: night at the ship. Time axis in UTC.")
    reached = [(s[0], runs[s[0]]["hour_mid"][-1] + 0.5) for s in SERIES if s[0] in runs]
    unfinished = [f"{name} {hour:.0f} h" for name, hour in reached if hour < HOURS]
    if unfinished:
        note += "\nRuns still going, now at: " + ", ".join(unfinished)
    legend.text(0, -0.1, note, transform=legend.transAxes, fontsize=8.5, color=MUTED, va="bottom")
    fig.suptitle("MAGIC Leg 15A, 21 to 24 July 2013: cm1k variants, the published LES and the observations", x=0.045, ha="left", fontsize=13)
    fig.subplots_adjust(left=0.045, right=0.93, top=0.94, bottom=0.045, hspace=0.36, wspace=0.3)
    fig.savefig(a.out, dpi=200)
    Image.open(a.out).convert("RGB").quantize(128, dither=Image.Dither.NONE).save(a.out, optimize=True, dpi=(200, 200))


if __name__ == "__main__":
    main()
