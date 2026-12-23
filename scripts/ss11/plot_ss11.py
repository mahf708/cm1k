"""Figure of report 14: SS11 over 72 h against the six models of de Roode et al. (2016).

usage: python3 plot_ss11.py [out.png]   (reads hourly_means.csv next to this file; prints the table of period means)
cover: columns with qc >= 0.01 g/kg; cwp: cloud water path (g/m2); zinv: inversion height (m); hour_end: end of the hour.
"""
import csv, pathlib, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = pathlib.Path(__file__).parent
rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(here/"hourly_means.csv"))]
out = sys.argv[1] if len(sys.argv) > 1 else here/"../../docs/reports/img/14_ss11_72h.png"
# de Roode et al. (2016), tables 3 and 4, reference case: hours; mean and standard deviation of six models (LWP with rain water)
periods = {"D1": (0, 9), "N1": (10, 19), "D2": (20, 33), "N2": (34, 43), "D3": (44, 57), "N3": (58, 67)}
paper = {"cover": [(.982, .009), (.998, .001), (.95, .03), (.98, .02), (.89, .08), (.93, .06)],
         "cwp": [(30, 10), (90, 20), (40, 10), (50, 20), (30, 10), (40, 30)],
         "zinv": [(968, 7), (1120, 10), (1310, 30), (1480, 60), (1650, 80), (1800, 100)]}
nights = [(9.13, 19.73), (33.12, 43.75), (57.12, 67.75)]
members = {"D": ("cm1-ucla f18f4d5 set-up", "#1f3a5f", 2.0), "E": ("fix_wdiff = 1", "#2a9d8f", 1.4), "F": ("rad_full_sun = 0", "#c8553d", 1.4)}
labels = {"cover": "Cloud cover", "cwp": "Cloud water path (g/m²)", "zinv": "Inversion height (m)"}

def mean(v, m, a, b):
    x = [r[f"{v}_{m}"] for r in rows if a < r["hour_end"] <= b]
    return sum(x)/len(x)

fig, ax = plt.subplots(3, 1, figsize=(8, 8.5), sharex=True)
for a, v in zip(ax, labels):
    for n in nights: a.axvspan(*n, color="#e9e6dd", lw=0)
    for i, ((s, e), (mu, sd)) in enumerate(zip(periods.values(), paper[v])):
        a.fill_between([s, e], mu-sd, mu+sd, color="#8d8d8d", alpha=.35, lw=0, label="de Roode et al. (2016): 6 models, mean ± 1 s.d." if i == 0 else None)
        a.plot([s, e], [mu, mu], color="#555555", lw=1)
    for m, (name, c, w) in members.items():
        a.plot([r["hour_end"]-.5 for r in rows], [r[f"{v}_{m}"] for r in rows], color=c, lw=w, label=name)
    a.set_ylabel(labels[v])
    for s in ("top", "right"): a.spines[s].set_visible(False)
ax[0].set_ylim(.5, 1.02); ax[1].set_ylim(0); ax[2].set_xlabel("Hours from the start (10 h local time); nights shaded"); ax[2].set_xlim(0, 72)
ax[2].set_xticks(range(0, 73, 12)); ax[2].legend(frameon=False, fontsize=9)
fig.tight_layout(); fig.savefig(out, dpi=160)
for v in labels:
    for m in members: print(v, m, *(f"{p} {mean(v, m, *h):.4g}" for p, h in periods.items()))
