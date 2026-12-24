"""Third figure of report 19: rain at cloud base against cloud depth in RF02, rain_fall = 2, autoconversion as coded, 55 droplets, means of three seeds.
Typed in from the budget tables of Frontier jobs 6226681 and 6226989.

usage: python3 plot_depth.py [out.png]
"""
import pathlib, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

# total water below the inversion against the case (g/kg): depth (m), rain flux at the local cloud base (mm/day)
early = {"KK": [(301, .146), (328, .285), (351, .554), (373, .968)], "SB": [(303, .033), (330, .197), (349, .715), (356, 1.44)]}     # hours 0.5 to 2
late = {"KK": [(290, .178), (300, .272), (299, .326), (301, .400)], "SB": [(293, .074), (301, .210), (294, .377), (285, .383)]}      # hours 2 to 6
dq = ["−0.2", "0", "+0.2", "+0.4"]
look = {"KK": ("#c8553d", "s", "Khairoutdinov-Kogan"), "SB": ("#1f3a5f", "D", "Seifert-Beheng")}
fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.6), sharex=True, sharey=True)
for a, d, name in ((ax[0], early, "Hours 0.5 to 2"), (ax[1], late, "Hours 2 to 6")):
    a.set_title(name, loc="left", fontsize=11)
    a.errorbar(360, 1.29, .14, fmt="*", ms=16, color="#b8862b", zorder=4, capsize=3); a.annotate("observed", (360, 1.29), (9, 5), textcoords="offset points", color="#7a5815", weight="bold")
    for g, p in d.items():
        c, m, lab = look[g]
        a.plot(*zip(*p), marker=m, ls="-" if a is ax[0] else "none", color=c, ms=6, lw=1.3, label=lab)
        if a is ax[0]:
            for (x, y), t in zip(p, dq): a.annotate(t, (x, y), (8, -9) if g == "KK" else (-8, 3), textcoords="offset points", fontsize=8.5, color=c, ha="left" if g == "KK" else "right")
    a.set(yscale="log", ylim=(.025, 2.2), xlim=(275, 395), xlabel="Mean cloud depth (m)")
    for s in ("top", "right"): a.spines[s].set_visible(False)
ax[0].set_yticks([.03, .1, .3, 1, 2], ["0.03", "0.1", "0.3", "1", "2"]); ax[0].minorticks_off(); ax[0].set_ylabel("Rain at cloud base (mm/day)")
ax[1].text(388, .1, "the same runs later: all\nclouds are 285 to 301 m deep", ha="right", fontsize=9, color="#444444")
ax[0].legend(frameon=False, fontsize=9, loc="lower right"); fig.tight_layout()
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).parent/"../../docs/reports/img/19_depth.png", dpi=160)
