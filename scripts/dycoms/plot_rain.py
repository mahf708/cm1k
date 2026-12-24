"""Second figure of report 19: where RF02 loses its rain. Means over hours 2 to 6 (Frontier jobs 6225507, 6226335, 6226340, 6226460), typed in from the budget table.

usage: python3 plot_rain.py [out.png]
"""
import pathlib, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

# largest rain flux in cloud, rain at the surface (mm/day); label; group; offset of the label (points)
runs = [(.25, .030, "shipped", "one", (8, -11)), (.13, .034, "Seifert-Beheng rain", "one", (8, 5)), (.27, .24, "no evaporation\nbelow cloud", "one", (-8, 5)),
        (.46, .062, "autoconversion × 2", "one", (8, -4)), (.47, .10, "accretion × 2", "one", (8, -3)), (.78, .20, "both × 2", "one", (8, -3)),
        (.37, .056, "WENO off", "one", (-8, 6)), (.36, .048, "half mixing", "one", (5, -13)),
        (.64, .033, "KK", "kk", (8, -4)), (1.01, .10, "KK, half mixing", "kk", (8, 0)), (.98, .089, "KK, WENO off", "kk", (8, -9)), (1.31, .19, "KK, both", "kk", (9, -4)),
        (1.54, .33, "KK, 25 droplets", "kk", (9, 2)), (.34, .20, "SB", "sb", (9, -3)), (.60, .39, "SB, WENO off", "sb", (8, 5)), (.56, .34, "SB, half\nmixing", "sb", (8, -15)),
        (.85, .56, "SB, both", "sb", (8, 4)),
        (.28, .072, "Beard, KK rates", "be", (-9, -3)), (.43, .13, "Beard, KK rates,\nhalf mixing", "be", (-9, 0)), (.23, .094, "Beard, SB rates", "be", (-9, -3)), (.41, .18, "Beard, SB rates,\nhalf mixing", "be", (8, 0))]
look = {"be": ("#2a9d8f", "^", "accurate fall speed (Beard)"), "one": ("#8d8d8d", "o", "fall speed as shipped"), "kk": ("#c8553d", "s", "published fall speed and rates of Khairoutdinov-Kogan (KK)"),
        "sb": ("#1f3a5f", "D", "published fall speed and rates of Seifert-Beheng (SB)")}
fig, ax = plt.subplots(figsize=(8.2, 6))
ax.axvspan(1.15, 1.43, color="#b8862b", alpha=.13, lw=0); ax.axhspan(.24, .46, color="#b8862b", alpha=.13, lw=0)
ax.plot(1.29, .35, "*", ms=17, color="#b8862b", zorder=4); ax.annotate("observed", (1.29, .35), (-8, 10), textcoords="offset points", ha="right", color="#7a5815", weight="bold")
for g, (c, m, name) in look.items():
    p = [r for r in runs if r[3] == g]
    ax.plot([r[0] for r in p], [r[1] for r in p], m, color=c, ms=7, label=name, zorder=3)
    for x, y, t, _, o in p: ax.annotate(t, (x, y), o, textcoords="offset points", fontsize=8.5, color="#444444", ha="left" if o[0] > 0 else "right")
ax.plot([.1, 2.6], [.1, 2.6], color="#555555", lw=.8, ls=":"); ax.text(.128, .135, "nothing evaporates", rotation=39, fontsize=8, color="#555555")
ax.set(xscale="log", yscale="log", xlim=(.1, 2.6), ylim=(.02, 1), xlabel="Largest rain flux in the cloud (mm/day)", ylabel="Rain at the surface (mm/day)")
ax.set_xticks([.1, .2, .5, 1, 2], ["0.1", "0.2", "0.5", "1", "2"]); ax.set_yticks([.02, .05, .1, .2, .5, 1], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"]); ax.minorticks_off()
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.legend(frameon=False, fontsize=9, loc="upper center", ncol=1, bbox_to_anchor=(.5, 1)); fig.tight_layout(rect=(0, 0, 1, .87))
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).parent/"../../docs/reports/img/19_rain.png", dpi=160)
