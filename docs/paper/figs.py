# Figures for the cm1k paper draft. All numbers are copied from cm1k docs/reports (main 7ef1a65).
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, sys
out = sys.argv[1]
NAVY="#1f3a5f"; OCHRE="#c8781e"; RUST="#a33b2b"; SAGE="#5b7f5a"; GREY="#8a8a8a"
plt.rcParams.update({"font.family":"serif","font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.grid":True,"grid.color":"#dddddd","grid.linewidth":0.5,"savefig.dpi":300})

# ---- Fig: scaling (report 10, report 09, report 03)
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.9))
# (a) weak scaling, efficiency
g = np.array([1,8,16,32,64,256,512,1024,2048,4096]); s = np.array([1.787,1.814,1.845,1.843,1.844,1.802,1.806,1.802,1.806,1.805])
ax[0].semilogx(g, 100*s[0]/s, "o-", color=NAVY, ms=3.5, label="All physics, MI250X")
gd = np.array([1,2,4,8,16,32,64]); sd = np.array([0.518,0.532,0.533,0.537,0.531,0.534,0.536])
ax[0].semilogx(gd, 100*sd[0]/sd, "s-", color=OCHRE, ms=3.5, label="Dynamics, MI250X")
ga = np.array([4,8,16,32]); sa = np.array([0.373,0.372,0.373,0.374])
ax[0].semilogx(ga, 100*sa[0]/sa, "^-", color=SAGE, ms=3.5, label="Dynamics, A100")
ax[0].set_ylim(80,105); ax[0].set_xlabel("GPUs (GCDs on Frontier)"); ax[0].set_ylabel("Weak-scaling efficiency (%)")
ax[0].set_title("(a) Weak scaling", loc="left", fontsize=9); ax[0].legend(fontsize=6, loc="lower left", frameon=False)
# (b) strong scaling, s/step
data = {"A (4.1e9 pts)":([32,64,128,256,512],[3.739,1.844,0.876,0.468,0.234],NAVY,"o"),
        "B (1.6e10)":([256,512,1024,2048,4096],[1.802,0.876,0.471,0.235,0.147],OCHRE,"s"),
        "C (4.0e10)":([640,1024,2048,4096],[1.763,1.156,0.575,0.355],RUST,"D")}
for k,(gg,ss,c,m) in data.items():
    gg=np.array(gg); ss=np.array(ss)
    ax[1].loglog(gg, ss, m+"-", color=c, ms=3.5, label=k)
    ax[1].loglog(gg, ss[0]*gg[0]/gg, ":", color=c, lw=0.8)
ax[1].set_xlabel("GCDs (MI250X)"); ax[1].set_ylabel("s per step (no radiation)")
ax[1].set_title("(b) Strong scaling", loc="left", fontsize=9); ax[1].legend(fontsize=6.5, frameon=False)
# (c) cost per simulated day
lab = ["A\n64 nodes","B\n256 nodes","C\n256 nodes"]; nh=[189,1501,3628]; wall=[3.0,5.9,14.2]
b = ax[2].bar(range(3), nh, color=[NAVY,OCHRE,RUST], width=0.6)
for i,(n,w) in enumerate(zip(nh,wall)):
    ax[2].text(i, n*1.05, f"{n:,}\n{w} h", ha="center", va="bottom", fontsize=6.5)
ax[2].set_xticks(range(3)); ax[2].set_xticklabels(lab, fontsize=7.5); ax[2].set_ylim(0,4800)
ax[2].set_ylabel("Frontier node-hours (estimated)"); ax[2].grid(axis="x")
ax[2].set_title("(c) One simulated day", loc="left", fontsize=9)
fig.tight_layout(w_pad=1.2); fig.savefig(f"{out}/scaling.pdf"); fig.savefig(f"{out}/scaling.png", dpi=150)

# ---- Fig: where the A100 time goes, 20 m case (report 11)
fig, ax = plt.subplots(figsize=(3.5, 2.3))
parts = ["Acoustic steps","Scalar advection (10)","Microphysics (clear)","Momentum advection"]
before = [245,206,65,50]; after=[197,109,4.3,31]
y = np.arange(len(parts))
ax.barh(y+0.2, before, height=0.38, color=GREY, label="before (dcbb821)")
ax.barh(y-0.2, after, height=0.38, color=NAVY, label="after (PR 16)")
ax.set_yticks(y); ax.set_yticklabels(parts, fontsize=7.5); ax.invert_yaxis()
ax.set_xlabel("ms per step, one A100"); ax.legend(fontsize=7, frameon=False); ax.grid(axis="y")
fig.tight_layout(); fig.savefig(f"{out}/a100_kernels.pdf"); fig.savefig(f"{out}/a100_kernels.png", dpi=150)
print("ok")
