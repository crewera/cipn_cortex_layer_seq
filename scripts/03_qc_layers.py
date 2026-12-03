"""QC for layer assignment: spatial layer maps + marker-gene depth profiles (pooled across sections)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *

LAYER_COL = {"L1": "#4C78A8", "L2/3": "#F58518", "L4": "#54A24B", "L5": "#E45756", "L6": "#B279A2"}
MARK = {
    "L1": ["Reln", "Ndnf", "Lamp5"],
    "L2/3": ["Cux2", "Satb2", "Calb1", "Rasgrf2"],
    "L4": ["Rorb", "Scnn1a"],
    "L5": ["Bcl11b", "Fezf2", "Crym", "Pcp4"],
    "L6": ["Foxp2", "Tle4", "Ntsr1", "Nr4a2", "Ccn2"],
}
df = pd.read_csv(PROC / "spot_layers.csv")

fig, axes = plt.subplots(1, 4, figsize=(24, 6.5))
for ax, (gsm, lib, grp) in zip(axes, SAMPLES):
    X, g, pos, sf, img = load_sample(gsm, lib)
    s = sf["tissue_hires_scalef"]
    d = df[df["sample"] == lib].reset_index(drop=True)
    ax.imshow(img, alpha=0.35)
    ax.scatter(d.px_col * s, d.px_row * s, c="#cccccc", s=5)
    c = d[d.cortex]
    ax.scatter(c.px_col * s, c.px_row * s, c=[LAYER_COL[l] for l in c.layer], s=9)
    ax.set_title(f"{lib} ({grp})"); ax.axis("off")
handles = [plt.Line2D([], [], marker="o", ls="", color=v, label=k) for k, v in LAYER_COL.items()]
axes[0].legend(handles=handles, loc="lower left", fontsize=9)
fig.tight_layout(); fig.savefig(FIG / "qc_layer_maps.png", dpi=70); plt.close(fig)

# marker-depth profiles
bins = np.linspace(0, 1, 11)
allm = [m for v in MARK.values() for m in v]
prof = {m: [] for m in allm}
for gsm, lib, grp in SAMPLES:
    X, g, pos, sf, img = load_sample(gsm, lib)
    d = df[df["sample"] == lib].reset_index(drop=True)
    gi = {n: j for j, n in enumerate(g.gene)}
    tot = np.asarray(X.sum(1)).ravel()
    for m in allm:
        if m not in gi: continue
        v = np.log1p(np.asarray(X[:, gi[m]].todense()).ravel() / tot * 1e4)
        prof[m].append(pd.DataFrame({"depth": d.depth_norm[d.cortex], "v": v[d.cortex.values]}))
fig, axes = plt.subplots(1, 5, figsize=(24, 4.5))
for ax, (lay, ms) in zip(axes, MARK.items()):
    for m in ms:
        if not prof[m]: continue
        p = pd.concat(prof[m]); p["b"] = pd.cut(p.depth, bins, labels=False)
        y = p.groupby("b").v.mean()
        ax.plot(((bins[:-1] + bins[1:]) / 2)[y.index.astype(int)], y.values / (y.max() + 1e-9), marker="o", label=m)
    for lo, hi, n in [(0, .1, "L1"), (.1, .30, "L2/3"), (.30, .45, "L4"), (.45, .72, "L5"), (.72, 1, "L6")]:
        ax.axvspan(lo, hi, color=LAYER_COL[n], alpha=0.10)
    ax.set_title(f"{lay} markers"); ax.set_xlabel("normalized depth (pia→WM)"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(FIG / "qc_marker_depth_profiles.png", dpi=70)
print("QC figures saved")
