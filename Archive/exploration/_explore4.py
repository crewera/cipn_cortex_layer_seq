import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from common import *

for gsm, lib, grp in SAMPLES:
    X, g, pos, sf, img = load_sample(gsm, lib)
    s = sf["tissue_hires_scalef"]
    xy = pos[["px_col", "px_row"]].values.astype(float) * s
    tot = np.asarray(X.sum(1)).ravel()
    gi = {n: j for j, n in enumerate(g.gene)}
    v = np.log1p(np.asarray(X[:, gi["Slc17a7"]].todense()).ravel() / tot * 1e4)
    tree = cKDTree(xy)
    nb = tree.query_ball_point(xy, r=24 * 1.3)
    vs = np.array([0.5 * v[i] + 0.5 * v[nb[i]].mean() for i in range(len(xy))])
    fig, ax = plt.subplots(figsize=(11, 11))
    ax.imshow(img, alpha=0.5)
    ax.scatter(xy[:, 0], xy[:, 1], c=vs, s=22, cmap="viridis", vmin=0, vmax=3)
    ax.set_xticks(range(0, 2000, 100)); ax.set_yticks(range(0, 2000, 100))
    ax.tick_params(labelsize=7); ax.grid(True, lw=0.4, color="w", alpha=0.7)
    x0, x1 = xy[:, 0].min() - 40, xy[:, 0].max() + 40
    y0, y1 = xy[:, 1].min() - 40, xy[:, 1].max() + 40
    ax.set_xlim(x0, x1); ax.set_ylim(y1, y0)
    ax.set_title(f"{lib} Slc17a7(smoothed)")
    fig.tight_layout(); fig.savefig(PROC / f"_roi_{lib}.png", dpi=80); plt.close(fig)
    print(lib, "bbox", int(x0), int(x1), int(y0), int(y1))
