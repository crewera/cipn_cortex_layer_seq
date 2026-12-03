import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from common import *

EXC_T, HIP_T = 1.6, 2.4
fig, axes = plt.subplots(2, 4, figsize=(28, 14))
for k, (gsm, lib, grp) in enumerate(SAMPLES):
    X, g, pos, sf, img = load_sample(gsm, lib)
    s = sf["tissue_hires_scalef"]
    xy = pos[["px_col", "px_row"]].values.astype(float)
    tot = np.asarray(X.sum(1)).ravel()
    gi = {n: j for j, n in enumerate(g.gene)}
    ln = lambda n: np.log1p(np.asarray(X[:, gi[n]].todense()).ravel() / tot * 1e4)
    tree = cKDTree(xy)
    d, _ = tree.query(xy, k=2); pitch = np.median(d[:, 1])
    nb = tree.query_ball_point(xy, r=pitch * 1.15)
    smooth = lambda v: np.array([0.5 * v[i] + 0.5 * np.mean(v[[j for j in nb[i] if j != i]] if len(nb[i]) > 1 else v[i]) for i in range(len(v))])
    exc, hip = smooth(ln("Slc17a7")), smooth(ln("Hpca"))
    nn = np.array([len(n) - 1 for n in nb])
    boundary = nn < 6
    mask = (exc >= EXC_T) & (hip < HIP_T)
    # pia distance: to boundary spots that are in mask; inner distance: to tissue spots not in mask
    bt = cKDTree(xy[boundary & mask]); dpia = bt.query(xy)[0] / pitch
    ot = cKDTree(xy[~mask]); dwm = ot.query(xy)[0] / pitch
    ax = axes[0, k]; ax.imshow(img, alpha=0.4)
    ax.scatter(xy[:, 0] * s, xy[:, 1] * s, c=np.where(mask, 1, 0), s=8, cmap="coolwarm"); ax.set_title(f"{lib} mask"); ax.axis("off")
    ax = axes[1, k]; ax.imshow(img, alpha=0.4)
    dd = np.where(mask, dpia / (dpia + dwm + 1e-9), np.nan)
    sc = ax.scatter(xy[:, 0] * s, xy[:, 1] * s, c=dd, s=8, cmap="viridis"); ax.set_title(f"{lib} norm depth"); ax.axis("off")
    print(lib, "mask n", mask.sum(), "of", len(mask))
fig.tight_layout(); fig.savefig(PROC / "_explore5.png", dpi=45)
