import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from scipy.spatial import cKDTree
import scipy.sparse as sp
from common import *

K = 12
fig, axes = plt.subplots(2, 2, figsize=(16, 16))
for ax, (gsm, lib, grp) in zip(axes.ravel(), SAMPLES):
    X, g, pos, sf, img = load_sample(gsm, lib)
    s = sf["tissue_hires_scalef"]
    xy = pos[["px_col", "px_row"]].values.astype(float)
    tot = np.asarray(X.sum(1)).ravel()
    L = X.multiply(1e4 / tot[:, None]).tocsr()
    L.data = np.log1p(L.data)
    # HVG
    mean = np.asarray(L.mean(0)).ravel()
    sq = np.asarray(L.multiply(L).mean(0)).ravel()
    var = sq - mean**2
    keep = mean > 0.05
    idx = np.where(keep)[0]
    idx = idx[np.argsort(var[idx])[::-1][:2000]]
    D = np.asarray(L[:, idx].todense())
    # spatial smoothing (neighbors within 1.3 pitch)
    tree = cKDTree(xy)
    d, _ = tree.query(xy, k=2)
    pitch = np.median(d[:, 1])
    nb = tree.query_ball_point(xy, r=pitch * 1.3)
    Ds = np.vstack([0.5 * D[i] + 0.5 * D[nb[i]].mean(0) for i in range(len(xy))])
    Z = PCA(20, random_state=0).fit_transform((Ds - Ds.mean(0)) / (Ds.std(0) + 1e-6))
    lab = KMeans(K, n_init=10, random_state=0).fit_predict(Z)
    ax.imshow(img, alpha=0.3)
    ax.scatter(xy[:, 0] * s, xy[:, 1] * s, c=lab, s=14, cmap="tab20")
    for k in range(K):
        m = lab == k
        ax.text(np.median(xy[m, 0]) * s, np.median(xy[m, 1]) * s, str(k), fontsize=14, weight="bold")
    ax.set_title(f"{lib} pitch={pitch:.1f}px"); ax.axis("off")
    # marker summary per cluster
    gi = {n: j for j, n in enumerate(g.gene)}
    mk = ["Slc17a7", "Satb2", "Cux2", "Rorb", "Bcl11b", "Foxp2", "Nr4a2", "Mbp", "Gad1", "Hpca", "Prox1", "Reln"]
    print(lib, "pitch px", round(pitch, 1))
    print("cl n " + " ".join(f"{m:>7}" for m in mk))
    for k in range(K):
        m = lab == k
        vals = [np.asarray(L[m][:, gi[x]].mean()).item() for x in mk]
        print(f"{k:>2} {m.sum():>4} " + " ".join(f"{v:7.2f}" for v in vals))
fig.tight_layout(); fig.savefig(PROC / "_explore3.png", dpi=55)
