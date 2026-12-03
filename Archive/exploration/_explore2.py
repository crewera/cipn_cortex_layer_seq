import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *

genes = ["Slc17a7", "Cux2", "Rorb", "Bcl11b", "Foxp2", "Ntsr1", "Mbp", "Reln", "Gad1", "Hpca", "Satb2", "Nr4a2"]
for gsm, lib, grp in SAMPLES:
    X, g, pos, sf, img = load_sample(gsm, lib)
    s = sf["tissue_hires_scalef"]
    gi = {n: j for j, n in enumerate(g.gene)}
    tot = np.asarray(X.sum(1)).ravel()
    fig, axes = plt.subplots(3, 4, figsize=(20, 15))
    for ax, gn in zip(axes.ravel(), genes):
        if gn not in gi:
            ax.set_title(gn + " MISSING"); continue
        v = np.log1p(np.asarray(X[:, gi[gn]].todense()).ravel() / tot * 1e4)
        ax.imshow(img, alpha=0.25)
        sc = ax.scatter(pos.px_col * s, pos.px_row * s, c=v, s=10, cmap="magma", vmax=np.percentile(v, 99))
        ax.set_title(f"{lib} {gn}"); ax.axis("off")
    fig.tight_layout()
    fig.savefig(PROC / f"_explore2_{lib}.png", dpi=50)
    plt.close(fig)
    print(lib, "done")
