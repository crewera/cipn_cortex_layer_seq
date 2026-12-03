import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *

fig, axes = plt.subplots(2, 4, figsize=(20, 10))
for i, (gsm, lib, grp) in enumerate(SAMPLES):
    X, g, pos, sf, img = load_sample(gsm, lib)
    print(lib, X.shape, "spots; median UMI", np.median(np.asarray(X.sum(1)).ravel()), sf, img.shape, pos.in_tissue.sum())
    s = sf["tissue_hires_scalef"]
    gi = {n: j for j, n in enumerate(g.gene)}
    ax = axes[0, i]; ax.imshow(img); ax.set_title(lib); ax.axis("off")
    ax = axes[1, i]; ax.imshow(img, alpha=0.4)
    tot = np.asarray(X.sum(1)).ravel()
    ax.scatter(pos.px_col * s, pos.px_row * s, c=np.log1p(tot), s=6, cmap="viridis"); ax.axis("off")
fig.savefig(FIG.parent / "data" / "processed" / "_explore.png", dpi=60)
