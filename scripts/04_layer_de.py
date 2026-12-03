"""Layer-wise PTX vs Ctrl differential expression on pseudobulk (sample x layer).

n = 2 sections per group  ->  exploratory only.
 - pseudobulk = sum of raw UMI over cortical spots of one layer in one section
 - logCPM (prior 2), log2FC = mean(PTX) - mean(Ctrl)
 - moderated t: gene variance shrunk toward the median variance of genes with similar mean logCPM (prior df d0 = 4)
 - concordance: sign of log2FC identical in all 4 PTX-vs-Ctrl section pairs
Outputs: data/processed/layer_de_{layer}.csv, data/processed/layer_de_all.csv, data/processed/pseudobulk_counts.csv
"""
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from common import *

LAYERS = ["L1", "L2/3", "L4", "L5", "L6"]
D0, PRIOR, MIN_CPM = 4.0, 2.0, 2.0

df = pd.read_csv(PROC / "spot_layers.csv")
genes = None
pb = {}  # (sample, layer) -> counts vector
nspots = {}
for gsm, lib, grp in SAMPLES:
    X, g, pos, sf, img = load_sample(gsm, lib)
    if genes is None:
        genes = g.gene.values
    d = df[df["sample"] == lib].reset_index(drop=True)
    assert (d.barcode.values == pos.barcode.values).all()
    for lay in LAYERS:
        idx = np.where((d.cortex & (d.layer == lay)).values)[0]
        pb[(lib, lay)] = np.asarray(X[idx].sum(0)).ravel()
        nspots[(lib, lay)] = len(idx)

# some gene symbols map to >1 Ensembl IDs -> sum counts per symbol so that symbols are unique
uniq, inv = np.unique(genes, return_inverse=True)
pb = {k: np.bincount(inv, weights=v, minlength=len(uniq)) for k, v in pb.items()}
print("duplicate symbols collapsed:", len(genes) - len(uniq))
genes = uniq
tab = pd.DataFrame({f"{l}|{y}": v for (l, y), v in pb.items()}, index=genes)
tab.to_csv(PROC / "pseudobulk_counts.csv.gz", compression="gzip")
pd.DataFrame([{"sample": k[0], "layer": k[1], "n_spots": v, "umi": int(pb[k].sum())} for k, v in nspots.items()]).to_csv(PROC / "pseudobulk_summary.csv", index=False)

import re
# genes flagged as likely technical / non-informative for display: blood (Hb*), choroid plexus (Ttr), mito,
# lncRNA/predicted genes, and habenula markers (Gpr151, Gng8) that indicate non-cortical spots leaking into the mask
TECH = re.compile(r"^(Hb[ab]-|Hbb|Hba|Ttr$|mt-|Gm\d+|.*Rik$|Malat1$|Neat1$|Xist$|Tsix$|Snhg\d+|Gpr151$|Gng8$)")
ctrl, ptx = ["Ctrl1", "Ctrl2"], ["PTX1", "PTX2"]
allres = []
for lay in LAYERS:
    C = np.vstack([pb[(s, lay)] for s in ctrl + ptx])  # 4 x genes
    lib = C.sum(1, keepdims=True)
    cpm = C / lib * 1e6
    lcpm = np.log2(cpm + PRIOR)
    keep = cpm.mean(0) >= MIN_CPM
    a, b = lcpm[:2], lcpm[2:]
    lfc = b.mean(0) - a.mean(0)
    s2 = (a.var(0, ddof=1) + b.var(0, ddof=1)) / 2  # pooled, df = 2
    mean_l = lcpm.mean(0)
    # variance trend: median s2 within 20 quantile bins of mean logCPM (kept genes)
    bins = pd.qcut(mean_l[keep], 20, labels=False, duplicates="drop")
    trend = np.zeros_like(s2)
    med = pd.Series(s2[keep]).groupby(bins).median()
    s0 = np.array([med[i] for i in bins])
    trend[keep] = s0
    s2m = (D0 * trend + 2 * s2) / (D0 + 2)
    se = np.sqrt(s2m * (1 / 2 + 1 / 2))
    t = lfc / np.where(se > 0, se, np.nan)
    p = 2 * stats.t.sf(np.abs(t), D0 + 2)
    # pairwise concordance
    signs = np.array([np.sign(pc - cc) for pc in lcpm[2:] for cc in lcpm[:2]])  # 4 x genes
    conc = (np.abs(signs.sum(0)) == 4)
    res = pd.DataFrame({"gene": genes, "layer": lay, "mean_cpm": cpm.mean(0), "log2FC": lfc, "t_mod": t, "p": p,
                        "concordant4": conc, "keep": keep})
    res = res[res.keep].drop(columns="keep").copy()
    res["tech_flag"] = res.gene.map(lambda g: bool(TECH.match(g)))
    res["fdr"] = multipletests(res.p.values, method="fdr_bh")[1]
    res = res.sort_values("p")
    res.to_csv(PROC / f"layer_de_{lay.replace('/', '')}.csv", index=False)
    allres.append(res)
    nsig = ((res.p < 0.01) & res.concordant4 & (res.log2FC.abs() > 0.5))
    print(f"{lay}: genes tested {len(res)}, p<0.01&concordant&|log2FC|>0.5 = {nsig.sum()} (up {(nsig & (res.log2FC > 0)).sum()}, down {(nsig & (res.log2FC < 0)).sum()}), FDR<0.1: {(res.fdr < 0.1).sum()}")
pd.concat(allres).to_csv(PROC / "layer_de_all.csv.gz", index=False, compression="gzip")
print(pd.read_csv(PROC / "pseudobulk_summary.csv").pivot(index="sample", columns="layer", values="n_spots"))
