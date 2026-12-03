"""Summary statistics used in the README Methods/Results (all tables -> data/processed/summary/*.csv)."""
import numpy as np, pandas as pd

from common import *

OUT = PROC / "summary"
OUT.mkdir(exist_ok=True)
LAYERS = ["L1", "L2/3", "L4", "L5", "L6"]
sl = pd.read_csv(PROC / "spot_layers.csv")
de = pd.read_csv(PROC / "layer_de_all.csv.gz")
pbs = pd.read_csv(PROC / "pseudobulk_summary.csv")
pbc = pd.read_csv(PROC / "pseudobulk_counts.csv.gz", index_col=0)

# ---- T1: sample-level QC
rows = []
for gsm, lib, grp in SAMPLES:
    X, g, pos, sf, img = load_sample(gsm, lib)
    umi = np.asarray(X.sum(1)).ravel()
    ngene = np.asarray((X > 0).sum(1)).ravel()
    d = sl[sl["sample"] == lib]
    rows.append({"sample": lib, "group": grp, "gsm": gsm, "spots_in_tissue": X.shape[0],
                 "median_umi_per_spot": float(np.median(umi)), "median_genes_per_spot": float(np.median(ngene)),
                 "cortical_spots": int(d.cortex.sum()), "cortical_fraction": round(float(d.cortex.mean()), 3),
                 "median_depth_thickness_pitch": float(d[d.cortex].thickness.median())})
t1 = pd.DataFrame(rows); t1.to_csv(OUT / "T1_sample_qc.csv", index=False); print(t1.to_string(index=False))

# ---- T2: spots / UMI per sample x layer
t2s = pbs.pivot(index="sample", columns="layer", values="n_spots")[LAYERS]
t2u = pbs.pivot(index="sample", columns="layer", values="umi")[LAYERS]
t2s.to_csv(OUT / "T2_spots_per_layer.csv"); t2u.to_csv(OUT / "T2_umi_per_layer.csv")
print(t2s); print((t2u / 1e6).round(2))

# ---- T3: DE summary per layer
rows = []
for lay in LAYERS:
    r = de[de.layer == lay]
    sig = (r.p < 0.01) & r.concordant4 & (r.log2FC.abs() > 0.5)
    sig_c = sig & ~r.tech_flag
    rows.append({"layer": lay, "genes_tested": len(r), "concordant4": int(r.concordant4.sum()),
                 "sig_up": int((sig & (r.log2FC > 0)).sum()), "sig_down": int((sig & (r.log2FC < 0)).sum()),
                 "sig_up_clean": int((sig_c & (r.log2FC > 0)).sum()), "sig_down_clean": int((sig_c & (r.log2FC < 0)).sum()),
                 "fdr<0.1": int((r.fdr < 0.1).sum()), "fdr<0.1_genes": ",".join(r[r.fdr < 0.1].gene)})
t3 = pd.DataFrame(rows); t3.to_csv(OUT / "T3_de_summary.csv", index=False); print(t3.to_string(index=False))

# ---- T4: panel-level summary
PANELS = {
    "IEG / neuronal activity": ["Fos", "Fosb", "Jun", "Junb", "Egr1", "Egr2", "Egr4", "Arc", "Npas4", "Nr4a1", "Bdnf"],
    "Synaptic / excitatory": ["Slc17a7", "Camk2a", "Camk2d", "Grin2b", "Gria1", "Nptxr", "Ddn", "Dlg4", "Syt1", "Syngap1", "Nrxn2", "Olfm1"],
    "GABAergic": ["Gad1", "Gad2", "Slc6a1", "Gabra1", "Gabrb2", "Pvalb", "Sst", "Vip"],
    "OXPHOS": ["Ndufa4", "Ndufa6", "Uqcrh", "Uqcc2", "Chchd10", "Slc25a5", "Cox6a2"],
    "Glia / inflammation": ["Gfap", "Aif1", "Cd68", "C1qa", "Tnf", "Il1b", "Ccl2", "Lcn2", "P2ry12", "Tmem119"],
    "Oligodendrocyte / myelin": ["Mbp", "Plp1", "Mag", "Mog", "Mobp"],
    "Senescence / stress": ["Cdkn2a", "Cdkn1a", "Trp53", "Atf3", "Gdf15", "Hmox1", "Sod2"],
}
rows = []
for name, gl in PANELS.items():
    for lay in LAYERS:
        r = de[(de.layer == lay) & de.gene.isin(gl)]
        if len(r) == 0: continue
        rows.append({"panel": name, "layer": lay, "n_genes": len(r), "median_log2FC": round(r.log2FC.median(), 3),
                     "n_up": int((r.log2FC > 0).sum()), "n_down": int((r.log2FC < 0).sum()),
                     "n_concordant": int(r.concordant4.sum()), "genes": ",".join(r.gene)})
t4 = pd.DataFrame(rows); t4.to_csv(OUT / "T4_panel_summary.csv", index=False)
print(t4.pivot(index="panel", columns="layer", values="median_log2FC")[LAYERS].to_string())
print(t4.pivot(index="panel", columns="layer", values="n_genes")[LAYERS].to_string())

# ---- T5: across-layer concordance of log2FC (genes with mean CPM >= 20 in all layers)
w = de[de.mean_cpm >= 20].pivot(index="gene", columns="layer", values="log2FC")[LAYERS].dropna()
sp = w.corr(method="spearman").round(2); sp.to_csv(OUT / "T5_layer_log2FC_spearman.csv"); print("n genes", len(w)); print(sp)

# ---- T6: pan-layer genes (concordant, p<0.05, same sign)
c = de[(de.p < 0.05) & de.concordant4 & (~de.tech_flag) & (de.mean_cpm >= 20)]
agg = c.groupby("gene").agg(n_layers=("layer", "nunique"), mean_log2FC=("log2FC", "mean"), pos=("log2FC", lambda s: (s > 0).sum()), neg=("log2FC", lambda s: (s < 0).sum()))
agg = agg[(agg.pos == 0) | (agg.neg == 0)]
agg4 = agg[agg.n_layers >= 4].sort_values("mean_log2FC"); agg4.to_csv(OUT / "T6_pan_layer_genes.csv")
print("pan-layer (>=4 layers) genes:", len(agg4), "down", int((agg4.mean_log2FC < 0).sum()), "up", int((agg4.mean_log2FC > 0).sum()), "| all 5 layers:", int((agg.n_layers == 5).sum()))

# ---- T7: noise benchmark — within-group contrasts vs PTX-vs-Ctrl (same pseudobulk pipeline, genes mean CPM >= 2)
rows = []
for lay in LAYERS:
    cols = {s: pbc[f"{s}|{lay}"].values.astype(float) for s in ["Ctrl1", "Ctrl2", "PTX1", "PTX2"]}
    cpm = {s: v / v.sum() * 1e6 for s, v in cols.items()}
    keep = np.mean(list(cpm.values()), axis=0) >= 2
    lc = {s: np.log2(v + 2)[keep] for s, v in cpm.items()}
    cont = {"Ctrl1-Ctrl2": lc["Ctrl1"] - lc["Ctrl2"], "PTX1-PTX2": lc["PTX1"] - lc["PTX2"],
            "PTX-Ctrl (mean)": (lc["PTX1"] + lc["PTX2"]) / 2 - (lc["Ctrl1"] + lc["Ctrl2"]) / 2}
    for k, v in cont.items():
        rows.append({"layer": lay, "contrast": k, "sd_log2FC": round(float(np.std(v)), 3),
                     "frac_abs>0.5": round(float((np.abs(v) > 0.5).mean()), 4), "frac_abs>1": round(float((np.abs(v) > 1).mean()), 4)})
t7 = pd.DataFrame(rows)
# Expected SD of the PTX-vs-Ctrl mean contrast if there were NO treatment effect:
# within-group pair differences have Var = 2*sigma^2, the 2-vs-2 mean contrast has Var = sigma^2
exp = []
for lay in LAYERS:
    s = t7[t7.layer == lay].set_index("contrast").sd_log2FC
    sigma = np.sqrt((s["Ctrl1-Ctrl2"] ** 2 + s["PTX1-PTX2"] ** 2) / 4)
    exp.append({"layer": lay, "pooled_within_sigma": round(float(sigma), 3), "expected_null_sd_of_PTX-Ctrl": round(float(sigma), 3),
                "observed_sd_of_PTX-Ctrl": float(s["PTX-Ctrl (mean)"]), "ratio_obs/exp": round(float(s["PTX-Ctrl (mean)"] / sigma), 2)})
t7b = pd.DataFrame(exp)
t7.to_csv(OUT / "T7_noise_benchmark.csv", index=False); t7b.to_csv(OUT / "T7b_null_expectation.csv", index=False)
print(t7.to_string(index=False)); print(t7b.to_string(index=False))

# ---- T8: top clean genes per layer
rows = []
for lay in LAYERS:
    sub = de[(de.layer == lay) & de.concordant4 & (~de.tech_flag) & (de.mean_cpm >= 20)]
    for direction, s in [("up", sub[sub.log2FC > 0].sort_values("t_mod", ascending=False)), ("down", sub[sub.log2FC < 0].sort_values("t_mod"))]:
        for _, q in s.head(5).iterrows():
            rows.append({"layer": lay, "direction": direction, "gene": q.gene, "log2FC": round(q.log2FC, 2), "p": q.p, "fdr": q.fdr, "mean_cpm": round(q.mean_cpm, 1)})
t8 = pd.DataFrame(rows); t8.to_csv(OUT / "T8_top_genes.csv", index=False); print(t8.to_string(index=False))

# ---- T9: marker peak depth (pooled spots, 10 depth bins)
MARK = {"L1": ["Ndnf", "Reln"], "L2/3": ["Cux2", "Calb1", "Rasgrf2", "Satb2"], "L4": ["Rorb"], "L5": ["Bcl11b", "Fezf2", "Crym", "Pcp4"], "L6": ["Foxp2", "Tle4", "Ntsr1", "Nr4a2"]}
bins = np.linspace(0, 1, 11)
acc = {m: [] for v in MARK.values() for m in v}
for gsm, lib, grp in SAMPLES:
    X, g, pos, sf, img = load_sample(gsm, lib)
    gi = {n: j for j, n in enumerate(g.gene)}
    d = sl[sl["sample"] == lib].reset_index(drop=True)
    tot = np.asarray(X.sum(1)).ravel()
    for m in acc:
        v = np.log1p(np.asarray(X[:, gi[m]].todense()).ravel() / tot * 1e4)
        acc[m].append(pd.DataFrame({"depth": d.depth_norm[d.cortex].values, "v": v[d.cortex.values]}))
rows = []
for lay, ms in MARK.items():
    for m in ms:
        p = pd.concat(acc[m]); p["b"] = pd.cut(p.depth, bins, labels=False, include_lowest=True)
        y = p.groupby("b").v.mean()
        rows.append({"expected_layer": lay, "gene": m, "peak_depth": round(float((bins[int(y.idxmax())] + bins[int(y.idxmax()) + 1]) / 2), 2)})
t9 = pd.DataFrame(rows); t9.to_csv(OUT / "T9_marker_peak_depth.csv", index=False); print(t9.to_string(index=False))
