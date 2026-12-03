"""Figures: layer maps/marker validation, volcano per layer, curated-panel heatmap,
cortical column schematic (main), spatial maps of selected genes."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib import font_manager as fm
from matplotlib.colors import TwoSlopeNorm

from common import *

BODY, LEGEND = "Pretendard Variable", "Times New Roman"
plt.rcParams.update({"font.family": BODY, "axes.unicode_minus": False, "svg.fonttype": "none",
                     "axes.spines.top": False, "axes.spines.right": False})
LAYERS = ["L1", "L2/3", "L4", "L5", "L6"]
LCOL = {"L1": "#4C78A8", "L2/3": "#F58518", "L4": "#54A24B", "L5": "#E45756", "L6": "#B279A2"}
ctrl_c, ptx_c = "#3B6FB6", "#D1495B"

sl = pd.read_csv(PROC / "spot_layers.csv")
de = pd.read_csv(PROC / "layer_de_all.csv.gz")
pbs = pd.read_csv(PROC / "pseudobulk_summary.csv")
de_clean = de[~de.tech_flag]


def leg_font(size=9):
    # Times New Roman for Latin/digits (academic legend standard); Hangul falls back to Pretendard
    return fm.FontProperties(family=[LEGEND, BODY], size=size)


# ---------------------------------------------------------------- Fig 1: layer maps + marker validation
MARK = ["Ndnf", "Reln", "Lamp5", "Cux2", "Satb2", "Calb1", "Rasgrf2", "Rorb", "Bcl11b", "Fezf2", "Crym", "Pcp4", "Foxp2", "Tle4", "Nr4a2", "Ntsr1"]
fig = plt.figure(figsize=(20, 11))
gs = fig.add_gridspec(2, 4, height_ratios=[1.15, 1], hspace=0.22, wspace=0.05)
cache = {}
for k, (gsm, lib, grp) in enumerate(SAMPLES):
    X, g, pos, sf, img = load_sample(gsm, lib)
    cache[lib] = (X, g)
    s = sf["tissue_hires_scalef"]
    d = sl[sl["sample"] == lib].reset_index(drop=True)
    ax = fig.add_subplot(gs[0, k])
    ax.imshow(img, alpha=0.45)
    ax.scatter(d.px_col * s, d.px_row * s, c="#d0d0d0", s=4)
    c = d[d.cortex]
    ax.scatter(c.px_col * s, c.px_row * s, c=[LCOL[l] for l in c.layer], s=12)
    ax.set_title(f"{lib}  ({grp})", fontsize=15, color=ctrl_c if grp == "Ctrl" else ptx_c, weight="bold")
    ax.axis("off")
    # crop to tissue
    xs, ys = d.px_col * s, d.px_row * s
    ax.set_xlim(xs.min() - 30, xs.max() + 30); ax.set_ylim(ys.max() + 30, ys.min() - 30)
handles = [plt.Line2D([], [], marker="o", ls="", color=v, label=k, markersize=9) for k, v in LCOL.items()]
fig.legend(handles=handles, loc="upper right", ncol=5, prop=leg_font(13), frameon=False, bbox_to_anchor=(0.99, 1.0))

# marker heatmap (pooled spots; mean logCPM, z-scored per gene across layers)
rows = []
for gsm, lib, grp in SAMPLES:
    X, g = cache[lib]
    gi = {n: j for j, n in enumerate(g.gene)}
    d = sl[sl["sample"] == lib].reset_index(drop=True)
    tot = np.asarray(X.sum(1)).ravel()
    for lay in LAYERS:
        idx = np.where((d.cortex & (d.layer == lay)).values)[0]
        r = {"sample": lib, "layer": lay}
        for m in MARK:
            r[m] = np.log1p(np.asarray(X[idx][:, gi[m]].todense()).ravel() / tot[idx] * 1e4).mean()
        rows.append(r)
mh = pd.DataFrame(rows).groupby("layer")[MARK].mean().loc[LAYERS]
z = (mh - mh.mean()) / mh.std()
ax = fig.add_subplot(gs[1, :])
im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
ax.set_xticks(range(len(MARK))); ax.set_xticklabels(MARK, rotation=45, ha="right", fontsize=12, style="italic")
ax.set_yticks(range(len(LAYERS))); ax.set_yticklabels(LAYERS, fontsize=13)
for t, l in zip(ax.get_yticklabels(), LAYERS): t.set_color(LCOL[l]); t.set_weight("bold")
ax.set_title("층 정의 검증: 층 특이 마커 유전자 발현 (4개 절편 평균, 유전자별 z-score)", fontsize=14, loc="left")
cb = fig.colorbar(im, ax=ax, fraction=0.012, pad=0.01); cb.set_label("z-score", fontproperties=leg_font(11))
for s_ in ax.spines.values(): s_.set_visible(False)
fig.suptitle("Fig. 1  Visium 절편의 신피질 층 주석 (정규화 깊이 기반)", fontsize=18, weight="bold", x=0.01, ha="left", y=0.99)
fig.savefig(FIG / "fig1_layer_annotation.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- Fig 2: volcano per layer
fig, axes = plt.subplots(1, 5, figsize=(26, 5.6), sharey=False)
for ax, lay in zip(axes, LAYERS):
    r = de[de.layer == lay]
    sig = (r.p < 0.01) & r.concordant4 & (r.log2FC.abs() > 0.5)
    ax.scatter(r.log2FC, -np.log10(r.p), s=5, c="#c8c8c8", rasterized=True)
    up, dn = sig & (r.log2FC > 0), sig & (r.log2FC < 0)
    ax.scatter(r.log2FC[up], -np.log10(r.p[up]), s=10, c=ptx_c, rasterized=True)
    ax.scatter(r.log2FC[dn], -np.log10(r.p[dn]), s=10, c=ctrl_c, rasterized=True)
    show = r[sig & ~r.tech_flag].assign(sc=lambda x: x.t_mod.abs()).sort_values("sc", ascending=False).head(9)
    for _, q in show.iterrows():
        ax.annotate(q.gene, (q.log2FC, -np.log10(q.p)), fontsize=9, style="italic", xytext=(3, 3), textcoords="offset points")
    ax.axvline(0, c="k", lw=0.5); ax.axvline(0.5, c="gray", lw=0.4, ls="--"); ax.axvline(-0.5, c="gray", lw=0.4, ls="--")
    ax.axhline(2, c="gray", lw=0.4, ls="--")
    ax.set_title(f"{lay}   ↑{up.sum()}  ↓{dn.sum()}", fontsize=15, color=LCOL[lay], weight="bold")
    ax.set_xlabel("log2FC (PTX / Ctrl)"); ax.set_xlim(-3.2, 3.2)
axes[0].set_ylabel("−log10 p (moderated t)")
fig.suptitle("Fig. 2  층별 PTX vs Ctrl 차등발현 (pseudobulk, n = 2 vs 2; 탐색적)", fontsize=17, weight="bold", x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(FIG / "fig2_volcano_by_layer.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- Fig 3: curated panel heatmap
PANELS = {
    "신경 활성 / IEG": ["Fos", "Fosb", "Jun", "Junb", "Egr1", "Egr2", "Egr4", "Arc", "Npas4", "Nr4a1", "Bdnf"],
    "시냅스 / 흥분성": ["Slc17a7", "Camk2a", "Camk2d", "Grin2b", "Gria1", "Nptxr", "Ddn", "Dlg4", "Syt1"],
    "GABA 계열": ["Gad1", "Gad2", "Slc6a1", "Gabra1", "Gabrb2", "Pvalb", "Sst", "Vip"],
    "이온채널 / 흥분성 조절": ["Scn1a", "Scn2a", "Kcnq2", "Kcnq3", "Hcn1", "Kcnn2"],
    "축삭 / 세포골격": ["Tubb3", "Map2", "Stmn2", "Mapt", "Nefl", "Nefm"],
    "신경아교 / 염증": ["Gfap", "Aif1", "Cd68", "C1qa", "Tnf", "Il1b", "Ccl2", "Lcn2", "P2ry12", "Tmem119"],
    "수초 / 희소돌기아교": ["Mbp", "Plp1", "Mag", "Mog", "Mobp"],
    "노화 / 스트레스": ["Cdkn2a", "Cdkn1a", "Trp53", "Atf3", "Gdf15", "Hmox1", "Sod2"],
}
glist, gcat = [], []
for k, v in PANELS.items():
    for g_ in v:
        if g_ in set(de.gene):
            glist.append(g_); gcat.append(k)
lfc = de.pivot(index="gene", columns="layer", values="log2FC").reindex(index=glist, columns=LAYERS)
pv = de.pivot(index="gene", columns="layer", values="p").reindex(index=glist, columns=LAYERS)
cn = de.pivot(index="gene", columns="layer", values="concordant4").reindex(index=glist, columns=LAYERS)
fig = plt.figure(figsize=(9.6, 0.27 * len(glist) + 2.6))
H = 0.27 * len(glist)
TT = H + 2.6
ax = fig.add_axes([0.13, 1.7 / TT, 0.46, H / TT])
cax = fig.add_axes([0.13, 0.95 / TT, 0.46, 0.2 / TT])
im = ax.imshow(lfc.values, cmap="RdBu_r", norm=TwoSlopeNorm(0, -1.2, 1.2), aspect="auto")
ax.set_xticks(range(5)); ax.set_xticklabels(LAYERS, fontsize=13)
for t, l in zip(ax.get_xticklabels(), LAYERS): t.set_color(LCOL[l]); t.set_weight("bold")
ax.xaxis.tick_top()
ax.set_yticks(range(len(glist))); ax.set_yticklabels(glist, fontsize=11, style="italic")
for i in range(len(glist)):
    for j in range(5):
        v = lfc.values[i, j]
        if np.isnan(v):
            ax.text(j, i, "n.d.", ha="center", va="center", fontsize=7, color="#888")
            continue
        mark = ("●" if (cn.values[i, j] and pv.values[i, j] < 0.05) else ("○" if cn.values[i, j] else ""))
        ax.text(j, i, mark, ha="center", va="center", fontsize=8, color="k")
prev = None
for i, c in enumerate(gcat):
    if c != prev:
        ax.axhline(i - 0.5, c="k", lw=1.0)
        ax.text(5.65, i - 0.35, c, fontsize=10, va="top", weight="bold", color="#333")
        prev = c
cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("log2FC (PTX / Ctrl)", fontproperties=leg_font(11))
fig.text(0.02, 0.12 / TT, "● 4개 절편쌍 모두 같은 방향 & p < 0.05    ○ 방향만 일치    n.d. 검출 기준 미달", fontproperties=leg_font(10))
fig.suptitle("Fig. 3  CIPN/신경병증성 통증 연관 유전자 패널의 층별 변화", fontsize=15, weight="bold", x=0.02, ha="left", y=0.995)
for s_ in ax.spines.values(): s_.set_visible(False)
fig.savefig(FIG / "fig3_panel_heatmap.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- Fig 4: cortical column schematic
fig, ax = plt.subplots(figsize=(17, 12))
ax.set_xlim(0, 100); ax.set_ylim(0, 112); ax.axis("off")
# schematic block heights (not to scale: thin layers enlarged so gene labels fit)
HV = {"L1": 15, "L2/3": 17, "L4": 17, "L5": 19, "L6": 19}
tops = {}
acc = 94.0
for lay in LAYERS:
    tops[lay] = (acc, acc - HV[lay]); acc -= HV[lay]
colx0, colx1 = 40, 58
for i, lay in enumerate(LAYERS):
    y1, y0 = tops[lay]
    ax.add_patch(Rectangle((colx0, y0), colx1 - colx0, y1 - y0, fc=LCOL[lay], ec="white", lw=2, alpha=0.9))
    ax.text((colx0 + colx1) / 2, (y0 + y1) / 2, lay, ha="center", va="center", fontsize=20, weight="bold", color="white")
    sub = de_clean[(de_clean.layer == lay) & de_clean.concordant4 & (de_clean.mean_cpm >= 20)]
    upg = sub[sub.log2FC > 0].sort_values("t_mod", ascending=False).head(5)
    dng = sub[sub.log2FC < 0].sort_values("t_mod").head(5)
    ymid = (y0 + y1) / 2
    n_sig = ((de[de.layer == lay].p < 0.01) & de[de.layer == lay].concordant4 & (de[de.layer == lay].log2FC.abs() > 0.5))
    # right: up genes
    ax.text(62, y1 - 0.6, f"PTX ↑  (n={int((n_sig & (de[de.layer == lay].log2FC > 0)).sum())})", fontsize=11, color=ptx_c, weight="bold", va="top")
    for k, (_, q) in enumerate(upg.iterrows()):
        yy = y1 - 4.0 - k * (y1 - y0 - 5.0) / 5
        ax.add_patch(Rectangle((62, yy - 0.7), 12 * min(q.log2FC, 2.0) / 2.0 + 0.3, 1.4, fc=ptx_c, alpha=0.85))
        ax.text(62 + 12 * min(q.log2FC, 2.0) / 2.0 + 1.0, yy, f"{q.gene}  {q.log2FC:+.2f}", fontsize=10.5, va="center", style="italic")
    # left: down genes
    ax.text(38, y1 - 0.6, f"PTX ↓  (n={int((n_sig & (de[de.layer == lay].log2FC < 0)).sum())})", fontsize=11, color=ctrl_c, weight="bold", va="top", ha="right")
    for k, (_, q) in enumerate(dng.iterrows()):
        yy = y1 - 4.0 - k * (y1 - y0 - 5.0) / 5
        w = 12 * min(abs(q.log2FC), 2.0) / 2.0 + 0.3
        ax.add_patch(Rectangle((38 - w, yy - 0.7), w, 1.4, fc=ctrl_c, alpha=0.85))
        ax.text(38 - w - 1.0, yy, f"{q.gene}  {q.log2FC:+.2f}", fontsize=10.5, va="center", ha="right", style="italic")
# pia / WM
ax.text(49, 99.5, "Pia (연막)", ha="center", fontsize=13, color="#555")
ax.annotate("", xy=(49, 94.6), xytext=(49, 98.2), arrowprops=dict(arrowstyle="-|>", color="#555"))
ax.text(49, 1.8, "White matter (백질)", ha="center", fontsize=13, color="#555")
ax.add_patch(Rectangle((colx0, 4.2), colx1 - colx0, 2.4, fc="#dddddd", ec="none"))
ax.text(1, 111, "Fig. 4  Paclitaxel 처치에 의한 마우스 신피질 층별 발현 차이 (모식도)", fontsize=19, weight="bold", va="top")
ax.text(1, 106.6, "GSE325554 · Visium · 6개월 후 · Ctrl n=2, PTX n=2 · 층별 상위 5개 유전자 (4개 절편쌍 방향 일치, 혈액/맥락얼기/미지 유전자 제외)", fontsize=11.5, va="top", color="#444")
ax.text(1, -1.5, "막대 길이 = |log2FC| (최대 2에서 절단).  탐색적 분석이며 FDR<0.1을 만족하는 유전자는 층당 0–3개에 불과함.", fontproperties=leg_font(11), color="#444")
fig.savefig(FIG / "fig4_cortical_column_schematic.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- Fig 5: spatial maps of selected genes
SEL = ["Npas4", "Fos", "Nptxr", "Mag"]
fig, axes = plt.subplots(len(SEL), 4, figsize=(16, 4 * len(SEL)))
for r_, gn in enumerate(SEL):
    vmax = 0
    vals = {}
    for gsm, lib, grp in SAMPLES:
        X, g = cache[lib]
        gi = {n: j for j, n in enumerate(g.gene)}
        tot = np.asarray(X.sum(1)).ravel()
        vals[lib] = np.log1p(np.asarray(X[:, gi[gn]].todense()).ravel() / tot * 1e4)
        vmax = max(vmax, np.percentile(vals[lib], 99))
    for c_, (gsm, lib, grp) in enumerate(SAMPLES):
        ax = axes[r_, c_]
        _, _, pos, sf, img = load_sample(gsm, lib)
        s = sf["tissue_hires_scalef"]
        ax.imshow(img, alpha=0.25)
        ax.scatter(pos.px_col * s, pos.px_row * s, c=vals[lib], s=9, cmap="magma", vmin=0, vmax=vmax, rasterized=True)
        xs, ys = pos.px_col * s, pos.px_row * s
        ax.set_xlim(xs.min() - 20, xs.max() + 20); ax.set_ylim(ys.max() + 20, ys.min() - 20)
        ax.set_title(f"{gn}  –  {lib}", fontsize=13, style="italic", color=ctrl_c if grp == "Ctrl" else ptx_c)
        ax.axis("off")
fig.suptitle("Fig. 5  선택 유전자의 공간 발현 (log-normalized, 유전자별 동일 스케일)", fontsize=17, weight="bold", x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(FIG / "fig5_spatial_selected_genes.png", dpi=110, bbox_inches="tight"); plt.close(fig)
print("figures done")
