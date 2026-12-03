"""Fig. 6: anatomical overlay — cortical layers drawn on a real coronal H&E hemisphere (PTX2 section),
a magnified cortical column schematic (cell types / markers) and per-layer PTX effect chips."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch, Circle, ConnectionPatch
from matplotlib.colors import TwoSlopeNorm
from scipy.spatial import cKDTree
from scipy import ndimage

from common import *

BODY, LEGEND = "Pretendard Variable", "Times New Roman"
plt.rcParams.update({"font.family": BODY, "axes.unicode_minus": False})
LAYERS = ["L1", "L2/3", "L4", "L5", "L6"]
LCOL = {"L1": "#4C78A8", "L2/3": "#F58518", "L4": "#54A24B", "L5": "#E45756", "L6": "#B279A2"}
EDGES = {"L1": (0, .10), "L2/3": (.10, .30), "L4": (.30, .45), "L5": (.45, .72), "L6": (.72, 1.0)}
SHOW = "PTX2"  # cleanest coronal hemisphere
leg = lambda size=10: fm.FontProperties(family=[LEGEND, BODY], size=size)

gsm = dict((l, g) for g, l, _ in SAMPLES)[SHOW]
X, g, pos, sf, img = load_sample(gsm, SHOW)
s = sf["tissue_hires_scalef"]
sl = pd.read_csv(PROC / "spot_layers.csv")
d = sl[sl["sample"] == SHOW].reset_index(drop=True)
xy = np.c_[d.px_col.values, d.px_row.values] * s
pitch = np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])  # hires px (~100 um)
um_per_px = 100.0 / pitch

# ---------------- structure classification (non-cortical spots)
gi = {n: j for j, n in enumerate(g.gene)}
tot = np.asarray(X.sum(1)).ravel()
tree = cKDTree(xy)
nb = tree.query_ball_point(xy, r=pitch * 1.15)


def smooth(v):
    return np.array([0.5 * v[i] + 0.5 * np.mean(v[[j for j in nb[i] if j != i]] if len(nb[i]) > 1 else v[i]) for i in range(len(v))])


ln = lambda n: np.log1p(np.asarray(X[:, gi[n]].todense()).ravel() / tot * 1e4)
mbp = smooth(ln("Mbp")); plp = smooth(ln("Plp1")); exc = d.slc17a7_s.values; hip = d.hpca_s.values
cortex = d.cortex.values
noncort = ~cortex
t_l6 = cKDTree(xy[cortex & (d.layer == "L6").values])
near_l6 = t_l6.query(xy)[0] / pitch <= 2.6
wm_score = (plp - plp[noncort].mean()) / plp[noncort].std() + (mbp - mbp[noncort].mean()) / mbp[noncort].std()
hippo = noncort & (hip >= 2.6) & (exc >= 1.6)
wm = noncort & ~hippo & near_l6 & (exc < 1.2) & (wm_score > np.percentile(wm_score[noncort], 55))
sub = noncort & ~hippo & ~wm
# keep only the biggest connected blob per class (grid via pixel raster)
def largest(mask):
    pts = xy[mask]
    if len(pts) == 0: return mask
    t = cKDTree(pts); pairs = t.query_pairs(pitch * 1.15)
    import scipy.sparse as sp, scipy.sparse.csgraph as cg
    n = len(pts)
    A = sp.coo_matrix((np.ones(len(pairs)), tuple(np.array(list(pairs)).T)) if pairs else ([], ([], [])), shape=(n, n))
    k, lab = cg.connected_components(A, directed=False)
    big = np.argmax(np.bincount(lab))
    out = np.zeros(len(mask), bool); out[np.where(mask)[0][lab == big]] = True
    return out
hippo, wm = largest(hippo), largest(wm)
print("spots: cortex", cortex.sum(), "hippocampus", hippo.sum(), "WM", wm.sum(), "subcortical", sub.sum())

# ---------------- figure
fig = plt.figure(figsize=(18, 9.6))
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.04)
axA = fig.add_subplot(gs[0])
axA.imshow(img)
xmin, xmax = xy[:, 0].min() - 70, xy[:, 0].max() + 70
ymin, ymax = xy[:, 1].min() - 70, xy[:, 1].max() + 70
axA.set_xlim(xmin, xmax); axA.set_ylim(ymax, ymin); axA.axis("off")
fig.canvas.draw()
p0 = axA.transData.transform((0, 0)); p1 = axA.transData.transform((pitch, 0))
pts = abs(p1[0] - p0[0]) * 72 / fig.dpi
ssize = (pts * 1.18) ** 2
for lay in LAYERS:
    m = cortex & (d.layer == lay).values
    axA.scatter(xy[m, 0], xy[m, 1], s=ssize, marker="h", c=LCOL[lay], alpha=0.62, linewidths=0, zorder=3)
axA.scatter(xy[hippo, 0], xy[hippo, 1], s=ssize, marker="h", c="#2CA6A4", alpha=0.28, linewidths=0, zorder=2)
axA.scatter(xy[wm, 0], xy[wm, 1], s=ssize, marker="h", c="#9AA0A6", alpha=0.35, linewidths=0, zorder=2)

# anatomical labels with leader lines
def cen(mask):
    return xy[mask].mean(0)
def label(txt, target, text_xy, color="#222", size=13):
    axA.annotate(txt, xy=target, xytext=text_xy, fontsize=size, color=color, weight="bold", ha="center", va="center",
                 arrowprops=dict(arrowstyle="-", color=color, lw=1.4, shrinkA=2, shrinkB=2),
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=color, lw=1.0, alpha=0.9), zorder=10)
cx, cy = cen(cortex & (d.layer == "L4").values)
top_idx = np.argmin(xy[cortex, 1]); topxy = xy[cortex][top_idx]
label("신피질\n(Neocortex)", tuple(topxy + np.array([-40, 10])), (xmin + 0.26 * (xmax - xmin), ymin + 0.075 * (ymax - ymin)), "#B03A2E")
if hippo.sum() > 5:
    label("해마\n(Hippocampus)", tuple(cen(hippo)), (cen(hippo)[0] - 0.20 * (xmax - xmin), cen(hippo)[1] - 0.02 * (ymax - ymin)), "#1B7F7D")
# white matter: point just inside the deepest layer (L6) at the cortical apex
l6 = np.where(cortex & (d.layer == "L6").values)[0]
apex = l6[np.argmin(xy[l6, 1])]
inward = cen(sub) - xy[apex]; inward /= np.linalg.norm(inward)
label("백질\n(White matter)", tuple(xy[apex] + inward * pitch * 1.9), (xmin + 0.50 * (xmax - xmin), ymin + 0.33 * (ymax - ymin)), "#555")
label("피질하 회색질\n(Subcortical gray)", tuple(cen(sub)), (xmin + 0.58 * (xmax - xmin), ymax - 0.06 * (ymax - ymin)), "#333")

# pia arrow (outermost cortical spot, outward)
ci = np.where(cortex & (d.layer == "L1").values)[0]
cen_all = xy.mean(0)
k = ci[np.argsort(np.linalg.norm(xy[ci] - cen_all, axis=1))[-1]]
vec = (xy[k] - cen_all); vec /= np.linalg.norm(vec)
axA.annotate("Pia (연막)", xy=tuple(xy[k] + vec * 6), xytext=tuple(xy[k] + vec * 120), fontsize=12, weight="bold", ha="center", va="center",
             arrowprops=dict(arrowstyle="-|>", color="#333", lw=1.6), color="#333", zorder=10)

# magnified-region box (cortical patch at top-center of the hemisphere)
ang_pts = xy[cortex]
sel = ang_pts[(ang_pts[:, 1] < np.percentile(ang_pts[:, 1], 12))]
bx, by = np.median(sel[:, 0]), np.median(sel[:, 1])
box_w = 190
axA.add_patch(Rectangle((bx - box_w / 2, by - 15), box_w, 230, fill=False, ec="k", lw=2.0, ls="--", zorder=11))
# scale bar 1 mm
sb = 1000 / um_per_px
x0, y0 = xmax - 90 - sb, ymax - 40
axA.plot([x0, x0 + sb], [y0, y0], c="k", lw=5, solid_capstyle="butt", zorder=12)
axA.text(x0 + sb / 2, y0 - 16, "1 mm", ha="center", fontsize=12, weight="bold", zorder=12)
# legend
handles = [plt.Line2D([], [], marker="h", ls="", color=LCOL[l], markersize=13, alpha=.8, label=l) for l in LAYERS]
axA.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1.0), prop=leg(13), frameon=True, ncol=1, title="Cortical layer",
           title_fontproperties=leg(13))
axA.set_title(f"A. 마우스 관상절(coronal) 반구 H&E 위의 피질 layer ({SHOW}, 100 µm 스팟 단위)", fontsize=15, loc="left", weight="bold")

# ---------------- B: schematic column
axB = fig.add_subplot(gs[1])
axB.set_xlim(0, 100); axB.set_ylim(103, -11); axB.axis("off")
H = 90.0
colx0, colx1 = 6, 30
CELL = {
    "L1": ("분자층 (Molecular)", "수상돌기 말단 · 억제성 뉴런", "Ndnf, Reln, Lamp5"),
    "L2/3": ("외과립/외피라미드층", "소형 피라미드 · 피질-피질 연결", "Cux2, Calb1, Rasgrf2, Satb2"),
    "L4": ("내과립층 (Granular)", "시상 입력 수용 과립 뉴런", "Rorb"),
    "L5": ("내피라미드층", "대형 피라미드 · 피질하 투사", "Bcl11b, Fezf2, Crym, Pcp4"),
    "L6": ("다형층 (Polymorphic)", "피질-시상 투사 (L6b: Nr4a2)", "Foxp2, Ntsr1, Tle4"),
}
t4 = pd.read_csv(PROC / "summary" / "T4_panel_summary.csv")
CH = [("IEG\n신경활성", "IEG / neuronal activity"), ("시냅스", "Synaptic / excitatory"), ("OXPHOS", "OXPHOS"), ("수초", "Oligodendrocyte / myelin")]
norm = TwoSlopeNorm(0, -0.8, 0.8)
chipx = [60 + 9.2 * i for i in range(len(CH))]
for i, (lab, key) in enumerate(CH):
    axB.text(chipx[i] + 3.6, -3.2, lab, ha="center", va="center", fontsize=10.5, weight="bold")
axB.text(chipx[0] - 3.5, -7.6, "PTX / Ctrl 패널 중앙값 log2FC (탐색적)", fontsize=10.5, ha="left", va="center", color="#444")
centers = {}
for lay in LAYERS:
    lo, hi = EDGES[lay]
    y0, y1 = lo * H, hi * H
    centers[lay] = (y0 + y1) / 2
    axB.add_patch(Rectangle((colx0, y0), colx1 - colx0, y1 - y0, fc=LCOL[lay], ec="white", lw=2.5, alpha=0.88))
    axB.text(colx1 - 1.2, (y0 + y1) / 2, lay, ha="right", va="center", fontsize=17, weight="bold", color="white", zorder=5)
    nm, desc, mk = CELL[lay]
    axB.text(33.5, (y0 + y1) / 2 - 1.3, nm, fontsize=11.5, weight="bold", va="center", color="#222")
    axB.text(33.5, (y0 + y1) / 2 + 2.1, desc, fontsize=9.6, va="center", color="#333")
    axB.text(33.5, (y0 + y1) / 2 + 5.0, mk, fontsize=9.6, va="center", style="italic", color="#666") if (y1 - y0) > 9 else None
    for i, (_, key) in enumerate(CH):
        r = t4[(t4.panel == key) & (t4.layer == lay)]
        v = float(r.median_log2FC.iloc[0]) if len(r) else np.nan
        col = plt.cm.RdBu_r(norm(v)) if not np.isnan(v) else "#eee"
        axB.add_patch(Rectangle((chipx[i], y0 + 0.6), 7.2, max(y1 - y0 - 1.2, 1.5), fc=col, ec="white", lw=1.5))
        axB.text(chipx[i] + 3.6, (y0 + y1) / 2, f"{v:+.2f}", ha="center", va="center", fontsize=9.5,
                 color="white" if abs(v) > 0.45 else "#222", weight="bold")
# pia / WM
axB.add_patch(Rectangle((colx0, H + 0.8), colx1 - colx0, 3.2, fc="#d5d5d5", ec="none"))
axB.text((colx0 + colx1) / 2, H + 6.6, "White matter", ha="center", fontsize=11, color="#444")
axB.add_patch(Rectangle((colx0, -1.4), colx1 - colx0, 1.1, fc="#444", ec="none"))
axB.text((colx0 + colx1) / 2, -4.0, "Pia (연막)", ha="center", fontsize=11, color="#444")
# neuron icons (inside column, left half)
ix = colx0 + 4.5
def pyr(y, size, apical_to, x=ix, color="white"):
    axB.add_patch(Polygon([[x - size, y + size * 0.9], [x + size, y + size * 0.9], [x, y - size * 0.9]], closed=True, fc=color, ec="#222", lw=1.0, zorder=6))
    axB.plot([x, x], [y - size * 0.9, apical_to], c="#222", lw=1.1, zorder=6)
    axB.plot([x, x], [y + size * 0.9, y + size * 0.9 + 4.0], c="#222", lw=0.9, zorder=6)  # axon
pyr(centers["L2/3"] + 1, 1.1, EDGES["L1"][0] * H + 1.5, x=ix + 1.5)
pyr(centers["L5"] - 1, 1.9, EDGES["L1"][0] * H + 1.5, x=ix + 5.0)
pyr(centers["L6"], 1.3, EDGES["L4"][0] * H + 2.0, x=ix + 9.0)
axB.add_patch(Circle((ix + 3, centers["L4"]), 1.1, fc="white", ec="#222", lw=1.0, zorder=6))
axB.add_patch(Circle((ix + 12, centers["L1"]), 0.9, fc="white", ec="#222", lw=1.0, zorder=6))
# scale
axB.annotate("", xy=(colx0 - 2.2, 0), xytext=(colx0 - 2.2, H), arrowprops=dict(arrowstyle="<|-|>", color="#555", lw=1.2))
axB.text(colx0 - 3.2, H / 2, "정규화 깊이 0 → 1", rotation=90, ha="right", va="center", fontsize=10.5, color="#555")
# colorbar chips
cax = fig.add_axes([0.655, 0.10, 0.17, 0.016])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="RdBu_r"), cax=cax, orientation="horizontal")
cb.set_label("median log2FC (PTX / Ctrl)", fontproperties=leg(10.5)); cb.ax.tick_params(labelsize=9)
axB.set_title("B. 피질 column 모식도: 층별 세포 유형 · 마커 · PTX 변화", fontsize=15, loc="left", weight="bold")

# connection lines A-box -> B column
conA = ConnectionPatch(xyA=(bx + box_w / 2, by - 15), coordsA=axA.transData, xyB=(colx0, 0), coordsB=axB.transData, color="k", lw=1.0, ls="--")
conB = ConnectionPatch(xyA=(bx + box_w / 2, by + 215), coordsA=axA.transData, xyB=(colx0, H), coordsB=axB.transData, color="k", lw=1.0, ls="--")
fig.add_artist(conA); fig.add_artist(conB)

fig.suptitle("Fig. 6  해부학 위에 올린 신피질 layer 구조 (GSE325554, 마우스 관상절)", fontsize=19, weight="bold", x=0.01, ha="left", y=0.995)
fig.text(0.01, 0.015, "층 경계는 pia→백질 정규화 깊이(L1 0–0.10, L2/3 0.10–0.30, L4 0.30–0.45, L5 0.45–0.72, L6 0.72–1.0)로 추정한 값이며, 조직학적 주석이 아닙니다. "
         "패널 B의 세포 유형·마커는 일반적인 피질 해부학 지식에 기반한 모식도입니다.", fontproperties=leg(11), color="#444")
fig.savefig(FIG / "fig6_anatomy_layer_overlay.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("saved fig6")
