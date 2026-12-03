"""Assign neocortical layers to Visium spots (GSE325554) by normalized cortical depth.

Pipeline (per section)
 1. log-normalize (CP10k) + light spatial smoothing (self 0.5 + neighbours 0.5)
 2. cortex-like mask: smoothed Slc17a7 >= EXC_T and smoothed Hpca < HIP_T  (excludes WM/striatum/thalamus/hippocampus)
 3. pia = tissue spots that touch the *exterior* of the capture grid (flood fill; enclosed tears are ignored),
    kept only if within PIA_NEAR pitches of the cortex mask
 4. depth_norm = (D_pia + 0.5) / (D_pia + D_inner), D_inner = distance to the nearest non-cortical tissue spot
 5. layer by depth_norm bins (Allen CCFv3-like proportions); QC by marker-gene depth profiles (03_qc_layers.py)
Outputs: data/processed/spot_layers.csv
"""
import collections

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from common import *

EXC_T, HIP_T = 1.6, 2.4
PIA_NEAR = 2.5          # pitches
MAX_DEPTH_PITCH = 13.0  # drop spots deeper than this from pia (interior noise)
# layer bins on normalized depth (pia=0 .. white matter=1)
# L4 lower/upper bounds tuned to the Rorb peak (~0.35) seen in the marker-depth QC (03_qc_layers.py)
BINS = [(0.00, 0.10, "L1"), (0.10, 0.30, "L2/3"), (0.30, 0.45, "L4"), (0.45, 0.72, "L5"), (0.72, 1.01, "L6")]


def all_positions(gsm, lib):
    pos = pd.read_csv(
        RAW / f"{gsm}_{lib}_tissue_positions_list.csv.gz",
        header=None, compression="gzip",
        names=["barcode", "in_tissue", "array_row", "array_col", "px_row", "px_col"],
    )
    return pos


def exterior_mask(pos_all):
    """Return set of (row, col) grid cells (all 4992 spots) reachable from outside without crossing tissue."""
    tissue = {(r, c) for r, c, t in zip(pos_all.array_row, pos_all.array_col, pos_all.in_tissue) if t == 1}
    cells = {(r, c) for r, c in zip(pos_all.array_row, pos_all.array_col)}
    nbrs = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]
    rmin, rmax = pos_all.array_row.min(), pos_all.array_row.max()
    cmin, cmax = pos_all.array_col.min(), pos_all.array_col.max()
    start = [c for c in cells if c not in tissue and (c[0] in (rmin, rmax) or c[1] in (cmin, cmin + 1, cmax, cmax - 1))]
    seen = set(start)
    dq = collections.deque(start)
    while dq:
        r, c = dq.popleft()
        for dr, dc in nbrs:
            n = (r + dr, c + dc)
            if n in cells and n not in tissue and n not in seen:
                seen.add(n); dq.append(n)
    return seen, nbrs


def layer_of(d):
    for lo, hi, name in BINS:
        if lo <= d < hi:
            return name
    return None


def main():
    rows = []
    for gsm, lib, grp in SAMPLES:
        X, g, pos, sf, img = load_sample(gsm, lib)
        pos_all = all_positions(gsm, lib)
        ext, nbrs = exterior_mask(pos_all)
        xy = pos[["px_col", "px_row"]].values.astype(float)
        tot = np.asarray(X.sum(1)).ravel()
        gi = {n: j for j, n in enumerate(g.gene)}
        ln = lambda n: np.log1p(np.asarray(X[:, gi[n]].todense()).ravel() / tot * 1e4)
        tree = cKDTree(xy)
        d1, _ = tree.query(xy, k=2)
        pitch = np.median(d1[:, 1])
        nb = tree.query_ball_point(xy, r=pitch * 1.15)

        def smooth(v):
            out = np.empty_like(v)
            for i in range(len(v)):
                o = [j for j in nb[i] if j != i]
                out[i] = 0.5 * v[i] + 0.5 * (v[o].mean() if o else v[i])
            return out

        exc, hip = smooth(ln("Slc17a7")), smooth(ln("Hpca"))
        mask0 = (exc >= EXC_T) & (hip < HIP_T)
        # exterior-touching tissue spots
        cell = list(zip(pos.array_row, pos.array_col))
        touch_ext = np.array([any(((r + dr, c + dc) in ext) for dr, dc in nbrs) for r, c in cell])
        mt = cKDTree(xy[mask0])
        near_mask = mt.query(xy)[0] / pitch <= PIA_NEAR
        pia = touch_ext & near_mask
        # L1 rescue: non-mask spots within 1.5 pitch of pia and <=1.2 pitch of mask are cortical (L1 has few Slc17a7+ cells)
        pt = cKDTree(xy[pia])
        dpia = pt.query(xy)[0] / pitch
        cortex = mask0 | (pia & near_mask) | ((dpia <= 1.05) & (mt.query(xy)[0] / pitch <= 1.2))
        # inner distance to nearest non-cortical tissue spot
        ot = cKDTree(xy[~cortex])
        dinn = ot.query(xy)[0] / pitch
        # local cortical thickness T: for each pia spot, distance to nearest non-cortical spot,
        # median-smoothed over pia spots within 6 pitches; each spot inherits T of its nearest pia spot
        pia_idx = np.where(pia)[0]
        t_raw = dinn[pia_idx]
        pia_tree = cKDTree(xy[pia_idx])
        t_s = np.array([np.median(t_raw[pia_tree.query_ball_point(xy[i], r=pitch * 6)]) for i in pia_idx])
        nearest = pia_tree.query(xy)[1]
        thick = np.maximum(t_s[nearest], 3.0)
        depth = np.clip((dpia + 0.5) / thick, 0, 1.0)
        keep = cortex & (dpia <= MAX_DEPTH_PITCH) & ((dpia + 0.5) <= thick * 1.15)
        layer = np.array([layer_of(d) if k else None for d, k in zip(depth, keep)], dtype=object)
        df = pd.DataFrame({
            "sample": lib, "group": grp, "gsm": gsm, "barcode": pos.barcode, "px_col": pos.px_col, "px_row": pos.px_row,
            "array_row": pos.array_row, "array_col": pos.array_col, "slc17a7_s": exc, "hpca_s": hip,
            "d_pia": dpia, "d_inner": dinn, "thickness": thick, "depth_norm": depth, "cortex": keep, "layer": layer,
        })
        rows.append(df)
        print(lib, "pitch", round(pitch, 1), "| cortex spots", int(keep.sum()), "|", df[df.cortex].layer.value_counts().reindex(["L1", "L2/3", "L4", "L5", "L6"]).to_dict())
    out = pd.concat(rows, ignore_index=True)
    out.to_csv(PROC / "spot_layers.csv", index=False)
    print("saved", PROC / "spot_layers.csv", len(out))


if __name__ == "__main__":
    main()
