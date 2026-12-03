"""Shared loaders for GSE325554 Visium sections."""
import gzip
import io
import json
import pathlib

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE325554"
PROC = ROOT / "data" / "processed"
FIG = ROOT / "figures"

SAMPLES = [
    ("GSM9608398", "Ctrl1", "Ctrl"),
    ("GSM9608399", "Ctrl2", "Ctrl"),
    ("GSM9608400", "PTX1", "PTX"),
    ("GSM9608401", "PTX2", "PTX"),
]


def _open(path):
    return gzip.open(path, "rb")


def load_sample(gsm, lib):
    """Return (counts[spots x genes] sparse CSR, genes DataFrame, spots DataFrame, scalefactors, hires image)."""
    p = lambda s: RAW / f"{gsm}_{lib}_{s}"
    with _open(p("matrix.mtx.gz")) as f:
        m = scipy.io.mmread(io.BytesIO(f.read())).tocsr()  # genes x spots
    feats = pd.read_csv(p("features.tsv.gz"), sep="\t", header=None, compression="gzip")
    feats = feats.iloc[:, :3]
    feats.columns = ["gene_id", "gene", "type"]
    bc = pd.read_csv(p("barcodes.tsv.gz"), header=None, compression="gzip")[0].values
    pos = pd.read_csv(
        p("tissue_positions_list.csv.gz"),
        header=None,
        compression="gzip",
        names=["barcode", "in_tissue", "array_row", "array_col", "px_row", "px_col"],
    ).set_index("barcode")
    pos = pos.loc[bc]
    with _open(p("scalefactors_json.json.gz")) as f:
        sf = json.load(io.TextIOWrapper(f))
    with _open(p("tissue_hires_image.png.gz")) as f:
        img = np.array(Image.open(io.BytesIO(f.read())).convert("RGB"))
    return sp.csr_matrix(m.T), feats, pos.reset_index(), sf, img
