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


def gzip_ok(path):
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 24):
                pass
        return True
    except Exception:
        return False


def safe_to_csv_gz(df, path, **kw):
    """Write a .csv.gz to a temp dir, verify it fully decompresses, then move it into place.

    The repo lives in a synced folder (Synology Drive); writing gzip files there directly produced
    corrupt archives, so we never write them in place.
    """
    import shutil, tempfile
    tmp = pathlib.Path(tempfile.gettempdir()) / ("_w_" + pathlib.Path(path).name)
    for _ in range(3):
        df.to_csv(tmp, compression="gzip", **kw)
        if gzip_ok(tmp):
            shutil.move(str(tmp), str(path))
            if gzip_ok(path):
                return
    raise IOError(f"could not write a valid gzip: {path}")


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
