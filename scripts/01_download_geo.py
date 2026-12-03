"""Download GSE325554 (Visium, paclitaxel chemobrain, mouse) Ctrl/PTX sections from NCBI GEO.

Raw files are written to data/raw/GSE325554/ and treated as read-only.
Each file is fetched into a temp dir, verified (Content-Length + full gzip decompression),
and only then moved into place. Existing valid files are skipped; corrupt ones are re-fetched.
"""
import gzip
import pathlib
import shutil
import tempfile
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE325554"
RAW.mkdir(parents=True, exist_ok=True)

# (GSM, library name, group)
SAMPLES = [
    ("GSM9608398", "Ctrl1", "Ctrl"),
    ("GSM9608399", "Ctrl2", "Ctrl"),
    ("GSM9608400", "PTX1", "PTX"),
    ("GSM9608401", "PTX2", "PTX"),
]
SUFFIXES = [
    "barcodes.tsv.gz",
    "features.tsv.gz",
    "matrix.mtx.gz",
    "scalefactors_json.json.gz",
    "tissue_positions_list.csv.gz",
    "tissue_hires_image.png.gz",
]
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/samples/{pre}nnn/{gsm}/suppl/{gsm}_{lib}_{suf}"


def gzip_ok(path):
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 24):
                pass
        return True
    except Exception:
        return False


def fetch(url, dest, tries=4):
    tmp_dir = pathlib.Path(tempfile.gettempdir())
    tmp = tmp_dir / ("_dl_" + dest.name)
    for k in range(1, tries + 1):
        try:
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as out:
                expected = int(r.headers.get("Content-Length", -1))
                shutil.copyfileobj(r, out, 1 << 20)
            if expected >= 0 and tmp.stat().st_size != expected:
                raise IOError(f"size {tmp.stat().st_size} != {expected}")
            if not gzip_ok(tmp):
                raise IOError("gzip verification failed")
            shutil.move(str(tmp), dest)
            return
        except Exception as e:
            print(f"  retry {k}/{tries}: {e}", flush=True)
    raise RuntimeError(f"failed: {url}")


for gsm, lib, _ in SAMPLES:
    for suf in SUFFIXES:
        url = BASE.format(pre=gsm[:-3], gsm=gsm, lib=lib, suf=suf)
        out = RAW / f"{gsm}_{lib}_{suf}"
        if out.exists() and gzip_ok(out):
            continue
        print("GET", url, flush=True)
        fetch(url, out)

print("done:", round(sum(p.stat().st_size for p in RAW.iterdir()) / 1e6, 1), "MB")
