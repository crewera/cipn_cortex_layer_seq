"""Verify that every .gz file under data/ fully decompresses."""
from common import *

bad = 0
for p in sorted((ROOT / "data").rglob("*.gz")):
    ok = gzip_ok(p)
    bad += not ok
    print("OK " if ok else "BAD", p.relative_to(ROOT))
print("all gz files valid" if bad == 0 else f"{bad} corrupt gz file(s)")
raise SystemExit(1 if bad else 0)
