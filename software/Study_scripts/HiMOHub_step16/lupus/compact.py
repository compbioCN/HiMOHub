"""Retain only the complete public probe annotation table, excluding all sample tables."""

from pathlib import Path
import gzip, hashlib

h = Path(__file__).resolve().parent
src = h / "GPL17586.soft.gz"
with gzip.open(src, "rb") as f, gzip.open(h / "GPL17586.table.gz", "wb") as o:
    n = 0
    complete = False
    for line in f:
        if line.startswith(b"!platform_table_begin"):
            n = 1
        if n:
            o.write(line)
            n += 1
        if line.startswith(b"!platform_table_end"):
            complete = True
            break
assert complete and n > 50000
print("Full platform table", n)
if src.stat().st_size == 783606126:
    src.unlink()
