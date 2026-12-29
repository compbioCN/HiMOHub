"""Cache the GEO platform table and annotation. Do not retain unrelated sample metadata."""

from pathlib import Path
import gzip, urllib.request, hashlib, os, sys, shutil

root = Path(__file__).resolve().parent
s = root / "sources"


def url(g, fmt):
    suffix = {"soft": f"soft/{g}_family.soft.gz", "annot": f"annot/{g}.annot.gz"}[fmt]
    return f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3]}nnn/{g}/{suffix}"


def cache(g, fmt):
    assert g in ("GPL13158", "GPL570")
    target = s / f"{g}.{fmt}.gz"
    if target.is_file():
        return
    temp = s / f"{g}.{fmt}.building"
    with urllib.request.urlopen(url(g, fmt), timeout=90) as inp, temp.open("wb") as raw:
        if fmt == "annot":
            shutil.copyfileobj(inp, raw)
        else:
            with (
                gzip.GzipFile(fileobj=inp) as src,
                gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=2) as out,
            ):
                inside = False
                for l in src:
                    if l.startswith(b"^PLATFORM = "):
                        inside = l.strip().split()[-1].decode() == g
                    if not inside:
                        continue
                    out.write(l)
                    if l.strip() == b"!platform_table_end":
                        break
                else:
                    raise ValueError("No platform table end marker")
    with gzip.open(temp, "rb") as f:
        print(g, fmt, hashlib.file_digest(f, "sha256").hexdigest(), flush=True)
    os.replace(temp, target)


if __name__ == "__main__":
    s.mkdir(exist_ok=True)
    for g in ["GPL13158", "GPL570"]:
        for fmt in ["soft", "annot"]:
            cache(g, fmt)
