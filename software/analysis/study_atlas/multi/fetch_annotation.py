"""Keep only the GEO Illumina EPIC platform table from the beginning of the SOFT stream."""

from pathlib import Path
import gzip, urllib.request, os

path = Path(__file__).resolve().parent / "GPL21145.soft.gz"
url = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL21nnn/GPL21145/soft/GPL21145_family.soft.gz"
if not path.exists():
    tmp = path.with_suffix(".tmp")
    with (
        urllib.request.urlopen(url, timeout=75) as src,
        gzip.GzipFile(fileobj=src) as inp,
        tmp.open("wb") as f,
        gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=2, mtime=0) as out,
    ):
        in_table = False
        for line in inp:
            if line.startswith(b"^PLATFORM = GPL21145"):
                in_table = True
            if line.startswith((b"^SAMPLE", b"^SERIES")) or inp.tell() > 1100000000:
                raise ValueError("Platform not found")
            if in_table:
                out.write(line)
            if in_table and line.startswith(b"!platform_table_end"):
                break
        else:
            raise ValueError("Unexpected EOF")
    tmp.replace(path)
