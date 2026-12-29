from inventory import *
from urllib.request import urlopen
import gzip, time

raw = here / "raw"
for name, url in (
    (
        "human_gene_info",
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    ),
    ("human_gene_history", "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_history.gz"),
):
    dst = raw / (name + ".tsv.gz")
    if dst.exists():
        continue
    try:
        n = 0
        with (
            urlopen(url, timeout=120) as response,
            gzip.GzipFile(fileobj=response) as f,
            gzip.open(str(dst) + ".partial", "wb") as o,
        ):
            print(
                name,
                response.headers.get("Last-Modified"),
                response.headers.get("Content-Length"),
                flush=True,
            )
            o.write(next(f))
            for line in f:
                if line.startswith(b"9606\t"):
                    o.write(line)
                    n += 1
                elif n > 10000 and int(line.split(b"\t")[0]) > 9606:
                    break
        assert n > 10000
        Path(str(dst) + ".partial").replace(dst)
        print(name, n, hashlib.sha256(dst.read_bytes()).hexdigest(), flush=True)
    except Exception as e:
        print("error", name, e, flush=True)
