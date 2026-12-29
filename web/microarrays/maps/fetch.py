"""Download the GPL section only from public NCBI GEO SOFT, no sample records."""

from inventory import *
from urllib.request import Request, urlopen
from concurrent.futures import ThreadPoolExecutor
import gzip, sys, re, os, threading, time, shutil

raw = here / "raw"
raw.mkdir(exist_ok=True)
lock = threading.Lock()


def extract(g):
    assert re.fullmatch("GPL[0-9]{2,6}", g)
    dest = raw / (g + ".tsv.gz")
    if dest.exists():
        return
    group = g[:-3] if len(g) > 6 else "GPL"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{group}nnn/{g}/soft/{g}_family.soft.gz"
    tmp = dest.with_suffix(".tmp")
    try:
        with lock:
            time.sleep(0.4)
        n = 0
        comments = []
        record = {}
        with (
            urlopen(Request(url), timeout=45) as f,
            gzip.GzipFile(fileobj=f) as gz,
            tmp.open("wb") as tf,
        ):
            for line in gz:
                if line.startswith(b"!platform_table_begin"):
                    break
                if line.startswith(b"#") or line.startswith(
                    (
                        b"!Platform_description ",
                        b"!Platform_title ",
                        b"!Platform_organism ",
                        b"!Platform_geo_accession ",
                        b"!Platform_relation ",
                    )
                ):
                    comments.append(line.decode(errors="replace").strip())
            else:
                raise ValueError("missing table")
            assert "!Platform_geo_accession = " + g in comments
            head = next(gz)
            assert head.startswith(b"ID\t"), head[:42]
            with gzip.GzipFile(filename="", fileobj=tf, mode="wb", mtime=0, compresslevel=2) as out:
                out.write(head)
                for line in gz:
                    if line.startswith(b"!platform_table_end"):
                        break
                    out.write(line)
                    n += 1
                else:
                    raise ValueError("truncated")
            assert n > 0
        rec = dict(
            gpl=g,
            url=url,
            description=comments,
            n=n,
            sha256=hashlib.sha256(tmp.read_bytes()).hexdigest(),
        )
        (raw / (g + ".json")).write_text(json.dumps(rec, indent=2))
        tmp.replace(dest)
        print("OK", g, n, head.decode(errors="replace").strip()[:150], flush=True)
    except Exception as e:
        print("ERROR", g, str(e)[:200], flush=True)


if __name__ == "__main__":
    keys = list(
        dict.fromkeys(
            [
                r["g"]
                for r in info()
                if not r["gene_before"]
                and r["g"].startswith("GPL")
                and r["g"] not in ("GPL24539", "GPL22516")
            ]
        )
    )
    keys.sort(
        key=lambda g: (
            g
            not in (
                "GPL17930",
                "GPL13243",
                "GPL17586",
                "GPL97",
                "GPL17585",
                "GPL2649",
                "GPL2831",
                "GPL5188",
                "GPL3002",
                "GPL2507",
                "GPL16956",
                "GPL6255",
                "GPL16209",
                "GPL24539",
                "GPL5760",
            ),
            g,
        )
    )
    if len(sys.argv) > 1:
        keys = sys.argv[1:]
    with ThreadPoolExecutor(max_workers=5) as workers:
        list(workers.map(extract, keys))
