"""Optional GEO annotation tables for legacy arrays with retired EST accessions."""

from fetch import *


def annot(g):
    assert re.fullmatch("GPL[0-9]{2,6}", g)
    group = g[:-3] if len(g) > 6 else "GPL"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{group}nnn/{g}/annot/{g}.annot.gz"
    dest = raw / (g + ".annot.gz")
    if dest.exists():
        return
    try:
        with lock:
            time.sleep(0.5)
        with urlopen(url, timeout=40) as response:
            buf = response.read()
        assert b"Gene ID" in gzip.decompress(buf)[:3000]
        dest.write_bytes(buf)
        print(url, hashlib.sha256(buf).hexdigest(), flush=True)
    except Exception as e:
        print("Unavailable", g, e, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=4) as workers:
        list(
            workers.map(
                annot,
                [
                    "GPL" + s
                    for s in "2831 2832 2649 3002 3003 3007 3038 284 5621 5134 5215 16956 21827 18564".split()
                ],
            )
        )
