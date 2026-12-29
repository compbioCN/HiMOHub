from pathlib import Path
import urllib.request, csv, gzip, sys, hashlib, concurrent.futures as cf, os, time, re, shutil

dest = Path("sources")


def download(h):
    assert re.fullmatch(r"\d+(?:-GPL\d+)?", h)
    g = h.split("-")[0]
    file = f"GSE{h}_series_matrix.txt.gz"
    src = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{g[:-3]}nnn/GSE{g}/matrix/{file}"
    t = dest / file
    if t.exists():
        return
    for attempt in range(2):
        try:
            with urllib.request.urlopen(src, timeout=25) as f:
                assert f.status == 200
                with (dest / (file + ".tmp")).open("wb") as w:
                    shutil.copyfileobj(f, w, length=1024**2)
            p = dest / (file + ".tmp")
            with gzip.open(p, "rb") as f:
                assert next(f).startswith(b"!Series")
                while f.read(2**20):
                    pass
            p.replace(t)
            print(file, t.stat().st_size, src, flush=True)
            return
        except Exception as e:
            print(h, e, flush=True)
            if "404" in str(e):
                return
            time.sleep(2)


with cf.ThreadPoolExecutor(3) as pool:
    list(pool.map(download, sys.argv[1:]))
