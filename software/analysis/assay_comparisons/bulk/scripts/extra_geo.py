from pathlib import Path
import urllib.request, gzip, shutil, concurrent.futures


def get(a):
    t = Path(f"sources/GSE299006_{a}.txt.gz")
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299006/suppl/" + t.name
    if t.is_file():
        return
    with urllib.request.urlopen(url, timeout=40) as f, t.open("xb") as o:
        shutil.copyfileobj(f, o)
    with gzip.open(t, "rt") as f:
        print(url, next(f).strip(), next(f).strip(), sum(1 for l in f))


with concurrent.futures.ThreadPoolExecutor(2) as pool:
    list(pool.map(get, ["A", "C", "G", "HC"]))
