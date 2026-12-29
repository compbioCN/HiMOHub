import concurrent.futures as ft, urllib.request, gzip, shutil, time, json
from pathlib import Path


def one(g):
    path = Path("sources") / (g + ".annot.gz")
    if path.exists():
        return
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3] if len(g) > 6 else 'GPL'}nnn/{g}/annot/{g}.annot.gz"
    try:
        tmp = path.with_suffix(".part")
        with urllib.request.urlopen(url, timeout=60) as stream, tmp.open("wb") as o:
            shutil.copyfileobj(stream, o)
        with gzip.open(tmp, "rt", errors="replace") as f:
            done = False
            header = False
            for l in f:
                if l.startswith("ID\tGene title\tGene symbol\tGene ID\t"):
                    header = True
                if l.startswith("!platform_table_end"):
                    done = True
            assert done and header
        tmp.replace(path)
        print(g, path.stat().st_size, url, flush=True)
    except Exception as e:
        print(url, e, flush=True)
    time.sleep(0.4)


with ft.ThreadPoolExecutor(2) as pool:
    list(
        pool.map(
            one,
            [
                "GPL" + x
                for x in "17692 17586 6480 21185 14550 4133 13607 16686 13497 6884 15207 17077 8300 5175 16699 11532 13667 5760 5621 14951 16956 17585 24205 6102 5188 201 6246 96".split()
                if x != "96"
            ],
        )
    )
