from pathlib import Path
import concurrent.futures as ft
import urllib.request, gzip, shutil


def one(g):
    path = Path("sources") / (g + ".annot.gz")
    if path.exists():
        return
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3] if len(g) > 6 else 'GPL'}nnn/{g}/annot/{g}.annot.gz"
    try:
        tmp = path.with_suffix(".part")
        with urllib.request.urlopen(url, timeout=90) as stream, tmp.open("wb") as o:
            shutil.copyfileobj(stream, o)
        with gzip.open(tmp, "rt", errors="replace") as f:
            done = False
            for l in f:
                if l.startswith("!platform_table_end"):
                    done = True
            assert done
        tmp.replace(path)
        print(g, path.stat().st_size, flush=True)
    except Exception as e:
        print(url, e, flush=True)


with ft.ThreadPoolExecutor(3) as pool:
    list(
        pool.map(
            one,
            ["GPL96", "GPL10558", "GPL6244", "GPL571", "GPL6947", "GPL6104", "GPL5175", "GPL6883"],
        )
    )
