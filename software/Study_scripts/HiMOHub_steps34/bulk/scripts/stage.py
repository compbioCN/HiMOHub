from common import *
from concurrent.futures import ThreadPoolExecutor
import time, sys, shutil

work.mkdir(exist_ok=True)


def grab(g):
    r = bps[f"GEO/GSE{g}"]
    fid = r["best_file"]
    f = indexed[fid]
    p = path_for(fid)
    dst = work / f"{g}.raw"
    if not dst.exists():
        tmp = dst.with_suffix(".part")
        with p.open("rb") as a, tmp.open("wb") as b:
            shutil.copyfileobj(a, b, length=4 * 1024**2)
        assert tmp.stat().st_size == f["actual_bytes"]
        tmp.replace(dst)
    t = dict(
        project=r["project"],
        file_id=fid,
        sha256=digest(dst),
        filename=f["name"],
        bytes=f["actual_bytes"],
        disposition=f["disposition"],
    )
    print(g, f["name"], f["actual_bytes"], flush=True)
    return t


if __name__ == "__main__":
    name = sys.argv[1]
    ids = [int(g) for g in Path("scripts/" + name + ".txt").read_text().split()]

    def safe(g):
        try:
            return grab(g)
        except Exception as e:
            print(g, "stage_failed", repr(e), flush=True)

    with ThreadPoolExecutor(4) as ex:
        items = [r for r in ex.map(safe, ids) if r]
    write(name + "_sources.tsv", items)
