from common import *
import time, shutil, concurrent.futures as cf

cache = base / ".cache"


def loc(k):
    return cache / k


def get(k):
    p = loc(k)
    r = manifest[k]
    if p.is_file():
        return
    t = p.with_suffix(".part")
    try:
        with open(r["path"], "rb") as a, open(t, "wb") as b:
            shutil.copyfileobj(a, b, 4 << 20)
        assert t.stat().st_size == int(r["expected_bytes"])
        os.replace(t, p)
        print("ok", k, r["name"], flush=True)
    except Exception as e:
        print("bad", k, str(e), flush=True)


def decision(f):
    n = f["name"]
    size = int(f["bytes"])
    ft = f["format"]
    q = f["project"]
    if "GSE254707" in q and n.startswith("GSM"):
        return 90
    if ft == "bigwig" or "GSE249613" in q:
        return 90
    if ft == "loom" and size > 1e9:
        return 80
    if size > 5e9:
        return 80
    if q.startswith("HCA/") and ft == "mtx" and size > 1e9:
        return 70
    if re.search(
        r"GSE137029|GSE305477|GSE171541|GSE233145|GSE212721|GSE214695|GSE162183|GSE202379|GSE202375|GSE299518|GSE324954|GSE116222|GSE127136|GSE142582|GSE114374|GSE235508|GSE173706|GSE210395|GSE162577",
        q,
    ):
        return 1
    if ft in ("mtx", "archive", "tar", "gzip+R_or_xz", "gzip+tar", "gzip+nested_gz", "zip", "loom"):
        return 3
    if q.startswith("GEO/") and ft in ("text_or_table",):
        return 2
    return 4


if __name__ == "__main__":
    cache.mkdir(exist_ok=True)
    v = [k for k, r in files.items() if decision(r) < 6]
    v.sort(key=lambda k: (decision(files[k]), -int(files[k]["bytes"])))
    print("selected", len(v), sum(int(files[k]["bytes"]) for k in v), flush=True)
    with cf.ThreadPoolExecutor(7) as e:
        list(e.map(get, v))
