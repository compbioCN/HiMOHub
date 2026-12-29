from source import *
from concurrent.futures import ThreadPoolExecutor

A = filelist()


def copy(k):
    r = A[k]
    f = Path(r["path"])
    out = Path(".cache") / k
    if out.exists():
        return
    try:
        tmp = out.with_suffix(".part")
        with f.open("rb") as b, tmp.open("ab") as w:
            b.seek(w.tell())
            shutil.copyfileobj(b, w, 8 << 20)
        assert tmp.stat().st_size == int(r["expected_bytes"])
        tmp.rename(out)
        print("READY", k[:10], r["expected_bytes"], flush=True)
    except Exception as e:
        print("ERROR", k, str(e), flush=True)


if __name__ == "__main__":
    items = [
        k
        for k, x in O.items()
        if x["nprimary"] != "0"
        and projects[x["project"]]["level"] in ["model", "description", "obs_only"]
    ]

    def rank(k):
        return (
            0 if Path(".cache", k + ".part").exists() else 1,
            int(A[k]["expected_bytes"]) > 16e9 and k not in cids,
            0 if k in cids else 1,
            -int(A[k]["expected_bytes"]),
        )

    with ThreadPoolExecutor(9) as pool:
        list(pool.map(copy, sorted(items, key=rank)))
    Path("logs/staged").touch()
