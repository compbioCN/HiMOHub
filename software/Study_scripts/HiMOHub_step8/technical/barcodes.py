from overlap_hlca import *
import re

ids = [
    x["file_id"]
    for x in u.values()
    if x["source"] == "technical"
    and not x["exclude"]
    and any(
        t in x["project"]
        for t in (
            "GSE152042",
            "GSE164241",
            "GSE173896",
            "GSE260461",
            "GSE168191",
            "GSE270667",
            "GSE269390",
            "GSE296912",
            "GSE196341",
            "GSE302339",
            "GSE159354",
            "GSE347840",
            "GSE303859",
            "GSE244781",
            "HCA/daf9d",
            "HCA/457d",
            "HCA/f7b46",
            "HCA/5a54",
            "HCA/8d566",
            "GSE154775",
            "GSE242086",
        )
    )
]


def srcpath(f):
    p = here.parent / ".cache" / f
    return p.with_suffix(".h5") if p.with_suffix(".h5").is_file() else p


def get(v):
    f = v["file_id"]
    typ = rows[f]["format"]
    if typ == "mtx":
        b = mtx[f]["barcode_file"]
        p = cache / b
        with p.open("rb") as g:
            gzip0 = g.read(2) == b"\x1f\x8b"
        with (gzip.open if gzip0 else open)(p, "rt") as g:
            bars = [t.strip().replace('"', "") for t in g]
        if len(bars) == int(rows[f]["input_barcodes"]) + 1:
            bars = bars[1:]
        bars = np.array(bars)
    elif typ == "h5":
        src = cache / f
        if rows[f]["name"].endswith(".gz"):
            import io

            src = io.BytesIO(gzip.open(src, "rb").read())
        with h5py.File(src, "r", locking=False) as z:
            m = z["matrix"] if "matrix" in z else z[next(iter(z))]
            bars = m["barcodes"].asstr()[:]
    else:
        return None
    assert len(bars) == int(rows[f]["input_barcodes"])
    df = pd.read_pickle(here.parent / "core/units" / v["unit"] / "obs.pkl")
    return bars[df.row.values]


if __name__ == "__main__":
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(cp, [mtx[j]["barcode_file"] for j in ids if rows[j]["format"] == "mtx"]))
    print("staged", len(ids))
