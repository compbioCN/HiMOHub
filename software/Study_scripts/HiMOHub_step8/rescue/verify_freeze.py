from common import *
from concurrent.futures import ThreadPoolExecutor
import zipfile, numpy as np

src = list(rows("units.tsv"))
locations = {r["unit_id"] for r in src}
assert set(f.parent.name for f in (base / "units").glob("*/READY")) == locations
assert not set(open("excluded_ids.txt").read().split()) & locations
assert len(src) == 659 and len(locations) == 659


def check(r):
    p = base / "units" / r["unit_id"]
    m = json.load(open(p / "meta.json"))
    assert m["file_id"] == r["file_id"] and m["n"] == int(r["n"])
    with np.load(p / "X.npz") as a:
        assert tuple(a["shape"]) == (m["n"], m["features"])
        assert len(a["indptr"]) == m["n"] + 1 and int(a["indptr"][0]) == 0
        nnz = int(a["indptr"][-1])
    with zipfile.ZipFile(p / "X.npz") as a:
        for tag in ["data.npy", "indices.npy"]:
            assert a.getinfo(tag).file_size in [4 * nnz + 128, 8 * nnz + 128]
    with open(p / "genes.tsv", "rb") as f:
        assert sum(1 for _ in f) - 1 == m["features"]
    with gzip.open(p / "obs.tsv.gz", "rb") as f:
        header = f.readline().rstrip().decode().split("\t")
        assert set(["row", "donor", "arm", "label", "mode", "tissue"]) <= set(header)
        assert sum(1 for _ in f) == m["n"]
    return nnz


with ThreadPoolExecutor(4) as pool:
    counts = list(pool.map(check, src))
print(
    "READY units",
    len(src),
    "unique ID, shape, CSR pointers, payload sizes, gene and observation rows checked",
)
print("n profiles", sum(int(y["n"]) for y in src), "nnz", sum(counts))
ib = list(rows("ibd_samples.tsv"))
lookup = {v["member"]: v for v in ib}
v = [v for v in src if v["project"] == "GEO/GSE282122"]
assert len(v) == len(ib) == len(lookup) == 216
for x in v:
    r = lookup[Path(x["member"]).name]
    assert x["metadata_v"] == "2"
    r["n_prefilter"] = int(x["n"])
    r["unit_id"] = x["unit_id"]
save("ibd_unit_map.tsv", ib)
for disease in ["CD", "UC", "Healthy"]:
    v = [r for r in ib if r["diagnosis"] == disease]
    a = defaultdict(set)
    b = defaultdict(set)
    for r in v:
        a[r["donor"]].add(r["treatment"])
        b[r["donor"], r["site"]].add(r["treatment"])
    print(
        disease,
        "donors",
        len(a),
        "paired",
        sum({"Pre", "Post"} <= t for t in a.values()),
        "site-matched donors",
        len({k[0] for k, t in b.items() if {"Pre", "Post"} <= t}),
        "libraries",
        len(v),
        "prefilter",
        sum(r["n_prefilter"] for r in v),
    )
