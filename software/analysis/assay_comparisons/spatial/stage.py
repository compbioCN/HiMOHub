from common import *
from concurrent.futures import ThreadPoolExecutor

urls = dict(r[:] for r in rows("select distinct file_id,url from manifest"))


def select(v):
    p, n = v["project"], v["name"]
    if p == "GEO/GSE294965" and n.endswith(".h5ad"):
        return True
    if p == "GEO/GSE234713" and n.endswith(("_metadata_file.csv.gz", "CosMx_annotation.csv.gz")):
        return True
    if p == bio:
        return n.endswith(
            ("geojson", "xenium", "cells.parquet", "matrix.h5", "metrics_summary.csv")
        )
    if p.startswith(("CELL", "专题")):
        return False
    if p.startswith("HCA/"):
        return n.endswith(".xlsx")
    if p.endswith(("GSE174647", "GSE283945", "GSE302569", "GSE306881")):
        return v["expected_bytes"] < 800000000
    if n.endswith(("series_matrix.txt.gz", "sdrf.txt", "idf.txt")):
        return True
    if p.endswith(
        ("GSE202011", "GSE206391", "GSE206621", "GSE228953", "GSE237120", "GSE347797", "GSE234713")
    ):
        return False
    if n.endswith("dcc.gz") or n.endswith(".dcc"):
        return True
    if p.endswith(
        ("GSE174647", "GSE314158", "GSE333244", "GSE283945", "GSE294965", "GSE302569", "GSE306881")
    ):
        return v["expected_bytes"] < 80000000 and ("boundar" not in n)
    return (
        n.endswith(
            (
                "cells.parquet.gz",
                ".h5",
                ".xlsx",
                ".csv.gz",
                ".mtx.gz",
                ".tsv.gz",
                ".txt.gz",
                ".tar.gz",
                ".gef",
            )
        )
        and "tx_file" not in n
        and "boundary" not in n
    ) or (p.endswith("GSE306374") and "parquet" in n)


def stage(v):
    p = toid(v)
    h = hashlib.sha256()
    if not p.exists():
        with open(v["original_path"], "rb") as f, p.with_suffix(".tmp").open("wb") as dst:
            while chunk := f.read(1024**2):
                dst.write(chunk)
        assert p.with_suffix(".tmp").stat().st_size == v["expected_bytes"]
        p.with_suffix(".tmp").replace(p)
    assert p.stat().st_size == v["expected_bytes"]
    with p.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    return v["project"], v["name"], v["file_id"], p.stat().st_size, sha, urls[v["file_id"]]


if __name__ == "__main__":
    a = [v for p in files for v in files[p] if select(v)]
    a = sorted(
        {z["file_id"]: z for z in a}.values(),
        key=lambda v: (v["name"].endswith(("dcc.gz", ".dcc")), v["expected_bytes"], v["file_id"]),
    )
    print(len(a), sum(v["expected_bytes"] for v in a), flush=True)
    with ThreadPoolExecutor(3) as t:
        items = []
        for j, out in enumerate(t.map(stage, a)):
            items.append(out)
            if j % 200 == 0:
                print("staged", j, out[:2], flush=True)
    write("sources.tsv", "project filename file_id bytes sha256 url", items)
