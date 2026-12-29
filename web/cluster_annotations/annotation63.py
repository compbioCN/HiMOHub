"""Public project labels use the unmodified backend cluster and reference atlas profile assignments."""

from pathlib import Path
from functools import lru_cache
import csv, sys, re

HERE = Path(__file__).resolve().parent
QC = HERE.parent / "matrix_qc"
TABLES = {
    "clusters": HERE / "annotations.tsv",
    "projects": HERE / "project_summary.tsv",
    "markers": QC / "markers/support.tsv",
    "source": QC / "tables/source.tsv",
    "breakdown": QC / "markers/breakdown.tsv",
    "codetection": QC / "markers/codetection.tsv",
    "anchors": QC / "markers/anchors.tsv",
}


def install(b, nav):
    # Both names must point to the same installed service for TF activity and gene sets.
    from extra30 import extra_service30

    sys.modules["extra_service30"] = extra_service30
    nav.COUNTS = HERE / "by_study"
    expected = [[] for i in range(260)]
    with TABLES["clusters"].open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows = expected[int(r["id"])]
            code = f"L{len(rows) + 1}"
            if r["code"] != code or r["label"] != code + " · " + r["atlas"]:
                raise RuntimeError("Unexpected cluster name")
            rows.append((r["label"], int(r["n"])))
    if sum(map(len, expected)) != 5210 or sum(n for rows in expected for k, n in rows) != 23031807:
        raise RuntimeError("Incomplete project annotations")
    for i, rows in enumerate(expected):
        if rows != [tuple(b.labels[j][2:4]) for j in b.ixs[i, "local"]]:
            raise RuntimeError(f"Project {i} expression index drift")
        if not (HERE / "cells" / f"{i}.tsv.gz").is_file():
            raise RuntimeError(f"Missing project {i} cell key")
    original = b.sc.info

    @lru_cache(maxsize=260)
    def info(i):
        data = original(int(i))
        labels = data["fields"]["local"]
        if [(v["label"], v["n"]) for v in labels] != expected[int(i)]:
            raise RuntimeError(f"Project {i} map index drift")
        return dict(
            data,
            fields=dict(
                data["fields"], local=[dict(v, code=f"L{j + 1}") for j, v in enumerate(labels)]
            ),
        )

    b.sc.info = info


def download(handler, p):
    # Keep existing bookmarked data links. Review-only reports remain in the private audit.
    match = re.fullmatch(
        r"/v60/(cells|clusters|markers|source|breakdown)/([0-9]{1,3})[.]tsv([.]gz)?", p
    )
    if match:
        kind, raw, ext = match.groups()
        i = int(raw)
        if i >= 260 or (kind == "cells") != bool(ext):
            raise KeyError
        if kind == "cells":
            return handler.h5ad(HERE / "cells" / f"{i}.tsv.gz", handler.command == "HEAD")
        file = (HERE / "tables" if kind == "clusters" else QC / "tables" / kind) / f"{i}.tsv"
        name = f"{i}_{kind}"
    else:
        token = re.fullmatch(r"/v60/([a-z]+)[.]tsv", p)
        if not token or token[1] not in TABLES:
            raise KeyError
        file = TABLES[token[1]]
        name = token[1]
    if not file.is_file():
        raise KeyError
    return handler.send(
        200,
        file.read_bytes(),
        "text/tab-separated-values; charset=utf-8",
        "HiMOHub_" + name + ".tsv",
    )


def inventory(sc, assets, plots):
    """Use verified release metadata for the catalogue, not a synchronous NFS scan per visit.
    Direct file requests still use the original per-file readiness and size checks.
    """
    import json, zipfile

    audit = HERE.parent / "cluster_quality/audit"
    released = json.loads((audit / "verified.json").read_bytes())
    files = {
        r["path"]: r["bytes"]
        for r in map(json.loads, (audit / "sha256.jsonl").read_text().splitlines())
    }
    if len(files) != released["files"] or sum(files.values()) != released["bytes"]:
        raise RuntimeError("Incomplete archive metadata")
    seurat = {}
    formats = {}
    figures = {}
    sizes = []
    for i in range(260):
        size = files[f"h5ad/{i}.h5ad"]
        if size <= 0 or files[f"h5ad/{i}.ready"] <= 0:
            raise RuntimeError(f"Invalid H5AD inventory {i}")
        sizes.append(size)
        (suffix,) = [ext for ext in ("zip", "rds") if f"seurat30/results/{i}.{ext}" in files]
        formats[str(i)] = suffix
        seurat[str(i)] = files[f"seurat30/results/{i}.{suffix}"]
        figures[str(i)] = plots.visual(i).stat().st_size

    def catalog_row(i):
        return dict(
            sc.AUDIT[i],
            markers_ready=(sc.OUT / f"{i}.json").is_file(),
            h5ad_ready=True,
            h5ad_bytes=sizes[i],
        )

    sc._row = catalog_row
    assets.inventory = lambda: dict(figures=figures, seurat=seurat, formats=formats)

    @lru_cache(260)
    def index(i):
        with zipfile.ZipFile(plots.visual(i)) as z:
            doc = json.loads(z.read("manifest.json"))
            doc["images"] = [name[:-4] for name in z.namelist() if name.endswith(".png")]
            return doc

    assets.index = index
