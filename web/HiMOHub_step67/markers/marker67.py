"""Serve pooled project annotations, summaries and full marker tests on the same cell index."""

import json, operator
from pathlib import Path
from functools import wraps

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
STATS = BASE / "stats"
LEAD = BASE / "leaders"


def _id(x):
    try:
        i = int(x) if isinstance(x, str) else operator.index(x)
    except (TypeError, ValueError):
        raise ValueError("Choose a valid study ID.") from None
    if not 0 <= i < 260:
        raise ValueError("Unknown study.")
    return i


def install(sc, sc30):
    import service_mx31 as mx

    if hasattr(sc, "original_path67"):
        return
    source = [sc.info(i) for i in range(260)]
    meta = [json.loads((DATA / str(i) / "info.json").read_bytes()) for i in range(260)]
    stats = [json.loads((STATS / f"{i}.json").read_bytes()) for i in range(260)]
    for i, (r, t, s) in enumerate(zip(source, meta, stats)):
        assert r["project"] == t["project"] == s["project"] == sc30.AUDIT[i]["project"]
        assert r["n"] == t["n"] == s["profiles"]
        assert (LEAD / f"{i}.json").is_file()
        for k in sc30.GROUPS:
            assert (STATS / f"{i}_{k}.npy").is_file()
    sc.original_path67 = sc.path
    sc.original_info67 = lambda i: source[_id(i)]
    sc.path = lambda i: DATA / str(_id(i))
    sc.info = lambda i: meta[_id(i)]
    sc.preview.cache_clear()
    sc30.OUT = STATS
    sc30._arrays.cache_clear()
    sc30._patient.cache_clear()
    for i, s in enumerate(stats):
        sc30.AUDIT[i].update(s)
    oldquery = sc.query

    @wraps(oldquery)
    def query(a):
        if a.get("view") != "markers":
            return oldquery(a)
        i = _id(a.get("id"))
        level = a.get("group", "local")
        if level not in sc30.GROUPS:
            raise ValueError("Choose lineage, subtype or local.")
        return dict(
            id=i, ready=True, rows=json.loads((sc.path(i) / "markers.json").read_bytes())[level]
        )

    sc.query = query
    olddown = sc30.download

    @wraps(olddown)
    def download(a):
        if a.get("view") == "coverage":
            return (
                "HiMOHub_coverage.tsv",
                "text/tab-separated-values; charset=utf-8",
                sc30._read(BASE / "coverage.tsv"),
            )
        return olddown(a)

    sc30.download = download
    oldmap = mx.scmap

    @wraps(oldmap)
    def scmap(a):
        if a.get("view") != "leaders":
            return oldmap(a)
        i = mx.integer(a, "id", 260)
        lv = a.get("group", "lineage")
        if lv not in sc30.GROUPS:
            raise ValueError("Unknown cell annotation.")
        return dict(
            meta=mx.read(mx.P / "maps" / str(i) / "meta.json"), rows=mx.read(LEAD / f"{i}.json")[lv]
        )

    mx.scmap = scmap
