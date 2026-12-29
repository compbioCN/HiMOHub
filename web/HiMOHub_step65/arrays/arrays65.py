"""Use revised matrices where a validated mapping is available. Other arrays stay read-only."""

import json, gzip
from pathlib import Path
from functools import lru_cache
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


CHANGES = read("changes.json")
NATIVE = read("native.json")


class Data:
    def __init__(self, base):
        self.base = base

    def __truediv__(self, key):
        return (HERE / "data" if key.split(".")[0] in CHANGES else self.base) / key


@lru_cache(7)
def targets(k):
    with gzip.open(HERE / "data" / (k + ".targets.gz"), "rt") as f:
        labels = dict(s.rstrip("\n").split("\t") for s in f)
    inverse = {}
    for i, t in labels.items():
        if t:
            for q in (t.upper(), i.upper()):
                if inverse.setdefault(q, i) != i:
                    inverse[q] = None
        else:
            inverse[i.upper()] = i
    return labels, inverse


def install(a, cached):
    if getattr(cached, "arrays65", False):
        return
    svc = cached.svc
    bulk = svc.bulk
    data = read("arrays.json")
    assert set(a.ARRAYS) == set(data)
    for k, item in CHANGES.items():
        assert data[k]["n"] == a.ARRAYS[k]["n"] and data[k]["mapped_probes"] > item["prior"]
        assert (HERE / "data" / (k + ".genes.gz")).is_file()
        a.ARRAYS[k] = data[k]
        a.MAPPINGS[k] = dict(a.MAPPINGS.get(k, {}), lookup=item["lookup"])
    a.DATA = Data(a.DATA)
    a.genes.cache_clear()
    original = bulk.resolve

    def resolve(d):
        r, k, m = original(d)
        if k in NATIVE:
            m.update(NATIVE[k])
        if k in CHANGES:
            if k.startswith("m1509_"):
                m.update(platform="OMIX001151 lncRNA")
            m["mapping_method"] = CHANGES[k]["lookup"]
        return r, k, m

    bulk.resolve = resolve
    previous = bulk.trace

    def trace(k, m, d):
        if k not in NATIVE:
            return previous(k, m, d)
        labels, inverse = targets(k)
        args = d.copy()
        names = []
        for key in ["gene", "gene2"]:
            q = args.get(key, "").strip()
            if not q:
                continue
            i = inverse.get(q.upper(), q)
            if i is None:
                if q in labels:
                    i = q
                else:
                    raise ValueError(
                        "Several probes match this target. Choose a source ID from Features."
                    )
            args[key] = i
            names.append(labels.get(i) or i)
        z = previous(k, m, args)
        z["labels"] = [t if t == i else t + " · " + i for t, i in zip(names, z["labels"])]
        return z

    bulk.trace = trace
    orig_tab = bulk.tab

    def tab(r, k, m, d):
        out = orig_tab(r, k, m, d)
        if k not in NATIVE or d.get("view") not in ("features", "loadings"):
            return out
        labels = targets(k)[0]
        ids = out[1]
        return (
            ["Target", "Source ID", *out[0][2:]],
            np.array([labels[i] for i in ids]),
            ids,
            *out[3:],
        )

    bulk.tab = tab
    orig_open = svc.open_matrix

    def opened(k, r):
        out = orig_open(k, r)
        if k not in NATIVE:
            return out
        x, src, gene, scale = out
        labels = targets(k)[0]

        def feature(j):
            i = src(j)
            t = labels.get(i)
            return t + " · " + i if t and t != i else i

        return x, feature, None, scale

    svc.open_matrix = opened
    old_download = bulk.download

    def download(d):
        if d.get("view") not in ("matrix", "source", "targets"):
            return old_download(d)
        _, k, m = resolve(d)
        if k not in NATIVE:
            return old_download(d)
        x, ids, _ = bulk.values(k, m, d.get("view") == "source")
        labels = targets(k)[0]
        cols = ["Source ID", "Target"]
        if d.get("view") == "targets":
            rows = ([i, labels[i]] for i in ids)
        else:
            cols += [item["id"] for item in m["samples"]]
            rows = ([i, labels[i], *map(bulk.tag, row)] for i, row in zip(ids, x))
        return (
            "HiMOHub-" + k + "-" + d["view"] + ".tsv",
            "text/tab-separated-values; charset=utf-8",
            bulk.export(cols, rows),
        )

    bulk.download = download
    cached.arrays65 = True
