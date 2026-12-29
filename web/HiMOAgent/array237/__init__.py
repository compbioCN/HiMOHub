"""Exact GeneID additions on top of S65. Existing probe and gene indices never move."""

from pathlib import Path
from functools import lru_cache
from collections import Counter
import hashlib, json
import numpy as np

ROOT = Path(__file__).resolve().parent
EXTRA = ROOT / "data"
WORKBOOK = ROOT / "workbook237"
RECORDS = json.loads((ROOT / "candidate.json").read_text())
FIX = RECORDS["changes"]
EVIDENCE = RECORDS["evidence"]


def genes_for(rec):
    rows = rec["changes"]
    return {g: [t for t in rows if t["gene"] == g] for g in sorted({r["gene"] for r in rows})}


def corrected(k, ids, gs):
    f = FIX[k]
    if len(gs) != len(ids) or len(ids) != f["features"]:
        raise ValueError("Source row count mismatch.")
    names = list(gs)
    for t in f["changes"]:
        j = t["row"] - 1
        if j < 0 or ids[j] != t["probe"] or names[j] or EVIDENCE[t["gene_id"]]["gene"] != t["gene"]:
            raise ValueError("Source probe does not match the verified platform row.")
        names[j] = t["gene"]
    return tuple(names)


class Data:
    def __init__(self, base):
        self.base = base

    def __truediv__(self, name):
        changed = name.split(".")[0] in FIX and name.endswith((".score.npy", ".score.json"))
        return (EXTRA if changed else self.base) / name


def install(arrays, cached):
    if getattr(cached, "array237", False):
        return
    bk = cached.svc.bulk
    summary = json.loads((EXTRA / "counts.json").read_text())
    if set(summary) != set(FIX):
        raise ValueError("Incomplete probe overlay.")
    old_matrix, old_resolve, old_download = bk.matrix, bk.resolve, bk.download
    old_genes, old_aggregate = arrays.genes, arrays.aggregate
    updated = {}
    for k, f in FIX.items():
        a = arrays.ARRAYS[k]
        if (
            a["idx"],
            a["project"],
            a["features"],
            a["mapped_probes"],
            a["mapped_genes"],
            a["fingerprint"],
        ) != (
            f["idx"],
            f["project"],
            f["features"],
            f["before"],
            f["prior_genes"],
            summary[k]["base"],
        ):
            raise ValueError("Unexpected base array " + k)
        code = hashlib.sha256(
            (a["fingerprint"] + json.dumps(f, sort_keys=True)).encode()
        ).hexdigest()
        updated[k] = dict(
            a,
            mapped_probes=f["before"] + len(f["changes"]),
            mapped_genes=f["genes"],
            multi_probe_genes=f["multi"],
            scores=summary[k]["scores"],
            fingerprint=code,
        )

    @lru_cache(maxsize=6)
    def symbols(k):
        _, ids, gs = old_matrix(k)
        return corrected(k, ids, gs)

    def matrix(k):
        x, ids, gs = old_matrix(k)
        return x, ids, symbols(k) if k in FIX else gs

    @lru_cache(maxsize=6)
    def enriched(k):
        names, links = old_genes(k)
        f = FIX[k]
        groups = genes_for(f)
        if (
            len(names) != f["prior_genes"]
            or len(names) + len(groups) != f["genes"]
            or groups.keys() & set(names)
        ):
            raise ValueError("Gene order mismatch.")
        return names + tuple(groups), links + tuple(
            "|".join(t["probe"] for t in v) for v in groups.values()
        )

    def genes(k):
        return enriched(k) if k in FIX else old_genes(k)

    @lru_cache(maxsize=2)
    def full(k):
        a = updated[k]
        base = np.load(arrays.DATA / (k + ".npy"), mmap_mode="r", allow_pickle=False)
        extra = np.load(EXTRA / (k + ".extra.npy"), allow_pickle=False)
        if (
            base.shape != (FIX[k]["prior_genes"], a["n"])
            or len(extra) + len(base) != a["mapped_genes"]
        ):
            raise ValueError("Gene matrix length mismatch.")
        out = np.concatenate((base, extra))
        out.flags.writeable = False
        return out

    def aggregate(k):
        if k not in FIX:
            return old_aggregate(k)
        names, links = genes(k)
        return full(k), links.__getitem__, names.__getitem__, updated[k]["units"]

    def resolve(d):
        r, k, m = old_resolve(d)
        if k in FIX:
            extra = FIX[k]["changes"]
            note = "Additional annotations use exact platform GeneIDs and official HGNC symbols. See the probe annotation TSV."
            m = dict(m, source=m.get("source", "") + " " + note, probe_updates=extra)
        return r, k, m

    def download(d):
        # The old annotation writer captured the original probe resolver. Keep the first
        # six columns and append provenance for additions. Unmodified rows stay blank.
        if d.get("view") != "annotation":
            return old_download(d)
        _, k, m = resolve(d)
        if k not in FIX:
            return old_download(d)
        _, ids, gs = matrix(k)
        loc = {g: i + 1 for i, g in enumerate(genes(k)[0])}
        counts = Counter(gs)
        changes = {t["row"]: t for t in FIX[k]["changes"]}
        cols = [
            "Source row",
            "Source ID",
            "Gene",
            "Gene row",
            "Features per gene",
            "Platform",
            "Added annotation field",
            "Added GeneID",
            "Added HGNC",
            "Added Ensembl",
        ]

        def rows():
            for j, (p, g) in enumerate(zip(ids, gs), 1):
                change = changes.get(j, {})
                gid = change.get("gene_id", "")
                ref = EVIDENCE.get(gid, {})
                yield [
                    j,
                    p,
                    g,
                    loc.get(g),
                    counts[g] if g else None,
                    m["platform"],
                    change.get("field"),
                    gid,
                    ref.get("hgnc"),
                    ref.get("ensembl"),
                ]

        return (
            f"HiMOHub-{k}-annotation.tsv",
            "text/tab-separated-values; charset=utf-8",
            bk.export(cols, rows()),
        )

    arrays.ARRAYS.update(updated)
    arrays.DATA = Data(arrays.DATA)
    arrays.genes = genes
    arrays.aggregate = aggregate
    bk.matrix, bk.resolve, bk.download = matrix, resolve, download
    cached.array237 = True
