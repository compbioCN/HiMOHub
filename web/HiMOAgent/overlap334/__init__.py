"""Study-scoped reuse among tested S300 rows. No individual identifiers at runtime."""

from functools import lru_cache
from itertools import combinations
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
KEY = ("key", "field", "case", "ref")
VERIFY = ("kind", "project", "source", "study", "disease", "control", "site", "tissue")


def signature(row):
    return tuple(row[k] for k in KEY)


def label(row):
    provider, _, accession = row["study"].partition("/")
    if provider in ("HCA", "CELLxGENE"):
        return f"{provider} {accession[:8]}"
    return row["project"]


@lru_cache(maxsize=1)
def _index():
    data = json.loads((ROOT / "aggregate.json").read_bytes())
    for name, digest in data["inputs"].items():
        if name not in ("rnacatalog296/public296.json.gz", "rnaeffects300/public300.json.gz"):
            raise ValueError("Unexpected RNA source.")
        if hashlib.sha256((ROOT.parent / name).read_bytes()).hexdigest() != digest:
            raise ValueError("RNA catalog changed. Refresh the overlap table.")
    nodes = {signature(x): x for x in data["nodes"]}
    edges = {(e["left"], e["right"]): e for e in data["edges"]}
    possible = {
        (x["i"], y["i"]) for x, y in combinations(nodes.values(), 2) if x["source"] == y["source"]
    }
    if (
        data["schema"] != 1
        or len(data["inputs"]) != 2
        or len(nodes) != len(data["nodes"])
        or set(edges) != possible
        or len(edges) != len(data["edges"])
    ):
        raise ValueError("Incomplete RNA overlap table.")
    return nodes, edges


def audit(rows):
    """Count tested designs once, regardless of gene. Edges index original input positions.

    A missing edge means no shared registered source, NOT independence. Positive edges
    quantify shared fitted donors or shared measurements. Zero means same registered
    source, no shared codes in those fitted designs. Never add up pair intersections.
    """
    nodes, pairs = _index()
    keep = {}
    for i, row in enumerate(rows):
        if row.get("effect_status") != "tested":
            continue
        x = nodes.get(signature(row))
        if x is None or any(row.get(k) != x[k] for k in VERIFY):
            raise ValueError("Use unmodified S300 RNA comparison rows.")
        # All tested symbols on repeated designs in this catalog have complete coverage.
        # If that changes, resolve gene-specific membership before reporting any overlap.
        if x["repeated"] and (row.get("test_unit"), row.get("test_n1"), row.get("test_n2")) != (
            x["unit"],
            x["case_n"],
            x["ref_n"],
        ):
            raise ValueError("Changed test membership. Recheck gene-specific coverage.")
        keep.setdefault(x["i"], (i, x))
    edges = []
    for (i, x), (j, y) in combinations(keep.values(), 2):
        if x["source"] != y["source"]:
            continue
        pair = pairs[tuple(sorted((x["i"], y["i"])))]
        edges.append(dict(pair, left=i, right=j))
    return dict(
        comparisons=len(keep),
        projects=len({x["study"] for _, x in keep.values()}),
        sources=len({x["source"] for _, x in keep.values()}),
        edges=edges,
    )
