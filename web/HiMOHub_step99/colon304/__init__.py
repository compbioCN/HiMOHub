"""GSE179285 exact-segment measurement groups. Original comparisons remain unchanged."""

from pathlib import Path
from urllib.parse import urlencode
from itertools import combinations
import hashlib, json, re

ROOT = Path(__file__).resolve().parent
KEY = "m1028_e9b6e8552663"
SOURCE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179285"


def catalog_signature(r):
    orig = ["Disease", "Disease · colon", "Disease · ileum", "Tissue"]
    raw = json.dumps(
        [int(r["idx"]), r["n"], {k: r["fields"][k] for k in orig}],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    return hashlib.sha256(raw).hexdigest()


def _source():
    payload = json.loads((ROOT / "public304.json").read_bytes())
    if payload["key"] != KEY or len(payload["specs"]) != 10:
        raise ValueError("Unexpected biopsy group registry.")
    return payload


def specs():
    return _source()["specs"]


def links(gene="", *, reverse=False):
    """JSON-safe summary and full-result URLs. Never infer visits or paired subjects."""
    if not isinstance(gene, str) or not re.fullmatch("[A-Za-z0-9_.-]{0,60}", gene.strip()):
        raise ValueError("Choose one gene symbol.")
    gene = gene.strip().upper()
    records = []
    for t in specs():
        rec = {k: v for k, v in t.items() if k not in ("arms", "new", "name")}
        a, b = (t["ref"], t["case"]) if reverse else (t["case"], t["ref"])
        query = dict(
            idx=1028,
            key=KEY,
            selected=KEY,
            field=t["name"],
            mode="contrast",
            level="gene",
            a=a,
            b=b,
        )
        if gene:
            query["find74"] = gene
        url = "/assay?" + urlencode(query)
        plot = (
            "/assay?"
            + urlencode(dict(idx=1028, key=KEY, field=t["name"], mode="expression", gene=gene))
            if gene
            else None
        )
        rec.update(
            idx=1028,
            key=KEY,
            field=t["name"],
            gene=gene,
            a=a,
            b=b,
            n1=len(t["arms"][a]),
            n2=len(t["arms"][b]),
            url=url,
            plot=plot,
            source_url=SOURCE,
        )
        records.append(rec)
    return records


def _identity(a, b):
    return tuple(sorted((tuple(sorted(a)), tuple(sorted(b)))))


def install(cached):
    svc = cached.svc
    if getattr(svc, "colon304", None):
        return
    current = svc.INDEX[KEY]
    payload = _source()
    slots = payload["specs"]
    matrix = svc.bulk.S / (KEY + ".json")
    if hashlib.sha256(matrix.read_bytes()).hexdigest() != payload["source_sha256"]:
        raise ValueError("GSE179285 source or column order has changed.")
    if catalog_signature(current) != payload["signature"] or any(current["donors"] or []):
        raise ValueError("GSE179285 donor linkage or matrix assignments have changed.")
    active = svc.scopes270[KEY]
    plots = svc.bulk.tissue274[KEY]
    fields = current["fields"]
    fingerprint = {
        _identity(a, b) for arms in fields.values() for a, b in combinations(arms.values(), 2)
    }
    fresh = {}
    for t in slots:
        f = t["name"]
        groups = t["arms"]
        if f in fields or f in fresh or f in plots or t["paired"] or len(groups) != 2:
            raise ValueError("Ambiguous biopsy contrast.")
        case, ref = t["case"], t["ref"]
        a, b = groups[case], groups[ref]
        parent = fields[t["original"]]
        if not (
            set(a) <= set(parent[t["original_case"]]) and set(b) <= set(parent[t["original_ref"]])
        ):
            raise ValueError("Biopsy subset differs from parent grouping.")
        signature = _identity(a, b)
        if (
            len(set(a + b)) != len(a + b)
            or min(a + b) < 1
            or max(a + b) > current["n"]
            or signature in fingerprint
        ):
            raise ValueError("Duplicate or invalid biopsy columns.")
        fingerprint.add(signature)
        ix, iy, check = svc.design(dict(current, fields={f: groups}), dict(field=f, a=case, b=ref))
        if (
            check["paired"]
            or check["collapsed"]
            or check["missingDonor"] != len(a + b)
            or ix != [[n - 1] for n in a]
            or iy != [[n - 1] for n in b]
        ):
            raise ValueError("This release uses different comparison units.")
        fresh[f] = t
    # Commit all three public entry points only after the complete batch passes.
    fields.update({f: t["arms"] for f, t in fresh.items()})
    active.extend(slots)
    plots.update(fresh)
    svc.colon304 = slots


def matrix(js):
    """Apply only to the comparison form. The original replay/lookup logic stays intact."""
    hook = "    pathology282()\n"
    mark = "   function segment304(){"
    if mark in js:
        if js.count(mark) == js.count("    segment304()\n") == 1:
            return js
        raise ValueError("Unexpected partial S304 import.")
    anchor = "   function pathology282(){"
    if js.count(hook) != 1 or js.count(anchor) != 1:
        raise ValueError("Expected the biopsy context from S282.")
    source = _source()
    parts = {}
    for t in source["specs"]:
        parts[t["name"]] = {
            k: v
            for k, v in t.items()
            if k
            in (
                "segment",
                "case",
                "ref",
                "scope",
                "counts",
                "common_batches",
                "original",
                "original_case",
                "original_ref",
                "alternate",
            )
        }
    context = dict(items=parts, parents=source["original"], url=SOURCE)
    raw = (ROOT / "context.js").read_text()
    raw = raw.replace(
        "__SOURCE304__", json.dumps(context, ensure_ascii=False, separators=(",", ":"))
    )
    return js.replace(anchor, raw + "\n" + anchor).replace(hook, hook + "    segment304()\n")


def build(out, src):
    js = matrix(Path(src).read_text())
    (Path(out) / "matrix44.js").write_text(js)
