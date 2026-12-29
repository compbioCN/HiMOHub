"""Study-local saved-result provenance. Only the optional matrix-info request is augmented."""

from pathlib import Path
import json, subprocess
import numpy as np

D = Path(__file__).resolve().parent
W = D.parents[1]
CARDS = json.loads((D / "links.json").read_text())


def exact_feature(card, key, term):
    """Only match an unambiguous raw feature, never a renamed gene, alias or substring."""
    term = str(term or "").strip().lower()
    if not (term and len(term) <= 80 and term.isascii() and term.isprintable()):
        return ""
    candidates = [
        r for r, v in card["links"].items() if v["matrix"] == key and v["evidence"] == "profile"
    ]
    if len(candidates) != 1:
        return ""
    result = candidates[0]
    # All 580 current original feature inventories were checked as multisets. Use the same
    # two searchable byte columns as the stored profile API. Reject substring collisions,
    # aliases and duplicate probes before supplying any filter to the visible table.
    try:
        with np.load(
            W / "cellular_landscape/omics/cache" / (result + ".npz"), allow_pickle=False
        ) as data:
            raw = data["feature"]
            gene = data["gene"]
        if raw.dtype.kind != "S" or gene.dtype.kind != "S" or len(raw) != len(gene):
            return ""
        name = term.encode()
        hits = 0
        for x in raw.tolist():
            value = x.lower()
            if name in value:
                if name != value or hits:
                    return ""
                hits += 1
        if not hits:
            return ""
        if any(
            name in g.lower() and f.lower() != name for f, g in zip(raw.tolist(), gene.tolist())
        ):
            return ""
        return result
    except (ValueError, OSError, KeyError):
        return ""


def install(bulk):
    if getattr(bulk, "links258", False):
        return
    prior = bulk.query

    def query(d):
        if d.get("view") != "info" or str(d.get("resolve258")) != "1":
            return prior(d)
        card = CARDS.get(str(d.get("idx")))
        if not card:
            return prior(d)
        request = d.get("key", "")
        origin = card["links"].get(request, {}).get("matrix", "")
        value = prior(dict(d, key=origin)) if origin and origin != request else prior(d)
        if (
            card["project"] != value.get("project")
            or card["matrices"] != [m["key"] for m in value["matrices"]]
            or card["comparisons"] != [c["key"] for c in value["comparisons"]]
        ):
            return value
        selected = value["meta"].get("key", "")
        if (origin and selected != origin) or (selected and selected not in card["matrices"]):
            return value
        focus = (
            exact_feature(card, selected, d.get("feature258"))
            if selected and selected == request
            else ""
        )
        return dict(value, result258=dict(links=card["links"], focus=focus, saved=card["saved"]))

    bulk.query = query
    bulk.links258 = True


def once(s, a, b):
    if s.count(a) != 1:
        raise ValueError((s.count(a), a[:120]))
    return s.replace(a, b)


def build(out, assets=None):
    dest = Path(out)
    dest.mkdir(exist_ok=True, parents=True)
    files = {
        "main.js": W / "portal_navigation/public/main.js",
        "bk31.js": W / "agent_assay/public/bk31.js",
        "assay14.js": W / "cluster_annotations/public/assay14.js",
    }
    from .edits258 import patches

    for name, edits in patches.items():
        src = Path((assets or {}).get(name, files[name]))
        s = src.read_text()
        if "/* links258 */" not in s:
            for a, b in edits:
                s = once(s, a, b)
            s = "/* links258 */\n" + s
        (dest / name).write_text(s)
        subprocess.run(["node", "--check", str(dest / name)], check=True)
