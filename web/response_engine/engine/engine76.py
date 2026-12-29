"""Full-study summaries for public UMAP expression views, using the single-cell index."""

from urllib.parse import urlencode
import re
import numpy as np

_FIELDS = {"id", "level", "gene", "program"}
_LEVELS = ("local", "lineage", "subtype")
_browser = None


def install(c):
    """Bind the already-loaded, read-only gene index after single-cell has merged groups."""
    global _browser
    b, sc30 = c["b"], c["sc_service30"]
    if _browser is b:
        return
    if _browser is not None:
        raise RuntimeError("Another atlas is already bound.")
    public = {r["sc"] for r in c["public_cat"]["rows"] if r.get("sc") is not None}
    genes = b.sc._GENES
    if (
        public != set(range(260))
        or len(sc30.AUDIT) != 260
        or sum(r["profiles"] for r in sc30.AUDIT) != 23_031_807
        or b.data.shape != (len(genes), len(b.labels), 3)
        or b.data.flags.writeable
        or len(b.sc._GENEMAP) != len(genes)
        or any(b.sc._GENEMAP.get(g.upper()) != j for j, g in enumerate(genes))
    ):
        raise RuntimeError("The public study index and the selected atlas do not match.")
    for i, audit in enumerate(sc30.AUDIT):
        info = b.sc.info(i)
        if (info["id"], info["project"], info["n"]) != (i, audit["project"], audit["profiles"]):
            raise RuntimeError("Study metadata do not match the selected atlas.")
        for level in _LEVELS:
            labels = info["fields"][level]
            if (
                sum(t["n"] for t in labels) != info["n"]
                or len({t["label"] for t in labels}) != len(labels)
                or [b.labels[j] for j in b.ixs[i, level]]
                != [[i, level, t["label"], t["n"]] for t in labels]
            ):
                raise RuntimeError("Expression groups do not match the study map.")
    _browser = b


def _selection(sc, q):
    if (
        not isinstance(q, dict)
        or set(q) != _FIELDS
        or any(type(v) is not str for v in q.values())
        or not re.fullmatch(r"0|[1-9][0-9]{0,2}", q["id"])
        or int(q["id"]) >= 260
        or q["level"] not in _LEVELS
        or bool(q["gene"]) == bool(q["program"])
    ):
        raise ValueError("Choose a public study, an annotation and one gene or program.")
    i = int(q["id"])
    if q["gene"]:
        g = q["gene"]
        if len(g) > 64 or not g.isascii() or g.upper() not in sc._GENEMAP:
            raise ValueError("Select one exact atlas gene symbol.")
        j = sc._GENEMAP[g.upper()]
        return i, sc._GENES[j], [j], [j]
    name = q["program"]
    if len(name) > 128 or name not in sc._SIGNATURES or name not in sc.programs(i):
        raise ValueError("Select a program available in this study.")
    panel = [sc._GENEMAP[g.upper()] for g in sc._SIGNATURES[name]]
    used = sc.programs(i)[name]
    if (
        not used
        or len(used) * 5 < len(panel) * 4
        or len(set(panel)) != len(panel)
        or [g for g in panel if g in used] != used
    ):
        raise ValueError("The program panel could not be verified.")
    return i, "", used, panel


def _stats(size, measured, positive, total, is_gene):
    n = int(measured)
    detected = is_gene and n > 0
    return dict(
        profiles=size,
        measured=n,
        positive=int(positive) if detected else None,
        mean=float(total / n) if n else None,
        pct=float(100 * positive / n) if detected else None,
    )


def resolve(query):
    """Return new public metadata and full-study statistics, without cell records."""
    b = _browser
    i, gene, idx, panel = _selection(b.sc, query)
    program, level = query["program"], query["level"]
    info = b.sc.info(i)
    labels = info["fields"][level]
    sizes = np.asarray([t["n"] for t in labels])
    # single-cell stores (expression sum, measured count, positive count) per named
    # group. Select only requested genes and groups from the memory-mapped index.
    data = b.data[np.ix_(idx, b.ixs[i, level])].astype(np.float64)
    sums, n, p = data.transpose(2, 0, 1)
    if (
        not np.isfinite(data).all()
        or (data < 0).any()
        or (n > sizes).any()
        or (p > n).any()
        or ((p > 0) != (sums > 0)).any()
        or (program and (n != sizes).any())
    ):
        raise ValueError("Complete expression summaries are unavailable for this selection.")
    # The lineage partition is a fixed reference for project totals. Using it for
    # all three levels avoids tiny level-dependent changes from stored float sums.
    project = data.sum(axis=1)
    if level != "lineage":
        reference = b.data[np.ix_(idx, b.ixs[i, "lineage"])].sum(axis=1, dtype=np.float64)
        if not np.array_equal(project[:, 1:], reference[:, 1:]) or not np.allclose(
            project[:, 0], reference[:, 0], rtol=1e-6, atol=0
        ):
            raise ValueError("Expression totals disagree between annotation levels.")
        project = reference
    measured = int(project[0, 1])
    # A panel score is the mean over members measured on every profile. Group
    # totals are sums of scores, not counts of profiles with a positive score.
    totals = sums.mean(axis=0)
    rows = [
        dict(
            index=j,
            label=t["label"],
            color=t["color"],
            **_stats(t["n"], n[0, j], p[0, j], totals[j], bool(gene)),
        )
        for j, t in enumerate(labels)
    ]
    used = idx if measured else []
    kind = "gene" if gene else "program"
    title = gene or program
    url = "/study?" + urlencode({"id": i, "tab": "map", "group": level, kind: title})
    return dict(
        id=i,
        project=info["project"],
        level=level,
        gene=gene,
        program=program,
        title=title,
        kind=kind,
        url=url,
        rows=rows,
        genes=len(used),
        total_genes=len(panel),
        members=[b.sc._GENES[g] for g in used],
        missing=[b.sc._GENES[g] for g in panel if g not in used],
        **_stats(info["n"], measured, project[0, 2], project[:, 0].mean(), bool(gene)),
    )
