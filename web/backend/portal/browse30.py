"""Per-project descriptive means, detection, and paired gene queries. Never treat cells as donors."""

import json, re, csv, sys, collections, itertools
from pathlib import Path
import numpy as np
from functools import lru_cache
from urllib.parse import urlencode

W = Path(__file__).resolve().parents[1]
D = W / "index"
from perstudy import service as sc
from omics import service as assays

C = json.loads((D / "catalog.json").read_text())
ROWS = C["rows"]
S = C["studies"]
labels = json.loads((D / "labels.json").read_text())
data = np.load(D / "data.npy", mmap_mode="r")
assert data.shape == (len(sc._GENES), len(labels), 3)
cm = np.load(D / "coexpr.npy", mmap_mode="r")
cl = json.loads((D / "coexpr.json").read_text())
ixs = collections.defaultdict(list)
for ix, (i, l, t, n) in enumerate(labels):
    ixs[i, l].append(ix)
sym = sc._GENES


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


source = {int(row["id"]): row["block"] for row in read(sc.H / "units.tsv") if int(row["keep"])}
assert len(source) == 260
if (D / "mesh.json").exists():
    for d, m in zip(C["diseases"], json.loads((D / "mesh.json").read_text()), strict=True):
        d.update(m)
for j in S:
    j["source"] = source[j["id"]]
assert len(set(source.values())) == 240, len(set(source.values()))
# Registry-level flags from deposit annotations, independent of the profile treatment label.
hints = {
    x["project"]: x["treatment_hint"].split("|")
    for x in read(W.parent / "source_registry/tables/studies.tsv")
}
for r in ROWS:
    r["design"] = [i for i in hints.get(r["project"], []) if i]
for s in S:
    assert ROWS[s["idx"]]["sc"] == s["id"]
with (W.parent / "cellular_landscape/differential/catalog.json").open() as f:
    de = json.load(f)
    C["de"] = de["status"]
    for s in S:
        s["contrasts"] = len(de["projects"][str(s["id"])]["contrasts"])
    del de
bykey = {k: t["idx"] for t in ROWS for k in t["tables"]}
C["bykey"] = bykey
C["nTables"] = len(assays.keys)
C["nGenes"] = len(sym)
C["nSources"] = len(set(source.values()))
C["profiles"] = {
    k: sum(int(i[k]) for i in read(W / "sc30/input_coverage.tsv"))
    for k in (
        "profiles",
        "cells",
        "nuclei",
        "nonzero_values",
        "local_groups",
        "lineage_groups",
        "subtype_groups",
        "local_top_markers",
        "lineage_top_markers",
        "subtype_top_markers",
    )
}


def ids(d):
    values = list(dict.fromkeys(int(i) for i in d.get("ids", "").split(",") if i))
    if not values:
        values = [i["id"] for i in S]
    if any(i < 0 or i >= 260 for i in values):
        raise ValueError("Unknown project.")
    if d.get("dx"):
        values = [i for i in values if set(d["dx"].split(",")) & set(ROWS[S[i]["idx"]]["codes"])]
    if d.get("tech"):
        values = [i for i in values if d["tech"] in S[i]["modality"]]
    if d.get("has"):
        values = [i for i in values if d["has"] in S[i]["lineage"]]
    return values


def parse(d):
    g = sc.parse(d)
    if not g:
        raise ValueError("Enter a gene symbol.")
    return g


def levels(d):
    level = d.get("level", "lineage")
    if level not in ("lineage", "subtype", "local", "project", "general"):
        raise ValueError("Choose a valid grouping.")
    return level


def rows(d):
    group = levels(d)
    pop = d.get("population", "")
    lin = d.get("lineage", "")
    genes = parse(d)
    res = []
    for i in ids(d):
        if group == "general":
            scheme = general(dict(id=i, view="info"))["rows"]
            keys = S[i]["lineage"]
            table = data[np.ix_(genes, ixs[i, "lineage"])]
            for rec in scheme:
                t = rec["label"]
                if pop and pop != t:
                    continue
                part = table[:, [parent[l] == t for l in keys]].sum(axis=1, dtype="d")
                for a, j in enumerate(genes):
                    sm, meas, det = part[a]
                    count = int(meas)
                    yield dict(
                        id=i,
                        population=t,
                        profiles=rec["n"],
                        gene=sym[j],
                        measured=count,
                        detected=int(det),
                        mean=round(float(sm) / count, 6) if count else None,
                        pct=round(float(det) * 100 / count, 4) if count else None,
                    )
            continue
        fields = ixs[i, "lineage" if group == "project" else group]
        v = data[np.ix_(genes, fields)]
        if group == "project":
            v = v.sum(axis=1, keepdims=True, dtype="d")
        for k in range(v.shape[1]):
            t, n = ("All profiles", S[i]["n"]) if group == "project" else labels[fields[k]][2:]
            if pop and t != pop:
                continue
            if lin and group in ("lineage", "subtype") and (C["subtypes"].get(t, t) != lin):
                continue
            for a, j in enumerate(genes):
                sm, meas, det = v[a, k]
                count = int(meas)
                yield dict(
                    id=i,
                    population=t,
                    profiles=n,
                    gene=sym[j],
                    measured=count,
                    detected=int(det),
                    mean=round(float(sm) / count, 6) if count else None,
                    pct=round(float(det) * 100 / count, 4) if count else None,
                )


def expression(d):
    hits = list(rows(d))
    k = d.get("sort", "mean")
    if k not in ["id", "population", "profiles", "gene", "measured", "detected", "mean", "pct"]:
        raise ValueError("Unknown sort key.")
    hits.sort(
        key=lambda row: row[k] if row[k] != None else -1, reverse=d.get("order", "desc") == "desc"
    )
    a = max(0, int(d.get("offset", 0)))
    limit = min(4000, max(1, int(d.get("limit", 300))))
    return dict(
        count=len(hits),
        measured=sum(bool(r["measured"]) for r in hits),
        projects=len(set(r["id"] for r in hits if r["measured"])),
        rows=hits[a : a + limit],
    )


def corr(d):
    genes = parse(d)
    i = genes[0]
    allowed = set(ids(d))
    lin = d.get("lineage", "")
    if lin and lin not in C["lineages"]:
        raise ValueError("Choose a cell type.")
    chosen = [
        (k, j) for k, (j, t) in enumerate(cl) if j in allowed and t == lin and np.isfinite(cm[k, i])
    ]
    a = np.array([k for k, j in chosen], int)
    if len(genes) == 2:
        points = [
            dict(id=j, x=float(cm[k, i]), y=float(cm[k, genes[1]]))
            for k, j in chosen
            if np.isfinite(cm[k, genes[1]])
        ]
    else:
        points = []
    if len(a) < 5:
        return dict(rows=[], points=points, projects=len(a))
    # Cross-project Pearson coefficients with pairwise exclusion of unmeasured genes.
    x = cm[a, i].astype("d")
    v = cm[a].astype("d")
    ok = np.isfinite(v)
    v[~ok] = 0
    n = ok.sum(0)
    den = n.clip(min=1)
    sx = x @ ok
    sy = v.sum(0)
    sxx = (x * x) @ ok - sx * sx / den
    syy = (v * v).sum(0) - sy * sy / den
    r = (x @ v - sx * sy / den) / np.sqrt(
        np.where((sxx > 1e-12) & (syy > 1e-12), sxx * syy, np.nan)
    )
    r[i] = np.nan
    js = np.flatnonzero((n >= max(5, len(a) * 0.6)) & np.isfinite(r))
    js = js[np.argsort(-np.abs(r[js]))]
    if len(genes) == 2:
        js = [genes[1]] if n[genes[1]] >= 5 and np.isfinite(r[genes[1]]) else []
    return dict(
        projects=len(a),
        points=points,
        rows=[dict(gene=sym[j], r=round(float(r[j]), 6), projects=int(n[j])) for j in js[:200]],
    )


def pair(d):
    i = int(d["id"])
    if not 0 <= i < len(S):
        raise ValueError("Invalid study.")
    genes = parse(d)
    if len(genes) != 2:
        raise ValueError("Enter two different gene symbols.")
    group = levels(d)
    if group in ("project", "general"):
        group = "lineage"
    a = sc.values(i, genes)
    with np.load(sc.path(i) / "layout.npz") as z:
        c = z[group]
    ok = np.isfinite(a).all(axis=1)

    def stats(name, ix):
        x, y = a[ix].T
        n = len(x)
        r = np.corrcoef(x, y)[0, 1] if n >= 5 and np.ptp(x) > 0 and np.ptp(y) > 0 else None
        return dict(
            population=name,
            measured=n,
            both=int(((x > 0) & (y > 0)).sum()),
            r=round(float(r), 5) if r is not None else None,
        )

    tab = [stats("All profiles", ok)] + [
        stats(t["label"], ok & (c == j)) for j, t in enumerate(sc.info(i)["fields"][group])
    ]
    j = int(d.get("index", 0))
    if not 0 <= j < len(tab):
        raise ValueError("Unknown cell type.")
    ix = ok if j == 0 else ok & (c == j - 1)
    h, x, y = np.histogram2d(
        *a[ix].T, bins=45, range=[[0, max(0.01, float(a[ix, k].max(initial=0)))] for k in [0, 1]]
    )
    return dict(rows=tab, h=h.astype("i").tolist(), x=x.tolist(), y=y.tolist())


def breakdown(d):
    i = int(d["id"])
    if not 0 <= i < len(S):
        raise ValueError("Invalid study.")
    group = d.get("level", "lineage")
    split = d.get("by", "arm")
    f = sc.info(i)["fields"]
    if group not in f or split not in f:
        raise ValueError("Unknown annotation.")
    with np.load(sc.path(i) / "layout.npz") as z:
        c = z[group]
        b = z[split]
    n = np.zeros((len(f[split]), len(f[group])), dtype=int)
    np.add.at(n, (b, c), 1)
    return dict(
        rows=[
            dict(
                stratum=p["label"],
                population=t["label"],
                profiles=int(n[k, j]),
                total=int(n[k].sum()),
                pct=round(float(n[k, j]) * 100 / max(int(n[k].sum()), 1), 3),
            )
            for k, p in enumerate(f[split])
            for j, t in enumerate(f[group])
        ]
    )


def compare(d):
    keys = list(dict.fromkeys(d.get("keys", "").split(",")))
    if len(keys) > 20 or any(k not in assays.keys for k in keys):
        raise ValueError("Select 1 to 20 results.")
    import version17

    return dict(
        rows=[
            dict(result=k, study=assays.keys[k]["project"], contrast=assays.keys[k]["name"], **r)
            for k in keys
            for r in version17.compare({"key": k, "q": d.get("gene", "")})["rows"]
        ]
    )


def intent(d):
    q = d.get("q", "").strip()
    if not 1 <= len(q) <= 480:
        raise ValueError("Enter a short public research question.")
    tokens = [t.rstrip(".") for t in re.findall(r"[a-zA-Z][a-zA-Z0-9_.-]*", q)]
    abbrev = "RA SLE axSpA SjD SSc PM DM BD PsA Gout Still AAV CD UC CG AIH PBC MASH AP CP CeD Asthma COPD IPF CF Rhinitis CRS MS NMOSD AD PD GBS ASCVD Myocarditis T2D Obesity PsO AtD Vitiligo Acne Pemphigus HS IgAN LN anti-GBM IC Endometriosis Prostatitis Perio Gingivitis PI OLP RAS MMP OSF OC Pulpitis Apical Sepsis MAS".split()
    dx = [
        x["disease_id"]
        for i, x in enumerate(C["diseases"])
        if x["label"].lower() in q.lower() or x["disease"] in q or abbrev[i] in tokens
    ]
    g = list(
        dict.fromkeys(
            t.upper()
            for t in tokens
            if t.upper() in sc._GENEMAP
            and (t.isupper() or any(ch.isdigit() for ch in t))
            and t not in abbrev
        )
    )
    g = [
        t
        for t in g
        if t
        not in [
            "A",
            "T",
            "IF",
            "GO",
            "OR",
            "AND",
            "IN",
            "AS",
            "IS",
            "AT",
            "DO",
            "WAS",
            "CAN",
            "CELL",
            "CD",
            "RA",
            "MS",
        ]
    ][:8]
    acc = [t.upper() for t in tokens if re.fullmatch("GSE[0-9]+|E-MTAB-[0-9]+|OMIX[0-9]+", t, re.I)]
    refs = [s for s in S if ROWS[s["idx"]]["project"].lower() in q.lower()]
    if refs:
        acc = [ROWS[s["idx"]]["project"].split("/")[-1].upper() for s in refs]
    choose = [
        s
        for s in S
        if (not acc or ROWS[s["idx"]]["project"].split("/")[-1].upper() in acc)
        and (not dx or set(dx) & set(ROWS[s["idx"]]["codes"]))
    ]
    hit = None
    for key, n in [
        ("fibroblast|成纤维", "Fibroblasts"),
        ("monocyte|macrophage|髓系|单核细胞|巨噬", "Monocytes / macrophages"),
        ("epitheli|上皮", "Epithelial cells"),
        ("endotheli|内皮", "Endothelial cells"),
        ("plasma cell|浆细胞", "Plasma cells / plasmablasts"),
        ("neutrophil|中性粒", "Neutrophils"),
        (r"\bT[ -]?cells?|T细胞", "T cells"),
        (r"\bB[ -]?cells?|B细胞", "B cells"),
    ]:
        if re.search(key, q, re.I):
            hit = n
            break
    for lineage in C["lineages"]:
        if lineage.lower() in q.lower():
            hit = lineage
            break

    def link(page, **d):
        return "/" + page + "?" + urlencode(d)

    if not choose:
        return dict(
            title="No matching atlas project",
            rows=[],
            url=link("datasets", q=acc[0] if acc else "", dx=",".join(dx)),
        )
    if len(g) == 1 and re.search("marker|标记|标志", q, re.I):
        query = dict(
            level="subtype" if re.search("subtype|亚群", q, re.I) else "lineage",
            gene=g[0],
            ids=",".join(str(s["id"]) for s in choose) if acc or len(dx) > 1 else "",
            dx=dx[0] if len(dx) == 1 else "",
            lineage=hit or "",
        )
        tab = rankgene(query)
        return dict(
            title=f"{tab['gene']} · {len(tab['rows'])} tested groups by mean difference",
            url=link("gene", view="marker", **query),
            rows=[
                dict(
                    project=ROWS[S[r["id"]]["idx"]]["project"],
                    **{k: r[k] for k in ("population", "n", "rest", "mean", "other", "delta", "q")},
                )
                for r in tab["rows"][:10]
            ],
        )
    if len(g) == 1 and re.search("correlat|co.express|相关|共表达", q, re.I) and len(choose) == 1:
        i = choose[0]["id"]
        z = partners(dict(id=i, gene=g[0], lineage=hit or ""))
        return dict(
            title=f"{g[0]} · {z['eligible']} eligible partners",
            url=link("gene", view="within", ids=str(i), gene=g[0], lineage=hit or ""),
            rows=z["rows"][:10],
        )
    if re.search("marker|标记|标志", q, re.I) and len(choose) > 1:
        subset = [s for s in choose if not hit or hit in s["lineage"]]
        import sc_service30

        out = []
        for s in subset[:12]:
            i = s["id"]
            j = s["lineage"].index(hit) if hit else 0
            if not hit:
                out.append(
                    dict(
                        project=ROWS[s["idx"]]["project"],
                        profiles=s["n"],
                        cell_types=len(s["lineage"]),
                    )
                )
                continue
            a = sc_service30.query(
                dict(
                    view="markers",
                    id=str(i),
                    group="lineage",
                    index=str(j),
                    limit="3",
                    direction="up",
                    sort="score",
                )
            )
            out.append(
                dict(
                    project=ROWS[s["idx"]]["project"],
                    population=hit,
                    genes=", ".join(x["gene"] for x in a.get("rows", [])) or "No eligible markers",
                    tested=a.get("tested", 0),
                )
            )
        return dict(
            title=(hit + " markers" if hit else "Choose a project or specify a cell type")
            + f" · showing {len(out)} of {len(subset)} studies",
            rows=out,
            url=link("datasets", access="sc", dx=dx[0] if len(dx) == 1 else ""),
        )
    if re.search("marker|标记|标志", q, re.I):
        s = choose[0]
        i = s["id"]
        ts = s["lineage"]
        if hit and hit not in ts:
            return dict(
                title="This study has no profiles for that type.", rows=[], url=link("study", id=i)
            )
        if not hit:
            return dict(
                title="Choose a cell type to explore marker genes",
                rows=[
                    dict(population=e["label"], profiles=e["n"])
                    for e in sc.info(i)["fields"]["lineage"]
                ],
                url=link("study", id=i, tab="markers"),
            )
        j = ts.index(hit)
        import sc_service30

        a = sc_service30.query(
            dict(
                view="markers",
                id=str(i),
                group="lineage",
                index=str(j),
                limit="8",
                direction="up",
                sort="score",
            )
        )
        return dict(
            title=ROWS[s["idx"]]["project"] + " · " + ts[j] + " markers",
            rows=[
                {k: x.get(k) for k in ["gene", "mean", "other", "pct", "q"]}
                for x in a.get("rows", [])
            ],
            url=link("study", id=i, tab="markers", index=j),
        )
    if g:
        l = "subtype" if re.search("subtype|亚群", q, re.I) else "lineage"
        a = dict(
            level=l,
            gene=",".join(g),
            ids=",".join(str(s["id"]) for s in choose) if acc or len(dx) > 1 else "",
            dx=dx[0] if len(dx) == 1 else "",
            lineage=hit or "",
        )
        if len(g) == 2 and re.search("correlat|相关", q, re.I):
            if len(choose) == 1:
                i = choose[0]["id"]
                b = pair(dict(a, id=i))
                return dict(
                    title="Within-project correlations",
                    rows=[r for r in b["rows"] if not hit or r["population"] == hit][:10],
                    url=link("study", id=i, tab="pair", gene=a["gene"]),
                )
            b = corr(a)
            return dict(
                title="Correlation of project means",
                rows=b["rows"],
                url=link("gene", **a, view="corr"),
            )
        m = expression(dict(a, limit=10))
        return dict(
            title=f"{m['projects']} projects with measured expression · highest group means",
            url=link("gene", **a),
            rows=[
                dict(
                    project=ROWS[S[r["id"]]["idx"]]["project"],
                    **{k: r[k] for k in ("population", "gene", "measured", "mean", "pct")},
                )
                for r in m["rows"]
                if r["measured"]
            ],
        )
    if acc or dx:
        return dict(
            title=str(len(choose)) + " atlas projects",
            rows=[
                dict(
                    project=ROWS[s["idx"]]["project"],
                    profiles=s["n"],
                    donor_codes=s["donors"],
                    genes=s["measured"],
                )
                for s in choose[:12]
            ],
            url=link("datasets", dx=",".join(dx), q=acc[0] if acc else "", access="sc"),
        )
    return dict(
        title="Try a gene symbol, disease name or accession. For a program or publication, use the research workspace.",
        rows=[],
        url="/agent",
    )


compartments = {
    "Lymphoid": "T cells|B cells|Natural killer cells|Innate lymphoid cells|Plasma cells / plasmablasts",
    "Myeloid": "Monocytes / macrophages|Neutrophils|Microglia|Dendritic cells|Basophils|Eosinophils|Mast cells",
    "Blood progenitors, erythroid & platelets": "Erythroid cells|Blood progenitors|Platelets / megakaryocytes",
    "Vascular": "Endothelial cells|Mural cells",
    "Epithelial & parenchymal": "Hepatocytes|Cholangiocytes|Epithelial cells|Mesothelial cells",
    "Neural": "Other glia|Astrocytes|Oligodendrocyte precursors|Oligodendrocytes|Neurons",
    "Connective & other resident cells": "Fibroblasts|Stellate cells|Chondrocytes|Odontoblasts|Adipocytes|Melanocytes|Cardiomyocytes",
}
parent = {v: k for k, l in compartments.items() for v in l.split("|")}
assert set(parent) == set(C["lineages"])
C["general"] = parent


def overview(d):
    i = int(d["id"])
    if i not in range(260):
        raise ValueError("Unknown study")
    level = d.get("group", "lineage")
    if level not in ("subtype", "lineage", "local"):
        raise ValueError("Unknown annotation.")
    field = sc.info(i)["fields"][level]
    a = sc.query(dict(view="markers", id=i, group=level))["rows"]
    first = {}
    for r in a:
        first.setdefault(r["label"], []).append(r["gene"])
    offset = max(0, int(d.get("offset", 0)))
    used = []
    g = []
    for r in field[offset : offset + 15]:
        z = r["label"]
        used.append(z)
        take = [t for t in first.get(z, []) if t not in g][:2]
        g.extend(take)
    if not g:
        return dict(labels=used, rows=[], genes=[], count=len(field))
    vals = sc.report(i, level, [sc._GENEMAP[t.upper()] for t in g], [r["label"] for r in field])
    return dict(
        labels=used, rows=[t for t in vals if t["label"] in used], genes=g, count=len(field)
    )


def general(d):
    i = int(d["id"])
    if not 0 <= i < 260:
        raise ValueError("Unknown study")
    v = d.get("view", "info")
    keys = S[i]["lineage"]
    labs = list(dict.fromkeys(parent[k] for k in keys))
    convert = np.array([labs.index(parent[k]) for k in keys])
    counts = (
        np.bincount(convert, weights=[r["n"] for r in sc.info(i)["fields"]["lineage"]])
        .astype(int)
        .tolist()
    )
    if v == "info":
        return dict(rows=[dict(label=t, n=c) for t, c in zip(labs, counts)])
    if v == "map":
        z = sc.query(dict(d, group="lineage"))
        return dict(z, group=convert[z["group"]].tolist(), labels=labs, counts=counts)
    g = parse(d)
    if v == "expression":
        res = []
        for j in g:
            block = data[j, ixs[i, "lineage"], :]
            for k, l in enumerate(labs):
                s, n, p = block[convert == k].sum(0, dtype="d")
                res.append(
                    dict(
                        label=l,
                        gene=sym[j],
                        n=int(n),
                        mean=float(s / n) if n else None,
                        pct=float(p * 100 / n) if n else None,
                    )
                )
        return dict(rows=res)
    if v == "violin":
        a = sc.score(i, g)
        with np.load(sc.path(i) / "layout.npz") as z:
            k = convert[z["lineage"]]
        ok = np.isfinite(a)
        hi = max(0.0001, float(a[ok].max(initial=0)))
        res = []
        for j, l in enumerate(labs):
            x = a[(k == j) & ok]
            n = len(x)
            q = np.quantile(x, [0.25, 0.5, 0.75]).tolist() if n else [None] * 3
            res.append(
                dict(
                    label=l,
                    gene=", ".join(sym[t] for t in g),
                    n=n,
                    mean=float(x.mean()) if n else None,
                    pct=float((x > 0).mean() * 100) if n else None,
                    q25=q[0],
                    q50=q[1],
                    q75=q[2],
                    hist=np.histogram(x, bins=32, range=(0, hi))[0].tolist(),
                )
            )
        return dict(id=i, rows=res, maximum=hi)
    raise ValueError("Unknown operation")


def allmarkers(d):
    import zipfile, sc_service30 as mod

    i = mod._id(d)
    buf = mod._Pipe()
    with zipfile.ZipFile(
        buf, mode="w", compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True
    ) as z:
        z.writestr(
            "README.txt",
            "Study "
            + sc._STUDIES[i]["project"]
            + "\nEach NPY matrix is group x statistic x gene. Order on axis 1: tie-adjusted Z, log2FC, -log10 P and -log10 BH q. Untested entries are NaN. Load the included Python reader and use read(level, index) to recover a full group table. The NPZ archives contain [gene, group] arrays of measured counts n, detections p and summed log expression s. Compare selected cells with the rest of the project, not with patients.\n",
        )
        z.writestr(
            "genes.tsv",
            "gene\tmultiple_source_features\n"
            + "".join(f"{g}\t{int(k > 1)}\n" for g, k in zip(sc._GENES, mod.MAX_FEATURES[i])),
        )
        z.writestr("read.py", (W / "portal/readmarkers.py").read_bytes())
        for l in ["lineage", "subtype", "local"]:
            groups = sc.info(i)["fields"][l]
            z.writestr(
                l + ".tsv",
                "index\tlabel\tprofiles\n"
                + "".join(f"{j}\t{r['label']}\t{r['n']}\n" for j, r in enumerate(groups)),
            )
            with z.open(l + ".npy", "w") as f:
                a = np.load(mod.OUT / f"{i}_{l}.npy").copy()
                a[:, 1, mod.MAX_FEATURES[i] > 1] = np.nan
                np.lib.format.write_array(f, a, allow_pickle=False)
            yield buf.dump()
            z.write(sc.path(i) / (l + "_agg.npz"), l + "_agg.npz")
            yield buf.dump()
    yield buf.dump()


import ctypes, threading

_reduce = ctypes.CDLL(str(Path(__file__).with_name("partners30.so"))).reduce30
_reduce.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int64] + [ctypes.c_void_p] * 7
_reduce.restype = ctypes.c_int
_partner_lock = threading.Semaphore(2)


@lru_cache(maxsize=354)
def _partners(i, seed, lin):
    if lin and lin not in S[i]["lineage"]:
        raise ValueError("Population missing in study")
    ng = len(sym)
    out = np.zeros((ng, 9), dtype="float64")
    if lin:
        with np.load(sc.path(i) / "layout.npz") as z:
            keep = (z["lineage"] == S[i]["lineage"].index(lin)).astype("u1")
    else:
        keep = np.ones(S[i]["n"], dtype="u1")
    x = sc.values(i, [seed]).ravel()
    for u, start, n in sc._UNITS[i]:
        if not sc._COVER[u, seed] or not keep[start : start + n].any():
            continue

        def array(f, dtype):
            m = np.load(sc.path(i) / str(u) / (f + ".npy"), mmap_mode="r")
            return np.require(m, dtype=dtype, requirements=["C", "A"])

        ptr = array("ptr", "i8")
        ix = array("row", "i4")
        v = array("value", "f4")
        arrays = [
            ptr,
            ix,
            v,
            x[start : start + n],
            keep[start : start + n],
            np.ascontiguousarray(sc._COVER[u], dtype="u1"),
            out,
        ]
        if (
            ptr.size != ng + 1
            or ix.size != v.size
            or arrays[3].size != n
            or arrays[4].size != n
            or arrays[5].size != ng
            or x.dtype != np.float32
        ):
            raise ValueError("Invalid study matrix")
        if _reduce(ng, n, len(ix), *[z.ctypes.data for z in arrays]):
            raise ValueError("Invalid sparse index")
    n, sx, xx, nx, sy, yy, xy, ny, both = out.T
    den = np.maximum(1, n)
    vx = xx - sx * sx / den
    vy = yy - sy * sy / den
    ok = (n >= 20) & (nx >= 5) & (ny >= 5) & (vx > 1.0e-10) & (vy > 1.0e-10)
    ok[seed] = False
    j = np.flatnonzero(ok)
    r = np.full(ng, np.nan)
    r[j] = np.clip((xy[j] - sx[j] * sy[j] / n[j]) / np.sqrt(vx[j] * vy[j]), -1, 1)
    return r, n.astype("i4"), both.astype("i4")


def partners(d):
    i = int(d["id"])
    if i not in range(260):
        raise ValueError("Unknown study")
    g = parse(d)
    lin = d.get("lineage", "")
    if len(g) > 2:
        raise ValueError("Enter a gene symbol or pair.")
    with _partner_lock:
        r, n, both = _partners(i, g[0], lin)
    J = np.flatnonzero(np.isfinite(r))
    top = J[np.argsort(-np.abs(r[J]), kind="stable")[:500]]
    if len(g) == 2:
        top = [g[1]] if np.isfinite(r[g[1]]) else []
    return dict(
        id=i,
        eligible=len(J),
        measured=int(n[g[0]]),
        rows=[
            dict(gene=sym[j], r=round(float(r[j]), 6), measured=int(n[j]), both=int(both[j]))
            for j in top
        ],
    )


@lru_cache(maxsize=1)
def marker_index():
    return np.load(D / "rankings.npy", mmap_mode="r"), np.load(
        W / "sc30" / "max_features.npy", mmap_mode="r"
    )


def rankgene(d):
    genes = parse(d)
    group = levels(d)
    if group not in ("lineage", "subtype", "local"):
        raise ValueError("Choose cell type, subtype or local cluster for markers.")
    if len(genes) != 1:
        raise ValueError("Select a single marker gene.")
    v = genes[0]
    lineage = d.get("lineage", "")
    marker, many = marker_index()
    out = []
    measured = 0
    assayed = set()
    for i in ids(d):
        idx = ixs[i, group]
        table = np.asarray(data[v, idx, :], dtype="d")
        tsum, tn, tp = table.sum(0)
        if tn < 1:
            continue
        assayed.add(i)
        for j, k in enumerate(idx):
            label = labels[k][2]
            if (
                lineage
                and group in ("lineage", "subtype")
                and C["subtypes"].get(label, label) != lineage
            ):
                continue
            z, lfc, lp, lq = marker[v, k].astype("d")
            sm, n, p = table[j]
            nr = tn - n
            if n > 0:
                measured += 1
            if not np.isfinite(z):
                continue
            out.append(
                dict(
                    id=i,
                    group=j,
                    population=label,
                    n=int(n),
                    rest=int(nr),
                    mean=round(sm / n, 6),
                    other=round((tsum - sm) / nr, 6),
                    pct=round(p / n * 100, 3),
                    pct_rest=round((tp - p) / nr * 100, 3),
                    delta=round(sm / n - (tsum - sm) / nr, 6),
                    log2fc=None if many[i, v] > 1 or not np.isfinite(lfc) else round(float(lfc), 6),
                    z=round(float(z), 6),
                    p=float(10 ** (-lp)),
                    q=float(10 ** (-lq)),
                    log10q=round(float(lq), 6),
                )
            )
    out.sort(key=lambda t: -t["delta"])
    return dict(rows=out, projects=len(assayed), measured=measured, gene=sym[v])
