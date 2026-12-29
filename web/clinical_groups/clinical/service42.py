"""Read-only project comparisons under the named reference selection."""

import json
from pathlib import Path
import numpy as np
from perstudy import service as sc
from differential import service as de
from groups42 import OUT, D, levels, counts

registry = json.loads((OUT / "registry.json").read_text())


def install(b):
    # Replace only the portal's in-memory index. Previous manuscript snapshots remain immutable.
    extra = D / "clinical/additional.json"
    tests = D / "newde/tests"
    if extra.is_file():
        plus = json.loads(extra.read_text())
        cat = de.getdata()
        old = de.getmodel
        for row in plus["projects"]:
            i = row["id"]
            p = cat["projects"][str(i)]
            assert not p["contrasts"] and p["project"] == row["project"]
            p.update(row)
            registry[i].update(abundance=bool(p["proportions"]), reason="")
            for c in row["contrasts"]:
                for m in c["models"]:
                    assert (tests / (m["key"] + ".de.tsv.gz")).is_file()
        cat["abundance"].update(plus["abundance"])

        def resolve(q, p):
            c, m, f = old(q, p)
            if str(p["id"]) in plus["ids"]:
                f = tests / (m["key"] + ".de.tsv.gz")
            return c, m, f

        de.getdata = lambda: cat
        de.getmodel = resolve
        cs = [c for p in cat["projects"].values() for c in p["contrasts"]]
        ms = [m for c in cs for m in c["models"]]
        ids = sorted(int(k) for k, p in cat["projects"].items() if p["contrasts"])
        pre = cat["status"]
        pre.update(
            gene_projects=len(ids),
            proportion_projects=sum(bool(p["proportions"]) for p in cat["projects"].values()),
            ready=len(ids),
            ids=ids,
            comparisons=len(cs),
            models=len(ms),
            gene_tests=sum(m["genes"] for m in ms),
            gene_hits=sum(m["hits"] for m in ms),
            proportion_tests=sum(c["prop_n"] for c in cs),
            proportion_hits=sum(c["prop_hits"] for c in cs),
        )
        b.C["de"] = pre
        import version15

        original = version15.effects
        with np.load(OUT / "effect.npz") as z:
            genes, start, models, values = (z[k] for k in ["genes", "start", "idx", "values"])

        def merged(q):
            row = original(q)
            key = row["gene"]
            ix = np.searchsorted(genes, key)
            if ix < len(genes) and genes[ix] == key:
                lo, hi = start[ix : ix + 2]
                row["rows"].extend(
                    plus["models"][int(k)]
                    | dict(zip(("effect", "lo", "hi", "p", "q"), val.tolist()))
                    for k, val in zip(models[lo:hi], values[lo:hi])
                )
                row["rows"].sort(key=lambda r: (r["q"], r["p"]))
            return row

        version15.effects = merged
    matches = {
        r["project"]
        for r in (de.getdata()["projects"][str(i)] for i, v in enumerate(registry) if v["verified"])
    }

    def healthy_label(c):
        if c["ref"] == "Study controls":
            c["title"] = c["title"].replace("Study controls", "Healthy controls")
            c["ref"] = "Healthy controls"

    raw = version15.effects

    def labeled(q):
        data = raw(q)
        for r in data["rows"]:
            if r.get("project") in matches:
                healthy_label(r)
        return data

    version15.effects = labeled
    for i, (t, row) in enumerate(zip(b.S, registry, strict=True)):
        project = de.getdata()["projects"][str(i)]
        assert (
            t["n"] == project["profiles"] == sc._STUDIES[i]["n"]
            and sc._STUDIES[i]["project"] == project["project"]
        )
        if row["verified"]:
            for c in project["contrasts"]:
                healthy_label(c)
        t["contrasts"] = len(project["contrasts"])
        t["clinical42"] = {
            k: row[k]
            for k in ("default", "multiple", "clinical", "abundance", "healthy", "verified")
        }
        t["clinical42"]["terms"] = list(
            dict.fromkeys(
                l for t in row["fields"].values() if t["role"] == "clinical" for l in t["labels"]
            )
        )
        t["clinical42"].update(
            label=row["fields"][row["default"]]["title"],
            groups=len(row["fields"][row["default"]]["labels"]),
        )


def query(q):
    i = int(q["id"])
    if not 0 <= i < len(registry):
        raise ValueError("Invalid project.")
    r = registry[i]
    k = q.get("by", r["default"])
    level = q.get("level", "lineage")
    view = q.get("view", "summary")
    if view == "info":
        return r
    if k not in r["fields"] or level not in levels:
        raise ValueError("Select a grouping available for this study.")
    meta = r["fields"][k]
    labels = meta["labels"]
    n = len(labels)
    if view == "map":
        with np.load(OUT / f"{i}.npz") as f:
            groups = f[k]
        result = sc.query(dict(q, group="lineage", view="map"))
        preview = groups[sc.preview(i, "lineage")[0]]
        result.update(
            labels=labels + (["No group data"] if meta["omitted"] else []),
            counts=meta["totals"] + ([meta["omitted"]] if meta["omitted"] else []),
            group=np.where(preview > 0, preview - 1, n).tolist(),
        )
        return result
    if view != "summary":
        raise ValueError("Unknown operation.")
    members = sc.info(i)["fields"][level]
    m = len(members)
    with np.load(OUT / f"{i}.npz") as f:
        group = f[k]
        matrix = f[k + "__" + level]
    if not q.get("gene", "").strip():
        return dict(groups=meta, counts=matrix.tolist())
    genes = sc.parse(q)
    if len(genes) != 1:
        raise ValueError("Enter one gene for this comparison.")
    expr = sc.values(i, genes)[:, 0]
    ok = np.isfinite(expr) & (group > 0)
    if not ok.any():
        raise ValueError("This gene was not measured in the selected groups.")
    with np.load(sc.path(i) / "layout.npz") as f:
        cell = f[level]
    valid = counts(group[ok], cell[ok], n, m)
    sums = np.bincount(
        (group[ok].astype("i8") - 1) * m + cell[ok], weights=expr[ok], minlength=n * m
    ).reshape(n, m)
    positive = ok & (expr > 0)
    hits = counts(group[positive], cell[positive], n, m)
    return dict(
        groups=meta,
        counts=matrix.tolist(),
        gene=sc._GENES[genes[0]],
        measured=valid.tolist(),
        sums=sums.tolist(),
        positive=hits.tolist(),
    )
