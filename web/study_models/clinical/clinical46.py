"""Load validated study model group overlays and donor models into the process-local portal."""

from pathlib import Path
import json
import numpy as np

D = Path(__file__).resolve().parent


class ClinicalFiles:
    """Read only revised project arrays locally, default to the frozen clinical grouping index."""

    def __init__(self, base):
        self.base = base

    def __truediv__(self, name):
        p = D / "index" / name
        return p if p.is_file() else self.base / name


def install(b, service42, compare44, flags44):
    from differential import service as de
    import version15

    data = json.loads((D / "models.json").read_text())
    service42.registry[:] = json.loads((D / "index/registry.json").read_text())
    service42.OUT = ClinicalFiles(service42.OUT)
    assert compare44.service42 is service42
    cat = de.getdata()
    for k, rec in data["projects"].items():
        p = cat["projects"][k]
        assert not p["contrasts"] and p["project"] == rec["project"]
        p.update(rec)
    cat["abundance"].update(data["abundance"])
    previous = de.getmodel

    def getmodel(q, p):
        c, m, f = previous(q, p)
        if str(p["id"]) in data["projects"]:
            f = D / "tests" / (m["key"] + ".de.tsv.gz")
        return c, m, f

    de.getmodel = getmodel
    for i, (s, r) in enumerate(zip(b.S, service42.registry, strict=True)):
        p = cat["projects"][str(i)]
        assert (
            s["n"] == p["profiles"]
            and s["id"] == i
            and p["project"] == service42.sc._STUDIES[i]["project"]
        )
        s["contrasts"] = len(p["contrasts"])
        if "donor" in r["fields"]:
            group = r["fields"]["donor"]
            s["donors"] = p["donors"] = len(group["labels"])
            p["linked"] = sum(group["totals"])
        p["reason"] = r["reason"]
        f = r["fields"][r["default"]]
        s["clinical42"].update(
            {
                k: r[k]
                for k in ("default", "multiple", "clinical", "abundance", "healthy", "verified")
            }
        )
        s["clinical42"].update(
            label=f["title"],
            groups=len(f["labels"]),
            terms=list(
                dict.fromkeys(
                    x
                    for field in r["fields"].values()
                    if field["role"] == "clinical"
                    for x in field["labels"]
                )
            ),
        )
    ids = sorted(int(k) for k, p in cat["projects"].items() if p["contrasts"])
    cs = [c for p in cat["projects"].values() for c in p["contrasts"]]
    ms = [m for c in cs for m in c["models"]]
    cat["status"].update(
        gene_projects=len(ids),
        proportion_projects=sum(bool(p["proportions"]) for p in cat["projects"].values()),
        donor_projects=sum(bool(p["donors"]) for p in cat["projects"].values()),
        paired=sum(c["paired"] for c in cs),
        ready=len(ids),
        ids=ids,
        comparisons=len(cs),
        models=len(ms),
        gene_tests=sum(m["genes"] for m in ms),
        gene_hits=sum(m["hits"] for m in ms),
        proportion_tests=sum(c["prop_n"] for c in cs),
        proportion_hits=sum(c["prop_hits"] for c in cs),
    )
    b.C["de"] = cat["status"]
    original = version15.effects
    with np.load(D / "index/genes.npz") as z:
        genes, start, models, values = [z[k] for k in ("genes", "start", "idx", "values")]

    def merged(q):
        row = original(q)
        gene = row["gene"]
        j = np.searchsorted(genes, gene)
        if j < len(genes) and genes[j] == gene:
            lo, hi = start[j : j + 2]
            row["rows"].extend(
                data["models"][int(k)] | dict(zip(("effect", "lo", "hi", "p", "q"), v.tolist()))
                for k, v in zip(models[lo:hi], values[lo:hi])
            )
            row["rows"].sort(key=lambda r: (r["q"], r["p"]))
        return row

    version15.effects = merged
