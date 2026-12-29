"""Project browser extensions. Only aggregate results are served."""

import json, sys, re, csv
from pathlib import Path
from functools import lru_cache
import numpy as np
from omics import service as mol
from study import model as m

W = Path(__file__).resolve().parent.parent
out = W / "study"


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


catalog = json.loads((out / "programs/index.json").read_text())
supported = {v["key"] for v in read(out / "molecular.tsv")}
studies = read(out / "studies.tsv")
for r in studies:
    for k in set(r) - {"project"}:
        r[k] = int(r[k])


def compare(args):
    q = args.get("q", "")
    ids = list(dict.fromkeys(w.strip().upper() for w in re.split("[,;\n]", q) if w.strip()))
    if not 1 <= len(ids) <= 30 or any(len(g) > 128 for g in ids):
        raise ValueError("Provide one to thirty exact labels, separated by commas.")
    k = args["key"]
    if k not in mol.keys:
        raise ValueError("Select a project result.")
    names = [
        "gene",
        "feature",
        "name",
        "probe",
        "rs",
        "term",
        "cell_label",
        "uniprot",
        "variant",
        "ensembl",
        "marker",
        "gwas_lead",
        "qtl_lead",
        "marker_name",
        "region",
    ]
    with np.load(mol.file(k), allow_pickle=False) as a:
        fields = [x for x in names if x in a.files]
        if not fields:
            fields = [s for s in a.files if a[s].dtype.kind in "US"][:2]
        seen = set()
        rows = set()
        for name in fields:
            arr = a[name]
            if arr.dtype.kind == "S":
                vals = np.char.upper(arr)
                terms = [x.encode("utf8") for x in ids]
            else:
                vals = np.char.upper(arr.astype("U"))
                terms = ids
            found = np.flatnonzero(np.isin(vals, terms))
            for v in np.unique(vals[found]):
                seen.add(mol.value(v))
            if len(found) > 12000:
                raise ValueError("More than 12,000 records. Please enter a more specific label.")
            rows.update(found.tolist())
        ix = sorted(rows)
        if len(ix) > 12000:
            raise ValueError("More than 12,000 records. Use fewer labels.")
        fieldsout = list(dict.fromkeys(fields + a.files))
        data = [[mol.value(e) for e in a[f][ix]] for f in fieldsout] if ix else []
    return dict(
        labels=fields,
        rows=[dict(zip(fieldsout, row)) for row in zip(*data)],
        missing=[v for v in ids if v not in seen],
    )


@lru_cache(50)
def pairs(i):
    return json.loads((m.D / str(i) / "pairs17.json").read_text())


def run(args):
    v = args.get("view")
    if v == "catalog":
        return catalog
    if v == "program":
        name = args.get("program", "")
        if name not in catalog:
            raise ValueError("Select a program in the atlas.")
        return json.loads((out / "programs" / (str(catalog.index(name)) + ".json")).read_text())
    if v == "coverage":
        return dict(projects=studies, molecular=sorted(supported))
    if v == "ora":
        k = args["key"]
        if k not in supported:
            return dict(rows=[])
        return dict(rows=json.loads((out / "ora" / (k + ".json")).read_text()))
    if v == "compare":
        return compare(args)
    if v == "research":
        n = args.get("figure", "")
        if n not in ("S34", "S35", "S36", "S37", "S38", "S39"):
            raise ValueError("Unknown analysis.")
        return json.loads((W / "server" / (n + ".json")).read_text())
    i = int(args.get("id", ""))
    h = m.header(i)
    if v == "groups":
        return dict(
            **h,
            programs=list(m.s.programs(i)),
            contrasts=[{k: j[k] for k in ["a", "b", "donors"]} for j in pairs(i)],
        )
    if v == "strata":
        level = args.get("level", "lineage")
        if level not in ("lineage", "subtype"):
            raise ValueError("Select a valid population level.")
        name = args.get("program", "")
        gene = args.get("gene", "")
        limit = int(args.get("minimum", "30"))
        if not name and not gene and limit == 30:
            return json.loads((m.D / str(i) / (level + ".json")).read_text())
        return m.fetch(i, level, name, gene, limit)
    if v in ("pairs", "recalculate"):
        n = int(args.get("comparison", "0"))
        l = pairs(i)
        if n < 0 or n >= len(l):
            raise ValueError("No eligible contrast.")
        if v == "recalculate":
            return m.paired_expression(
                i,
                args.get("level", "lineage"),
                l[n]["a"],
                l[n]["b"],
                args.get("gene", ""),
                args.get("program", ""),
            )
        return l[n]
    raise ValueError("Unknown query.")
