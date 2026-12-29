from pathlib import Path
import json, os, numpy as np, csv, re
from functools import lru_cache
from cellstate import service as cs
from differential import service as de
from omics import service as om

H = Path(__file__).resolve().parents[1]
M = H / "molecular"
sy, off, lookup = (np.load(M / (i + ".npy"), mmap_mode="r") for i in ("symbol", "loc", "lookup"))
ordered = json.loads((M / "keys.json").read_text())


def table(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


meta = {r["key"]: r for r in table(M / "catalog.tsv")}
reg = json.loads((H / "portal/explorer/registry.json").read_text())["rows"]
mp = {r["project"]: int(r["idx"]) for r in reg if r["status"] == "Named atlas"}
tfa = table(H / "cellstate/audit.tsv")


@lru_cache(maxsize=2)
def extra(t1, t2):
    out = {}
    for p in [M / "intake.json", H / "intake/intake.json"]:
        if p.exists():
            for k, v in json.loads(p.read_text()).items():
                out.setdefault(k, []).extend(v)
    for k, rows in json.loads((H / "server/extras.json").read_text()).items():
        existing = {t["key"]: t for t in out.setdefault(k, [])}
        for r in rows:
            if r["file_id"] in existing:
                existing[r["file_id"]].update(r)
            else:
                out[k].append(r)
    return out


def clinical():
    return extra(
        *[
            p.stat().st_mtime_ns if p.exists() else 0
            for p in (M / "intake.json", H / "intake/intake.json")
        ]
    )


def census():
    projects = {r["project"]: r for r in table(H / "study/studies.tsv")}
    results = []
    for r in tfa:
        u = de.query(dict(view="info", id=r["id"]))
        info = cs.query(dict(view="info", id=r["id"]))
        results.append(
            dict(
                id=int(r["id"]),
                pairs=int(projects[r["project"]]["paired_comparisons"]),
                groups=int(projects[r["project"]]["strata"]),
                idx=mp[r["project"]],
                project=r["project"],
                profiles=int(r["profiles"]),
                donors=u["donors"],
                genes=sum(len(c["models"]) for c in u["contrasts"]),
                proportions=sum(c["prop_n"] for c in u["contrasts"]),
                tf=int(r["tf_scores"]),
                paths=int(r["n_paths"]),
                tf_de=info.get("tf_de", {}).get("tests", 0),
                reason=u["reason"],
                contrasts=len(u["contrasts"]),
            )
        )
    ext = clinical()
    return dict(
        rows=results,
        extra=[
            dict(
                idx=int(k),
                project=v[0]["project"],
                assay=v[0]["assay"],
                n=sum(r["kind"] != "Sparse matrix header" for r in v),
                type=", ".join(
                    sorted(set(x["kind"] for x in v if x["kind"] != "Sparse matrix header"))
                ),
            )
            for k, v in ext.items()
            if v and any(x["kind"] != "Sparse matrix header" for x in v)
        ],
        tables=len(meta),
        symbols=len(sy),
        ranks=sum(int(q["programs"]) for q in meta.values()),
    )


def search(q):
    g = q.strip().upper()
    if not re.fullmatch(r"[\w.-]{1,60}", g, re.ASCII):
        raise ValueError("Enter one gene symbol")
    index = int(np.searchsorted(sy, g.encode()))
    if index == len(sy) or sy[index] != g.encode():
        return dict(gene=g, rows=[])
    rows = []
    for row in lookup[off[index] : off[index + 1]]:
        key = ordered[row["table"]]
        t = om.keys[key]
        rows.append(
            dict(
                key=key,
                project=t["project"],
                assay=t["assay"],
                site=t.get("site", ""),
                disease=t.get("disease", ""),
                name=t["name"],
                column=meta[key]["field"],
                n=int(row["n"]),
                value=float(row["median"]),
                index=int(row["row"]),
            )
        )
    return dict(gene=g, rows=rows)


def run(args):
    v = args.get("view", "census")
    if v == "census":
        return census()
    if v == "volcano":
        return volcano(int(args["id"]), args["model"], args.get("stats") == "1")
    if v == "effects":
        return effects(args.get("q", ""))
    if v == "gene":
        return search(args.get("q", ""))
    if v == "extra":
        return dict(rows=clinical().get(str(int(args["idx"])), []))
    if v == "table":
        k = args.get("key", "")
        if k not in meta:
            raise ValueError("Unknown table")
        return json.loads((M / "results" / (k + ".json")).read_text())
    raise KeyError(v)


@lru_cache(32)
def volcano(i, m, stats=False):
    args = {"id": i, "model": m}
    c, t, f = de.getmodel(args, de.project(args, de.getdata()))
    entries = de._gene_rows(f)
    if stats:
        return dict(total=len(entries), data=[[x[0], x[1], x[4], x[5]] for x in entries])
    return dict(
        total=len(entries),
        positive=sum(x[1] > 0 and x[5] < 0.05 for x in entries),
        negative=sum(x[1] < 0 and x[5] < 0.05 for x in entries),
        data=[
            [x[0], round(x[1], 5), round(-np.log10(max(x[4], 1e-300)), 4), x[5] < 0.05]
            for x in entries
        ],
    )


@lru_cache(maxsize=1)
def model_index():
    d = M / "contrasts"
    return (
        json.loads((d / "genes.json").read_text()),
        json.loads((d / "model.json").read_text()),
        *[np.load(d / (k + ".npy"), mmap_mode="r") for k in ("offset", "index", "values")],
    )


def effects(q):
    g = q.strip().upper()
    if not re.fullmatch(r"[\w.-]{1,60}", g, re.ASCII):
        raise ValueError("Enter one gene symbol")
    genes, models, offset, index, values = model_index()
    if g not in genes:
        return dict(gene=g, rows=[])
    a, b = offset[genes[g] : genes[g] + 2]
    rows = [
        models[k] | dict(zip(("effect", "lo", "hi", "p", "q"), vs.tolist()))
        for k, vs in zip(index[a:b], values[a:b])
    ]
    rows.sort(key=lambda r: (r["q"], r["p"]))
    return dict(gene=g, rows=rows)
