"""Read-only, per-study donor statistics. No user-supplied paths are opened."""

from pathlib import Path
from functools import lru_cache
import json, gzip, csv, io, re

D = Path(__file__).resolve().parent
G = D.parents[1] / "program_discovery/discovery/models"
INDEX = D / "catalog.json"


@lru_cache(maxsize=2)
def _load(stamp):
    data = json.loads(INDEX.read_text())
    # Frozen donor catalogs identify primary contrasts by a shared tier and evidence label.
    for project in data["projects"].values():
        for contrast in project["contrasts"]:
            tier = contrast["tier"]
            if tier.startswith("Step ") and tier[5:].isdecimal():
                if contrast["evidence"] != tier + " donor comparison":
                    raise ValueError("Inconsistent primary donor evidence")
                contrast.update(tier="Primary", evidence="Primary donor comparison")

    data["ids"] = {v["project"]: i for i, v in data["projects"].items()}
    return data


def getdata():
    return _load(INDEX.stat().st_mtime_ns)


def project(args, cat):
    idx = cat["ids"].get(str(args["project"])) if args.get("project") else str(args.get("id", ""))
    if idx not in cat["projects"]:
        raise ValueError("Unknown study in donor contrast index.")
    return cat["projects"][idx]


def getmodel(args, p):
    k = str(args.get("model", ""))
    for c in p["contrasts"]:
        for m in c["models"]:
            if m["key"] == k:
                f = (G if c["tier"] == "Primary" else D / "tests") / (m["key"] + ".de.tsv.gz")
                return c, m, f
    raise ValueError("Select a fitted cell population in this study.")


def contrast(args, p):
    k = str(args.get("contrast", ""))
    for c in p["contrasts"]:
        if c["key"] == k:
            return c
    raise ValueError("Unknown comparison for this study.")


def lookup(args):
    q = str(args.get("q", "")).strip().casefold()
    if len(q) > 120:
        raise ValueError("Gene query is too long.")
    try:
        offset = max(0, int(args.get("offset", 0)))
        limit = max(1, min(500, int(args.get("limit", 50))))
    except (TypeError, ValueError):
        raise ValueError("Use integer offset and limit.")
    return q, offset, limit


@lru_cache(maxsize=16)
def _gene_rows(path):
    with gzip.open(path, "rt", encoding="utf8") as stream:
        ix = [
            (
                r["gene"],
                float(r["logFC"]),
                float(r["CI.L"]),
                float(r["CI.R"]),
                float(r["P.Value"]),
                float(r["adj.P.Val"]),
                float(r["AveExpr"]),
                float(r["t"]),
            )
            for r in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        ]
    return sorted(ix, key=lambda z: (z[5], z[4], z[0]))


def query(args):
    cat = getdata()
    view = args.get("view", "info")
    if view == "status":
        return cat["status"]
    p = project(args, cat)
    if view == "info":
        return p
    if view == "proportions":
        c = contrast(args, p)
        rows = cat["abundance"].get(c["key"], [])
        return dict(
            total=len(rows),
            rows=rows,
            unit="Percentage points",
            case=c["case"],
            ref=c["ref"],
            paired=c["paired"],
            method="Class / all profiles. Subtype / parent class. BH adjustment within the donor comparison.",
        )
    if view == "genes":
        c, m, f = getmodel(args, p)
        q, offset, limit = lookup(args)
        items = _gene_rows(f)
        if q:
            items = [t for t in items if q in t[0].casefold()]
            items.sort(key=lambda x: x[0].casefold() != q)
        return dict(
            total=len(items),
            offset=offset,
            limit=limit,
            rows=[
                dict(zip(("gene", "effect", "lo", "hi", "p", "q", "mean", "t"), t))
                for t in items[offset : offset + limit]
            ],
            case=c["case"],
            ref=c["ref"],
            unit="log2 fold change",
            model=m,
            paired=c["paired"],
            method="Donor pseudobulk · TMM · limma-voom · BH within model",
        )
    raise ValueError("Use info, genes, proportions or status.")


def download(args):
    cat = getdata()
    p = project(args, cat)
    if args.get("view") == "genes":
        c, m, f = getmodel(args, p)
        return ("study_" + str(p["id"]) + "_" + m["key"] + ".de.tsv.gz", f.read_bytes())
    if args.get("view") == "proportions":
        c = contrast(args, p)
        rows = cat["abundance"].get(c["key"], [])
        if not rows:
            raise ValueError("This comparison has no composition test.")
        t = io.StringIO()
        w = csv.DictWriter(
            t,
            fieldnames=["project", "case", "ref", "paired"] + list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        for z in rows:
            w.writerow(
                dict(project=p["project"], case=c["case"], ref=c["ref"], paired=c["paired"], **z)
            )
        return (
            "study_" + str(p["id"]) + "_" + c["key"] + ".proportions.tsv",
            t.getvalue().encode(),
        )
    raise ValueError("Downloads are available for genes or proportions.")
