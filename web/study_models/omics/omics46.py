"""Read-only API for fixed, assay-specific analyses. No subject-level data."""

import json
import re
import sqlite3
from contextlib import closing
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
CONFIG = {
    "methylation": dict(
        title="Methylation regions",
        first="GSE267170_GPL21145",
        summary="Search 1 kb methylation regions by gene, CpG probe or GRCh37 interval.",
        filterLabel="Region filter",
        placeholder="BATF, cg21048162 or chr14:75988001-75989000",
        search=["genes", "probes", "region"],
        columns=dict(
            region="GRCh37 interval",
            genes="Genes",
            median="Median difference",
            q="Region q",
            cpgs="CpGs",
            higher="Higher",
            lower="Lower",
            p="Region P",
            direction="Test direction",
            probes="Probe IDs",
        ),
        plot=dict(label="region", value="median", title="Median CpG difference"),
    ),
    "atac": dict(
        title="ATAC motif accessibility",
        first="myeloid_Tcell",
        summary="Explore transcription factor motif accessibility in rheumatoid synovium and blood T cells in psoriatic arthritis.",
        filterLabel="Motif filter",
        placeholder="SPI1 or a motif ID",
        search=["tf", "motif"],
        columns=dict(
            tf="TF",
            delta="Difference",
            q="BH q",
            peaks="Peaks",
            lo="CI lower",
            hi="CI upper",
            p="P",
            mean1="Group 1",
            mean2="Group 2",
            motif="Motif ID",
        ),
        plot=dict(label="tf", value="delta", title="Motif accessibility difference"),
    ),
    "metabolism": dict(
        title="Metabolic pathways",
        first="ST000899_AN001465_CD",
        summary="Compare pathway abundance scores and inspect which measured compounds contribute to each KEGG map.",
        filterLabel="Pathway filter",
        placeholder="Metabolism, pathway ID or compound",
        search=["pathway", "map_id", "compounds"],
        columns=dict(
            pathway="Pathway",
            delta="Difference",
            q="BH q",
            measured="Compounds",
            lo="CI lower",
            hi="CI upper",
            p="P",
            map_id="KEGG map",
            source_ids="Source IDs",
            mapping="Mapping",
            compounds="Members",
        ),
        plot=dict(label="pathway", value="delta", title="Difference in percentile points"),
    ),
    "coloc": dict(
        title="Genetic colocalization",
        first="IBD_main",
        summary="Query released IBDverse eQTL and GWAS colocalization tests, including weak and distinct signals.",
        filterLabel="Support or tissue",
        placeholder="SLC22A5, cell context or lead variant",
        search=["gene", "ensembl", "context", "term", "tissue", "qtl_lead", "gwas_lead"],
        columns=dict(
            gene="Gene",
            h4="Shared H4",
            h3="Distinct H3",
            strict="Strict",
            tissue="Tissue",
            cluster="Cell group",
            term="Term",
            nsnps="Variants",
            gwas_lead="GWAS lead",
            qtl_lead="eQTL lead",
            gwas_p="GWAS P",
            eqtl_adjusted="Adjusted eQTL P",
            h0="H0",
            h1="H1",
            h2="H2",
            ensembl="Ensembl",
            context="Context",
        ),
        plot=dict(label="display", value="h4", title="Shared signal posterior (H4)"),
    ),
}


@lru_cache(maxsize=1)
def _inventory():
    listings = {view: {} for view in CONFIG}
    for path in sorted(DATA.glob("*.json")):
        record = json.loads(path.read_text())
        ident = record["dataset"]["id"]
        if path.stem != record["view"] + "_" + ident or not path.with_suffix(".db").is_file():
            raise RuntimeError("Incomplete molecular assay inventory")
        listings[record["view"]][ident] = record
    return listings


def _meta():
    tools = []
    for view, conf in CONFIG.items():
        datasets = [v["dataset"] for v in _inventory()[view].values()]
        datasets.sort(key=lambda d: (d["id"] != conf["first"], d["label"]))
        count = len({d["idx"] for d in datasets})
        unit = "study" if count == 1 else "studies"
        tests = "models" if view == "coloc" else "contrasts"
        desc = f"{conf['summary']} {len(datasets):,} {tests} from {count} {unit}."
        tools.append(dict(view=view, title=conf["title"], description=desc, datasets=datasets))
    return dict(tools=tools)


def _prepare(q):
    view = q["view"]
    conf = CONFIG[view]
    ident = q.get("dataset") or conf["first"]
    info = _inventory()[view][ident]
    path = DATA / (view + "_" + ident + ".db")
    selected = q.get("filter", "")
    term = q.get("search", "").strip()
    if len(term) > 120 or "\0" in term:
        raise ValueError("Use up to 120 characters.")
    if selected and selected not in info["filters"]:
        raise ValueError("Unknown result filter.")
    where = []
    args = []
    if selected:
        conditions = {
            "BH q < 0.05": "q < 0.05",
            "Region q < 0.05": "q < 0.05",
            "Higher, q < 0.05": "direction='Higher' AND q < 0.05",
            "Lower, q < 0.05": "direction='Lower' AND q < 0.05",
            "Higher accessibility": "delta>0",
            "Lower accessibility": "delta<0",
            "Higher score": "delta>0",
            "Lower score": "delta<0",
            "Strict support": "strict_support=1",
            "H4 ≥ 0.8": "h4>=0.8",
            "H3 ≥ 0.8": "h3>=0.8",
        }
        if selected in conditions:
            where.append(conditions[selected])
        else:
            field = {"methylation": "chrom", "metabolism": "mapping", "coloc": "tissue"}[view]
            where.append(field + "=?")
            args.append(selected)
    region = re.fullmatch(r"chr([1-9]|1[0-9]|2[0-2]):([\d,]+)(?:-([\d,]+))?", term, re.I)
    if term and region and view == "methylation":
        lo = int(region[2].replace(",", ""))
        hi = int((region[3] or region[2]).replace(",", ""))
        if not 1 <= lo <= hi <= 1_000_000_000:
            raise ValueError("Check the GRCh37 interval.")
        where.append(
            "chrom=? AND CAST(substr(region,instr(region,':')+1) AS INTEGER) BETWEEN ? AND ?"
        )
        args.extend(["chr" + region[1], lo - 999, hi])
    elif term:
        where.append(
            "("
            + " OR ".join(f'instr(lower("{field}"),lower(?))>0' for field in conf["search"])
            + ")"
        )
        args.extend([term] * len(conf["search"]))
    expr = " FROM results" + (" WHERE " + " AND ".join(where) if where else "")
    db = sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
    db.row_factory = sqlite3.Row
    return info, conf, db, expr, args


def rows(q):
    info, conf, db, expr, args = _prepare(q)
    d = info["dataset"]
    with closing(db):
        attrs = dict(
            analysis=q["view"],
            project=d["project"],
            contrast=d["id"],
            comparison=d["label"],
            **info["details"],
            source_url=d["url"],
        )
        for r in db.execute("SELECT *" + expr + " ORDER BY rowid", args):
            yield {**attrs, **dict(r)}


def api(q):
    if q.get("view", "meta") == "meta":
        return _meta()
    limit = max(1, min(int(q.get("limit", 100)), 500))
    offset = max(0, min(int(q.get("offset", 0)), 1_000_000))
    info, conf, db, expr, args = _prepare(q)
    with closing(db):
        total = (
            db.execute("SELECT count(*)" + expr, args).fetchone()[0]
            if args or " WHERE " in expr
            else info["dataset"]["n"]
        )
        result = [
            dict(r)
            for r in db.execute(
                "SELECT *" + expr + " ORDER BY rowid LIMIT ? OFFSET ?", args + [limit, offset]
            )
        ]
    if info["view"] == "coloc":
        for r in result:
            r["display"] = f"{r['gene']} · {r['tissue']} · {r['cluster']}" + (
                " · " + r["term"] if r["term"] != "base" else ""
            )
    plot = conf["plot"].copy()
    if info["view"] == "methylation":
        plot["title"] += " (" + info["details"]["scale"].replace("_", " ") + ")"
    return dict(
        **info,
        title=conf["title"],
        filterLabel=conf["filterLabel"],
        placeholder=conf["placeholder"],
        columns=[dict(key=k, label=v) for k, v in conf["columns"].items()],
        plot=plot,
        rows=result,
        total=total,
        offset=offset,
        limit=limit,
    )
