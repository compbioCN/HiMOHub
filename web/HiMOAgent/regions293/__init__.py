"""Read-only exact-gene lookup of S48's public S46 methylation-region contrasts."""

from contextlib import closing
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode
import json
import math
import re
import sqlite3

from .scope import TARGETS, BROAD, DISEASES, TISSUES, normalize

# S284 overrides the old default S46 files with the corrected S48 directory.
DATA = Path(__file__).resolve().parents[2] / "donor_contrasts" / "portal" / "regions"
NOTE = (
    "Non-overlapping 1 kb GRCh37 bins with at least three tested CpGs. "
    "Effects are median probe differences on the stated scale. Direction comes from the two-probe "
    "test and can differ from the sign of the median. BH adjustment covers all eligible regions "
    "within each contrast. Region counts are not counts of independent studies or donors."
)


def _link(dataset, search=None):
    params = dict(view="methylation", dataset=dataset)
    if search:
        params["search"] = search
    return "/tools?" + urlencode(params)


@lru_cache(maxsize=96)
def _meta(key):
    dataset = "GSE" + key
    path = DATA / ("methylation_" + dataset + ".json")
    record = json.loads(path.read_text())
    d, detail = record["dataset"], record["details"]
    study, platform, *_ = dataset.split("_")
    if (
        record["view"] != "methylation"
        or d["id"] != dataset
        or d["project"] != "GEO/" + study
        or d["url"] != "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + study
    ):
        raise RuntimeError("The methylation result and accession differ.")
    n1, n2 = detail["n1"], detail["n2"]
    paired = detail["adjustment"] == "pair"
    if paired:
        if n1 != n2 or f"({n1} pairs, paired)" not in record["method"]:
            raise RuntimeError("Check the matched-pair denominator.")
    elif f"({n1} vs {n2} specimens," not in record["method"]:
        raise RuntimeError("Check the specimen denominator.")
    return dict(
        idx=str(d["idx"]),
        project=study,
        dataset=dataset,
        platform=platform,
        label=d["label"],
        tissue=d["label"].split(" · ")[1],
        group1=detail["group1"],
        group2=detail["group2"],
        n1=n1,
        n2=n2,
        unit="pairs" if paired else "specimens",
        scale=detail["scale"],
        adjustment=detail["adjustment"],
        regions=d["n"],
        source=d["url"],
        url=_link(dataset),
    )


def _read(info, gene):
    path = DATA / ("methylation_" + info["dataset"] + ".db")
    # Index definitions and filenames come from the closed registry, never from the user.
    # Restrict using a parameterized literal, then match complete pipe-delimited symbols.
    sql = """SELECT region,genes,probes,cpgs,higher,lower,direction,median,p,q FROM results
           WHERE instr(upper(genes), ?) > 0 ORDER BY rowid"""
    with closing(
        sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True, timeout=1)
    ) as db:
        db.row_factory = sqlite3.Row
        for hit in db.execute(sql, (gene,)):
            names = [n.strip() for n in hit["genes"].split("|") if n.strip()]
            if not any(g.upper() == gene for g in names):
                continue
            region = hit["region"]
            probes = [s.strip() for s in hit["probes"].split("|") if s.strip()]
            if (
                not re.fullmatch(r"chr(?:[0-9]{1,2}|X|Y):[0-9]+-[0-9]+", region)
                or not all(math.isfinite(hit[g]) for g in ("p", "q", "median"))
                or not (0 <= hit["p"] <= hit["q"] <= 1)
            ):
                raise RuntimeError("Invalid deposited region statistics.")
            yield dict(
                info,
                region=region,
                genes=names,
                probes=probes,
                cpgs=hit["cpgs"],
                higher=hit["higher"],
                lower=hit["lower"],
                effect=hit["median"],
                direction=hit["direction"],
                p=hit["p"],
                q=hit["q"],
                url=_link(info["dataset"], region),
            )


def lookup(gene, disease, tissue):
    """Resolve an explicit gene, disease and tissue without broadening a failed query."""
    symbol = gene.strip().upper() if isinstance(gene, str) and gene.isascii() else ""
    dx = DISEASES.get(normalize(disease))
    site = TISSUES.get(normalize(tissue))
    response = dict(
        gene=symbol,
        disease=dx,
        tissue=site,
        status="need_scope",
        reason="",
        projects=0,
        contrasts=0,
        tested=0,
        hits=0,
        comparisons=[],
        rows=[],
        note=NOTE,
    )
    if not re.fullmatch(r"[A-Z0-9][A-Z0-9._-]{0,63}", symbol):
        response.update(gene=None, reason="Specify one exact gene symbol.")
        return response
    if not normalize(disease) or not normalize(tissue):
        response["reason"] = "Specify both a disease and tissue or cell compartment."
        return response
    matched = []
    if dx and site:
        for category in BROAD.get(site, (site,)):
            matched.extend(TARGETS[dx].get(category, ()))
    if not matched:
        response.update(
            status="no_scope",
            reason="No curated region contrast matches this disease and specimen type.",
        )
        return response
    for key in matched:
        info = _meta(key)
        rows = list(_read(info, symbol))
        response["comparisons"].append(
            dict(info, tested=len(rows), hits=sum(r["q"] < 0.05 for r in rows))
        )
        response["rows"].extend(rows)
    rows = response["rows"]
    rows.sort(key=lambda r: (r["q"], r["p"], r["dataset"], r["region"]))
    response.update(
        projects=len({r["project"] for r in response["comparisons"]}),
        contrasts=len(matched),
        tested=len(rows),
        hits=sum(r["q"] < 0.05 for r in rows),
        status="tested" if rows else "no_region",
        reason=""
        if rows
        else "No eligible region was annotated to this exact gene in the selected contrasts.",
    )
    return response
