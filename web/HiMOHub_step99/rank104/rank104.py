"""Read-only disease strata for the public single-cell donor model release.

The unit of evidence is one representative *tested* model per (diagnosis, source).
Reference definitions follow clinical70 and scope85. Selection follows evidence68.
A per-model BH q is never a disease-level q and sources can recur across diseases.
"""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode
from importlib.util import spec_from_file_location, module_from_spec
from math import isfinite
import json
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
if "clinical70" in sys.modules:
    clinical70 = sys.modules["clinical70"]
else:
    _spec = spec_from_file_location("clinical70", ROOT / "HiMOHub_step70/clinical/clinical70.py")
    clinical70 = module_from_spec(_spec)
    _spec.loader.exec_module(clinical70)

HEALTHY = frozenset(("healthy controls", "healthy control", "healthy donor", "healthy"))


@lru_cache(maxsize=1)
def _reference():
    labels = json.loads((ROOT / "HiMOHub_step30/index/catalog.json").read_bytes())["diseases"]
    names = {d["disease_id"]: (d["label"], d["disease"]) for d in labels}
    if {k: v[0] for k, v in names.items()} != clinical70.diseases():
        raise ValueError("Public disease labels changed")
    models = tuple(m for m in clinical70.catalog() if m["category"] == "control")
    cells = {(m["level"], m["label"]) for m in clinical70.catalog()}
    return names, models, cells


def representative_key(r):
    """Step 68, evidence68._rank. Excludes effect direction, p and q."""
    ref = r["ref"].lower()
    priority = 0 if "healthy" in ref else 1 if "control" in ref or "normal" in ref else 2
    return (
        priority,
        r["level"] != "all",
        r["tier"] not in ("Primary", "Step 9"),
        r["small"],
        -min(r["n_case"], r["n_ref"]),
        -r["n_donors"],
        r["key"],
    )


def _sites(site):
    if site == "":
        return ()
    if isinstance(site, str):
        site = (site,)
    if (
        not isinstance(site, (tuple, list))
        or not site
        or any(not isinstance(s, str) or s not in clinical70.SITES for s in site)
    ):
        raise ValueError("Select exact clinical70 anatomical site names")
    return tuple(dict.fromkeys(site))


def gene_link(gene, dx, category, level, cell, site):
    # The existing page accepts one tissue. Multi-site answers have an exact link per tissue.
    params = dict(view="donor", gene=gene, dx=dx, category=category, scope70=level)
    if cell:
        params["cell84"] = cell
    if site:
        params["site70"] = site
    return "/gene?" + urlencode(params)


def _evidence(r, origin):
    row = {
        k: r[k]
        for k in (
            "id",
            "gene",
            "key",
            "dx",
            "disease",
            "source",
            "project",
            "site",
            "tissue",
            "case",
            "ref",
            "category",
            "diagnosis_basis",
            "mode",
            "label",
            "level",
            "tier",
            "small",
            "paired",
            "n_case",
            "n_ref",
            "n_donors",
            "effect",
            "lo",
            "hi",
            "p",
            "q",
        )
    }
    for k in ("p", "q", "lo", "hi"):
        if row[k] is not None and not isfinite(row[k]):
            row[k] = None
    if not isfinite(row["effect"]) or any(
        row[k] is not None and not 0 <= row[k] <= 1 for k in ("p", "q")
    ):
        raise ValueError("Unexpected donor statistics")
    row.update(
        source_key=r["source"] or r["project"],
        origin=origin,
        url=r["url"] + "&" + urlencode({"from70": origin}),
        model_url=r["url"],
    )
    return row


def _summary(reps, sign):
    n = len(reps)
    support = [r for r in reps if r["q"] is not None and r["q"] < 0.05]
    positive = sum(r["effect"] > 0 for r in reps)
    negative = sum(r["effect"] < 0 for r in reps)
    up = sum(r["effect"] > 0 for r in support)
    down = sum(r["effect"] < 0 for r in support)
    return dict(
        sources=n,
        positive=positive,
        negative=negative,
        zero=n - positive - negative,
        positive_q05=up,
        negative_q05=down,
        q05=len(support),
        missing_q=sum(r["q"] is None for r in reps),
        requested_q05=up if sign > 0 else down,
        opposite_q05=down if sign > 0 else up,
        requested_direction=positive if sign > 0 else negative,
        direction_consistent=n > 0 and (positive == n or negative == n),
        mixed_direction=positive > 0 and negative > 0,
        mixed_q05=up > 0 and down > 0,
    )


def rows(gene, *, category="control", site="", level="all", cell="", direction="higher"):
    """Return all tested coded strata in disease-code order, never an effect ranking.

    site='' means all anatomical sites. site='Blood' excludes PBMC and leukocytes.
    Pass multiple exact site labels as a tuple if the clinical question calls for a union.
    level='class' and 'subtype' require an exact label. No fallbacks or empty-site unions.
    'supported' lists codes with >=1 representative passing model BH q < 0.05 in the
    requested direction. Check mixed_q05 and mixed_direction before describing consistency.
    """
    if not isinstance(gene, str) or not re.fullmatch("[a-zA-Z0-9_.-]{1,60}", gene.strip()):
        raise ValueError("One gene symbol required")
    gene = gene.strip().upper()
    if category not in ("control", "healthy") or direction not in ("higher", "lower"):
        raise ValueError("Use control or healthy and higher or lower")
    labels, controls, cells = _reference()
    if not isinstance(cell, str) or not (
        level == "all" and cell == "" or level in ("class", "subtype") and (level, cell) in cells
    ):
        raise ValueError("Select one exact population or all named profiles")
    sites = _sites(site)
    sign = 1 if direction == "higher" else -1
    eligible = {
        r["key"]: r
        for r in controls
        if r["level"] == level
        and (not cell or r["label"] == cell)
        and (not sites or r["site"] in sites)
        and (category == "control" or r["ref"].strip().casefold() in HEALTHY)
    }
    data = (
        clinical70.query(gene=gene, site=sites[0] if len(sites) == 1 else "")["rows"]
        if eligible
        else []
    )
    strata, available = defaultdict(list), defaultdict(list)
    for r in eligible.values():
        available[r["dx"]].append(r)
    for r in data:
        if r["key"] in eligible:
            strata[r["dx"]].append(r)
    result = []
    unique = set()
    untested = []
    for dx in sorted(x for x in available if x):
        group = strata[dx]
        if not group:
            untested.append(dx)
            continue
        selected = {}
        for r in sorted(group, key=representative_key):
            selected.setdefault(r["source"] or r["project"], r)
        unique.update(selected)
        contexts = sorted({r["site"] for r in group}) if len(sites) > 1 else list(sites) or [""]
        links = {s: gene_link(gene, dx, category, level, cell, s) for s in contexts}
        reps = [_evidence(r, links[r["site"] if sites else ""]) for r in selected.values()]
        result.append(
            dict(
                dx=dx,
                label=labels[dx][0],
                disease=labels[dx][1],
                eligible_models=len(available[dx]),
                tested_models=len(group),
                links=links,
                representatives=reps,
                **_summary(reps, sign),
            )
        )
    supported = [r["dx"] for r in result if r["requested_q05"]]
    return dict(
        gene=gene,
        category=category,
        direction=direction,
        sites=list(sites),
        level=level,
        cell=cell,
        rows=result,
        supported=supported,
        eligible_models=len(eligible) - len(available[""]),
        tested_models=sum(r["tested_models"] for r in result),
        unassigned_eligible=len(available[""]),
        unassigned_tested=len(strata[""]),
        source_disease_pairs=sum(r["sources"] for r in result),
        distinct_sources=len(unique),
        untested=untested,
        tested_diseases=len(result),
        supported_diseases=len(supported),
    )
