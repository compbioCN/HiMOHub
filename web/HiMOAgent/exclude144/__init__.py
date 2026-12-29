"""Read-only sensitivity of published donor test evidence to shared research sources.

Each disease uses one representative per eligible tested source. Shared sources
are identified in the exact donor scope before checking gene availability.
Removing them drops every model in those sources, without refitting anything.
"""

from functools import lru_cache
from math import isfinite
from urllib.parse import urlencode
import re

import numpy as np

if __package__ and "." in __package__:
    from .. import sources141
else:
    import sources141

registry = sources141.registry
CUTOFF = 0.05
SCOPE = ("left", "right", "category", "site", "level", "cell", "gene")


def _symbol(g):
    if not isinstance(g, str) or not re.fullmatch("[a-zA-Z0-9_.-]{1,60}", g):
        raise ValueError("Select one donor test gene.")
    return g.upper()


@lru_cache(maxsize=1)
def _catalog():
    data = registry.clinical70._catalog()[1]
    index = {m["key"]: i for i, m in enumerate(data)}
    if len(index) != len(data):
        raise ValueError("Duplicate model identifier.")
    return data, index


def _effects(gene, selected):
    """Read only matching entries from the single-cell gene-major memory map."""
    genes, offsets, model, values = registry.clinical70._effects()
    if gene not in genes:
        raise ValueError("Gene not found in the donor panel.")
    j = genes[gene]
    start, stop = map(int, offsets[j : j + 2])
    candidates = model[start:stop]
    if np.any(candidates[1:] <= candidates[:-1]):
        raise ValueError("Inconsistent donor model index.")
    hits = {}
    for idx, offset in zip(selected, np.searchsorted(candidates, selected)):
        if offset < len(candidates) and candidates[offset] == idx:
            row = dict(zip(registry.clinical70.MEASURES, values[start + offset].tolist()))
            if not isfinite(row["effect"]):
                raise ValueError("Invalid effect.")
            for k in ("lo", "hi", "p", "q"):
                if not isfinite(row[k]):
                    row[k] = None
            if any(row[k] is not None and not 0 <= row[k] <= 1 for k in ("p", "q")):
                raise ValueError("Invalid significance value.")
            hits[idx] = row
    return hits


def _direction(value):
    if value is None:
        return "not_tested"
    return "higher" if value > 0 else "lower" if value < 0 else "zero"


def _prepare(base, gene):
    scope = base["scope"]
    a, b = scope["left"], scope["right"]
    data, lookup = _catalog()
    selected = [lookup[m["key"]] for row in base["rows"] for m in row["models"]]
    if len(selected) != len(set(selected)):
        raise ValueError("Model occurred in multiple projects.")
    scores = _effects(gene, selected)
    shared = set(base["shared_source_ids"])
    rows = []
    seen = set()
    for i in sorted(selected, key=lambda i: registry.representative_key(data[i])):
        m = data[i]
        source = m["source"] or m["project"]
        dx = m["dx"]
        if dx not in (a, b):
            raise ValueError("Unexpected donor model diagnosis.")
        tested = i in scores
        representative = tested and (dx, source) not in seen
        if representative:
            seen.add((dx, source))
        original = registry.gene_link(
            gene, dx, scope["category"], scope["level"], scope["cell"], scope["site"]
        )
        model_url = m["url"] + ("&" + urlencode(dict(gene=gene)) if tested else "")
        item = {
            k: m[k]
            for k in (
                "key",
                "cid",
                "dx",
                "disease",
                "diagnosis_basis",
                "id",
                "project",
                "case",
                "ref",
                "site",
                "tissue",
                "level",
                "label",
                "mode",
                "tier",
                "n_case",
                "n_ref",
                "n_donors",
                "paired",
                "unit",
                "small",
                "adjustment",
            )
        }
        item.update(
            source=source,
            source_key=source,
            gene=gene,
            side="left" if dx == a else "right",
            tested=tested,
            representative=representative,
            excluded=source in shared,
            origin=original,
            model_url=model_url,
            url=model_url + "&" + urlencode(dict(from70=original)),
        )
        item.update(scores[i] if tested else dict.fromkeys(registry.clinical70.MEASURES))
        item["direction"] = _direction(item["effect"])
        for k in ("p", "q"):
            item[k + "05"] = item[k] < CUTOFF if item[k] is not None else None
        rows.append(item)
    return sorted(
        rows,
        key=lambda m: (m["side"], m["source"], not m["representative"], not m["tested"], m["key"]),
    )


def _describe(rows, *, removed=False):
    reps = [r for r in rows if r["representative"]]
    tested = {r["source"] for r in rows if r["tested"]}
    eligible = {r["source"] for r in rows}
    if len(reps) != len(tested) or {r["source"] for r in reps} != tested:
        raise ValueError("Expected one representative per tested source.")
    status = "ok" if reps else "not_tested" if rows else "all_excluded" if removed else "no_model"
    d = dict(
        status=status,
        sources=len(reps),
        eligible_sources=len(eligible),
        source_ids=sorted(tested),
        eligible_source_ids=sorted(eligible),
        untested_source_ids=sorted(eligible - tested),
        representative_keys=[r["key"] for r in reps],
        eligible_models=len(rows),
        tested_models=sum(r["tested"] for r in rows),
    )
    for prefix, sign in [("positive", 1), ("negative", -1), ("zero", 0)]:
        subset = [r for r in reps if (r["effect"] * sign > 0 if sign else r["effect"] == 0)]
        d[prefix] = len(subset)
        for k in ("p", "q"):
            d[prefix + "_" + k + "05"] = sum(r[k] is not None and r[k] < CUTOFF for r in subset)
    for k in ("p", "q"):
        d["missing_" + k] = sum(r[k] is None for r in reps)
        d[k + "05"] = sum(d[p + "_" + k + "05"] for p in ("positive", "negative", "zero"))
    d["direction"] = (
        "unavailable"
        if not reps
        else "mixed"
        if d["positive"] and d["negative"]
        else "zero"
        if d["zero"] == len(reps)
        else "higher"
        if d["positive"] == len(reps)
        else "lower"
        if d["negative"] == len(reps)
        else "nonnegative"
        if d["positive"]
        else "nonpositive"
    )
    return d


def query(left, right, *, gene, category="control", site="", level="all", cell=""):
    """Compare two diagnoses with all eligible shared source groups removed.

    Use control for published control comparisons, healthy for explicit healthy
    controls. The overlap always uses this exact tissue and population scope.
    """
    gene = _symbol(gene)
    if category not in ("control", "healthy"):
        raise ValueError("Select a donor model reference.")
    base = sources141.query(left, right, category=category, site=site, level=level, cell=cell)
    if base["scope"]["left"] == base["scope"]["right"]:
        raise ValueError("Select two different diseases.")
    rows = _prepare(base, gene)
    d = dict(
        scope=dict(base["scope"], gene=gene),
        cutoff=CUTOFF,
        operator="<",
        shared_source_ids=base["shared_source_ids"],
        shared_project_ids=base["shared_project_ids"],
        linked_pairs=base["linked_pairs"],
        rows=rows,
    )
    for side in ("left", "right"):
        own = [r for r in rows if r["side"] == side]
        kept = [r for r in own if not r["excluded"]]
        before = _describe(own)
        after = _describe(kept, removed=bool(own))
        d[side] = dict(
            base[side],
            before=before,
            after=after,
            removed_tested_source_ids=sorted(set(before["source_ids"]) - set(after["source_ids"])),
        )
    d["tested_shared_source_ids"] = sorted(
        set(d["left"]["before"]["source_ids"]) & set(d["right"]["before"]["source_ids"])
    )
    d["status"] = (
        "incomplete"
        if any(d[s]["before"]["status"] != "ok" for s in ("left", "right"))
        else "no_overlap"
        if not d["shared_source_ids"]
        else "insufficient_after"
        if any(d[s]["after"]["status"] != "ok" for s in ("left", "right"))
        else "ok"
    )
    return d


def analyze(scope, gene=""):
    """Re-read trusted data for an existing sources141 result or its scope."""
    if not isinstance(scope, dict):
        raise ValueError("Provide the donor scope.")
    args = scope.get("scope", scope)
    if (
        not isinstance(args, dict)
        or not set(args) <= set(SCOPE)
        or not {"left", "right", "category"} <= set(args)
        or not isinstance(gene, str)
        or not isinstance(args.get("gene", ""), str)
    ):
        raise ValueError("Invalid donor scope.")
    prior = args.get("gene", "")
    if prior and gene and _symbol(prior) != _symbol(gene):
        raise ValueError("A different gene was already selected.")
    return query(**dict(args, gene=gene or prior))


def model_rows(d):
    """Full-precision donor test export. Missing measurements remain None."""
    for r in d["rows"]:
        yield dict(d["scope"], **r)


def summary_rows(d):
    """One export row per disease and stage with source and representative IDs."""
    for side in ("left", "right"):
        for stage in ("before", "after"):
            result = dict(
                d["scope"],
                side=side,
                dx=d[side]["code"],
                stage=stage,
                cutoff=d["cutoff"],
                operator=d["operator"],
                shared_source_ids=d["shared_source_ids"],
                tested_shared_source_ids=d["tested_shared_source_ids"],
                **d[side][stage],
            )
            yield {k: " | ".join(v) if isinstance(v, list) else v for k, v in result.items()}
