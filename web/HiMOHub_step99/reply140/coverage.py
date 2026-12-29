"""Descriptive specificity checks within projects. Restrict both sides to measured populations."""

from collections import Counter
from statistics import median
from urllib.parse import urlencode
from fractions import Fraction
import math

MINIMUM = 20


def counts(engine, gene, study, selected):
    g = engine.b.sc._GENEMAP[gene.upper()]
    if selected is None or len(selected) == len(study["labels"]):
        table = engine._reference(study, g)
    else:
        table = engine._table(study, g)[:, selected, :, :].sum(axis=(1, 2))
    cells = {}
    for key, ix in study["parent"].items():
        total, n, hits = map(int, table[ix].sum(axis=0))
        if not 0 <= hits <= n <= total:
            raise ValueError("Invalid count")
        if total:
            cells[key] = (hits, n, total)
    if sum(t[2] for t in cells.values()) != int(table[:, 0].sum()):
        raise ValueError("Unassigned subtype")
    return cells


def compare(engine, ids, gene, population, site="", minimum=MINIMUM, *, cache=None):
    if minimum < 1:
        raise ValueError("Positive denominator required")
    if site and site not in engine._index:
        return None
    targets = dict(engine._index[site]) if site else dict.fromkeys(range(len(engine._studies)))
    if population not in engine._lineages or gene.upper() not in engine.b.sc._GENEMAP:
        return None
    selected = sorted(set(ids) & targets.keys())
    rows = []
    excluded = Counter()
    for i in selected:
        study = engine._studies[i]
        if i != study["id"]:
            raise ValueError("Project index changed")
        # Private to a single gene/site request. All cutoffs reuse the same measured counts.
        if cache is None:
            cells = counts(engine, gene, study, targets[i])
        else:
            if i not in cache:
                cache[i] = counts(engine, gene, study, targets[i])
            cells = cache[i]
        if population not in cells:
            excluded["absent"] += 1
            continue
        if not cells[population][1]:
            excluded["unmeasured"] += 1
            continue
        if cells[population][1] < minimum:
            excluded["few_target"] += 1
            continue
        usable = {p: Fraction(k, n) for p, (k, n, t) in cells.items() if n >= minimum}
        own = usable.pop(population)
        if not usable:
            excluded["no_comparator"] += 1
            continue
        top = max(usable.values())
        ties = sorted(p for p, v in usable.items() if v == top)
        comp = min(ties, key=lambda p: (-cells[p][1], p))
        target_k, target_n, _ = cells[population]
        other_k, other_n, _ = cells[comp]
        direct = dict(id=i, tab="map", gene=gene, group="lineage", focus=population)
        rows.append(
            dict(
                id=i,
                project=study["project"],
                source=study["source"],
                site=site,
                gene=gene,
                population=population,
                minimum=minimum,
                measured=target_n,
                detected=target_k,
                pct=float(own * 100),
                others=len(usable),
                other_positive=sum(v > 0 for v in usable.values()),
                comparator=comp,
                comparator_ties=len(ties),
                other_measured=other_n,
                other_detected=other_k,
                other_pct=float(top * 100),
                gap_pp=float(100 * (own - top)),
                highest=own > top,
                tied=own == top,
                only=own > 0 and not top,
                shared=own > 0 and top > 0,
                both_zero=own == top == 0,
                url="/study?" + urlencode(direct),
            )
        )
    summary = dict(
        gene=gene,
        population=population,
        site=site,
        minimum=minimum,
        matched=len(selected),
        projects=len(rows),
        excluded=dict(excluded),
        sources=len({r["source"] or r["project"] for r in rows}),
        elsewhere=sum(bool(r["other_positive"]) for r in rows),
        higher=sum(r["highest"] for r in rows),
        tied=sum(r["tied"] for r in rows),
        only=sum(r["only"] for r in rows),
        shared=sum(r["shared"] for r in rows),
        absent_both=sum(r["both_zero"] for r in rows),
        observed=sum(r["detected"] > 0 for r in rows),
        median_target=median(r["pct"] for r in rows) if rows else None,
        median_gap=median(r["gap_pp"] for r in rows) if rows else None,
    )
    return summary, rows
