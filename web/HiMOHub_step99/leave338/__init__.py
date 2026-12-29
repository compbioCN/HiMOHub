"""Leave one registered source out of a selected S300 RNA evidence set.

This is a descriptive count of existing estimates, not a new statistical test.
Each omission drops all rows from one source. Different genes, diseases and
sites never enter a shared result. No subject IDs or effect pooling are used.
"""

from collections import defaultdict
from math import isfinite

if __package__ and "." in __package__:
    from .. import overlap334 as provenance
else:
    import overlap334 as provenance


def _group_by(rows, field):
    groups = defaultdict(list)
    for r in rows:
        groups[r[field]].append(r)
    return groups


def _direction(up, down, ties):
    if up and down:
        return "mixed"
    if up:
        return "nonnegative" if ties else "higher"
    if down:
        return "nonpositive" if ties else "lower"
    return "zero" if ties else "none"


def _counts(sources):
    total = up = down = q_available = bh = bh_sources = 0
    up_sources = down_sources = mixed_sources = tied_sources = 0
    for group in sources:
        a = sum(r["effect"] > 0 for r in group)
        b = sum(r["effect"] < 0 for r in group)
        up += a
        down += b
        total += len(group)
        if a and b:
            mixed_sources += 1
        elif a == len(group):
            up_sources += 1
        elif b == len(group):
            down_sources += 1
        else:
            # Exactly zero in at least one row. Neither strict unanimity nor opposition.
            tied_sources += 1
        q = [r["q"] for r in group if r["q"] is not None]
        q_available += len(q)
        passed = sum(v < 0.05 for v in q)
        bh += passed
        bh_sources += bool(passed)
    ties = total - up - down
    return dict(
        comparisons=total,
        sources=len(sources),
        up=up,
        down=down,
        ties=ties,
        direction=_direction(up, down, ties),
        up_sources=up_sources,
        down_sources=down_sources,
        mixed_sources=mixed_sources,
        tied_sources=tied_sources,
        q_available=q_available,
        bh=bh,
        bh_sources=bh_sources,
    )


def _summarize(rows):
    tested = [r for r in rows if r["effect_status"] == "tested"]
    sources = _group_by(tested, "source")
    baseline = _counts(list(sources.values()))
    omissions = []
    for source, group in sources.items():
        remaining = _counts([v for key, v in sources.items() if key != source])
        omissions.append(
            dict(
                source=source,
                label=provenance.label(group[0]),
                removed=len(group),
                remaining=remaining,
            )
        )
    return dict(untested=len(rows) - len(tested), baseline=baseline, omissions=omissions)


def _checked(rows):
    """Validate scope and keep one result per exact gene and registered design."""
    indexed = {}
    designs, _ = provenance._index()
    for row in rows:
        key = row["gene"], provenance.signature(row)
        expected = designs.get(key[1])
        if (
            not expected
            or row.get("test_unit") != expected["unit"]
            or any(row.get(k) != expected[k] for k in provenance.VERIFY)
        ):
            raise ValueError("Unknown design or changed RNA comparison metadata.")
        if row["effect_status"] == "tested":
            value, q = row["effect"], row["q"]
            if not isfinite(value) or (q is not None and (not isfinite(q) or not 0 <= q <= 1)):
                raise ValueError("A tested row has a missing effect or invalid q value.")
        elif row["effect_status"] not in ("unmapped", "untestable", "untested"):
            raise ValueError("Not an S300 effect status.")
        if key in indexed:
            old = indexed[key]
            same = ("test_unit", "test_n1", "test_n2", "effect_status", "effect", "p", "q")
            if any(row.get(k) != old.get(k) for k in same + provenance.VERIFY):
                raise ValueError("Conflicting rows for one gene and comparison.")
        else:
            indexed[key] = row
    accepted = list(indexed.values())
    # Verify registered sources and the repeated designs' actual group sizes.
    provenance.audit(accepted)
    return accepted


def review(rows):
    """Summarize an iterable of S300 lookup rows, retaining empty scopes and input order.

    Use original S300 rows with unrounded values. Strata split comparisons by
    comparator category and actual test unit. A single-source omission correctly
    yields zero remaining estimates and direction 'none'.
    """
    groups = defaultdict(list)
    for row in _checked(rows):
        groups[row["gene"], row["disease"], row["site"]].append(row)
    results = []
    for (gene, disease, site), values in groups.items():
        strata = defaultdict(list)
        for r in values:
            strata[r["control"], r["test_unit"]].append(r)
        summary = _summarize(values)
        separated = []
        for (control, unit), subgroup in strata.items():
            separated.append(dict(control=control, test_unit=unit, **_summarize(subgroup)))
        results.append(
            dict(
                gene=gene,
                disease=disease,
                site=site,
                **summary,
                controls=list(dict.fromkeys(r["control"] for r in values)),
                units=list(dict.fromkeys(r["test_unit"] for r in values)),
                strata=separated,
            )
        )
    return results
