"""Named within-tissue contrasts from public matrix assignments only."""

from itertools import combinations
from collections import defaultdict
import re


def identity(a, b):
    return tuple(sorted((tuple(sorted(a)), tuple(sorted(b)))))


def valid(values):
    return values and not re.fullmatch(
        "none|unknown|n/?a|missing|not (reported|available)|other|unspecified", values, re.I
    )


def clean(arms):
    ids = [i for v in arms.values() for i in v]
    return len(ids) == len(set(ids))


def resolve(svc, k, r):
    groups = r["fields"]
    tissue = groups.get("Tissue", {})
    if len(tissue) < 2 or not clean(tissue) or r["kind"] != "bk":
        return []
    donor = r.get("donors") or [None] * r["n"]
    seen = {identity(a, b) for g in groups.values() for a, b in combinations(g.values(), 2)}
    offered = []

    def register(name, arms, paired=False):
        if name in groups or any(a["name"] == name for a in offered):
            return
        arms = {a: sorted(v) for a, v in arms.items() if valid(a) and len(v) >= 3}
        if not clean(arms):
            return
        pairs = []
        keep = set()
        existing = set()
        for a, b in combinations(arms, 2):
            try:
                x, y, m = svc.design(dict(r, fields={name: arms}), dict(field=name, a=a, b=b))
            except ValueError:
                continue
            if bool(m["paired"]) != paired or m["unmatched"]:
                continue
            if paired and (m["missingDonor"] or m["collapsed"]):
                continue
            if m["missingDonor"] not in (0, len(arms[a]) + len(arms[b])):
                continue
            if identity(arms[a], arms[b]) in seen:
                existing.add((a, b))
                continue
            keep.update([a, b])
            pairs.append((a, b))
        if not pairs:
            return
        arms = {a: v for a, v in arms.items() if a in keep}
        # Keep the other names attached to their original contrasts. Never offer
        # a new multi-arm selector in which a rejected pair could also be run.
        same = sum(a in keep and b in keep for a, b in existing)
        if len(pairs) + same != len(arms) * (len(arms) - 1) // 2:
            for a, b in pairs:
                register(name + " · " + a + " vs " + b, {a: arms[a], b: arms[b]}, paired)
            return
        offered.append(dict(name=name, arms=arms, paired=paired, new=len(pairs)))
        for a, b in pairs:
            seen.add(identity(arms[a], arms[b]))

    status = next((f for f in ("Subject status", "Subject group", "Disease") if f in groups), None)
    if not status:
        return []
    cells = groups.get("Cell type", {})
    if cells and not clean(cells):
        return []
    for f in [status] + (["Response"] if "Response" in groups else []):
        for field, cols in tissue.items():
            if not valid(field):
                continue
            part = field.replace("_", " ")
            t = set(cols)
            levels = {lab: set(ids) & t for lab, ids in cells.items() if t.intersection(ids)}
            if not levels or len(levels) == 1 and next(iter(levels.values())) == t:
                levels = {"": t}
            for label, ids in levels.items():
                arms = {arm: ids.intersection(values) for arm, values in groups[f].items()}
                register(f + " · " + part + (" · " + label if label else ""), arms)
    # Require one observation of each tissue for every retained donor.
    for arm, values in groups[status].items():
        if not valid(arm):
            continue
        arms = {
            field: set(cols).intersection(values) for field, cols in tissue.items() if valid(field)
        }
        if cells and any(
            sum(bool(v.intersection(g)) for g in cells.values()) > 1 for v in arms.values()
        ):
            continue
        register("Tissue · " + arm, arms, True)
    return offered


def derive(svc):
    return {k: label for k, r in svc.INDEX.items() if (label := resolve(svc, k, r))}
