"""Two spatial features on exactly the same retained positions, within study."""

from collections import defaultdict
from fractions import Fraction
from statistics import median
import re
import numpy as np
from .schema import registry, validate, public, require, SourceError

FIELDS = ("joint_pct", "x_pct", "y_pct", "marginal_product_pct", "excess_pp")
ARMS = ("case", "ref")
NOTE = (
    "Within each record, divide the number of spots with both counts above zero by all jointly measured spots. "
    "A spot can contain multiple cells. Same-spot detection does not establish same-cell expression or interaction. "
    "The marginal product is a descriptive baseline only. No spatial test or P value was computed."
)
RULES = dict(
    joint_pct="100 × both / jointly measured spots in this record",
    marginal_product_pct="100 × (X-positive fraction) × (Y-positive fraction) within this record",
    excess_pp="Observed minus marginal product within each record, before taking medians",
    records="Median across records of one donor in one condition, regardless of spot count",
    blocks="GSE174647 sensitivity only. Median within tissue block, then median across blocks of one donor",
    paired="Median of lesional minus nonlesional donor differences, complete donor pairs only",
    independent="Difference between the case and control medians of donor summaries, no pairs",
    omissions="Leave one donor out at a time. The range is a sensitivity summary, not a confidence interval.",
)


def clean(text):
    if not isinstance(text, str) or not text.isascii() or len(text) > 64:
        raise ValueError
    val = text.strip().upper()
    if not re.fullmatch(r"[A-Z0-9][A-Z0-9_.-]{0,63}", val) and val != "THRA1/BTR":
        raise ValueError
    return val


def pct(a, n):
    return Fraction(100 * a, n) if a is not None and n else None


def observe(sp, sid, n, columns, size):
    # Decode only two CSC spans from the record, preserving zeros. Temporary
    # storage consists of one byte per spot plus the two checked sparse spans.
    flags = np.zeros(n, dtype=np.uint8)
    counts = [None, None]
    if any(c is not None for c in columns):
        data, indices, ptr = sp.sparse(sp.DATA / sid)
        require(
            len(ptr) == size + 1
            and ptr[0] == 0
            and ptr[-1] == len(data) == len(indices)
            and data.ndim == indices.ndim == ptr.ndim == 1
            and indices.dtype.kind in "iu"
            and ptr.dtype.kind in "iu"
        )
        for side, j in enumerate(columns):
            if j is None:
                continue
            a, b = int(ptr[j]), int(ptr[j + 1])
            require(0 <= a <= b <= len(data) and b - a <= n)
            loc = indices[a:b]
            values = data[a:b]
            require(
                np.isfinite(values).all()
                and np.all(values >= 0)
                and np.all(loc >= 0)
                and np.all(loc < n)
            )
            # Neither location order nor nonzero-only CSC storage is assumed.
            if len(loc) > 1 and not np.all(loc[1:] > loc[:-1]):
                require(len(np.unique(loc)) == len(loc))
            found = loc[values > 0]
            flags[found] |= 1 << side
            counts[side] = int(len(found))
    x, y = counts
    nx, ny = pct(x, n), pct(y, n)
    measured = 0 if None in counts else n
    both = int(np.count_nonzero(flags == 3)) if measured else None
    joint = pct(both, measured)
    baseline = nx * ny / 100 if measured else None
    return dict(
        n_spots=n,
        jointly_measured=measured,
        x_detected=x,
        y_detected=y,
        x_only=x - both if measured else None,
        y_only=y - both if measured else None,
        both=both,
        neither=n - x - y + both if measured else None,
        joint_pct=joint,
        x_pct=nx,
        y_pct=ny,
        marginal_product_pct=baseline,
        excess_pp=joint - baseline if measured else None,
    )


def mid(values):
    xs = [x for x in values if x is not None]
    return median(xs) if xs else None


def aggregate(rows, units=None):
    if not rows:
        return None
    used = rows if units is None else units
    metrics = {k: mid(r[k] for r in used) for k in FIELDS}
    return dict(
        ids=[r["id"] for r in rows],
        n_records=len(rows),
        n_units=len(used),
        n_measured=sum(r["joint_pct"] is not None for r in used),
        n_spots=sum(r["n_spots"] for r in rows),
        jointly_measured=sum(r["jointly_measured"] for r in rows),
        both=sum(r["both"] for r in rows if r["both"] is not None)
        if metrics["joint_pct"] is not None
        else None,
        **metrics,
    )


def subtract(a, b):
    return None if a is None or b is None else a - b


def metric(people, paired, key):
    # For paired contrasts both arm medians use the same complete subjects.
    sides = {
        arm: {p["donor"]: p[arm][key] for p in people if p[arm] and p[arm][key] is not None}
        for arm in ARMS
    }
    case, ref = sides.values()
    if paired:
        common = case.keys() & ref.keys()
        case = {k: case[k] for k in common}
        ref = {k: ref[k] for k in common}
    else:
        require(case.keys().isdisjoint(ref))
    a = mid(case.values())
    b = mid(ref.values())
    omit = {}
    if paired:
        deltas = {d: case[d] - ref[d] for d in common}
        difference = mid(deltas.values())
        if len(deltas) >= 3:
            omit = {d: mid(v for i, v in deltas.items() if i != d) for d in deltas}
        flags = dict(
            n_pairs=len(deltas),
            up=sum(v > 0 for v in deltas.values()) if deltas else None,
            down=sum(v < 0 for v in deltas.values()) if deltas else None,
            tied=sum(v == 0 for v in deltas.values()) if deltas else None,
        )
    else:
        difference = subtract(a, b) if min(len(case), len(ref)) >= 2 else None
        if min(len(case), len(ref)) >= 3:
            for d in case.keys() | ref.keys():
                omit[d] = mid(v for i, v in case.items() if i != d) - mid(
                    v for i, v in ref.items() if i != d
                )
        flags = dict(n_pairs=None, up=None, down=None, tied=None)
    if key == "joint_pct":
        for p in people:
            p["omit_delta_pp"] = omit.get(p["donor"])
    return dict(
        n_case=len(case),
        n_ref=len(ref),
        case_median=a,
        ref_median=b,
        delta_pp=difference,
        leave_one_low_pp=min(omit.values(), default=None),
        leave_one_high_pp=max(omit.values(), default=None),
        **flags,
    )


def contrast(spec, rows, paired, blocks=None):
    grouped = defaultdict(lambda: {arm: [] for arm in ARMS})
    arms = {arm: [] for arm in ARMS}
    for s in rows:
        if s["comparison"] != spec["name"]:
            continue
        grouped[s["donor"]][s["arm"]].append(s)
        arms[s["arm"]].append(s)
    people = []
    for donor, items in sorted(grouped.items()):
        p = dict(donor=donor)
        for arm in ARMS:
            observations = items[arm]
            units = None
            if blocks is not None:
                # Only GSE174647 has a verified donor-local tissue block key.
                inside = defaultdict(list)
                for r in observations:
                    inside[r["sample"]].append(r)
                units = [
                    dict(donor=donor, arm=arm, block=k, **aggregate(v))
                    for k, v in sorted(inside.items())
                ]
                blocks.extend(units)
            p[arm] = aggregate(observations, units)
        left, right = p["case"], p["ref"]
        eligible = not paired or bool(left and right)
        p["status"] = (
            "unpaired"
            if not eligible
            else "included"
            if (left or right)["joint_pct"] is not None
            else "not_measured"
        )
        for arm in ARMS:
            for r in items[arm]:
                r["status"] = p["status"]
        if paired:
            p["deltas_pp"] = {k: subtract(left[k], right[k]) if eligible else None for k in FIELDS}
        p["delta_pp"] = p["deltas_pp"]["joint_pct"] if paired else None
        people.append(p)
    if paired:
        require(sum(bool(p["case"] and p["ref"]) for p in people) == spec["expected"])
    else:
        require([sum(p[s] is not None for p in people) for s in ARMS] == spec["expected"])
    metrics = {k: metric(people, paired, k) for k in FIELDS}
    counts = {
        s: dict(
            records=len(items),
            spots=sum(r["n_spots"] for r in items),
            donors=len({r["donor"] for r in items}),
            joint_included_records=sum(r["status"] == "included" for r in items),
            joint_included_spots=sum(
                r["jointly_measured"] for r in items if r["status"] == "included"
            ),
        )
        for s, items in arms.items()
    }
    return dict(
        name=spec["name"],
        case=spec["case"],
        ref=spec["ref"],
        design="paired" if paired else "independent",
        weighting="blocks" if blocks is not None else "records",
        counts=counts,
        n_donors=len(people),
        eligible_pairs=spec["expected"] if paired else None,
        metrics=metrics,
        donors=people,
    )


def floats(d):
    if isinstance(d, Fraction):
        return float(d)
    if isinstance(d, dict):
        return {k: floats(v) for k, v in d.items()}
    if isinstance(d, list):
        return [floats(v) for v in d]
    return d


def _query(sp, anchor, x, y):
    keys = (clean(x), clean(y))
    if keys[0] == keys[1] or not isinstance(anchor, str):
        raise ValueError
    project = registry()[1].get(anchor)
    if not project:
        raise ValueError
    study = validate(sp, project)
    labels, lookup = sp.features(min(study["records"]))
    header = public(study)
    require(len(labels) == len(lookup) == header["panel_size"])
    columns = [lookup.get(g) for g in keys]
    names = [str(labels[j]) if j is not None else g for g, j in zip(keys, columns)]
    require([g.upper() for g in names] == list(keys))
    rows = []
    for sid, unit in sorted(study["records"].items()):
        group, arm = study["assignments"].get(sid, (None, None))
        counts = observe(sp, sid, unit["n"], columns, len(labels))
        info = {
            f: unit.get(f)
            for f in (
                "source",
                "donor",
                "sample",
                "slide",
                "region",
                "batch",
                "replicate",
                "condition",
            )
        }
        rows.append(
            dict(id=sid, **info, comparison=group, arm=arm, status="outside_contrast", **counts)
        )
    comparisons = [contrast(g, rows, study["paired"]) for g in study["groups"]]
    blocks = []
    if study["has_blocks"]:
        comparisons.append(contrast(study["groups"][0], rows, False, blocks))
        require(len(blocks) == 36)
    return floats(
        dict(
            release=394,
            **header,
            id=anchor,
            x=names[0],
            y=names[1],
            unmeasured=[g for g, j in zip(keys, columns) if j is None],
            method=NOTE,
            rules=dict(RULES),
            sections=rows,
            groups=comparisons,
            blocks=blocks,
        )
    )


def query(sp, id, x, y):
    """Use a section identifier only to choose the complete matching study."""
    import multi325

    with multi325.gate:
        return _query(sp, id, x, y)
