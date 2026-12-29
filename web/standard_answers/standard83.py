"""Descriptive standardization by the pooled weights of shared, measured atlas subtypes."""

from math import fsum
from urllib.parse import parse_qs


def pct(n, d):
    return 100 * n / d if d else None


def compare(data):
    if len(data["sites"]) != 2:
        return None
    left, right = data["sites"]
    a, b = [data["regions"][s] for s in (left, right)]
    if set(a.get("tissue_labels", {})) & set(b.get("tissue_labels", {})) or (
        "Gut" in (left, right) and {"Ileum", "Rectum", "Colon"}.intersection([left, right])
    ):
        return dict(reason="overlap")
    columns = [r["subtypes"] for r in [a, b]]
    keys = sorted(set(columns[0]) | set(columns[1]))

    def count(k, i, f="measured"):
        return columns[i].get(k, {}).get(f, 0)

    sides = range(2)
    common = [k for k in keys if min(count(k, i) for i in sides) > 0]
    stable = [k for k in common if min(count(k, i) for i in sides) >= 20]

    def weights(group, field):
        raw = {k: sum(count(k, i, field) for i in sides) for k in group}
        total = sum(raw.values())
        return {k: v / total for k, v in raw.items()}

    w = weights(common, "measured")
    full = weights(common, "profiles")
    w20 = weights(stable, "measured")

    def project(parts, i):
        return (
            100
            * fsum(weight * count(k, i, "detected") / count(k, i) for k, weight in parts.items())
            if parts
            else None
        )

    summary = {}
    for i, site in enumerate((left, right)):

        def total(f, group):
            return sum(count(k, i, f) for k in group)

        measured = total("measured", keys)
        profiles = total("profiles", keys)
        m = total("measured", common)
        d = total("detected", common)
        c = total("profiles", common)
        summary[site] = dict(
            profiles=profiles,
            measured=measured,
            detected=total("detected", keys),
            pooled_pct=pct(total("detected", keys), measured),
            assay_coverage_pct=pct(measured, profiles),
            common_measured=m,
            common_profiles=c,
            common_detected=d,
            common_measured_fraction_pct=pct(m, measured),
            common_profile_fraction_pct=pct(c, profiles),
            common_measured_of_all_pct=pct(m, profiles),
            common_crude_pct=pct(d, m),
            standardized_pct=project(w, i),
            sensitivity_min20_pct=project(w20, i),
            sensitivity_profile_weight_pct=project(full, i),
            min20_measured=total("measured", stable),
            min20_detected=total("detected", stable),
        )
    delta = {}
    for tag in [
        "pooled",
        "common_crude",
        "standardized",
        "sensitivity_min20",
        "sensitivity_profile_weight",
    ]:
        x, y = [r[tag + "_pct"] for r in summary.values()]
        delta[tag + "_pp"] = x - y if x is not None and y is not None else None
    rows = [
        dict(
            label=k,
            common=k in w,
            min20=k in w20,
            weight_pct=100 * w[k] if k in w else None,
            weight_min20_pct=100 * w20[k] if k in w20 else None,
            profile_weight_pct=100 * full[k] if k in full else None,
        )
        for k in keys
    ]
    return dict(
        reason="" if w else "no_common",
        common=len(w),
        union=len(keys),
        min20=len(stable),
        weak_support_count=len(common) - len(stable),
        weak_support_weight_pct=100 * fsum(v for k, v in w.items() if k not in w20) if w else None,
        summary=summary,
        first_minus_second=delta,
        weights=rows,
    )


def resolve(engine, query):
    import tissue81

    gene, sites, pop, level, flags = tissue81.parse(query)
    if level != "lineage":
        raise ValueError("Select a cell class.")
    data = engine.subtypes(gene, sites, pop, **flags)
    data["comparison"] = compare(data)
    return data


def endpoint(h, u, engine):
    args = parse_qs(u.query, keep_blank_values=True, max_num_fields=5)
    if not all(len(v) == 1 for v in args.values()):
        raise ValueError("Choose a single value per field.")
    with h.server.throttle:
        data = resolve(engine, {k: v[0] for k, v in args.items()})
    return h.js(data)
