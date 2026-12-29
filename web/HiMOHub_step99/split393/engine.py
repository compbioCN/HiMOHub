"""S393. Within-donor decomposition on frozen S388 fractions, with explicit residuals."""

from collections import Counter
from fractions import Fraction as Q
import codetect388 as base
from codetect388.engine import SourceError, population

SIDES = ("case", "ref")
TERMS = (
    "delta_pp",
    "composition_pp",
    "within_pp",
    "sparse_pp",
    "one_sided_pp",
    "strict_composition_pp",
    "strict_within_pp",
    "strict_sparse_pp",
)
SUPPORT = ("supported", "sparse", "one_sided", "not_observed", "unmeasured")
METHOD = dict(
    scale="Percentage points of co-detection among all jointly measured named cells",
    contrast="Case minus reference. Equal weight for each donor, separate studies.",
    contribution="Lineage double-positive count divided by the total jointly measured across all lineages in this donor and region.",
    composition="Difference in lineage fractions times the mean of the two within-lineage detection rates.",
    within="Mean lineage fraction times the difference in within-lineage detection rates.",
    support="At least 20 cells and 10,000 mapped counts in each region of this donor and lineage.",
    sensitivity="At least 40 cells and 20,000 mapped counts on both sides. One-sided contributions remain separate.",
    missing="No imputation. Retain sparse and one-sided contributions without splitting them.",
    coverage="Mean percentage of all jointly measured cells belonging to supported lineages, equal donor weights.",
    averaging="Each contribution uses the same study donor denominator. Empty terms have no eligible observations.",
    inference="Descriptive components. S388 exact and Holm P values are for the whole-population change only.",
)


class Inconsistent(SourceError):
    pass


def require(condition):
    if not condition:
        raise Inconsistent("Paired lineage source mismatch.")


def numeric(fields):
    return {k: (float(v) if isinstance(v, Q) else v) for k, v in fields.items()}


def observed_sum(values):
    # An entirely unsupported term is unestimated, not a zero estimate.
    valid = [v for v in values if v is not None]
    return sum(valid, Q()) if valid else None


def identity(record):
    actual = record["delta_pp"]
    for prefix in ("", "strict_"):
        terms = [record[prefix + t + "_pp"] for t in ("composition", "within", "sparse")]
        require(observed_sum([*terms, record["one_sided_pp"]]) == actual)


def valid_arm(arm, eligible):
    n, j, p, d = arm["profiles"], arm["joint"], arm["both"], arm["mapped_counts"]
    require(n >= 0 and d >= 0 and bool(d) == bool(n))
    # Both frozen studies have a uniform measurement panel across all included units.
    require(j == (n if eligible else 0))
    if j:
        require(p is not None and 0 <= p <= j and arm["pct"] == 100 * p / j)
    else:
        require(p is None and arm["pct"] is None)


def support(left, right, eligible):
    if not eligible:
        return "unmeasured"
    a, b = left["joint"], right["joint"]
    if not (a or b):
        return "not_observed"
    if not (a and b):
        return "one_sided"
    if min(a, b) < 20 or min(left["mapped_counts"], right["mapped_counts"]) < 10000:
        return "sparse"
    return "supported"


def detail(meta, r, whole):
    eligible = not meta["unmeasured"]
    require(r["pair"] == whole["pair"])
    left, right = r["case"], r["ref"]
    state = support(left, right, eligible)
    require(
        r["supported"] == (state == "supported")
        and r["complete"] == (state in ("supported", "sparse"))
    )
    strict = state
    low_n = low_depth = None
    if r["complete"]:
        n = min(left["joint"], right["joint"])
        depth = min(left["mapped_counts"], right["mapped_counts"])
        low_n, low_depth = n < 20, depth < 10000
        if n < 40 or depth < 20000:
            strict = "sparse"
    out = dict(
        pair=r["pair"],
        lineage=meta["lineage"],
        label=meta["label"],
        support=state,
        strict_support=strict,
        low_cells=low_n,
        low_depth=low_depth,
        observed_side=next((side for side in SIDES if r[side]["joint"]), None)
        if state == "one_sided"
        else None,
    )
    out.update(dict.fromkeys(TERMS))
    shares = []
    rates = []
    contrib = []
    for side in SIDES:
        a = r[side]
        valid_arm(a, eligible)
        total = whole[side]["joint"]
        cells = a["joint"]
        require(0 <= cells <= total and eligible == bool(total))
        share = Q(cells, total) if total else None
        rate = Q(100 * a["both"], cells) if cells else None
        part = Q(100 * a["both"], total) if cells else None
        shares.append(share)
        rates.append(rate)
        contrib.append(part)
        info = dict(
            profiles=a["profiles"],
            mapped_counts=a["mapped_counts"],
            joint=cells,
            both=a["both"],
            total_joint=total,
            share_pct=100 * share if total else None,
            rate_pct=rate,
            contribution_pp=part,
        )
        out.update({side + "_" + k: v for k, v in info.items()})
    if state not in ("unmeasured", "not_observed"):
        # No rate exists for a missing lineage. Its empty set contributes no double-positive cells.
        delta = (contrib[0] or Q()) - (contrib[1] or Q())
        out["delta_pp"] = delta
        if state == "one_sided":
            out["one_sided_pp"] = delta
        elif state == "sparse":
            out["sparse_pp"] = delta
            out["strict_sparse_pp"] = delta
        else:
            composition = (shares[0] - shares[1]) * (rates[0] + rates[1]) / 2
            within = (shares[0] + shares[1]) * (rates[0] - rates[1]) / 2
            out.update(composition_pp=composition, within_pp=within)
            if strict == "supported":
                out.update(strict_composition_pp=composition, strict_within_pp=within)
            else:
                out["strict_sparse_pp"] = delta
    identity(out)
    return out


def contribution(rows, denominator):
    terms = {}
    for name in TERMS:
        value = observed_sum(r[name] for r in rows)
        terms[name] = value / denominator if value is not None else None
    identity(terms)
    return terms


def counts(items):
    # Units are donor x lineage observations. Always expose donor support separately.
    c = Counter(r["support"] for r in items)
    require(len(items) == sum(c.values()))
    info = {k + "_n": c[k] for k in SUPPORT}
    for k in ("supported", "sparse"):
        info["strict_" + k + "_n"] = sum(r["strict_support"] == k for r in items)
    for tag in ("low_depth", "low_cells"):
        info[tag + "_n"] = sum(r[tag] is True for r in items)
    info["supported_donors"] = len({r["pair"] for r in items if r["support"] == "supported"})
    info["strict_supported_donors"] = len(
        {r["pair"] for r in items if r["strict_support"] == "supported"}
    )
    info["depth20k_n"] = sum(
        r["support"] == "supported"
        and min(r["case_mapped_counts"], r["ref_mapped_counts"]) >= 20000
        for r in items
    )
    require(
        info["supported_n"] + info["sparse_n"]
        == info["strict_supported_n"] + info["strict_sparse_n"]
    )
    return info


def donors(whole, ledger):
    out = []
    eligible = not whole["unmeasured"]
    for j, p in enumerate(whole["pairs"]):
        items = [rows[j] for rows in ledger.values()]
        require(len(items) == 33 and all(t["pair"] == p["pair"] for t in items))
        d = dict(pair=p["pair"], **counts(items), **contribution(items, 1))
        for side in SIDES:
            a = p[side]
            valid_arm(a, eligible)
            for key in ("profiles", "mapped_counts", "joint", "both"):
                v = observed_sum(t[side + "_" + key] for t in items)
                require(v == a[key])
                d[side + "_" + key] = a[key]
            d[side + "_pct"] = a["pct"]
            # Coverage is a fraction of measured cells, not the share of a signed
            # difference. The latter is unstable near zero or under cancellation.
            for prefix in ("", "strict_"):
                supported = [t for t in items if t[prefix + "support"] == "supported"]
                included = sum(t[side + "_joint"] for t in supported)
                require(0 <= included <= a["joint"])
                d[side + "_" + prefix + "supported_joint"] = included
                d[side + "_" + prefix + "support_pct"] = (
                    Q(100 * included, a["joint"]) if a["joint"] else None
                )
        require(p["complete"] == eligible)
        delta = d["delta_pp"]
        if eligible:
            direct = Q(100 * p["case"]["both"], p["case"]["joint"]) - Q(
                100 * p["ref"]["both"], p["ref"]["joint"]
            )
            require(delta == direct and float(delta) == p["delta_pp"])
        else:
            require(delta is None and p["delta_pp"] is None)
        out.append(d)
    # Retain the original n-1 denominator after dropping a donor. No supported
    # data in the remaining n-1 donors means a blank, not a zero estimate.
    for j, r in enumerate(out):
        omitted = contribution(out[:j] + out[j + 1 :], len(out) - 1)
        for key, v in omitted.items():
            r["omit_" + key] = v
        v = r["omit_delta_pp"]
        require((float(v) if v is not None else None) == whole["pairs"][j]["omit_delta_pp"])
    return out


def status(count):
    if count["unmeasured_n"]:
        return "unmeasured"
    if count["supported_n"]:
        return "partial" if count["sparse_n"] or count["one_sided_n"] else "split"
    if count["sparse_n"]:
        return "unsplit"
    if count["one_sided_n"]:
        return "one_sided"
    return "not_observed"


def study(whole, groups):
    n = whole["n_pairs"]
    frozen = base.engine.index()
    source = frozen.studies[whole["id"]]
    require(tuple(p["pair"] for p in whole["pairs"]) == source.pairs)
    require({g["lineage"]: g["label"] for g in groups} == frozen.labels)
    require(all(whole[k] == v for k, v in base.engine.study_info(whole["id"]).items()))
    require(n == len(whole["pairs"]) and n in (10, 11) and len(groups) == 33)
    require(
        len({r["pair"] for r in whole["pairs"]}) == n
        and not any(r["pair"] == "M08" for r in whole["pairs"])
    )
    ledger = {}
    lineages = []
    for g in groups:
        k = g["lineage"]
        require(k != "all" and k not in ledger and len(g["pairs"]) == n)
        require(all(g[t] == whole[t] for t in ("project", "id", "case", "ref", "unmeasured")))
        rows = [detail(g, r, p) for r, p in zip(g["pairs"], whole["pairs"])]
        ledger[k] = rows
        c = counts(rows)
        lineages.append(
            dict(lineage=k, label=g["label"], status=status(c), **c, **contribution(rows, n))
        )
    individuals = donors(whole, ledger)
    c = counts([t for rows in ledger.values() for t in rows])
    means = contribution(individuals, n)
    # Check both orders of summation exactly, before any float conversion.
    require(means == contribution(lineages, 1))
    original = whole["summary"]
    require(n == original["n_pairs"] and original["complete"] == (0 if whole["unmeasured"] else n))
    require(numeric(means)["delta_pp"] == original["mean_delta_pp"])
    res = dict(
        status=status(c),
        lineage="all",
        label=whole["label"],
        **c,
        **means,
        s388_total_p=original["p"],
        s388_total_holm=original["holm"],
    )
    for side in SIDES:
        for tag in ("support_pct", "strict_support_pct"):
            field = side + "_" + tag
            v = observed_sum(p[field] for p in individuals)
            res["mean_" + field] = v / n if v is not None else None
    for key in TERMS:
        vals = [p["omit_" + key] for p in individuals if p["omit_" + key] is not None]
        stem = "omit_" + key[:-3]
        res[stem + "_min_pp"] = min(vals, default=None)
        res[stem + "_max_pp"] = max(vals, default=None)
        res[stem + "_n"] = len(vals)
    result = {
        k: whole[k]
        for k in (
            "id",
            "project",
            "site",
            "case",
            "ref",
            "n_pairs",
            "n_case",
            "n_ref",
            "excluded_pairs",
            "selection",
            "panel_size",
            "source_url",
            "unmeasured",
        )
    }
    result["summary"] = numeric(res)
    result["lineages"] = [numeric(v) for v in lineages]
    result["pairs"] = [numeric(v) for v in individuals]
    return result, ledger


def run(x, y, lineage="all", *, full=False):
    key = population(lineage)
    source = base.family(x, y)
    require(source["release"] == "S388" and len(source["studies"]) == 68)
    result = dict(
        release="S393",
        x=source["x"],
        y=source["y"],
        lineage=key,
        s388_total_holm_tests=source["holm_tests"],
        method=METHOD.copy(),
        studies=[],
    )
    for i in (51, 44):
        groups = [r for r in source["studies"] if r["id"] == i]
        require(len(groups) == 34 and groups[0]["lineage"] == "all")
        info, ledger = study(groups[0], groups[1:])
        if key != "all":
            info["selected_pairs"] = [numeric(v) for v in ledger[key]]
        if full and key == "all":
            info["details"] = [numeric(v) for rows in ledger.values() for v in rows]
        result["studies"].append(info)
    return result


def query(x, y, lineage="all"):
    return run(x, y, lineage)
