"""Describe finite matrix values without assigning a statistic to an untestable feature."""

from collections import defaultdict
from urllib.parse import urlencode
import math

import array59
import cached46
import rnaeffects300 as db
import molecule292 as mol


def _summary(row):
    if row["kind"] != "array" or row.get("paired"):
        return
    key = row["key"]
    if key not in array59.ARRAYS:
        return
    design = cached46.svc.INDEX[key]
    genes = array59.genes(key)[0]
    matches = [i for i, g in enumerate(genes) if g.upper() == row["gene"]]
    if len(matches) != 1:
        return
    x = array59.aggregate(key)[0][matches[0]]
    groups = design["fields"][row["field"]]
    used = set()
    measured = []
    raw = []
    for k, arm in enumerate([row["case"], row["ref"]], 1):
        bins = defaultdict(list)
        ids = groups[arm]
        if len(ids) != len(set(ids)):
            return
        for j in ids:
            code = design["donors"][j - 1] if row["collapsed"] else j
            if not code or code in used:
                return
            v = float(x[j - 1])
            if math.isfinite(v):
                bins[code].append(v)
                raw.append(v)
        if sum(map(len, bins.values())) != row["n" + str(k)]:
            return
        used.update(bins)
        measured.append([math.fsum(v) / len(v) for v in bins.values()])
    counts = [len(g) for g in measured]
    constant = min(counts) > 0 and all(max(g) == min(g) for g in measured)
    return dict(
        observed_n1=counts[0],
        observed_n2=counts[1],
        constant=constant,
        raw_constant=bool(raw) and min(raw) == max(raw),
        constant_values=[g[0] for g in measured] if constant else None,
    )


def reply(a, q, h, s, emit):
    if (
        len(s["genes"]) != 1
        or len(s["only"]) != 1
        or s["invalid"]
        or s["exclude"]
        or s["kind"] not in ("", "array")
        or s["control"] == "both"
    ):
        return
    gene = s["genes"][0]
    dx, site = s["diseases"][0], s["sites"][0]
    matches = [
        v for v in db.lookup(gene, dx, site, s["control"])["rows"] if v["project"] == s["only"][0]
    ]
    if len(matches) != 1:
        return
    (row,) = matches
    if (
        row["status"] != "measured"
        or row["effect_status"] != "untestable"
        or (s["donors"] and row["test_unit"] != "donors")
    ):
        return
    stats = _summary(row)
    if not stats:
        return
    zh = s["zh"]

    def t(c, e):
        return c if zh else e

    project = row["project"]
    label = a.dx[dx]["disease" if zh else "label"]
    title = " · ".join([project, label, mol.SITE_ZH.get(site, site) if zh else site, gene])
    n, m = row["n1"], row["n2"]
    u, v = stats["observed_n1"], stats["observed_n2"]
    scope = f"{row['case']} vs {row['ref']}"
    text = t(f"{scope} 有 {n} 和 {m} 份测量值", f"{scope} had {n} and {m} measurements")
    if row["collapsed"]:
        text += t(f"，分别来自 {u} 和 {v} 位供者", f" from {u} and {v} donors, respectively")
    text += t("。", ". ")
    if stats["constant"]:
        x, y = stats["constant_values"]
        if stats["raw_constant"]:
            text += t(
                f"两组的测量值均为 {x:.6g}。",
                f"Both groups had the same measured value of {x:.6g}. ",
            )
        elif row["collapsed"]:
            text += t(
                f"两组的供者均值分别恒为 {x:.6g} 和 {y:.6g}。",
                f"Within-donor means were constant at {x:.6g} and {y:.6g}, respectively. ",
            )
        else:
            text += t(
                f"两组的观测值分别恒为 {x:.6g} 和 {y:.6g}。",
                f"Values were constant at {x:.6g} and {y:.6g}, respectively. ",
            )
        text += t(
            "组内方差为零，无法检验组间差异。",
            "The within-group variances are zero, so no test of the difference is available.",
        )
    elif min(u, v) < 3:
        text += t(
            "至少一组有效观测不足 3 个，无法检验。",
            "At least one group had fewer than three measured units. No test is available.",
        )
    else:
        text += t(
            "现有比较没有可用检验值。", "The gene was measured, but no test result is available."
        )
    url = "/assay?" + urlencode(
        dict(
            idx=row["idx"],
            key=row["key"],
            selected=row["key"],
            mode="expression",
            field=row["field"],
            gene=gene,
        )
    )
    record = dict(
        title=project + " · " + gene,
        kind="Microarray",
        url=url,
        finding=text,
        stats=dict(row, comparison_url=row["url"], url=url, **stats),
    )
    ctx = dict(s, accessions=[project])
    return mol.answer(
        a, q, h, ctx, "measurement coverage", 341, False, emit, title + " · " + text, [record]
    )
