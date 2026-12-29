"""Use the release's donor decomposition. All contributions use all pairs."""

from urllib.parse import urlencode
import math, re
import ask391, split393
from .scope import base


def ranges(study, selected, strict):
    # The average remains a contribution per original donor, with denominator
    # n-1 after omission. No remaining observations means unavailable, not 0.
    rows = study["selected_pairs"] if selected else study["pairs"]
    n = study["n_pairs"]
    if len(rows) != n or n < 2:
        raise ValueError("Invalid donor table.")
    out = {}
    for name in ("delta", "composition", "within", "sparse", "one_sided"):
        field = ("strict_" if strict and name not in ("delta", "one_sided") else "") + name + "_pp"

        def missing(j):
            if not selected:
                return rows[j]["omit_" + field]
            observed = [r[field] for i, r in enumerate(rows) if i != j and r[field] is not None]
            return math.fsum(observed) / (n - 1) if observed else None

        a = [missing(i) for i in range(n)]
        values = [x for x in a if x is not None]
        out[name] = dict(
            n=len(values), min_pp=min(values, default=None), max_pp=max(values, default=None)
        )
    return out


def current(r, strict):
    prefix = "strict_" if strict else ""
    keys = [
        "supported_n",
        "supported_donors",
        "sparse_n",
        "composition_pp",
        "within_pp",
        "sparse_pp",
    ]
    d = {k: r[prefix + k] for k in keys}
    for k in ["delta_pp", "one_sided_pp", "one_sided_n", "not_observed_n", "unmeasured_n"]:
        d[k] = r[k]
    d["status"] = split393.engine.status(d)
    return d


def fmt(v):
    if v is None:
        return "—"
    if v == 0:
        return "0"
    if abs(v) < 0.001:
        return f"{v:+.2g}"
    return f"{v:+.3f}".rstrip("0").rstrip(".")


def explain(t, s, study, r, part, omissions):
    total = part["delta_pp"]
    n = study["n_pairs"]
    if study["unmeasured"]:
        text = t("面板未测量 ", "Panel missing ") + ", ".join(study["unmeasured"])
        return text, text
    if total is None:
        text = t("配对组织未观察到该细胞群", "No cells of this type in the paired tissue")
        return text, text
    main = part["supported_donors"]
    # Never round a tiny signed contribution to a false zero.
    delta = (
        t("总差 ", "Overall change ")
        if s.lineage == "all"
        else t("对总体贡献 ", "Contribution to total ")
    )
    label = delta + fmt(total)
    tags = {
        "composition": t("组成 ", "composition "),
        "within": t("谱系内 ", "within-lineage "),
        "sparse": t("稀疏 ", "sparse "),
        "one_sided": t("单侧 ", "one-sided "),
    }
    comps = [name + fmt(part[k + "_pp"]) for k, name in tags.items() if part[k + "_pp"] is not None]
    if s.lineage == "all":
        support = t(
            f"{part['supported_n']} 个供者与谱系组合可拆分，涉及 {main}/{n} 位供者",
            f"{part['supported_n']} eligible donor–lineage observations from {main}/{n} donors",
        )
        short = t(f"{n} 对", f"{n} pairs")
    else:
        support = t(f"{main}/{n} 对可拆分", f"{main}/{n} pairs eligible to split")
        short = support
        support += t(
            f"，{part['sparse_n']} 对稀疏，{part['one_sided_n']} 对单侧，{part['not_observed_n']} 对未见该群",
            f", {part['sparse_n']} sparse, {part['one_sided_n']} one-sided, {part['not_observed_n']} absent",
        )
    detail = label + " · " + " · ".join(comps) + t("（百分点）。", " (pp). ") + support
    if s.mode == "adjust":
        p = study["summary"]["s388_total_p"]
        adjusted = study["summary"]["s388_total_holm"]
        val = (
            t("总体检验未提供", "Overall test unavailable")
            if adjusted is None
            else t("仅总体 ", "Overall only ") + f"P {p:.3g} · Holm P {adjusted:.3g}"
        )
        return val, detail + " · " + val
    if s.mode == "leave":

        def bounds(name):
            span = omissions[name]
            if not span["n"]:
                return t("不可估计", "not estimable")
            text = fmt(span["min_pp"]) + t(" 至 ", " to ") + fmt(span["max_pp"])
            if span["n"] < n:
                text += t(f"（{span['n']}/{n} 次可估计）", f" ({span['n']}/{n} estimable)")
            return text

        comp = [delta + bounds("delta")]
        if main:
            for k in ("composition", "within"):
                comp.append(tags[k] + bounds(k))
        else:
            comp.append(t("无可拆分配对", "no pairs eligible to split"))
        value = " · ".join(comp)
        return value, detail + t("。逐对剔除后，", ". Omitting one pair at a time, ") + value
    return label + " · " + " · ".join(comps) + " (" + short + ")", detail


def interpretation(t, records):
    z = [r["stats"]["active"] for r in records]
    if not all(r["supported_donors"] for r in z):
        return ""
    if all(r["within_pp"] and r["composition_pp"] for r in z):
        if all(abs(r["within_pp"]) > abs(r["composition_pp"]) for r in z):
            return t(
                "两队列可拆分的部分中，谱系内检出率变化的贡献都大于细胞组成变化的贡献（按绝对值）。",
                "In both studies, the within-lineage term exceeded the composition term in magnitude among eligible observations. ",
            )
        if all(abs(r["within_pp"]) < abs(r["composition_pp"]) for r in z):
            return t(
                "两队列可拆分的部分中，细胞组成变化的贡献都大于谱系内检出率变化的贡献（按绝对值）。",
                "In both studies, the composition term exceeded the within-lineage term in magnitude among eligible observations. ",
            )
        return t(
            "两队列中，细胞组成和谱系内检出率变化均有贡献。",
            "Both composition and within-lineage rates contributed in both studies. ",
        )
    return ""


def answer(a, q, h, s, online, emit):
    if not s.split:
        return ask391.answer(a, q, h, s, online, emit)
    import molecule292

    zh = bool(re.search("[一-鿿]", q))
    t = lambda cn, en: cn if zh else en
    d = split393.query(s.x, s.y, s.lineage)
    x, y = d["x"], d["y"]
    overall = s.lineage == "all"
    title = t(base.ZH[s.lineage], "All lineages" if overall else base.index().labels[s.lineage])
    fields = dict(x=x, y=y)
    params = urlencode(fields)
    root = "/api/split393/"
    cutoff = "strict" if s.strict else "main"
    linked = urlencode(dict(**fields, lineage=s.lineage, split398=cutoff))
    summary = root + "summary.tsv?" + params
    pairs = root + "pairs.tsv?" + params
    details = root + "details.tsv?" + urlencode(dict(**fields, lineage=s.lineage))
    ctx = dict(
        genes=[x, y],
        diseases=["CD"],
        sites=["Ileum"],
        origin=s.origin,
        accessions=[z["project"] for z in d["studies"]],
        zh=zh,
    )
    parts = []
    records = []
    for z in d["studies"]:
        project = z["project"]
        row = (
            z["summary"] if overall else next(r for r in z["lineages"] if r["lineage"] == s.lineage)
        )
        part = current(row, s.strict)
        omissions = ranges(z, not overall, s.strict)
        brief, line = explain(t, s, z, row, part, omissions)
        side = (
            t("炎症区减邻近区", "Inflamed − adjacent")
            if z["id"] == 51
            else t("受累区减未受累区", "Involved − uninvolved")
        )
        parts.append(project + " " + brief)
        stats = {
            k: z[k]
            for k in (
                "project",
                "site",
                "case",
                "ref",
                "source_url",
                "selection",
                "excluded_pairs",
                "unmeasured",
                "n_pairs",
                "panel_size",
            )
        }
        stats.update(row)
        stats.update(
            x=x,
            y=y,
            study_id=z["id"],
            strict=s.strict,
            active=part,
            omissions=omissions,
            study_total_pp=z["summary"]["delta_pp"],
            total_p=z["summary"]["s388_total_p"],
            total_holm=z["summary"]["s388_total_holm"],
            audit=details if not overall else pairs,
        )
        path = f"/study?id={z['id']}&tab=genes#codetect388?" + linked
        records.append(
            dict(
                kind="Ileal co-detection contributions",
                url=path,
                title=project + " · " + side,
                finding=line,
                stats=stats,
            )
        )
    label = x + " + " + y + " · " + title
    threshold = (
        t(
            "严格门槛，每侧 ≥40 个细胞及 20,000 个映射计数",
            "Strict, ≥40 cells and 20,000 mapped counts per side",
        )
        if s.strict
        else t(
            "主分析，每侧 ≥20 个细胞及 10,000 个映射计数",
            "Main, ≥20 cells and 10,000 mapped counts per side",
        )
    )
    lead = interpretation(t, records)
    if s.mode == "leave":
        lead = t(
            "每次剔除同一供者的一对区域，以其余全部供者为分母。",
            "Each omission removes a donor pair. Averages use all remaining donors. ",
        )
    if s.mode == "adjust":
        lead = t(
            "分解项只作描述。检验针对全部细胞的双阳性率差异。",
            "Components are descriptive. Tests apply to the overall co-detection difference across all cells. ",
        )
    measure = (
        t("总体双阳性率变化，百分点", "Overall co-detection change, pp")
        if overall
        else t(
            "对总体双阳性率变化的贡献，百分点", "Contribution to overall co-detection change, pp"
        )
    )
    if s.mode == "adjust":
        measure = t("全部细胞检验", "Overall test")
    message = (
        lead
        + label
        + t("（", " (")
        + threshold
        + " · "
        + measure
        + t("）。", "). ")
        + t("。", ". ").join(parts)
        + t("。", ".")
    )
    if s.mode == "leave":
        follow = t("回到总体分解呢？", "Back to the overall decomposition?")
    elif s.strict:
        follow = t("去掉一对会怎样？", "What if we omit one donor pair?")
    else:
        follow = t("门槛严格一点呢？", "What if we use a stricter threshold?")
    info = dict(
        x=x,
        y=y,
        lineage=s.lineage,
        label=title,
        mode=s.mode,
        strict=s.strict,
        cutoff=cutoff,
        unit="percentage points of overall co-detection",
        holm_tests=d["s388_total_holm_tests"],
        method=d["method"],
        pairs=pairs,
        summary=summary,
        details=details,
    )
    out = molecule292.answer(
        a,
        q,
        h,
        ctx,
        "paired co-detection contributions",
        398,
        False,
        emit,
        message,
        records,
        follow=follow,
        extra={"split398": info},
    )
    if online:
        from research68 import search

        out["literature"] = search(
            "Crohn ileum single cell RNA " + x + " " + y + " cell composition", 5
        )
        for i, r in enumerate(out["literature"]["items"], 1):
            r["id"] = "W" + str(i)
    return out
