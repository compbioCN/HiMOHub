"""Ground composition questions in measured proportions at a declared reference mix."""

import re
from collections import Counter
from urllib.parse import urlencode
import answers81, tissue81, standard83

INTENT = re.compile(
    r"亚群(?:占比|比例|构成|组成)|细胞(?:占比|比例|构成|组成)|按.*亚群.*(?:加权|校正)|标准化(?:检出|差异|后)|标准化.*亚群|subtype (?:mix|composition|share|adjust|proportion|weight)|standardi[zs]ed detection|cell (?:type )?composition",
    re.I,
)
ADJUST = re.compile(
    r"加权|标准化|校正|解释差异|调整|adjust|standardi[sz]|weight|common (?:mix|subtype)|same mix|matching the mix|account for",
    re.I,
)


def pct(x):
    return answers81.fmt(x)


def sign(x):
    return (
        f"{x:+.2f}"
        if abs(x) >= 0.005
        else ("0.00" if x == 0 else ("<+0.01" if x > 0 else ">−0.01"))
    )


def reply(tissue, q, h, query, chart):
    zh = bool(re.search("[一-鿿]", q))

    def t(c, e):
        return c if zh else e

    data = standard83.resolve(tissue.e, query)
    pop, gene, sites = data["population"], data["gene"], data["sites"]
    url = tissue81.link(query) + "&subt83=1"
    records = []
    lead = []

    def label(k):
        return answers81.loc(dict(zh=zh), k)

    title = pop + " · " + ", ".join(sites)
    if query["filter"] != "all":
        title += " · " + answers81.LABELS[query["filter"]][0 if zh else 1]
    comp = data["comparison"]
    if ADJUST.search(q):
        title = gene + " · " + title
        tip = t(
            "以两地共同可测亚群的合并实测数为权重。结果是描述性比较。",
            "Weights use the pooled measured counts in shared subtypes. This is a descriptive comparison.",
        )
        if not comp:
            lead.append(
                t(
                    "请选择两个组织进行标准化比较。",
                    "Select two tissues to compare standardized detection.",
                )
            )
        elif comp["reason"]:
            lead.append(
                t(
                    "取材范围重叠，请选择互不包含的两个组织。",
                    "The tissue selections overlap. Choose two non-overlapping regions.",
                )
                if comp["reason"] == "overlap"
                else t(
                    "没有在两地都测量到该基因的亚群。", "No subtype was measured in both tissues."
                )
            )
        else:
            left, right = map(label, sites)
            raw, std = map(
                sign,
                [comp["first_minus_second"][k] for k in ("common_crude_pp", "standardized_pp")],
            )
            total = comp["common"]
            lead.append(
                t(
                    f"在 {total} 个共同可测亚群中，{left}减{right}的检出率差为 {raw} 个百分点。统一亚群构成后为 {std} 个百分点。",
                    f"Across {total} shared measured subtypes, detection in {left} minus {right} differed by {raw} percentage points. At a common subtype mix the difference was {std} points.",
                )
            )
            for site, st in comp["summary"].items():
                obs = pct(st["common_crude_pct"])
                adj = pct(st["standardized_pct"])
                frac = pct(st["common_measured_fraction_pct"])
                info = f"{st['common_measured']:,}/{st['measured']:,} ({frac})"
                finding = t(
                    f"覆盖 {info}。观察值 {obs}，标准化 {adj}。",
                    f"Coverage {info}. Observed {obs}, standardized {adj}.",
                )
                records.append(
                    dict(
                        title=label(site),
                        finding=finding,
                        kind="Shared subtype detection",
                        url=url,
                        stats=dict(
                            gene=gene,
                            population=pop,
                            tissue=site,
                            filter=query["filter"],
                            common=total,
                            **st,
                        ),
                    )
                )
            if comp["weak_support_count"]:
                low = pct(comp["weak_support_weight_pct"])
                lead.append(
                    t(
                        f"至少一侧实测不足 20 条的亚群占权重 {low}。",
                        f"Subtypes with fewer than 20 measurements on either side account for {low} of the weight.",
                    )
                )
                v = comp["first_minus_second"]["sensitivity_min20_pp"]
                if v is not None:
                    lead.append(
                        t(
                            f"仅保留两侧均至少 20 条的亚群后为 {sign(v)} 个百分点。",
                            f"Restricting to at least 20 per tissue gives {sign(v)} points.",
                        )
                    )
    else:
        tip = t(
            "分母为该组织所选细胞大类的全部表达谱，包括没有测量当前基因的记录。",
            "Shares use all selected profiles in the cell class, including those without a gene measurement.",
        )
        for site, r in data["regions"].items():
            n = r["summary"]["profiles"]
            if not n:
                lead.append(label(site) + t("没有对应表达谱。", " has no matching profiles."))
                continue
            rows = sorted(r["subtypes"].items(), key=lambda pair: (-pair[1]["profiles"], pair[0]))
            lead.append(
                label(site)
                + t("占比最高的是 ", " was led by ")
                + rows[0][0]
                + " ("
                + pct(100 * rows[0][1]["profiles"] / n)
                + ")."
            )
            for k, a in rows[:2]:
                frac = 100 * a["profiles"] / n
                link = tissue81.link(
                    tissue81.selection(gene, k, [site], "subtype", query["filter"])
                )
                records.append(
                    dict(
                        kind="Subtype composition",
                        title=label(site) + " · " + k,
                        url=link,
                        finding=f"{a['profiles']:,}/{n:,} ({pct(frac)})",
                        stats=dict(
                            tissue=site,
                            population=pop,
                            subtype=k,
                            filter=query["filter"],
                            profiles=a["profiles"],
                            denominator=n,
                            share_pct=frac,
                        ),
                    )
                )
    out = tissue.emit(
        q, h, gene, pop, title + " · " + " ".join(lead), tip, records, title, url, chart
    )
    out["version"] = "HiMOAgent 83"
    return out


def install(agent, tissue):
    current, free = tissue.current, tissue.free

    def eligible(q):
        return (
            INTENT.search(q)
            and not any(
                p.search(q)
                for p in (
                    answers81.EXCLUDE,
                    answers81.HEALTH,
                    answers81.DONOR,
                    answers81.CLINIC,
                    answers81.UNSUPPORTED,
                )
            )
            and not answers81.blocked(q)
        )

    def active(q, h, chart):
        if eligible(q) and chart.get("level") == "lineage":
            if set(chart) != tissue81.FIELDS | {"kind"}:
                raise ValueError
            query = {k: chart[k] for k in tissue81.FIELDS}
            g, ss, k, ll, _ = tissue81.parse(query)
            parsed = answers81.spec(agent, q)
            if parsed:
                gene, pop, level, sites = parsed
                if (
                    (not gene or gene == g)
                    and (not pop or pop == k)
                    and (not sites or set(sites) == set(ss))
                ):
                    return reply(tissue, q, h, query, chart)
        return current(q, h, chart)

    def standalone(q, h):
        if eligible(q):
            spec = answers81.spec(agent, q)
            if spec:
                g, k, ll, ss = spec
                if (
                    g
                    and g in tissue.e.b.sc._GENEMAP
                    and k in tissue.e.b.C["lineages"]
                    and ll == "lineage"
                    and 1 <= len(ss) <= 4
                ):
                    flags = {answers81.choose(q, s) for s in ss}
                    if len(flags) == 1:
                        return reply(
                            tissue, q, h, tissue81.selection(g, k, ss, ll, flags.pop()), None
                        )
        return free(q, h)

    tissue.current, tissue.free = active, standalone
