"""Keep one tissue assignment per disease when comparing against respective healthy arms."""

import re
from contextvars import ContextVar
from itertools import zip_longest
from collections import OrderedDict
import clinical70, agent70
from context66 import RESET, _ordinal
from evidence68 import TISSUES
from evidence65 import fmt, item
from immune69 import response, loc, title, detail, brief
from bulk69 import SIDES


def rx(s):
    return re.compile(s, re.I)


BOTH = rx(
    r"两种|两病|两个疾病|两者|这俩|二者|各自|上述疾病|这[些两].*病|both|the two|each (?:disease|condition)|their respective"
)
HEALTH = rx(r"健康|healthy")
MMP = rx(
    r"(?:黏|粘)膜类天疱疮|眼(?:部|型)?瘢痕性类天疱疮|ocular (?:cicatricial|mucous membrane) pemphigoid|cicatricial ocular pemphigoid"
)
AD_SKIN = rx(r"皮肤|皮疹|湿疹|皮炎|皮损|\b(?:skin|eczem\w*|dermatitis|cutaneous)\b")
AD_BRAIN = rx(r"阿尔茨海默|脑|认知|痴呆|alzheimer|dementia|brain|cogniti")
OTHER = rx(
    r"健康.*(?:不是|排除)|不要.*健康|排除.*健康|细胞比例|构成|拟时序|蛋白|空间|配对|治疗|血浆|相关性|共表达|哪些细胞|哪类细胞|分细胞|组成|应答|通路|program|protein|proportion|composition|treatment|therapy|response|paired|which (?:cell|population)|by (?:cell|population)|correlat|co.?express|spatial|exclud|except|not healthy|\bbulk\b|microarray"
)


def normalize(q):
    # Do not split a single anatomical phrase into parent and child tissues.
    q = re.sub(r"([结直回]肠)(?:[黏粘]膜|组织)", r"\1", q)
    q = MMP.sub(" MMP ", q)
    if AD_SKIN.search(q) and not AD_BRAIN.search(q):
        q = re.sub(r"(?<![a-zA-Z0-9])AD(?![a-zA-Z0-9])", "AtD", q)
    return q


def plan(a, q, h, route):
    # An isolated tissue change after an explicit dual healthy-control request.
    hscope = h[-1].get("scope", {}) if h else {}
    follow = bool(
        len(hscope.get("diseases", [])) == 2
        and len(hscope.get("genes", [])) == 1
        and HEALTH.search(h[-1].get("question", ""))
        and len(q) <= 55
        and re.search(
            "只看|改成|换成|限定|改看|呢[？? ]*$|what about|only |restrict to|how about", q, re.I
        )
    )
    if not (HEALTH.search(q) or follow) or OTHER.search(q) or _ordinal(q) is not None:
        return
    now = route(q)
    if (
        now["accessions"]
        or now["programs"]
        or now["populations"]
        or now["design"]
        or now["probes"]
        or now["spatial"]
        or now["methyl"]
        or now.treatment
        or now.unrecognized69
    ):
        return
    if now.assays and "sc/snRNA" not in now.assays:
        return
    keys = list(now["diseases"])
    if len(keys) == 1 or len(keys) > 2:
        return
    sites = {}
    gene = now["genes"]
    if follow and not keys and len(now.tissues) == 1:
        if not gene or gene == hscope["genes"]:
            valid = tuple((k, now.tissues[0]) for k in hscope["diseases"] if k in a.dx)
            if len(valid) == 2 and valid[0][0] != valid[1][0]:
                return valid, hscope["genes"][0]
    if not HEALTH.search(q):
        return
    if keys:
        if len(now.tissues) > 1:
            for m in list(SIDES.finditer(q))[:10]:
                sides = [route(q[: m.start()]), route(q[m.end() :])]
                if set(d for p in sides for d in p["diseases"]) == set(keys) and all(
                    len(p["diseases"]) == len(p.tissues) == 1 for p in sides
                ):
                    sites = {p["diseases"][0]: p.tissues[0] for p in sides}
                    break
            if not sites:
                return
        else:
            sites = {k: next(iter(now.tissues), "") for k in keys}
    else:
        if not BOTH.search(q) or RESET.search(q) or not h or len(now.tissues) > 1:
            return
        # Reparse the nearest disease questions rather than trusting response text.
        for row in reversed(h[-8:]):
            text = row.get("question", "")
            part = route(text)
            if (
                part["accessions"]
                or part["programs"]
                or part["spatial"]
                or part["methyl"]
                or part["design"]
                or part["populations"]
            ):
                return
            if not gene and part["genes"]:
                gene = part["genes"]
            if len(part["diseases"]) > 1:
                if sites or len(part["diseases"]) != 2:
                    return
                if len(part.tissues) > 1:
                    for m in list(SIDES.finditer(text))[:10]:
                        sides = [route(text[: m.start()]), route(text[m.end() :])]
                        if all(len(p["diseases"]) == len(p.tissues) == 1 for p in sides):
                            sites = {p["diseases"][0]: p.tissues[0] for p in sides}
                            break
                else:
                    sites = {k: next(iter(part.tissues), "") for k in part["diseases"]}
            elif part["diseases"]:
                if len(part.tissues) > 1:
                    return
                sites.setdefault(part["diseases"][0], next(iter(part.tissues), ""))
            if len(sites) == 2 or row.get("reset") or RESET.search(text):
                break
        if len(sites) != 2:
            return
        keys = list(reversed(sites))
        if now.tissues:
            sites = {k: now.tissues[0] for k in keys}
    if len(gene) != 1:
        return
    return tuple((k, sites[k]) for k in keys), gene[0]


def fetch(a, p):
    pairs, gene = p.pair79
    rows = clinical70.query(gene=gene)["rows"]
    groups = []
    for k, site in pairs:
        dx = a.dx[k]["disease_id"]
        candidates = [
            r
            for r in rows
            if r["dx"] == dx
            and r["level"] == "all"
            and re.search(r"\bhealthy\b", r["ref"], re.I)
            and (not site or site == r["site"] or re.search(TISSUES[site][1], r["tissue"], re.I))
        ]
        # Model identifiers are stable. Do not choose the lowest P value from a source.
        unique = OrderedDict()
        for r in sorted(candidates, key=lambda r: (r["site"], r["project"], r["key"])):
            unique.setdefault((r["source"] or r["project"], r["site"], r["key"]), r)
        groups.append(list(unique.values()))
    for pair in zip_longest(*groups):
        for (k, site), r in zip(pairs, pair):
            if not r:
                continue
            stats = {
                n: r[n]
                for n in (
                    "key",
                    "project",
                    "source",
                    "case",
                    "ref",
                    "tissue",
                    "site",
                    "n_case",
                    "n_ref",
                    "n_donors",
                    "paired",
                    "effect",
                    "p",
                    "q",
                    "lo",
                    "hi",
                )
            }
            stats.update(disease=k, gene=gene)
            name = " · ".join([title(p, a.dx[k]), loc(p, r["site"]), brief(r["project"])])
            finding = f"{gene} · {r['case']} vs {r['ref']} ({r['n_case']} vs {r['n_ref']}) · log₂FC {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P {fmt(r['p'])} · BH q {fmt(r['q'])}"
            yield item("Matched controls", name, finding, r["url"], stats=stats)


def summary(a, q, p, records):
    pairs, gene = p.pair79

    def t(c, e):
        return c if p["zh"] else e

    lines = []
    for k, site in pairs:
        label = title(p, a.dx[k]) + (" · " + loc(p, site) if site else "")
        rows = [r["stats"] for r in records if r["stats"]["disease"] == k]
        if not rows:
            lines.append(
                label
                + t(
                    "没有这个基因可用的健康对照供者模型。",
                    " has no healthy-control donor model for this gene.",
                )
            )
            continue
        pos = sum(r["effect"] > 0 for r in rows)
        neg = sum(r["effect"] < 0 for r in rows)
        high = sum(r["effect"] > 0 and r["q"] < 0.05 for r in rows)
        low = sum(r["effect"] < 0 and r["q"] < 0.05 for r in rows)
        if len(rows) == 1:
            r = rows[0]
            lines.append(
                label + f" · log₂FC {r['effect']:+.3g}, BH q = {fmt(r['q'])}" + t("。", ".")
            )
        else:
            lines.append(
                label
                + t(
                    f"中，{pos} 项较高、{neg} 项较低，分别有 {high} 项和 {low} 项通过 BH 校正。",
                    f" had {pos} higher and {neg} lower estimates, with {high} and {low} passing BH adjustment, respectively.",
                )
            )
    allrows = [r["stats"] for r in records]
    complete = len(set(r["disease"] for r in allrows)) == 2
    if complete:
        pos = all(r["effect"] > 0 for r in allrows)
        neg = all(r["effect"] < 0 for r in allrows)
        consistent = all(r["q"] < 0.05 for r in allrows)
        if not pos and not neg:
            lead = t(
                f"与各自健康对照相比，{gene} 的变化方向在供者模型间不一致。",
                f"{gene} did not change in a consistent direction across donor models with healthy controls.",
            )
        else:
            cn, en = ("升高", "higher") if pos else ("降低", "lower")
            lead = t(
                f"{gene} 在两种疾病中相对各自健康对照均{cn}，",
                f"{gene} estimates were {en} in both diseases versus their healthy controls, ",
            ) + (
                t("均未通过 BH 校正。", "but no model met BH q < 0.05.")
                if all(r["q"] >= 0.05 for r in allrows)
                else t("各模型均通过 BH 校正。", "and all models met BH q < 0.05.")
                if consistent
                else t("但并非所有模型都通过 BH 校正。", "but not all models met BH q < 0.05.")
            )
    else:
        lead = t(
            f"{gene} 的供者模型不足以同时判断两种疾病。",
            f"The available donor models cannot establish the direction for {gene} in both diseases.",
        )
    return response(
        q,
        [lead] + lines,
        [detail(r) for r in records],
        t(
            "打开各研究查看对照定义、供者数和置信区间。",
            "Open each study for control definitions, donor counts and confidence intervals.",
        ),
    )


def install(a):
    small = {}
    for key, dx in a.dx.items():
        if dx["entries"] <= 4:
            small[key] = tuple(r for r in a.cat["rows"] if dx["disease_id"] in r["codes"])

    def found(p):
        if len(p["diseases"]) != 1 or any(
            p[k]
            for k in (
                "genes",
                "accessions",
                "probes",
                "programs",
                "populations",
                "spatial",
                "methyl",
                "marker",
                "design",
            )
        ):
            return
        rows = small.get(p["diseases"][0])
        if not rows or p.tissues or p.want_donor or p.assays:
            return
        if not re.search(
            "cohort|datasets?|projects?|studies|accession|数据集|项目|队列|有哪些.*研究|数据来源",
            p.message69,
            re.I,
        ):
            return
        if re.search("眼|结膜|ocular|conjunctiv", p.message69, re.I):
            rows = [r for r in rows if re.search("conjunctiv|ocular", r["title"], re.I)]
        return rows

    route0, run0, extra0, result0 = a.route, a.run, a.extra, a.result
    active = ContextVar("matched79", default=None)

    def route(q):
        p = route0(normalize(q))
        ctx = active.get()
        if ctx and ctx[0] in q:
            p.pair79 = ctx[1]
            p["diseases"] = [k for k, s in p.pair79[0]]
            p["genes"] = [p.pair79[1]]
        return p

    def run(question, online=False, emit=None, history=(), chart=None):
        task = plan(a, question, history, route) if chart is None else None
        token = active.set((question, task) if task else None)
        try:
            return run0(question, online, emit, history, chart)
        finally:
            active.reset(token)

    def skip(fn):
        def collect(p, *args, **kwargs):
            if not getattr(p, "pair79", None) and not found(p):
                yield from fn(p, *args, **kwargs)

        return collect

    for name in ("study", "arrays", "atlas", "donors", "programs_for", "curated"):
        setattr(a, name, skip(getattr(a, name)))

    def extra(q, p):
        if getattr(p, "pair79", None):
            yield from fetch(a, p)
        elif found(p):
            for r in found(p):
                link = (
                    "/study?id=" + str(r["sc"])
                    if r["sc"] is not None
                    else "/assay?idx=" + str(r["idx"])
                )
                yield item(
                    "Study",
                    r["project"] + " · " + r["assay"],
                    r["title"],
                    link,
                    stats=dict(project=r["project"], assay=r["assay"], platform=r["platform"]),
                )
        else:
            yield from extra0(q, p)

    def result(q, p, info, rows):
        if getattr(p, "pair79", None):
            return summary(a, q, p, rows)
        if found(p) and rows:
            disease = title(p, a.dx[p["diseases"][0]])
            values = [
                r["title"]
                + (" · " + ", ".join(r["stats"]["platform"]) if r["stats"]["platform"] else "")
                for r in rows
            ]
            return response(q, [disease + " · " + " / ".join(values)], [detail(r) for r in rows])
        return result0(q, p, info, rows)

    a.route, a.run, a.extra, a.result = route, run, extra, result
