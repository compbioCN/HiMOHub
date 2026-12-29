"""Apply an explicit P or BH q display criterion to fixed representative models."""

import math, operator, re
import drill106
import free86
import strata104
from rank104 import scope104

rx = lambda s: re.compile(s, re.I)
METRIC = rx(
    r"(?<![a-z0-9])(?P<modifier>未校正的?|原始|校正后(?:的)?|raw |nominal |unadjusted |adjusted |BH[ -]?(?:adjusted )?)?\s*(?P<key>p|q|fdr)(?![a-z0-9])(?:[ -]?values?|\s*值)?\s*(?:(?P<op><=|≤|<)\s*(?P<x>(?:\d{1,7}(?:\.\d{1,7})?|\.\d{1,7})(?:[eE][+-]?\d{1,2})?)(?![.\deE]))?"
)
FILL = rx(
    r"单看|改用|改为|改成|换成|只看|仅看|查看|用|看|按|筛选|有什么|哪些疾病|看看|显示|那|呢|的|请|算|再|比较|如果|结果|\b(?:show|just|please|only|what|how|about|by|use|instead|at|with|using|filter|for|and|and now|switch|to|now|threshold|the|cutoff|which|diseases)\b"
)


def extract(q):
    t = free86.normalize(q).strip(" ?？。!").rstrip(".")
    matches = list(METRIC.finditer(t))
    if len(matches) != 1:
        return
    m = matches[0]
    rest = (t[: m.start()] + " " + t[m.end() :]).strip(" ,，")
    modifier = (m["modifier"] or "").lower().strip()
    if m["key"].lower() != "p" and modifier in (
        "未校正",
        "未校正的",
        "原始",
        "raw",
        "nominal",
        "unadjusted",
    ):
        return
    measure = (
        "q" if m["key"].lower() != "p" or modifier.startswith(("校正", "bh", "adjusted")) else "p"
    )
    op = m["op"] or "<"
    threshold = float(m["x"] or "0.05")
    if not 1e-12 <= threshold <= 1 or re.search(r"[<>≤≥=]", rest):
        return
    if not modifier and not m["op"] and len(m[0].strip()) == 1 and FILL.sub("", rest).strip():
        return
    return rest, (measure, "≤" if op != "<" else "<", threshold)


def selections(g, crit):
    k, op, x = crit
    eligible = operator.lt if op == "<" else operator.le
    return [m for m in g if m[k] is not None and math.isfinite(m[k]) and eligible(m[k], x)]


def display(d, crit, sources=False):
    if not d.get("strata104") and not d.get("focus106"):
        return d
    zh = d["scope"]["zh"]
    tr = lambda en, cn: cn if zh else en
    k, op, x = crit
    label = (tr("Nominal P", "未校正 P") if k == "p" else "BH q") + f" {op} {x:.14g}"
    title = d["memory"]["topic"]
    result = d["result"]
    focus = "focus106" in d
    info = d["focus106" if focus else "strata104"]
    info["criterion108"] = dict(metric=k, op=op, value=x, label=label)
    high = info["direction"] == "higher"
    direction = tr("higher", "升高") if high else tr("lower", "降低")
    d["version"] = "HiMOAgent 108"
    if focus:
        keep = selections([r["model"] for r in d["records"]], crit)
        pos = sum(m["effect"] > 0 for m in keep)
        neg = sum(m["effect"] < 0 for m in keep)
        n = len(d["records"])
        result["answer"] = (
            title
            + " · "
            + label
            + tr(
                f" · {pos}/{n} higher and {neg}/{n} lower.",
                f" · {pos}/{n} 个来源升高、{neg}/{n} 个降低。",
            )
        )
        ids = {m["key"] for m in keep}
        result["ids"] = [r["id"] for r in d["records"] if r["model"]["key"] in ids]
        result["evidence"] = [r for r in result["evidence"] if r["id"] in result["ids"]]
        return d
    groups = [g for g in d["records"] if g["kind"] == "Disease evidence"]
    d["records"] = groups[:]
    picked = []
    conflicts = []
    links = []
    result["evidence"] = []
    for row in groups:
        g = row["summary"]
        name = g["disease" if zh else "label"]
        keep = selections(row["models"], crit)
        pos = sum(m["effect"] > 0 for m in keep)
        neg = sum(m["effect"] < 0 for m in keep)
        row["display108"] = dict(
            positive=pos,
            negative=neg,
            requested=pos if high else neg,
            opposite=neg if high else pos,
        )
        row["finding"] = label + tr(
            f" · {pos}/{g['sources']} higher and {neg}/{g['sources']} lower",
            f" · {pos}/{g['sources']} 升高，{neg}/{g['sources']} 降低",
        )
        if pos and neg:
            conflicts.append(name)
        if row["display108"]["requested"]:
            picked.append((row["id"], name, g["dx"]))
            for m in keep:
                if (1 if high else -1) * m["effect"] > 0:
                    links.append((name, m))
    n = len(groups)
    howmany = len(picked)
    join = "、" if zh else ", "
    names = join.join(t for _, t, _ in picked[:7]) + ("…" if len(picked) > 7 else "")
    bracket = tr(" (" + names + ")", "（" + names + "）") if names else ""
    line = tr(
        f"{howmany}/{n} tested diseases{bracket} had at least one source with {direction} expression.",
        f"受检的 {n} 种疾病中，{howmany} 种{bracket}至少有一个来源显示表达{direction}。",
    )
    if not picked:
        line = tr(
            f"No source in the {n} tested diseases showed {direction} expression at this cutoff.",
            f"受检的 {n} 种疾病中，没有来源同时达到该阈值且表达{direction}。",
        )
    if conflicts:
        line += tr(
            " Both directions passed in " + join.join(conflicts) + ".",
            join.join(conflicts) + "中，两个方向均有来源达到该阈值。",
        )
    info["selected108"] = [code for _, _, code in picked]
    result.update(answer=title + " · " + label + " · " + line, ids=[eid for eid, _, _ in picked])
    if sources:
        result["ids"] = []
        for i, (name, m) in enumerate(links):
            eid = "M" + str(i + 1)
            desc = f"{m['case']} − {m['ref']} · {m['tissue']} · log₂FC {m['effect']:+.3g} · P = {m['p']:.3g}, BH q = {m['q']:.3g}"
            tag = name + " · " + m["project"]
            d["records"].append(
                dict(kind="Source model", title=tag, finding=desc, id=eid, url=m["url"])
            )
            result["evidence"].append(dict(id=eid, label=tag, text=desc, url=m["url"]))
            result["ids"].append(eid)
    return d


def install(a):
    if getattr(a, "_threshold108", False):
        return
    parse0, update0, explain0, answer0 = (
        scope104.parse,
        drill106.update,
        drill106.explain,
        strata104.answer,
    )

    def parse(agent, q):
        if isinstance(q, str) and scope104.FRAME.search(q) and len(q) < 300:
            hit = extract(q)
            if hit:
                rest, crit = hit
                rest = rx(
                    r"\b(?:at|with|using|for|by|threshold|cutoff)\s*$|(?:按|且|只看|仅看)\s*$"
                ).sub("", rest)
                got = parse0(agent, rest)
                if got and not got.get("error"):
                    return dict(got, metric108=crit)
        return parse0(agent, q)

    def update(agent, q):
        hit = extract(q)
        if hit and not FILL.sub("", hit[0]).strip(" ,，。?？"):
            return dict(metric108=hit[1])
        if (
            len(q) <= 90
            and METRIC.search(q)
            and not FILL.sub("", METRIC.sub("", free86.normalize(q))).strip(
                " ,，。?？≤<>≥=.+-eE0123456789"
            )
        ):
            return dict(
                error=(
                    "请指定一个有效的 P 或 BH q 阈值，例如 P < 0.05。"
                    if re.search("[一-鿿]", q)
                    else "Specify one P or BH q cutoff, such as P < 0.05."
                )
            )
        return update0(agent, q)

    def answer(agent, q, h, p, i):
        if "metric108" not in p:
            return answer0(agent, q, h, p, i)
        clone = dict(p)
        crit = clone.pop("metric108")
        return display(answer0(agent, q, h, clone, i), crit)

    def explain(agent, q, h, p, i):
        if "metric108" not in p:
            return explain0(agent, q, h, p, i)
        clone = dict(p)
        crit = clone.pop("metric108")
        return display(explain0(agent, q, h, clone, i), crit, clone.get("sources106"))

    scope104.parse = parse
    drill106.update = update
    drill106.explain = explain
    strata104.answer = answer
    a._threshold108 = True
