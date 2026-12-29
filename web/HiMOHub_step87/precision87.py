"""Answer model-specific follow-ups by filtering the real returned model keys."""

import re
from urllib.parse import parse_qs, urlsplit
import clinical70, scope85, free86, scoped71
from context66 import RESET, _ordinal

rx = free86.rx
MISSING = rx(
    r"缺少|未检验|未测|没测|未检测|没有测|missing|not (?:tested|measured)|untested|lacks? evidence"
)
COUNT = rx(
    r"几个.*(?:队列|来源)|多少.*(?:队列|来源)|独立队列|independent (?:cohorts?|sources?)|how many (?:cohorts?|sources?)"
)
FAIL = rx(
    r"(?:未|没有|没|不)(?:达到|通过|显著|过关|经校正)|不显著|没过|not (?:significant|pass)|didn.t pass|failed|non[- ]?significant|did not survive"
)
UP = rx(r"上调|升高|增加|higher|positive|up[- ]?regulat|increas")
DOWN = rx(r"下调|降低|下降|减少|lower|negative|down[- ]?regulat|decreas")
RAW = rx(r"原始\s*P|未校正\s*P|\bP\s*值|(?:nominal|raw|unadjusted) p")
OPP = rx(r"方向相反|方向不一致|相反方向|opposite|discordant")
HITS = rx(r"支持|通过.*校正|显著|significant|pass(?:ed)? (?:BH|correction)|support")
RAW_QUESTION = rx(
    r"^(?:只看|那|换成)?原始\s*p(?:\s*值)?[?。 ]*$|^(?:(?:only|what about) )?(?:raw|unadjusted) p(?: values?)?[.? ]*$"
)


def plan(q):
    if (
        not q
        or len(q) > 120
        or RESET.search(q)
        or _ordinal(q) is not None
        or free86.blocked(q)
        or scope85.DANGER.search(q)
    ):
        return
    if re.search(
        r"相关|富集|空间|疾病诊断|个人|文献|论文|解释机制|design|literature|paper|correlat|enrich|antibod|spatial|protein|treat|therap|药物|剂量|配对|治疗|药效",
        q,
        re.I,
    ):
        return
    if MISSING.search(q):
        return "missing"
    if OPP.search(q):
        return "opposite"
    if FAIL.search(q):
        return "fail"
    if RAW.search(q):
        return "raw"
    if HITS.search(q):
        return "hit"
    if COUNT.search(q):
        return "count"


def inferred(data, views):
    chart = data.get("chart")
    if chart and chart.get("kind") == "gene":
        return chart
    if not data.get("view71"):
        return
    u = urlsplit(data["view71"]["url"])
    p = {k: x[-1] for k, x in parse_qs(u.query).items()}
    if u.path != "/gene" or p.get("view") != "donor" or not p.get("gene") or not p.get("cell84"):
        return
    v = dict(kind="gene", gene=p["gene"], level=p.get("scope70", "any"), cell84=p["cell84"])
    for k in ("ids", "has", "tech", "dx"):
        v[k] = p.get(k, "")
    for k in ("category", "site70", "pair70"):
        v[k] = p.get(k, "any")
    for k in ("reverse71", "exclude87"):
        if k in p:
            v[k] = p[k]
    try:
        return views.validate(v)
    except ValueError:
        return


def render(q, kind, v, d, views, overview=False):
    zh = bool(re.search("[一-鿿]", q))
    tr = lambda c, e: c if zh else e
    records = d["records"]
    if overview:
        records = [
            dict(x, stats=x["model"])
            for x in records
            if x["kind"] == "Donor model" and "model" in x
        ]
    elif not all(x["kind"] == "Donor model" and x.get("stats", {}).get("key") for x in records):
        return d
    rows = [x["stats"] for x in records]
    n = len(rows)
    if not n and overview:
        return d
    desc = (
        d["view71"]["label"]
        if not overview
        else " · ".join(d["scope"]["diseases"] + d["scope"]["genes"])
    )
    all_count = n
    if (not n or kind in ("count", "missing")) and not overview:
        catalog = scope85.subset(views, v, clinical70.catalog(dx=v["dx"]))
        if v.get("exclude87"):
            catalog = [r for r in catalog if not scope85.healthy(r)]
        all_count = len(catalog)

    def names(rr):
        ids = [scope85.brief(x["project"]) for x in rr]
        return ", ".join(dict.fromkeys(ids[:6])) + (" …" if len(ids) > 6 else "")

    selected = []
    if not n or kind == "missing":
        tested = {r["key"] for r in rows}
        miss = [r for r in catalog if r["key"] not in tested] if not overview else []
        if not all_count:
            txt = tr("无匹配的供者模型。", "No donor model matched these filters.")
        elif overview:
            txt = tr(
                f"{n} 个代表性模型有检验结果。", f"{n} representative models have test results."
            )
        else:
            src = len({r["source"] for r in catalog})
            txt = tr(
                f"{src} 组来源的 {all_count} 个模型中，{n} 个检验了该基因。",
                f"{n} of {all_count} eligible models tested this gene across {src} source group(s).",
            )
            if miss:
                txt += (
                    tr(f" {len(miss)} 个未检验，涉及 ", f" {len(miss)} not tested, from ")
                    + names(miss)
                    + tr("。", ".")
                )
        selected = records
    elif kind == "count":
        ns = len(set(r["source"] for r in rows))
        txt = tr(
            f"{n} 个已检验模型，来自 {len(set(r['project'] for r in rows))} 个项目、{ns} 组来源。来源分组不能证明供者完全独立。",
            f"{n} tested models from {len(set(r['project'] for r in rows))} projects in {ns} source groups. Donor independence across groups is not established.",
        )
        selected = records
    elif kind == "opposite":
        pos = [x for x in records if x["stats"]["effect"] > 0]
        neg = [x for x in records if x["stats"]["effect"] < 0]
        txt = tr(
            f"{len(pos)} 个正向、{len(neg)} 个负向。", f"{len(pos)} positive, {len(neg)} negative. "
        )
        if pos and neg:
            selected = pos if len(pos) < len(neg) else neg if len(neg) < len(pos) else pos + neg
            if len(pos) == len(neg):
                txt += tr("两个方向数量相同。", "Both directions occur equally often.")
            else:
                txt += (
                    tr("与多数方向相反的项目有 ", "Projects opposing the majority sign include ")
                    + names([r["stats"] for r in selected])
                    + tr("。", ".")
                )
        else:
            txt += tr("未观察到正负方向并存。", "No opposing signs.")
    else:
        field = "p" if kind == "raw" or RAW.search(q) else "q"
        rule = ("P" if field == "p" else "BH q") + (" ≥ 0.05" if kind == "fail" else " < 0.05")
        up = bool(UP.search(q))
        down = bool(DOWN.search(q))
        sign = 1 if up and not down else -1 if down and not up else 0
        for r in records:
            st = r["stats"]
            x = st.get(field)
            if sign and sign * st["effect"] <= 0:
                continue
            if x is not None and (x >= 0.05 if kind == "fail" else x < 0.05):
                selected.append(r)
        direction = tr("上调", "higher") if sign > 0 else tr("下调", "lower") if sign < 0 else ""
        count = len(selected)
        labels = " · ".join(filter(None, [rule, direction]))
        txt = tr(
            f"{count}/{n} 个模型符合条件（{labels}）。", f"{count}/{n} models matched ({labels}). "
        )
        if count:
            sel = [r["stats"] for r in selected]
            txt += (
                tr(
                    f"涉及 {len(set(x['source'] for x in sel))} 组来源，",
                    f"{len(set(x['source'] for x in sel))} source group(s), ",
                )
                + names(sel)
                + tr("。", ".")
            )
        if field == "p":
            other = sum(r["stats"]["q"] is not None and r["stats"]["q"] < 0.05 for r in selected)
            txt += tr(f"其中 {other} 个通过 BH 校正。", f" Of these, {other} passed BH correction.")
    if kind in ("fail", "hit", "opposite", "raw") and selected and len(selected) <= 4:
        txt += " " + " / ".join(
            scope85.brief(r["stats"]["project"])
            + f" · {r['stats']['tissue']} · log₂FC {r['stats']['effect']:+.3g} · BH q {scoped71.probability(r['stats']['q'])}"
            for r in selected
        )
    if overview:
        txt = tr("按每组来源的代表性比较，", "One representative contrast per source. ") + txt
    res = d["result"]
    res.update(
        answer=desc + " · " + txt,
        evidence=[
            dict(id=x["id"], label=x["title"], text=x["finding"], url=x["url"])
            for x in selected[:4]
        ],
        ids=[x["id"] for x in selected],
    )
    if overview:
        res["next"] = ""
    d["scope"]["zh"] = zh
    return d


def install(agent):
    old = agent.run
    # Let short requests for the denominator remain in the same free-chat topic.
    free86.ASK = rx(
        free86.ASK.pattern
        + r"|队列|未检验|没测|缺少|(?:没有|未)通过|原始\s*p|校正后|方向相反|缺失|untested|opposite|failed|lacks? evidence"
    )

    def run(question, online=False, emit=None, history=(), chart=None):
        q = free86.normalize(question)
        kind = plan(q)
        if not kind or not (history or chart and chart.get("kind") == "gene"):
            return old(question, online, emit, history, chart)
        if chart and chart.get("kind") != "gene":
            return old(question, online, emit, history, chart)
        p = agent.route(q)
        if (
            p["accessions"]
            or p["programs"]
            or p["diseases"]
            or p["populations"]
            or p.tissues
            or p.subtypes
            or p["genes"]
            or free86.reference(q)
        ):
            return old(question, online, emit, history, chart)
        normalized = "这些项目有哪些？" if p["zh"] else "Which projects are these?"
        if chart or free86.resolve(agent, normalized, history):
            d = old(normalized, online, emit, history, chart)
            v = inferred(d, agent.views71)
            if v:
                return render(q, kind, v, d, agent.views71)
        if not chart and not online and history:
            prev = history[-1]["question"]
            if not free86.RESET.search(prev) and len(prev) < 280:
                t = agent.route(prev)
                if (
                    len(t["diseases"]) == 1
                    and len(t["genes"]) == 1
                    and not t["accessions"]
                    and not t["programs"]
                    and not t.tissues
                    and not t["populations"]
                    and free86.reference(prev)
                ):
                    d = old(prev, False, None, (), None)
                    if any(r.get("model") and r["kind"] == "Donor model" for r in d["records"]):
                        d["memory"].update(
                            from_turn=len(history),
                            source_turns=[len(history)],
                            available=len(history),
                        )
                        return render(q, kind, None, d, agent.views71, True)
        return old(question, online, emit, history, chart)

    agent.run = run
