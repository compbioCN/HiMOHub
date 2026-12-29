"""Scope RNA overlap to tested arms and keep project identity separate from participants."""

from pathlib import Path
from functools import wraps
import re
import overlap334 as graph
import subset307 as subset
from subset307 import src, mol, t3

D = Path(__file__).resolve().parent
rx = lambda x: re.compile(x, re.I).search
ADD = rx(
    r"加上|加回|纳入|一并|都算|同时看|合在一起|一起看|一起算|另加|\b(?:add|adding|include|including|combined|both|together)\b"
)
BOTH = rx(r"两(?:种|组|类|个)对照|不同对照|both (?:control|comparator|reference)")
OVERLAP = rx(
    r"独立(?:性|的?队列|的?项目|复现|研究)|几(?:个|项)来源|共[用享]|复用|重用|重叠|重复|同一批|\b(?:independent(?:ly)?|independence|shared|share|overlap\w*|reus\w+|same (?:controls|patients|samples|people)|distinct (?:studies|sources|cohorts))\b"
)
RECHECK = rx(
    r"下一步|如何复核|怎么复核|优先(?:复核|核对|复查|验证|看)|应该先看|\b(?:next step|check (?:first|next)|recheck|verify first|should I (?:check|verify|review|prioriti[sz]e)|what (?:should|can) I do next)\b"
)
NEG = rx(
    r"只看|仅看|只保留|不含|不包括|不要|不加|去掉|改成|改看|换成|\b(?:only|just|excluding|without|exclude|instead|remove|not|drop)\b"
)
OAWORD = re.compile(r"骨关节炎|(?<![a-zA-Z0-9])(?:OA|osteoarthritis)(?![a-zA-Z0-9])", re.I)
HEALTH = rx(r"健康|(?<![a-zA-Z])healthy(?![a-zA-Z])")


def scope(a, x):
    if (
        not isinstance(x, str)
        or not 0 < len(x) <= 150
        or subset.RESET(x)
        or subset.BLOCK(x)
        or subset.ACCESSION.search(x)
        or subset.FILTERS(x)
    ):
        return
    from research68 import blocked

    if blocked(x):
        return
    if not (OVERLAP(x) or RECHECK(x) or ADD(x)):
        return
    u = a.route(x)
    if (
        u["genes"]
        or u["accessions"]
        or u["programs"]
        or set(u["diseases"]) - {"OA"}
        or u["populations"]
    ):
        return
    if subset.NO(x) or re.search(r"[<>=≤≥%＜＞]", x):
        return
    plus = bool((ADD(x) and (HEALTH(x) or OAWORD.search(x))) or BOTH(x))
    if plus and NEG(x):
        return
    if not plus and (HEALTH(x) or OAWORD.search(x)):
        return
    if RECHECK(x):
        intent = "recheck"
    elif OVERLAP(x):
        intent = "reuse"
    elif plus:
        intent = "direction"
    else:
        return
    return dict(
        intent=intent,
        append="both"
        if plus and (BOTH(x) or (HEALTH(x) and OAWORD.search(x)))
        else ("healthy" if HEALTH(x) else "OA")
        if plus
        else None,
    )


def describe(rows, g, zh, intent):
    def t(c, e):
        return c if zh else e

    report = graph.audit(rows)
    n, m = report["comparisons"], report["sources"]
    edges = report["edges"]
    terms = []
    if intent in ("reuse", "recheck"):
        terms.append(
            t(
                f"{g} 的 {n} 组比较来自 {m} 个登记来源。",
                f"{g} has {n} comparison{'s' if n > 1 else ''} from {m} registered source{'s' if m > 1 else ''}.",
            )
        )
    for x in edges:
        name = x["label"]
        cnt = x["shared"]
        if not cnt:
            terms.append(
                t(
                    f"{name} 两个模型来自同一项目，纳入的供者编码无重叠（共 {x['union']} 人）。",
                    f"The two {name} models come from the same project with disjoint donor codes ({x['union']} donors in total).",
                )
            )
        elif x["unit"] == "measurements":
            arm = (
                "RA"
                if x["case"] and rows[x["left"]]["disease"] == "RA"
                else "病例"
                if x["case"]
                else "健康对照"
            )
            role = "RA" if arm == "RA" else "case" if x["case"] else "healthy control"
            terms.append(
                t(
                    f"{name} 两组比较共用 {cnt} 份{(' ' + arm + ' ') if arm == 'RA' else arm}测量，不能作为两次独立复现。",
                    f"{name} reuses {cnt} {role} measurements across two comparisons. These are not independent replications.",
                )
            )
        else:
            terms.append(
                t(
                    f"{name} 两个模型共用 {cnt} 位对照供者。",
                    f"Two models from {name} share {cnt} control donors.",
                )
            )
    if intent == "reuse" and m > 1:
        terms.append(
            t(
                "跨来源缺少统一的供者标识，无法确定独立队列数。",
                "Participant overlap across sources is unknown, so the number of independent cohorts is unresolved.",
            )
        )
    elif intent == "reuse" and not edges:
        terms.append(t("当前只有一组比较。", "Only one contrast is in scope."))
    if intent == "recheck":
        # Prefer known replication units, then balanced coverage. Do not rank on observed P.
        row = max(rows, key=lambda r: (r["test_unit"] == "donors", min(r["test_n1"], r["test_n2"])))
        a, b = row["test_n1"], row["test_n2"]
        unit = (
            t("位供者", "donors") if row["test_unit"] == "donors" else t("份测量", "measurements")
        )
        name = graph.label(row)
        msg = f"{name} ({row['case']} vs {row['ref']}, {a} vs {b} {unit}, {t3.effect(row)}, BH q = {t3.fmt(row['q'])})"
        terms.append(t(f"建议先复核 {msg}。", f"Check {msg} first."))
        if row["test_unit"] == "donors":
            terms.append(
                t(
                    "先看各供者对组间差异的贡献，再逐一排除供者检查方向。",
                    "Check individual donor contributions and whether the direction persists when each donor is omitted.",
                )
            )
        else:
            terms.append(
                t(
                    "先核对样本分组和重复取材，再看效应区间。",
                    "Verify group assignments and repeat sampling before interpreting the effect interval.",
                )
            )
        if len({r["control"] for r in rows}) > 1:
            terms.append(t("按对照类型分开复核。", "Review each control type separately."))
    return report, ("" if zh else " ").join(terms)


def add_context(txt, records, extra, s, version):
    info = extra["transcript300"]
    zh = s["zh"]
    intent = info.get("intent")
    by_gene = {}
    for i, r in enumerate(records):
        by_gene.setdefault(r["stats"]["gene"], []).append(i)
    checks = []
    for g, indices in by_gene.items():
        rows = [records[i]["stats"] for i in indices]
        report, msg = describe(rows, g, zh, intent)
        for e in report["edges"]:
            for k in ("left", "right"):
                e[k] = indices[e[k]]
        checks.append(dict(gene=g, **report))
        # The original summary already explains GSE55235 and GSE75890.
        if intent in ("reuse", "recheck") or (
            report["edges"] and any(x["unit"] == "donors" for x in report["edges"])
        ):
            if intent in ("reuse", "recheck") and g == next(iter(by_gene)):
                txt = txt.rsplit(" · ", 1)[0] + " · "
            txt += ("" if zh or txt.endswith(" ") else " ") + msg
    info["checks334"] = checks
    return txt.replace("该研究混合不同肠段", "GSE179285 混合不同肠段").replace(
        ".GSE55235", ". GSE55235"
    )


def install(agent):
    if getattr(agent, "_check334", False):
        return
    baseparse, baseroute, baseanswer = subset.parse, src.route, mol.answer

    @wraps(baseroute)
    def route(a, q, h):
        if (
            isinstance(q, str)
            and len(q) <= 320
            and OAWORD.search(q)
            and HEALTH(q)
            and mol.RNA(q)
            and not NEG(q)
            and not subset.BLOCK(q)
            and not subset.NO(q)
        ):
            from research68 import blocked

            if not blocked(q):
                s = baseroute(a, OAWORD.sub(" ", q), h)
                if s and s["diseases"] == ["RA"] and s["sites"] == ["Synovium"]:
                    s.update(control="both", ref="")
                    return s
        return baseroute(a, q, h)

    @wraps(baseparse)
    def parse(a, q):
        op = scope(a, q)
        if op:
            if op.get("append") == "both":
                op["ref"] = "both"
            return op
        return baseparse(a, q)

    @wraps(baseanswer)
    def answer(
        a, q, h, s, mode, version, online, emit, txt, records, follow="", nextstep="", extra=None
    ):
        if version in (300, 307) and extra and extra.get("transcript300") and records:
            txt = add_context(txt, records, extra, s, version)
        return baseanswer(
            a, q, h, s, mode, version, online, emit, txt, records, follow, nextstep, extra
        )

    base_state = subset.state

    @wraps(base_state)
    def state(a, q, h):
        s = base_state(a, q, h)
        if not s:
            return
        # "Add healthy" joins healthy with a prior OA contrast only. Repeating the
        # current control never silently brings the other one into the selection.
        ops = []
        for i in range(len(h), max(-1, len(h) - 25), -1):
            t = q if i == len(h) else h[i].get("question", "")
            step = parse(a, t)
            if not step or (i < len(h) and h[i].get("reset")):
                break
            ops.append(step)
        if any(op.get("append") for op in ops):
            base = route(a, t, h[:i])
            if not base:
                return
            prior = base["control"]
            for op in reversed(ops):
                if op.get("ref"):
                    prior = op["ref"]
                if op.get("append"):
                    add = op["append"]
                    if add in ("OA", "both") and base["diseases"] != ["RA"]:
                        return
                    prior = (
                        "both"
                        if base["diseases"] == ["RA"]
                        and (prior == "both" or {prior, add} == {"OA", "healthy"})
                        else add
                    )
                if op.get("revisit") and base["diseases"] == ["RA"]:
                    prior = "both"
            s["control"] = prior
        return s

    subset.state = state
    src.route = route
    subset.parse = parse
    mol.answer = answer
    agent._check334 = True


def build(out):
    s = (D.parents[1] / "HiMOHub_step321/public/agent65.js").read_text()
    key = "v.project.length>28?'CELLxGENE '+v.project.slice(0,8):v.project"
    anchor = "       const rows=data.records,scope=data.transcript300"
    assert s.count(key) == s.count(anchor) == 1
    s = s.replace(
        key,
        "v.project.length>28&&/^(HCA|CELLxGENE)\\//.test(v.study)?v.study.split('/')[0]+' '+v.project.slice(0,8):v.project",
    )
    (out / "agent65.js").write_text(s.replace(anchor, anchor + "\n" + (D / "table.js").read_text()))


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import check334\ncheck334.install(assistant65)\n" + at)
