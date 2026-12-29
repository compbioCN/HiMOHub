"""A short follow-up can filter the original overview's source representatives."""

import operator, re, math
from sources89 import sources89 as s
from scope85 import brief

# A closed vocabulary prevents thresholds from overriding new topics or populations.
metric = re.compile(
    r"(?<![a-z0-9])(?:(?:unadjusted|nominal|raw|adjusted|bh)\s+)?(?:p|q|fdr)(?![a-z0-9])(?:[ -]?values?|\s*值)?",
    re.I,
)
comparison = re.compile(r"(<=|>=|≤|≥|<|>)\s*(0?\.\d{1,8}|[01])(?=[^0-9.]|$)")
words = re.compile(
    r"\b(?:is|are|and|the|which|what|about|have|has|show|list|give|me|please|projects?|studies|sources?|cohorts?|datasets?|models?|higher|lower|upregulated|downregulated|pass|passed|at|with|how|many|significant|significance|before|after|correction|adjustment|multiple|testing|only|for|vs|versus)\b",
    re.I,
)
zhwords = re.compile(
    "如果|仅看|只看|请|分别|还有|各自|哪些|哪几个|项目|模型|研究|数据集|来源|几个|多少|个|组|队列|中|了|过|有|前后|通过|显著|校正|后|前|比较|对比|调整|达标|的|和|与|及|呢|吗|上调|升高|降低|下调|列出|值|原始|未校正|仅|再看|帮我|只有|给我|换成"
)
ops = {
    "<": operator.lt,
    "<=": operator.le,
    "≤": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
    "≥": operator.ge,
}
dual = re.compile(r"校正前后|调整前后|before and after (?:correction|adjustment)", re.I)


def parse(q):
    if (
        not q
        or len(q) > 100
        or re.search(r"未通过|没通过|没有|未达|不过|不显著|校正后.*原始|不支持|未显著", q)
    ):
        return
    tokens = metric.findall(q)
    both = bool(dual.search(q))
    sign = 1 if s.precision87.UP.search(q) else -1 if s.precision87.DOWN.search(q) else 0
    if sign and s.precision87.UP.search(q) and s.precision87.DOWN.search(q):
        return
    if not (tokens or both or sign and s.SOURCE.search(q)):
        return
    matches = comparison.findall(q)
    paired = (
        len(tokens) == 2
        and re.search(r"(?<![a-z])p(?![a-z])", tokens[0], re.I)
        and re.search(r"(?<![a-z])(?:q|fdr)(?![a-z])", tokens[1], re.I)
    )
    if paired and not matches and not re.search(r"(?<!un)adjusted p|校正后", q, re.I):
        both = True
    if len(matches) > 1 or (len(tokens) > 1 and not paired) or ((both or paired) and matches):
        return
    rest = metric.sub(" ", q)
    rest = comparison.sub(" ", rest)
    rest = zhwords.sub("", words.sub(" ", rest))
    if re.sub(r"[\s,，?？。!！:：]+", "", rest).rstrip("."):
        return
    op, x = matches[0] if matches else ("<", "0.05")
    if both:
        return ("both", op, x, sign)
    if not tokens:
        if matches or s.SUPPORT.search(q) or s.FAIL.search(q):
            return
        return ("effect", op, x, sign)
    adj = bool(re.search(r"(?<!un)adjusted|校正后|(?:bh|fdr|q)", tokens[0], re.I) or "校正后" in q)
    if adj and re.search(r"raw|unadjusted|未校正|原始", q, re.I):
        return
    mode = "q" if adj else "p"
    showall = (
        not matches
        and not sign
        and not s.SUPPORT.search(q)
        and bool(re.search(r"列出|[ -]values?|\blist\b", q, re.I))
    )
    return ("all" + mode if showall else mode, op, x, sign)


def annotate(data, groups):
    # Use the exact same representative estimate that the specific citation links to.
    models = {card["id"]: m for group in groups.values() for card, m in group}
    for ref in data["result"]["evidence"]:
        model = models.get(ref["id"])
        if not model or model.get("p") is None or not math.isfinite(model["p"]):
            continue
        text = ref["text"]
        raw = "P = " + format(model["p"], ".4g")
        q = model.get("q")
        if q is not None and math.isfinite(q):
            raw += ", BH q = " + format(q, ".4g")
        # Existing model templates differ in separators and rounding.
        pattern = r"(?<![a-zA-Z])(?:P\s*=?\s*[0-9.eE+-]+\s*[,·]\s*)?BH q\s*=?\s*[0-9.eE+-]+"
        if re.search(pattern, text):
            text = re.sub(pattern, raw, text, count=1)
        elif not re.search(r"(?<![a-zA-Z])P\s*(?:=|<|>|[0-9])", text):
            text = text.rstrip("。.") + " · " + raw
        ref["text"] = text
    return data


def install(agent):
    if getattr(agent, "_criteria94", False):
        return
    old_follow, old_render = s.follow, s.render

    def follow(a, text):
        parsed = parse(text)
        return parsed if parsed else old_follow(a, text)

    def render(a, d, p, groups, kind, q, index, h):
        if not isinstance(kind, tuple):
            resp = old_render(a, d, p, groups, kind, q, index, h)
            return annotate(resp, groups) if resp else resp
        # Reuse the established source uniqueness, memory and language rules.
        d = old_render(a, d, p, groups, "list", q, index, h)
        if not d:
            return
        zh = d["scope"]["zh"]
        t = lambda z, e: z if zh else e
        mode, op, cut, sign = kind
        bits = [
            p["genes"][0],
            t("健康对照", "Healthy controls") if p.healthy else t("研究参照", "Study references"),
        ]
        if sign:
            bits.append(t("正向", "Positive") if sign > 0 else t("负向", "Negative"))
        top = {"p": t("原始 P", "Raw P"), "q": "BH q", "allp": t("原始 P", "Raw P"), "allq": "BH q"}

        def label(r):
            key = r["project"]
            return (
                key.partition("/")[0] + " " if key.startswith(("HCA/", "CELLxGENE/")) else ""
            ) + brief(key)

        ids = []
        lines = []
        for dx, group in groups.items():
            title = a.dx[dx]["disease" if zh else "label"]
            n = len(group)
            if not group:
                lines.append(title + " · " + t("无匹配模型", "No matching model"))
                continue
            relevant = [(c, m) for c, m in group if not sign or sign * m["effect"] > 0]

            def selected(k):
                return [
                    (c, m)
                    for c, m in relevant
                    if m.get(k) is not None and math.isfinite(m[k]) and ops[op](m[k], float(cut))
                ]

            def names(rows):
                return ", ".join(dict.fromkeys(label(r) for _, r in rows))

            if mode == "both":
                raw, adj = selected("p"), selected("q")
                msg = t(
                    f"原始 P < 0.05 有 {len(raw)}/{n}，BH q < 0.05 有 {len(adj)}/{n}",
                    f"Raw P < 0.05 in {len(raw)}/{n}, BH q < 0.05 in {len(adj)}/{n}",
                )
                if adj:
                    msg += " (" + names(adj) + ")"
                chosen = raw + adj
            elif mode.startswith("all"):
                chosen = group
                msg = ", ".join(
                    label(r)
                    + " "
                    + (format(r[mode[-1]], ".4g") if r.get(mode[-1]) is not None else "NA")
                    for _, r in chosen
                )
            else:
                chosen = relevant if mode == "effect" else selected(mode)
                msg = f"{len(chosen)}/{n} " + t("组来源", "source groups")
                if chosen:
                    msg += " · " + names(chosen)
            ids.extend(c["id"] for c, _ in chosen)
            lines.append(title + " · " + msg)
        if mode in ("p", "q"):
            bits.append(top[mode] + " " + op + " " + cut)
        elif mode in top:
            bits.append(top[mode])
        bits.append(t("每组来源取一个代表模型", "One model per source group"))
        result = d["result"]
        result["evidence"] = [x for x in result["evidence"] if x["id"] in ids]
        result["ids"] = [x["id"] for x in result["evidence"]]
        stop = t("。", ". ")
        result["answer"] = stop.join([" · ".join(bits), *lines]) + stop.rstrip()
        return annotate(d, groups)

    s.follow = follow
    s.render = render
    agent._criteria94 = True
