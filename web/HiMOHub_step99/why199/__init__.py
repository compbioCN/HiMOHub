"""Explain S144 source omission without changing S147's model scope or statistics."""

import re

if "." in __package__:
    from .. import ask147, exclude144
else:
    import ask147, exclude144

_SIDES = ("left", "right")
_PAIR = re.compile(r"^\s*([a-zA-Z0-9]{2,10})\s*/\s*([a-zA-Z0-9]{2,10})\s+(?=[a-zA-Z])")
_ID = re.compile(
    r"(?<![a-z0-9_])(?:GSE[0-9]{1,10}|sc_[0-9a-f]{20}|(?:(?:项目|project|cellxgene)\s*#?\s*|#)[0-9]{1,6})(?![a-z0-9_])",
    re.I,
)
_ASK = re.compile(
    r"为什么|为何|怎么|哪些|区别|原因|理由|差别|哪几个|\b(?:why|which|difference|explain)\b", re.I
)
_ACT = re.compile(
    r"排除|去掉|移除|去除|删除|保留|剔除|共同|共享|受检|合格|区别|差别|\b(?:exclud\w*|remov\w*|omit\w*|retain\w*|kept|eligible|tested|shared|difference)\b",
    re.I,
)
_TERMS = re.compile(
    r"为什么|为何|怎么|哪些|哪几个|有何|有什么|区别|差别|原因|理由|是|比较|就是|到底|那么|只有|只|仅|但|却|还|就|"
    r"明明|需要|会|显示|有|个|共同|共享|重复|重叠|研究|队列|来源|组|合格|受检|模型|项目|都|两病|疾病|"
    r"去掉|移除|去除|排除|剔除|删除|保留|被|检验|检测|测|做过|在|过|和|与|这个|这些|那些|这|它|该|那个|"
    r"基因|算|了|吗|呢|的|请|解释|一下|你|要|一|二|两|三|四|五|几个|多少|为|"
    r"\b(?:why|which|what|is|are|was|were|be|there|the|a|an|these|those|this|that|they|it|you|please|can|did|do|we|"
    r"only|show|both|diseases?|gene|sources?|groups?|studies|study|projects?|cohorts?|models?|overlapping|shared|"
    r"exclud(?:ed|e|ing)|remov(?:ed|e|ing)|omit(?:ted|ting)?|retained|kept|eligible|tested|in|for|one|two|three|four|five|"
    r"and|if|when|but|vs|versus|difference|between|explain|from|of|has|have|instead)\b|[\s\d?？。,，!！.、：:，/（）()]+",
    re.I,
)


def _reason(q):
    """Return '' or a single requested project/source. Unknown phrasing falls through."""
    if not isinstance(q, str) or not 0 < len(q) <= 240 or not _ASK.search(q):
        return None
    ids = _ID.findall(q)
    if len(ids) > 1:
        return None
    text = _ID.sub(" ", q)
    if not _ACT.search(text) and not re.fullmatch(
        r"\s*(?:为什么|为何|why)\s*[?？]?\s*", text, re.I
    ):
        return None
    if re.search(r"哪些|哪几个|\bwhich\b", text, re.I) and not re.search(
        r"排除|去掉|剔除|保留|移除|去除|删除|exclud|remov|omit|retained|kept", text, re.I
    ):
        return None
    if _TERMS.sub("", text):
        return None
    if not ids:
        return ""
    ident = ids[0]
    if ident.lower().startswith("sc_"):
        return ident.lower()
    if ident.upper().startswith("GSE"):
        return ident.upper()
    return "#" + re.search("[0-9]+$", ident)[0]


def request(question, history):
    """Replay only contiguous, recognized user edits. An explanation needs an active gene."""
    if not isinstance(question, str) or not 0 < len(question) <= 240:
        return None

    def edit(q):
        if _reason(q) is not None:
            return "reason"
        # A slash directly before the cell name interferes with S147 label boundaries.
        if (
            isinstance(q, str)
            and len(q) <= 240
            and _PAIR.match(q)
            and ask147.SHARE.search(q)
            and ask147.SOURCE.search(q)
        ):
            e = ask147._edit(_PAIR.sub(r"\1 and \2 ", q))
            if e and e[0].get("gene") and "left" in e[0]:
                return e
        return ask147._edit(q)

    focus = _reason(question)
    if _PAIR.match(question) and ask147.SHARE.search(question) and ask147.SOURCE.search(question):
        e = edit(question)
        if e and e != "reason" and e[0].get("gene") and "left" in e[0]:
            s = ask147._apply(None, e)
            return (s, None, None) if s else None
    if not history or (
        focus is None
        and not any(
            isinstance(t, dict)
            and isinstance(t.get("question"), str)
            and (_ASK.search(t["question"][:240]) or _PAIR.match(t["question"]))
            for t in history[-100:]
        )
    ):
        return None
    patch = edit(question)
    if not patch or (patch != "reason" and "left" in patch[0]):
        return None
    steps = [patch]
    for index in range(len(history) - 1, max(-1, len(history) - 101), -1):
        turn = history[index]
        if not isinstance(turn, dict):
            break
        patch = edit(turn.get("question"))
        if not patch:
            break
        steps.append(patch)
        if patch != "reason" and "left" in patch[0]:
            if "reason" not in steps and not _PAIR.match(turn["question"]):
                break
            state = None
            for update in reversed(steps):
                if update == "reason":
                    if not state or not state["gene"]:
                        return None
                else:
                    state = ask147._apply(state, update)
                    if not state:
                        return None
            return state, index + 1, focus
        if turn.get("reset"):
            break
    return None


def _match(r, focus):
    return focus in (r["source"], "#" + str(r["id"]), r["project"].split("/")[-1].upper())


def _groups(impact, focus, scope):
    by_source = {}
    for r in impact["rows"]:
        by_source.setdefault(r["source"], []).append(r)
    groups = []
    for source, rows in by_source.items():
        if focus:
            if not any(_match(r, focus) for r in rows):
                continue
        elif not rows[0]["excluded"]:
            continue
        models = []
        for side in _SIDES:
            options = [r for r in rows if r["side"] == side]
            if options:
                r = min(
                    options,
                    key=lambda r: (not r["tested"], not r["representative"], r["id"], r["key"]),
                )
                models.append(
                    dict(
                        disease=scope[side],
                        project=r["project"],
                        id=r["id"],
                        name=ask147._name(r),
                        site=r["site"],
                        key=r["key"],
                        tested=r["tested"],
                        url=r["model_url"],
                        origin=r["origin"],
                    )
                )
        names = list(dict.fromkeys(ask147._name(r) for r in rows))
        groups.append(
            dict(
                source=source,
                excluded=rows[0]["excluded"],
                projects=names,
                tested_in=[m["disease"] for m in models if m["tested"]],
                models=models,
            )
        )
    # A source tested in only one disease most often explains the discrepancy.
    groups.sort(key=lambda g: (abs(len(g["tested_in"]) - 1), g["source"]))
    return groups


def _reason_text(meta, scope, zh):
    groups = meta["groups"]
    gene = scope["gene"]
    if not groups:
        if meta.get("unmatched"):
            return (
                "所问项目或来源没有符合当前筛选的模型，未列入排除清单。"
                if zh
                else "No eligible model matches that project or source in this scope. It is not listed as excluded."
            )
        if meta["missing"]:
            return (
                "至少一病没有合格模型，无法判断是否共享来源。"
                if zh
                else "A disease lacks eligible models, so source overlap cannot be assessed."
            )
        return (
            "两病没有共同合格来源，未排除任何来源。"
            if zh
            else "No source has eligible models for both diseases. Nothing was excluded."
        )
    if not groups[0]["excluded"]:
        g = groups[0]
        label = ", ".join(g["projects"])
        dx = g["models"][0]["disease"]
        return (
            f"{label} 所属来源只在 {dx} 有合格模型，因此保留该来源。"
            if zh
            else f"The source for {label} has eligible models only for {dx}, so it was retained."
        )
    parts = [
        "先排除两病都有合格模型的来源，再看各病是否检验了该基因。"
        if zh
        else "Sources with eligible models in both diseases are excluded regardless of gene coverage."
    ]
    for g in groups[:3]:
        names = " / ".join(g["projects"][:3])
        tested = g["tested_in"]
        if zh:
            detail = (
                "两病均检验了"
                if len(tested) == 2
                else f"仅 {tested[0]} 检验了"
                if tested
                else "两病均未检验"
            )
            parts.append(f"{names} 所属来源中，{detail} {gene}。")
        else:
            desc = (
                "both diseases"
                if len(tested) == 2
                else f"{tested[0]} only"
                if tested
                else "neither disease"
            )
            parts.append(f"For {names}, {gene} was tested in {desc}.")
    if len(groups) > 3:
        parts.append(
            f"其余 {len(groups) - 3} 个来源见对比表。"
            if zh
            else f"See the table for {len(groups) - 3} more sources."
        )
    return ("" if zh else " ").join(parts)


def enhance(d, focus=None):
    info = d.get("overlap147") if isinstance(d, dict) else None
    if not info or not info.get("impact"):
        return d
    s = info["scope"]
    x = info["impact"]
    eligible, joint = x["shared"], x["tested_shared"]
    zh = d["scope"]["zh"]
    missing = any(x[k]["before"]["status"] == "no_model" for k in _SIDES)
    result = d["result"]
    meta = dict(
        kind="reason" if focus is not None else "summary",
        eligible_shared=eligible,
        tested_shared=joint,
        missing=missing,
        url=info["url"],
        focus=focus or "",
        groups=[],
    )
    if eligible or focus:
        meta["groups"] = _groups(exclude144.query(**s), focus, s)
        if not meta["groups"]:
            meta["focus"] = ""
            meta["unmatched"] = bool(focus)
    d["source199"] = meta
    topic = ask147._topic(s, zh) + " · "
    if focus is None:
        if eligible and not missing:
            gene = s["gene"]
            if zh:
                intro = f"两病共有 {eligible} 个合格来源，其中 {joint} 个在两病都检验了 {gene}。"
                old = f"去除 {eligible} 个共同来源组后"
                new = "排除这些共同合格来源后"
            else:
                intro = f"Both diseases had eligible models in {eligible} shared source{'s' if eligible != 1 else ''}. Of these, {joint} tested {gene} in both diseases. "
                old = (
                    f"After excluding {eligible} shared source group{'s' if eligible != 1 else ''}"
                )
                new = "After excluding all shared eligible sources"
            result["answer"] = topic + intro + result["answer"][len(topic) :].replace(old, new, 1)
            result["follow"] = "为什么排除这些来源？" if zh else "Why exclude these sources?"
        return d
    result["answer"] = topic + _reason_text(meta, s, zh)
    for group in meta["groups"][:2]:
        for m in group["models"]:
            rid = "O" + str(1 + len(d["records"]))
            label = m["name"] + " · " + m["disease"]
            status = (
                ("已检验" if m["tested"] else "未检验")
                if zh
                else ("Tested" if m["tested"] else "Not tested")
            )
            text = " · ".join(filter(None, (m["site"], s["gene"], status)))
            row = dict(id=rid, kind="Study model", title=label, finding=text, url=m["url"])
            d["records"].append(row)
            result["ids"].append(rid)
            result["evidence"].append(dict(id=rid, label=label, text=text, url=m["url"]))
    return d


def install(agent):
    if getattr(agent, "_why199", False):
        return agent
    previous = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if online or chart is not None:
            return previous(question, online, emit, history, chart)
        req = request(question, history)
        if req:
            scope, origin, focus = req
            return enhance(ask147.answer(question, history, scope, origin), focus)
        return enhance(previous(question, online, emit, history, chart))

    agent.run = run
    agent._why199 = True
    return agent
