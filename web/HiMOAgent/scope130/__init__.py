"""Keep a detection screen scoped to the same public project selection across follow-ups."""

import re
from guard89 import guard89
import free86
from labels124 import ZH

# Exact short filters only. A complete new question belongs to its normal handler.
ZH_FILTER = re.compile(
    r"(?:那|那么)?(?:请)?(?:只看|只要|只分析|仅看|仅限|限定为|限于|筛选|换成|改为|只保留|查看|看|只在|仅在)?"
    r"(?P<label>健康(?:对照(?:组)?|供者|志愿者|个体|人群|人|组)?|正常(?:对照)?组?|"
    r"(?:原始|研究|疾病|治疗|安慰剂|未治疗)?对照(?:组)?|配对(?:样本|供者|患者|个体)?|"
    r"(?:病例|病人|患者|处理|未处理|安慰剂|未治疗|治疗|病变|非病变|病灶|皮损|活动期|缓解期)(?:组)?|"
    r"(?:治疗|干预|用药)(?:之前|之后|前后|前|后)(?:组|样本|患者)?|"
    r"(?:显著|表达)?(?P<dir>上调|升高|下调|降低)|(?:有|达到)?显著(?:差异|性)?|差异表达)"
    r"(?:的|里|中)?(?:呢|吗)?"
)
EN_FILTER = re.compile(
    r"(?:(?:what about|how about|and|restrict to|limit to|show|only|just|in|among|for) )?(?:only )?(?:in |among |for )?(?:the )?"
    r"(?P<label>(?:healthy|untreated|treated|paired|matched|normal|control|patient|study|disease)(?: (?:controls?|donors?|participants?|people|volunteers?|samples?|subjects?|patients?|cases?|groups?))?|"
    r"(?:controls?|cases?|patients?|placebo)(?: group)?|(?:pre|post)[ -]?treatment(?: samples?)?|"
    r"(?:before|after|before and after) (?:therapy|treatment)|"
    r"(?P<dir>up[ -]?regulated|down[ -]?regulated|higher|lower|increased|decreased)(?: expression)?|(?:statistically )?significant(?: differences?)?)"
    r"(?: only)?",
    re.I,
)


def constraint(q):
    if not isinstance(q, str) or not q or len(q) > 100:
        return
    text = " ".join(free86.normalize(q).split()).strip(" ?!.。！？,，")
    m = ZH_FILTER.fullmatch(re.sub(r"\s+", "", text)) or EN_FILTER.fullmatch(text)
    if not m:
        return
    label = m["label"]
    if m["dir"]:
        return label, "higher" if m["dir"].casefold().startswith(
            ("up", "higher", "increased", "上调", "升高")
        ) else "lower"
    if re.search(r"显著|差异|significant", label, re.I):
        return label, "test"
    return label, "group"


def _prior(a, select, e, history):
    """Replay contiguous public questions only. A reset is a hard boundary, except a new seed itself."""
    edits = []
    for i in range(len(history) - 1, max(-1, len(history) - 101), -1):
        turn = history[i]
        if not isinstance(turn, dict):
            break
        text = turn.get("question")
        if not isinstance(text, str) or not text or len(text) > 300:
            break
        seed = select.parse(a, e, text)
        if seed:
            for edit in reversed(edits):
                seed.update(edit)
            return seed, i + 1
        if turn.get("reset"):
            break
        if constraint(text):
            continue
        if not free86.supported(text):
            break
        change = select.updated(a, e, text)
        if not change:
            break
        edits.append(change)
    return None, None


def _donor_question(a, scope, zh, direction):
    code, cell, g, site = (scope[k] for k in ("code", "cell", "gene", "site"))
    if not code or direction not in ("higher", "lower"):
        return
    dx = a.dx[code]
    if not any(
        m["category"] == "control"
        and m["level"] == "class"
        and m["label"] == cell
        and m["dx"] == dx["disease_id"]
        and (not site or m["site"].replace("_", " ") == site)
        for m in a.views71.models.values()
    ):
        return
    if zh:
        line = " ".join(x for x in (dx["disease"], site, ZH.get(cell, cell)) if x)
        verb = "上调" if direction == "higher" else "下调"
        q = f"与研究对照相比，{line}中的 {g} {verb}吗？"
    else:
        line = " ".join(x for x in (site, cell) if x)
        q = f"Is {g} {direction} in {line} in {dx['label']} versus study controls?"
    # A separate, explicitly activated donor question must match all original constraints.
    p = a.route(q)
    if (
        p["diseases"] == [code]
        and p["genes"] == [g]
        and p["populations"] == [cell]
        and [s.replace("_", " ") for s in p.tissues] == ([site] if site else [])
        and p.want_donor
        and p.controls
        and not p.healthy
    ):
        return q


def _answer(a, q, h, scope, origin, filter_info):
    d = guard89.prompt(q, h, "entity")
    zh = d["scope"]["zh"]
    label, kind = filter_info
    code, cell, g, site = (scope[k] for k in ("code", "cell", "gene", "site"))
    disease = (
        a.dx[code]["disease" if zh else "label"] if code else ("全图谱" if zh else "All projects")
    )
    caption = " · ".join(x for x in (g, disease, site, ZH.get(cell, cell) if zh else cell) if x)
    d["version"] = "HiMOAgent 130"
    d["scope"].update(genes=[g], populations=[cell], diseases=[code] if code else [])
    d["memory"].update(
        intent="detection_scope",
        topic=caption,
        reset=False,
        from_turn=origin,
        source_turns=[origin],
    )
    if kind == "group":
        answer = (
            f"当前检出率按项目合并全部研究分组，未按“{label}”筛选。"
            if zh
            else f"This detection comparison pools all study groups within each project. The “{label}” filter was not applied."
        )
    else:
        answer = (
            f"此处比较各细胞大类的检出率，未检验病例相对对照的表达变化。本轮未按“{label}”筛选。"
            if zh
            else f"This screen compares detection across cell classes. It has no case–control expression test, so the “{label}” filter was not applied."
        )
        follow = _donor_question(a, scope, zh, kind)
        if follow:
            d["result"]["follow"] = follow
    d["result"]["answer"] = caption + " · " + answer
    return d


def install(agent, select123, tissues81):
    if getattr(agent, "_scope130", False):
        return agent
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            not online
            and chart is None
            and history
            and isinstance(question, str)
            and len(question) <= 115
            and not select123.REQUEST.search(question)
        ):
            special = constraint(question)
            # Keep ordinary short conversations on the unmodified path.
            if special or (
                free86.supported(question)
                and (
                    len(history) > 20
                    or any(constraint(t.get("question")) for t in history if isinstance(t, dict))
                )
            ):
                change = None if special else select123.updated(agent, tissues81, question)
                if special or change:
                    scope, origin = _prior(agent, select123, tissues81, history)
                    if scope:
                        if special:
                            return _answer(agent, question, history, scope, origin, special)
                        return select123.report(
                            agent, tissues81, question, history, dict(scope, **change), origin
                        )
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._scope130 = True
    return agent
