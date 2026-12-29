"""Bilingual local questions about source overlap and paired source omission.

A new analysis needs two named diseases and an explicit *research source*
overlap question. Short refinements use only contiguous, recognized user
questions. Results are always recomputed from the public aggregate indices.
"""

from functools import lru_cache
from urllib.parse import urlencode
import re

import free86
import labels124
import sources141
import exclude144
from guard89 import guard89
from rank104 import scope104


def rx(s):
    return re.compile(s, re.I)


def asciiword(s):
    return r"(?<![A-Za-z0-9_])(?:" + s + r")(?![A-Za-z0-9_])"


# A topic requires both a study-level noun and an overlap term. This prevents
# confusion with shared genes, common expression patterns or biological origin.
SHARE = rx(
    r"共享|共同|共用|重叠|共有|交集|重复|相同|同一|"
    + asciiword(
        r"share[ds]?|sharing|overlaps?|overlapping|common|same|intersect(?:ion)?|duplicate[ds]?"
    )
)
SOURCE = rx(
    r"研究来源|数据来源|来源组?|队列|研究项目|研究数据集|项目|研究|"
    + asciiword(r"sources?|cohorts?|studies|study|projects?|datasets?")
)
OMIT = rx(
    r"(?:去除|剔除|排除|删除|移除|去掉|扣除|拿掉)|"
    + asciiword(r"exclud(?:ing|e|ed)|remov(?:e|ed|ing)|omit(?:ting|ted)?|without|drop(?:ping)?")
)
HEALTH = rx(
    r"(?:明确(?:标注为?)?)?健康(?:对照组?|人群|供者|参照组?|组)|"
    + asciiword(
        r"(?:explicitly )?healthy (?:controls?|donors?|comparators?|references?)(?: group)?"
    )
)
CONTROL = rx(
    r"(?:所有|全部|研究|原研究|原始研究|各自研究)(?:对照组?|参照组?)|"
    + asciiword(r"(?:all|original|study|original study) (?:controls?|references?)(?: group)?")
)
DONOR = rx(
    r"供者(?:级|层面)?(?:差异表达|差异)?(?:比较|模型|分析)|供体(?:级)?模型|"
    + asciiword(r"donor(?:[ -]level)? (?:tests?|comparisons?|models?|contrasts?)")
)
ATLAS = rx(
    r"(?:图谱|目录)(?:项目|标签|范围)?|"
    + asciiword(r"atlas(?: projects?)?|catalog(?:ue)?(?: projects?)?")
)
ALL_CELLS = rx(
    r"全部细胞(?:合并)?|所有细胞(?:合并)?|全细胞|"
    + asciiword(r"all (?:named )?(?:cells|profiles)(?: combined)?")
)
ALL_SITES = rx(
    r"所有组织|所有部位|全部组织|全部部位|不限组织|不限部位|" + asciiword(r"all (?:tissues|sites)")
)
CLEAR_GENE = rx(r"清除基因|不限基因|所有基因|" + asciiword(r"clear (?:the )?gene|all genes"))
CHANGE_GENE = rx(r"改看|换成|换为|改为|再看|" + asciiword(r"switch to|change to|instead"))
# Do not silently adopt an unsupported comparator, decision rule or assay.
FILL = rx(
    asciiword(
        r"please|what|which|are|is|do|did|does|has|have|how many|any|list|show|me|the|their|a|an|study|studies|cohorts?|sources?|groups?|datasets?|projects?|shared|share|sharing|common|same|overlap(?:ping|s)?|intersection|both|duplicates?|and|or|between|across|versus|vs|within|with|in|for|of|from|to|on|after|by|only|just|use|limit|restrict|restricted|switch|change|now|instead|what about|how about|about|then|these|those|this|still|two|diseases?|that|they|still|remain|remains|retained|direction(?:s|ally)?|consistent|concordant|agree|aligned|agreeing|effects?|signal|results?|same|gene|compare|comparison|models?|analyses|analysis|tissues?|data|evidence|review|identify|any|can|you|filter|consider"
    )
    + r"|多少个?|哪些|什么|几个|哪几个|有没有|是否|是不是|还有|共有|共享|共同|共用|重复|重叠|相同|同一|交集|来源组?|数据集|数据|项目|研究|队列|一致性?|方向|效应|结果|保留|两种疾病|两个疾病|这两种病|两病|比较|对比|帮我|请问|请|改成|改看|改为|换成|换为|切换到?|回到|只看|仅看|仅限|限定|只用|只保留|所有|列出|查看|看看|展示|显示|之后|分析|证据|组织|部位|基因|模型|一下|[和及与中有上还会仍然再各的都也看是吗那呢后前从在时为到用个种些给我了里吗同并]|[\s?？!！,.，。、:：/()（）&+;；-]+"
)
SITES = scope104.SITES + scope104.vocab(
    {"Gut": r"gut|肠道", "Airway": r"airway|气道", "Oral_mucosa": r"oral mucosa|口腔黏膜"}
)
DIRECTION = rx(
    r"方向|一致|" + asciiword(r"direction(?:s|ally)?|consistent|concordant|agree|aligned")
)
TOPIC = rx(
    r"研究来源|来源组|数据来源|重叠|共享|交集|共同来源|"
    + asciiword(r"overlap(?:ping|s)?|shared sources?|shared studies|shared cohorts?")
)
EXCLUSIONS = rx(
    r"表达|治疗|文献|患者|病例数|样本量|活性|不看|不用|不含|非健康|不要|未发炎|不排除|并非|病灶|配对|活检|对照之外|"
    + asciiword(
        r"donors|participants?|patients?|prevalence|expression|express(?:ed|es)?|protein|control only|not|none|no|never|except|unhealthy|paired|untreated|treatment|rates?|biopsies|proportions?|samples?|papers?"
    )
)


@lru_cache(maxsize=1)
def _dictionary():
    o = sources141.options()
    terms = {}
    for d in o["diseases"]:
        for v in (d["short"], d["label"], d["zh"]):
            terms[free86.normalize(v).casefold()] = d["short"]
    terms.update(
        {"crohn's disease": "CD", "crohn": "CD", "克罗恩": "CD", "溃结": "UC", "牛皮癣": "PsO"}
    )
    names = sorted(terms, key=len, reverse=True)
    dx = rx("|".join((asciiword(re.escape(n)) if n.isascii() else re.escape(n)) for n in names))
    sub = sorted(o["cells"]["subtype"], key=len, reverse=True)
    subtype = rx(asciiword("|".join(map(re.escape, sub))))
    return terms, dx, subtype, {n.casefold(): n for n in sub}, o


def _remove(text, regex):
    m = regex.search(text)
    return (regex.sub(" ", text), True) if m else (text, False)


def _edit(question):
    if not isinstance(question, str) or not 0 < len(question) <= 240:
        return
    q = free86.normalize(question).replace("’", "'").replace("‑", "-")
    q = re.sub(r"\s+", " ", q)
    if re.search(
        r"(?:排除|不要|不含|剔除|去除|未纳入)\s*(?:研究|健康)对照|(?:exclude|without|drop|remove|excluding) (?:study |healthy )?controls?",
        q,
        re.I,
    ):
        return
    if (
        not q
        or "~" in q
        or free86.blocked(q)
        or free86.RESET.search(q)
        or free86.scoped71.CLINIC.search(q)
    ):
        return
    terms, dx, subtype, sub, o = _dictionary()
    disease = []

    def replace(m):
        if m[0].casefold() == "still" and m[0].islower():
            return m[0]
        disease.append(terms[m[0].casefold()])
        return " "

    text = dx.sub(replace, q)
    # One named disease alone is a new topic, not a partial substitution.
    if disease and (len(disease) != 2 or disease[0] == disease[1]):
        return
    overlap = bool(SHARE.search(text) and SOURCE.search(text))
    if disease and not overlap:
        return
    edits = {}
    if disease:
        edits.update(left=disease[0], right=disease[1])
    text, healthy = _remove(text, HEALTH)
    text, control = _remove(text, CONTROL)
    text, donor = _remove(text, DONOR)
    text, atlas = _remove(text, ATLAS)
    text, all_cells = _remove(text, ALL_CELLS)
    text, all_sites = _remove(text, ALL_SITES)
    text, clear_gene = _remove(text, CLEAR_GENE)
    if EXCLUSIONS.search(text) or healthy and control:
        return
    if OMIT.search(text):
        if not overlap or not rx(
            r"(?:去除|剔除|排除|删除|移除|去掉|扣除|拿掉)\s*(?:所有|全部|两病的)?\s*(?:共同|共享|重复|重叠|共用)|"
            + asciiword(
                r"(?:exclud(?:ing|e|ed)|remov(?:e|ed|ing)|omit(?:ting|ted)?|without|drop(?:ping)?) (?:all |the )?(?:shared|overlapping|common|duplicate)"
            )
        ).search(text):
            return
        text = OMIT.sub(" ", text)
    found = subtype.findall(text)
    if len(found) > 1:
        return
    if found:
        text = subtype.sub(" ", text)
        edits.update(level="subtype", cell=sub[found[0].casefold()])
    else:
        label, text = labels124.extract(text, o["cells"]["class"])
        if label is None:
            return
        if label:
            edits.update(level="class", cell=label)
    if all_cells:
        if "cell" in edits:
            return
        edits.update(level="all", cell="")
    text, sites = scope104._find(text, SITES)
    if len(sites) + int(all_sites) > 1:
        return
    if sites or all_sites:
        edits["site"] = sites[0] if sites else ""
    # Preserve punctuation inside official gene names.
    hyphen = re.sub(r"(?<=[a-zA-Z0-9])-(?=[a-zA-Z0-9])", "~", text)
    residual = FILL.sub(" ", hyphen).replace("~", "-").split()
    if residual:
        if len(residual) != 1 or clear_gene:
            return
        token = residual[0]
        if (
            not token.isascii()
            or len(token) > 60
            or token.upper() not in sources141.registry.clinical70._effects()[0]
        ):
            return
        if not overlap and not CHANGE_GENE.search(q):
            return
        edits["gene"] = token.upper()
    if clear_gene:
        edits["gene"] = ""
    if atlas:
        if control or healthy or donor or "level" in edits or edits.get("gene"):
            return
        edits.update(category="atlas", gene="", level="all", cell="")
    elif healthy or control:
        edits["category"] = "healthy" if healthy else "control"
    if not (overlap or edits or donor):
        return
    if DIRECTION.search(q) and not overlap:
        return
    return edits, donor, overlap, bool(DIRECTION.search(q))


def _apply(state, edit):
    fields, donor, overlap, direction = edit
    if "left" in fields:
        state = dict(category="atlas", site="", level="all", cell="", gene="")
    if not state:
        return
    state = dict(state, **fields)
    if (donor or state["level"] != "all" or state["gene"]) and state["category"] == "atlas":
        state["category"] = "control"
    if direction and not state["gene"]:
        return
    atlas = state["category"] == "atlas"
    site = state["site"].replace("_", " ") if atlas else state["site"].replace(" ", "_")
    if site and site not in _dictionary()[-1]["atlas_sites" if atlas else "model_sites"]:
        return
    state["site"] = site
    return state


def request(question, history):
    """Parse only adjacent recognized questions. No reuse of stored answers or URLs."""
    if not isinstance(question, str) or len(question) > 240:
        return None, None
    if not history and not (SHARE.search(question) and SOURCE.search(question)):
        return None, None
    edit = _edit(question)
    if not edit:
        return None, None
    if "left" in edit[0]:
        return _apply(None, edit), None
    changes = [edit]
    for i in range(len(history) - 1, max(-1, len(history) - 101), -1):
        turn = history[i]
        if not isinstance(turn, dict):
            break
        prev = _edit(turn.get("question"))
        if not prev:
            break
        changes.append(prev)
        if "left" in prev[0]:
            state = None
            for patch in reversed(changes):
                state = _apply(state, patch)
                if not state:
                    break
            return state, i + 1
        if turn.get("reset"):
            break
    return None, None


_COUNTS = (
    "status",
    "sources",
    "eligible_sources",
    "positive",
    "negative",
    "zero",
    "positive_q05",
    "negative_q05",
    "positive_p05",
    "negative_p05",
    "direction",
)
_SIDES = ("left", "right")
_SITES_ZH = {
    "Colon": "结肠",
    "Ileum": "回肠",
    "Blood": "血液",
    "Skin": "皮肤",
    "Lung": "肺",
    "Rectum": "直肠",
    "Gingiva": "牙龈",
    "Gut": "肠道",
    "Liver": "肝脏",
    "Kidney": "肾脏",
    "Brain": "脑",
    "Airway": "气道",
    "Oral mucosa": "口腔黏膜",
    "Synovium": "滑膜",
    "Synovial fluid": "滑液",
    "Heart": "心脏",
}


def _impact(data):
    if not data:
        return None
    out = dict(
        shared=len(data["shared_source_ids"]),
        tested_shared=len(data["tested_shared_source_ids"]),
        status=data["status"],
    )
    for side in _SIDES:
        out[side] = {
            stage: {k: data[side][stage][k] for k in _COUNTS} for stage in ("before", "after")
        }
    return out


def _small(data, state, impact, url):
    keys = ("left", "right", "shared", "union")
    counts = {k: {x: data[k][x] for x in ("projects", "sources")} for k in keys}
    groups = []
    for source in data["shared_source_ids"]:
        projects = [
            {k: r[k] for k in ("id", "project", "side")}
            for r in data["rows"]
            if r["source"] == source
        ]
        groups.append(dict(source=source, projects=projects))
    return dict(scope=state, url=url, counts=counts, groups=groups, impact=_impact(impact))


def _topic(s, zh):
    control = (
        {"atlas": "图谱目录", "control": "研究对照", "healthy": "健康对照"}
        if zh
        else {"atlas": "Atlas projects", "control": "Study controls", "healthy": "Healthy controls"}
    )[s["category"]]
    cell = s["cell"] or (
        "" if s["category"] == "atlas" else "全部细胞" if zh else "All cells combined"
    )
    site = s["site"].replace("_", " ")
    return " · ".join(
        x
        for x in (
            s["gene"],
            labels124.ZH.get(cell, cell) if zh else cell,
            _SITES_ZH.get(site, site) if zh else site,
            control,
        )
        if x
    )


def _name(r):
    database, _, identifier = r["project"].partition("/")
    return database + " #" + str(r["id"]) if len(identifier) > 19 else identifier or database


def _describe_counts(info, zh):
    s = info["scope"]
    a, b = s["left"], s["right"]
    groups = info["groups"]
    counts = info["counts"]
    ps, gs = (counts["shared"][k] for k in ("projects", "sources"))
    if not all(counts[k]["projects"] for k in _SIDES):
        missing = " / ".join(s[k] for k in _SIDES if not counts[k]["projects"])
        unit = (
            ("项目" if s["category"] == "atlas" else "供者模型")
            if zh
            else ("projects" if s["category"] == "atlas" else "donor models")
        )
        return (
            f"{missing} 没有匹配的{unit}，无法比较来源。"
            if zh
            else f"No matching {unit} for {missing}. Overlap cannot be assessed."
        )
    if not gs:
        return (
            f"当前范围内 {a} 与 {b} 没有共同的研究来源组。"
            if zh
            else f"{a} and {b} share no source groups in this selection."
        )
    names = " / ".join(" + ".join(map(_name, g["projects"])) for g in groups)
    return (
        f"{a} 和 {b} 共享 {gs} 个研究来源组、{ps} 个项目。涉及 {names}。"
        if zh
        else f"{a} and {b} share {gs} source group{'s' if gs != 1 else ''} and {ps} project{'s' if ps != 1 else ''}. {names}."
    )


def _compare(info, zh):
    s = info["scope"]
    d = info["impact"]
    a, b = [d[k]["after"] for k in _SIDES]
    ns = d["shared"]
    invalid = {
        "no_model": ("没有符合条件的供者模型", "no eligible donor model"),
        "all_excluded": ("来源全部被排除", "all sources excluded"),
        "not_tested": ("在剩余模型中未检验该基因", "gene not tested in the remaining models"),
    }

    def numbers(k):
        pre = d[k]["before"]
        post = d[k]["after"]
        phrase = f"{s[k]} {pre['sources']}→{post['sources']}"
        if post["status"] != "ok":
            reason = invalid[post["status"]][0 if zh else 1]
            return phrase + ("（" + reason + "）" if zh else " (" + reason + ")")
        pos, neg, zero = (post[x] for x in ("positive", "negative", "zero"))
        zeros = (f"、{zero} 个零效应" if zh else f", {zero} zero") if zero else ""
        return phrase + (
            f"（{pos} 升、{neg} 降{zeros}）" if zh else f" ({pos} higher, {neg} lower{zeros})"
        )

    parts = " / ".join(numbers(k) for k in _SIDES)
    intro = (
        (
            f"去除 {ns} 个共同来源组后"
            if zh
            else f"After excluding {ns} shared source group{'s' if ns != 1 else ''}"
        )
        if ns
        else ("当前没有共同来源组" if zh else "No shared source groups")
    )
    if any(d[k]["before"]["status"] == "no_model" for k in _SIDES):
        return (
            f"至少一侧缺少供者模型，无法比较两病的效应方向。已检验来源数 {parts}。"
            if zh
            else f"A donor model is missing for at least one disease. Tested sources {parts}."
        )
    if a["status"] != "ok" or b["status"] != "ok":
        return (
            f"{intro}，无法比较两病的效应方向。已检验来源数 {parts}。"
            if zh
            else f"{intro}, the two directions cannot be compared. Tested sources {parts}."
        )
    directions = {a["direction"], b["direction"]}
    if directions == {"higher"} or directions == {"lower"}:
        higher = "higher" in directions
        verdict = (
            ("两病保留模型的效应均为正" if higher else "两病保留模型的效应均为负")
            if zh
            else (
                "all retained effects are positive"
                if higher
                else "all retained effects are negative"
            )
        )
    elif directions == {"higher", "lower"}:
        verdict = "两病的效应方向相反" if zh else "the diseases show opposite directions"
    elif "mixed" in directions:
        verdict = "保留来源的效应方向不一致" if zh else "the retained effects disagree in direction"
    else:
        verdict = (
            "存在零效应，不能判为同向变化" if zh else "zero effects prevent a uniform direction"
        )
    q = " / ".join(
        f"{s[k]} ↑{d[k]['after']['positive_q05']} ↓{d[k]['after']['negative_q05']}" for k in _SIDES
    )
    return (
        f"{intro}，{verdict}。已检验来源数 {parts}。BH q < 0.05 的来源数为 {q}。"
        if zh
        else f"{intro}, {verdict}. Tested sources {parts}. Source counts at BH q < 0.05 are {q}."
    )


def answer(question, history, state, origin):
    d = guard89.prompt(question, history, "entity")
    zh = d["scope"]["zh"]
    data = sources141.query(**state)
    impact = exclude144.analyze(data) if state["gene"] else None
    params = {
        k: state[k]
        for k in ("left", "right", "category", "level", "cell", "site", "gene")
        if state[k]
    }
    url = "/analysis?" + urlencode(dict(tool="overlap", **params))
    info = _small(data, state, impact, url)
    text = _compare(info, zh) if impact else _describe_counts(info, zh)
    topic = _topic(state, zh)
    title = (
        ("查看来源与模型" if zh else "Open source comparison")
        if impact
        else ("研究来源对比" if zh else "Study overlap")
    )
    d["version"] = "HiMOAgent 147"
    d["overlap147"] = info
    d["scope"].update(
        diseases=[state["left"], state["right"]],
        populations=[state["cell"]] if state["cell"] else [],
        genes=[state["gene"]] if state["gene"] else [],
    )
    d["memory"].update(
        topic=" · ".join((state["left"], state["right"], topic)),
        intent="source_overlap",
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    d["records"] = [
        dict(
            id="O1",
            kind="Study overlap",
            title=title,
            finding=" · ".join((state["left"], state["right"], topic)),
            url=url,
        )
    ]
    d["result"].update(
        mode="records", answer=topic + " · " + text, ids=["O1"], evidence=[], next=""
    )
    return d


def install(agent):
    if getattr(agent, "_ask147", False):
        return agent
    previous = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            state, origin = request(question, history)
            if state:
                return answer(question, history, state, origin)
        return previous(question, online, emit, history, chart)

    agent.run = run
    agent._ask147 = True
    return agent
