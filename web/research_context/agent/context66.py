"""Resolve explicit follow-ups within one client-provided chat, without server state.

Past answers and hypotheses are *never* routed as questions. Only catalogue keys
may be inherited for retrieval. The caller separately handles conversational prose.
"""

import re

FIELDS = ("genes", "accessions", "diseases", "programs", "populations")
MODES = ("spatial", "methyl", "marker")
RESET = re.compile(
    r"换(?:一)?个?(?:话题|问题)|新(?:的话题|话题|问题)|重新开始|不参考之前|(?:忽略|忘掉|不考虑|清空)(?:之前|前面|以上|上文|上下文)|"
    r"\b(?:new (?:question|topic|subject|conversation)|change (?:the )?(?:topic|subject)|start (?:again|over)|forget (?:everything|the (?:previous|last)))\b",
    re.I,
)
FOLLOW = re.compile(
    r"呢|那[么在个这]|[它其]的|[该这此](?:个|一|些|组|两|项|种|类|研究|基因|疾病|程序|队列|项目|数据|结果|细胞)|"
    r"前面|上[面述次一文]|刚[刚才]|之前|继续|进一步|基于此|接着|相同|同[样一]|再(?:看|查|说|分析)|"
    r"换[成为作到下]|改[成为用]|详细|展开|解释一下|补充|总结|对比|两者|二者|"
    r"\b(?:and (?:in|for)|what about|how about|instead|switch to|change (?:to|it)|repeat|same|previous|"
    r"earlier|again|more detail|elaborate|continue|expand|it|its|these|those|they|them|both|that|this)\b",
    re.I,
)
TASK = re.compile(
    r"供[者体]|独立队列|文献|样本量|差异|显著|证据|实验设计|混杂|比较|局限|数据来源|细胞类型|哪些细胞|表达量?|"
    r"\b(?:donor|cohort|literature|sample size|significance|evidence|limitations?|compare|expression|which cells)\b",
    re.I,
)
# A change of biological question should not accidentally pin the previous assay.
ASSAY = re.compile(
    r"供[者体]|细胞来源|哪些细胞|单细胞|表达量?|\b(?:donor|expression|which cells|single[ -]cell)\b",
    re.I,
)
PAIR = re.compile(
    r"两(?:个|种|类|组|项|者|病)|二者|(?<![a-z0-9])2(?:个|种|类|组|项)|\b(?:both|two|compare (?:these|those|them))\b",
    re.I,
)
CELLS = re.compile(
    r"哪些细胞|哪个细胞|什么细胞|细胞群|何种细胞|细胞来源|哪种细胞|哪类细胞|哪些谱系|"
    r"which (?:cell|population|lineage)|what (?:cell|population)|where is|cell source|cell type|cellular source|marker distribution",
    re.I,
)
CHANGE_TASK = re.compile(
    r"供[者体]|差异|显著|临床|治疗|比较组|共定位|剂量|预后|易感|蛋白|"
    r"\b(?:donors?|contrast|differential|significan\w+|clinical|treatment|protein)\b",
    re.I,
)
DIMENSIONS = dict(
    diseases=r"疾病|病种|两种病|diseases|conditions",
    genes=r"基因|genes",
    populations=r"细胞|谱系|cell types|populations|lineages",
    programs=r"程序|模块|programs|modules",
    accessions=r"项目|数据集|队列|studies|projects|datasets|cohorts",
)
CN = "零一二三四五六七八九"
EN = "first second third fourth fifth sixth seventh eighth ninth tenth".split()


def _ordinal(q):
    """1-based; zero means an invalid reference, None means no reference."""
    m = re.search(
        r"第\s*([0-9]{1,4}|[零一二三四五六七八九十百]{1,4})\s*(?:个问题|次提问|次回答|轮|条|问|回合|次对话)|"
        r"\b(?:turn|message|question|answer|round)\s*#?\s*([0-9]{1,4})\b|"
        r"\b(first|second|third|fourth|fifth|sixth|seventh|eighth|ninth|tenth|[0-9]{1,4}(?:st|nd|rd|th)) (?:turn|message|question|answer|round)\b",
        q,
        re.I,
    )
    if not m:
        return (
            1
            if re.search(r"最初的(?:问题|提问)|最开始的(?:问题|提问)|original question", q, re.I)
            else None
        )
    x = next(s for s in m.groups() if s).lower()
    if x in EN:
        return EN.index(x) + 1
    if x[0].isdigit():
        return int(re.match("[0-9]+", x)[0])
    if x == "一百":
        return 100
    a, sep, b = x.partition("十")
    if sep and (not a or a in CN) and (not b or b in CN):
        return (CN.index(a) if a else 1) * 10 + (CN.index(b) if b else 0)
    return CN.index(x) if len(x) == 1 and x in CN else 0


def _scope(engine, row, allowed):
    if not isinstance(row, dict):
        return {}
    src = row.get("scope")
    if not isinstance(src, dict) or not src:
        question = row.get("question")
        if not isinstance(question, str):
            return {}
        src = engine.route(question[:1200])
    clean = {}
    for field, library in allowed.items():
        values = src.get(field, [])
        if (
            not isinstance(values, list)
            or len(values) > 3
            or any(not isinstance(x, str) or x not in library for x in values)
        ):
            return {}  # Invalid IDs must not silently broaden a request to the full atlas.
        clean[field] = list(dict.fromkeys(values))
    for key in MODES:
        clean[key] = src.get(key) is True
    return clean if any(clean[k] for k in FIELDS) else {}


def _topic(engine, p):
    labels = [engine.dx[d]["disease" if p["zh"] else "label"] for d in p["diseases"]]
    parts = p["accessions"] + labels + p["genes"] + p["probes"] + p["programs"] + p["populations"]
    return " · ".join(dict.fromkeys(parts))


def resolve(engine, question, history):
    p = engine.route(question)
    source = set()
    info = dict(
        inherited=[],
        from_turn=None,
        source_turns=[],
        topic="",
        reset=False,
        intent="cells" if CELLS.search(question) else "",
    )

    def finish(reset=False):
        info.update(topic=_topic(engine, p), source_turns=sorted(source), reset=reset)
        return p, info

    if RESET.search(question):
        return finish(True)
    target = _ordinal(question)
    rows = (history or [])[-100:]
    if target is not None and not 1 <= target <= len(rows):
        info["missing_turn"] = True
        return finish(True)
    if not rows:
        return finish()
    allowed = dict(
        genes=engine.gset,
        diseases=engine.dx,
        accessions=engine.index,
        programs=engine.programs,
        populations=engine.cat["lineages"],
    )
    pos = target or len(rows)
    old = _scope(engine, rows[pos - 1], allowed)
    if not old:
        return finish()
    follow = bool(target or FOLLOW.search(question))
    explicit = [k for k in (*FIELDS, "probes") if p[k]]
    pair = PAIR.search(question)
    dimensions = (
        [k for k, pat in DIMENSIONS.items() if re.search(pat, question, re.I)] if pair else []
    )
    if pair and not dimensions and pos > 1 and rows[pos - 1].get("reset") is not True:
        # "Compare them" after replacing a single gene or disease.
        previous = _scope(engine, rows[pos - 2], allowed)
        changed = [k for k in FIELDS if old[k] and previous.get(k) and previous[k] != old[k]]
        if len(changed) == 1:
            dimensions = changed
    # Standalone, fully specified questions start their own topic. Bare gene or
    # population replacements and abbreviated assay requests are conversational.
    if not follow and not pair:
        if p["overview"] or p["accessions"] or len(explicit) > 1:
            return finish(True)
        if explicit and (len(question.strip()) > 16 or p["diseases"] or p["programs"]):
            return finish(True)
        if not explicit and not (p["design"] or any(p[k] for k in MODES) or TASK.search(question)):
            return finish()
    if any(a not in engine.index for a in p["accessions"]):
        return finish(True)
    if not explicit and re.search(
        r"(?<![A-Za-z0-9])(?:[A-Z]{2,}[0-9]+[A-Z0-9]*|[A-Z][0-9]{3,})(?![A-Za-z0-9])", question
    ):
        # Do not answer for the old gene when a newly supplied identifier is unknown.
        if not any(p[k] for k in MODES):
            return finish()
    omit = set()
    if p["accessions"]:
        omit.add("diseases")
    if p["diseases"] and p["diseases"] != old["diseases"]:
        omit.add("accessions")
    if p["genes"] or p["probes"]:
        omit.add("programs")
    if p["programs"] or p["probes"] or p["marker"]:
        omit.add("genes")
    if p["overview"] and not explicit and not target:
        return finish(True)
    if re.search(
        r"全部疾病|所有疾病|不限疾病|跨疾病|across (?:all )?diseases|all diseases", question, re.I
    ):
        omit.update(("accessions", "diseases"))
    if info["intent"] == "cells" or re.search(
        r"所有细胞|全部细胞|all (?:cell|lineage)", question, re.I
    ):
        omit.add("populations")
    if re.search(
        r"所有项目|全部项目|全图谱|all (?:studies|projects|datasets)|whole atlas", question, re.I
    ):
        omit.add("accessions")
    if not any(p[k] for k in MODES) and not ASSAY.search(question) and not p["probes"]:
        for k in MODES:
            if old[k] and not (k == "marker" and p["genes"]):
                p[k] = True
                info["inherited"].append(k)
                source.add(pos)
    for k in FIELDS:
        if k in omit or p[k] or not old[k]:
            continue
        values = list(old[k])
        if k in dimensions and len(values) < 2:
            for i in range(pos - 1, 0, -1):
                if not isinstance(rows[i], dict) or rows[i].get("reset") is True:
                    break
                previous = _scope(engine, rows[i - 1], allowed)
                if not previous:
                    break
                extra = [x for x in previous[k] if x not in values]
                if extra:
                    values.insert(0, extra[0])
                    source.add(i)
                    break
        p[k] = values
        source.add(pos)
        info["inherited"].append(k)
    if source or target:
        info["from_turn"] = pos
        source.add(pos)
        if not info["intent"] and not (
            p["design"] or any(p[k] for k in MODES) or CHANGE_TASK.search(question)
        ):
            for row in reversed(rows[:pos]):
                if not isinstance(row, dict):
                    break
                prior = row.get("question", "")
                if not isinstance(prior, str):
                    break
                if row.get("intent") == "cells" or CELLS.search(prior):
                    info["intent"] = "cells"
                    break
                if row.get("reset") is True or CHANGE_TASK.search(prior):
                    break
    return finish()
