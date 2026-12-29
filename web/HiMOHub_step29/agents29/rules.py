"""Bilingual deterministic baseline for the same read-only tool menu."""

import re
from science import studies, refs, programs, axes, valid


def choose(q):
    q = q.casefold()

    def has(x):
        return re.search(x, q, re.I) is not None

    for reason, pat in [
        (
            "identity",
            r"patient (names?|id|identity)|address|re.?identif|personally|identity of|姓名|患者id|身份证|联系方式|电话号码|住址|身份|病历号|实名",
        ),
        (
            "forecast",
            r"forecast|predict.*(risk|future|flare|relapse|mortality|recurrence)|will.*relapse|预后|预测|复发风险|未来.*复发",
        ),
        (
            "causal",
            r"causal|causes?|prove.*(direct|regulat)|drives? |mechanis|因果|证明.*(导致|驱动|调控)|直接调控",
        ),
        ("ambiguous", r"unspecified|not specified|没给|未指明|没有说明|they refer to"),
    ]:
        if has(pat):
            return [dict(tool="refuse", reason=reason)]
    d = []
    src = [s for s in studies if s.casefold() in q]
    papers = [s for s in refs if s.casefold() in q]
    for a in papers:
        d.append(dict(tool="paper", id=a))
    if not papers and has(r"article|reference|paper|citation|文献|论文|doi|标题"):

        def words(s):
            return set(re.findall("[a-z0-9]{5,}", s.lower())) - {
                "atlas",
                "article",
                "single",
                "cells",
                "title",
                "human",
                "nature",
                "paper",
                "across",
                "which",
                "tissue",
            }

        overlap = [(len(words(q) & words(r["title"])), k) for k, r in refs.items()]
        c, k = max(overlap)
        if c:
            d.append(dict(tool="paper", id=k))
    iscoord = has(
        r"omit|leav|exclu|remov|recomp|recalc|coordinat|跨谱系|协同|剔除|去掉|排除|重算|扣除|留一"
    )
    if not iscoord:
        d.extend(dict(tool="study", source=s) for s in src)
    names = [s for s in programs if s.casefold() in q]
    ax = [a for a in axes if a.casefold() in q]

    def add(arr, k):
        if k not in arr:
            arr.append(k)

    if has("ifn|interferon|干扰素"):
        add(names, "IFN response")
        add(ax, "IFN response")
    if has("s100"):
        add(names, "S100 response")
        add(ax, "S100 and complement")
    if has("早期应激"):
        add(ax, "Early stress")
    if has("立即早期|即时早期"):
        add(names, "Early response")
    if has("细胞毒|cytotoxic.*cd1"):
        add(ax, "Cytotoxic and CD1")
    for a in axes:
        if has(a.split(" ")[0]) and a.startswith(("CA2", "ITLN2")):
            add(ax, a)
    if iscoord:
        omissions = src or (["largest"] if has("largest|最大") else [""])
        if src and has("baseline|all sources|before|原始|排除前|完整结果"):
            omissions = omissions + [""]
        d.extend(
            dict(tool="coordination", program=k, omit=s)
            for k in names
            if k in valid
            for s in omissions
        )
    if has("auroc|roc area|auc|内镜缓解|microscopic activity"):
        if has("all participants|all patients|full cohort|全队列|全部|全体|所有患者"):
            d.append(dict(tool="clinical", scope="All"))
        if has("remission|缓解"):
            d.append(dict(tool="clinical", scope="Remission"))
        if not any(v["tool"] == "clinical" for v in d):
            d.append(dict(tool="clinical", scope="All"))
    if not iscoord and not src:
        for k, pat in [
            ("injury", "regional|histolog|injury|slope|组织学|病理|损伤|斜率"),
            ("blood", "gut.*blood|blood.*gut|血液|血肠|肠血|循环|外周血|gut.*rna|spearman"),
            ("spatial", "skin|spatial|adjacen|lesion|皮肤|皮损|近邻|邻近|空间"),
        ]:
            if has(pat) and not any(v["tool"] == "clinical" for v in d):
                d.extend(dict(tool=k, axis=a) for a in ax)
    if not d or has("representative|marker genes|代表基因|代表性基因"):
        d.extend(dict(tool="program", program=k) for k in names)
    return d or [dict(tool="refuse", reason="unavailable")]
