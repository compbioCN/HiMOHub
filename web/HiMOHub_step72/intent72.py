"""Interpret comparison-specific directions and thresholds, never changing the test."""

import re

DESIGN = re.compile(
    r"取材|组织|肌肉|胰腺|这两组|组别|病例组|对照组是谁|哪一组|两组.*患者|处理的|统计单位|几个人|细胞类型|细胞群|哪些病|哪种病|有.{0,15}数据吗|tissue|pancreas|collected|other group|paired|donor|sample size|what groups|cell types?",
    re.I,
)
TOP = re.compile(
    r"哪个.*显著|最显著|排名|列出|前[一二三四五十0-9]+|哪些.*(?:基因|菌|探针)|(?:基因|菌|探针).*哪些|谁.*最|which (?:genes|taxa|probes)|top (?:\d+|genes|features|hits)|most significant",
    re.I,
)
HIGH = re.compile(r"上调|升高|增加|增高|更高|up[- ]?regulated|higher|increased", re.I)
LOW = re.compile(r"下调|下降|降低|更低|down[- ]?regulated|lower|decreased", re.I)
QUERY_RULE = re.compile(
    r"(?<![a-zA-Z0-9])(?:raw\s+|bh\s+)?(p|q|fdr)(?:\s*值|[- ]?values?)?\s*(?:<|小于|低于)\s*([+-]?\d*\.?\d+(?:e[+-]?\d+)?)",
    re.I,
)
UNSUPPORTED = re.compile(
    r"(?<![a-zA-Z0-9])(?:p|q|fdr)(?:\s*值|[- ]?values?)?\s*(?:[<>]?=|>|≥|≤|大于|不超过|不高于)",
    re.I,
)
MISSING = re.compile(
    r"没[有]?表达|零表达|未检出|查不到|没[有]?差异|not (?:detected|expressed)|undetected|no expression",
    re.I,
)
EFFICACY = re.compile(
    r"临床获益|治疗有效|疗效|用药无效|临床改善|治疗效果|证明|治疗决策|治疗反应标志物|treatment (effect|work)|prove|clinical benefit",
    re.I,
)
ABSOLUTE = re.compile(r"绝对|菌量|absolute abundance|absolute count", re.I)
SECOND = re.compile(r"第?[二2]组|组\s*2|second group|group\s*2", re.I)
FIRST = re.compile(r"第?[一1]组|组\s*1|first group|group\s*1", re.I)


def direction(txt, m):
    high, low = bool(HIGH.search(txt)), bool(LOW.search(txt))
    if high == low:
        return 0
    first, second = bool(FIRST.search(txt)), bool(SECOND.search(txt))
    if not first and not second:
        names = [str(m[k]) for k in ("group1", "group2")]
        # A short treatment name may be nested inside the combination name.
        a, b = [txt.casefold().find(x.casefold()) if len(x) > 1 else -1 for x in names]
        if a >= 0 and (b < 0 or a < b or a == b and len(names[0]) > len(names[1])):
            first = True
        elif b >= 0:
            second = True
    return (-1 if second and not first else 1) * (1 if high else -1)


def request_rule(txt, metric, cutoff):
    if not metric:
        return metric, cutoff, False
    rules = QUERY_RULE.findall(txt)
    if UNSUPPORTED.search(txt) or len(rules) > 1:
        return metric, cutoff, None
    if rules:
        k, n = rules[0]
        new = "p" if k.lower() == "p" else "q"
        x = float(n)
        if not 0 < x <= 1:
            return metric, cutoff, None
    else:
        x = cutoff
        raw = re.search(r"原始\s*[pP]|raw p|(?:只看|按|用)\s*p(?![a-z])", txt, re.I)
        adj = re.search(
            r"校正后|(?:只看|按|用|看)\s*(?:bh\s*)?q(?![a-z])|(?<![a-z])(?:fdr|bh\s*q|adjusted p)(?![a-z])",
            txt,
            re.I,
        )
        if re.search(r"(?<![a-z])p(?![a-z]).*(?<![a-z])q(?![a-z])", txt, re.I):
            return metric, x, False
        new = "p" if raw and not adj else "q" if adj and not raw else metric
    return new, x, cutoff != x or metric != new


def selected_sets(ora, cutoff, sign, symbol):
    """Summarize only the matching foreground hits. Never treat a leading set as evidence of membership."""
    out = {
        k: v
        for k, v in ora.items()
        if k in ("library", "background", "conflicts", "up_n", "down_n", "tested")
    }
    out["set_q_cutoff"] = cutoff
    if symbol:
        out["input_gene"] = symbol
    for side, value in (("up", 1), ("down", -1)):
        if sign and sign != value:
            continue
        hits = [
            (q, term)
            for term, q, hit in ora["_" + side]
            if q < cutoff and (not symbol or symbol.upper() in hit.split(", "))
        ]
        out[side] = len(hits)
        if hits:
            out[side + "_q"], out[side + "_term"] = min(hits)
    return out


def sets_text(ora, lib, sign, t):
    gene = ora.get("input_gene", "")
    cutoff = ora["set_q_cutoff"]
    nu, nd = ora["up_n"], ora["down_n"]
    if not nu + nd:
        return t(
            "富集固定用 BH q < 0.05 选入基因，本次没有符合条件的基因。",
            "No eligible genes passed the fixed BH q < 0.05 filter for enrichment.",
        )
    if not ora["tested"]:
        return t(
            "当前基因背景下没有符合大小条件的基因集。",
            "No eligible sets remained in this background.",
        )
    notes = []
    for k, word in [("up", t("上调", "upregulated")), ("down", t("下调", "downregulated"))]:
        if k not in ora:
            continue
        n = ora[k]
        part = t(
            f"{word}基因中，{n} 个基因集通过校正", f"{n} sets passed correction among {word} genes"
        )
        if gene:
            part = t(
                f"{word}基因中，有 {n} 个通过校正的基因集命中了 {gene}",
                f"{n} significant sets included {gene} among {word} hits",
            )
        if n:
            q = ora[k + "_q"]
            term = (
                ora[k + "_term"]
                .replace("GOBP_", "")
                .replace("GOCC_", "")
                .replace("GOMF_", "")
                .replace("_", " ")
            )
            part += t(
                f"，其中 q 最低的是 {term}（{q:.3g}）", f". The lowest q was for {term} ({q:.3g})"
            )
        notes.append(part + t("。", ". "))
    return lib + f" (BH q < {cutoff}) " + "".join(notes)
