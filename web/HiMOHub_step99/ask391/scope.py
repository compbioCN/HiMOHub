"""Scope to two explicitly paired Crohn ileal studies. No automatic subtype changes."""

from dataclasses import dataclass
import re
from donors358.scope import IDs, RESET
from codetect388.engine import index


@dataclass(frozen=True)
class Query:
    x: str
    y: str
    lineage: str = "all"
    mode: str = "compare"
    origin: int = 0


TISSUE = re.compile(r"回肠|ileal|ileum", re.I)
BOTH = re.compile(
    r"双阳|共检出|共同检出|都检出|同时检出|双检出|co[‐‑– -]?detect\w*|double[ -]?positive|dual[ -]?positive|joint detection|both detected",
    re.I,
)
TERM = re.compile(r"([A-Za-z][A-Za-z0-9_.-]{0,39})")
BAD = re.compile(
    r"结肠|蛋白|空间|血液|外周血|肝脏|健康|治疗|预后|诊断|药物|甲基|皮肤|细胞通讯|肿瘤|机制|亚群|转录因子|相关系数|共定位|配体|受体|胰腺|肺部|溃疡性|统计功效|单个供者|(?<![a-z])(?:UC|skin|proteins?|treatment|blood|colon|colonic|therapy|healthy|subtypes?|relapse|ligands?|co-?locali\w*|correlation|spatial|tumou?r|lung|survival|biomarker|predict\w*|therapeutic|receptor|methylation|ulcerative|mouse|mice)(?![a-z])",
    re.I,
)
ZH = {
    "T": "T细胞",
    "Epithelial": "上皮细胞",
    "MonoMac": "单核细胞和巨噬细胞",
    "Oligodendrocyte": "少突胶质细胞",
    "B": "B细胞",
    "Neuron": "神经元",
    "Fibroblast": "成纤维细胞",
    "NK": "自然杀伤细胞",
    "Plasma": "浆细胞和浆母细胞",
    "Endothelial": "内皮细胞",
    "Astrocyte": "星形胶质细胞",
    "Mural": "血管壁细胞",
    "Microglia": "小胶质细胞",
    "OPC": "少突胶质前体细胞",
    "DC": "树突状细胞",
    "Neutrophil": "中性粒细胞",
    "Hepatocyte": "肝细胞",
    "Mast": "肥大细胞",
    "Adipocyte": "脂肪细胞",
    "Platelet": "血小板和巨核细胞",
    "Glia": "外周及其他胶质细胞",
    "Erythroid": "红系细胞",
    "Melanocyte": "黑色素细胞",
    "Eosinophil": "嗜酸性粒细胞",
    "ILC": "先天淋巴样细胞",
    "Chondrocyte": "软骨细胞",
    "Mesothelial": "间皮细胞",
    "Cardiomyocyte": "心肌细胞",
    "Basophil": "嗜碱性粒细胞",
    "Cholangiocyte": "胆管细胞",
    "HSPC": "造血干祖细胞",
    "Stellate": "星状细胞",
    "Odontoblast": "成牙本质细胞",
    "all": "全部细胞",
}


def match(text, last, i):
    from research68 import blocked

    if not isinstance(text, str) or len(text) > 300 or not text:
        return
    if RESET.match(text):
        last = None
        text = RESET.sub("", text)
    if BAD.search(text) or blocked(text):
        return
    ids = set(t.upper() for t in IDs.findall(text))
    if ids - {"GSE134809", "GSE266616"}:
        return
    fresh = BOTH.search(text) and (TISSUE.search(text) or ids)
    if not last and not fresh:
        return

    def test(s):
        return bool(re.search(s, text, re.I))

    kind = (
        "leave"
        if test(r"留一|去掉|去除|逐个排除|排除一个|omit|leave.one|drop (?:one|a)")
        else "depth"
        if test(r"深度|低覆盖|depth|coverage|测序量")
        else "adjust"
        if test(r"holm|校正|多重|显著|adjust|significan")
        else "compare"
    )
    if test(
        r"去掉.*(?:第|\d)|(?:P|M)\d\d(?!\w)|exclude .*?(?:one specific|first|second)|(?<![a-z])(?:CD4|CD8|CD4[+]T|CD8[+]T)(?![a-z])"
    ):
        return
    d = index()
    handoff = re.fullmatch(
        r"Paired ileal co-detection of ([A-Za-z0-9_.-]{1,25}) and ([A-Za-z0-9_.-]{1,25}) in (.{1,70})\??",
        text,
    )
    if handoff:
        x, y, l = handoff.groups()
        label = l.rstrip("?")
        choices = {"All named cells": "all", **{v: k for k, v in d.labels.items()}}
        if x.upper() != y.upper() and {x.upper(), y.upper()} <= d.names.keys() and label in choices:
            return Query(x.upper(), y.upper(), choices[label])
        return
    pops = set()
    rest = IDs.sub(" ", text)
    if test(r"全部细胞|所有细胞|全体细胞|all (?:named )?(?:profiles|cells)"):
        pops.add("all")
    extra = {
        "T": r"T\s*细胞|T[ -]cells?",
        "B": r"B\s*细胞|B[ -]cells?",
        "Neutrophil": r"中性粒(?:细胞)?|neutrophils?",
        "Epithelial": r"上皮(?:细胞)?|epithelial(?: cells?)?",
        "MonoMac": r"单核细胞|巨噬细胞|单核巨噬|macrophages?|monocytes?",
        "Plasma": r"浆细胞|浆母细胞|plasma cells?",
        "NK": r"NK\s*细胞|NK cells?",
        "DC": r"树突细胞|dendritic cells?",
        "Platelet": r"血小板|巨核细胞",
    }
    alternatives = []
    for k in d.order:
        parts = [re.escape(d.labels[k]), re.escape(ZH[k])]
        if k in extra:
            parts.append(extra[k])
        if len(k) > 1:
            parts.append(re.escape(k))
        alternatives.append((k, r"(?<![a-zA-Z0-9])(?:" + "|".join(parts) + r")(?![a-zA-Z0-9])"))
    for k, pat in sorted(alternatives, key=lambda a: -len(d.labels[a[0]])):
        if re.search(pat, rest, re.I):
            pops.add(k)
            rest = re.sub(pat, " ", rest, flags=re.I)
    if len(pops) > 1:
        return
    if (
        not pops
        and re.search(r"(?<!单)细胞|[a-z]+ cells?", rest, re.I)
        and not test("单细胞|同一细胞|每个细胞|同一个细胞|same cell|single.cell")
    ):
        return
    genes = []
    for w in TERM.findall(rest):
        x = w.rstrip(".").upper()
        if x in {
            "RNA",
            "HI",
            "HOLM",
            "CD",
            "ALL",
            "BOTH",
            "SHOW",
            "WAS",
            "IN",
            "AND",
            "ARE",
            "NOW",
            "DO",
            "VS",
            "PP",
            "FOR",
            "P",
            "Q",
            "BH",
            "GEO",
        }:
            continue
        if x in d.names:
            if x not in genes:
                genes.append(x)
        elif any(t.isdigit() for t in x) or w.isupper() and len(w) > 1:
            return
    if len(genes) == 2:
        x, y = genes
    elif last and not genes and (pops or kind != "compare" or BOTH.search(text)):
        x, y = last.x, last.y
    else:
        return
    group = next(iter(pops), last.lineage if last and not fresh else "all")
    return Query(x, y, group, kind, 0 if not last or fresh and genes else i)


def resolve(q, h):
    if not isinstance(q, str) or not isinstance(h, (list, tuple)) or len(q) > 300:
        return
    hist = h[-24:]
    if not any(
        isinstance(t, str)
        and len(t) <= 300
        and BOTH.search(t)
        and (TISSUE.search(t) or IDs.search(t))
        for t in [q] + [r.get("question") for r in hist if isinstance(r, dict)]
    ):
        return
    state = None
    for i, r in enumerate(hist):
        state = (
            match(r.get("question"), None if r.get("reset") else state, i)
            if isinstance(r, dict)
            else None
        )
    return match(q, state, len(hist))
