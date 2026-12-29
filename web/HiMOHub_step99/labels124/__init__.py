"""Exact public atlas class names for explicit screening and specificity requests."""

import re
from functools import wraps

# Prefer an exact, complete class over a contained word such as "blood".
# A slash belongs to the full official class. Its single constituents are not interchangeable.
ZH = {
    "Adipocytes": "脂肪细胞",
    "Astrocytes": "星形胶质细胞",
    "B cells": "B 细胞",
    "Basophils": "嗜碱性粒细胞",
    "Blood progenitors": "造血祖细胞",
    "Cardiomyocytes": "心肌细胞",
    "Cholangiocytes": "胆管细胞",
    "Chondrocytes": "软骨细胞",
    "Dendritic cells": "树突状细胞",
    "Endothelial cells": "内皮细胞",
    "Eosinophils": "嗜酸性粒细胞",
    "Epithelial cells": "上皮细胞",
    "Erythroid cells": "红系细胞",
    "Fibroblasts": "成纤维细胞",
    "Hepatocytes": "肝细胞",
    "Innate lymphoid cells": "固有淋巴细胞",
    "Mast cells": "肥大细胞",
    "Melanocytes": "黑色素细胞",
    "Mesothelial cells": "间皮细胞",
    "Microglia": "小胶质细胞",
    "Monocytes / macrophages": "单核细胞／巨噬细胞",
    "Mural cells": "血管壁细胞",
    "Natural killer cells": "自然杀伤细胞",
    "Neurons": "神经元",
    "Neutrophils": "中性粒细胞",
    "Odontoblasts": "成牙本质细胞",
    "Oligodendrocyte precursors": "少突胶质前体细胞",
    "Oligodendrocytes": "少突胶质细胞",
    "Other glia": "其他胶质细胞",
    "Plasma cells / plasmablasts": "浆细胞／浆母细胞",
    "Platelets / megakaryocytes": "血小板／巨核细胞",
    "Stellate cells": "星状细胞",
    "T cells": "T 细胞",
}
ALIASES = {
    "B cells": r"B\s*(?:淋巴)?细胞|B[ -]?cells?|B lymphocytes?",
    "T cells": r"T\s*(?:淋巴)?细胞|T[ -]?cells?|T lymphocytes?",
    "Dendritic cells": r"DCs?",
    "Natural killer cells": r"NK(?:[ -]?cells?|\s*细胞)?|natural killer",
    "Oligodendrocyte precursors": r"少突胶质细胞前体(?:细胞)?|OPCs?",
    "Cholangiocytes": r"胆管上皮细胞",
    "Innate lymphoid cells": r"先天淋巴细胞|ILCs?",
    "Plasma cells / plasmablasts": r"浆细胞和浆母细胞群",
    "Platelets / megakaryocytes": r"血小板和巨核细胞群",
}


def _token(label, cn):
    def en(word):
        base = re.escape(word).replace(r"\ ", r"\s+")
        return base + "?" if word.endswith("s") else base

    en_name = r"\s*[/／]\s*".join(en(w) for w in label.split(" / "))
    zh_name = r"\s*[/／]\s*".join(re.escape(w) for w in cn.split("／"))
    choices = [en_name, zh_name] + ([ALIASES[label]] if label in ALIASES else [])
    return re.compile("(?:" + "|".join(choices) + ")", re.I)


PATTERNS = {label: _token(label, cn) for label, cn in ZH.items()}
LATIN = re.compile("[A-Za-z0-9_]")
UNSAFE = re.compile(
    r"血浆(?:蛋白|中|样本|浓度)|浆膜|(?<![a-z0-9_])plasma\s+(?:protein|concentration|level|sample|membrane|marker|antibody|proteom)|(?:分别|各自|两类细胞|两种细胞|细胞间比较)|\b(?:separately|respectively)\b",
    re.I,
)


def extract(text, lineages):
    """Return (atlas name, unconsumed question). Empty means no class, None means ambiguous."""
    if not isinstance(text, str) or len(text) > 2000:
        return None, text
    if UNSAFE.search(text):
        return None, text
    items = []
    for name, rx in PATTERNS.items():
        for m in rx.finditer(text):
            i, j = m.span()
            if (i and LATIN.match(text[i]) and LATIN.match(text[i - 1])) or (
                j < len(text) and LATIN.match(text[j - 1]) and LATIN.match(text[j])
            ):
                continue
            items.append((i, -j, name))
    if not items:
        return "", text
    i, neg, name = min(items)
    j = -neg
    if name not in lineages or any(a < i or -b > j for a, b, _ in items):
        return None, text
    left, right = text[:i], text[j:]
    if re.search(r"[/／+＋−]\s*$", left) or re.match(r"\s*[/／+＋−]", right):
        return None, text
    return name, left + " " + right


def install(agent, finder117):
    """Only change the single-disease gene screen. Keep all other routing untouched."""
    if getattr(finder117, "_labels124", False):
        return
    original = finder117.parse
    classes = frozenset(agent.b.C["lineages"])

    @wraps(original)
    def parse(a, q):
        if not isinstance(q, str):
            return
        text = finder117.free86.normalize(q)
        if not finder117.GENES.search(text):
            return
        cell, rest = extract(text, classes)
        if cell is None:
            return
        # The original screen still enforces one disease, direction, controls, threshold,
        # valid tissue and complete consumption of the remaining text.
        result = original(a, rest)
        if not cell:
            return result
        if not result or result.get("cell") or result.get("level") != "all":
            return
        return dict(result, level="class", cell=cell)

    finder117.parse = parse
    finder117._labels124 = True
