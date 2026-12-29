"""Restricted, offline parser for broad donor-direction questions only.

A phrase left after the explicit vocabulary is removed is never treated as an
all-tissue or all-cell request. No conversation, data lookup, or inference here.
"""

from functools import lru_cache
import re
import unicodedata


def rx(pattern):
    return re.compile(pattern, re.I)


def latin(pattern):
    return r"(?<![a-z0-9_])(?:" + pattern + r")(?![a-z0-9_])"


FRAME = rx(
    latin(
        r"(?:which|what)(?: of the)?(?: human)?(?: inflammatory)? (?:diseases?|conditions?|diagnoses|disorders?)"
    )
    + r"|(?:哪(?:些|几种|几个|个|种|类)|什么)(?:人类)?(?:炎症性?|种)?(?:疾病|病种|病|诊断)"
)
EXTREME = rx(
    latin(
        r"highest|lowest|most|least|largest|smallest|strongest|weakest|maximum|minimum|top|rank\w*"
    )
    + r"|最[高低多少强弱大]|排名|排序"
)
UP = rx(
    latin(
        r"higher|more|up[ -]?regulated|up[ -]?regulation|increased?|elevated?|overexpressed|over[ -]?expression|higher[ -]expressed"
    )
    + r"|升高|上调|增加|增高|增多|高于|明显高|显著高|较高|更高|高表达"
)
DOWN = rx(
    latin(
        r"lower|less|down[ -]?regulated|down[ -]?regulation|decreased?|reduced?|underexpressed|under[ -]?expression"
    )
    + r"|降低|下降|下调|减少|减低|低于|明显低|显著低|较低|更低|低表达"
)
OTHER = rx(
    latin(
        r"not|without|except|excluding|neither|both|either|mutations?|predict\w*|treat\w*|risk|dose|negative|positive|unchanged|instead|non[- ]?significant|relative abundance|raw|adjusted|unadjusted|cutoff|percent|fold|detected|protein\w*|methyl\w*|bulk|microarray|plasma|serum|prevalence|correlat\w*|ratio|proportion\w*"
    )
    + r"|未见|并非|没有|非显著|不(?!同)|未|排除|同时|分别|均|都|抗体|药物|治疗|干预|比例|占比|检出|丰度|甲基化|血浆|血清|蛋白|倍数|阳性|阴性|校正前|原始|[<>≤≥%]"
)
HEALTH = rx(
    latin(
        r"(?:explicitly )?healthy(?: (?:controls?|donors?|subjects?|individuals?|participants?|people|volunteers?|reference(?: group)?))?"
    )
    + r"|(?:明确标注为?)?健康(?:对照组?|人群|个体|供者|志愿者|人|组)?"
)
CONTROL = rx(
    latin(r"(?:(?:original |matched )?study[ -])?(?:controls?|references?)(?: group[s]?)?")
    + r"|(?:各自)?(?:研究|原始研究|原研究|研究内)?(?:对照|参照)(?:组)?"
)
REVERSE = rx(
    latin(r"(?:controls?|donors?|references?) (?:have|show|are|express|exhibit|with)")
    + r"|(?:健康|对照|参照)(?:组|供者|人)?(?:中|内|比|较|相较|的|表达|更高|更低)"
)
SITE = {
    "PBMC": r"PBMCs?|peripheral blood mononuclear cells?|外周血单个核细胞|外周血单个核",
    "Leukocytes": r"white blood cells?|leu[ck]ocytes?|白细胞",
    "Blood": r"(?:whole |peripheral )?blood|外周血|全血|血液|血(?=[中里])",
    "Skin": r"skin|cutaneous|皮肤",
    "Colon": r"colonic|colon|结肠(?!炎)",
    "Rectum": r"rectum|rectal|直肠",
    "Ileum": r"ileum|ileal|回肠",
    "Duodenum": r"duodenum|duodenal|十二指肠",
    "Lung": r"lungs?|pulmonary tissue|肺(?:部|脏)?",
    "Bronchus": r"bronchus|bronchi|bronchial|支气管",
    "Nose": r"nose|nasal|鼻腔",
    "Gingiva": r"gingiva(?:l)?|gums?|牙龈",
    "Periodontium": r"periodontium|periodontal tissue|牙周组织",
    "Synovial_fluid": r"synovial fluid|关节液|滑液",
    "Synovium": r"synovium|synovial membrane|synovial tissue|滑膜",
    "CSF": r"CSF|cerebrospinal fluid|脑脊液",
    "Cortex": r"(?:brain |cerebral )?cortex|大脑皮层|脑皮质",
    "White_matter": r"white matter|脑白质",
    "Brain": r"brain|大脑|脑",
    "Kidney": r"kidneys?|renal|肾脏?",
    "Liver": r"liver|hepatic|肝脏?",
    "Heart": r"heart|cardiac|心脏",
    "Endometrium": r"endometrium|endometrial|子宫内膜",
    "Salivary": r"salivary|labial gland|唇腺",
}
CELLS = {
    "T cells": r"T[ -]?cells?|T淋巴细胞|T细胞",
    "B cells": r"B[ -]?cells?|B淋巴细胞|B细胞",
    "Natural killer cells": r"NK细胞|自然杀伤细胞|(?:natural killer|NK)(?:[ -]?cells?)?",
    "Neutrophils": r"neutrophils?|中性粒细胞",
    "Dendritic cells": r"dendritic cells?|树突状细胞",
    "Mast cells": r"mast cells?|肥大细胞",
    "Epithelial cells": r"epithelial cells?|上皮细胞",
    "Endothelial cells": r"endothelial cells?|内皮细胞",
    "Fibroblasts": r"fibroblasts?|成纤维细胞",
    "Monocytes / macrophages": r"monocytes? */ *macrophages?|单核细胞 */ *巨噬细胞",
    "Microglia": r"microglia|小胶质细胞",
    "Hepatocytes": r"hepatocytes?|肝细胞",
    "Astrocytes": r"astrocytes?|星形胶质细胞",
}


# Parenthesized alternatives must stay intact. Use the same ASCII boundaries on full tokens.
def vocab(mapping):
    return [(key, rx(latin(pattern))) for key, pattern in mapping.items()]


SITES = vocab(SITE)
CLASSES = vocab(CELLS)
FILL = rx(
    latin(
        r"in|of|the|among|across|for|to|relative|from|than|vs\.?|versus|compare[ds]?|with|against|between|as|a|an|at|do|does|is|was|are|were|be|did|has|have|show(?:s|ed)?|showing|display(?:s|ed)?|exhibit(?:s|ed)?|found|gene|transcript|RNA|mRNA|expression|express(?:es|ed)?|levels?|tissues?|samples?|patients?|cases?|significantly|significant|differential|differentially|list|please|tell me|only|can you|can|you|donor[ -]level|up|down"
    )
    + r"|请问|请列出|请告诉我|请|相较于?|相对于?|相比于?|比较|研究|相对|较|比|存在|显著性?|明显|差异|表达量?|水平|基因|转录本|组织|样本|供者层面|患者|病例组?|哪些|出现|表现为|呈现|呈|显示|[在中的有于与仅里看内为吗是较]|[\\s?？.。,，:：!！、;；()]"
)


def _find(text, pairs):
    keys = []
    for key, pattern in pairs:
        if pattern.search(text):
            text = pattern.sub(" ", text)
            keys.append(key)
    return text, keys


@lru_cache(maxsize=2)
def _names(views):
    # Longest match first. A marker/tissue inside a curated subtype is part of
    # its name, not a second gene or an additional anatomical restriction.
    pairs = {(r["label"], r["level"]) for r in views.models.values() if r["level"] != "all"}
    return sorted(
        ((name.casefold(), name, level) for name, level in pairs), key=lambda x: -len(x[0])
    )


def parse(agent, q):
    if not isinstance(q, str):
        return None
    text = " ".join(unicodedata.normalize("NFKC", q).replace("‑", "-").replace("–", "-").split())
    if not FRAME.search(text) or EXTREME.search(text):
        return None
    text = FRAME.sub(" ", text)
    zh = bool(re.search("[一-鿿]", q))

    def err(z, en):
        return {"error": z if zh else en}

    generic = err(
        "请指定一个基因和一种比较方向，可限定一个取材部位及一种细胞。",
        "Specify one gene and one direction. You can select one tissue and one cell population.",
    )
    up, down = bool(UP.search(text)), bool(DOWN.search(text))
    if not up and not down:
        if not (HEALTH.search(text) or CONTROL.search(text)):
            return None
        up = bool(re.search("高(?!血)", text))
        down = "低" in text
        if not up and not down:
            return None
        text = re.sub("高|低", " ", text)
    if up and down or len(text) > 250:
        return generic
    if not (HEALTH.search(text) or CONTROL.search(text)) and re.search(
        "高表达|低表达|较高|较低", text
    ):
        return None
    level, cell = "all", ""
    folded = text.casefold()
    for key, name, kind in _names(agent.views71):
        if key not in folded:
            continue
        masked, count = rx(latin(re.escape(name))).subn(" ", text)
        if not count:
            continue
        if cell or count > 1:
            return generic
        text, folded, level, cell = masked, masked.casefold(), kind, name
    if (
        REVERSE.search(text)
        or OTHER.search(text)
        or rx(
            latin(r"(?:in|among|for) (?:healthy|study )? ?(?:controls?|donors?|reference groups?)")
            + r"|(?:对照|参照)(?:组)?(?:高于|低于|上调|下调|升高|降低)病例"
        ).search(text)
    ):
        return generic
    work = HEALTH.sub(" ", text)
    category = "healthy" if work != text else "control"
    if category == "healthy" and CONTROL.search(work):
        return generic
    work = CONTROL.sub(" ", work)
    work = UP.sub(" ", DOWN.sub(" ", work))
    work = re.sub(r"([TB]|NK) *(淋巴)?细胞", r"\1\2细胞", work, flags=re.I)
    work, sites = _find(work, SITES)
    if len(sites) > 1 or rx(latin("gut|intestinal?|intestines?|airways?") + "|肠道|气道").search(
        work
    ):
        return err(
            "请指定一个取材部位，例如结肠或回肠。",
            "Specify one anatomical site, such as colon or ileum.",
        )
    work, pops = _find(work, CLASSES)
    if len(pops) > 1 or pops and cell:
        return generic
    if pops:
        level, cell = "class", pops[0]
    route = agent.route(work)
    if route["diseases"] or route["accessions"] or route["programs"] or route["probes"]:
        return generic
    if route["populations"] or route.subtypes:
        return err(
            "请指定一个图谱细胞大类或完整亚群名。",
            "Specify one atlas cell type or the full subtype name.",
        )
    if len(route["genes"]) != 1:
        return (
            err("请指定一个有效的人类基因符号。", "Specify one human gene symbol.")
            if not route["genes"]
            else generic
        )
    gene = route["genes"][0]
    alias = {"IFNG": r"IFN[ -]?(?:gamma|γ)", "TNF": r"TNF[ -]?(?:alpha|α)"}.get(gene, "")
    symbol = rx(latin(re.escape(gene) + (("|" + alias) if alias else "")))
    if not symbol.search(work):
        return generic
    work = FILL.sub(" ", symbol.sub(" ", work))
    if work.strip():
        return err(
            "请核对取材部位、细胞类型和参照组。可选一个部位，与研究对照或健康对照比较。",
            "Check the tissue, cell type and reference. Use one site and either study or healthy controls.",
        )
    return dict(
        gene=gene,
        category=category,
        site=sites[0] if sites else "",
        level=level,
        cell=cell,
        direction="higher" if up else "lower",
    )
