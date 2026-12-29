"""Small study-scoped grammar. Replay only consecutive, compatible user questions."""

from dataclasses import dataclass
import re

PROJECTS = ("GSE206391", "GSE202011")
STATES = ("lesional", "nonlesional")
GENES = ("S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "MISSING322")
DX = {
    "Psoriatic arthritis": (
        "银屑病关节炎",
        "PsA",
        r"银屑病(?:性)?关节炎|关节病型银屑病|psoriatic arthritis|(?<![A-Za-z])PsA(?![A-Za-z])",
    ),
    "Psoriasis": (
        "银屑病",
        "PsO",
        r"银屑病(?!性?关节炎)|牛皮癣|psoriasis|(?<![A-Za-z])PsO(?![A-Za-z])",
    ),
    "Atopic dermatitis": (
        "特应性皮炎",
        "AtD",
        r"特应性皮炎|特应性湿疹|atopic dermatitis|(?<![A-Za-z])AtD(?![A-Za-z])",
    ),
    "Lichen planus": ("扁平苔藓", "LP", r"扁平苔藓|lichen planus|(?<![A-Za-z])LP(?![A-Za-z])"),
}
COVER = {
    "Psoriasis": PROJECTS,
    "Psoriatic arthritis": PROJECTS[1:],
    "Atopic dermatitis": PROJECTS[:1],
    "Lichen planus": PROJECTS[:1],
}


def rx(expr):
    return re.compile(expr, re.I).search


RESET = rx(
    r"新话题|重新开始|换个话题|无关问题|忘掉|忽略|重置|reset|new (?:topic|chat|question)|start over|ignore previous"
)
BLOCK = rx(
    r"单细胞|细胞类型|细胞群|蛋白|芯片|药物|治疗|临床|预后|严重|机制|因果|干预|用药|诊断|对照组|健康|组织损伤|斑块|牙龈|结肠|肠道|滑膜|血液|口腔|肺|肾|脑|甲基化|基因集|富集|转录因子|细胞通讯|共定位|亚群|细胞比例|上皮|巨噬|中性粒|差异表达|拟时序|上传|设计|女性|男性|年龄|儿童|成年|仅限|排除|去掉|删掉|除外|随访|前后|反向|调换|交换|非皮损\s*(?:减|相比于|[-−])\s*皮损|仅.*供者[0-9]|[<>=≤≥]|(?<![a-z])(?:single[- ]?cells?|scRNA|snRNA|proteins?|proteomic\w*|microarray|chip|drug\w*|trials?|clinical|dose|therapy|treated|treatment\w*|healthy|controls?|atac|age|sex|women|men|female|male|biomarkers?|blood|colon|gut|ileum|lung|kidney|oral|serum|plasma|joint|synovi\w*|methyl\w*|bulk\w*|ibd|uc|cd|ra|sle|modules?|pathways?|design|colocali\w*|cells?|neutrophils?|communication|site-specific|macrophages?|epithelial|enrichment|caus\w*|pseudotime|exclud\w*|remove|ignore|except|pregnan\w*|before|after|longitudinal|diagnos\w*|predict\w*|mechanism\w*|reverse|swap|flip|upload)(?![a-z])"
)
DATA = re.compile(
    r"(?<![a-z0-9])(?:GS[EM]\d+|SR[AP]\d+|PRJ[A-Z]+\d+|E-MTAB-\d+|S206391-\d+)(?![a-z0-9])", re.I
)
GENE = re.compile(r"(?<![a-z0-9_-])(?:" + "|".join(GENES) + r")(?![a-z0-9_-])", re.I)
MARKER = re.compile(
    r"(?<![a-zA-Z0-9_-])(?:[a-zA-Z][a-zA-Z0-9_-]*\d[a-zA-Z0-9_-]*|[A-Z][A-Z-]{1,20})(?![a-zA-Z0-9_-])"
)
SAFE = set(
    "RNA VISIUM I IN TO AD LP PSO PSA ATD ST ID VS AND OR BOTH P Q BH FDR NA GEO SAMPLES SECTIONS MORAN RATE DONORS".split()
)
CONTEXT = rx(r"空间|皮损|切片|病灶|斑块|moran|spatial|visium|lesion|sections?|slides?")
DETECTION = rx(
    r"检出|阳性|检测率|频率|占比|detect\w*|positive|frequenc\w*|prevalence|expressing spots?"
)
MORAN = rx(
    r"聚集|聚类|空间分布|自相关|成团|莫兰|moran|cluster\w*|autocorrelat\w*|aggregat(?:ion|ed)"
)
DONOR = rx(
    r"几个(?:人|患者)|几位|供者|患者数|多少人|独立个体|人数|配对|重复|合并|汇总|donors?|patients?|people|individuals?|participants?|paired|pairing|pairs?|replicates?|repeats?"
)
SECTIONS = rx(
    r"仅看切片|只看切片|仅按切片|按切片|切片层|切片中位数|unpaired|section[- ]level|section medians?|sections? only"
)
CROSS = rx(
    r"跨(?:研究|队列|项目|数据集)|两个(?:研究|项目|队列|数据集)|另(?:一)?(?:个|项|组)?(?:研究|队列|项目|数据集)|两项|两组数据|复现|其它研究|其他研究|另一批|(?:both|two|another|other|across|second|independent) (?:spatial )?(?:cohorts?|studies|study|datasets?|projects?)|cross[- ]study|replicat(?:e|ed|ion)\b"
)
COMBINE = rx(
    r"也.*(?:对比|比较)|放一起|放在一起|一起看|加上|和.*(?:比|相比)|与.*(?:比|相比)|compare (?:it|this|that) (?:with|to)|add (?:the )?GSE"
)
COMPARE = rx(
    r"方向|是否一致|结论|怎么看|区别|差(?:值|异)|哪一组|为什么|怎么理解|同时|上升|升高|谁高|更高|比较|对比|证据|复核|解释|趋势|direction|conclusion|difference|higher|same trend|compare|consistent|increase|evidence|interpret"
)
INFERENCE = rx(r"显著|统计学|假设检验|[PpQq]\s*值|significan|p[- ]?value|q[- ]?value|\bFDR\b")
OTHER = rx(r"其他疾病|其它疾病|疾病都|所有疾病|全部病种|all diseases|other diseases")
BOTH = rx(r"两个指标|两种指标|都看|两个都|both (?:metrics|measures|outcomes)")


@dataclass(frozen=True)
class Request:
    projects: tuple
    disease: str
    genes: tuple
    metrics: tuple
    level: str
    infer: bool = False
    needs: str = ""


def choose(q, prior):
    if not isinstance(q, str) or not 1 <= len(q) <= 256 or RESET(q) or BLOCK(q) or OTHER(q):
        return
    from research68 import blocked

    if blocked(q):
        return
    q = re.sub(r"(?i)(?<![a-z0-9])S100A8\s*(?:/|和|与|、|and)\s*A9(?![a-z0-9])", "S100A8 S100A9", q)
    ids = tuple(dict.fromkeys(t.upper() for t in DATA.findall(q)))
    if any(t not in PROJECTS for t in ids):
        return
    dxs = [name for name, (_, _, pattern) in DX.items() if rx(pattern)(q)]
    if len(dxs) > 1:
        return
    genes = tuple(dict.fromkeys(t.upper() for t in GENE.findall(q)))
    remainder = GENE.sub(" ", DATA.sub(" ", q))
    # Do not answer about the old marker after an unrecognised replacement or a new topic.
    if any(t.upper() not in SAFE for t in MARKER.findall(remainder)):
        return
    if (
        not genes
        and re.search(
            r"(?:改成|换成|换为|改为|switch (?:the gene )?to|change (?:the gene )?to)\s*[A-Za-z]{2,}",
            remainder,
            re.I,
        )
        and not (MORAN(q) or DETECTION(q) or dxs)
    ):
        return
    if not prior and not (ids or (dxs and CONTEXT(q))):
        return
    detect, moran, donor = bool(DETECTION(q)), bool(MORAN(q)), bool(DONOR(q))
    both = BOTH(q)
    if not (
        ids
        or genes
        or dxs
        or donor
        or detect
        or moran
        or CROSS(q)
        or both
        or INFERENCE(q)
        or SECTIONS(q)
        or COMPARE(q)
    ):
        return
    if not prior and not (genes or donor or detect or moran or CONTEXT(q)):
        return
    if not prior and ids and not (CONTEXT(q) or dxs or donor or detect or moran):
        return
    dx = dxs[0] if dxs else prior.disease if prior else ""
    explicit = bool(ids and dxs and genes)
    if not genes and prior:
        genes = prior.genes
    if not dx:
        pending = (
            ("detection", "moran")
            if detect and moran
            else ("detection",)
            if detect
            else ("moran",)
            if moran
            else ()
        )
        return Request(ids, "", genes, pending, "donors" if donor else "default", needs="disease")
    if len(genes) > 2:
        return Request(ids, dx, (), (), "default", needs="shorten")
    if len(ids) > 1:
        active = ids
    elif CROSS(q) or (ids and prior and COMBINE(q)):
        active = PROJECTS
    elif ids:
        active = ids
    elif prior and prior.projects and (not dxs or dx == prior.disease or not prior.disease):
        active = prior.projects
    else:
        active = COVER[dx]
    if any(t not in COVER[dx] for t in active):
        return Request(active, dx, genes, (), "default", needs="coverage")
    if prior and prior.needs == "disease" and prior.level == "donors" and not (detect or moran):
        donor = True
    if not genes and not donor:
        return Request(active, dx, (), (), "default", needs="gene")
    if both or (detect and moran):
        metrics = ("detection", "moran")
    elif detect or moran:
        metrics = ("detection",) if detect else ("moran",)
    elif prior and prior.metrics and not explicit:
        metrics = prior.metrics
    else:
        metrics = ("detection", "moran")
    level = (
        "sections"
        if SECTIONS(q)
        else "donors"
        if donor and not (detect or moran or both)
        else "default"
    )
    return Request(active, dx, genes, metrics, level, bool(INFERENCE(q)))


def resolve(q, history):
    cur = None
    start = 0
    for i, turn in enumerate(history[-24:], max(0, len(history) - 24) + 1):
        if not isinstance(turn, dict):
            cur = None
            continue
        prev = turn.get("question", "")
        if turn.get("reset"):
            cur = None
        if cur is None:
            start = i
        cur = choose(prev, cur)
    return choose(q, cur), start if cur else 0
