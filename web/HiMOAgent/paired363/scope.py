"""Resolve the location comparison only when its source, site and contrast are supported."""

import re
from donors358 import scope as old
from dataclasses import dataclass

SHAPE = re.compile(
    r"配对|同一(?:位)?供者|同一个人|同一患者|同人|炎症区|邻近|相邻|(?<![a-z])(?:pair(?:s|ed|ing)?|within[ -]donor|adjacent|inflamed|regional)(?![a-z])",
    re.I,
)
NO_PAIR = re.compile(r"非炎症|非炎性|非发炎|无炎症|未发炎|non[ -]?inflamed|uninflamed", re.I)
SWAP = re.compile(
    r"(?:相邻|邻近|adjacent).{0,15}(?:相比|与|和|对比|比|减|vs\.?|versus|minus).{0,8}(?:炎症|inflamed)|交换|反向|调换|反过来|reverse|swap",
    re.I,
)
EXCLUDE = re.compile(
    r"血液|外周血|结肠|血清|血浆|肺|肠癌|结直肠|直肠|直肠炎|纤维化|治疗|药|用量|诊断|预后|蛋白|严重|分级|分层|病理|通路|细胞类型|亚群|上皮|免疫细胞|巨噬|单核|中性粒|基质|淋巴|成纤维|树突|[TB]细胞|细胞比例|空间|病因|药物|校正.*(?:年龄|性别)|[<>≥≤]|(?<![a-z])(?:CD[348][+]|therapy|drugs?|prot\w+|clinical|colon|colonic|rectal|duoden\w+|sigmoid|cancer|plasma|blood|serum|survival|controls? only|severity|stage|male|female|age|sex|surgery|treat\w+|anti|post|subtypes?|epitheli\w*|myeloid|macrophages?|monocytes?|lymphocytes?|dendritic|fibroblasts?|endothel\w+|neutrophils?|[TB][ -]?cells?|biologics?|spatial|histolog\w+|pathways?|bulk|smok\w+|methyl\w+|UC|IBD|RA|COPD|PsO|SSc)(?![a-z])",
    re.I,
)
OVERALL = re.compile(
    r"^(?:改回|回到|只看|切回|看)?(?:原模型|病例对照|总体比较|总体模型|健康对照|overall(?: model| comparison)?|(?:back to |only )?(?:healthy controls|original model))[。？.?!！\s]*$",
    re.I,
)
FOLLOW = re.compile(
    r"^(?:换成|改成|看|只看|那么|再看|还有|what about |how about |switch to |show |and )?\s*([a-z0-9][a-z0-9_.-]{0,59}?)\s*(?:怎么[样说]|呢|如何|instead)?[？?。.!！]*$",
    re.I,
)
GENERIC = re.compile(
    r"^(?:多少对|几对|结果如何|有多少对|显著吗|多少人|有几个人|有多少人|看配对|数据来源|有多少位供者|how many pairs|how many donors|paired results|significant|what about paired donors)[？?。.!！]*$",
    re.I,
)


@dataclass(frozen=True)
class State:
    gene: str
    kind: str
    origin: int = 0


def step(q, prior, i):
    from research68 import blocked

    if not isinstance(q, str) or not 0 < len(q) < 240 or blocked(q):
        return
    if old.RESET.match(q):
        q = old.RESET.sub("", q)
        prior = None
    region = bool(SHAPE.search(q))
    ids = {k.upper() for k in old.IDs.findall(q)}
    if ids - {"GSE266616"} or EXCLUDE.search(q) or SWAP.search(q):
        return
    explicit = bool(ids or old.D["CD"](q) and old.T["Ileum"](q))
    if not explicit and not prior:
        return
    if re.search(
        r"(?i)肝|肾|直肠|血中|血液|胃|小鼠|回盲|直肠|其他项目|其他研究|多项研究|跨研究|跨队列|跨疾病|排除|合并|去掉|去除|匹配其他|共定位|因果|药物|性别|年龄|组织学|用药|因为什么|多个研究|多个队列|机理|机制|colocaliz|cohort[s]|other studies|other projects|other sites|meta.anal|exclude|cau[sz]e|mechanism|circulat|blood|colitis|liver|kidney|brain|lung|stomach|skin",
        q,
    ):
        return
    if any(r(q) for dx, r in old.D.items() if dx != "CD"):
        return
    if prior and prior.gene and prior.kind == "paired" and OVERALL.fullmatch(q):
        return State(prior.gene, "back", i)
    if not region:
        if prior and prior.kind == "paired" and not explicit:
            m = FOLLOW.fullmatch(q)
            if m and m[1].upper() not in old.SKIP and m[1].upper() in old._genes():
                return State(m[1].upper(), "paired", i)
            if GENERIC.fullmatch(q):
                return State(prior.gene, "paired", i)
        prev = old.Scope("CD", "Ileum", prior.gene) if prior else None
        s = old.parse(q, prev, i)
        if s and (s.dx, s.site) == ("CD", "Ileum") and s.control != "study":
            return State(s.gene, "overall", s.origin)
        return
    if NO_PAIR.search(q):
        if re.search(r"邻近|相邻|adjacent", q, re.I):
            return
        return State("", "noninflamed", 0 if explicit else i)
    if re.search(r"^(?:.*(?:哪些|所有|全部|全基因|which genes|all genes))", q, re.I):
        return
    rest = old.IDs.sub(" ", q)
    rest = re.sub(
        r"(?i)(?<![a-z0-9])(?:CD|crohn(?:[’']?s)?|log2fc|log2|RNA|FDR|BH|GEO|CI|GSE|vs|what|is|how|in|from|the|of|for|with|and|or|do|show|these|paired|gene|donors?|expression|ileal|ileum|adjacent|inflamed|regional|tissue|compare|terminal|pairs?|this|difference|model|site|case|significance|healthy|controls?)(?![a-z0-9])",
        " ",
        rest,
    )
    terms = set()
    for tok in old.TOK.findall(rest):
        g = tok.strip(".")
        if (
            g.isupper()
            or any(x.isdigit() for x in g)
            or g.upper() in old._genes()
            and g.upper() not in old.SKIP
        ):
            terms.add(g.upper())
    if len(terms) > 1:
        return
    if terms:
        gene = terms.pop()
        if gene not in old._genes():
            return
    elif prior and prior.gene:
        gene = prior.gene
    else:
        return
    return State(gene, "paired", 0 if explicit and not prior else i)


def resolve(q, h):
    if not isinstance(q, str) or len(q) >= 240 or not isinstance(h, (list, tuple)):
        return
    history = h[-24:]

    def topic(t):
        return isinstance(t, str) and (
            "GSE266616" in t.upper() or old.D["CD"](t) and old.T["Ileum"](t)
        )

    if not topic(q) and not any(topic(t.get("question")) for t in history if isinstance(t, dict)):
        return
    cur = None
    for i, t in enumerate(history, len(h) - len(history)):
        if not isinstance(t, dict):
            cur = None
            continue
        cur = step(t.get("question"), None if t.get("reset") else cur, i)
    return step(q, cur, len(h))
