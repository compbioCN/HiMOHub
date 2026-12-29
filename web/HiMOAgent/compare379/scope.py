"""Constrain the two regional contrasts to their own provenance."""

from dataclasses import dataclass
import re
from donors358 import scope as d
from paired363 import scope as ileum
from explain368 import advance


def rx(x):
    return re.compile(x, re.I).search


ACCESS = "GSE134809"
OTHER = "GSE266616"
RESECT = rx(
    r"切除|固有层|受累区|resection|involv\w* (?:vs|and|or|minus|versus) uninvolv|lamina propria"
)
CROSS = rx(
    r"另一(?:个|项|批|组)?(?:回肠)?(?:研究|数据|队列)|两个?(?:研究|队列)|两(?:项|个|组|批|个回肠|项回肠)(?:研究|队列|项目)|跨(?:队列|研究)|另一个回肠|(?:another|both|second|two|other) (?:ileal |ileum |paired )*(?:stud\w+|cohorts?|dataset\w*)|across (?:ileal )?(?:cohorts|studies)|cross.study"
)
CHECK = rx(
    r"敏感性|原始计数|重新量化|原始 GEO|技术版本|只看v2|稳健|GEO 计数|v[12]|GEO (?:raw )?counts|sensitivity|robust|quantif"
)
LIB = rx(
    r"排除.*(?:那一对|哪一对|一对|M08|谁)|文库|M08|样本.*(?:问题|冲突)|librar(?:y|ies)|exclude\w* (?:a|one|which) pair|which (?:pair|donor) (?:was|did)|sample matching"
)
SCOPE = rx(
    r"同一批|独立(?:队列|研究|样本|供者)|健康(?:人|供者|对照)|什么对照|对照.*(?:一样|谁|什么)|几(?:个|项|组|批)(?:独立|研究|队列)|几个来源|配对来源|来源.*独立|independent (?:cohorts?|stud\w*|donors?|replicates?)|same (?:samples|patients|donors|cohort|controls)|what controls|healthy controls|how many (?:studies|cohorts|sources)"
)
BAD = rx(
    r"临床|诊断|治疗|活动度|严重|预后|随访|复发|年龄|性别|回盲|结肠|肺|血|皮肤|蛋白|甲基|空间|拟时序|基因集|通路|双阳|相关性|小鼠|[TB]\s*细胞|中性粒|巨噬|单核|上皮|淋巴|成纤维|浆细胞|树突|内皮|细胞(?:比例|亚群|类型|组成)|留一|交换|反过来|未受累(?:区|组织)?(?:相对|比|减|对比|与)受累|\b(?:UC|IBD|RA|PsO|CD[348]|MS|SSc|COPD|mouse|mice|age|sex|severe|severity|response|outcomes?|relapse|clinical|treat\w*|serum|plasma|blood|skin|colon|colonic|lung|liver|prote\w*|spatial|reverse|methyl\w*|fibroblasts?|macrophages?|monocytes?|epitheli\w*|neutrophils?|[BT][ -]cells?|lymphocytes?|dendritic|cell (?:types?|proportions?|composition)|uninvolved (?:vs|minus|versus) involved|swap|leave.one|correlat\w*|enrich\w*)\b"
)


@dataclass
class State:
    gene: str
    task: str
    origin: int
    new: bool


def step(q, last, i):
    from research68 import blocked

    if not isinstance(q, str) or not 0 < len(q) <= 240 or blocked(q):
        return
    if d.RESET.match(q):
        last = None
        q = d.RESET.sub("", q)
    ids = {s.upper() for s in d.IDs.findall(q)}
    if ids - {ACCESS, OTHER} or BAD(q) or any(f(q) for dx, f in d.D.items() if dx != "CD"):
        return
    context = bool(
        ACCESS in ids
        or (RESECT(q) or CROSS(q))
        and (OTHER in ids or d.D["CD"](q) and d.T["Ileum"](q) or last)
    )
    if not context and (not last or not last.new):
        seed = advance(q, None, i)
        if seed and seed.gene:
            return State(seed.gene, "seed", i, False)
        return
    if not context and ids:
        return
    text = d.IDs.sub(" ", q)
    text = re.sub(
        r"(?i)(?<![a-z0-9])(?:M08|10x|v[12]|RNA|GEO|CD|HCA|BH|FDR|log2FC|QC|TSV|CI|P|Q|VS|DEG)(?![a-z0-9])",
        " ",
        text,
    )
    terms = {
        x.rstrip(".").upper()
        for x in d.TOK.findall(text)
        if x.rstrip(".").upper() not in d.SKIP
        and (x.rstrip(".").isupper() or any(c.isdigit() for c in x))
    }
    if len(terms) > 1 or terms and next(iter(terms)) not in d._genes():
        return
    if (
        not terms
        and (switch := ileum.FOLLOW.fullmatch(text))
        and switch[1].upper() in d._genes()
        and switch[1].upper() not in d.SKIP
    ):
        terms = {switch[1].upper()}
    gene = next(iter(terms), last.gene if last else "")
    origin = 0 if not last or context and terms and ACCESS in ids else i
    if LIB(q):
        return State(gene, "library", origin, True)
    if SCOPE(q):
        return State(gene, "scope", origin, True)
    if CHECK(q) and gene:
        return State(gene, "checks", origin, True)
    if gene and (
        context
        or terms
        or CROSS(q)
        or rx(r"同向|一致|方向|显著|同一个基因|same direction|both significant|agree")(text)
    ):
        return State(gene, "compare", origin, True)
    if context and not gene and (RESECT(q) or CROSS(q)):
        return State("", "scope", origin, True)


def resolve(q, h):
    if not isinstance(q, str) or not isinstance(h, (tuple, list)) or len(q) > 240:
        return
    hist = h[-24:]
    tests = [q] + [r.get("question") for r in hist if isinstance(r, dict)]
    if not any(
        isinstance(t, str) and len(t) <= 240 and (ACCESS in t.upper() or RESECT(t) or CROSS(t))
        for t in tests
    ):
        return
    prev = None
    for i, r in enumerate(hist, len(h) - len(hist)):
        prev = (
            step(r.get("question"), None if r.get("reset") else prev, i)
            if isinstance(r, dict)
            else None
        )
    s = step(q, prev, len(h))
    if s and s.new:
        return s
