"""Answer per-population screening questions from two reviewed public models."""

import re
from dataclasses import dataclass
from skin342 import route as base
from agreement348 import PAIRS


def rx(x):
    return re.compile(x, re.I)


GENES = rx(
    r"(?:哪些|多少|几个|所有|共同|全部|这些|几个|同向的|差异|共有|一批|受检|新增|候选|的).{0,16}基因|基因.{0,10}(?:多少|哪些|几种|交集|列表)|\bgenes\b|\bgene (?:list|overlap)\b"
)
SAME = rx(
    r"同向|均上调或均下调|方向.{0,3}一致|一致.{0,4}方向|相同方向|same direction|concordant|directions? agree"
)
ANY = rx(
    r"不限(?:阈值|显著性)|不看显著|不设阈值|只看方向|仅看方向|without (?:a |any )?(?:cutoff|threshold)|direction only|regardless of significance"
)
PV = rx(
    r"原始\s*P|未校正|只看\s*P(?![a-z0-9])|放宽|(?<![a-z])p\s*(?:<|值|value)|raw p|nominal p|unadjusted p"
)
QV = rx(r"BH|FDR|校正|显著|significant|adjusted|(?<![a-z])q(?:\s*<|值|\b)")
ADDED = rx(r"新增|多出|额外|additional|extra genes|how many more|added")
COMPARE = rx(r"两(?:个|项|边|份)|跨研究|跨队列|both|two (?:studies|cohorts)|across|共同|两者|重叠")
THRESH = rx(
    r"(?<![a-z])(?:p|q|fdr)(?:\s*(?:值|values?))?\s*(?:<|小于|低于)\s*(?:0?\.0[5]0*|5%)(?![\d.])"
)
BAD = rx(
    r"[<≥≤>]|0?\.\d|百分|治疗后|治疗组|周后|疗效|汇总效应|合并效应|合并显著|合并检验|meta.analysis|补充样本|未治疗|疾病对照|特异性|富集|未用药|fold.change\s*[=:]|fold.change cutoff|significant in either|either study|only one study|非配对|仅一项|只在一项|只有一个|不一致|方向相反|discordant|opposite|do not agree|exclude|排除|去掉|无显著"
)
EDIT = rx(
    r"改|换|那|看|比较|再来|呢|结果|换回|those|these|what about|how about|instead|only|switch|show|compare"
)
EXPLICIT = rx(r"单细胞|伪批量|供者|donor|pseudobulk|scRNA|single.cell")


@dataclass(frozen=True)
class Query:
    dx: str
    cell: str
    metric: str
    origin: int
    issue: str = ""


def parse(q, prior, idx):
    if not isinstance(q, str) or not 0 < len(q) <= 250:
        return
    if base.RESET.match(q):
        prior = None
        q = base.RESET.sub("", q, 1)
    from research68 import blocked

    if (
        blocked(q)
        or base.BAD.search(q)
        or base.other(q)
        or base.LATER.search(q)
        or base.SWAP.search(q)
    ):
        return
    genes = GENES.search(q)
    prev = isinstance(prior, Query)
    recognized = bool(
        genes and (COMPARE.search(q) or SAME.search(q) or QV.search(q) or PV.search(q))
    )
    if not recognized and not prev and not (prior and genes):
        return
    dxs = [k for k, r in base.DX.items() if r.search(q)]
    cells = [k for k, r in base.POP.items() if r.search(q)]
    if "PI16" in cells and "Fibroblast" in cells:
        cells.remove("Fibroblast")
    if len(dxs) > 1 or len(cells) > 1 or base.BOTH.search(q):
        return
    if not prior and (not dxs or not cells or not (COMPARE.search(q) or EXPLICIT.search(q))):
        return
    if (
        not recognized
        and not genes
        and not (
            PV.search(q)
            or QV.search(q)
            or ADDED.search(q)
            or ANY.search(q)
            or SAME.search(q)
            or cells
            and (EDIT.search(q) or len(q.strip()) < 24)
        )
    ):
        return
    if prior and getattr(prior, "project", "") and not COMPARE.search(q):
        return
    dx = dxs[0] if dxs else prior.dx
    cell = cells[0] if cells else prior.cell if prior else None
    if (dx, cell) not in PAIRS:
        return
    if (base.HEALTH.search(q) and dx == "PsO") or (base.NONLES.search(q) and dx == "SSc"):
        return
    ids = set(e.upper() for e in base.ACC.findall(q))
    if ids and ids != {p for p, d in base.DATA.items() if d == dx}:
        return
    rest = THRESH.sub(" ", base.ACC.sub(" ", q))
    for pat in (*base.POP.values(), *base.DX.values()):
        rest = pat.sub(" ", rest)
    if re.search(
        r"(?i)(?<!均)上调|(?<!均)下调|(?<!均)升高|(?<!均)降低|only higher|only lower|upregulated|downregulated|^均上调$|未达|未通过|不显著|非显著|not significant",
        rest,
    ) or BAD.search(rest):
        return Query(dx, cell, "", 0, "filter") if genes or prev else None
    for word in base.WORD.findall(rest):
        s = word.rstrip(".")
        if s.upper() in base.STOP or s.upper() in (
            "FDR",
            "BOTH",
            "ADJ",
            "BH",
            "VS",
            "DEGS",
            "FC",
            "TWO",
            "Q-VALUE",
            "P-VALUE",
        ):
            continue
        if any(ch.isdigit() for ch in s) or s.isupper() and s in base.studies342.RNA._index()[0]:
            return
    if ANY.search(q):
        key = "same"
    elif ADDED.search(q):
        key = "p_only"
    elif PV.search(q):
        key = "p"
    elif QV.search(q):
        key = "q"
    elif SAME.search(q):
        key = "same"
    elif prev and not (dxs and genes):
        key = prior.metric
    else:
        key = "q"
    return Query(dx, cell, key, idx if prior and dx == prior.dx else 0)


def resolve(q, h):
    if not base.possible(q, h):
        return
    cur = None
    for i, turn in enumerate(h[-24:], max(len(h) - 24, 0)):
        if not isinstance(turn, dict):
            cur = None
            continue
        if turn.get("reset"):
            cur = None
        t = turn.get("question")
        s = parse(t, cur, i)
        if s:
            cur = s if not s.issue else None
        else:
            before = base.State(cur.dx, cur.cell, "", "") if isinstance(cur, Query) else cur
            cur = base.parse(t, before, i)
            if cur and cur.reason:
                cur = None
    state = parse(q, cur, len(h))
    if state:
        return state
    if isinstance(cur, Query) and not GENES.search(q) and not base.ACC.search(q):
        # A subsequent single symbol should reopen the same two fits.
        if not re.fullmatch(
            r"(?i)\s*(?:那|换成|改成|看看|查|what about|show|how about|switch to)?\s*[a-z][a-z0-9_.-]{1,59}\s*(?:呢|怎么样)?[?？。.！! ]*",
            q,
        ):
            return
        before = base.State(cur.dx, cur.cell, "", "")
        # CD9/CD40 are HGNC symbols. Bare CD and CD4/CD8 subpopulation requests stay out.
        cd = re.fullmatch(
            r"(?i)\s*(?:那|换成|改成|看看|查|what about|show|how about|switch to)?\s*(CD\d+[a-z0-9]*)\s*(?:呢|怎么样)?[?？。.！! ]*",
            q,
        )
        if (
            cd
            and cd[1].upper() not in ("CD4", "CD8")
            and cd[1].upper() in base.studies342.RNA._index()[0]
        ):
            return base.State(cur.dx, cur.cell, cd[1].upper(), "", origin=len(h))
        single = base.parse(q, before, len(h))
        if single and single.gene and not single.reason:
            return single
