"""Resolve only the two reviewed cell-specific skin questions, using public identifiers."""

import re
from dataclasses import dataclass
import studies342


def rx(s):
    return re.compile(s, re.I)


DX = {
    "PsO": rx(r"银屑病|(?<![a-z])(?:psoriasis|pso)(?![a-z])"),
    "SSc": rx(r"系统性硬化(?:病|症)?|系统性硬皮病|(?<![a-z])(?:systemic sclerosis|ssc)(?![a-z])"),
}
POP = {
    "PI16": rx(
        r"PI16\s*[+⁺]|PI16\s*(?:成纤维|外膜|亚群|fibroblas|subset|subtype)|外膜样|adventitial.like"
    ),
    "Fibroblast": rx(r"成纤维(?:细胞)?|\bfibroblasts?\b"),
    "T": rx(r"(?<![a-z])T[ -]*(?:细胞|cells?\b)"),
    "DC": rx(r"树突(?:状)?细胞|(?<![a-z])(?:DCs?|dendritic cells?)(?![a-z])"),
}
DATA = {"GSE278330": "PsO", "GSE228421": "PsO", "GSE214088": "SSc", "GSE292979": "SSc"}
ACC = rx(r"(?:GSE|GSM|SRP|PRJ[A-Z]+|CRA|E-MTAB-?)\d+")
RESET = rx(
    r"^(?:new question|new topic|reset|新问题|新话题|换个话题|重置|重新开始)[.?!,，。！？：:\s]+"
)
BAD = rx(
    r"哮喘|年龄|性别|分层|分期|亚型差异|其他组织|别的组织|换个组织|头皮|糖尿病|气道|牙龈|牙周|治疗效果|用药效果|年龄段|淋巴结|单核细胞|红斑狼疮|皮炎|滑膜|关节|口腔|血|肠|肝|肾|肺|小鼠|类风湿|空间|蛋白|甲基|芯片|拟时序|通路|富集|预后|分期|严重|用药|治疗方案|处方|用量|药物|建议|机制|通讯|招募|表皮|角质|上皮|巨噬|内皮|粒细胞|调节性|记忆|B\s*细胞|NK|CD[48](?![A-Za-z0-9])|CD[0-9]+\s*[+⁺]|(?<![a-z])(?:sex|gender|age|infants?|adults?|male|female|other tissue|other organ|stratif\w+|asthma|CD|UC|AtD|RA|PsA|SLE|AD|psoriatic arthritis|dermatitis|mouse|mice|rat|lupus|blood|PBMCs?|lung|kidney|saliva|airway|synovi\w+|colon|gut|intestinal|liver|heart|spatial|Moran|protein\w*|bulk|array|microarray|methyl\w*|marker panel|enrichment|pathway\w*|recommend\w*|mechanism|prognosis|prescri\w+|epitheli\w+|macrophage\w*|endotheli\w+|keratinocytes?|neutrophils?|monocytes?|B.cells?|Tregs?|naive|memory)(?![a-z])"
)
MODEL = rx(
    r"供者|个体水平|单细胞|伪批量|跨研究|跨队列|两(?:个|项)(?:队列|研究)|donors?|pseudobulk|scRNA|single.cell|(?:across|two|both) (?:studies|cohorts)"
)
HEALTH = rx(r"健康|healthy")
NONLES = rx(r"非皮损|非病变|未受累|non[ -]?lesional|uninvolved")
LATER = rx(
    r"治疗后|用药后|疗效|应答|随访|治疗反应|周后|改善|缓解|response|respond\w*|follow.up|efficacy|post.treatment|after (?:treatment|therapy)|week\s*[1-9]"
)
SWAP = rx(
    r"反过来|倒过来|对调|反向|(?<!非)非皮损.*(?:比|减|vs|对).*皮损|健康.*(?:比|减|vs|对).*系统性|reverse|swap|(?:non[ -]?lesional|healthy).*?(?: vs\.? | versus | minus )"
)
BOTH = rx(
    r"两个细胞群|两类细胞|所有细胞群|两类都看|两类细胞都看|all cell (?:types|groups)|both (?:populations|cell types)"
)
PLURAL = rx(
    r"两项研究|两个研究|两个队列|两个项目|所有研究|全部研究|跨研究|跨队列|(?:all|both|across) (?:projects|studies|cohorts)"
)
INFO = rx(
    r"人数|有几|有多少|样本量|几位|多少人|配对|方向|差异|校正|显著|置信|原始|检验|支持|一致|重复|独立|合并|证据|来源|重叠|对照|哪个|哪项|高低|谁高|p\s*值|q\s*值|how many|significan|agree|direction|control|CI\b|confidence|pair|higher|lower|pooled|combine|independent|overlap|test|adjust|replicat|evidence|same|(?:p|q)[- ]?values?"
)
STOP = set(
    "BH FDR CI FC RNA DNA GEO HCA DEG DE DEGS DC DCS T S SSc SSC PSO NK TF LOG2 LOG2FC P Q VS AND ARE WAS NOT DID FOR HOW BOTH OR WHO WHICH THE CASE IS IT DO IN HAS CAN ONE OF SAME AS BY IF TO WITH".split()
)
WORD = re.compile(r"(?<![a-zA-Z0-9_.-])[A-Za-z][A-Za-z0-9_.-]{1,60}")


@dataclass(frozen=True)
class State:
    dx: str
    cell: str
    gene: str
    project: str
    reason: str = ""
    origin: int = 0


def parse(q, prior=None, origin=0):
    from research68 import blocked

    if not isinstance(q, str) or not q or len(q) > 250 or blocked(q) or BAD.search(q) or other(q):
        return
    if RESET.match(q):
        prior = None
        q = RESET.sub("", q, 1)
    ids = list(dict.fromkeys(k.upper() for k in ACC.findall(q)))
    if any(k not in DATA for k in ids):
        return
    dxs = [dx for dx, pat in DX.items() if pat.search(q)]
    cells = [k for k, p in POP.items() if p.search(q)]
    if "PI16" in cells and "Fibroblast" in cells:
        cells.remove("Fibroblast")
    if not prior and not ids and not (dxs and cells and MODEL.search(q)):
        return
    if len(dxs) > 1 or len(set(DATA[k] for k in ids)) > 1:
        return
    if not prior and ids and not cells and not MODEL.search(q):
        return
    d = dxs[0] if dxs else DATA[ids[0]] if ids else prior.dx
    changed = bool(prior and prior.dx != d)
    cell = (
        cells[0]
        if len(cells) == 1
        else None
        if cells or BOTH.search(q) or changed or not prior
        else prior.cell
    )
    project = (
        ids[0]
        if len(ids) == 1
        else ""
        if ids or not prior or changed or PLURAL.search(q)
        else prior.project
    )
    if any(DATA[k] != d for k in ids) or any(k not in studies342.options()[d] for k in cells):
        return State(d, None, "", "", "scope")
    if (
        LATER.search(q)
        or re.search(
            "治疗前后|治疗中|变化值|治疗组|untreated|未治疗|未用药|治疗史|medications?|time.point|week.?(?:4|8|12|16)",
            q,
            re.I,
        )
        or (HEALTH.search(q) and d == "PsO")
        or (NONLES.search(q) and d == "SSc")
        or (d == "SSc" and re.search("untreated|未治疗|未用药", q, re.I))
    ):
        return State(d, cell, "", project, "control")
    if SWAP.search(q) or re.search(
        r"排除|除外|剔除|去掉|exclude|omit|drop|without|<|>|≤|≥", q, re.I
    ):
        return State(d, cell, "", project, "order")
    rem = ACC.sub(" ", q)
    for p in (*DX.values(), *POP.values()):
        rem = p.sub(" ", rem)
    if cell == "PI16":
        rem = re.sub(r"\bPI16\b", " ", rem, flags=re.I)
    genes = []
    for match in WORD.finditer(rem):
        name = match[0].rstrip(".")
        symbol = name.upper()
        if symbol in STOP or symbol.startswith("LOG2"):
            continue
        if (
            any(k.isdigit() for k in name)
            or name.isupper()
            or re.search(r"(?:gene|基因|换成)\s*$", rem[: match.start()], re.I)
        ):
            if symbol not in genes:
                genes.append(symbol)
    if len(genes) > 1:
        return State(d, cell, "", project, "one")
    if prior and not (
        genes
        or INFO.search(q)
        or MODEL.search(q)
        or BOTH.search(q)
        or dxs
        or ids
        or cells
        or PLURAL.search(q)
    ):
        return
    g = genes[0] if genes else prior.gene if prior else ""
    if not g:
        return State(d, cell, "", project, "gene")
    if g not in studies342.RNA._index()[0]:
        return State(d, cell, "", project, "unknown")
    return State(d, cell, g, project, origin=0 if not prior or changed else origin)


def resolve(q, h):
    # Bound the cost for unrelated questions. Do not infer a population from agent prose.
    active = None
    for i, t in enumerate(h[-24:], max(len(h) - 24, 0) + 1):
        if not isinstance(t, dict):
            active = None
            continue
        if t.get("reset"):
            active = None
        active = parse(t.get("question"), active, i - 1)
        if active and active.reason and active.reason not in ("gene", "one", "unknown"):
            active = None
    return parse(q, active, len(h))


HINT = rx(
    r"银屑病|系统性硬(?:化|皮病)|systemic sclerosis|psoriasis|(?<![a-z])(?:ssc|pso)(?![a-z])|GSE(?:278330|228421|214088|292979)"
)


def possible(q, h):
    if HINT.search(q):
        return True
    for turn in reversed(h[-24:]):
        if not isinstance(turn, dict):
            break
        old = turn.get("question")
        if isinstance(old, str) and HINT.search(old):
            return True
        if turn.get("reset"):
            break
    return False


other = lambda q: False


def configure(dx):
    global other
    terms = set()
    for code, entry in dx.items():
        if code.lower() in ("pso", "ssc"):
            continue
        for k in ("label", "disease"):
            term = entry.get(k)
            if term and len(term) > 1 and not any(p.search(term) for p in DX.values()):
                terms.add(
                    re.escape(term)
                    if not term.isascii()
                    else r"(?<![A-Za-z0-9])" + re.escape(term) + r"(?![A-Za-z0-9])"
                )
    if terms:
        other = rx("|".join(sorted(terms))).search
