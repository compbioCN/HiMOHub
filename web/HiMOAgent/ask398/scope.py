"""Context for the same two ileal studies and their 33 reference atlas classes."""

from dataclasses import dataclass
import re
from ask391 import scope as base


def pat(text):
    return re.compile(text, re.I)


TRIGGER = pat(
    r"细胞(?:频率|丰度|数量)改变|拆分|分解|贡献|组成|构成|比例|占比|份额|构成比|群内|谱系内|归因|分摊|严格|严一点|门槛|阈值|去掉一对|剔除一对|细胞内.*检出|decompos|break.?down|break .*down|contribut|attribut|composition|proportion|cell[ -](?:fraction|mix|share|frequency|abundance)|within[ -](?:lineage|cell[ -]type)|stricter|strict|cutoff|threshold|more stringent"
)
SPLIT = pat(
    r"细胞(?:频率|丰度|数量)改变|比例改变|比例变化|拆分|分解|贡献|组成|构成|比例变化|占比|构成比|归因|分摊|细胞比例|(?:谱系|细胞群)内(?:的)?变化|decompos|break.?down|break .*down|contribut|attribut|composition|cell(?:ular)?[ -](?:type[ -])?(?:proportion|fraction|mix|share|frequenc|abundance)|(?:changes?|shift|differences?) in (?:the )?(?:relative )?(?:cell )?(?:proportions?|fractions?)|within[ -](?:lineage|cell[ -]type) (?:component|term|effect|change)"
)
STRICT = pat(
    r"严格|严一点|更严|40\s*(?:个|cells?)|20[,， ]?000|stricter|strict|tighter|higher (?:cutoff|threshold)|stringent|tougher|raise the (?:threshold|cutoff)"
)
MAIN = pat(
    r"主分析|主门槛|主阈值|原(?:来|先)?的?门槛|放宽|宽松|宽一点|默认|常规|20\s*(?:个|cells?)|10[,， ]?000|\b(?:main|primary|standard|original|default|looser|less strict|relax\w*)\b"
)
OMIT = pat(
    r"留一|(?:去掉|剔除|去除|排除|去掉|省略|拿掉|删掉)(?:其中)?(?:一个|一位|一对|一个人|一名|一组|各一|每个|每位|任意一|1\s*(?:对|人|位|个))|逐(?:一|对|个|位|人)(?:排除|去掉|剔除|移除)|leave[ -]one|(?:omit|drop|exclud|remov|leav)\w* (?:any |each |a |one )"
)
TEST = pat(r"holm|校正|多重检验|显著|统计检验|p\s*值|adjust|significan|p[ -]?value")
TOTAL = pat(
    r"回到总体|总体呢|回到全部|全体细胞|所有细胞|全部细胞|合看所有|总体分解|只看总体|看整体|看总体|\boverall\b(?: again|\s*\?|$)|all (?:named )?(?:cells|lineages|profiles)|whole population"
)
RATE = pat(
    r"群内率|群内(?:的)?(?:变化|检出|双阳性率)|(?:中性粒|巨噬|单核|上皮|T|B|NK)细胞(?:的)?(?:双阳性率|双检出率|共检出率)(?:本身|呢|怎么样|如何|多少)|(?:群内|谱系内|本身|自身|细胞内(?:部)?|细胞(?:群)?中|这群细胞|该群细胞)(?:的)?(?:双阳|共同检出|共检出|双检出|检出率)|只(?:比较|看|算)(?:群内|内部)|回到(?:原始|直接)?(?:检出率|双阳性|共检出)|直接(?:比较|看).*率|(?:rate|frequency|percentage|co[ -]?detection|double[ -]?positive)\w* within|(?:within|in) [a-z -]{2,36} (?:itself|themselves|alone)|(?:original|direct|raw|within[ -]group|within[ -]lineage|their own) (?:co[ -]?detection|rate|double[ -]?positive)|back to (?:the )?(?:co[ -]?detection|rates?)"
)
DISALLOW = pat(
    r"β细胞|胰岛细胞|调节性T|滤泡辅助|记忆性|耗竭性|(?<![a-z])(?:tregs?|tcm|effector|memory|cytotoxic|regulatory|helper)\b|高低表达|蛋白质|别的队列|其他器官|哪个病|外周|外泌|关节|只看\s*GSE|只看(?:第二|第一)|only (?:GSE|the biopsy|the resection)|同时换|换成(?:回肠以外|肺|脑|血|肝|肾|皮肤)|只剔除|剔除.*(?:M|P)\d|(?:drop|exclude|omit) (?:two|three|specific|both)|单个项目|其他研究|其他队列|换个疾病|换到|再加|机制推断|皮炎|银屑|败血|糖尿|结直肠|胃|肾脏|小鼠|抗体|上调基因|通路|因果|不同疾病|聚类|联合分析|合并(?:两|研究|队列)|置信区间|改变方向|方向反|反过来|反向|只看(?:活检|手术|切除|第[一二]|前者|后者)|(?:删除|排除|剔除|去掉).{0,6}(?:第|两|二|三|[2-9])|(?<![a-z])(?:[MP]\d\d|CD[48](?:\+|⁺)?|CD3[+⁺]|psoriasis|sepsis|diabetes|liver|brain|kidney|cancer|PBMCs?|RA|SLE|SSc|asthma|psoriatic|atopic|ileocolonic|colon|colonocytes|enterocytes|lymphocytes?|subsets?|mouse|mice|confidence intervals?|pooled|combine|reverse|swap|first donor|second donor)(?![a-z])"
)
ENTRY = pat(
    r"Decompose paired ileal co-detection of ([A-Za-z0-9_.-]{1,25}) and ([A-Za-z0-9_.-]{1,25}) in (.{1,70}?) at the (main|strict) threshold\??"
)
ADDITIONAL = pat(r"(?:double|dual)[ -]positivity|co[ -]positivity|两种转录本均检出|同时阳性")
GENERIC = pat(
    r"细胞(?:组成|构成|占比|比例|份额|构成比|频率|丰度|数量|分布)|(?:比例|组成|构成)变化|细胞内(?:部)?(?:的)?(?:检出率|变化|贡献|状态)|群内细胞|所有细胞|全部细胞|全体细胞|这群细胞|该群细胞|(?<![a-z])(?:cellular|cell)[ -](?:type[ -])?(?:composition|mix|proportions?|fractions?|frequenc\w*|abundance|shares?)|all (?:named )?(?:cells|lineages|profiles)|within[ -]cell[ -]types?|(?:20|40)\s*(?:个)?细胞|[0-9]+[,， ]?[0-9]*\s*(?:cells?|counts?)|(?:10|20)[,， ]?000|(?:^|\s)P(?=\s*值|[ -]?value)"
)


@dataclass(frozen=True)
class State:
    x: str
    y: str
    lineage: str
    mode: str = "compare"
    origin: int = 0
    split: bool = False
    strict: bool = False
    routed: bool = False


def parse(text, last, i):
    if not isinstance(text, str) or not text or len(text) > 300:
        return
    text = text.strip()
    if base.RESET.match(text):
        last = None
        text = base.RESET.sub("", text)
    from research68 import blocked

    if blocked(text):
        return
    entry = ENTRY.fullmatch(text)
    if entry:
        # Only this literal handoff disambiguates symbols that also name a
        # population (CD4) or common words (WAS). No alias matching here.
        x, y, label, cutoff = entry.groups()
        symbols = base.index()
        classes = {"All named cells": "all", **{v: k for k, v in symbols.labels.items()}}
        x, y = x.upper(), y.upper()
        if label in classes and x != y and {x, y} <= symbols.names.keys():
            return State(x, y, classes[label], "split", 0, True, cutoff.lower() == "strict", True)
        return
    if DISALLOW.search(text) or base.BAD.search(text):
        return
    text = ADDITIONAL.sub(" co-detection ", text)
    ids = set(v.upper() for v in base.IDs.findall(text))
    if ids - {"GSE266616", "GSE134809"}:
        return
    if text.startswith("Paired ileal co-detection of "):
        q = base.match(text, None, 0)
        if q:
            return State(q.x, q.y, q.lineage)
        return
    fresh = bool(base.BOTH.search(text) and (base.TISSUE.search(text) or ids))
    if last is None and not fresh:
        return
    direct = bool(SPLIT.search(text))
    # A dedicated within-population question returns to the S391 route. A within-
    # lineage component is still a contribution to the whole study denominator.
    rate = bool(RATE.search(text)) and not direct
    inherited = bool(last and last.split and not fresh)
    changed = bool(last and last.routed and not fresh)
    strict = bool(STRICT.search(text))
    main = bool(MAIN.search(text))
    omit = bool(OMIT.search(text))
    test = bool(TEST.search(text))
    overall = bool(TOTAL.search(text))
    split = direct or (inherited and not rate)
    if not split and not changed:
        q = base.match(text, last, i)
        if q:
            return State(q.x, q.y, q.lineage, q.mode, q.origin)
        return
    if split:
        # These are two joint presets. Do not quietly turn arbitrary values
        # or mixtures of the two rules into the nearest available preset.
        numbers = re.findall(
            r"(?<![a-z0-9])([0-9]+(?:[,， ][0-9]{3})?)\s*(?:个)?\s*(细胞|cells?\b|映射计数|(?:mapped )?counts?\b)",
            text,
            re.I,
        )
        thresholds = set()
        for count, unit in numbers:
            n = int(re.sub(r"[,， ]", "", count))
            available = (
                (20, 40) if unit == "细胞" or unit.lower().startswith("cell") else (10000, 20000)
            )
            if n not in available:
                return
            thresholds.add(n == available[1])
        if len(thresholds) > 1 or (False in thresholds and strict) or (True in thresholds and main):
            return
        if thresholds:
            strict, main = True in thresholds, False in thresholds
    if split and re.search(r"换成|换为|换一下|change to|switch to|instead", text, re.I):
        # Unknown or incomplete replacement must not recycle the old gene pair.
        if re.search(r"(?<![a-z])(?:gene|marker) (?:one|two|1|2)|第[一二]个基因", text, re.I):
            return
    # Protect the cell-type noun in e.g. T细胞比例 before removing generic
    # composition terms. Preserve the explicit lineage when one is named.
    rest = re.sub(
        r"([TB]|NK|DC|中性粒|树突状|树突|单核|巨噬|上皮|内皮|成纤维)\s*细胞(?=占比|比例|组成|构成)",
        r"\1细胞 ",
        text,
        flags=re.I,
    )
    rest = GENERIC.sub(" ", rest)
    if direct or strict or main or omit or test or overall or rate:
        rest += " depth"
    # Canonical labels, symbols and exclusions must agree with the original
    # paired-cell comparison. Reject ambiguous multiple populations and genes.
    q = base.match(rest, last, i)
    if not q:
        return
    lineage = (
        "all"
        if overall
        and (
            not re.search(r"贡献|contribut", text, re.I)
            or re.search(
                "全部细胞|所有细胞|全体细胞|回到总体|all (?:named )?(?:cells|lineages|profiles)",
                text,
                re.I,
            )
        )
        else q.lineage
    )
    if not split:
        mode = (
            "leave"
            if omit
            else "adjust"
            if test
            else "depth"
            if re.search("深度|depth|coverage", text, re.I)
            else "compare"
        )
        return State(q.x, q.y, lineage, mode, q.origin, False, False, True)
    keep = bool(last and last.strict and q.origin)
    cutoff = False if main else True if strict else keep
    mode = "leave" if omit else "adjust" if test else "split"
    return State(q.x, q.y, lineage, mode, q.origin, True, cutoff, True)


def resolve(q, h):
    if not isinstance(q, str) or len(q) > 300 or not isinstance(h, (tuple, list)):
        return
    turns = h[-24:]
    texts = [t.get("question") for t in turns if isinstance(t, dict)] + [q]
    valid = [v for v in texts if isinstance(v, str) and len(v) <= 300]
    if not any(TRIGGER.search(v) for v in valid):
        return
    if not any(
        (base.BOTH.search(v) or ADDITIONAL.search(v))
        and (base.TISSUE.search(v) or base.IDs.search(v))
        for v in valid
    ):
        return
    state = None
    for i, t in enumerate(turns):
        state = (
            parse(t.get("question"), None if t.get("reset") else state, i)
            if isinstance(t, dict)
            else None
        )
    answer = parse(q, state, len(turns))
    return answer if answer and answer.routed else None
