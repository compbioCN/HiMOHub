"""Exact RNA donor scopes; do not generalize tissue, treatment or cell provenance."""

import re
from dataclasses import dataclass, replace
from expand357.definitions import REVIEWED


def rule(s):
    return re.compile(s, re.I).search


D = {
    "COPD": rule(
        r"(?<![a-z])COPD(?![a-z])|慢阻肺|慢性阻塞性肺(?:病|疾病)|chronic obstructive pulmonary disease"
    ),
    "CD": rule(r"克罗[恩氏]病|克隆病|(?<![a-z])(?:CD|crohn(?:[’']?s)?)(?![a-z0-9])"),
    "Perio": rule(r"牙周炎|(?<![a-z])perio(?:dontitis)?(?![a-z])"),
    "HS": rule(r"化脓性汗腺炎|(?<![a-z])(?:hs|hidradenitis suppurativa)(?![a-z])"),
    "Sepsis": rule(r"脓毒(?:症|血症)|败血症|(?<![a-z])sepsis(?![a-z])"),
}
T = {
    "Lung": rule(r"肺(?:组织|部)?|(?<![a-z])lungs?(?![a-z])"),
    "Ileum": rule(r"回肠|(?<![a-z])(?:ileum|ileal)(?![a-z])"),
    "Blood": rule(r"外周血|(?<!败)(?<!毒)血(?:液|样|中)|(?<![a-z])blood(?![a-z])|血呢"),
    "Skin": rule(r"皮损|皮肤|(?<![a-z])skin(?![a-z])"),
    "Periodontal tissue": rule(r"牙周组织|periodontium|periodontal tissue"),
}
REGISTER = {v["project"]: (v["disease"], v["site"]) for v in REVIEWED.values()}
BAD = rule(
    r"其他疾病|其他组织|联合|影响因素|急性|治疗后|用药后|治疗前后|治疗反应|预后|严重度|年龄分层|吸烟|剂量|给药|患者用|诊断|病因|疗效|新冠|糖尿病|心脏|疾病对照|全血|血清|血浆|支气管|气道|蛋白|空间|通路|甲基|表观|遗传|批量|芯片|试剂|模型合并|异质性|随机效应|显著差异比较|关节|冠心|气喘|哮喘|结肠|直肠|牙龈|血管|头皮|胃|鼻|肝|肾|脑|皮炎|银屑|哮喘|小鼠|上皮|内皮|中性粒|淋巴细胞|巨噬|成纤维|亚群|非皮损|(?<![a-z])(?:T|B|NK|DC)\s*细胞|(?<![a-z])CD[348](?:[⁺+]|[ -]?(?:positive|cells?))|(?<![a-z])(?:acute|early|plasma|serum|whole blood|subsets?|mice|methylation|protein\w*|PBMCs?|macrophages?|epitheli\w*|endothel\w*|fibroblasts?|neutrophils?|dendritic|t.cells?|b.cells?|NK|UC|RA|PsO|SSc|asthma|psoriasis|dermatitis|gingiva\w*|colon|colonic|stomach|nasal|diabetes|heart|kidney|liver|brain|airway\w*|bronchi\w*|vascular|antibod\w*|spatial|microarray|bulk|before|after|response|treat\w*|diagnos\w*|prognos\w*|clinical outcome|smok\w*|pathways?|ranked|degs?|gsea|combine\w*|pool\w*|exclude|except|reverse|swap|drop)(?![a-z])|逆转|反过来|倒过来|交换|去掉|排除|除外|剔除|未治疗|给药|时间点|配对样本|差异基因|全基因|哪些基因|合并效应|<|>|≤|≥|[0-9]\.[0-9]"
)
INTENT = rule(
    r"供者|RNA|转录|假批量|伪批量|单细胞|表达|差异|(?<![a-z])(?:expression|expressed|differ\w*|single.cell|donors?|pseudobulk|transcript\w*)(?![a-z])"
)
HEALTH = rule(r"健康|(?<![a-z])healthy(?![a-z])")
STUDY = rule(r"原研究对照|研究对照|study[ -](?:defined )?controls?")
ANY = rule(
    r"所有对照|全部对照|两种对照|两类对照|不限对照|both controls|all controls|either control"
)
ALL = rule(r"所有研究|全部研究|所有项目|全部项目|all (?:projects|studies|cohorts)")
INFO = rule(
    r"人数|多少|结果|模型|样本|较高|较低|方向|显著|控制组|校正|原始|置信|哪些研究|证据|多少人|检验|如何|供体|how many|which studies|confidence|nominal|BH|FDR|raw p|q.value|sample size|significan\w*|direction|support"
)
RESET = re.compile(
    r"^(?:新问题|换个话题|新话题|重置|new question|new topic|reset)[?？.。!！,\s，:：]+", re.I
)
IDs = re.compile(r"(?i)(?:GSE|GSM|SRP|PRJ[A-Z]+|CRA|E-MTAB-?)\d+")
TOK = re.compile(r"(?<![a-zA-Z0-9_.-])[a-zA-Z][a-zA-Z0-9_.-]{1,60}")
SKIP = set(
    "RNA RNAS GEO COPD CD HS SEPSIS PERIO HC PD IBD T NA P Q BH FDR CI DEG CITE-SEQ LOG2FC IF IN TO OF ALL AND IS NOT BY WITH BOTH ANY ARE WHY HOW WHICH ONLY INSTEAD SHOW VS OR THE WHAT ABOUT DO AS AT STUDIES WAS DID DOES FOR USE FROM HAS CAN TEST GAP MEAN DONOR EFFECT REPORT PROJECTS SAME BLOOD SKIN LUNG PERIPHERAL HEALTHY EXPLAIN SUMMARIZE".split()
)


@dataclass(frozen=True)
class Scope:
    dx: str
    site: str
    gene: str
    control: str = "any"
    project: str = ""
    origin: int = 0
    error: str = ""


def parse(q, prior=None, origin=0):
    from research68 import blocked

    if not isinstance(q, str) or not 0 < len(q) < 260 or blocked(q) or BAD(q):
        return
    if RESET.match(q):
        prior = None
        q = RESET.sub("", q)
    ids = {k.upper() for k in IDs.findall(q)}
    dxs = [k for k, r in D.items() if r(q)]
    sites = [k for k, r in T.items() if r(q)]
    if len(ids) > 1 or ids - set(REGISTER) or len(dxs) > 1 or len(sites) > 1:
        return
    if not prior and not (ids or dxs and sites and INTENT(q)):
        return
    if re.search(
        r"(?i)(?:对照|健康|control|healthy).{0,10}(?:减去|减|对比|vs\.?|versus|minus).{0,8}(?:病例|患者|case|copd|hs|sepsis|炎|病|脓毒|crohn)",
        q,
    ):
        return
    if re.search(
        r"(?i)并发|合并|药物|疗效|易感|干预|急诊|早期|轻度|重症|戒烟|配对|药效|症状|生存|风险|抗体|通路|病理|感染|患者分层|相关性|相关系数|治疗组|纤维化|炎症区|癌|肿瘤|正常组织|(?<![a-z])(?:mild|severe|moderate|ipf|control only|covariate|lesion.only|inflammation.only|inflamed.only|adjacent|histology|exacerbation|paired|age|sex|stage|drug|therapy|survival|correlation|correlat\w*|risk|cancer|tumou?r)(?![a-z])",
        q,
    ):
        return
    project = next(iter(ids), "")
    inferred = REGISTER.get(project)
    dx = dxs[0] if dxs else inferred[0] if project else prior.dx if prior else ""
    site = sites[0] if sites else inferred[1] if project else prior.site if prior else ""
    if inferred and (dx, site) != inferred or (dx, site) not in REGISTER.values():
        return
    if ("单核细胞" in q or re.search("monocytes?", q, re.I)) and (dx, site) != ("CD", "Blood"):
        return
    if "CD3" in q.upper() and re.search(r"(?i)CD3(?:-|[ -]?negative|阴性)", q) and dx != "HS":
        return
    if prior and prior.dx != dx and not sites and not ids:
        return
    changed = not prior or (dx, site) != (prior.dx, prior.site)
    if not changed and not (project or ALL(q)):
        project = prior.project
    if ANY(q) or HEALTH(q) and STUDY(q):
        control = "any"
    elif HEALTH(q):
        control = "healthy"
    elif STUDY(q):
        control = "study"
    else:
        control = "any" if changed else prior.control
    rest = IDs.sub(" ", q)
    for r in (*D.values(), *T.values()):
        rest = r.__self__.sub(" ", rest)
    rest = re.sub(r"(?i)CD3(?:[ -]?negative|阴性)|(?<!\w)CD3-(?!\w)|14[–-]21", " ", rest)
    genes = []
    for m in TOK.finditer(rest):
        t = m[0].rstrip(".")
        if t.upper() in SKIP:
            continue
        if (
            t.isupper()
            or any(k.isdigit() for k in t)
            or re.search(r"(?:gene|基因|换成|看看)\s*$", rest[: m.start()], re.I)
        ):
            if t.upper() not in genes:
                genes.append(t.upper())
    if len(genes) > 1:
        return
    if (
        prior
        and not dxs
        and not sites
        and not ids
        and genes
        and not (
            INTENT(q)
            or re.match(
                r"(?i)^(?:只看|那么|改成|看|换成|换为|查|再看|改为|what about|how about|switch to|show|and|instead)?\s*"
                + re.escape(genes[0])
                + r"\s*(?:呢|如何|怎么样|instead|then)?[?？。！! .]*$",
                q,
            )
        )
    ):
        return
    if not genes and not (
        INTENT(q) or INFO(q) or HEALTH(q) or STUDY(q) or ANY(q) or ALL(q) or sites or ids
    ):
        return
    if not genes and not prior:
        return
    if not prior and not INTENT(q) and not ids:
        return
    gene = genes[0] if genes else prior.gene
    if gene not in _genes():
        return
    return Scope(
        dx,
        site,
        gene,
        control,
        project,
        0 if not prior or (changed and genes and (ids or dxs)) else origin,
    )


def _genes():
    import studies342

    return studies342.RNA._index()[0]


def resolve(q, h):
    def candidate(t):
        return isinstance(t, str) and (
            any(r(t) for r in D.values()) or any(k.upper() in REGISTER for k in IDs.findall(t))
        )

    if not candidate(q) and not any(
        candidate(t.get("question")) for t in h[-24:] if isinstance(t, dict)
    ):
        return
    cur = None
    for i, t in enumerate(h[-24:], max(len(h) - 24, 0)):
        if not isinstance(t, dict):
            cur = None
            continue
        if t.get("reset"):
            cur = None
        cur = parse(t.get("question"), cur, i)
    return parse(q, cur, len(h))
