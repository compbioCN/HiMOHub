"""Read requests for two counts on the *same spatial spot* on a verified panel."""

from dataclasses import dataclass
from functools import lru_cache
import re
from collections import Counter
from donors358.scope import RESET
from spacepair394.schema import registry, CORTEX


def pattern(s):
    return re.compile(s, re.I)


JOINT = pattern(
    r"同点|(?:同一|相同|同个|同一个|同一处)(?:个)?(?:空间)?(?:位置|点位|点|位点|斑点|spot)|共同检出|共检出|同时检出|共同阳性|同Spot|同一\s*spot|双检出|双阳|一起检出|联合检出|同位点|都检出|same[ -](?:spatial )?(?:positions?|location|spots?)|co[‐‑– -]?detect|(?:dual|double)[ -]?positiv|both (?:are )?(?:detected|positive)|detected together|positive for both|co[ -]?positive|joint(?:ly)? detect"
)
SPACE = pattern(
    r"切片|空间|位点|同点|点位|spatial|(?<![a-z])(?:visium|spots?|sections?|chip wells?)(?![a-z])"
)
INVALID = pattern(
    r"药物|治疗后|回肠|肿瘤|血液|血浆|结肠|直肠|气道|蛋白|甲基|受体|通路|生存|诊断|肺|肾|肝脏|神经元|黑质|脑干|白血病|巨噬|单核|粒细胞|脑脊液|(?<![a-z])(?:Crohn|colitis|colon|ileal|ileum|ulcerative|PBMCs?|single[ -]nucleus|lung|kidney|liver|serum|synovial|melanoma|blood|proteins?|therapy|treatments?|genetic|methylation|neutrophils?|neurons?|monocytes?|macrophages?|ligands?|cancer|receptor|leukemia|TCGA|mice|mouse|RA|SSc|CD|UC|IBD|SLE)(?![a-z])"
)
MARGINAL = pattern(
    r"边际|背景|乘积|预期|独立假设|超额|扣掉|扣除|baseline|expected|marginal|product|excess|independen(?:ce|tly)"
)
LEAVE = pattern(
    r"逐人|留一|逐(?:一|个|位|对)剔除|(?:去掉|去除|排除|剔除|拿掉|删掉)(?:任意|每次)?[一1](?:名|位|人|个|对)|leave[ -]one|(?:drop|remov\w*|exclud\w*|omit\w*) (?:each|one|a) (?:donor|pair|patient|person|participant|subject)"
)
BOTH = pattern(
    r"(?:两|2|这两|两个|这两个|两项|两份|两套|两组|这两项|2个|2项)(?:研究|队列|项目|数据集)|跨(?:研究|队列|项目|数据集)|(?:两边|两项都)|(?:both|across|two|cross)[ -](?:the )?(?:skin |brain )?(?:stud(?:y|ies)|cohorts?|datasets?|projects?)"
)
OTHER = pattern(
    r"另(?:一|外一|外那|一项|一个)|其他研究|其他队列|另一组|(?:the )?(?:other|another) (?:skin |brain )?(?:study|cohort|one|dataset|project)"
)
EVERY = pattern(
    r"(?:五|5|所有|全部)(?:项|个|份)?(?:空间)?(?:研究|队列|项目|数据集)|(?:all |all five |all 5 |five |5 )(?:spatial )?(?:studies|cohorts|datasets|projects)"
)
BLOCK = pattern(r"组织块|按块|区块|tissue[ -]blocks?|(?<![a-z])blocks?(?![a-z])")
NORMAL = pattern(
    r"按记录|按芯片孔|常规口径|主分析|标准口径|按孔|primary|original weighting|by (?:chip )?(?:wells?|records?)"
)
UNIT = pattern(
    r"供者|病人|患者|按人|按研究|研究层面|总体比较|回到总体|队列结果|donors?|pairs?|study level|cohort level|overall"
)
TEST = pattern(r"显著|检验|p\s*值|置信区间|significan|p[ -]?values?|confidence intervals?")
CELL = pattern(r"同一(?:个)?细胞|共表达|单细胞|same[ -]cell|single[ -]cell|co[ -]?expression")
POOL = pattern(r"合并|汇总成一个|(?<![a-z])pool(?:ed|ing)?(?![a-z])|combine (?:the )?(?:two|both)")
MULTI = pattern(r"共定位|聚集性|空间相关|Moran|autocorrelation|colocali|co-locali")
HEALTH = pattern(r"健康|正常皮肤|健康人|healthy|normal skin|对照组|对照皮肤|control(?:s| skin)?")
ID = pattern(
    r"(?<![a-z0-9])(?:GSE\d+|GSM\d+|S\d+-\d+|CTX-\d+|BRAIN-\d+|HCA(?:/[a-z0-9-]+)?)(?![a-z0-9])"
)
ROW = pattern(
    r"(?:(?:第\s*)?(\d{1,8})\s*(?:个)?(?:空间)?(?:位点|点位|斑点|点|spot)|(?<![a-z])(?:spot(?:[_ -]?(?:row|397))?|位点|点位|斑点)\s*[#=:：]?\s*(\d{1,8})(?![a-z0-9]))"
)
TERM = pattern(r"[A-Z][A-Z0-9_.-]{0,63}")
FOLLOW = pattern(
    r"检出|阳性|原始记录|换成|改成|换为|改为|改看|分母|换到|数值|是多少|多少|结果|双阴|有几|分别|一起|对比|比较|换个|改用|改查|what about|how about|instead|switch|change to|replace|denominator|raw rates?|counts?|how many|results?|compare"
)
STOP = set(
    "AND OR THE AT IN ON BY BOTH WITH OF FOR VS ARE WAS IS TO AS CAN DID DOES WHEN AFTER FROM EACH CO RNA MRNAS GEO NOW ALL THEN ONLY SO DO ANY HIT HAS HAD AN NOT IF IT SPOT SPOTS CASE TWO THREE FOUR FIVE UP PP P Q CI AD BH FDR TSV MAP DATA DOT CELL SAME JOINT RATE TISSUE COUNT MS CD PSO PSA LP ATD CED HCA".split()
)
NAMES = {
    "Psoriasis": (
        "PsO",
        "银屑病",
        r"银屑病(?!性?关节炎)|牛皮癣|(?<![a-z])(?:pso|psoriasis)(?![a-z])",
    ),
    "Psoriatic arthritis": (
        "PsA",
        "银屑病关节炎",
        r"银屑病性?关节炎|(?<![a-z])(?:psa|psoriatic arthritis)(?![a-z])",
    ),
    "Atopic dermatitis": (
        "AtD",
        "特应性皮炎",
        r"特应性皮炎|异位性皮炎|(?<![a-z])(?:atd|atopic dermatitis)(?![a-z])",
    ),
    "Lichen planus": ("LP", "扁平苔藓", r"扁平苔藓|(?<![a-z])(?:lp|lichen planus)(?![a-z])"),
    "Multiple sclerosis": (
        "MS",
        "多发性硬化",
        r"多发性硬化|(?<![a-z])(?:ms|multiple sclerosis)(?![a-z])",
    ),
    "Active celiac disease": (
        "CeD",
        "活动性乳糜泻",
        r"乳糜泻|(?<![a-z])(?:ced|coeliac|celiac)(?![a-z])",
    ),
}
SITES = {
    "Skin": r"皮肤|皮损|(?<![a-z])skin(?![a-z])",
    "Brain white matter": r"白质|white matter",
    "Brain cortex": r"皮质|cortex|cortical",
    "Duodenum": r"十二指肠|duoden\w+",
}
BRAIN = pattern(r"大脑|脑部|脑组织|\bbrain\b")


@dataclass(frozen=True)
class Request:
    genes: tuple
    targets: tuple
    mode: str = "compare"
    sid: str = ""
    row: int = None
    origin: int = 0
    marginal_only: bool = False
    issue: str = ""


@lru_cache(maxsize=1)
def dictionary():
    import spatial_service30 as sp

    studies, links, _ = registry()
    projects = {p.split("/")[-1].upper() if p.startswith("GEO/") else "HCA": p for p in studies}
    records = {k: k for k in links}
    refs = [
        (s["source"], k)
        for study in studies.values()
        for k, s in study["records"].items()
        if s["source"].startswith("GSM")
    ]
    counts = Counter(g for g, _ in refs)
    for g, k in refs:
        if counts[g] == 1:
            records[g] = k
    markers = set()
    for study in studies.values():
        markers.update(sp.features(min(study["records"]))[1])
    return projects, records, markers


def match(text, last, i, history=False):
    if not isinstance(text, str) or not text or len(text) > 360:
        return
    if RESET.match(text):
        last = None
        text = RESET.sub("", text)
    if INVALID.search(text):
        return
    if re.search(
        r"^(?:重新开始|换个问题|另一个问题|start over|ignore previous|forget previous|new conversation)",
        text,
        re.I,
    ):
        last = None
    joint = JOINT.search(text)
    dx = [k for k, v in NAMES.items() if re.search(v[2], text, re.I)]
    sites = [k for k, v in SITES.items() if re.search(v, text, re.I)]
    if not sites and BRAIN.search(ID.sub(" ", text)):
        sites = ["Brain cortex", "Brain white matter"]
    ids = [v.upper() for v in ID.findall(text)]
    all_studies = EVERY.search(text)
    marginal_only = False
    if not last or last.marginal_only:
        if not joint:
            if not (history and (SPACE.search(text) or ids) and (dx or ids or sites)):
                return
            marginal_only = True
        if not (SPACE.search(text) or ids or dx or sites or all_studies or last):
            return
    if MULTI.search(text) and not marginal_only:
        return
    if CELL.search(text) and not (SPACE.search(text) or last):
        return
    if not (dx or sites or ids or last or all_studies):
        return
    if re.search(
        r"甲状腺|类风湿|糖尿病|败血症|哮喘|风湿|重症|药物|疗效|单细胞测序|转录因子|突变|steroids?|psoriatic joint|rheumatoid|diabetes|asthma|sepsis|synovium|single[ -]cell RNA|scRNA|T cells?|B cells?|clustering",
        text,
        re.I,
    ):
        return
    from research68 import blocked

    if blocked(text):
        return
    projects, records, markers = dictionary()
    studies, links, _ = registry()
    white = projects["HCA"]
    if white.upper() in ids:
        ids = [("HCA" if k == white.upper() else k) for k in ids]
    if set(ids) - projects.keys() - records.keys():
        return
    projs = {projects[k] for k in ids if k in projects}
    recs = {records[k] for k in ids if k in records}
    if len(recs) > 1:
        return
    sid = next(iter(recs), "")
    if sid and projs and projs != {links[sid]}:
        return
    if sid:
        if sites and sites != [studies[links[sid]]["site"]]:
            return
        projs = {links[sid]}
    raw_rows = [int(a or b) for a, b in ROW.findall(ID.sub(" ", text))]
    if len(raw_rows) > 1:
        return
    row = raw_rows[0] if raw_rows else None
    genes = []
    rest = ID.sub(" ", text)
    for word in TERM.findall(ROW.sub(" ", rest)):
        sym = word.strip(".-").upper()
        if sym in STOP:
            continue
        if sym in markers and (
            word.rstrip(".").isupper() or any(c.isdigit() for c in sym) or len(sym) > 3
        ):
            if sym not in genes:
                genes.append(sym)
        elif any(c.isdigit() for c in sym) or word.isupper() and len(word) > 1:
            return
    replacement = bool(len(genes) == 2 and last and tuple(genes) != last.genes)
    if not genes and last:
        genes = list(last.genes)
    if len(genes) == 2 and re.search(r"(?<![a-z])AD(?![a-z])", text, re.I):
        return Request(tuple(genes), (), issue="ad")
    if len(genes) != 2:
        return
    omit = LEAVE.search(text)
    background = MARGINAL.search(text)
    blocks = BLOCK.search(text)
    primary = NORMAL.search(text)
    unit = UNIT.search(text)
    other = OTHER.search(text)
    cross = BOTH.search(text)
    test = TEST.search(text)
    cell = CELL.search(text)
    pool = POOL.search(text)
    if not (
        replacement
        or ids
        or joint
        or dx
        or sites
        or omit
        or background
        or blocks
        or primary
        or unit
        or cross
        or other
        or test
        or cell
        or pool
        or HEALTH.search(text)
        or row is not None
        or all_studies
        or FOLLOW.search(text)
        or marginal_only
    ):
        return
    if re.search(
        r"去掉第|剔除第|第[一二三]位供者|first donor|second donor|去掉两|去掉两对|omit two|drop two|exclude two|换一个供者|第[一二三]个点|(?:spot|row)\s*-\d+",
        text,
        re.I,
    ):
        return
    previous = list(dict.fromkeys(name for p, name in last.targets if name)) if last else []
    if (cross or other) and not dx and previous:
        dx = previous
    if not dx and not sid and not all_studies and (projs or sites) and previous:
        compatible = [
            n
            for n in previous
            if any(
                (not sites or s["site"] in sites)
                and (not projs or p in projs)
                and any(g["name"] == n for g in s["groups"])
                for p, s in studies.items()
            )
        ]
        if compatible:
            dx = compatible
        elif (
            projs
            and not sites
            and not joint
            and len({g["name"] for p in projs for g in studies[p]["groups"]}) > 1
        ):
            return Request(tuple(genes), (), issue="scope")
    if (other or cross) and not dx and not projs and last and last.sid:
        return Request(tuple(genes), (), issue="scope")
    if other and not dx and not projs:
        return
    if not (projs or dx or sites or all_studies) and last:
        targets = last.targets
        # A recorded spot number is local to its record. Do not move across
        # records, studies or cohorts merely to reuse the previous index.
        if not (unit or blocks or primary or omit or cross or other or pool):
            sid = last.sid
    else:
        targets = tuple(
            (p, g["name"])
            for p, s in studies.items()
            if (not projs or p in projs)
            and (not sites or s["site"] in sites)
            and not (other and last and not projs and p in {v[0] for v in last.targets})
            for g in s["groups"]
            if not dx or g["name"] in dx
        )
    if sid and (cross or other or pool or omit or all_studies):
        return Request(tuple(genes), (), issue="scope")
    if sid:
        group = studies[links[sid]]["assignments"].get(sid, (None, None))[0]
        if dx and group not in dx:
            return Request(tuple(genes), (), issue="scope")
        targets = ((links[sid], group),)
    if row is not None and not sid:
        return Request(tuple(genes), (), issue="record")
    if not sid and (
        not targets
        or not all(name for _, name in targets)
        or set(dx) - {n for p, n in targets}
        or projs - {p for p, n in targets}
    ):
        return Request(tuple(genes), (), issue="scope")
    if (
        sid
        and HEALTH.search(text)
        and studies[links[sid]]["paired"]
        and studies[links[sid]]["records"][sid]["condition"] != "Healthy"
    ):
        return Request(tuple(genes), (), issue="control")
    if not sid and HEALTH.search(text) and any(studies[p]["paired"] for p, n in targets):
        return Request(tuple(genes), (), issue="control")
    if blocks and (sid or primary or (CORTEX, "Multiple sclerosis") not in targets):
        return Request(tuple(genes), (), issue="block")
    if blocks and projs and projs != {CORTEX}:
        return Request(tuple(genes), (), issue="block")
    if blocks:
        targets = ((CORTEX, "Multiple sclerosis"),)
    if cross and len({p for p, n in targets}) < 2 and not projs and not blocks:
        return Request(tuple(genes), (), issue="scope")
    weighted = blocks or (
        last
        and last.mode.startswith("blocks")
        and not (primary or projs or dx or sites or other or cross or all_studies)
    )
    mode = (
        "leave"
        if omit
        else "background"
        if background
        else "test"
        if test
        else "pool"
        if pool
        else "compare"
    )
    if sid:
        mode = "point" if row != None else "record"
    elif weighted:
        mode = "blocks_" + mode
    return Request(tuple(genes), tuple(targets), mode, sid, row, i if last else 0, marginal_only)


def resolve(q, h):
    if not isinstance(q, str) or not isinstance(h, (tuple, list)) or len(q) > 360:
        return
    hist = h[-24:]
    if not any(
        isinstance(v, str) and len(v) <= 360 and JOINT.search(v)
        for v in [q] + [r.get("question") for r in hist if isinstance(r, dict)]
    ):
        return
    previous = None
    for i, r in enumerate(hist):
        v = (
            match(r.get("question"), None if r.get("reset") else previous, i, True)
            if isinstance(r, dict)
            else None
        )
        previous = None if v and v.issue else v
    return match(q, previous, len(hist))
