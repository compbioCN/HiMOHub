"""Reconstruct public study scope from requested operations, never from pasted answers."""

import re
import subset307, transcript300 as t3
from .index310 import PROJECT, symbol, available


def rx(x):
    return re.compile(x, re.I | re.ASCII)


request = rx("GSE179285")
dx = rx(
    r"\bUC\b|溃疡性结肠炎|ulcerative colitis|\bCD\b|克罗恩(?:病)?|Crohn(?:[’\x27]?s)?(?: disease)?"
)
uc = rx("UC|溃疡性结肠炎|ulcerative colitis")
segments = {
    "sigmoid colon": rx(r"乙状结肠|乙状肠段|\bsigmoid(?: colon)?\b"),
    "terminal ileum": rx(r"回肠末端|末端回肠|终末回肠|回肠末段|\bterminal (?:ileum|ileal)\b"),
    "ascending/descending colon": rx(
        r"升(?:结肠)?[和与及/、＋+]降结肠|升降结肠|\bascending(?: colon)?(?: *[+/] *| and )descending colon\b"
    ),
}
site = rx(r"结肠|回肠|\bcolon(?:ic)?\b|\bile(?:um|al)\b")
status = rx(
    r"(?:未|非|无|没有)(?:发炎|炎症)|未受累|发炎|有炎症|炎症(?:区|部位|组织|组|段|活检)|\b(?:(?:un|non[- ]?)?inflamed|non[- ]?inflammatory)\b"
)
inactive = rx("^未|^非|^无|^没有|^un|^non")
batch = rx(
    r"(?:共同|共有|共用|重叠|交集|相同|同一|共享|两组都有的|两组共有的)(?:的)?批次|\b(?:shared|common|overlapping|same)[- ](?:batch(?:es)?)\b"
)
unrestricted = rx(
    r"全部批次|所有批次|全批次|不限制批次|不限批次|取消批次限制|\b(?:all batches|without (?:the )?batch (?:restriction|filter)|unrestricted batches)\b"
)
broad = rx(
    r"(?:全(?:部|部位|器官|组织|结肠|回肠)|整个|整段|原来(?:的)?(?:比较|结果|结肠|回肠)|原始(?:的)?(?:比较|结果|结肠|回肠)|不分(?:层|肠段)|所有肠段|未分层|原比较)|\b(?:(?:whole|entire|full|pooled|original|broad) (?:organ|comparison|cohort|tissue|ileum|colon|result)|all sites|all segments|unstratified)\b"
)
mixed = rx(r"升结肠|降结肠|\b(?:ascending|descending)(?: colon)?\b")
clinical = rx(
    r"探针|蛋白|甲基|空间|单细胞|细胞|分型|分期|年龄|性别|疾病对照|治疗|预后|复发|原因|设计|药|机制|血|皮肤|滑膜|哮喘|诊断|危险|预测|肿瘤|因果|排除|去掉|剔除|不要|不看|增减|调整|矫正批次|校正批次|批次校正|通路|\b(?:RA|OA|SLE|probes?|protein\w*|methyl\w*|spatial|bulk|RNA[- ]?seq|patient-level|cells?|clinical|response|treatment|treat|drug|dosing|sex|medication|design|blood|skin|mechanism|age|stage|cancer|omit|remove|exclude|without patients|except|batch[- ](?:adjust\w*|correct\w*)|adjust(?:ed)? for batch|causes?|programs?)\b"
)
units = rx(
    r"配对|供者|多少人|几个人|独立患者|人数|病人|样本量|几份|重复(?:测量|取样|取材)|\b(?:donors?|people|pair(?:ed|ing)?|independent|participants?|subjects?|how many (?:biopsies|measurements|patients|samples))\b"
)
detail = rx(
    r"显著|方向|效应|差多少|差异|置信区间|[Pq]值|校正后|哪.?组更高|\b(?:significant|higher|effect|confidence interval|difference|direction|[pq][- ]?values?|BH|CI)\b"
)
full_set = rx(
    r"(?:换回|回到|返回|改看|看)?(?:所有研究|全部研究|其他研究|所有项目|全部项目)|(?:back to |show |return to )?all (?:studies|projects)"
)
direct = rx(r"直接比|相互比较|\b(?:versus|vs\.?|against|compare)\b|相比|比较|对比")
flip = rx(
    r"(?:交换|调换|对调|反转)(?:两组|组别|方向|顺序)?|反过来|反向|\b(?:flip|swap|reverse)(?: (?:the )?(?:comparison|arms|groups|direction|order))?\b"
)
reverse_order = rx(
    r"(?:健康|对照).*(?:对比|相比|比较|vs|与|和|比|较|对|versus).*(?:UC|CD|发炎|克罗恩|溃疡性结肠炎)|\b(?:healthy|controls?).*\b(?:vs|versus|compared with|compared to)\b.*(?:\bUC\b|\bCD\b|crohn|ulcerative)"
)
word = rx(r"(?<![A-Za-z0-9_.-])[a-z][a-z0-9_.-]{0,38}(?![A-Za-z0-9_-])")
reserve = set(
    (
        "UC CD HC AND A OR AN P Q AS BOTH BH FDR ME TO BY ON IN IF OF WITH IS WHICH ALL NEW NO VS WAS THE HAS DID ARE DO FOR AT IT CI SHOW FROM HOW MANY PATIENTS TWO GROUPS BETWEEN USE TEST RESULT RESULTS RNA GENE LEVEL CONTROL CASE CHANGE HEALTHY CONTROLS THIS THAT WHAT SIDE TO SAME STUDY ONLY HERE UP ANY TESTS SAMPLE SAMPLES GSE179285 BACK NORMAL MAY HIS HERS PRIMARY SIGNIFICANT DIFFERENCE STATUS INFLAMED INFLAMMATION ALL MEAN PROBE RESET JUST RETURN GOT WHICH PAIRED SIGMOID ILEUM COLON ILEAL COLONIC SCOPE"
    ).split()
)


def parse(q):
    if not isinstance(q, str) or not 0 < len(q) <= 220:
        return
    x = q.strip(" ,，。?？.!！\n\t")
    if not x or subset307.RESET(x) or clinical.search(x):
        return
    if crit := subset307.CRIT.fullmatch(x):
        cut = float(crit["cut"])
        if 0 < cut <= 0.5:
            return dict(
                stats=True, metric="p" if crit["kind"].lower().endswith("p") else "q", cut=cut
            )
        return
    if re.search(r"[<>=≤≥＜＞]|[.][0-9]|阈值|threshold", x, re.I):
        return
    if full_set.fullmatch(x):
        return dict(studies=True)
    from research68 import blocked

    if blocked(q):
        return
    src = [v.upper() for v in subset307.ACCESSION.findall(x)]
    if src and set(src) != {PROJECT}:
        return
    rest = request.sub(" ", x)
    dis = set("UC" if uc.fullmatch(z) else "CD" for z in dx.findall(rest))
    if len(dis) > 1:
        return
    rest = dx.sub(" ", rest)
    loc = [k for k, v in segments.items() if v.search(rest)]
    if len(loc) > 1:
        return
    filters = {}
    if loc:
        rest = segments[loc[0]].sub(" ", rest)
        filters["region"] = loc[0]
        filters["organ"] = "ileum" if loc[0] == "terminal ileum" else "colon"
    orgs = set("colon" if re.match("结肠|colon", s, re.I) else "ileum" for s in site.findall(rest))
    if loc:
        orgs.add(filters["organ"])
    if len(orgs) > 1:
        return
    if orgs:
        filters["organ"] = next(iter(orgs))
    if mixed.search(rest):
        filters["error"] = "site"
    states = set("uninflamed" if inactive.search(s) else "inflamed" for s in status.findall(rest))
    # The reference may explicitly be described as uninflamed.
    if len(states) == 2 and re.search(
        r"未发炎(?:的)?(?:对照|健康)|uninflamed (?:healthy )?controls?", rest, re.I
    ):
        states = {"inflamed"}
    if len(states) > 1:
        if direct.search(x):
            filters["error"] = "status"
        filters["status"] = ""
    elif states:
        filters["status"] = next(iter(states))
    if batch.search(x):
        filters["batches"] = "shared"
    if unrestricted.search(x):
        if "batches" in filters:
            return
        filters["batches"] = "all"
    if broad.search(x) and not unrestricted.search(x):
        if states or loc or "batches" in filters:
            filters["error"] = "broad"
        filters.update(region="", status="", batches="original")
    if "organ" in filters and not states and not loc and not "batches" in filters:
        filters["batches"] = "original"
    if dis:
        filters["dx"] = next(iter(dis))
    if flip.search(rest):
        filters["flip"] = True
    if reverse_order.search(x):
        filters["reverse"] = True
    if units.search(rest):
        filters["units"] = True
        if re.search(
            r"供者(?:模型|级)|按供者|仅限供者|只看供者|donor[- ](?:level|models?|contrasts?)|paired (?:analysis|model) only",
            rest,
            re.I,
        ):
            filters["error"] = "donors"
    if detail.search(rest):
        filters["stats"] = True
    words = [w.strip(".") for w in word.findall(rest)]
    genes = {
        symbol(w)
        for w in words
        if w.upper() not in reserve
        and symbol(w)
        and (w.upper() == w or any(i.isdigit() for i in w) or w == symbol(w))
    }
    unknown = [
        w
        for w in words
        if not symbol(w)
        and w.upper() not in reserve
        and re.fullmatch(r"[A-Z][A-Z0-9_-]*[0-9][A-Z0-9_-]*", w)
    ]
    if len(genes) > 1 or len(unknown) > 1 or genes and unknown:
        return
    if genes:
        filters["gene"] = next(iter(genes))
    elif unknown:
        filters["gene"] = ""
    if "gene" in filters and not src and not states and not loc and not dis and not orgs:
        if not filters.get("stats") and not subset307.GENE.fullmatch(x):
            return
    if src:
        filters["project"] = True
    if not filters:
        return
    if "stats" in filters and subset307.SIGNF(x) and "批次" not in x:
        filters["metric"] = "q"
    return filters


def from_row(k, g, rev=False):
    return dict(
        gene=g,
        dx=k["dx"],
        organ=k["organ"],
        region=k["region"],
        status=k["status"],
        batches=k["batches"],
        reverse=rev,
    )


def new_query(op):
    if "gene" not in op or not op.get("dx"):
        return False
    return "organ" in op and (
        "project" in op
        or any(k in op for k in ("region", "status", "error"))
        or op.get("batches") in ("all", "shared")
    )


def apply(s, op):
    s = dict(s)
    for key in ("units", "stats", "metric", "cut"):
        s.pop(key, None)
    if any(k in op for k in ("batches", "organ", "dx", "region", "status", "studies")):
        s.pop("error", None)
    if any(k in op for k in ("batches", "organ", "dx", "region", "status", "project")):
        s.pop("studies", None)
    if op.get("organ") and op["organ"] != s["organ"]:
        s.update(region="", status="", batches="original")
    if op.get("batches") == "original":
        s.update(region="", status="")
    elif ("status" in op or op.get("region")) and s["batches"] == "original":
        s["batches"] = "all"
    if op.get("flip"):
        s["reverse"] = not s["reverse"]
    s.update({k: v for k, v in op.items() if k not in ("project", "flip")})
    if not s.get("region") and s["batches"] != "original":
        regions = {k["region"] for k in available(s["dx"], s["organ"], batches=s["batches"])}
        if len(regions) == 1:
            s["region"] = next(iter(regions))
    return s


def direct_query(op):
    return apply(
        dict(
            dx=op["dx"], organ=op["organ"], region="", status="", batches="original", reverse=False
        ),
        op,
    )


def organ_state(a, h):
    if not h:
        return
    previous = h[-1]["question"]
    base = subset307.state(a, previous, h[:-1]) or t3.resolve(a, previous, h[:-1])
    if (
        not base
        or base.get("diseases") != ["UC"]
        or base.get("sites") != ["Colon"]
        or len(base.get("genes", ())) != 1
        or base.get("control") not in ("healthy", "any")
        or base.get("only") not in (None, [], [PROJECT])
        or PROJECT in base.get("exclude", [])
        or base.get("kind") == "bulk"
        or base.get("donors")
        or base.get("invalid")
    ):
        return
    return dict(
        dx="UC",
        organ="colon",
        region="",
        status="",
        batches="original",
        reverse=False,
        gene=base["genes"][0],
    )


def state(a, q, h, anchor=None):
    op = parse(q)
    if not op:
        return
    if new_query(op):
        return dict(direct_query(op), fresh=True)
    if "gene" in op and "dx" in op and "organ" in op and not op.get("project"):
        return
    if not h and not anchor:
        return
    local = any(k in op for k in ("region", "status", "error", "batches"))
    turns = [op]
    s = None
    for i in range(len(h) - 1, max(-1, len(h) - 25), -1):
        turn = h[i]
        prior = turn.get("question", "")
        if anchor and (
            re.match(r"(?i)^explain\b|^解读这张图|^解释这个结果", prior.strip())
            or turn.get("reset")
        ):
            break
        action = parse(prior)
        if action and new_query(action):
            s = direct_query(action)
            break
        if (
            not anchor
            and local
            and (
                not action
                or "gene" in action
                and "dx" in action
                or action.get("project")
                or action.get("studies")
            )
        ):
            s = organ_state(a, h[: i + 1])
            if s:
                break
        if not action or turn.get("reset"):
            break
        local = local or any(k in action for k in ("region", "status", "error", "batches"))
        turns.append(action)
    if anchor and not s:
        s = anchor
    if not s:
        return
    for action in reversed(turns):
        s = apply(s, action)
    if "gene" not in s or s["dx"] not in ("CD", "UC"):
        return
    return s
