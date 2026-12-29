"""A narrow optional comparison operation. Never parse claims from a prior answer."""

import re
from colon310 import rt

PRESETS = ("Compare all and shared batches", "比较所有批次与共同批次")


def rx(expr):
    return re.compile(expr, re.I | re.ASCII)


BOTH = rx(
    r"两(?:种|个)(?:范围|批次范围|批次筛选|结果)|两个批次范围|所有和共同批次|全部和共同批次|(?:all|full) (?:and|vs\.?|versus|or) (?:the )?(?:common|shared|overlapping) batches|both (?:batch )?(?:scopes|filters|sets of batches)"
)
EXPLICIT = rx(
    r"并排|并列|前后|变化了多少|有何变化|改变结论|结论变|敏感性|稳健|对比一下|side[- ]by[- ]side|before and after|how (?:do|does|did|would) .{0,40}(?:change|differ)|how (?:robust|sensitive)|sensitivity (?:to|analysis)"
)
ACTUAL = rx(
    r"共同批次|共有批次|共用批次|共享批次|相同批次|批次限制|batch restriction|(?:common|shared|overlapping)[- ]batches"
)
TOPIC = rx(
    r"独立(?:重复|验证|复现|队列|样本)|配对|批次效应|交互|批次(?:影响|决定|引起|造成|有影响)|效应差异|效应值变化|对照|样本|测量|病例|人数|供者|患者|多少人|显著性|置信区间|结论变|区间变|显著|解释|如何理解|减少了多少|保留了多少|方向一致|通过校正|\b(?:batch (?:effects?|confounding)|interactions?|independent|replication|paired|matched|controls?|measurements?|cases?|biopsies|samples?|donors?|people|patients?|nested|precision|uncertainty|significance|significant|overlap|interpret|directions?|effect difference|changed)\b"
)
WHY_BLOCK = rx(
    r"GSE|[0-9]|[><=]|\bUC\b|\bCD\b|(?:共同|所有|共享|全部)批次|例数至少|同一位|对照组以外|组织|部位|肠|计算|直接比|目的是|死亡|预防|治疗|皮肤|哮喘|药|仅看|只看|换成|哪一种疾病|怎么做|如何做|调批次|模型|分层|配对分析|donor.level|treatment|studies|research design|compare (?:all|only)|only|change (?:to|the gene)|unrelated|single cell"
)
WORDS = set(
    (
        "are can could would were do does did is these the this results result comparisons comparison they two truly an a mean show prove demonstrate support represent reflect establish indicate count as evidence of suggest independent due to there any why what explain how many much we keep lose has have changed in share reuse using use same both groups group and effects effect differences difference was after restriction about that for interpret should i it statistically significant batch interaction interactions studies replication validation analyses confirmation validations replications paired matched controls control measurements measurement cases case biopsies samples sample people donors donor patient patients nested precision uncertainty loss significance change overlap retained reused dropped identical lost removed left kept remain discarded common each here differ effect direction directions agree one"
    ).split()
)


def why(q):
    if not isinstance(q, str) or len(q) > 88:
        return False
    x = q.strip(" .,?!;。？！")
    if x.lower() in (
        "why",
        "how should i interpret this",
        "what does this mean",
        "what does it mean",
        "方向一致吗",
        "为什么",
    ):
        return True
    if WHY_BLOCK.search(x) or not TOPIC.search(x) or rt.clinical.search(x) or rt.status.search(x):
        return False
    if re.search("[一-龥]", x):
        return not re.search("[a-z]", x, re.I)
    return set(x.lower().split()) <= WORDS


def pair_query(q):
    """Normalize only explicit requests for the two batch ranges."""
    if not isinstance(q, str) or len(q) > 220 or not q:
        return
    if not (
        BOTH.search(q)
        or rt.unrestricted.search(q)
        and rt.batch.search(q)
        or ACTUAL.search(q)
        and EXPLICIT.search(q)
    ):
        return
    if rt.clinical.search(q) or rt.subset307.RESET(q) or rt.units.search(q):
        return
    if (
        rt.status.search(q)
        and len(set(rt.status.findall(q))) > 1
        and not re.search(r"uninflamed controls?|未发炎对照", q, re.I)
    ):
        return
    if re.search(
        r"同一位|样本量|独立样本|治疗|mixed batches|different batches|all studies|所有研究|全部研究",
        q,
        re.I,
    ):
        return
    clean = BOTH.sub(" ", rt.unrestricted.sub(" ", rt.batch.sub(" ", q)))
    if rt.broad.search(clean):
        return
    # Normalization is only for the S310 state machine. A paired answer keeps
    # two source sets and never folds them into a single test.
    canonical = clean.strip(" !,?.。？！") + " all batches"
    op = rt.parse(canonical)
    if op and op.get("batches") == "all" and not op.get("units"):
        return canonical


def history(h):
    """Return derived operation history, pending comparison flag, prior pair use."""
    fresh = list(h)
    active = False
    seen = False
    for i in range(max(0, len(h) - 25), len(h)):
        turn = h[i]
        q = turn.get("question", "")
        if turn.get("reset"):
            active = seen = False
        norm = pair_query(q)
        if norm:
            active = seen = True
            fresh[i] = dict(turn, question=norm)
        elif active and why(q):
            fresh[i] = dict(turn, question="effect direction")
        elif active:
            op = rt.parse(q)
            if not op or set(op) - {"stats", "flip", "metric", "cut"}:
                active = False
    return fresh, active, seen


def resolve(a, q, h, anchor):
    norm = pair_query(q)
    if not norm and not any(
        isinstance(t.get("question"), str)
        and (
            "批次" in t["question"]
            or "范围" in t["question"]
            or re.search("batch|both scopes", t["question"], re.I)
        )
        for t in h[-25:]
    ):
        return
    prior, active, seen = history(h)
    if not norm and not seen:
        return
    if active and why(q):
        norm = "effect direction"
    op = rt.parse(q)
    if not norm and active and op and set(op) <= {"stats", "flip", "cut", "metric"}:
        norm = q
    if not norm and not op:
        return
    s = rt.state(a, norm or q, prior, anchor)
    if not s:
        return
    # A generic batch comparison must not silently broaden an explicitly
    # unsupported narrower site, within-disease contrast or donor-only request.
    if norm and prior and not rt.new_query(rt.parse(norm) or {}):
        before = rt.state(a, prior[-1].get("question", ""), prior[:-1], anchor)
        if (
            before
            and before.get("error")
            and not any(k in (rt.parse(norm) or {}) for k in ("region", "dx", "organ", "status"))
        ):
            s["error"] = before["error"]
    # Never redirect an explicit ordinary organ question into a prior range.
    if not norm:
        if rt.new_query(op):
            return
        return "single", s
    return "pair", s
