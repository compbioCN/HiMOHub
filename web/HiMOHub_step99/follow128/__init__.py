"""Preserve the measured SLE visit and its baseline reference in donor queries."""

import re
from collections import defaultdict
from dataclasses import dataclass
from functools import wraps, lru_cache


def rx(s):
    return re.compile(s, re.I)


SLE = rx(
    r"红斑狼疮(?!性?肾炎)|狼疮(?!性?肾炎)|(?<![a-z0-9])sle(?![a-z0-9])|\blupus\b(?! nephritis)"
)
VISIT = rx(r"随访|纵向|访视|时间点|\b(?:follow[- ]?ups?|longitudinal|time ?points?|visits?)\b")
ALL = rx(
    r"所有时间|所有访视|各时间|全部时间|两个时间|两个访视|\b(?:all|both) (?:time ?points?|visits?|follow[- ]?ups?)\b"
)
TREAT = rx(
    r"治疗|用药|药物|安慰剂|干预|疗效|应答|缓解|输注|给药|免疫抑制|手术|\b(?:treat\w*|therap\w*|post[- ]?treatment|drug|medication|placebo|respond\w*|remission|intervention|infusion|car[- ]?t)\b"
)
CONTROL = rx(
    r"健康|独立对照|研究对照|健康对照|(?<!基线)对照(?:组|相比)?|\b(?:healthy|independent controls?|study controls?|(?<!baseline )controls?)\b"
)
BASE = rx(r"基线|初访|\bbase(?:line)?\b")
BOTH = rx(r"和|与|及|且|均|同时|都有|全部|各自|\b(?:both|and|each|all)\b")
ANY = rx(r"或者|或|任一|至少一个|\b(?:or|either|any)\b")
DIRECT = rx(
    r"直接|相比|差异|比较|高于|低于|相对|之间|变化|对比|减去|到|至|\b(?:direct(?:ly)?|vs\.?|versus|compare\w*|between|change|from|than|minus|difference)\b"
)
CROSS = rx(
    r"(?:与|和|相对|相比)(?:第?\s*\d+|[dm]\d+).{0,8}(?:相比|比较|比呢)|\b(?:compare (?:it|this|that|these|those) (?:to|with)|compared (?:with|to)|versus|vs)\b"
)
NONBLOOD = rx(
    r"肾脏?|尿液?|血清|滑液|脑脊液|唾液|血浆(?!细胞)|\b(?:kidneys?|renal|urine|urinary|sera|serum|saliva|csf|cerebrospinal fluid|plasma(?! cells?))\b"
)
BROAD = rx(
    r"髓系|免疫细胞|基质细胞|淋巴细胞|\b(?:myeloid|stromal|immune cells?|lymphocytes?|lymphoid)\b"
)
BLOOD = rx(r"血液|外周血|血中|\bblood\b")
OVERLAP = rx(
    r"同一批|共同供者|交集|重叠人数|同一组患者|\b(?:overlap|same participants|same group|all three visits|shared donors)\b"
)
IGNORE = rx(
    r"排除|不要|除外|细胞通讯|比例|组成|空间|甲基化|蛋白|\b(?:not|exclude\w*|without|except|proportions?|composition|prote\w*|bulk|spatial|methyl\w*|array|microarray|pathway|survival)\b"
)
BARE = rx(
    r"^(?:(?:at |on |第)?(?:\d+\s*(?:天|日|周|月|个月|days?|months?|weeks?)|(?:day|month|week|[dwm])[- ]*\d+)|(?:all|both) (?:visits?|time ?points?)|(?:un)?paired(?: donors?)?|所有时间点|只看配对|(?:非|不)?配对|[bt]\s*(?:cells?|细胞))(?:呢|吗)?[ ？?!.。]*$"
)
GENE = rx(
    r"^(?:is |was )?([a-z][a-z0-9-]{1,24})\s*(?:(?:higher|lower|upregulated|downregulated)|(?:是否)?(?:上调|下调|升高|降低)吗?)?[ ？?!.。]*$"
)
TIMES = {("day", 28): "D28", ("month", 3): "M3"}
COLLECTION = "https://cellxgene.cziscience.com/collections/6c147b03-08e4-4bb7-afb7-2bcc0a814b65"


def install(agent):
    """Install after the Step 120 comparators without changing their rows or URLs."""
    import agent70 as mod

    if getattr(mod, "_follow128", False):
        return agent
    parse0, match0, contrasts0, summary0 = mod.parse, mod.relevant, mod.contrasts, mod.summarize
    active0 = mod.active
    projects = {}
    for i in (30, 31, 32):
        row = agent.byid[agent.b.S[i]["idx"]]
        if row["sc"] == i and row["url"] == COLLECTION:
            projects[row["project"]] = row["title"]

    @lru_cache(maxsize=1)
    def visits32():
        from conditions73 import group_counts

        data = group_counts(32, "local", None, "r_visit")
        return {r["label"]: (r["n"], r["donors"]) for r in data["rows"]}

    @dataclass(frozen=True)
    class Visit(mod.Plan):
        regular: mod.Plan = mod.Plan()
        require_all: bool = False
        blocker: str = ""

    def parse(q, prev=mod.Plan()):
        c = parse0(q, prev)
        prior = isinstance(prev, Visit)
        if not (SLE.search(q) or prior):
            return c
        # A new explicit diagnosis and visit supersede a previous study's
        # lesion, drug or anatomical qualifiers.
        if prev.kind and not prior and SLE.search(q) and (VISIT.search(q) or mod.visits(q)):
            c = parse0(q)
        if (
            IGNORE.search(q)
            or TREAT.search(q)
            or c.drugs
            or c.unknown
            or c.kind in ("lesion", "inflamed", "direct")
        ):
            return c
        text = re.sub(r"(?<![a-z0-9])(day|month|week|d|m|w)[-‐‑–](?=\d)", r"\1", q, flags=re.I)
        text = re.sub(r"(?:二十八|廿八)(?=天|日)", "28", text)
        text = re.sub(r"三(?=个月|月)", "3", text)
        times = tuple(dict.fromkeys(mod.visits(text)))
        if not (times or VISIT.search(q) or prior):
            return c
        if prior and not times and not VISIT.search(q) and mod.CONTROL.search(q):
            return c
        if not times and prior and not ALL.search(q):
            times = prev.times
        reason = ""
        if NONBLOOD.search(q):
            reason = "tissue"
        elif BROAD.search(q):
            reason = "broad"
        elif CONTROL.search(q):
            reason = "external"
        elif OVERLAP.search(q):
            reason = "overlap"
        elif any(x not in TIMES for x in times):
            reason = "unsupported"
        elif not BASE.search(q) and (
            len(times) > 1
            and DIRECT.search(q)
            or prior
            and len(prev.times) == len(times) == 1
            and prev.times != times
            and CROSS.search(q)
        ):
            reason = "direct"
        elif prior and not mod.visits(text) and not ALL.search(q) and not BASE.search(q):
            if prev.blocker != "broad" and not (prev.blocker == "tissue" and BLOOD.search(q)):
                reason = prev.blocker
        require_all = (
            len(times) > 1
            and not ANY.search(q)
            and (bool(BOTH.search(q)) or prior and prev.require_all)
        )
        return Visit(
            kind="follow128",
            regular=parse0(q),
            times=times,
            pair=c.pair or (prev.pair if prior else 0),
            sites=c.sites,
            classes=c.classes,
            inherited=c.inherited,
            require_all=bool(require_all),
            blocker=reason,
        )

    def active(p, c):
        if isinstance(c, Visit) and p["diseases"] != ["SLE"]:
            return active0(p, c.regular)
        return active0(p, c)

    def match(a, p, c, r):
        if not isinstance(c, Visit):
            return match0(a, p, c, r)
        if p["diseases"] != ["SLE"]:
            return match0(a, p, c.regular, r)
        if c.blocker and not (c.blocker == "broad" and p["populations"]):
            return False
        if r["project"] not in projects or r["category"] != "followup" or not r["paired"]:
            return False
        if (r["dx"], r["ref"], r["tissue"]) != ("01.02", "Base", "blood") or r[
            "case"
        ] not in TIMES.values():
            return False
        if c.times and not any(r["case"] == TIMES[t] for t in c.times):
            return False
        return match0(a, p, c, r)

    def contrasts(a, p, c):
        if not isinstance(c, Visit) or p["diseases"] != ["SLE"]:
            yield from contrasts0(a, p, c.regular if isinstance(c, Visit) else c)
            return
        rows = list(contrasts0(a, p, c))

        def key(s):
            return (s["project"], s["gene"], s["level"], s["label"])

        found = defaultdict(set)
        for row in rows:
            s = row["stats"]
            found[key(s)].add(s["case"])
        for row in rows:
            s = row["stats"]
            if c.require_all and len(found[key(s)]) != len(c.times):
                continue
            s["collection_url"] = COLLECTION
            s["study_title"] = projects[s["project"]]
            s["category"] = "followup"
            yield row

    def summarize(a, q, p, c, rows):
        if not isinstance(c, Visit) or p["diseases"] != ["SLE"]:
            return summary0(a, q, p, c.regular if isinstance(c, Visit) else c, rows)
        t = lambda en, zh: zh if p["zh"] else en
        if not rows:
            reason = {
                "broad": t(
                    "Select a single cell type for SLE follow-up. The Myeloid Cells project contains several cell classes.",
                    "请选择单一细胞类型查询狼疮随访。Myeloid Cells 项目包含多个细胞大类。",
                ),
                "tissue": t(
                    "No registered paired SLE follow-up model matches that specimen. The indexed comparisons use blood.",
                    "没有符合该样本要求的狼疮随访配对模型。已登记的比较使用血液。",
                ),
                "direct": t(
                    "No direct D28 versus M3 test is registered. Each follow-up was compared with baseline.",
                    "没有第28天与第3个月的直接比较。现有模型分别与基线比较。",
                ),
                "external": t(
                    "No SLE follow-up model compares these visits with healthy or study controls. The reference is the same participants at baseline.",
                    "现有狼疮随访模型以同一供者的基线为参照，没有与健康或研究对照的直接比较。",
                ),
                "overlap": t(
                    "Separate paired models do not establish the number of distinct participants shared across visits and projects.",
                    "单项配对模型无法确认跨访视、跨项目去重后的共同供者人数。",
                ),
                "unsupported": t(
                    "No paired SLE model matches all requested visits. Registered follow-ups are D28 and M3 relative to baseline.",
                    "没有覆盖所问访视的狼疮配对模型。已登记的随访比较为第28天和第3个月分别对基线。",
                ),
            }.get(c.blocker)
            return mod.response(
                q,
                [
                    reason
                    or t(
                        "No paired SLE follow-up model or gene test matches these filters.",
                        "没有符合这些条件的狼疮配对随访模型或基因检验。",
                    )
                ],
            )
        out = summary0(a, q, p, c, rows)
        group = defaultdict(list)
        for row in rows:
            s = row["stats"]
            group[s["study_title"]].append(s)
        if not p["genes"]:
            parts = []
            for title, items in group.items():
                units = []
                for s in items:
                    n = s["n_donors"]
                    visit = s["case"]
                    label = "" if s["level"] == "all" else " " + s["label"]
                    units.append(
                        t(
                            f"{visit}{label} ({n} paired donors)",
                            f"{visit}{label}（{n} 名配对供者）",
                        )
                    )
                parts.append(title + t(" project, ", " 项目 ") + t(", ", "、").join(units))
            out["answer"] = (
                t(
                    "Paired SLE blood models compare each visit with baseline. ",
                    "狼疮血液配对模型分别将各次随访与同一供者基线比较。",
                )
                + t(". ", "。").join(parts)
                + t(".", "。")
            )
            if (
                c.require_all
                and set(group) == {"Myeloid Cells", "T Cells"}
                and all(r["stats"]["level"] == "all" for r in rows)
            ):
                if visits32().get("D28") and visits32().get("M3"):
                    out["answer"] += t(
                        " The B Cells project records both visits and has a paired model only for M3.",
                        "B Cells 项目登记了两次访视，仅有 M3 的配对模型。",
                    )
        if len(group) > 1:
            out["answer"] += t(
                " These projects belong to one CELLxGENE collection. Do not add their donor counts.",
                "这些项目来自同一个 CELLxGENE 合集，供者数不能相加。",
            )
        return out

    run0 = agent.run

    def carry(q):
        if mod.FOLLOW.search(q):
            return q
        text = q.strip()
        gene = GENE.fullmatch(text)
        if (
            BARE.fullmatch(text)
            or gene
            and agent.route(gene[1].upper())["genes"] == [gene[1].upper()]
        ):
            return "只看" + q if re.search("[一-鿿]", q) else "What about " + q
        return q

    @wraps(run0)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None and history and isinstance(question, str):
            local = list(history)
            scoped = False
            for i in range(max(0, len(local) - 8), len(local)):
                turn = local[i]
                text = turn.get("question", "") if isinstance(turn, dict) else ""
                if not isinstance(text, str) or not text:
                    scoped = False
                    continue
                if turn.get("reset"):
                    scoped = False
                if SLE.search(text):
                    scoped = isinstance(parse(text), Visit)
                elif scoped:
                    revised = carry(text)
                    if revised != text:
                        local[i] = dict(turn, question=revised)
                    if (
                        TREAT.search(text)
                        or mod.CONTROL.search(text)
                        or not mod.FOLLOW.search(revised)
                    ):
                        scoped = False
            if scoped:
                history = local
                question = carry(question)
        return run0(question, online=online, emit=emit, history=history, chart=chart)

    agent.run = run
    mod.parse, mod.relevant, mod.contrasts, mod.summarize = parse, match, contrasts, summarize
    mod.active = active
    mod._follow128 = True
    return agent
