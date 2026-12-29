"""Follow an exact paired subtype and one gene across a single stored contrast."""

from functools import wraps
from math import isfinite
from urllib.parse import quote
import re


def rx(s):
    return re.compile(s, re.I)


_ZH = rx("[一-鿿]")
_SUB = rx(r"亚群|亚型|\b(?:subtypes?|subsets?|subpopulations?)\b")
_SAME = rx(
    r"同向|相同方向|方向相同|方向一致|变化一致|相同(?:的)?变化|同样(?:的)?变化|也(?:出现|有|是|发生|表现).*?(?:变化|改变)|\bsame (?:sign|direction|change|effect)s?\b|\balso (?:showed|had|exhibited) (?:this|that) change\b|\bconcordant\b"
)
_TEST = rx(r"检验|受检|测试|\b(?:un)?test(?:s|ed|ing)?\b")
_NEG = rx(r"没|未|没有|\b(?:not|never|untested)\b")
_ALL = rx(r"全部|所有|\ball\b")
_TABLE = rx(r"原表|结果表|证据|原始表|\b(?:tables?|evidence)\b")
_SIG = rx(r"显著|\bsignificant(?:ly)?\b")
_CN = rx(
    r"请问|请|帮我|看看|列出|列举|告诉我|给我|查看|只看|仅看|展示|显示|看|有|哪些|哪几个|什么|几种|几个|多少|什么|同一个|同一|同|该|当前|项目|研究|部位|组织|模型|比较|里|中|的|其他|其它|还有|还|也|出现|发生|表现|这个|这种|这个|这一|一样|变化|改变|相同|一致|同向|同样|方向|配对|治疗前后|过|未|没有|没|检验|检测|受检|测试|测|它|该基因|基因|了|都|在|所有|全部|原始表|原表|结果表|证据|和|显著|细胞|呢|吗|[.?!！？,，。\s]"
)
_EN = set(
    "what which where how many list only show give tell me please can could you of in at from other cell also showed showing exhibited changed change changes have had has was is were are did do does a the and same this that these study project comparison contrast site tissue model paired with direction as it its gene tested test tests testing not never untested for just those all original results tables table open evidence significant significantly concordant effect effects sign".split()
)
_REF = rx(
    r"升结肠|降结肠|直肠|乙状结肠|末端回肠|回肠末端|克罗恩病|溃疡性结肠炎|利生奇珠单抗|瑞莎珠单抗|利生奇单抗|阿达木单抗|托法替布|托法西替尼|安慰剂|第?\s*\d{1,3}\s*(?:天|日|周|个?月)|(?<![a-z0-9])(?:CD|UC|ascending colon|descending colon|rectum|rectal|sigmoid|terminal ileum|crohn(?:’s|\'s)? disease|ulcerative colitis|tofacitinib|tofa|adalimumab|placebo|pbo|risankizumab|(?:day|week|month)\s*\d{1,3})(?![a-z0-9])"
)
_SHORT = rx(
    r"^(?:请|仅看|只看|限于|限定|只|看|请看|第|的|呢|就|在|\b(?:only|in|the|to|just|for|at|restrict|limit|show|me|please)\b|[.?!,，？！。·:：\s])*$"
)


def _intent(s):
    if not _SUB.search(s) or len(s) > 140:
        return
    plain = _SUB.sub(" ", s)
    if _ZH.search(s):
        if _CN.sub("", plain):
            return
    elif set(re.sub(r"[?!.,]", " ", plain.lower()).split()) - _EN:
        return
    if _SAME.search(s) and not (_NEG.search(s) or _TEST.search(s)):
        return "strong" if _SIG.search(s) else "same"
    if _TEST.search(s) and not _SIG.search(s):
        return "missing" if _NEG.search(s) else "tested"
    if _ALL.search(s) and _TABLE.search(s):
        return "all"


# These ellipses are enabled only after an explicit subtype comparison.
_ELLIPSIS = {
    "tested": rx(r"只看检验过(?:它)?的|只看受检的|only (?:the )?tested(?: ones)?"),
    "missing": rx(
        r"哪些(?:没|未|没有)检验(?:过)?(?:它)?|只看未检验的|only (?:the )?untested(?: ones)?"
    ),
    "same": rx(r"只看同向的|only (?:those )?in the same direction"),
    "strong": rx(r"只看显著同向的|只看同向且显著的|only significant ones in the same direction"),
}


def _short(s):
    return next(
        (mode for mode, rx in _ELLIPSIS.items() if rx.fullmatch(s.strip(" .。?？!！"))), None
    )


def _narrow(s):
    if not _REF.search(s) or not _SHORT.fullmatch(_REF.sub(" ", s)):
        return
    import agent70 as c

    plan = c.parse(s)
    ids = set()
    if re.search(r"(?<![a-z0-9])CD(?![a-z0-9])|克罗恩病|crohn", s, re.I):
        ids.add("02.01")
    if re.search(r"(?<![a-z0-9])UC(?![a-z0-9])|溃疡性结肠炎|ulcerative colitis", s, re.I):
        ids.add("02.02")
    if plan.unknown or not (plan.drugs or plan.times or plan.sites or ids):
        return
    if any(len(v) > 1 for v in (ids, plan.drugs, plan.times, plan.sites)):
        return
    return ids, plan


def _accept(x, condition, c):
    ids, p = condition
    return (
        (not ids or x["dx"] in ids)
        and (not p.sites or x["tissue"] in p.sites)
        and (not p.drugs or c.therapy(x) in p.drugs)
        and (not p.times or set(p.times).intersection(c.visits(x["case"])))
    )


def _branch(a, q, h):
    """Resolve the active, bounded branch only from its questions and reset flags."""
    if not h or not isinstance(q, str) or len(q) > 200:
        return
    from anchor151 import PREFIX
    import therapy211, coverage228, pick238, subtypes232

    now = PREFIX.sub("", q)
    if not (
        _SUB.search(now)
        or _REF.search(now)
        or _TABLE.search(now)
        or pick238._class_only(now)
        or _short(now)
    ):
        return
    if not _SUB.search(now) and not any(
        isinstance(x, dict) and _SUB.search(str(x.get("question", ""))[:200]) for x in h[-100:]
    ):
        return
    branch = []
    target = None
    for i, s, j in therapy211.trail(q, h):
        if i < len(h) and h[i].get("reset"):
            break
        intent = _intent(s)
        if intent:
            if target is None:
                target = intent
            branch.append((i, j, intent, None))
        elif short := _short(s):
            if target is None:
                target = short
            branch.append((i, j, None, None))
        elif pick238._class_only(s):
            pop = a.route(s)
            if len(pop["populations"]) != 1 or pop.subtypes or pop["genes"]:
                break
            branch.append((i, j, None, pop["populations"][0]))
        elif condition := _narrow(s):
            branch.append((i, j, None, condition))
        elif _TABLE.search(s) and coverage228.tag(s) == "tables":
            branch.append((i, j, None, None))
        else:
            break
    # Leave any existing scope restrictions before the first cross-subtype
    # request to S232. Only subsequent conditions may reduce its CID choices.
    while branch and not branch[-1][2]:
        branch.pop()
    if not branch or all(k in (None, "all") for _, _, k, _ in branch):
        return
    parent = branch[-1][1]
    if parent < 0 or parent >= len(h):
        return
    selected = h[: parent + 1]
    proxy = "How many paired donors?"
    menu = pick238._parse(a, proxy, selected)
    if menu and menu[0] != "choice":
        return
    spec = menu[1] if menu else subtypes232.prepare(a, proxy, selected)
    if not isinstance(spec, tuple):
        return
    p, plan, _, _, _, scope, largest, known, members = spec
    if len(p["genes"]) != 1 or len(p["accessions"]) != 1 or len(p.subtypes) != 1:
        return
    p["zh"] = bool(_ZH.search(now))
    return (
        p,
        target,
        known,
        scope,
        largest,
        [x[3] for x in reversed(branch) if x[3]],
        branch[0][1],
        parent,
    )


def _fmt(x):
    # Keep an estimate on the correct side of the displayed model threshold.
    if not x:
        return "0"
    v = f"{x:.3g}"
    return str(x) if float(v) == 0.05 and x != 0.05 else v


def _scope(p, m, c):
    return c.label(p, m).rsplit(" · ", 1)[0]


def _data(contrast, alltests):
    import agent70 as c, groups67

    ref = contrast
    models = [m for m in c.catalog() if m["cid"] == ref["cid"] and m["level"] == "subtype"]
    if not models:
        return
    labelkeys = {
        r["label"]: "_".join(sorted(r["keys"])) for r in groups67.rows(ref["id"], "subtype")
    }
    if len({m["label"] for m in models}) != len(models) or len({m["key"] for m in models}) != len(
        models
    ):
        return
    for m in models:
        if not (
            all(
                m[k] == ref[k]
                for k in ("id", "project", "source", "cid", "dx", "case", "ref", "tissue", "mode")
            )
            and labelkeys.get(m["label"]) == m["cluster"]
            and m["key"] == m["cid"] + "__" + m["cluster"]
            and m["paired"]
            and c.therapy(m)
            and m["n_case"] == m["n_ref"] == m["n_donors"] > 0
        ):
            return
        hit = alltests.get(m["key"])
        if hit:
            if (
                any(
                    hit[k] != m[k]
                    for k in (
                        "id",
                        "project",
                        "cid",
                        "label",
                        "cluster",
                        "n_donors",
                        "n_case",
                        "n_ref",
                        "tissue",
                        "case",
                        "ref",
                    )
                )
                or not all(isfinite(hit[k]) for k in ("effect", "lo", "hi", "p", "q"))
                or not (0 <= hit["p"] <= 1 and 0 <= hit["q"] <= 1)
            ):
                return
    return models


def _answer(a, q, h, p, mode, known, scope, largest, conditions, parent, anchor):
    from guard89 import guard89
    import agent70 as c

    zh = p["zh"]

    def t(cn, en):
        return cn if zh else en

    gene, acc = p["genes"][0], p["accessions"][0]
    base = p.subtypes[0]
    d = guard89.prompt(q, h, "entity")
    population = next((s for s in reversed(conditions) if isinstance(s, str)), None)
    d.update(
        version="HiMOAgent 245",
        scope=dict(p, populations=[population] if population else []),
        within245=dict(mode=mode, gene=gene, accession=acc, reference=base, population=population),
    )
    d["memory"].update(
        reset=False,
        intent="donor",
        topic=acc + " · " + gene + " · " + base,
        from_turn=parent + 1,
        source_turns=sorted({parent + 1, anchor + 1}),
    )

    def hint(text):
        d["result"]["answer"] = text
        return d

    ids = {r["cid"] for r in known}
    matches = [
        m
        for m in c.clinical70.query(gene=gene)["rows"]
        if m["cid"] in ids and m["level"] == "subtype"
    ]
    tests = {m["key"]: m for m in matches}
    if len(tests) != len(matches) or any(m["gene"].upper() != gene.upper() for m in matches):
        return hint(t("基因模型无法唯一匹配。", "No unique gene-to-model match."))
    rows = known
    if scope in ("tested", "missing"):
        rows = [x for x in rows if (x["key"] in tests) == (scope == "tested")]
    if largest and rows:
        maximum = max(r["n_donors"] for r in rows)
        rows = [r for r in rows if r["n_donors"] == maximum]
    for cond in conditions:
        if isinstance(cond, str):
            continue
        rows = [x for x in rows if _accept(x, cond, c)]
    if len(rows) != 1:
        d["within245"].update(choices=[r["cid"] for r in rows])
        if not rows:
            return hint(
                t(
                    "当前条件下没有匹配的亚群配对模型。",
                    "No paired subtype model matches the current selection.",
                )
            )
        opts = [_scope(p, r, c).split(" · ") for r in rows]
        # Only abbreviate repeated place or repeated treatment when each choice
        # uniquely identifies one of the original contrasts.
        choices = next(
            (
                [v[i] for v in opts]
                for i in (0, 1)
                if all(len(v) > i for v in opts) and len({v[i] for v in opts}) == len(opts)
            ),
            [" · ".join(v) for v in opts],
        )
        return hint(
            acc
            + " · "
            + gene
            + t(
                " 匹配多个比较，请先选定一项。", " matches multiple comparisons. Choose one first. "
            )
            + " / ".join(choices)
        )
    ref = rows[0]
    allrows = _data(ref, tests)
    if not allrows:
        return hint(t("无法核对原模型。", "Could not verify the original models."))
    d["within245"].update(cid=ref["cid"], cluster=ref["cluster"])
    dx = [abbr for abbr, detail in a.dx.items() if detail["disease_id"] == ref["dx"]]
    if len(dx) == 1:
        d["scope"]["diseases"] = dx
    if population:
        allrows = [m for m in allrows if a.cat["subtypes"].get(m["label"]) == population]
        if not allrows:
            return hint(
                acc
                + " · "
                + _scope(p, ref, c)
                + " · "
                + population
                + t(" 无可用亚群配对模型。", " has no paired subtype model here.")
            )
    hit = tests.get(ref["key"])
    direction = 0 if not hit or not hit["effect"] else (1 if hit["effect"] > 0 else -1)
    tested = [m for m in allrows if m["key"] in tests]
    others = [m for m in tested if m["key"] != ref["key"]]
    same = [m for m in others if tests[m["key"]]["effect"] * direction > 0]
    passed = [m for m in same if tests[m["key"]]["q"] < 0.05]
    missing = [m for m in allrows if m["key"] not in tests]
    k, n = len(tested), len(allrows)
    d["within245"].update(
        models=n,
        tested=k,
        other_tested=len(others),
        same_direction=len(same) if direction and others else None,
        matched_q05=len(passed) if direction and others else None,
    )
    # No cross-model significance claim. 'same' is a descriptive sign match.
    selected = {
        "same": [ref, *same],
        "strong": [ref, *passed],
        "tested": tested,
        "all": allrows,
        "missing": missing,
    }[mode]
    if mode in ("same", "strong") and not direction:
        selected = [ref, *others]
    selected = sorted(
        selected,
        key=lambda m: (m["key"] != ref["key"], tests.get(m["key"], {}).get("q", 2), m["cluster"]),
    )

    def measure(r):
        return f"log₂FC {r['effect']:+.3g} · BH q {_fmt(r['q'])}"

    def pairs(m):
        return t(str(m["n_donors"]) + " 名配对供者", str(m["n_donors"]) + " paired donors")

    prefix = acc + " · " + _scope(p, ref, c)
    prefix += t(" 与自身基线相比", " vs own baseline")
    if population:
        prefix += " · " + population
    prefix += " · " + t(
        f"{n} 个亚群模型中有 {k} 个检验了 {gene}。",
        f"{gene} was tested in {k} of {n} subtype models.",
    )
    parts = [prefix]
    details = []
    if mode in ("same", "strong"):
        if not hit:
            parts.append(
                t(
                    f"参考亚群 {base}（{pairs(ref)}）未检验该基因，无法判断同向变化。",
                    f"The reference subtype {base} ({pairs(ref)}) did not test this gene, so its direction is unknown.",
                )
            )
        else:
            parts.append(
                t("参考亚群 ", "Reference ")
                + base
                + " · "
                + measure(hit)
                + " · "
                + pairs(ref)
                + t("。", ".")
            )
            if hit["q"] >= 0.05:
                parts.append(
                    t(
                        "参考效应未通过原模型校正。",
                        "The reference estimate did not meet BH q < 0.05.",
                    )
                )
            if not direction:
                parts.append(
                    t(
                        "参考效应为零，无法定义同向变化。",
                        "The reference estimate is zero, so direction is undefined.",
                    )
                )
            elif not others:
                parts.append(
                    t(
                        "当前范围内无其他受检亚群。",
                        "No other subtype tested this gene in this selection.",
                    )
                )
            else:
                noun = "subtype" if len(others) == 1 else "subtypes"
                parts.append(
                    t(
                        f"其他 {len(others)} 个受检亚群中，{len(same)} 个效应估计同向，{len(passed)} 个同向且原模型 BH q < 0.05。",
                        f"{len(same)} of {len(others)} other tested {noun} had an effect in the same direction. Of these, {len(passed)} met BH q < 0.05 in their own model.",
                    )
                )
        details = [m for m in selected if m["key"] != ref["key"]]
    elif mode == "missing":
        parts.append(t(f"{len(missing)} 个未检验。", f"{len(missing)} not tested."))
        details = selected
    else:
        details = selected
    for m in details[:3]:
        r = tests.get(m["key"])
        parts.append(
            m["label"]
            + " · "
            + (measure(r) if r else t("未检验", "Not tested"))
            + " · "
            + pairs(m)
            + t("。", ".")
        )
    if len(details) > 3:
        parts.append(t("其余见原表。", "All rows are in the evidence."))
    if len(selected) > 1:
        parts.append(
            t(
                "同一供者可重复纳入，人数不可相加。",
                "Donors may recur across models. Counts cannot be added.",
            )
        )
    if (k > 1 or (hit and others and mode in ("same", "strong"))) and mode != "missing":
        parts.append(
            t(
                "跨亚群比较为探索性结果，q 值仅在各模型内校正。",
                "Cross-subtype comparisons are exploratory. BH q is adjusted within each model.",
            )
        )
    records = []
    for idx, m in enumerate(selected, 1):
        r = tests.get(m["key"])
        stats = {
            k: m[k]
            for k in (
                "project",
                "source",
                "key",
                "cid",
                "case",
                "ref",
                "tissue",
                "label",
                "cluster",
                "level",
                "paired",
                "n_donors",
                "n_case",
                "n_ref",
                "tier",
            )
        }
        stats.update(
            accession=acc,
            drug=c.therapy(m),
            requested_gene=gene,
            gene_tested=bool(r),
            gene=r["gene"] if r else "",
            tested_genes=m["genes"],
            reference_cluster=ref["cluster"],
            is_reference=m["key"] == ref["key"],
            same_direction=bool(r["effect"] * direction > 0)
            if r and direction and m["key"] != ref["key"]
            else "",
            q_scope="within_model",
        )
        if r:
            stats.update(unit="log2FC", **{key: r[key] for key in ("p", "q", "effect", "lo", "hi")})
        url = m["url"] + "&reverse71=0" + ("&gene=" + quote(r["gene"], safe="") if r else "")
        title = m["label"] + " · " + " + ".join(m["cluster"].split("_"))
        detail = (
            (measure(r) + " · P " + _fmt(r["p"]) if r else t("未检验", "Not tested"))
            + " · "
            + pairs(m)
            + " · "
            + m["case"]
            + " vs "
            + m["ref"]
        )
        records.append(
            dict(
                id="T" + str(idx),
                kind="Clinical contrast",
                stats=stats,
                title=title,
                url=url,
                finding=detail,
            )
        )
    follow = ""
    if mode in ("same", "strong") and k:
        follow = t("只看检验过它的亚群", "Only the subtypes that tested this gene")
    elif mode in ("same", "strong", "tested") and missing:
        follow = t("哪些亚群没有检验它？", "Which subtypes did not test this gene?")
    elif mode == "missing":
        follow = t("查看全部亚群原表", "Show all subtype tables")
    d.update(
        records=records,
        trace=[dict(role="Clinical contrasts", status="ok")],
        clinical158=dict(
            intent="paired_baseline",
            accession=acc,
            available=[ref["cid"]],
            direct_response_model=None,
        ),
    )
    d["result"] = dict(
        mode="records",
        answer=" ".join(parts),
        ids=[r["id"] for r in records],
        evidence=[c.detail(r) for r in records],
        next="",
        follow=follow,
    )
    return d


def install(a, b):
    if getattr(a, "_within245", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            h = history or ()
            info = _branch(a, question, h)
            if info:
                return _answer(a, question, h, *info)
        return old(question, online, emit, history, chart)

    a.run = run
    a._within245 = True
