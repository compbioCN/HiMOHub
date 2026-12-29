"""Keep short, explicit treatment follow-ups tied to their preceding public contrasts."""

from functools import wraps
import re

LIMIT = 240


def rx(s):
    return re.compile(s, re.I)


_N = rx(
    r"配对供者|配对患者|几名|多少(?:位|个|名)?(?:患者|供者|病人|人|对)|样本量|\b(?:paired donors?|donors?|pairs?|patients?|subjects?|sample size)\b"
)
_REF = rx(
    r"对照组|用什么做对照|对照是谁|对照是什么|参照是谁|和谁比|与谁比|哪个对照|对照组是谁|相比的基线|\b(?:reference|comparator|controls?|control group|who (?:was|were) the controls?)\b"
)
_EV = rx(
    r"证据|效应|倍数|[pq] ?值|\b(?:p|q) ?values?|结果|显著|置信|变化|升高|降低|上调|下调|\b(?:effect|evidence|significan\w*|fold.change|log2FC|confidence interval|higher|lower|change\w*|results?|direction)\b"
)
_DENY = rx(
    r"文献|综述|方案|能否治疗|怎么治疗|疗效预测|建议|机制|病因|通路|副作用|推荐|剂量|设计|非配对|独立供者|共同对照|非皮损|健康|同一批|共享|去掉|排除|剂型|血清|蛋白|甲基化|空间|药效|临床结局|占比|比例|丰度|应答者|直接比较|共同供者|不同部位|治疗臂|重叠|第.+?天和第|治疗反应预测|能否|死亡|机制|细胞通讯|配体|为什么|预后|疗效|独立研究|是否共享|新冠|\b(?:papers?|articles?|literature|advice|recommend\w*|hypothes\w*|responders?|proportions?|abundance|same donors|directly|overlap|reused|dose|design|why|predict\w*|outcome|mortality|trials?|adjust\w*|logistic|mechanis\w*|enrich\w*|interaction|placebo.controlled|efficacy|should|caus\w*|biomarker|risk|response prediction|unpaired|independent|healthy|shared|exclude|pathways?|protein|proteomics|serum|spatial|treating|versus placebo|vs\.? placebo)\b"
)
_MORE = rx(
    r"呢|再看|换成|换到|只看|仅看|改为|^那|^and |^only |\bonly[?.! ]*$|how about|what about|^in (?:the )?"
)
_SHORT = rx(
    r"(?:这个|该项|上述|该|这项|这组|当前|这些|原始|研究|比较|结果|的|有|都|供者|患者|受试者|参与者|病人|几|多少|位|名|人|个|对照|对|配对|样本量|请|给我|看看|查看|看|给出|显示|列出|列举|分别|各|每个|项目|组|是否|是|谁|什么|基线|用了|和|及|与|其|相应|方向|显著|变化|升高|降低|上调|下调|原文|证据|来源|具体|效应量?|置信区间|呢|吗|[pq]值|值|\d+%|\b(?:p|q|ci|fdr|bh|how|many|were|was|are|is|number|of|and|the|in|at|an|a|which|who|what|their|this|these|that|each|there|included|paired|matched|subjects?|patients?|donors?|pairs?|sample size|controls?|group|reference|comparator|baseline|comparison|contrasts?|show|report|give|provide|list|please|me|actual|effect|sizes?|directions?|evidence|sources?|project|study|original|results?|significant|values?|confidence|intervals?|for|used)\b|[\s？?.!,，。])"
)


def classify(q, c):
    if _DENY.search(q) or c.EXCLUDE.search(q) or c.UNPAIR.search(q) or c.RESET.search(q):
        return
    plan = c.parse(q)
    if plan.unknown:
        return
    if plan.kind == "therapy" and (c.TREAT.search(q) or plan.drugs or plan.times):
        return "therapy"
    if not _SHORT.sub("", q):
        if _REF.search(q):
            return "reference"
        if _N.search(q):
            return "donors"
        if _EV.search(q):
            return "evidence"
    if _MORE.search(q) and len(q) < 75:
        return "filter"


def trail(q, h):
    from anchor151 import PREFIX

    i = len(h)
    for _ in range(12):
        if not isinstance(q, str) or not 0 < len(q) <= LIMIT:
            return
        match = PREFIX.match(q)
        if match:
            j = int(match[1] or match[2]) - 1
            if not 0 <= j < i:
                return
        else:
            j = i - 1
        yield i, PREFIX.sub("", q), j
        if j < 0 or not isinstance(h[j], dict):
            return
        i = j
        q = h[i].get("question", "")


_ANCHOR = rx(
    r"治疗|用药|干预|基线|单抗|替布|安慰剂|treatment|therapy|pre[- /]|before and after|adalimumab|risankizumab|tofacitinib|placebo"
)


def resolve(a, q, h):
    import agent70 as c

    if not isinstance(q, str) or len(q) > LIMIT:
        return
    if not (
        c.TREAT.search(q)
        or _ANCHOR.search(q)
        or any(
            isinstance(r, dict)
            and isinstance(r.get("question"), str)
            and _ANCHOR.search(r["question"][:LIMIT])
            for r in h[-100:]
        )
    ):
        return
    edits = []
    for i, text, parent in trail(q, h):
        text = re.sub(
            r"\bfollowing (?:the )?(?:treatment|therapy)\b", "after treatment", text, flags=re.I
        )
        kind = classify(text, c)
        if not kind:
            return
        if i == len(h):
            mode = kind
            origin = parent
        p = a.route(text)
        if (
            p["design"]
            or p["programs"]
            or p["probes"]
            or p["spatial"]
            or p["methyl"]
            or (p.assays and "sc/snRNA" not in p.assays)
        ):
            return
        if i == len(h) and p["accessions"]:
            return
        if i == len(h) and kind == "therapy" and p["diseases"]:
            return
        if (
            kind == "therapy"
            and (not h or i == 0)
            and not p["accessions"]
            and not p["diseases"]
            and len(p["genes"]) == 1
            and c.TREAT.search(text)
        ):
            anchor = p
            plan = c.parse(text)
            if plan.drugs and not edits:
                return
            break
        if kind == "therapy" and (
            p["accessions"] or p["diseases"] or (c.parse(text).drugs and p["genes"] and i < len(h))
        ):
            if not edits or len(p["accessions"]) > 1:
                return
            if not c.active(p, c.parse(text)):
                return
            anchor = p
            plan = c.parse(text)
            break
        if i < len(h) and h[i].get("reset"):
            return
        if (
            i == len(h)
            and kind == "filter"
            and text.strip().lower().startswith("and ")
            and " or " in text.lower()
        ):
            return
        if kind == "filter" and not (
            p["genes"] or p["populations"] or p.tissues or p["diseases"] or c.parse(text).sites
        ):
            return
        if p["accessions"]:
            return
        if kind == "filter" and c.CELL_TYPES.search(text):
            return
        edits.append((kind, text, p))
    else:
        return
    for kind, text, p in reversed(edits):
        added = c.parse(text, plan)
        if kind == "therapy" and added.unknown:
            return
        if kind in ("therapy", "filter"):
            if p["diseases"] and not anchor["accessions"] and anchor["diseases"]:
                return
            for k in ("genes", "populations", "diseases"):
                if p[k]:
                    anchor[k] = p[k]
            if p.tissues:
                anchor.tissues = p.tissues
            if p["populations"] or p.subtypes:
                anchor.fine = p.fine
                anchor.subtypes = p.subtypes
            if added.kind != "therapy":
                return
            plan = added
        anchor["zh"] = p["zh"]
    if plan.kind != "therapy" or plan.classes or anchor.subtypes or len(anchor["genes"]) > 1:
        return
    if not anchor["genes"] and (
        mode in ("filter", "therapy")
        or (
            anchor["populations"]
            and mode != "reference"
            and not re.search(r"基因|genes?", anchor.message69, re.I)
        )
    ):
        return
    if mode == "therapy" and _N.search(q):
        mode = "donors"
    return anchor, plan, mode, origin


def answer(a, q, h, p, plan, mode, origin):
    import agent70 as c
    from guard89 import guard89

    d = guard89.prompt(q, h, "entity")

    def t(cn, en):
        return cn if p["zh"] else en

    records = list(c.contrasts(a, p, plan))
    for i, r in enumerate(records, 1):
        r["id"] = "T" + str(i)
    rows = [r["stats"] for r in records]
    genes = " ".join(p["genes"])
    labels = [*p["accessions"], *p["diseases"], genes, *p["populations"]]
    title = " · ".join(x for x in labels if x) or t("治疗前后", "Paired visits")
    d.update(
        version="HiMOAgent 211",
        scope=dict(p),
        records=records,
        trace=[dict(role="Clinical contrasts", status="ok")],
    )
    d["memory"].update(
        intent="donor",
        topic=title,
        from_turn=origin + 1,
        source_turns=[origin + 1] if origin >= 0 else [],
        inherited=[x for x in labels if x and x.lower() not in q.lower()] if origin >= 0 else [],
        reset=False,
    )
    d["therapy211"] = dict(
        mode=mode, drugs=plan.drugs, times=plan.times, tissues=p.tissues, sites=plan.sites
    )
    if not rows:
        d["result"] = c.summarize(a, q, p, plan, records)
        d["result"]["answer"] = title + " · " + d["result"]["answer"]
        return d
    assert all(r["paired"] and c.therapy(r) and r["n_donors"] > 0 for r in rows)
    m = len(rows)
    studies = list(dict.fromkeys(c.accession(r) for r in rows))
    for r in rows:
        r["accession"] = c.accession(r)
        if r["gene"]:
            r["unit"] = "log2FC"
    d["clinical158"] = dict(
        intent="paired_baseline",
        accession=studies[0] if len(studies) == 1 else "studies",
        available=[r["cid"] for r in rows],
        direct_response_model=None,
    )
    prefix = (
        " / ".join(studies)
        if len(studies) <= 2
        else t(f"{len(studies)} 个项目", f"{len(studies)} projects")
    )
    lines = []
    if m == 1 and mode == "reference":
        lines.append(
            t(
                f"{prefix} 以同一供者在该组内的治疗前基线为参照。",
                f"The reference in {prefix} is the same donors at baseline in the same arm.",
            )
        )
    elif mode == "reference":
        lines.append(
            t(
                f"{prefix} 的 {m} 项配对比较各自以组内供者本人的治疗前基线为参照。",
                f"All {m} paired contrasts in {prefix} use each donor’s own baseline in the same arm.",
            )
        )
    elif mode == "donors" or not genes:
        sizes = [r["n_donors"] for r in rows]
        span = str(min(sizes)) if min(sizes) == max(sizes) else f"{min(sizes)}–{max(sizes)}"
        lines.append(
            t(
                f"{prefix} 每项比较有 {span} 位供者同时提供基线和随访样本。",
                f"{prefix} · {span} paired donors per contrast, each measured at baseline and follow-up.",
            )
        )
        if len(studies) < m:
            lines.append(
                t(
                    "不同部位或时间点可能涉及同一人，人数不能相加。",
                    "Donors can recur across sites or visits, so these counts cannot be added.",
                )
            )
    else:
        up = sum(r["q"] < 0.05 and r["effect"] > 0 for r in rows)
        down = sum(r["q"] < 0.05 and r["effect"] < 0 for r in rows)
        if m == 1:
            r = rows[0]
            effect = r["effect"]
            move = (
                t("更高", "higher")
                if effect > 0
                else t("更低", "lower")
                if effect < 0
                else t("无变化", "unchanged")
            )
            sig = t("通过", "met") if r["q"] < 0.05 else t("未通过", "did not meet")
            lines.append(prefix + " · " + c.label(p, r) + " · " + c.count(p, r) + t("。", "."))
            lines.append(
                t(
                    f"与配对基线相比，{genes} 表达{move}（log₂FC {effect:+.3g}），{sig}多重检验校正（BH q={c.fmt(r['q'])}）。",
                    f"{genes} expression was {move} relative to paired baseline (log₂FC {effect:+.3g}) and {sig} the 5% BH threshold (q={c.fmt(r['q'])}).",
                )
            )
            if mode == "evidence":
                lines.append(
                    f"95% CI {r['lo']:.3g} … {r['hi']:.3g} · P={c.fmt(r['p'])}, BH q={c.fmt(r['q'])}"
                )
        elif up + down:
            lines.append(
                t(
                    f"{prefix} 中，{genes} 相对自身基线的 {m} 项比较有 {up} 项上调、{down} 项下调达到 BH q < 0.05。",
                    f"In {prefix}, {up} increases and {down} decreases in {genes} met BH q < 0.05 across {m} paired comparisons with baseline.",
                )
            )
        else:
            lines.append(
                t(
                    f"{prefix} 中，{genes} 相对自身基线的 {m} 项比较均未达到 BH q < 0.05。",
                    f"In {prefix}, none of the {m} paired comparisons of {genes} with baseline met BH q < 0.05.",
                )
            )
    if {s["drug"] for s in rows} >= {"placebo", "tofacitinib"}:
        lines.append(
            t(
                "安慰剂与用药组各自比较随访和基线。",
                "Placebo and active treatment are separate within-arm comparisons.",
            )
        )
    # All per-contrast denominators, confidence intervals and FDRs remain accessible.
    focus = (
        sorted(records, key=lambda r: r["stats"]["q"])
        if genes and mode not in ("donors", "reference")
        else records
    )
    if mode != "reference" and (m > 1 or mode == "donors" or not genes):
        shown = (
            rows
            if m <= 3 or mode == "donors" or not genes
            else sorted(rows, key=lambda r: r["q"])[:3]
        )
        if len(shown) < m:
            lines.append(t("按 BH q 从小到大列前三项。", "The three lowest BH q values are shown."))
        if len(shown) > 8:
            lines.append(
                t(
                    "按研究和部位列前 8 项，其余见证据。",
                    "First eight by study and site. All contrasts are in the evidence.",
                )
            )
        for r in shown[:8]:
            detail = (c.accession(r) + " " if len(studies) > 1 else "") + c.label(p, r)
            if genes and mode != "donors":
                if mode == "evidence" or m == 1:
                    detail += f" · log₂FC {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P={c.fmt(r['p'])}, BH q={c.fmt(r['q'])}"
                else:
                    detail += f" · log₂FC {r['effect']:+.3g} (BH q={c.fmt(r['q'])})"
            lines.append(detail + " · " + c.count(p, r) + t("。", "."))
    if mode == "reference":
        follow = t("有多少位配对供者？", "How many paired donors?")
    elif mode == "donors" and not genes:
        follow = ""
    elif mode == "donors" and genes:
        follow = t("查看效应量和原始证据", "Show the effect sizes and evidence.")
    elif mode == "evidence":
        follow = ""
    else:
        follow = t("这个研究的对照是谁？", "What was the reference group?")

    def brief(r):
        if not genes or mode in ("reference", "donors"):
            return c.detail(r)
        v = r["stats"]
        # Keep the exact source labels. Only print interval and P here when absent above.
        text = v["case"] + " vs " + v["ref"]
        if mode != "evidence":
            text += f" · 95% CI {v['lo']:.3g} … {v['hi']:.3g} · P={c.fmt(v['p'])}"

        return c.detail(r, text)

    d["result"] = dict(
        mode="records",
        answer=" ".join(lines),
        evidence=[brief(r) for r in focus[:3]],
        ids=[r["id"] for r in records],
        next="",
        follow=follow,
    )
    return d


def install(a):
    if getattr(a, "_therapy211", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            spec = resolve(a, question, history or ())
            if spec:
                return answer(a, question, history or (), *spec)
        return old(question, online, emit, history, chart)

    a.run = run
    a._therapy211 = True
