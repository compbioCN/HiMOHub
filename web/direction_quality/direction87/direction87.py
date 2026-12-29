"""Interpret explicit donor comparison direction, never re-fit a model.

All filters run on the original arms. Only the presentation order changes.
A control lacking an explicit healthy designation is not a known nonhealthy donor.
"""

import re
from datetime import datetime, timezone
from urllib.parse import urlencode
import clinical70, free86, scope85, scoped71


def rx(v):
    return re.compile(v, re.I)


_HEALTH = r"(?:健康(?:对照组?|参照组?|供者|人群?|组|个体)?|\bhealthy(?:[ -](?:control|donor|subject|individual|participant)s?)?\b)"
_REF = r"(?:" + _HEALTH + r"|(?:研究)?(?:对照|参照)组?|\b(?:(?:study|reference) )?controls?\b)"
_OMIT = rx(
    r"(?:只看|选择|保留)?(?:未|没有)(?:明确)?(?:标记|标注|注明|标明)(?:为)?健康的(?:研究)?对照|(?:排除|去掉|不包括|不含|不要|剔除|不纳入|去除|除去|\b(?:exclud(?:e|ing)|omit|remove|without|except|leave out|do not include|don.t include)\s+(?:the )?)\s*(?:明确(?:标记|标注|注明|标明)(?:为)?)?"
    + _HEALTH
)
# “Compared with healthy controls, ...” has the opposite meaning from
# “healthy controls compared with ...”. A reference alone never implies inversion.
_VS = r"(?:减去?|相对(?:于)?|相较(?:于)?|相比(?:于)?|对比|比|[−–]|\s-\s|\b(?:minus|vs\.?|versus|compared (?:with|to)|relative to|against|minus)\b)"
_REVERSE = rx(
    _REF
    + r"\s*(?:放在?前面|在前|放首位)|(?:put|show) (?:the )?"
    + _REF
    + r" first|(?<!与)(?<!和)(?<!跟)(?<!康)(?<!究)"
    + _REF
    + r"\s*"
    + _VS
    + r"\s*(?![,。.?！])\S|(?:以|用)(?:病例|患者|疾病)组?(?:作|作为|为)(?:参照|对照)|\b(?:cases?|patients?) as (?:the )?(?:reference|baseline)\b"
)
_FORWARD = rx(
    _VS
    + r"\s*(?:the )?"
    + _REF
    + r"|(?:以|用)"
    + _REF
    + r"(?:作|作为|为)(?:参照|对照)|恢复(?:原|正)(?:来|始|向)?(?:方向|比较)?|切回正向|原始方向|\b(?:original|forward) (?:direction|order|contrast|comparison)\b|\bback to (?:the )?original\b"
)
_TOGGLE = rx(
    r"(?:反过来|倒过来|(?:两组|组别)(?:交换|调换|互换)|(?:换个|调个|换一下|换下|调下|调一下)方向|反向(?:比较|对比|计算|看|一下)|(?:交换|调换|互换)(?:两组|分组|对照组和病例组)|(?:翻转|切换|反转|颠倒|交换)(?:一下)?(?:比较)?(?:方向|顺序|两组)|^(?:请|再)?反向(?:呢)?[?。! ]*$|\b(?:reverse|invert|switch|flip|swap)\s+(?:(?:the|this|these|those|two|both|current)\s+)*(?:direction|order|comparison|contrast|groups|arms|cases and controls)\b|^(?:please )?(?:reverse|invert|flip|swap)(?: it| them)?(?: again)?[?.! ]*$)"
)
_BLOCK = rx(
    r"不要(?:反|排除|换|翻)|不(?:反|换|排除)|不是|\b(?:do not|don.t|not|never)\s+(?:exclude|reverse|flip|swap|remove)|非健康|unhealthy"
)
_RESULT = rx(
    r"效应值|置信区间|方向|区间|校正|原始|多少人|\b(?:intervals?|effect|estimates?|log2fc|confidence|direction|results?|sample size|raw p|adjusted p)\b"
)
_CUE = rx(
    r"反|换|调|倒|排除|去掉|不含|不要|不包|剔除|除去|不纳|健康|参照|对照|方向|\b(?:swap|reverse|flip|invert|switch|controls?|healthy|original|exclude|reference)\b"
)


def intent(text):
    q = free86.normalize(text)
    if not q or len(q) > 300 or _BLOCK.search(q):
        return q, "", False
    cleaned, n = _OMIT.subn(" study controls ", re.sub(r"\bvs\.", "vs ", q, flags=re.I))
    # Explicit subtraction takes priority over a simultaneous generic "reverse".
    reverse = _REVERSE.search(cleaned)
    op = (
        "reverse"
        if reverse
        else "forward"
        if _FORWARD.search(cleaned)
        else "flip"
        if _TOGGLE.search(cleaned)
        else ""
    )
    if op:
        cleaned = _TOGGLE.sub(" ", cleaned).strip()
        cleaned = re.sub(r"减(?:去)?", " vs ", cleaned)
        if not (free86.HEALTH.search(cleaned) or free86.CONTROL.search(cleaned)):
            cleaned = "results " + re.sub(r"呢[?。 ]*$", "", cleaned)
    return cleaned.strip(), op, bool(n)


def changed(v, op, exclude):
    out = v.copy()
    if op:
        on = op == "reverse" or (op == "flip" and "reverse71" not in out)
        if on:
            out["reverse71"] = "1"
        else:
            out.pop("reverse71", None)
    if exclude:
        out["exclude87"] = "healthy"
    else:
        out.pop("exclude87", None)
    return out


def flip(r):
    return dict(
        r,
        case=r["ref"],
        ref=r["case"],
        n_case=r["n_ref"],
        n_ref=r["n_case"],
        disease=r["ref_disease"],
        ref_disease=r["disease"],
        dx=r["ref_dx"],
        ref_dx=r["dx"],
        effect=-r["effect"],
        lo=-r["hi"],
        hi=-r["lo"],
        reversed=True,
        url=r["url"] + "&reverse71=1",
    )


def resolve(agent, q, history):
    # Do not inspect prior answers or supplied evidence. Re-run the exact answer verification
    # scope parser on user questions and respect its topic boundaries.
    if len(q) > 300 or free86.blocked(q):
        return
    if not any(
        _CUE.search(s) for s in (q, *(x["question"] for x in history if len(x["question"]) <= 300))
    ):
        return
    text, op, omit = intent(q)
    past = []
    actions = []
    for x in reversed(history):
        t, d, o = intent(x["question"])
        past.append(dict(x, question=t))
        actions.append((t, d, o))
        if x.get("reset") or not free86.supported(t):
            break
    actions.reverse()
    past.reverse()
    actions.append((text, op, omit))
    if not any(d in ("reverse", "flip") or o for _, d, o in actions):
        return
    if _RESULT.search(text) and not free86.ASK.search(text):
        text = "results " + text
    result = free86.resolve(agent, text, past)
    if not result:
        return
    v, start = result
    handled = False
    for t, d, o in actions[start - 1 if start else -1 :]:
        if d or o:
            handled = True
        v = changed(v, d, o or (not free86.reference(t) and "exclude87" in v))
    if not handled:
        return
    return agent.views71.validate(v), start + (len(history) - len(past) if start else 0)


def describe(agent, q, v, history, start=None):
    views = agent.views71
    label, link, ds = views.context(v)
    rev = "reverse71" in v
    omit = "exclude87" in v
    zh = bool(re.search("[一-鿿]", q))

    def tr(c, e):
        return c if zh else e

    def select(data):
        r = scope85.subset(views, v, data)
        return [x for x in r if not scope85.healthy(x)] if omit else r

    rows = select(clinical70.query(dx=v["dx"], gene=v["gene"])["rows"])
    if rev:
        rows = [flip(r) for r in rows]
    header = [
        ds[0] if ds else "",
        v["site70"] if v["site70"] != "any" else "",
        v.get("cell84"),
        v["gene"],
    ]
    if omit:
        header.append(
            tr(
                "研究对照（排除明确标为健康的对照）",
                "Study controls excluding explicitly healthy controls",
            )
        )
    elif v["category"] == "healthy":
        header.append(tr("健康对照", "Healthy controls"))
    elif v["category"] == "control":
        header.append(tr("研究对照", "Study controls"))
    if not rows:
        n = len(select(clinical70.catalog(dx=v["dx"])))
        body = (
            tr(
                f"匹配的 {n} 个供者模型均未检验该基因。",
                f"No matching model tested this gene ({n} eligible).",
            )
            if n
            else tr("所选范围内没有匹配的供者模型。", "No donor models match this selection.")
        )
    elif len(rows) == 1:
        r = rows[0]
        name = scope85.brief(r["project"])
        number = (
            str(r["n_donors"]) + tr(" 对", " pairs")
            if r["paired"]
            else f"{r['n_case']} vs {r['n_ref']}"
        )
        arms = f"{r['case']} − {r['ref']} ({number})"
        passed = r["q"] is not None and r["q"] < 0.05
        sig = (
            tr("通过多重校正", "passed correction")
            if passed
            else tr("未通过多重校正", "did not pass correction")
        )
        p = scoped71.probability
        body = f"{name} · {arms} · log₂FC {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}), P {p(r['p'])}, BH q {p(r['q'])} · {sig}."
    else:
        n, _, _, up, down = scope85.signs(rows)
        sources = len({r["source"] for r in rows})
        pair = (
            tr("原参照组减原第一组", "Original reference minus first group")
            if rev
            else tr("原第一组减参照组", "First group minus reference")
        )
        if len({(r["case"], r["ref"]) for r in rows}) == 1:
            pair = rows[0]["case"] + " − " + rows[0]["ref"]
        body = (
            pair
            + " · "
            + tr(
                f"{sources} 组来源共 {n} 个模型，{up} 个显著升高，{down} 个显著降低",
                f"{n} models from {sources} "
                + ("source" if sources == 1 else "sources")
                + f". Higher expression in {up}, lower in {down}",
            )
            + " (BH q < 0.05)."
        )
        if free86.STATS.search(q):
            raw = sum(r["p"] is not None and r["p"] < 0.05 for r in rows)
            body += tr(" 原始", " Raw") + f" P < 0.05 {raw}/{n}."
        if free86.DONORS.search(q):
            body += " " + scope85.donor71._donors(rows, tr) + tr("。", ".")
    if rows and (scope85.SOURCE.search(q) or scope85.CONSIST.search(q)):
        body += " " + scope85.detail(q, rows, zh)
    records = [
        dict(scoped71.donor_record(r, link), id="V" + str(i + 1)) for i, r in enumerate(rows)
    ]
    facts = [
        dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in records[:4]
    ]
    result = dict(
        mode="records" if records else "no_match",
        answer=" · ".join(x for x in header + [body.strip()] if x),
        next="",
        evidence=facts,
        ids=[r["id"] for r in records],
    )
    data = dict(
        version="HiMOAgent 87",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(
            zh=zh,
            genes=[v["gene"]],
            diseases=ds,
            populations=[v["cell84"]] if v.get("cell84") else [],
        ),
        records=records,
        view71=dict(label=label, url=link),
        trace=[dict(role="Donor models", status="ok", count=len(rows))],
        result=result,
        literature=dict(status="off", items=[]),
        memory=dict(
            topic=label,
            available=len(history),
            intent="donor" if start is not None else "chart",
            reset=start is None,
            from_turn=start or None,
            source_turns=[start] if start else [],
        ),
    )
    if start is None:
        data["chart"] = v
    return data


def install(agent):
    views = agent.views71
    if getattr(views, "direction87", False):
        return
    validate0, context0, respond0, run0 = views.validate, views.context, views.respond, agent.run
    fields = {"reverse71": "1", "exclude87": "healthy"}

    def validate(v):
        if not isinstance(v, dict) or v.get("kind") != "gene":
            return validate0(v)
        raw = v.copy()
        opts = {k: raw.pop(k) for k in fields if k in raw}
        if (
            any(opts[k] != fields[k] for k in opts)
            or "exclude87" in opts
            and raw.get("category") != "control"
        ):
            raise ValueError("Invalid donor view")
        return dict(validate0(raw), **opts)

    def context(v):
        if v["kind"] != "gene":
            return context0(v)
        raw = v.copy()
        opts = {k: raw.pop(k) for k in fields if k in raw}
        label, link, ds = context0(raw)
        if "exclude87" in opts:
            label += " · Excluding explicitly healthy controls"
        if "reverse71" in opts:
            label += " · Reversed"
        return label, link + ("&" + urlencode(opts) if opts else ""), ds

    def respond(q, v, history):
        if v["kind"] != "gene":
            return respond0(q, v, history)
        q0 = re.sub(r"^(?:回到第\s*\d+\s*轮，|Back to turn \d+, )", "", q, flags=re.I).strip()
        text, op, omit = intent(q0)
        if not (op in ("reverse", "flip") or omit or any(k in v for k in fields)):
            return respond0(q, v, history)
        if not free86.supported(text) or scoped71.OTHER.search(q0):
            return
        ref = free86.reference(text)
        if ref == "conflict":
            return
        if ref and v["category"] not in ("any", "control", "healthy"):
            return
        base = {k: x for k, x in v.items() if k not in fields}
        if ref:
            base["category"] = ref
        if op or omit:
            plan = agent.route(text)
            if (
                plan["programs"]
                or plan["accessions"]
                or plan.subtypes
                or set(plan["diseases"]) - set(context(v)[2])
                or set(plan["genes"]) - {v["gene"]}
                or set(plan["populations"]) - {v.get("cell84")}
                or set(plan.tissues) - {v["site70"]}
            ):
                return
        else:
            check = respond0(q, base, history)
            if check is None and not (ref or _RESULT.search(q0)):
                return
            if check is not None:
                base = check["chart"]
        use = changed({**v, **base}, op, omit or not ref and "exclude87" in v)
        return describe(agent, q, validate(use), history)

    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            hit = resolve(agent, question, history)
            if hit:
                data = describe(agent, question, hit[0], history, hit[1])
                if online:
                    plan = agent.route(question)
                    plan.update(data["scope"])
                    terms = agent.literature_terms(plan)
                    if emit:
                        emit(
                            dict(
                                phase="database",
                                preview=data["result"]["answer"],
                                scope=data["scope"],
                            )
                        )
                    data["literature"] = (
                        free86.search(terms, 5) if terms else dict(status="no_terms", items=[])
                    )
                return data
        return run0(question, online, emit, history, chart)

    views.validate, views.context, views.respond = validate, context, respond
    views.direction87 = True
    agent.run = run
