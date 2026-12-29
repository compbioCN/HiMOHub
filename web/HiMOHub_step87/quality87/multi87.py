"""Named donor comparisons for two or three explicitly requested genes."""

from datetime import datetime, timezone
import re
import clinical70, free86, scope85, scoped71
from privacy import privacy81

rx = free86.rx
ABSENT = rx(
    r"缺少|缺乏|缺失|没(?:有)?(?:匹配|结果|数据|证据|做|检验|报告)|未(?:做|测|通过检测|报告|检验|检测)|无(?:检验|数据|证据)|\b(?:lack\w*|miss\w*|absent|untested|not tested|no (?:data|evidence|test|matching|reported))\b"
)
FOLLOW = rx(
    r"基因|多少|几个|哪些|项目|独立|队列|来源|证据|支持|校正|显著|升高|上调|结果|\b(?:models?|genes?|how many|which|projects?|studies|sources?|cohorts?|evidence|support|significant|higher|results?)\b"
)
SUPPORT = rx(r"支持|通过校正|显著|\b(?:support\w*|significant|corrected|passed)\b")
NEGATIVE = rx(
    r"排除|不(?:含|支持|要|考虑|包括)|反向|反过|逆向|减去|相反|下调|降低|下降|未通过|没(?:有)?通过|方向|只看|换成|只要|高于|与.+的差值|\b(?:except|excluding|exclude|without|decreas\w*|lower|downregulat\w*|instead|opposite|reverse|against the disease|difference between|direction|minus|switch|only|fail\w*|neither)\b"
)
REVERSE = rx(
    r"(?<![与和跟同])(?:健康(?:对照组?|供者|人)|研究对照)(?:中|的|组|较|比|相对|相较|相比|高|低)|\b(?:healthy|study)[ -]controls?\s+(?:compared|above|versus|vs\.?|against|minus|than|higher|lower)\b"
)


# Keep 'not tested' as a narrow follow-up, never as a generic negation.
def safe(q, follow=False):
    if NEGATIVE.search(q) or REVERSE.search(q):
        return False
    cleaned = re.sub(r"\bnot tested\b", "untested", q, flags=re.I) if follow else q
    return free86.supported(cleaned)


def simple(p):
    return not (
        p["accessions"]
        or p["programs"]
        or p.subtypes
        or p["probes"]
        or p["design"]
        or p["spatial"]
        or p["methyl"]
        or p["marker"]
        or getattr(p, "dropped69", ())
        or getattr(p, "unrecognized69", ())
        or getattr(p, "unsupported_disease", False)
    )


def seed(agent, q):
    ref = free86.reference(q)
    if ref not in ("control", "healthy") or not safe(q):
        return
    p = agent.route(q)
    if not simple(p) or len(p["genes"]) not in (2, 3):
        return
    if not all(len(seq) == 1 for seq in (p["diseases"], p.tissues, p["populations"])):
        return
    # A direct gene-vs-gene question is not a set of disease-vs-reference tests.
    if any(
        re.search(
            r"\b"
            + re.escape(g)
            + r"\s+(?:vs\.?|versus|minus|against|compared (?:to|with))\s+"
            + re.escape(h)
            + r"\b",
            q,
            re.I,
        )
        for g in p["genes"]
        for h in p["genes"]
        if g != h
    ):
        return
    base = dict(
        kind="gene",
        dx=agent.dx[p["diseases"][0]]["disease_id"],
        level="class",
        pair70="any",
        site70=p.tissues[0],
        category=ref,
        cell84=p["populations"][0],
        ids="",
        tech="",
        has="",
    )
    try:
        return [agent.views71.validate(dict(base, gene=g)) for g in p["genes"]]
    except (KeyError, ValueError):
        return


def follow(agent, q):
    if (
        len(q) > 110
        or not safe(q, True)
        or free86.reference(q)
        or not (FOLLOW.search(q) or ABSENT.search(q))
    ):
        return
    p = agent.route(q)
    if not simple(p) or p["diseases"] or p.tissues or p["populations"]:
        return
    return set(p["genes"])


def resolve(agent, q, history):
    direct = seed(agent, q)
    if direct:
        return direct, 0
    if not history:
        return
    requested = follow(agent, q)
    if requested is None:
        return
    for i in range(len(history) - 1, max(-1, len(history) - 9), -1):
        prior = history[i]
        prompt = free86.normalize(prior["question"])
        panels = seed(agent, prompt)
        if panels:
            if not requested.issubset({v["gene"] for v in panels}):
                return
            return [v for v in panels if not requested or v["gene"] in requested], i + 1
        if prior.get("reset") or follow(agent, prompt) is None:
            return


def answer(agent, q, views, history, origin):
    zh = bool(re.search("[一-鿿]", q))

    def t(c, en):
        return c if zh else en

    first = views[0]
    _, _, dx = agent.views71.context(first)
    label = (
        t("健康对照", "Healthy controls")
        if first["category"] == "healthy"
        else t("研究对照", "Study controls")
    )
    title = " · ".join([dx[0], first["site70"], first["cell84"], label])
    eligible = scope85.subset(agent.views71, first, clinical70.catalog(dx=first["dx"]))
    sources = len({r["source"] or r["project"] for r in eligible})
    n = len(eligible)
    genes = [v["gene"] for v in views]
    statements = []
    unavailable = []
    records = []
    featured = []
    passed = []
    if n:
        statements.append(
            t(
                f"{sources} 组来源，{n} 个模型。",
                f"{n} eligible model"
                + ("s" if n > 1 else "")
                + f" from {sources} source"
                + ("s" if sources != 1 else "")
                + ".",
            )
        )
    for view in views:
        g = view["gene"]
        _, link, _ = agent.views71.context(view)
        rows = scope85.subset(agent.views71, view, clinical70.query(dx=view["dx"], gene=g)["rows"])
        if not rows:
            unavailable.append(g)
            continue
        matched = []
        for r in rows:
            card = scoped71.donor_record(r, link)
            card.update(id=f"V{len(records) + 1}", gene=g, title=g + " · " + card["title"])
            records.append(card)
            if r["q"] is not None and r["q"] < 0.05 and r["effect"] != 0:
                matched.append(card)
        featured.append(matched[0] if matched else records[-len(rows)])
        passed.extend(matched)
        tested, _, _, up, down = scope85.signs(rows)
        line = t(
            f"{g} 检验 {tested}/{n}，显著上调 {up}，下调 {down}。",
            f"{g} tested in {tested}/{n}, higher in {up}, lower in {down}.",
        )
        if SUPPORT.search(q) and matched:
            names = ", ".join(dict.fromkeys(scope85.brief(r["stats"]["project"]) for r in matched))
            line += " " + t("达标项目为 ", "Passing projects include ") + names + t("。", ".")
        statements.append(line)
    if not n:
        statements = [
            t(
                "、".join(genes) + " 均无符合筛选条件的供者模型。",
                "No eligible donor models for " + ", ".join(genes) + ".",
            )
        ]
    elif unavailable:
        missing = t(
            "、".join(unavailable) + f" 在 {n} 个模型中均无检验结果。",
            ", ".join(unavailable) + f" had no reported test in any of the {n} eligible models."
            if n != 1
            else ", ".join(unavailable) + " had no reported test in the eligible model.",
        )
        statements.insert(0 if ABSENT.search(q) else 1, missing)
    elif ABSENT.search(q):
        statements.insert(
            0, t("所查基因均有检验结果。", "Each requested gene had at least one reported test.")
        )
    if records:
        statements.append(t("按各模型内 BH q < 0.05 判断。", "Within-model BH q < 0.05."))
    cards = passed if SUPPORT.search(q) and passed else featured
    refs = [dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in cards[:4]]
    return dict(
        version="HiMOAgent 87",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(zh=zh, genes=genes, diseases=dx, populations=[first["cell84"]]),
        records=records,
        memory=dict(
            topic=title,
            available=len(history),
            intent="donor",
            reset=False,
            from_turn=origin or None,
            source_turns=[origin] if origin else [],
        ),
        trace=[dict(role="Donor models", status="ok", count=len(records))],
        literature=dict(status="off", items=[]),
        result=dict(
            mode="records" if records else "no_match",
            answer=title + " · " + " ".join(statements),
            next="",
            evidence=refs,
            ids=[r["id"] for r in records],
        ),
    )


def install(agent):
    if getattr(agent, "_multi87", False):
        return agent
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        q = free86.normalize(question)
        task = resolve(agent, q, history) if chart is None else None
        if not task:
            return old(question, online, emit, history, chart)
        data = answer(agent, q, task[0], history, task[1])
        if online and not privacy81.offline(q):
            p = agent.route(q)
            p.update(data["scope"])
            terms = agent.literature_terms(p)
            if emit:
                emit(dict(phase="database", preview=data["result"]["answer"], scope=data["scope"]))
            data["literature"] = (
                free86.search(terms, 5) if terms else dict(status="no_terms", items=[])
            )
        return data

    agent.run = run
    agent._multi87 = True
    return agent
