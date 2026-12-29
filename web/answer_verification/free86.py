"""Keep a named donor comparison across short follow-ups in free conversation.

Reconstruct selections from contiguous user turns only. The server never accepts
numerical results, evidence URLs or disease assignments from the chat history.
"""

import re, unicodedata
from context66 import RESET, _ordinal
from research66 import blocked, search
import scope85, scoped71


def rx(s):
    return re.compile(s, re.I)


CONTROL = rx(r"研究(?:对照|参照)|全部对照|所有对照|study (?:controls?|references?)|all controls?")
HEALTH = rx(r"健康(?:对照|供者|参照|人|个体|组)|只看健康|\bhealthy\b")
EXCLUDE = rx(
    r"非健康|排除|不要|不含|对照组?减|健康.*减去|非皮损|未发炎|病灶|治疗|用药|药物|配对|随访|应答|安慰剂|基线|检出|比例|蛋白|单细胞测序|相关性|分群|亚群|富集|通路|空间|甲基化|细胞通讯|推测|拟时序|文献|论文|搜索|疾病诊断|机制|"
    r"\b(?:excluding|except|exclude|without|not|unhealthy|treated|treatment|therapy|response|paired|unpaired|post|baseline|follow.up|lesional|nonlesional|uninflamed|placebo|detect(?:ion|ed)?|fraction|proportion|percentage|protein|correlat\w*|subtypes?|coexpression|pathways?|programs?|spatial|methylation|prevalence|mechanism|pubmed|papers?|literature|search|bulk|array|microarray)\b"
)
FOLLOW = rx(
    r"^(?:换|改|只|再|那么|那|看|比较|切换|放宽|换到|show\b|now\b|compare\b|only\b|switch\b|what about\b|how about\b|instead\b|use\b)|呢[?？。 ]*$"
)
ASK = rx(
    r"现在|结果|原始|来源|样本量|项目|显著|供者|支持|证据|有多少|一致|上调|下调|统计|校正|多少人|效应|\b(?:models?|projects?|results?|donors?|cohorts?|studies|sources?|statistics?|evidence|counts?|significant|direction|sample size|adjusted|raw [pq]|higher|lower|how many|agree|consistent)\b"
)
STATS = rx(r"校正|原始|统计|显著|\b(?:statistics?|p|q|adjusted|significant)\b")
DONORS = rx(r"多少人|样本量|几名|供者数|多少.*供者|人数|donor counts?|how many donors|sample size")


def normalize(q):
    return unicodedata.normalize("NFKC", q).strip()


def reference(q):
    health = bool(HEALTH.search(q))
    allrefs = bool(CONTROL.search(q))
    if health != allrefs:
        return "healthy" if health else "control"
    return "conflict" if health else ""


def supported(q):
    return (
        q
        and len(q) <= 300
        and not (
            RESET.search(q)
            or _ordinal(q) is not None
            or blocked(q)
            or EXCLUDE.search(q)
            or scope85.DANGER.search(q)
            or scoped71.CLINIC.search(q)
        )
    )


def selection(agent, q, previous=None):
    if not supported(q):
        return
    ref = reference(q)
    if ref == "conflict" or (not previous and not ref):
        return
    p = agent.route(q)
    if (
        p["accessions"]
        or p["programs"]
        or p.subtypes
        or p["probes"]
        or p["design"]
        or p["spatial"]
        or p["methyl"]
        or p["marker"]
    ):
        return
    if any(len(vals) > 1 for vals in (p["genes"], p["diseases"], p["populations"], p.tissues)):
        return
    fields = {}
    if p["genes"]:
        fields["gene"] = p["genes"][0]
    if p["diseases"]:
        fields["dx"] = agent.dx[p["diseases"][0]]["disease_id"]
    if p["populations"]:
        fields["cell84"] = p["populations"][0]
    if p.tissues:
        fields["site70"] = p.tissues[0]
    if ref:
        fields["category"] = ref
    if not previous:
        if len(fields) != 5:
            return
        previous = dict(kind="gene", level="class", pair70="any", ids="", tech="", has="")
    else:
        token = q.rstrip("?.!。 ").strip().upper()
        simple = any(token == s.upper() for s in fields.values())
        if not (ref or simple or FOLLOW.search(q) or ASK.search(q)):
            return
        if not fields and not ASK.search(q):
            return
        if (
            not fields
            and FOLLOW.search(q)
            and not scope85.SOURCE.search(q)
            and not DONORS.search(q)
            and not STATS.search(q)
        ):
            return
    try:
        return agent.views71.validate({**previous, **fields})
    except (KeyError, ValueError):
        return


def resolve(agent, q, history):
    q = normalize(q)
    if not supported(q):
        return
    if reference(q):
        v = selection(agent, q)
        if v:
            return v, 0
    if (
        not history
        or len(q) > 130
        or not (
            reference(q)
            or ASK.search(q)
            or FOLLOW.search(q)
            or re.fullmatch("[A-Za-z0-9._-]+[?]?", q)
        )
    ):
        return
    # Stop at the latest complete seed; switch questions in earlier conversations
    # and text in previous assistant answers must have no effect.
    later = [q]
    for i in range(len(history) - 1, -1, -1):
        h = history[i]
        text = normalize(h["question"])
        if not supported(text):
            return
        seed = selection(agent, text)
        if seed:
            for step in reversed(later):
                seed = selection(agent, step, seed)
                if not seed:
                    return
            return seed, i + 1
        if h.get("reset") or len(text) > 130:
            return
        later.append(text)


def answer(agent, q, v, history, origin):
    zh = bool(re.search("[一-鿿]", q))
    # Reuse the exact model selection, complete evidence and links of the gene view.
    ask = "这些项目有哪些？" if zh else "Which projects are these?"
    if STATS.search(q):
        ask += " 统计 原始 P" if zh else " Raw P values"
    if DONORS.search(q):
        ask += " 多少名供者？" if zh else " How many donors?"
    data = agent.views71.respond(ask, v, history)
    if not data:
        return
    data.pop("chart", None)
    data["version"] = "HiMOAgent 86"
    data["memory"].update(
        intent="donor",
        reset=False,
        from_turn=origin or None,
        source_turns=[origin] if origin else [],
    )
    rows = [r["stats"] for r in data["records"]]
    label = (
        ("健康对照" if zh else "Healthy controls")
        if v["category"] == "healthy"
        else ("研究对照" if zh else "Study controls")
    )
    gene = v["gene"]
    header = " · ".join([data["scope"]["diseases"][0], v["site70"], v["cell84"], gene, label])
    body = data["result"]["answer"].rsplit(" · ", 1)[-1] if not rows else ""
    if len(rows) == 1:
        r = rows[0]
        s = scoped71.probability
        result = "升高" if r["effect"] > 0 else "降低" if r["effect"] < 0 else "无变化"
        sign = "higher" if r["effect"] > 0 else "lower" if r["effect"] < 0 else "unchanged"
        passed = r["q"] is not None and r["q"] < 0.05
        project = scope85.brief(r["project"])
        stats = f"log₂FC {r['effect']:+.3g}, P {s(r['p'])}, BH q {s(r['q'])}"
        arms = f"{r['case']} vs {r['ref']} ({r['n_case']} vs {r['n_ref']})"
        if zh:
            body = (
                f"{project} 中表达{result}"
                + ("，通过多重校正。" if passed else "，未通过多重校正。")
                + arms
                + "。"
                + stats
                + "。"
            )
        else:
            body = (
                f"Expression was {sign} in {project}"
                + (
                    " after correction. "
                    if passed
                    else ", without reaching significance after correction. "
                )
                + arms
                + ". "
                + stats
                + "."
            )
    if len(rows) > 1:
        n, pos, neg, up, down = scope85.signs(rows)
        sources = len({r["source"] for r in rows})
        body = (
            f"{sources} 组来源中共有 {n} 个模型，{up} 个显著上调，{down} 个显著下调（模型内 BH q < 0.05）。"
            if zh
            else f"{n} models from {sources} "
            + ("sources" if sources != 1 else "source")
            + f". Expression was higher in {up} and lower in {down} (within-model BH q < 0.05)."
        )
        if STATS.search(q):
            raw = sum(r["p"] is not None and r["p"] < 0.05 for r in rows)
            body += (" 原始" if zh else " Raw") + f" P < 0.05 {raw}/{n}."
        if DONORS.search(q):
            body += (
                " "
                + scope85.donor71._donors(rows, lambda cn, en: cn if zh else en)
                + ("。" if zh else ".")
            )
    if (
        rows
        and rx(
            r"支持|显著.*项目|哪些.*显著|通过.*校正|support|which.*(?:significant|pass|adjusted)"
        ).search(q)
        and not rx(r"不支持|do not support|don.t support").search(q)
    ):
        passed = [
            r
            for r in data["records"]
            if r["stats"]["q"] is not None and r["stats"]["q"] < 0.05 and r["stats"]["effect"] != 0
        ]
        if not passed:
            body += (
                (
                    " 没有项目通过模型内 BH 校正。"
                    if zh
                    else " No project passed within-model BH correction."
                )
                if len(rows) > 1
                else ""
            )
        else:
            for up in (True, False):
                names = list(
                    dict.fromkeys(
                        scope85.brief(r["stats"]["project"])
                        for r in passed
                        if (r["stats"]["effect"] > 0) == up
                    )
                )
                if not names:
                    continue
                body += (
                    (" 显著上调见于 " if up else " 显著下调见于 ")
                    if zh
                    else (" Significantly higher in " if up else " Significantly lower in ")
                )
                body += ", ".join(names) + ("。" if zh else ".")
            data["result"]["evidence"] = [
                dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"])
                for r in passed[:4]
            ]
            data["result"]["ids"] = [r["id"] for r in passed]
    elif rows and (
        scope85.SOURCE.search(q)
        or rx(r"一致|相反|都上调|都下调|concord|agree|consistent").search(q)
    ):
        body += " " + scope85.detail(q, rows, zh)
    data["result"].update(answer=header + " · " + body.strip())
    return data


def install(agent):
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            job = resolve(agent, question, history)
            if job:
                data = answer(agent, question, job[0], history, job[1])
                if data:
                    if online:
                        p = agent.route(question)
                        p.update(data["scope"])
                        terms = agent.literature_terms(p)
                        if emit:
                            emit(
                                dict(
                                    phase="database",
                                    preview=data["result"]["answer"],
                                    scope=data["scope"],
                                )
                            )
                        data["literature"] = (
                            search(terms, 5) if terms else dict(status="no_terms", items=[])
                        )
                    return data
        return old(question, online, emit, history, chart)

    agent.run = run
