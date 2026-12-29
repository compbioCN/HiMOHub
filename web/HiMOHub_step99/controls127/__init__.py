"""Do not widen an explicitly infection-defined reference to ordinary donor controls."""

import re
import unicodedata


def rx(x):
    return re.compile(x, re.I)


# "Infection control measures" is a topic, not a comparator.
TOPIC = rx(
    r"感染防控|医院感染管理|感染控制(?:措施|策略|效果|政策|干预)|\binfection[- ]control(?:\s+(?:and prevention|measures?|procedures?|polic\w*|programs?|interventions?|strateg\w*|practices?|guidelines?|training|bundles?|nurses?|departments?|teams?|standards?))\b"
)
OUTSIDE = rx(
    r"蛋白质?组|空间|甲基化|微阵列|芯片|治疗建议|怎么办|怎么治|用什么药|文献|论文|\b(?:bulk|microarrays?|methylation|spatial|proteom\w*|literature|papers?|pubmed|clinical advice|treatments? for|should I)\b"
)
INF = r"(?:infected|infectious|infections?(?:[- ](?:positive|matched))?)"
COHORT = r"(?:(?:disease|patient|comparison|reference|study)[- ])?(?:controls?|comparators?|reference groups?)"
YES = rx(
    r"\b"
    + INF
    + "[- ]+"
    + COHORT
    + r"\b|\b"
    + COHORT
    + r" (?:groups? )?(?:(?:who |patients? |subjects? )?(?:(?:are |were )(?:positive for |with )?|have |with |had |having |positive for |including |include |consist of ))(?:an? |documented |confirmed |active |bacterial |viral |fungal )*(?:infections?|infected)\b"
    r"|\b(?:infected|infectious) (?:subjects?|patients?|donors?|individuals?|participants?) (?:as |for )(?:the )?"
    + COHORT
    + r"\b"
    r"|\b(?:patients?|participants?|subjects?|people|individuals?) with (?:an? )?infections? as (?:the )?"
    + COHORT
    + r"\b"
    r"|感染(?:性?疾病)?(?:者|人群|患者|病例|组|病人|受试者)?(?:作为|作|做|为|的|作为阳性)?(?:研究)?(?:对照|参照)"
    r"|(?:对照|参照)(?:组|患者|病例|人群|者)?(?:中|为|是|是否|有|含|存在|属于|包括|的|患有|合并|确诊|伴有|均|明确|细菌|病毒|真菌|活动性|[ :：]){0,8}感染(?!性休克)"
)
NEG = rx(
    r"\b(?:uninfected|non[- ]?infect(?:ed|ious)|infection[- ](?:negative|free))[- ]+"
    + COHORT
    + r"\b|\b"
    + COHORT
    + r" (?:without (?:an? )?infect|with no infect|free (?:from|of) infect|(?:are |were )?(?:not infected|uninfected))"
    r"|(?:非|未|无|没有|排除)感染(?:者|患者|组|人群)?(?:作为|为|的)?(?:对照|参照)|(?:对照|参照)(?:组|者)?(?:是|为|是否)?(?:无|未|没有|不伴|排除)感染"
)
NONSEPTIC = rx(
    r"\binfected[, ]+non[- ]?septic (?:controls?|patients?|donors?|subjects?)\b|"
    r"\b(?:infections?|(?:patients?|subjects?|controls?|donors?) with infections?|infected (?:patients?|subjects?|controls?|donors?)) (?:but )?(?:without|not|no|and no|but no)(?: evidence of)? sepsis\b|\bnon[- ]?septic (?:infections?|controls? with infections?|infected (?:patients?|controls?|subjects?|donors?))\b|感染(?:者|患者)?(?:但|且|而)?(?:无|非|不伴|未患|没有|未发生|未发展为|未合并|不合并)脓毒症|非脓毒症(?:的)?感染(?:者|患者|对照|组)"
)
NARROW = rx(
    r"\b(?:bacterial|fungal|viral|acute|severe|confirmed|documented|pediatric|healthy|paired|excluding|without|only|strictly|reference only|controls? and)\b|细菌|病毒|真菌|儿童|重症|明确|配对|健康|单核测序|排除|不含"
)
OTHER = rx(
    r"\b(?:healthy|study|all|normal|unselected) (?:controls?|donors?|references?)\b|健康|研究对照|所有对照|普通对照|正常对照"
)
EDIT = rx(
    r"^(?:(?:what|how) about |only |just |and |in |show |switch to |只看|仅看|换成|改成|那|还有|再看)|呢[?？。 ]*$"
)
BASIC = rx(
    r"\b(?:which|what|are|there|any|is|does|have|has|compare|compares|comparing|compared|studies|study|projects?|datasets?|data|cohorts?|use|uses|against|vs|versus|in|and|of|as|with|an?|the|sepsis|pbmcs?|gse229173)\b|脓毒症|脓毒血症|败血症|哪些|哪个|是否|比较|对比|研究|项目|数据集|单细胞|患者|组|与|和|在|以|为|是|有|的|吗|呢|了|者|[ .?!。？,，:：]"
)


def norm(q):
    return re.sub(r"\s+", " ", unicodedata.normalize("NFKC", q).strip())


SINGULAR = rx(r"\binfection[- ]control\b(?! (?:group|arm|cohort|subjects?|patients?|samples?)\b)")
SWITCH = rx(
    r"(?:排除|不要|去掉|不需要|不考虑|不含|不看|改用健康对照|换成健康对照).{0,5}感染对照|(?:exclude|excluding|instead of|rather than|not|omit|except|skip|remove) (?:the )?infect(?:ed|ion) controls?\b"
)


def intent(q):
    if TOPIC.search(q) or OUTSIDE.search(q) or SWITCH.search(q):
        return
    if SINGULAR.search(q) and not re.search(
        r"\b(?:compare\w*|vs|versus|against|as|use|with)\b", q, re.I
    ):
        return
    if NONSEPTIC.search(q):
        return "no_sepsis"
    if NEG.search(q):
        return "mixed" if YES.search(NEG.sub(" ", q)) else "uninfected"
    if YES.search(q):
        return "infected"


def follow(agent, q, history):
    # Carry the filter only across contiguous, short user edits. Never trust answer text.
    if (
        not isinstance(history, (tuple, list))
        or not history
        or len(q) > 90
        or OTHER.search(q)
        or SWITCH.search(q)
        or OUTSIDE.search(q)
        or TOPIC.search(q)
    ):
        return
    if not EDIT.search(q) and not re.fullmatch(
        r"(?:blood|PBMCs?|血液|外周血|[A-Z][A-Z\d-]{2,15})[ ?？]*", q
    ):
        return

    def entity(text):
        p = agent.route(text)
        return (
            p["diseases"]
            or p["genes"]
            or p.tissues
            or p["accessions"]
            or p["populations"]
            or p.fine
        )

    for i in range(len(history) - 1, max(-1, len(history) - 7), -1):
        row = history[i]
        text = row.get("question") if isinstance(row, dict) else None
        if not isinstance(text, str) or not text or len(text) > 300:
            return
        text = norm(text)
        kind = intent(text)
        if kind:
            return (kind, i + 1, text) if entity(q) else None
        if (
            row.get("reset")
            or OTHER.search(text)
            or SWITCH.search(text)
            or not EDIT.search(text)
            or not entity(text)
        ):
            return


def install(agent):
    from guard89 import guard89
    from research66 import blocked
    import clinical70

    if getattr(agent, "_controls127", False):
        return agent
    models = [r for r in clinical70.catalog() if r["level"] == "all"]
    # This release has no explicit infection-status comparator. Do not infer
    # status from "healthy", "normal", another diagnosis or the study title.
    unknown = not models or any(re.search(r"infect|感染", r["ref"], re.I) for r in models)
    related = next(
        (
            r
            for r in models
            if r["project"] == "GEO/GSE229173"
            and r["category"] == "disease"
            and r["dx"] == "09.01"
            and r["case"] == "septic shock secondary to acute cholangitis"
            and r["ref"] == "acute cholangitis"
            and r["site"] == "PBMC"
            and not r["paired"]
        ),
        None,
    )
    previous = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        def fallback():
            return previous(question, online=online, emit=emit, history=history, chart=chart)

        if online or chart is not None or not isinstance(question, str) or len(question) > 300:
            return fallback()
        q = norm(question)
        kind = intent(q)
        origin = None
        if not kind:
            carry = follow(agent, q, history)
            if not carry:
                return fallback()
            kind, origin, prior = carry
        if blocked(q):
            return fallback()
        plan = agent.route(q)
        if plan.assays and "sc/snRNA" not in plan.assays:
            return fallback()
        if plan["accessions"] and not any(
            x.get("assay") == "sc/snRNA" for k in plan["accessions"] for x in agent.index.get(k, ())
        ):
            return fallback()
        diseases = plan["diseases"]
        if origin and not diseases:
            diseases = agent.route(prior)["diseases"]
        packet = guard89.prompt(question, history, "entity")
        zh = packet["scope"]["zh"]
        tr = lambda en, cn: cn if zh else en
        name = {
            "infected": tr("infected controls", "感染对照"),
            "uninfected": tr("uninfected controls", "未感染对照"),
            "no_sepsis": tr("infection without sepsis", "感染但无脓毒症"),
            "mixed": tr("both infected and uninfected controls", "感染与未感染两类对照"),
        }[kind]
        if not unknown:
            answer = tr(
                "No donor comparison in HiMOHub explicitly labels its reference group as "
                + name
                + ".",
                "HiMOHub 已收录的供者比较中，没有明确标注为“" + name + "”的参照组。",
            )
        else:
            answer = tr(
                "The reference labels have changed. Specify a study to check its recorded groups.",
                "参照组标签已有更新，请指定项目核对原始分组。",
            )
        detail = (
            related
            and not unknown
            and kind == "infected"
            and not origin
            and (
                (diseases == ["Sepsis"] and not plan["accessions"])
                or (plan["accessions"] == ["GSE229173"] and diseases in ([], ["Sepsis"]))
            )
            and not (plan["genes"] or plan["populations"] or plan.fine or NARROW.search(q))
            and set(plan.tissues) <= set(["PBMC"])
            and not BASIC.sub("", YES.sub(" ", q)).strip()
        )
        if detail:
            n, m = related["n_case"], related["n_ref"]
            answer += tr(
                f" GSE229173 compared PBMCs from donors with septic shock secondary to acute cholangitis (n={n}) and donors labeled acute cholangitis (n={m}).",
                f"GSE229173 的 PBMC 比较分组为急性胆管炎继发感染性休克（{n} 名供者）和急性胆管炎（{m} 名供者）。",
            )
        packet.update(version="HiMOAgent 127")
        packet["scope"].update(
            diseases=diseases,
            genes=plan["genes"],
            populations=plan["populations"],
            accessions=plan["accessions"],
        )
        packet["memory"].update(
            topic=name,
            intent="infection_reference",
            from_turn=origin,
            source_turns=[origin] if origin else [],
            reset=origin is None,
        )
        packet["result"].update(answer=answer, mode="no_match", ids=[], next="", evidence=[])
        return packet

    agent.run = run
    agent._controls127 = True
    return agent
