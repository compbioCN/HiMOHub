"""Bind unscoped follow-up expression questions to one verified public study."""

import re
from context66 import FOLLOW, RESET, _ordinal
from evidence68 import TISSUES
from atlas73 import blocked, CLINIC, mapped_link, TITLES, ZH
from research66 import search
import answers73
import answers77
import answers78


def rx(pattern):
    return re.compile(pattern, re.I)


HERE = rx(
    r"这里|此处|本(?:项目|研究|队列|数据集)|该(?:项目|研究|队列|数据集)|同一(?:项目|研究|队列|数据集)|"
    r"\b(?:here|there|within (?:the|that|this|same) (?:study|dataset|cohort|project))\b"
)
GLOBAL = rx(
    r"(?:整个|全|完整|全局)(?:图谱|库|数据库)|(?:全部的?|所有的?|其他|不同|跨)(?:图谱|库|项目|研究|数据集|队列|疾病)|"
    r"跨(?:多个|不同的?)(?:项目|研究|数据集|队列|疾病)|各(?:项目|研究|数据集|队列)|"
    r"\b(?:(?:across|throughout) (?:the |all |multiple |other )?(?:\d+ )?(?:atlas|studies|projects|cohorts|datasets|diseases)|"
    r"(?:all|whole|entire|full|other|multiple|different|several) (?:the )?(?:atlas|studies|projects|cohorts|datasets|diseases)|"
    r"cross[ -](?:study|dataset|project|cohort|disease)|atlas[- ]wide|globally|the atlas as a whole|across the database)\b"
)
SWITCH = rx(
    r"换(?:一)?个?(?:研究|项目|数据集|队列)|另(?:一)?个?(?:研究|项目|数据集|队列)|"
    r"\b(?:new|different|another|other) (?:study|project|dataset|cohort)\b"
)
EXPR = rx(
    r"表达|阳性|检出|测量|分母|覆盖|转录本|\b(?:express\w*|detect\w*|measur\w*|positive|denominator|coverage|how much|mean|levels?|transcripts?)\b"
)
CELL_RANK = rx(
    r"(?:什么|哪[些个种类群]).{0,4}(?:细胞|谱系|亚群)|(?:which|what) (?:cell|population|lineage)|where (?:is|was|do)"
)
ALL_CELLS = rx(
    r"所有细胞|全部细胞|多少个?细胞|所有群体|整个项目|全项目|全研究|\b(?:(?:how many|all) (?:profiles|populations|cells|cell types)|whole study|entire study)\b"
)
COUNT = rx(
    r"细胞(?:数目|数|数量)|多少(?:个|条)?[^？?]{0,15}(?:细胞|表达谱)|(?:细胞|表达谱)(?:有)?多少|"
    r"\b(?:how many|number of|count of)\b.{0,48}\b(?:cells?|nuclei|profiles?)\b"
)
JOINT = rx(
    r"相关|共(?:表达|测量?|同检出|检出)|双阳|同时.{0,5}(?:阳性|检出|表达)|"
    r"\b(?:correlat\w*|pearson|co[- ]?(?:express|detect|positiv)\w*|double[- ]positive|(?:positive for|detected) both|both genes|both positive)\b"
)
REFER = rx(
    r"它|前[者面]|后者|上[个一]|这个基因|这(?:个|两)基因|\b(?:it|them|that gene|this gene|the previous gene|both|the same gene)\b"
)
PAIR_FOLLOW = rx(r"^\s*(?:和|与|跟|那和|那与|那跟|and |with )")
EXCLUDE = rx(
    r"蛋白|药物|预后|临床|治疗|疗效|基线|病灶|病变|健康组|患者组|病例组|对照组|芯片|组学|通路|相关基因|"
    r"\b(?:proteins?|proteom\w*|clinical|patients?|after therapy|baseline|pathways?|microarrays?|"
    r"healthy|controls?|cases?|lesions?|lesional|biopsies|significan\w*|fold change|p[- ]?values?|counts per million|"
    r"bulk|spatial|differential|post[- ]treatment|responders?)\b"
)
UNKNOWN = rx(r"(?<![a-z0-9])(?=[a-z0-9_.-]{1,30}[0-9])[a-z][a-z0-9_.-]{1,31}(?![a-z0-9])")
ACCESSION = rx(
    r"(?<![a-z0-9])(?:GSE|GSM|PRJNA|CRA|E-MTAB-|OMIX|E-GEAD-|PMID|SRP)\s*\d+|CELLxGENE/|HCA/"
)
UUID = rx(
    r"(?<![a-z0-9])[a-f0-9]{8}(?:-[a-f0-9]{4}-[a-f0-9]{4}-[a-f0-9]{4}-[a-f0-9]{12})?(?![a-z0-9-])"
)
BARE = rx(r"\s*(?:(?:and|then|和|再看|只看)\s*)?[a-z][a-z0-9_.-]{1,31}[?!？。 ]*")
LOCAL = rx(r"项目(?:大类|分群|细胞类型)|project (?:cell types?|clusters?)")
ATLAS = rx(r"图谱大类|atlas (?:cell )?types?|atlas lineages?")


def _previous(agent, history, target):
    """Only accept catalogue keys from the referenced turn. Never parse its answer."""
    if not history or target is not None and not 1 <= target <= len(history):
        return {}
    idx = (target or len(history)) - 1
    row = history[idx]
    old = row.get("scope", {})
    question = row.get("question", "")
    if not old.get("accessions") and not ACCESSION.search(question) and not UUID.search(question):
        return {}
    prior = agent.route(question)
    keys = old.get("accessions") or prior["accessions"]
    if prior["accessions"] and keys != prior["accessions"]:
        return {}
    if len(keys) != 1 or keys[0] not in agent.index:
        return {}
    genes = old.get("genes", prior["genes"])
    populations = old.get("populations", prior["populations"])
    if (
        any(g not in agent.gset for g in genes)
        or any(s not in agent.cat["lineages"] for s in populations)
        or set(prior["genes"]) - set(genes)
        or set(prior["populations"]) - set(populations)
    ):
        return {}
    # The client can persist a lineage name but has no level field. Resolve
    # omitted levels from the closest exact selection for this same lineage
    # in this same project. Never cross a change of scope or a reset.
    while (
        idx
        and populations
        and not prior["populations"]
        and not prior.fine
        and not LOCAL.search(question)
        and not ATLAS.search(question)
        and not row.get("reset")
    ):
        idx -= 1
        row = history[idx]
        scope = row.get("scope", {})
        if scope.get("accessions") != keys or scope.get("populations") != populations:
            break
        question = row.get("question", "")
        prior = agent.route(question)
        if (
            prior["accessions"]
            and prior["accessions"] != keys
            or prior["populations"]
            and prior["populations"] != populations
        ):
            return {}
    return dict(
        accessions=keys,
        genes=genes,
        populations=populations,
        local=bool(LOCAL.search(question)),
        fine=prior.fine,
        subtypes=prior.subtypes,
    )


def _study(agent, atlas, accession):
    choices = {t["sc"] for t in agent.index.get(accession, ()) if t.get("sc") is not None}
    if len(choices) != 1:
        return None
    i = choices.pop()
    if accession != atlas.data[i]["project"].split("/")[-1].upper():
        return None
    return i


def _unavailable(i, accession, level, history, zh, message, details):
    url = mapped_link(i, level)
    item = dict(
        id="E1",
        title=accession,
        kind="Study coverage",
        url=url,
        finding=details,
        stats=dict(study=i, project=accession),
    )
    tip = (
        "可打开该研究的细胞注释，核对可用群体。"
        if zh
        else "Open the study map to check the available populations."
    )
    return answers77.wrap({}, history, zh, accession, url, [item], message, tip, [])


def _missing(zh, accession, history, word=""):
    if word:
        message = (
            f"图谱中未找到基因符号 {word}。"
            if zh
            else f"No exact atlas gene symbol matched {word}."
        )
        tip = "请核对基因符号。" if zh else "Check the gene symbol."
    else:
        message = (
            "需要两个不同的基因才能判断共检出和相关性。"
            if zh
            else "Co-detection and correlation require two distinct genes."
        )
        tip = "请给出两个基因符号。" if zh else "Specify two gene symbols."
    out = answers77.wrap({}, history, zh, accession, "", [], message, tip, [])
    out.pop("view71")
    out["result"]["mode"] = "no_match"
    return out


def _answer(agent, atlas, q, p, history, old, target):
    direct = p["accessions"]
    if (
        len(direct) > 1
        or p["diseases"]
        or p["programs"]
        or p["probes"]
        or p["design"]
        or p["spatial"]
        or p["methyl"]
        or p.controls
        or p.treatment
        or p.want_donor
        or p.unsupported_disease
        or set(p.assays) - {"sc/snRNA"}
        or any(
            pattern.search(q)
            for pattern in (EXCLUDE, answers73.UNRELATED, answers73.MODEL, answers73.CLINICAL)
        )
    ):
        return None
    bare = bool(BARE.fullmatch(q) and (p["genes"] or p["populations"] or UNKNOWN.search(q)))
    joint = bool(JOINT.search(q))
    count = bool(not p["genes"] and COUNT.search(q) and not EXPR.search(q) and not joint)
    expr = bool(EXPR.search(q) or CELL_RANK.search(q))
    follow = bool(
        target
        or HERE.search(q)
        or FOLLOW.search(q)
        or REFER.search(q)
        or joint
        and PAIR_FOLLOW.search(q)
        or bare
        and not direct
    )
    if not direct and (
        not old or ACCESSION.search(q) or UUID.search(q) or not (follow or expr or joint or count)
    ):
        return None
    accession = (direct or old["accessions"])[0]
    i = _study(agent, atlas, accession)
    if i is None:
        return None
    same = old.get("accessions") == [accession]
    inherited = [] if direct else ["accessions"]
    genes = p["genes"]
    populations = p["populations"]
    cleaned = ACCESSION.sub(" ", UUID.sub(" ", q))
    if not (
        expr
        or joint
        or count
        or direct
        and UNKNOWN.search(cleaned)
        and BARE.fullmatch(cleaned)
        or follow
        and (
            genes
            or populations
            or direct
            or answers78.SPLIT.search(q)
            or bare
            or UNKNOWN.search(cleaned)
        )
    ):
        return None
    zh = p["zh"]

    def t(c, en):
        return c if zh else en

    def finish(out, genes, populations, intent):
        if not out:
            return None
        out.pop("chart", None)
        out["version"] = "HiMOAgent 79"
        out["scope"] = dict(
            zh=zh, genes=list(genes), accessions=[accession], populations=list(populations)
        )
        # Pair answers already include the full public project key.
        if accession not in out["result"]["answer"].upper():
            out["result"]["answer"] = accession + " · " + out["result"]["answer"]
        turn = (target or len(history)) if inherited else None
        out["memory"].update(
            intent=intent,
            inherited=inherited,
            from_turn=turn,
            source_turns=[turn] if turn else [],
            context_turns=int(bool(turn)),
            reset=bool(history and (not same or target and target != len(history))),
        )
        return out

    # The legacy router uses uppercase keys, so check official mixed-case
    # symbols such as C10orf105 against the atlas before falling back.
    for token in UNKNOWN.findall(cleaned):
        idx = atlas.sc._GENEMAP.get(token.rstrip(".").upper())
        if idx is not None:
            symbol = atlas.sc._GENES[idx]
            if symbol != symbol.upper() and symbol not in genes:
                genes = [*genes, symbol]
    # A misspelt replacement must never revive a previous gene or be paired with it.
    if not count and (not genes or joint and len(genes) == 1):
        if p.fine:
            cleaned = re.sub(r"(?i)(?:cd4|cd8)\s*\+?\s*(?=T)", " ", cleaned)
        for token in UNKNOWN.findall(cleaned):
            key = token.rstrip(".").upper()
            if key not in atlas.sc._GENEMAP and key.replace("-", "") not in atlas.sc._GENEMAP:
                return finish(_missing(zh, accession, history, key), [], [], "gene lookup")
    previous = old.get("genes", [])
    if not count and not genes and previous and (follow or joint or expr):
        genes = previous
        inherited.append("genes")
    elif (
        joint
        and len(genes) == 1
        and len(previous) == 1
        and genes != previous
        and follow
        and (same or REFER.search(q))
    ):
        genes = [previous[0], genes[0]]
        inherited.append("genes")
    if joint and len(genes) != 2:
        return finish(_missing(zh, accession, history), [], [], "gene pair")
    if (
        not genes
        and not count
        or len(genes) > 2
        or len(genes) == 2
        and not joint
        and not (answers78.SPLIT.search(q) or REFER.search(q) or "genes" in inherited)
    ):
        return None
    if any(g.upper() not in atlas.sc._GENEMAP for g in genes):
        return None
    genes = [atlas.sc._GENES[atlas.sc._GENEMAP[g.upper()]] for g in genes]
    if len(genes) == 2 and genes[0] == genes[1]:
        return finish(_missing(zh, accession, history), [], [], "gene pair")
    fine, subtypes = p.fine, p.subtypes
    # Preserve a population when only the gene or accession changes. Explicit
    # requests for all cells or for a ranking clear the previous selection.
    if (
        not populations
        and (follow or joint and not direct)
        and (same or "genes" in inherited)
        and old.get("populations")
        and not (CELL_RANK.search(q) or ALL_CELLS.search(q) or answers77.RANK.search(q) or fine)
    ):
        populations = old["populations"]
        if not ATLAS.search(q) and not LOCAL.search(q):
            fine, subtypes = old["fine"], old["subtypes"]
        inherited.append("populations")
    if len(populations) > 1 or any(s not in agent.cat["lineages"] for s in populations):
        return None
    level = "lineage"
    if LOCAL.search(q) or "populations" in inherited and old.get("local") and not ATLAS.search(q):
        level = "local"
    label = populations[0] if populations else ""
    if fine:
        level = "subtype"
        available = {v for v, n in atlas.data[i][level]}
        selected = [v for v in subtypes if v in available]
        label = selected[0] if len(selected) == 1 else ""
    labels = [name for name, n in atlas.data[i][level]]
    tissue = [r["label"] for r in atlas.sc.info(i)["fields"]["tissue"]]
    if p.tissues and (
        len(p.tissues) != 1
        or not tissue
        or not all(re.search(TISSUES[p.tissues[0]][1], v, re.I) for v in tissue)
    ):
        sites = ", ".join(tissue[:6])
        detail = t("项目记录的组织为 ", "Recorded study tissues include ") + sites + t("。", ".")
        msg = (
            t(
                "当前项目不支持指定组织的单独表达汇总。",
                "No expression summary restricted to the requested tissue is available here. ",
            )
            + detail
        )
        return finish(
            _unavailable(i, accession, level, history, zh, msg, detail), genes, [], "study coverage"
        )
    if label and label not in labels or fine and not label and (subtypes or populations):
        options = [v for v in labels if not fine or not subtypes or v in subtypes]
        detail = (
            t("可选群体包括 ", "Available populations include ")
            + ", ".join((options or labels)[:5])
            + t("。", ".")
        )
        msg = (
            t(f"该项目未标注 {label}。", f"This study has no population labelled {label}. ")
            if label
            else t(
                "该项目没有对应的单一命名群体。",
                "The selection does not match one named population in this study. ",
            )
        ) + detail
        return finish(
            _unavailable(i, accession, level, history, zh, msg, detail), genes, [], "study coverage"
        )
    view = dict(id=str(i), level=level, index=str(labels.index(label)) if label else "")
    if count:
        out = answers73.answer(
            atlas, t("多少个细胞", "How many cells?"), dict(view, kind="map"), history
        )
        return finish(out, [], populations, "study population")
    # Preserve the requested metric, without forwarding untrusted historical
    # answers or accidentally treating an accession as a feature.
    rank = bool(not label and (CELL_RANK.search(q) or answers77.RANK.search(q)))
    if len(genes) == 2:
        prompt = (
            t("相关性", "Correlation") if answers78.CORR.search(q) else t("双阳性", "Co-detection")
        )
        if answers78.SPLIT.search(q):
            prompt += t("分别", " split")
    else:
        prompt = (
            t("检出率", "Detection")
            if answers77.RATE.search(q)
            else t("平均表达", "Mean expression")
        )
        if re.search(r"未测|缺测|缺失|分母|missing|unmeasured|denominator", q, re.I):
            prompt += t("分母", " denominator")
        elif re.search(r"没检出|未检出|零值|undetected|zeros?", q, re.I):
            prompt += t("未检出", " undetected")
    if rank:
        prompt += t("最低", " lowest") if answers77.LOW.search(q) else t("最高", " highest")
    if len(genes) == 2:
        out = answers78.answer(
            atlas, prompt, dict(view, kind="pair", x=genes[0], y=genes[1]), history
        )
        return finish(out, genes, populations, "study gene pair")
    out = answers77.answer(
        atlas, prompt, dict(view, kind="expression", gene=genes[0], program=""), history
    )
    if out and label and level != "lineage":
        out["result"]["answer"] = (ZH if zh else TITLES)[level] + " · " + out["result"]["answer"]
    return finish(out, genes, populations, "study expression")


def install(agent, atlas):
    if hasattr(agent, "scope79"):
        return
    prior = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        q = question
        if chart is not None or blocked(q) or CLINIC.search(q) or RESET.search(q):
            return prior(question, online, emit, history, chart)
        target = _ordinal(q)
        if target is not None and not 1 <= target <= len(history):
            return prior(question, online, emit, history, chart)
        if not (history or ACCESSION.search(q) or UUID.search(q)):
            return prior(question, online, emit, history, chart)
        old = _previous(agent, history, target)
        if not old and not ACCESSION.search(q) and not UUID.search(q):
            return prior(question, online, emit, history, chart)
        p = agent.route(q)
        if GLOBAL.search(q) or SWITCH.search(q) and not p["accessions"]:
            if old:
                # Drop study filters even when a previous question carried a diagnosis.
                if (
                    not p["genes"]
                    and not p["diseases"]
                    and old["genes"]
                    and GLOBAL.search(q)
                    and not UNKNOWN.search(q)
                    and all(g in agent.gset for g in old["genes"])
                ):
                    q += " " + " ".join(old["genes"])
                    if (
                        not p["populations"]
                        and old["populations"]
                        and not CELL_RANK.search(q)
                        and not ALL_CELLS.search(q)
                    ):
                        q += " " + " ".join(old["populations"])
                return prior(q, online, emit, (), None)
            return prior(q, online, emit, history, None)
        result = _answer(agent, atlas, q, p, history, old, target)
        if result is None:
            return prior(q, online, emit, history, None)
        if online:
            p.update(result["scope"])
            terms = agent.literature_terms(p)
            result["scope"]["keywords"] = terms
            if emit:
                emit(
                    dict(
                        phase="database", preview=result["result"]["answer"], scope=result["scope"]
                    )
                )
            result["literature"] = search(terms, 5) if terms else dict(status="no_terms", items=[])
        return result

    agent.scope79 = prior
    agent.run = run
