"""Respect explicit comparator changes in unscoped donor questions.

Reuse the published donor models. A difference of two within-arm log2FC
estimates is descriptive only. It carries no between-arm test or interval.
"""

from collections import defaultdict
from dataclasses import replace
from functools import lru_cache
import re

import agent70 as clinical
from immune69 import detail, ftext, response


def rx(pattern):
    return re.compile(pattern, re.I)


_DRUG = "|".join(f"(?:{v})" for v in clinical.DRUGS.values())
_NEG = rx(
    r"(?:不(?:要|再|要再)?(?:看|用|比较|对比|参考|考虑|分析|包括|含|纳入|关注|是)|忽略|排除|去掉|别看|而非|而不是|"
    r"\b(?:not|rather than|instead of|excluding|exclude|skip|ignore|without|do not|don.t)\s+(?:(?:compare|include|show|use|the|a)\s+)*)\s*"
    r"(?P<target>"
    + _DRUG
    + r"|(?:治疗后)?第?\s*\d{1,3}\s*(?:天|周|个月|日)|(?:day|week|month)\s*\d{1,3}\b|健康(?:供者|人|组|对照组?)?|正常对照|治疗(?:后|前后|效果|应答|组)?|用药(?:前后|后)?|随访|"
    r"非皮损|非病灶|非炎症|healthy(?:[ -](?:controls?|donors?|subjects?))?|"
    r"(?:(?:post|pre/post|after)[ -]?)?(?:treatment|therapy|follow[- ]?up)(?:[ -](?:arms?|effects?|response))?|"
    r"non[- ]?lesional|non[- ]?inflamed|uninvolved skin)"
)
_BASELINE = rx(r"基线|治疗前(?!后)|用药前(?!后)|\bbaseline\b|\bpre[- ]?treatment\b")
_CHANGE = rx(
    r"变化|改变|下降|降低|升高|上升|改善|前后|基线到|相对基线|相较基线|治疗效应|交互|差中之差|双重差分|"
    r"\b(?:change[ds]?|difference[- ]in[- ]differences?|decrease[ds]?|increase[ds]?|rise|drop|decline|"
    r"from baseline|relative to baseline|fold[- ]?change|interaction|log2fc|log₂fc|treatment[- ]by[- ]time|arm[- ]by[- ]time)\b"
)
_ENDPOINT = rx(
    r"终点|绝对(?:值|水平)|直接比较|只看第|\b(?:endpoint|absolute levels?|directly compare|at week|at day|at month)\b"
)
_ARM_COUNTS = rx(r"供者数|多少名|多少人|样本量|多少供者|人数|how many|sample size|donor counts?")
_ORIGIN = rx(
    r"来自|是(?:不是|否)?健康|属于|算(?:不算)?健康|等于|替代|\b(?:from|same as|considered|equivalent to|count as|come from)\b"
)
_POST = rx(
    r"治疗后|用药后|(?:治疗|用药)前后|第\s*\d+\s*[天周月]|after treatment|post[- ]?treatment|pre\s*(?:vs\.?|/|and)\s*post"
)
_ARMS = rx(
    r"组间|两组(?:之间|的)?(?:差|变化)|两(?:个)?组.*(?:差异|不同)|与安慰剂(?:组)?相比|相比安慰剂|比安慰剂(?:组)?(?:更|大|小|高|低)|"
    r"变化量之差|变化的差值|差中之差|双重差分|交互(?:项|作用|效应)|治疗.{0,4}时间.{0,4}交互|"
    r"\bbetween[- ](?:the )?(?:(?:two|both|treatment|study) )?(?:arms?|groups?)\b|"
    r"\b(?:versus|vs\.?|against|relative to|compared (?:to|with)|than) (?:the )?(?:placebo|control arm)\b|"
    r"\b(?:placebo[- ]adjusted|difference[- ]in[- ](?:differences?|changes?)|treatment[- ]by[- ]time|arm[- ]by[- ]time|interaction test)\b"
)
_COMPARE = rx(
    r"(?:相比|相较|和|与|对比|比较|差异|差值|差别|哪个|哪组|两组|减去)|\b(?:compare|compared|versus|vs|difference|different|greater|larger|minus|than|interaction)\b"
)
_TREAT_CONTEXT = rx(
    r"安慰剂|治疗组|用药组|治疗前后|治疗后|用药后|药物组|\b(?:treated|treatment|therapy|placebo|arms?|post[- ]?treatment|interaction)\b"
)
_BACKWARDS = rx(
    r"安慰剂(?:组)?(?:的)?(?:变化量?|效应)?\s*(?:减去?|−|-)\s*(?:用药|治疗|托法)|\bplacebo(?: arm| group)?(?: change)?\s*(?:minus|−|-)\s*(?:treated|active|treatment|tofacitinib)"
)
_FOLLOW = rx(
    r"改成|改为|换成|换回|那|再看|呢|这两|两组|组间|非皮损|^只看|^仅看|"
    r"\b(?:instead|this|these|previous|switch|change to|now compare|what about|how about|both arms|between|difference in changes?)\b"
)


def _clean(q):
    excluded = set()

    def remove(hit):
        token = hit["target"]
        if clinical.visits(token):
            excluded.update(clinical.visits(token))
            return " "
        for name, pattern in clinical.DRUGS.items():
            if re.fullmatch(pattern, token, re.I):
                excluded.add(name)
                break
        else:
            if clinical.HEALTHY.search(token) or "正常" in token:
                excluded.add("control")
            elif clinical.LESION.search(token):
                excluded.add("lesion")
            elif clinical.INFLAMED.search(token):
                excluded.add("inflamed")
            else:
                excluded.add("therapy")
        return " "

    return _NEG.sub(remove, q), excluded


def _between(q):
    drugs = [name for name, pattern in clinical.DRUGS.items() if re.search(pattern, q, re.I)]
    return bool(_ARMS.search(q) or ("placebo" in drugs and len(drugs) > 1 and _COMPARE.search(q)))


def _plan(p, q, excluded):
    """Attach request-local flags only. The original clinical filter handles all ownership and scope checks."""
    c = p.clinical70
    # Other assay types are handled separately by the existing router.
    if not c.kind and p["accessions"] and not p.want_donor and not _between(q) and not excluded:
        return
    lesion = bool(clinical.LESION.search(q))
    origin = bool(lesion and clinical.HEALTHY.search(q) and _ORIGIN.search(q))
    times = clinical.visits(q)
    baseline = bool(
        (_BASELINE.search(q) and not times and not _POST.search(q))
        or (lesion and times and not any(n for _, n in times))
    )
    if origin or (lesion and baseline and not clinical.HEALTHY.search(q)):
        c = replace(c, kind="lesion", drugs=(), times=(), healthy=False)
        p.origin79 = origin
    elif excluded:
        now = clinical.parse(q)
        if ("therapy" in excluded and not now.kind) or (
            "therapy" in excluded and baseline and now.kind == "therapy"
        ):
            c = replace(
                c, kind="baseline" if baseline else "remaining", drugs=(), times=(), healthy=False
            )
        elif c.kind in excluded and not now.kind:
            c = replace(c, kind="remaining", drugs=(), times=(), healthy=False)
        if any(d in excluded for d in c.drugs):
            c = replace(c, drugs=tuple(d for d in c.drugs if d not in excluded))
        if not now.kind and (
            excluded.intersection(clinical.DRUGS) or any(isinstance(t, tuple) for t in excluded)
        ):
            c = replace(c, kind="therapy", times=tuple(t for t in c.times if t not in excluded))
    # Ask about a treatment arm difference only in a treatment context.
    # A disease-vs-control question must not become a drug query.
    if (
        _between(q)
        and not excluded
        and (c.kind == "therapy" or c.drugs or _TREAT_CONTEXT.search(q))
    ):
        requested = tuple(name for name, pat in clinical.DRUGS.items() if re.search(pat, q, re.I))
        if not requested or requested == ("placebo",):
            requested = ()
        elif "placebo" not in requested:
            requested += ("placebo",)
        c = replace(c, kind="therapy", drugs=requested, healthy=False)
        p.between79 = True
        p.endpoint79 = bool(
            (_ENDPOINT.search(q) or times or _BASELINE.search(q))
            and not (_CHANGE.search(q) or _ARM_COUNTS.search(q) or _BACKWARDS.search(q))
        )
    p.clinical70 = c
    p.excluded79 = excluded
    p.baseline79 = bool(baseline and c.kind in ("baseline", "lesion"))


def _allowed(s, p):
    excluded = p.excluded79
    if any(t in excluded for t in clinical.visits(s["case"])):
        return False
    if s["drug"] and (s["drug"] in excluded or "therapy" in excluded):
        return False
    if "control" in excluded and clinical.HEALTHY.search(s["ref"]):
        return False
    if "lesion" in excluded and clinical.LESION.search(s["ref"]):
        return False
    if "inflamed" in excluded and clinical.INFLAMED.search(s["ref"]):
        return False
    if p.baseline79 and not (_BASELINE.search(s["case"]) and _BASELINE.search(s["ref"])):
        return False
    return True


@lru_cache(maxsize=1)
def _models():
    return {r["key"]: r for r in clinical.catalog()}


def _pairs(records):
    groups = defaultdict(lambda: defaultdict(list))
    for r in records:
        s = r["stats"]
        if not s["drug"] or not s["paired"]:
            continue
        src = _models()[s["key"]]
        times = clinical.visits(s["case"])
        if len(times) != 1 or not _BASELINE.search(s["ref"]):
            continue
        key = tuple(
            src[field]
            for field in (
                "project",
                "source",
                "mode",
                "dx",
                "tissue",
                "level",
                "cluster",
                "adjustment",
            )
        ) + (times, s["gene"])
        groups[key][s["drug"]].append(r)
    for arms in groups.values():
        # Never choose one of multiple ambiguous estimates within an arm.
        if len(arms.get("placebo", ())) != 1:
            continue
        for drug, rows in arms.items():
            if drug != "placebo" and len(rows) == 1:
                yield rows[0], arms["placebo"][0]


def _difference(q, p, records):
    t = lambda zh, en: ftext(p, zh, en)
    pairs = list(_pairs(records))
    if not pairs:
        return response(
            q,
            [
                t(
                    "没有找到同一项目、组织和时间点下可匹配的用药组与安慰剂组变化量，无法估计组间差值。",
                    "No matching active and placebo changes were available for the same study, tissue and visit. A difference between arms cannot be estimated.",
                )
            ],
        )
    if getattr(p, "endpoint79", False):
        return response(
            q,
            [
                t(
                    "当前没有该时间点用药组与安慰剂组的直接比较。已保存的模型分别比较各组随访与自身基线。",
                    "No direct comparison between active and placebo arms is available at this visit. The models compare follow-up with baseline within each arm.",
                )
            ],
            [detail(r) for pair in pairs[:2] for r in pair],
        )
    lines = []
    facts = []
    for active, placebo in pairs[:2]:
        x, y = (placebo, active) if _BACKWARDS.search(q) else (active, placebo)
        a, b = x["stats"], y["stats"]
        name = lambda r: clinical.ZH_DRUG[r["drug"]] if p["zh"] else r["drug"]
        arm1, arm2 = name(a), name(b)
        label = clinical.label(p, a)
        project = clinical.brief(a["project"])
        if a["gene"]:
            delta = a["effect"] - b["effect"]
            lines.append(
                t(
                    f"{project} {label}，{a['gene']} 相对基线的 log₂FC 描述性差值（{arm1}减{arm2}）为 {delta:+.3g}，两组分别为 {a['effect']:+.3g} 和 {b['effect']:+.3g}。",
                    f"{project} {label}. The descriptive difference in {a['gene']} log₂FC from baseline ({arm1} minus {arm2}) was {delta:+.3g} ({a['effect']:+.3g} vs {b['effect']:+.3g}).",
                )
            )
        else:
            lines.append(
                t(
                    f"{project} {label}，{arm1}组和{arm2}组分别有 {a['n_donors']} 和 {b['n_donors']} 名基线与随访配对供者。",
                    f"{project} {label}. The {arm1} and {arm2} arms had {a['n_donors']} and {b['n_donors']} donors paired from baseline to follow-up.",
                )
            )
        facts.extend([detail(x), detail(y)])
    lines.append(
        t(
            "两组分别与自身基线比较，现有模型未直接检验组间变化差异。",
            "The models test each arm against its own baseline. There is no direct test of the difference in changes between arms.",
        )
    )
    if len(pairs) > 2:
        lines.append(
            t(
                f"展示前 2 组匹配结果，共 {len(pairs)} 组。",
                f"Showing 2 of {len(pairs)} matched comparisons.",
            )
        )
    return response(q, lines, facts)


_GROUP_COUNT = rx(
    r"供者|供体|人数|受试者|患者|样本|donors?|participants?|patients?|subjects?|samples?"
)
_GROUP_SCOPE = rx(
    r"各(?:组|自|有|个|访视|时间|病种)|分别|每组|按(?:疾病|诊断|组别|访视)|各类|每个(?:时间|访视)|each (?:group|arm|visit|diagnosis|time point)|per (?:group|arm|visit|diagnosis)|by (?:disease|group|arm|visit|diagnosis|time point)"
)
_GROUP_NUMBER = rx(r"多少|有几|几名|几位|人数|数量|数目|how many|counts?|number of")
_GROUP_MODEL = rx(
    r"模型|差异|配对|检验|拟合|测量|比较中|参与分析|model|paired|contrast|differential|test"
)
_GROUP_NAMES = {
    "Prurigo nodularis": "结节性痒疹",
    "Atopic dermatitis": "特应性皮炎",
    "Healthy control": "健康对照",
    "Healthy": "健康对照",
    "Baseline": "基线",
    "Lesional": "皮损",
    "Non-lesional": "非皮损",
    "PBO": "安慰剂",
    "TOFA": "托法替布",
}


def _group_key(agent, p, q):
    if (
        len(p["accessions"]) != 1
        or p["genes"]
        or p["populations"]
        or (p.tissues and not (set(p.tissues) == {"Skin"} and clinical.LESION.search(q)))
        or not (_GROUP_COUNT.search(q) and _GROUP_NUMBER.search(q))
        or _GROUP_MODEL.search(q)
    ):
        return
    if not _GROUP_SCOPE.search(q) and not (
        clinical.HEALTHY.search(q) and re.search("结节性痒疹|prurigo nodularis", q, re.I)
    ):
        return
    import service42

    ids = {r["sc"] for r in agent.index.get(p["accessions"][0], ()) if r.get("sc") is not None}
    if len(ids) != 1:
        return
    i = next(iter(ids))
    fields = service42.registry[i]["fields"]
    if re.search("访视|时间点|基线|随访|visit|baseline|time point", q, re.I):
        choices = ("r_visit", "visit46")
    elif re.search("皮损|lesional", q, re.I):
        choices = ("r_lesion",)
    elif re.search("治疗组|治疗臂|治疗方案|药物|安慰剂|placebo|arm|treatment", q, re.I):
        choices = ("r_treatment", "r_therapy", "treatment")
    else:
        choices = ("r_diagnosis", "dx46", "disease")
    for key in choices:
        field = fields.get(key)
        if field and field["role"] == "clinical" and 2 <= len(field["labels"]) <= 12:
            return (i, key)


def _group_record(p):
    from conditions73 import group_counts

    i, by = p.groups79
    data = group_counts(i, "local", None, by)
    t = lambda cn, en: ftext(p, cn, en)
    q = p.message69
    samples = bool(re.search(r"样本|samples?", q, re.I))
    donors = not samples or bool(
        re.search(r"供者|供体|人数|受试者|患者|donors?|participants?|patients?|subjects?", q, re.I)
    )
    title = p["accessions"][0]
    lines = []
    for r in data["rows"]:
        parts = []
        for use, key, unit in (
            (donors, "donor", t("名供者", "donors")),
            (samples, "sample", t("份样本", "samples")),
        ):
            if not use:
                continue
            count = r[key + "s"]
            value = f"{count:,} {unit}" if count else t("无可关联编号", "no linked " + unit)
            covered = r[key + "_profiles"]
            if count and covered != r["n"]:
                value += t(f"（关联 {covered}/{r['n']} 条）", f" ({covered}/{r['n']} linked)")
            parts.append(value)
        name = r["label"]
        lines.append(t(_GROUP_NAMES.get(name, name), name) + " " + " · ".join(parts))
    text = title + " · " + t("，", ", ").join(lines) + t("。", ".")
    if donors and data["donors"]:
        n = data["donors"]
        text += t(
            f"各组去重后共 {n:,} 名供者。", f" Across groups, {n:,} distinct donors were linked."
        )
        shared = data["shared_donors"]
        if shared:
            text += t(
                f"其中 {shared:,} 名供者出现在多个组，不能将组别人数相加。",
                f" {shared:,} donors appeared in multiple groups. Do not sum group counts.",
            )
    if data["omitted"]:
        text += t(
            f"另有 {data['omitted']:,} 条表达谱缺少分组。",
            f" Group labels were missing for {data['omitted']:,} profiles.",
        )
    return clinical.item(
        "Clinical groups",
        title,
        text,
        f"/study?id={i}&tab=overview",
        stats=dict(id=i, grouping=by, **data),
    )


def install(agent):
    if getattr(agent, "_clinical79", False):
        return agent
    old_route, old_extra, old_result, old_run = agent.route, agent.extra, agent.result, agent.run

    def route(q):
        cleaned, excluded = _clean(q)
        p = old_route(cleaned)
        if p["accessions"] and not any(
            r.get("assay") == "sc/snRNA" for k in p["accessions"] for r in agent.index.get(k, ())
        ):
            return old_route(q) if excluded else p
        _plan(p, cleaned, excluded)
        p.groups79 = _group_key(agent, p, q) if not excluded else None
        if p.groups79:
            p.clinical70 = replace(p.clinical70, kind="membership79")
        return p

    def extra(q, p):
        if getattr(p, "groups79", None) and clinical.active(p, p.clinical70):
            yield _group_record(p)
            return
        rows = old_extra(q, p)
        if getattr(p, "between79", False) and clinical.active(p, p.clinical70):
            records = [r for r in rows if r.get("kind") == "Clinical contrast"]
            for pair in _pairs(records):
                yield from pair
            return
        for record in rows:
            if (
                record.get("kind") == "Clinical contrast"
                and hasattr(p, "excluded79")
                and not _allowed(record["stats"], p)
            ):
                continue
            yield record

    def result(q, p, info, records):
        if not clinical.active(p, p.clinical70):
            return old_result(q, p, info, records)
        if getattr(p, "groups79", None):
            groups = [r for r in records if r.get("kind") == "Clinical groups"]
            if len(groups) == 1:
                return response(q, [groups[0]["finding"]], [detail(groups[0])])
            return response(
                q, [ftext(p, "暂无可核对的分组人数。", "Group counts are unavailable.")]
            )
        clinical_rows = [r for r in records if r.get("kind") == "Clinical contrast"]
        if getattr(p, "between79", False):
            return _difference(q, p, clinical_rows)
        if getattr(p, "origin79", False) and clinical_rows:
            if all(
                r["stats"]["paired"] and clinical.LESION.search(r["stats"]["ref"])
                for r in clinical_rows
            ):
                projects = ", ".join(
                    dict.fromkeys(clinical.brief(r["stats"]["project"]) for r in clinical_rows)
                )
                return response(
                    q,
                    [
                        ftext(
                            p,
                            projects
                            + " 的非皮损皮肤来自同一批患者，与皮损皮肤配对，不能作为独立健康供者对照。",
                            projects
                            + " uses non-lesional skin from the same patients paired with their lesions. These are not independent healthy donors.",
                        )
                    ],
                    [detail(r) for r in clinical_rows],
                )
        if getattr(p, "excluded79", None) and not clinical_rows:
            return response(
                q,
                [
                    ftext(
                        p,
                        "排除指定条件后没有符合要求的供者比较。",
                        "No eligible donor comparison remained after the requested exclusions.",
                    )
                ],
            )
        return old_result(q, p, info, records)

    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and history
            and not clinical.RESET.search(question)
            and clinical._ordinal(question) is None
        ):
            cleaned, excluded = _clean(question)
            if _between(cleaned) or excluded or _FOLLOW.search(cleaned):
                prior = history[-1].get("scope", {})
                if prior.get("accessions"):
                    current = old_route(cleaned)
                    if (
                        not current["accessions"]
                        and not current["diseases"]
                        and (
                            _between(cleaned)
                            or excluded
                            or clinical.LESION.search(cleaned)
                            or clinical.TREAT.search(cleaned)
                        )
                    ):
                        question = ftext(current, "继续 ", "continue ") + question
        return old_run(question, online, emit, history, chart)

    agent.route, agent.extra, agent.result, agent.run = route, extra, result, run
    agent._clinical79 = True
    return agent
