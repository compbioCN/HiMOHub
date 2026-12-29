"""Paired treatment counts for one named class, with separate expression and proportion scopes."""

from pathlib import Path
from functools import lru_cache
import json, re
import labels124
import clinical158 as base
import visits161 as visits
from guard89 import guard89

rx = base.rx
ASK = rx(
    r"多少(?:人|名|个|对|位|例|配对)|几(?:对|位|人|名|例)|人数|样本量|供者数|有多少|分母|为什么.*(?:少|不同|一样)|how many|number of|sample size|denominators?|donor counts?|fewer (?:donors|pairs)|why .*(?:different|fewer)"
)
EXPR = rx(r"基因表达|表达(?:分析|模型|对照|比较)?|伪批量|gene expression|expression|pseudobulk")
PROP = rx(r"占比|比例|组成|丰度|composition|proportions?|abundance|fractions?|percentages?")
BLOCK = rx(
    r"标识|编号|名单|身份|哪些供者|(?:who|which donors?|donor (?:IDs?|names?|codes?))\b|增多|减少|上升|相关性|上调|下调|升高|下降|变化|显著|差异|异常|响应率|更高|更低|倍数|研究来源|独立队列|全部细胞|全细胞|汇总图谱|细胞大类|正常对照|非病灶|药效|不良反应|细胞数|样品数|多少(?:个|种)?细胞|[A-Z]{2,}\d+[A-Z0-9]*|[A-Z][A-Z0-9]{2,}\+|fold change|how many (?:cells|samples|genes)|healthy|higher|lower|significan|differential|change|increase|decrease|study sources?|all[- ](?:cells?|profiles)|response rate|sample counts?|p[- ]?value|q[- ]?value"
)
TOTAL = rx(r"全细胞|全部细胞|all[- ](?:cells?|profiles)")
QUERY = rx(
    r"治疗|随访|基线|治疗臂|治疗组|配对|表达|占比|比例|丰度|模型|访视|用药|paired|treatment|baseline|proportion|fraction|abundance|expression|visit|follow[- ]?up|model"
)
SHIFT = rx(
    r"呢|只看|换成|改看|仅看|^那|^如果|^why |^only |only\W*$|what about|how about|instead|^and |switch to"
)
REFINE = rx(
    r"^(?:只看|换成|改看|仅看|只要|那|如果|的|呢|呢吗|模型|分析|比较|呢？|what about|how about|only|instead|and|the|switch to|model|analysis|groups?|\W)*$"
)
IDENTITY = rx(
    r"(?:同一批|重叠|交集|相同|共有|去重|重合|共同|同样|overlap|same|shared|unique|both arms|both visits|distinct)"
)
PAIRED = rx(
    r"供者|患者|受试者|配对|几对|多少对|几人|多少人|donors?|participants?|patients?|pairs?|paired|people|individuals?"
)
DETAIL = rx(
    r"亚群|亚型|记忆|初始|活化|耗竭|调节性|效应性|细胞毒|淋巴细胞群|cytotoxic|effector|regulatory|memory|activated|na[iï]ve|subtype|subcluster|helper|exhausted|CD4|CD8|Treg|[+＋]"
)
FIND = rx(
    r"基因|标志|通路|程序|细胞|亚群|药物|蛋白|gene|cells?|marker|signature|pathway|protein|program|单核|巨噬|浆母|浆细胞|macrophages?|monocytes?|plasmablasts?"
)


@lru_cache(maxsize=1)
def data():
    idx = json.loads(Path(__file__).with_name("counts167.json").read_bytes())
    total, abund = base.contrasts()
    exp = {
        (r["cid"], r["label"]): r
        for r in base.clinical.catalog()
        if r["level"] == "class" and r["cid"] in total
    }
    prop = {(cid, x["label"]): x for cid, v in abund.items() for x in v}
    if len(exp) != 94 or len(prop) != 148:
        raise ValueError("Revalidate treatment class models")
    for (cid, label), r in exp.items():
        if (
            r["n_donors"] != idx[r["project"]][label]["n"][cid]
            or not r["paired"]
            or r["project"] != total[cid]["project"]
        ):
            raise ValueError("Revalidate class membership")
    return idx, exp, prop


def part(q, previous=False):
    if (
        not isinstance(q, str)
        or not q.strip()
        or len(q) > 250
        or base.STOP.search(q)
        or base.RESP.search(q)
        or DETAIL.search(q)
    ):
        return
    name, text = labels124.extract(q, labels124.ZH)
    if name is None:
        return
    # Preserve ordinary cell-count requests, including 'how many T cells in paired donors'.
    if name and any(
        re.search(r"(?:number of|how many|多少(?:个|种)?|几个)\s*$", q[: t.start()], re.I)
        for t in labels124.PATTERNS[name].finditer(q)
    ):
        return
    expr, prop = bool(EXPR.search(text)), bool(PROP.search(text))
    stripped = base.clinical.TIME.sub("", base.ACC.sub("", text))
    if TOTAL.search(stripped):
        return
    if not previous and (BLOCK.search(stripped) or FIND.search(EXPR.sub("", stripped))):
        return
    # Use the existing treatment parser for accession, therapy, visit, disease and site labels.
    bits = visits._part(text)
    if not bits and base.ACC.search(text):
        return
    if not bits:
        if base.clinical.parse(text).unknown:
            return
        bits = dict(acc=None, times=(), dx=(), sites=(), drugs=(), all_sites=False, two=False)
    pair = bool(PAIRED.search(text))
    count = bool(
        (
            ASK.search(text)
            and (
                pair
                or expr
                or prop
                or re.search("分母|人数|样本量|denominator|sample size", text, re.I)
            )
        )
        or (IDENTITY.search(text) and (pair or visits.SHORT.search(text)))
        or (
            pair
            and (
                visits.TWO.search(text)
                or len(bits["times"]) > 1
                or len(bits["drugs"]) > 1
                or len(bits["sites"]) > 1
            )
        )
    )
    if re.search("多少|how many", text, re.I) and not (
        pair or re.search("人数|分母|样本量|sample size|denominator", text, re.I)
    ):
        count = False
    short = bool(
        (name or expr or prop) and REFINE.fullmatch(EXPR.sub("", PROP.sub("", text)).strip())
    )
    selector = bool(
        short
        or (
            SHIFT.search(text)
            and (bits["times"] or bits["sites"] or bits["dx"] or bits["drugs"] or bits["all_sites"])
        )
    )
    if not (
        count or selector or bits["acc"] or bits["times"] or bits["drugs"] or QUERY.search(text)
    ):
        return
    return dict(
        bits,
        name=name,
        count=count,
        selector=selector,
        expr=expr,
        prop=prop,
        scope=bool(QUERY.search(text) or bits["times"] or bits["drugs"] or IDENTITY.search(text)),
        overlap=bool(IDENTITY.search(text) or visits.TWO.search(text)),
    )


def request(q, history):
    last = part(q)
    if not last or not (last["count"] or last["selector"]):
        return
    chain = [last]
    origin = None
    if not last["acc"]:
        for j in range(len(history) - 1, max(-1, len(history) - 13), -1):
            turn = history[j]
            if not isinstance(turn, dict):
                return
            prev = part(turn.get("question"), True)
            if not prev:
                return
            chain.append(prev)
            if prev["acc"]:
                origin = j + 1
                break
            if turn.get("reset"):
                return
    if not chain[-1]["acc"] or not any(x["scope"] for x in chain):
        return
    if not last["count"] and any(not (x["count"] or x["selector"]) for x in chain[1:-1]):
        return
    if not last["count"] and not any(x["count"] for x in chain[1:]):
        return
    name = next((x["name"] for x in chain if x["name"]), None)
    if not name:
        return
    s = dict(chain[-1])
    for x in reversed(chain):
        for k in ("times", "sites", "drugs", "dx"):
            if x[k]:
                s[k] = x[k]
        if x["all_sites"]:
            s["sites"] = ()
        if x["overlap"] and (x["two"] or x["count"]):
            if s["acc"] == "GSE209635" and not x["drugs"]:
                s["drugs"] = ()
            if s["acc"] == "GSE228421" and not x["times"]:
                s["times"] = ()
    if "colon" in s["sites"]:
        options = {
            r["tissue"] for r in base._matching(dict(s, sites=())) if r["tissue"] in visits.COLON
        }
        s["sites"] = tuple(sorted((set(s["sites"]) - {"colon"}) | (options or {"colon"})))
    s.update(name=name, overlap=last["overlap"])
    return s, origin


def answer(q, history, s, origin):
    d = guard89.prompt(q, history, "entity")
    zh = d["scope"]["zh"]

    def t(c, e):
        return c if zh else e

    acc = s["acc"]
    name = s["name"]
    local = labels124.ZH[name] if zh else name
    rows = base._matching(s)
    if not (
        set(s["times"]) <= {v for r in rows for v in base.clinical.visits(r["case"])}
        and set(s["sites"]) <= {r["tissue"] for r in rows}
        and set(s["dx"]) <= {base.CODES[r["dx"]] for r in rows}
        and set(s["drugs"]) <= {base.clinical.therapy(r) for r in rows}
    ):
        rows = []
    idx, exp, prop = data()
    cids = sorted(r["cid"] for r in rows)
    project = "GEO/" + acc
    paths = "|".join(cids)

    def span(kind):
        if len(rows) < 2:
            return None
        if kind == "expression":
            return idx[project].get(name, {}).get("overlap", {}).get(paths)
        if all((cid, name) in prop for cid in cids):
            aggregate = visits._aggregates()[project][paths]
            return [aggregate["shared"], aggregate["unique"]]

    expression = span("expression")
    fractions = span("proportion")

    def detail(v):
        return dict(shared=v[0], unique=v[1]) if v else dict(shared=None, unique=None)

    result = dict(
        project=acc,
        label=name,
        expression=detail(expression),
        proportion=detail(fractions),
        direct_test=False,
        models=[],
    )
    lines = []
    records = []
    if not rows:
        lines.append(
            t(
                "没有覆盖指定范围的治疗前后配对模型。",
                "No paired treatment models cover the selected scope.",
            )
        )

    def fmt(n):
        return str(n) + t(" 名", "") if n is not None else t("无模型", "unavailable")

    for r in rows:
        cid = r["cid"]
        e = exp.get((cid, name))
        p = prop.get((cid, name))
        en = e["n_donors"] if e else None
        pn = p["n_case"] if p else None
        result["models"].append(dict(cid=cid, expression=en, proportion=pn))
        place = base.clinical.label({"zh": zh}, r)
        if en is None and pn is None:
            lines.append(
                place
                + t(
                    "，未提供该大类的表达或比例模型。",
                    " · No expression or proportion model for this class.",
                )
            )
        elif en is None:
            lines.append(
                place
                + t(
                    f"，比例模型 {fmt(pn)}，无该大类的配对表达模型。",
                    f" · proportion {fmt(pn)}. No paired expression model for this class.",
                )
            )
        elif pn is None:
            lines.append(
                place
                + t(
                    f"，表达模型 {fmt(en)}，无该大类的配对比例模型。",
                    f" · expression {fmt(en)}. No paired proportion model for this class.",
                )
            )
        else:
            lines.append(
                place
                + t(
                    f"，表达模型 {fmt(en)}，比例模型 {fmt(pn)}。",
                    f" · expression {fmt(en)}, proportion {fmt(pn)}.",
                )
            )
        if e:
            entry = base._record(e, None, zh, len(records) + 1)
            entry["stats"].update(
                key=e["key"],
                cluster=e["cluster"],
                adjustment=e["adjustment"],
                profiles=e["profiles"],
            )
            entry["kind"] = "Class expression"
            records.append(entry)
        if p:
            records.append(base._record(r, p, zh, len(records) + 1))
    for row in records:
        which = "expression" if row["kind"] == "Class expression" else "proportion"
        row["stats"].update(
            measurement=which,
            scope_models=paths,
            shared_across_models=result[which]["shared"],
            distinct_across_models=result[which]["unique"],
            direct_between_models=False,
        )
    if len(rows) > 1:
        for label, v in (
            (t("表达", "Expression"), expression),
            (t("比例", "Proportion"), fractions),
        ):
            if v:
                if v[0] == v[1]:
                    lines.append(
                        t(
                            f"{label}模型均纳入同一批 {v[0]} 名供者。",
                            f"{label} models include the same {v[0]} donors.",
                        )
                    )
                elif len(rows) == 2 and v[0] == 0:
                    lines.append(
                        t(
                            f"{label}模型共 {v[1]} 人，两组无共同供者。",
                            f"{label} models include {v[1]} distinct donors, with no overlap.",
                        )
                    )
                else:
                    lines.append(
                        t(
                            f"{label}模型去重后 {v[1]} 人，其中 {v[0]} 人进入全部 {len(rows)} 项。",
                            f"{label} models include {v[1]} distinct donors, with {v[0]} in all {len(rows)}.",
                        )
                    )
            else:
                lines.append(
                    t(
                        f"{label}模型未覆盖全部所选比较，无法核实共同人数。",
                        f"{label} models do not cover this entire selection. Shared membership is unavailable.",
                    )
                )
        lines.append(
            t(
                "各自与基线配对，未直接比较各模型。",
                "Each comparison is against its own baseline. No direct test between models is available.",
            )
        )
    elif len(rows) == 1 and s["overlap"]:
        lines.append(
            t(
                "只有一项比较，无法核实跨模型共同人数。",
                "One comparison cannot establish between-model overlap.",
            )
        )
    if any(r["expression"] != r["proportion"] for r in result["models"]):
        lines.append(
            t(
                "表达模型要求至少 5 名供者在两次访视均达到该类的测量门槛。比例模型保留该类计数为零的供者。",
                "Expression requires at least five donors with adequate coverage at both visits. Proportions include donors with zero cells of this class.",
            )
        )
    text = acc + " · " + local + " · " + t("配对供者数", "Paired donors") + " · " + " ".join(lines)
    d["version"] = "HiMOAgent 167"
    d["records"] = records
    d["scope"].update(
        accessions=[acc],
        diseases=sorted({base.CODES[r["dx"]] for r in rows}) or list(s["dx"]),
        populations=[name],
    )
    d["memory"].update(
        topic=acc,
        intent="class_paired_donors",
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    d["clinical158"] = dict(
        intent="class_counts", accession=acc, available=cids, direct_response_model=None
    )
    d["class167"] = result
    d["result"].update(
        mode="records" if records else "no_match",
        answer=text,
        ids=[x["id"] for x in records],
        evidence=[],
        next="",
    )
    return d


def install(agent):
    if getattr(agent, "_class167", False):
        return agent
    previous = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            parsed = request(question, history)
            if parsed:
                return answer(question, history, *parsed)
        return previous(question, online, emit, history, chart)

    agent.run = run
    agent._class167 = True
    return agent
