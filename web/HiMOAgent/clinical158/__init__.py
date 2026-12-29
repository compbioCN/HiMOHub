"""Read-only paired treatment contrasts and cell-class fractions from the single-cell public archive."""

import csv, io, re
from functools import lru_cache
from collections import defaultdict
from urllib.parse import urlencode
from zipfile import ZipFile

import agent70 as clinical
import clinical70
import labels124
from guard89 import guard89


def rx(s):
    return re.compile(s, re.I)


ACC = rx(r"(?<![A-Za-z0-9])GSE[0-9]+(?![a-z0-9])")
SUPPORTED = {"GSE228421", "GSE278330", "GSE209635", "GSE282122", "GSE296117"}
DX = {
    "CD": rx(r"克罗恩|克隆病|Crohn|(?<![a-z0-9])CD(?![a-z0-9])"),
    "UC": rx(r"溃疡性结肠炎|溃结|ulcerative colitis|(?<![a-z0-9])UC(?![a-z0-9])"),
    "PsO": rx(r"银屑病|psoriasis|(?<![a-z])PsO(?![a-z])"),
    "SSc": rx(r"系统性硬化|systemic sclerosis|(?<![a-z])SSc(?![a-z])"),
    "RA": rx(r"类风湿|rheumatoid arthritis|(?<![a-z])RA(?![a-z])"),
}
CODES = {"02.01": "CD", "02.02": "UC", "06.01": "PsO", "01.05": "SSc", "01.01": "RA"}
SITES = {
    **clinical.SITES,
    "skin": r"皮肤|皮损|skin",
    "synovial fluid": r"滑液|关节液|synovial fluid",
    "blood": r"血液|外周血|blood",
    "PBMC": r"PBMC",
    "lung": r"肺|lung",
    "synovium": r"滑膜|synovium",
}
RESP = rx(
    r"(?:无|非|不|未)(?:应答|响应|反应)(?:者|组|患者)|应答者|响应者|应答组|(?:non[- ]?)?responders?\b|response[- ](?:status|groups?)"
)
TREAT = rx(
    r"治疗前后|治疗后|用药前后|干预后|随访|基线|治疗前.{0,10}后|treatment|therapy|follow[- ]?up|baseline|pre[- /]?(?:and )?post"
)
RANK = rx(
    r"哪(?:些|一?[种类个群])细胞(?:类型|群|大类)?|细胞(?:类型|群|大类)?(?:的)?(?:组成|构成|占比|比例|丰度)|(?:which|what) (?:types? of )?(?:cell(?:ular)?s?|population)|cell(?:ular| type)?[- ](?:composition|fractions?|proportions?|abundance|percentages?)"
)
SPECIFIC = rx(
    r"细胞(?:比例|占比|丰度)|(?:cell(?: type)? )?(?:composition|fractions?|proportions?|abundance)"
)
GENE = rx(
    r"表达|基因|蛋白|炎症程序|转录|通路|[a-z]{2,}\d+[a-z0-9]*|express|genes?|program|pathway|transcript|protein|marker"
)
CHANGE = rx(
    r"变[化动]|增[加多]|升高|减少|降低|下降|显著|最大|chang|increas|decreas|largest|most|significant|shift"
)
COUNT = rx(
    r"(?:多少|几)(?:名|个|对|位)?(?:配对)?(?:患者|供者|供体|受试者)|供者数|样本量|how many (?:paired |matched )?(?:donor|pair|patient|participant|subject)|donor counts?"
)
PAIR = rx(r"配对|同一(?:供者|患者)|\bpaired\b|same (?:donor|patient)|matched visits?")
DIRECT = rx(
    r"直[接]|相比|比较|对比|两组|两臂|\b(?:vs\.?|versus|compare|comparison|directly|between|both arms|these arms|two arms)\b"
)
ARM = rx(r"两组|两臂|两(?:个)?治疗组|(?:these|two|both|study|treatment) (?:arms|groups)")
STOP = rx(
    r"单核测序|空间|测序平台|批量|甲基化|用药建议|怎么治疗|治疗建议|应该吃|治疗方案|用什么药|推荐|诊断建议|bulk|microarray|methylation|spatial|literature|recommend|should i|prescri|therapy advice|treatment advice|综述|文献|假说|研究设计|疗效预测|predict|亚群|亚型|subtype|subcluster|健康|healthy|non[- ]?lesional|非皮损|重置|新话题|重新开始|start over|reset"
)
SHIFT = rx(
    r"只看|仅看|改看|换成|换到|只要|呢|^only |only\W*$|what about|how about|switch to|instead"
)
SIGNIFICANT = rx(r"有显著|显著(?:变化|改变|升高|下降|的细胞)|哪些显著|significant")
UP = rx(r"升高|增加|增多|上升|increas|rose|rises?|expand")
DOWN = rx(r"下降|减少|降低|decreas|fell|declin|reduc")


@lru_cache(maxsize=1)
def contrasts():
    models = {r["cid"]: r for r in clinical.catalog() if r["level"] == "all"}
    treatment = {
        cid: r
        for cid, r in models.items()
        if clinical.therapy(r) and clinical.accession(r) in SUPPORTED
    }
    if (
        len(models) != 131
        or len(treatment) != 13
        or any(RESP.search(r["case"] + " " + r["ref"]) for r in models.values())
    ):
        raise ValueError("Recheck public clinical design coverage")
    props = defaultdict(list)
    with ZipFile(clinical70.DONORS / "clinical_groups.zip") as z, z.open("abundance.tsv") as f:
        for row in csv.DictReader(io.TextIOWrapper(f, encoding="utf8"), delimiter="\t"):
            cid = row["contrast"]
            if cid not in treatment or row["level"] != "class":
                continue
            r = treatment[cid]
            if not (
                int(row["id"]) == r["id"]
                and row["case"] == r["case"]
                and row["reference"] == r["ref"]
                and row["denominator"] == "All named profiles"
                and row["method"] == "Paired t test"
                and row["n_case"] == row["n_ref"]
            ):
                raise ValueError("Unexpected comparison or denominator")
            for k in ("effect", "lo", "hi", "ref_mean", "case_mean", "p", "q"):
                row[k] = float(row[k])
            for k in ("n_case", "n_ref"):
                row[k] = int(row[k])
            props[cid].append(row)
    if set(props) != set(treatment):
        raise ValueError("Incomplete abundance coverage")
    return treatment, dict(props)


def _part(q):
    if not isinstance(q, str) or not q.strip() or len(q) > 250 or STOP.search(q):
        return
    acc = set(x.upper() for x in ACC.findall(q))
    if len(acc) > 1 or acc - SUPPORTED:
        return
    text = ACC.sub("", q)
    plan = clinical.parse(text)
    if plan.unknown:
        return
    dx = tuple(name for name, m in DX.items() if m.search(text))
    sites = tuple(k for k, pat in SITES.items() if re.search(pat, text, re.I))
    if not sites and re.search(r"回肠|ileum|ileal", text, re.I):
        sites = ("Terminal Ileum",)
    if not sites and re.search(r"结肠|colon\b", re.sub("溃疡性结肠炎", "", text), re.I):
        sites = ("Ascending Colon", "Descending Colon", "Sigmoid")
    times = plan.times
    for pattern, unit in [
        (r"(?:days?|d)\s*(\d+)\s*(?:and|vs\.?|to|&|/)\s*(\d+)", "day"),
        (r"第?\s*(\d+)\s*(?:和|与|至|到|、)\s*第?\s*(\d+)\s*天", "day"),
    ]:
        m = re.search(pattern, text, re.I)
        if m:
            times = tuple((unit, int(x)) for x in m.groups())
    therapy = bool(TREAT.search(q) or times or plan.drugs)
    intent = ""
    if RESP.search(q):
        intent = "responders"
    elif (
        len(times) > 1
        and (PAIR.search(q) or DIRECT.search(q))
        and not re.search("分别|各自|each|separately|基线|baseline", q, re.I)
    ):
        intent = "visits"
    elif PAIR.search(q) and (ARM.search(q) or len(plan.drugs) > 1):
        intent = "arms"
    elif COUNT.search(q) or (
        PAIR.search(q) and (therapy or DIRECT.search(q)) and not GENE.search(text)
    ):
        intent = "pairs"
    elif RANK.search(q) and not GENE.search(text) and (CHANGE.search(q) or SPECIFIC.search(q)):
        intent = "composition"
    if not (intent or therapy or (SHIFT.search(q) and (dx or sites)) or SIGNIFICANT.search(q)):
        return
    return dict(
        acc=next(iter(acc), None),
        dx=dx,
        sites=sites,
        times=times,
        drugs=plan.drugs,
        intent=intent,
        therapy=therapy,
        refine=bool(times or sites or dx or plan.drugs or SIGNIFICANT.search(q)),
        gene=bool(GENE.search(clinical.TIME.sub("", text))),
        significant=bool(SIGNIFICANT.search(text)),
        direction=int(bool(UP.search(text))) - int(bool(DOWN.search(text))),
    )


def request(q, history):
    """Only replay consecutive user questions anchored in a supported accession."""
    part = _part(q)
    if not part or not (part["intent"] or (part["refine"] and history and not part["gene"])):
        return
    chain = [part]
    origin = None
    if not part["acc"]:
        for i in range(len(history) - 1, max(-1, len(history) - 13), -1):
            turn = history[i]
            if not isinstance(turn, dict):
                return
            prev = _part(turn.get("question"))
            if not prev:
                return
            chain.append(prev)
            if prev["acc"]:
                origin = i + 1
                break
            if turn.get("reset"):
                return
    if not chain[-1]["acc"]:
        return
    s = dict(chain[-1])
    for change in reversed(chain[:-1]):
        for k in ("dx", "sites", "times", "drugs"):
            if change[k]:
                s[k] = change[k]
        if change["intent"]:
            s["intent"] = change["intent"]
            if change["intent"] == "arms":
                s["drugs"] = ()
            if change["intent"] == "composition":
                s["significant"] = change["significant"]
                s["direction"] = change["direction"]
        elif change["gene"]:
            s["intent"] = ""
        if change["significant"]:
            s["significant"] = True
        s["therapy"] |= change["therapy"]
    if not part["intent"] and part["significant"] and s["intent"] != "composition":
        return
    if not part["intent"] and s["intent"] not in ("composition", "pairs", "responders"):
        return
    if s["intent"] != "responders" and not s["therapy"]:
        return
    if s["intent"] == "arms":
        if s["acc"] != "GSE209635":
            return
        s["drugs"] = ()
    if s["intent"] == "composition":
        if re.search(
            r"单核细胞|巨噬细胞|成纤维|上皮细胞|内皮细胞|[TB]\s*细胞|T cells?|B cells?|fibroblast|endotheli|epitheli|keratinocytes?",
            q,
            re.I,
        ):
            return
        if re.search(r"免疫细胞|immune cells?", q, re.I):
            return
    return s, origin


def _matching(s):
    models, _ = contrasts()
    rows = [
        r
        for r in models.values()
        if clinical.accession(r) == s["acc"]
        and (not s["dx"] or CODES[r["dx"]] in s["dx"])
        and (not s["sites"] or r["tissue"] in s["sites"])
        and (not s["drugs"] or clinical.therapy(r) in s["drugs"])
        and (not s["times"] or set(s["times"]).intersection(clinical.visits(r["case"])))
    ]
    return sorted(rows, key=lambda r: (r["dx"], r["tissue"], clinical.visits(r["case"]), r["case"]))


def _record(r, x, zh, i):
    keys = (
        "cid",
        "project",
        "source",
        "case",
        "ref",
        "tissue",
        "level",
        "label",
        "paired",
        "n_donors",
        "n_case",
        "n_ref",
        "tier",
    )
    meta = {k: r[k] for k in keys}
    title = clinical.label({"zh": zh}, r)
    name = clinical.accession(r)
    if x:
        for k in (
            "level",
            "label",
            "cluster",
            "n_case",
            "n_ref",
            "case_mean",
            "ref_mean",
            "effect",
            "lo",
            "hi",
            "p",
            "q",
            "denominator",
            "method",
        ):
            meta[k] = x[k]
        meta.update(n_donors=x["n_case"], unit="percentage points")
        url = "/study?" + urlencode(
            dict(id=r["id"], tab="composition", metric="donor", group="lineage", contrast=r["cid"])
        )
        cell = labels124.ZH.get(x["label"], x["label"]) if zh else x["label"]
        title += " · " + cell
    else:
        url = r["url"]
    finding = r["case"] + " vs " + r["ref"] + " · " + clinical.count({"zh": zh}, meta)
    if x:
        finding += f" · {x['ref_mean']:.2f}% → {x['case_mean']:.2f}% · Δ {x['effect']:+.2f} pp (95% CI {x['lo']:.2f}, {x['hi']:.2f}) · P {x['p']:.3g} · BH q {x['q']:.3g}"
    return dict(
        id="C" + str(i),
        kind="Donor proportions" if x else "Clinical contrast",
        title=name + " · " + title,
        finding=finding,
        url=url,
        stats=meta,
    )


def answer(q, history, s, origin):
    d = guard89.prompt(q, history, "entity")
    zh = d["scope"]["zh"]

    def t(c, e):
        return c if zh else e

    rows = _matching(s)
    intent = s["intent"]
    name = s["acc"]
    lines = []
    records = []
    _, props = contrasts()
    if intent == "responders":
        lines.append(
            t(
                "当前单细胞供者模型没有应答者与非应答者的直接比较。",
                "No direct responder versus non-responder comparison is available in the indexed single-cell donor models.",
            )
        )
        if rows:
            lines.append(
                t("已有配对比较按访视分组。", "The available paired comparisons are by visit.")
            )
    elif intent == "visits":
        lines.append(
            t(
                "没有这两个随访时间点之间的直接配对检验。各自与基线配对的人数不能证明两次随访的供者完全相同。",
                "There is no direct paired test between these visits. Baseline pair counts cannot establish whether both visits share the same donors.",
            )
        )
    elif intent == "arms":
        lines.append(
            t(
                "托法替布组和安慰剂组各自与基线配对。没有两组间的供者配对模型。",
                "The tofacitinib and placebo arms are each paired with their own baseline. No between-arm donor pairing is available.",
            )
        )
    if not rows and intent != "responders":
        lines.append(
            t(
                "当前项目没有符合指定部位、组别和时间的治疗前后配对模型。",
                "No paired treatment model matches the selected site, arm and visit in this project.",
            )
        )
    elif intent == "composition":
        lines.append(
            t(
                "按供者平均比例的变化幅度比较细胞大类，单位为百分点。",
                "Cell classes by absolute change in mean donor proportion, in percentage points.",
            )
        )
        for r in rows:
            valid = props[r["cid"]]
            ranked = sorted(valid, key=lambda x: -abs(x["effect"]))
            if s["direction"]:
                ranked = [x for x in ranked if s["direction"] * x["effect"] > 0]
            hits = [x for x in ranked if x["q"] < 0.05]
            title = clinical.label({"zh": zh}, r)
            if not ranked:
                lines.append(
                    title
                    + t(
                        "，没有符合该方向的受检大类。",
                        " · No tested class changed in that direction.",
                    )
                )
                continue
            chosen = hits if s["significant"] and hits else ranked[:1]
            if hits and not s["significant"] and ranked[0] not in hits:
                chosen += hits

            def cell(x):
                return labels124.ZH.get(x["label"], x["label"]) if zh else x["label"]

            if s["significant"] and not hits:
                lines.append(
                    title
                    + t(
                        "，没有大类通过 BH q < 0.05。变化幅度最大的是",
                        " · No class met BH q < 0.05. Largest estimate for",
                    )
                )
            else:
                lines.append(title + " ·")
            for x in chosen:
                lines.append(
                    t(
                        f"{cell(x)} {x['effect']:+.2f}（{x['n_case']} 名供者配对，BH q={x['q']:.3g}）。",
                        f"{cell(x)} {x['effect']:+.2f} ({x['n_case']} paired donors, BH q={x['q']:.3g}).",
                    )
                )
                records.append(_record(r, x, zh, len(records) + 1))
            if not hits and not s["significant"]:
                lines.append(t("没有大类通过 BH q < 0.05。", "No class met BH q < 0.05."))
            elif hits and ranked[0] not in hits and not s["significant"]:
                lines.append(
                    t(
                        "变化幅度最大的大类未通过 BH 校正。",
                        "The largest absolute change did not pass BH correction.",
                    )
                )
    else:
        for r in rows:
            title = clinical.label({"zh": zh}, r)
            lines.append(
                title
                + " · "
                + clinical.count({"zh": zh}, r)
                + t("，相对同组基线。", " vs the same arm at baseline.")
            )
            records.append(_record(r, None, zh, len(records) + 1))
    if len(rows) > 1 and intent != "arms":
        lines.append(t("不同比较的供者数不可相加。", "Do not sum donors across comparisons."))
    d["version"] = "HiMOAgent 158"
    d["scope"].update(
        accessions=[name], diseases=sorted({CODES[r["dx"]] for r in rows}) or list(s["dx"])
    )
    d["memory"].update(
        topic=name,
        intent="treatment_" + intent,
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    d["records"] = records
    d["result"].update(
        mode="records" if records else "no_match",
        answer=name + " · " + " ".join(lines),
        ids=[r["id"] for r in records],
        evidence=[],
        next="",
    )
    d["clinical158"] = {
        "intent": intent,
        "accession": name,
        "available": [r["cid"] for r in rows],
        "direct_response_model": False if intent == "responders" else None,
    }
    return d


def install(agent):
    if getattr(agent, "_clinical158", False):
        return agent
    prev = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            req = request(question, history)
            if req:
                return answer(question, history, *req)
        return prev(question, online, emit, history, chart)

    agent._clinical158 = True
    agent.run = run
    return agent
