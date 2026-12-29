"""Project-specific, aggregate-only overlap of matched donor sets in the treatment models."""

from pathlib import Path
from functools import lru_cache
import json, re
import clinical158 as base
from guard89 import guard89

rx = base.rx
DONOR = rx(
    r"供者|供体|病人|患者|受试者|参与者|个人|这.?人|几名|几人|多少人|多少名|donors?|patients?|participants?|subjects?|people|individuals?"
)
OVERLAP = rx(
    r"重叠|交集|共同|共有|共享|重复|去重|重合|同一(?:批|组|人|些)?|相同|一样|都[在有纳入]|同时(?:有|纳入|参加|出现)|overlap|intersect|same|shared|common|both visits|unique|distinct|duplicate|in all"
)
SHORT = rx(
    r"同一批|是同一组吗|是否重合|有重叠吗|多少人重叠|重叠多少|有几个重叠|重叠的有几|same five|same group of"
)
TWO = rx(
    r"两(?:次|个)?(?:访视|随访|时间点|时点|治疗臂|组|臂|部位)|跨(?:访视|时间|部位|组)|不同(?:时间点|部位)|各(?:个)?部位|两天|这两|both|between|across|these|two (?:visits|groups|arms|time|sites)"
)
ALL = rx(
    r"所有部位|全部部位|各(?:个)?部位|跨部位|不同部位|all sites|across (?:all )?(?:biopsy )?sites"
)
BLOCK = rx(
    r"细胞|\bcells?\b|细胞亚群|表达|差异基因|亚群|亚型|核酸|研究来源|来源组|数据来源|数据集重叠|模型效应|治疗方案|标识|编号|名单|身份|donor (?:names?|ids?|codes?)|accession list|source groups?|study sources?|expression|cell types?|cell fractions?|cell classes|subtypes?|genes?|fold change|subpopulations?|signature|p[- ]?value|q[- ]?value|(?:CD[48]|[A-Z]{2,}\d+[A-Z0-9]*)(?![a-z])"
)
COLON = ("Ascending Colon", "Descending Colon", "Sigmoid")
PAIR = rx(r"配对|成对|\bpair(?:ed|ing)?\b|matched")
NEXT = rx(
    r"能否|可以|能|有没有|有直接|能直接|一样吗|有几个|能做|有没有直接|\b(?:can|could|is there|are they|was there)\b"
)


@lru_cache(maxsize=1)
def _aggregates():
    return json.loads(Path(__file__).with_name("counts161.json").read_bytes())


def _part(q):
    if not isinstance(q, str) or len(q) > 250 or not q.strip() or base.STOP.search(q):
        return
    acc = set(x.upper() for x in base.ACC.findall(q))
    if len(acc) > 1 or acc - base.SUPPORTED:
        return
    vals = base._part(q)
    if vals:
        times = vals["times"]
        sites = vals["sites"]
        dx = vals["dx"]
        drugs = vals["drugs"]
    else:
        plan = base.clinical.parse(base.ACC.sub("", q))
        if plan.unknown:
            return
        times = plan.times
        sites = tuple(k for k, pat in base.SITES.items() if re.search(pat, q, re.I))
        dx = tuple(k for k, pat in base.DX.items() if pat.search(q))
        drugs = plan.drugs
    stripped = base.clinical.TIME.sub("", base.ACC.sub("", q))
    if re.search(r"回肠|ileum|ileal", q, re.I) and "Terminal Ileum" not in sites:
        sites = sites + ("Terminal Ileum",)
    # A generic colon request must never include rectum or terminal ileum by default.
    if re.search(
        r"(?<![升降状])结肠(?!炎)|\bcolon\b",
        re.sub("(?:ascending|descending|sigmoid) colon", "", q, flags=re.I),
        re.I,
    ):
        sites = tuple(k for k in sites if k not in COLON or re.search(base.SITES[k], q, re.I)) + (
            "colon",
        )
    target = not (
        BLOCK.search(stripped)
        or base.RESP.search(q)
        or re.search(
            r"访视\s*\d|visits?\s*\d|未发炎|非炎症|uninflamed|非皮损|non[- ]lesional|正常对照",
            q,
            re.I,
        )
    )
    repeated = bool((OVERLAP.search(q) and DONOR.search(q)) or SHORT.search(q))
    joint = len(times) > 1 or len(drugs) > 1 or len(sites) > 1 or bool(TWO.search(q))
    if not joint and re.search(
        r"基线|治疗前后|baseline|before and after|pre[ /-]?(?:and |vs )?post", q, re.I
    ):
        target = False
    direct = bool(
        (PAIR.search(q) and (joint or NEXT.search(q)))
        or (joint and base.DIRECT.search(q) and re.search("直接|direct|between", q, re.I))
    )
    if re.search("分别|各自|each|separately|baseline|基线", q, re.I) and not repeated:
        direct = False
    explicit = bool(target and (repeated or direct))
    selector = bool(
        target
        and (sites or dx or times or drugs or ALL.search(q))
        and (base.SHIFT.search(q) or ALL.search(q) or len(q.strip()) < 14)
    )
    if not (explicit or selector or vals or acc):
        return
    return dict(
        acc=next(iter(acc), None),
        times=times,
        sites=sites,
        dx=dx,
        drugs=drugs,
        all_sites=bool(ALL.search(q)),
        explicit=explicit,
        selector=selector,
        direct=direct,
        repeated=repeated,
        two=bool(TWO.search(q)),
        therapy=bool(vals and vals["therapy"]),
    )


def request(q, history):
    last = _part(q)
    if not last or not (last["explicit"] or last["selector"]):
        return
    chain = [last]
    origin = None
    if not last["acc"]:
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
    # Refine only an established overlap question. Do not take over an initial single-visit pair request.
    if not last["explicit"] and not (
        len(chain) > 1
        and (chain[1]["explicit"] or chain[1]["selector"])
        and any(x["explicit"] for x in chain[1:])
    ):
        return
    s = dict(chain[-1])
    if not any(
        x["repeated"]
        or x["two"]
        or len(x["times"]) > 1
        or len(x["sites"]) > 1
        or len(x["drugs"]) > 1
        for x in chain
    ):
        return
    for change in reversed(chain[:-1]):
        for k in ("times", "dx", "sites", "drugs"):
            if change[k]:
                s[k] = change[k]
        if change["all_sites"]:
            s["sites"] = ()
        if change["explicit"] and change["two"]:
            if s["acc"] == "GSE209635" and not change["drugs"]:
                s["drugs"] = ()
            if s["acc"] == "GSE228421" and not change["times"]:
                s["times"] = ()
    if s["acc"] == "GSE228421" and not last["times"] and last["repeated"] and len(s["times"]) == 1:
        s["times"] = ()
    if (
        s["acc"] == "GSE209635"
        and last["repeated"]
        and (
            not last["drugs"]
            or (
                "placebo" in last["drugs"]
                and re.search("治疗组|用药组|treatment (?:arm|group)", q, re.I)
            )
        )
    ):
        s["drugs"] = ()
    if "colon" in s["sites"]:
        sites = {r["tissue"] for r in base._matching(dict(s, sites=())) if r["tissue"] in COLON}
        s["sites"] = tuple(sorted((set(s["sites"]) - {"colon"}) | (sites or {"colon"})))
    return s, origin


def answer(q, history, s, origin):
    d = guard89.prompt(q, history, "entity")
    zh = d["scope"]["zh"]

    def t(c, e):
        return c if zh else e

    acc = s["acc"]
    rows = base._matching(s)
    panels = _aggregates()["GEO/" + acc]

    def subset(models):
        return panels["|".join(sorted(r["cid"] for r in models))]

    def covered(key, values):
        return set(s[key]).issubset(values)

    complete = (
        rows
        and covered("times", {v for r in rows for v in base.clinical.visits(r["case"])})
        and covered("sites", {r["tissue"] for r in rows})
        and covered("dx", {base.CODES[r["dx"]] for r in rows})
        and covered("drugs", {base.clinical.therapy(r) for r in rows})
    )
    records = []
    result = {
        "project": acc,
        "scope": "all named profiles",
        "shared": None,
        "unique": None,
        "direct_test": False,
    }
    intent = (
        "visits"
        if acc == "GSE228421"
        else "arms"
        if acc == "GSE209635"
        else "sites"
        if acc == "GSE282122"
        else "visits"
    )
    for r in rows:
        if subset([r]) != {"shared": r["n_donors"], "unique": r["n_donors"]}:
            raise ValueError("Treatment model registry changed")
    if not complete or len(rows) < 2:
        text = t(
            "指定范围内不足两个可核对的治疗前后配对模型，无法判断供者重叠。",
            "Fewer than two matching paired treatment models cover this selection. Donor overlap is unavailable.",
        )
        if len(rows) == 1:
            text += (
                " "
                + base.clinical.label({"zh": zh}, rows[0])
                + " · "
                + base.clinical.count({"zh": zh}, rows[0])
                + t("，相对基线。", " vs baseline.")
            )
        if not complete and len(rows) > 1:
            rows = []
    else:
        result.update(subset(rows))
        n, u = result["shared"], result["unique"]
        if intent == "visits":
            text = t(
                f"第 3 天和第 14 天的皮损模型纳入同一批 {n} 名供者。两次随访各自与基线配对。没有第 3 天与第 14 天之间的直接配对检验。",
                f"The day 3 and day 14 lesional models include the same {n} donors. Each visit was paired with baseline. There is no direct paired test between day 3 and day 14.",
            )
        elif intent == "arms":
            a, b = sorted(rows, key=lambda r: base.clinical.therapy(r))
            text = t(
                f"第 6 周安慰剂组 {a['n_donors']} 名、托法替布组 {b['n_donors']} 名，共 {u} 名配对供者，两臂无共同供者。各组仅与自身基线配对，没有组间配对检验。",
                f"At week 6 the placebo ({a['n_donors']}) and tofacitinib ({b['n_donors']}) arms shared no donors ({u} distinct donors). Each arm was paired with its own baseline. There is no between-arm paired test.",
            )
        else:
            texts = []
            groups = {
                code: [r for r in rows if base.CODES[r["dx"]] == code] for code in ("UC", "CD")
            }
            for code, group in groups.items():
                if not group:
                    continue
                sites = [
                    base.clinical.ZH_SITE.get(r["tissue"], r["tissue"]) if zh else r["tissue"]
                    for r in group
                ]
                counts = subset(group)
                k = counts["shared"]
                total = counts["unique"]
                if len(group) == 1:
                    texts.append(
                        t(
                            f"{code} {sites[0]}有 {total} 名配对供者。",
                            f"{code} · {sites[0]} includes {total} paired donors.",
                        )
                    )
                else:
                    among = "both sites" if len(group) == 2 else f"all {len(group)} sites"
                    texts.append(
                        t(
                            f"{code} 的{'、'.join(sites)}共 {total} 名配对供者，其中 {k} 名进入全部 {len(group)} 个部位模型。",
                            f"{code} · {', '.join(sites)} include {total} distinct paired donors, with {k} present at {among}.",
                        )
                    )
            if all(groups.values()):
                texts.append(
                    t(
                        f"两病合计 {u} 名，项目内未见共同供者。",
                        f"The two diagnoses have {u} distinct donors with no recorded overlap within this project.",
                    )
                )
            texts.append(
                t(
                    "各模型比较同部位治疗后与基线，没有直接检验部位间或疾病间差异。",
                    "Each model compares follow-up with baseline at the same site. No direct between-site or between-disease test is supplied.",
                )
            )
            text = " ".join(texts)
    for row in rows:
        entry = base._record(row, None, zh, len(records) + 1)
        entry["stats"].update(
            shared_across_all_models=result["shared"],
            distinct_across_models=result["unique"],
            scope_models="|".join(r["cid"] for r in rows),
            direct_between_models=False,
        )
        records.append(entry)
    d["version"] = "HiMOAgent 161"
    d["scope"].update(
        accessions=[acc], diseases=sorted({base.CODES[r["dx"]] for r in rows}) or list(s["dx"])
    )
    d["memory"].update(
        topic=acc,
        intent="paired_donor_overlap",
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    d["records"] = records
    d["clinical158"] = dict(
        intent=intent, accession=acc, available=[r["cid"] for r in rows], direct_response_model=None
    )
    d["visits161"] = result
    d["result"].update(
        mode="records" if records else "no_match",
        answer=acc + " · " + text,
        ids=[x["id"] for x in records],
        evidence=[],
        next="",
    )
    return d


def install(agent):
    if getattr(agent, "_visits161", False):
        return agent
    prev = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            req = request(question, history)
            if req:
                return answer(question, history, *req)
        return prev(question, online, emit, history, chart)

    agent._visits161 = True
    agent.run = run
    return agent
