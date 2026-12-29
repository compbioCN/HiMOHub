"""Study-scoped expression answers use complete group measurements, never canvas points."""

import re
from urllib.parse import urlencode
import engine76
import answers73
from answers74 import pack
from atlas73 import CLINIC, blocked, TITLES, ZH


def pattern(s):
    return re.compile(s, re.I)


RANK = pattern(
    r"哪些|哪个|哪类|哪群|最大|最少|最低|最高|排行|排名|更多|各群|各组|分布|更高|top|highest|lowest|where|most|which (?:group|population|type|cell|subtype)|rank"
)
RATE = pattern(
    r"检出|阳性|比例|占比|百分|占多|多少.*表达|表达.*多少|表达率|%|positive|fraction|percent|detect|prevalen|proportion|how many.*(?:express|transcript)"
)
COVER = pattern(
    r"测量|测了|没测|未测|分母|样本量|覆盖|缺失|零值|全零|没表达|没检出|未检出|多少条|多少个|有多少|[Mm]easur|missing|zero|coverage|how many|available|denominator"
)
PROGRAM = pattern(r"成员|评分|打分|程序|模块|signature|program|members?|score")
METHOD = pattern(r"怎么[算计]|算法|什么方法|定义|算的|method|calculat|computed|definition")
CONTEXT = pattern(
    r"表达|图上|图中|这[张个些种里群]|当前|此图|概括|解读|总结|结论|解释|为什么|均值|平均|水平|多少|显示|如何|颜色|什么|怎么看|怎么样|呢[？? ]*$|预览|explain|this|summary|view|interpret|expression|expressed|mean|average|plot|about|signal|levels?|color|preview"
)
LOW = pattern("最低|最少|lowest|least")
PREVIEW = pattern(
    r"抽样|点数|图上|图中有|显示了|图里|几万个|看不到|不显示|空白|预览|preview|sampled|visible|points|drawn|plotted|dots"
)
NON_GENE = set(
    "ALL AND ANY ARE AS AT BY CAN CAT CELL CELLS DATA DNA DO DOES EACH EXPLAIN FOR GENE GENES GO GROUP HIGH HOW IF IN IS IT LOW MAP MEAN NEW NO OF ON ONE OR PLOT RNA SEE SET SHOW STUDY THAT THE THESE THIS TO TOP TYPE TYPES VIEW WAS WHAT WHERE WHICH WITH ZERO".split()
)


def fmt(v):
    return "0" if not v else f"{v:.4g}"


def pct(v):
    if 0 < v < 0.01:
        return "<0.01%"
    if 99.99 < v < 100:
        return ">99.99%"
    return f"{v:.2f}%"


def link(data, r):
    return data["url"] + ("&" + urlencode({"focus": r["label"]}) if r.get("label") else "")


def requested_features(a, q, selected):
    # A marker in a population label (e.g. IFIT1+ neutrophils) does not change the selected gene.
    if selected:
        q = re.sub(re.escape(selected), " ", q, flags=re.I)
    result = []
    for word in re.findall(r"(?<![a-zA-Z0-9_.-])[a-zA-Z][a-zA-Z0-9_.-]*(?![a-zA-Z0-9_.+-])", q):
        upper = word.rstrip(".").upper()
        if upper in NON_GENE or upper not in a.sc._GENEMAP:
            continue
        if word.islower() and not any(v.isdigit() for v in word):
            continue
        if upper not in result:
            result.append(upper)
    return result


def wrap(view, history, zh, caption, url, entries, lead, tip, genes):
    out = pack(zh, view, history, caption, url, entries, lead, tip)
    out["version"] = "HiMOAgent 76"
    out["trace"][0]["role"] = "Study expression"
    out["scope"]["genes"] = genes
    return out


def answer(a, q, view, history):
    if set(view) != {"kind", "id", "level", "index", "gene", "program"} or not all(
        type(v) is str for v in view.values()
    ):
        raise ValueError
    scope = dict(kind="map", id=view["id"], level=view["level"], index=view["index"])
    i, k, j = a.select(scope)
    query = {key: view[key] for key in ("id", "level", "gene", "program")}
    data = engine76.resolve(query)
    if blocked(q) or CLINIC.search(q) or answers73.UNRELATED.search(q):
        return
    project = data["project"]
    if any(
        c.upper() not in project.upper().split("/")
        for c in re.findall(r"(?:GSE|CRA|PRJNA|E-MTAB-)[0-9]+", q, re.I)
    ):
        return
    prompt = re.sub(r"^(?:回到第\s*\d+\s*轮，|Back to turn \d+, )", "", q, flags=re.I)
    zh = bool(re.search("[一-鿿]", prompt))

    def t(z, en):
        return z if zh else en

    level = (ZH if zh else TITLES)[k]
    if data["program"]:
        prompt = re.sub(re.escape(data["program"]), " program ", prompt, flags=re.I)
    selected = data["rows"][j]["label"] if j is not None else ""
    genes = requested_features(a, prompt, selected)
    route = a.agent.route(prompt)
    if route["diseases"] and (
        len(route["diseases"]) > 1
        or re.search(r"更高|更低|比较|相比|谁|疾病间|higher in|versus| vs ", prompt, re.I)
    ):
        return
    suspect = re.fullmatch(
        r"(?:(?:查找|查询|查看|换成|what about |find |how about )\s*)?([A-Za-z][A-Za-z0-9_.-]{1,32})\s*(?:呢|的?表达(?:量|情况)?(?:如何|怎么样)?|有吗|有多少|在这里表达吗)?[？?。 ]*",
        prompt,
        re.I,
    )
    if not genes and suspect and not route["diseases"] and not route["populations"]:
        token = suspect[1].rstrip(".").upper()
        if (
            token in ("P53", "IL-6")
            or token not in NON_GENE
            and (
                any(c.isdigit() for c in token)
                or token == suspect[1]
                and not re.search("UMAP|FDR|TSV|RNA|DNA|QC|BH", token)
            )
        ):
            tip = t(
                "请按图谱中的基因符号查询，例如 S100A8。",
                "Use a gene symbol from the atlas, such as S100A8.",
            )
            out = wrap(
                view,
                history,
                zh,
                "",
                data["url"],
                [],
                t(
                    f"图谱中未找到基因符号 {token}。",
                    f"No exact atlas gene symbol matched {token}.",
                ),
                tip,
                [],
            )
            out.pop("view71")
            out["result"]["mode"] = "no_match"
            return out
    if len(genes) > 2:
        return
    # Keep project questions about study design on the verified donor/model path.
    if any(
        p.search(prompt)
        for p in (
            answers73.MODEL,
            answers73.CLINICAL,
            answers73.MATCH,
            answers73.RULES,
            answers73.BREAK,
        )
    ) and not re.search(
        "这张图|图中|检出|测量|覆盖|这群.*表达|细胞.+平均|mean expression|coverage|positive|detection",
        prompt,
        re.I,
    ):
        fallback = q
        if data["gene"] and not genes and answers73.MODEL.search(prompt):
            fallback += " " + data["gene"]
        return answers73.answer(a, fallback, scope, history)
    if not (
        genes
        or any(p.search(prompt) for p in (RANK, RATE, COVER, PROGRAM, METHOD, CONTEXT, PREVIEW))
    ):
        return
    if len(genes) == 2:
        pair = []
        for g in genes:
            result = answer(
                a,
                "查看表达" if zh else "Explain this view.",
                dict(view, gene=g, program=""),
                history,
            )
            if not result:
                return
            row = result["records"][0]
            pair.append(dict(row, id="E" + str(len(pair) + 1)))
        loc = selected or t("全项目", "Study total")
        lead = loc + " · " + ("" if zh else " ").join(r["finding"] for r in pair)
        tip = t(
            "两项分别汇总。若要看共同表达，需要核对两项都有测量值的同一批细胞。",
            "These are separate summaries. Coexpression requires the same profiles to be measured for both genes.",
        )
        return wrap(
            view,
            history,
            zh,
            loc + " · " + " / ".join(genes),
            link(data, data["rows"][j] if selected else data),
            pair,
            lead,
            tip,
            genes,
        )
    if genes and genes[0] != data["gene"].upper():
        data = engine76.resolve(dict(query, gene=genes[0], program=""))
    gene, title = data["gene"], data["title"]
    labels = {r["label"].casefold(): r["index"] for r in data["rows"]}
    names = [
        v
        for n, v in labels.items()
        if len(n) > 2 and re.search("(?<![a-z0-9])" + re.escape(n) + "(?![a-z0-9])", prompt, re.I)
    ]
    if not names and re.search(r"细胞|cells?|单核|巨噬|中性粒|淋巴", prompt, re.I):
        names = [labels[t.casefold()] for t in route["populations"] if t.casefold() in labels]
    names = list(dict.fromkeys(names))
    if len(names) == 1:
        j = names[0]
    focus = data["rows"][j] if j is not None else data
    initial = a.context(i, k, j)
    unit = (
        t("个细胞核", "nuclei")
        if not initial["cells"]
        else t("个细胞", "cells")
        if not initial["nuclei"]
        else t("条表达谱", "profiles")
    )
    accepted = dict(view, index=str(j) if j is not None else "", gene=gene, program=data["program"])
    base = focus.get("label", t("整个项目", "Study total"))
    caption = " · ".join(
        filter(
            None,
            [
                project.split("/")[-1] if len(project) < 28 else "Study " + str(i),
                level,
                focus.get("label"),
                title,
            ],
        )
    )
    entries = []

    def facts(r):
        n, rn = r["profiles"], r["measured"]
        if not rn:
            return t(
                f"{n:,} 条中没有 {title} 的测量值，无法计算检出率。",
                f"None of {n:,} profiles measured {title}. Detection is undefined.",
            )
        avg = fmt(r["mean"])
        if not gene:
            return t(
                f"平均分 {avg}，{rn:,} 条表达谱。", f"Mean score {avg} across {rn:,} profiles."
            )
        coverage = t(f"共 {n:,} 条，", f"{rn:,}/{n:,} measured. ") if n != rn else ""
        if not r["positive"]:
            return coverage + t(
                f"测过 {title} 的 {rn:,} 条均未检出（0/{rn:,}）。",
                f"{title} was measured but not detected (0/{rn:,}).",
            )
        share = pct(r["pct"])
        return coverage + t(
            f"{title} 在 {r['positive']:,}/{rn:,} 条已测表达谱中检出（{share}），平均表达 {avg}。",
            f"{title} detected in {r['positive']:,}/{rn:,} measured profiles ({share}), mean expression {avg}.",
        )

    def record(r):
        meta = {key: r[key] for key in ("profiles", "measured", "positive", "pct", "mean")}
        preview = a.context(i, k, r.get("index"))["preview"]
        meta.update(
            study=i,
            project=project,
            level=k,
            group_index=r.get("index"),
            group=r.get("label", ""),
            gene=gene,
            program=data["program"],
            members=data["genes"],
            total_members=data["total_genes"],
            preview=preview,
        )
        if not gene:
            meta["missing_members"] = data["missing"]
        name = r.get("label", t("项目合计", "Study total"))
        meta["supplemental"] = r["profiles"] if preview == 0 and r.get("index") is not None else 0
        entries.append(
            dict(
                kind="Study expression",
                id="E" + str(len(entries) + 1),
                title=name + " · " + title,
                finding=facts(r),
                url=link(data, r),
                stats=meta,
            )
        )

    record(focus)
    tip = ""
    subject = t(f"{base} 中，", base + " · ")
    lead = subject + facts(focus)
    rank = RANK.search(prompt)
    coverage = t(
        f"使用 {data['genes']}/{data['total_genes']} 个成员基因。",
        f" Scored with {data['genes']}/{data['total_genes']} member genes.",
    )
    if not gene:
        lead = title + " · " + lead + coverage
        if RATE.search(prompt):
            tip = t(
                "程序报告成员基因的平均分。要看检出率，请选择一个成员基因。",
                "Select one member gene to see detection. The program summarizes member expression.",
            )
        if data["missing"] and (COVER.search(prompt) or re.search(r"成员|members?", prompt, re.I)):
            lead += (
                t("未纳入的成员为 ", " Excluded members were ")
                + ", ".join(data["missing"])
                + t("。", ".")
            )
    if PREVIEW.search(prompt):
        n = initial["preview"]
        lead = (
            t(
                f"常规预览抽中 {n:,}/{focus['profiles']:,} 条。",
                f"The regular preview contains {n:,}/{focus['profiles']:,} profiles. ",
            )
            + lead
        )
    elif METHOD.search(prompt):
        tip = (
            t(
                "均值和检出率的分母都是已测表达谱数，均值包括测量值为零的记录。",
                "The mean includes measured zeros. Both mean and detection use all measured profiles.",
            )
            if gene
            else t(
                "对项目全体均有测量的成员基因等权取平均，再按群汇总。",
                "The score equally weights members measured throughout the project and is summarized by population.",
            )
        )
    if gene and re.search(
        r"没测|未测|缺测|缺失|分母|missing|not measured|unmeasured|denominator", prompt, re.I
    ):
        absent = focus["profiles"] - focus["measured"]
        lead = t(
            f"{base} 共 {focus['profiles']:,} 条，{absent:,} 条未测 {gene}，检出率分母为 {focus['measured']:,}。",
            f"{base} · {absent:,} of {focus['profiles']:,} profiles lack a {gene} measurement. The detection denominator is {focus['measured']:,}.",
        )
        if not focus["measured"]:
            lead += t("没有可计算的检出率。", " No detection estimate is available.")
    elif (
        gene
        and focus["measured"]
        and re.search(
            r"不表达|未表达|没表达|没检出|未检出|零值|non.express|undetected|zeros?", prompt, re.I
        )
    ):
        zeros = focus["measured"] - focus["positive"]
        lead = t(
            f"{base} 的 {focus['measured']:,} 条已测表达谱中，{zeros:,} 条未检出 {gene}，{focus['positive']:,} 条检出。",
            f"{base} · Among {focus['measured']:,} measured profiles, {zeros:,} had no detected {gene} and {focus['positive']:,} were positive.",
        )
    elif re.search("显著|significant|统计检验", prompt, re.I):
        lead = (
            t(
                "这张图汇总组内表达，没有检验组间差异。",
                "The map summarizes expression without testing group differences. ",
            )
            + lead
        )
        tip = t(
            "可追问本群的供者级差异结果。",
            "Ask about donor-level contrasts in the selected population.",
        )
    relative = bool(
        j is not None
        and re.search(
            r"比其他|比别|比其它|高吗|低吗|高不高|高还是低|relative to|is .* (?:high|low)|than (?:the )?other",
            prompt,
            re.I,
        )
    )
    if (rank or relative) and data["measured"]:
        key = "pct" if gene and RATE.search(prompt) else "mean"
        ranked = sorted(
            (r for r in data["rows"] if r[key] is not None),
            key=lambda r: ((1 if LOW.search(prompt) else -1) * r[key], -r["measured"]),
        )
        metric = (
            t("检出率", "detection")
            if key == "pct"
            else t("平均表达", "mean expression")
            if gene
            else t("平均分", "mean score")
        )
        extreme = t("最低", "lowest") if LOW.search(prompt) else t("最高", "highest")
        if len(ranked) > 1 and ranked[0][key] == ranked[-1][key]:
            lead = (
                t(
                    f"{len(ranked)} 个有测量值的群体中，{title} 的{metric}相同。",
                    f"{title} had the same {metric} in all {len(ranked)} measured populations. ",
                )
                + lead
            )
        elif ranked:
            best = ranked[0]
            tied = sum(r[key] == best[key] for r in ranked)
            label = best["label"]
            part = (
                t(
                    f"等 {tied} 个群体并列",
                    " and " + str(tied - 1) + " other populations shared the ",
                )
                if tied > 1
                else t("", " had the ")
            )
            lead = t(
                f"{level}中，{label}{part} 的 {title} {metric}{extreme}。",
                f"{label}{part}{extreme} {metric} for {title}. ",
            ) + facts(best)
            if relative:
                if focus[key] is not None:
                    place = 1 + sum(r[key] > focus[key] for r in ranked)
                    lead = t(
                        f"{base} 的 {title} {metric}在 {len(ranked)} 个有测量值的群体中排第 {place}（从高到低）。",
                        f"{base} ranked {place} of {len(ranked)} measured populations by {metric} of {title}, highest first. ",
                    ) + facts(focus)
                else:
                    lead = subject + facts(focus)
            if not gene:
                lead += coverage
            for r in ranked[:3]:
                if r.get("index") != j:
                    record(r)
            tip = t(
                "可在证据中对照各群的测量数和均值。",
                "Compare group sizes and means in the evidence.",
            )
            if best["measured"] < 10:
                tip = t(
                    f"排在首位的群体只有 {best['measured']} 个有效观测，请结合各群测量数解读。",
                    f"The leading estimate is based on only {best['measured']} measured profiles. Compare group sizes alongside the estimates.",
                )
    if j is not None and initial["preview"] == 0:
        if PREVIEW.search(prompt):
            lead = (
                t(
                    f"常规预览没有抽到这群细胞。聚焦后按原始坐标补绘 {focus['profiles']:,} 条表达谱。",
                    f"The regular preview missed this group. Focusing it adds {focus['profiles']:,} profiles at their original coordinates. ",
                )
                + subject
                + facts(focus)
            )
            if not gene:
                lead += coverage
        tip = t(
            "放大查看各点的实际位置，统计以完整分群为准。",
            "Zoom to inspect individual points. Counts refer to the complete population.",
        )
    if not tip:
        tip = (
            t(
                "切换至图谱亚群，查看同一基因在各亚群的分布。",
                "Switch to atlas subtypes to compare the same gene.",
            )
            if gene and k != "subtype"
            else t(
                "可下载完整分组表核对各群的测量数。",
                "Download the group summary for the full measurement counts.",
            )
        )
    return wrap(
        accepted,
        history,
        zh,
        caption,
        link(data, focus),
        entries,
        lead,
        tip,
        [gene] if gene else [],
    )


def install(agent, atlas):
    prior = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "expression":
            data = answer(atlas, question, chart, history)
            if data:
                return data
            chart = None
        return prior(question, online, emit, history, chart)

    agent.run = run
