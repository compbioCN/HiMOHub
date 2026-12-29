"""Bilingual, deterministic interpretation of an active public comparison."""

import re, math
from datetime import datetime, timezone
from urllib.parse import urlencode
import numpy as np
from research66 import blocked
from scoped71 import CLINIC, probability
from evidence72 import LIBRARIES, Registry

CHART = re.compile(
    r"这[张幅些个组两边里次]|当前|上图|此图|图中|图里|火山|显著|校正|上调|下调|上升|下降|几[个对]|多少|富集|配对|组间|方向|横轴|纵轴|斜线|对角线|灰色|红色|蓝色|为什么是灰|如何解读|对照组|供者|样本量|\b(?:this|these|here|volcano|plot|paired|significant|significance|enrichment|enriched|explain|threshold|cutoff|plotted|adjusted|sample size|donors?|upregulated|downregulated|colored|grey|gray|fdr)\b|(?<![a-z])[pq]\s*(?:值|[<>=]|[- ]?values?)",
    re.I,
)
EXTERNAL = re.compile(
    r"机制|全库|检索|查文献|文献|假说|研究设计|治疗建议|用药(?!无效)|怎么治疗|跨疾病|推荐|哪个项目|哪[些个]数据集|\b(?:treat me|medication|hypothes\w*|mechanisms?|publications?|trial|literature|datasets?|papers?|atlas.wide)\b",
    re.I,
)
ENRICH = re.compile(r"通路|富集|基因集|enrich|pathway|gene set|(?<![a-z])go(?![a-z])", re.I)
SAMPLE = re.compile(
    r"多少[人位例名]|多少个?(?:患者|病人|样本|供体)|how many (?:patients|people|subjects|samples)|几[个名位例]?人|组别|配对|供者|样本量|研究设计类型|donors?|sample size|\bpaired\b|sample count",
    re.I,
)
TOKEN = re.compile(r"[0-9a-f]{32}")
AXES = re.compile(
    r"横轴|纵轴|坐标轴|红色|蓝色|红蓝|颜色.*代表|斜线|对角线|斜的|轴是|axes|axis|diagonal|red and blue|what do.*colors?",
    re.I,
)
STATS = re.compile(
    r"为什么.*(?:校正|显著|灰色)|[Pp](?:值)?(?:\s*(?:和|与|/|vs|versus|、|跟|and)\s*)(?:BH\s*)?[qQ]|raw P.*adjusted|adjusted.*raw P|multiple test|[pq]值.*区别|怎么.*灰",
    re.I,
)
from intent72 import (
    QUERY_RULE,
    TOP,
    DESIGN,
    MISSING,
    EFFICACY,
    ABSOLUTE,
    HIGH,
    LOW,
    direction as requested_direction,
    request_rule,
    selected_sets,
    sets_text,
)


def feature_names(text, names, plan):
    candidates = [w for w in re.findall(r"[a-zA-Z][a-zA-Z0-9_.-]*", text) if len(w) > 1]
    ignore = set(
        "GO BH RAW FDR HC3 QUERY TEST CELLS THIS HELP HERE FOR AND FROM HOW WHY WITH CASE THE AS IS IT PLOT SAMPLE ASK MORE GENES YES NO SHOW ABOUT UP DOWN ALL HIGH LOW COUNT IF GROUP DATA BOTH ARE TO BE OF MY OR IN ON AN AT ME DO VS WHAT WHICH WHERE ONLY".split()
    )
    valid = {w.upper().rstrip(".") for w in candidates if w.upper().rstrip(".") not in ignore}
    if not valid:
        return []
    matches = {n.upper(): n for n in names if n.upper() in valid}
    for g in plan["genes"]:
        if g.upper() in valid:
            matches.setdefault(g.upper(), g)
    return list(
        dict.fromkeys(
            matches[w.upper().rstrip(".")] for w in candidates if w.upper().rstrip(".") in matches
        )
    )[:4]


def describe_population(m, t):
    reasons = {
        "mixed": ("涉及不同组织或测序类型", "the selection spans tissues or modalities"),
        "replicates": (
            "至少一组符合条件的独立供者不足 3 人",
            "at least one group has fewer than three eligible donors",
        ),
        "nonclinical": ("当前分组不是临床比较", "the grouping is nonclinical"),
        "paired": ("符合条件的配对供者不足 3 人", "fewer than three donor pairs are eligible"),
        "no_ids": ("没有可用的供者编号", "donor identifiers are unavailable"),
        "size": (
            "当前范围超出在线检验的供者数上限",
            "this selection exceeds the online donor limit",
        ),
    }
    return t(*reasons.get(m["reason"], ("未得到供者级检验", "no donor-level test is available")))


def answer_view(reg, agent, q, view, history):
    if (
        view.get("kind") != "comparison"
        or set(view) != {"kind", "token", "library", "source", "metric", "cutoff"}
        or not all(isinstance(k, str) and len(k) <= 40 for k in view.values())
    ):
        raise ValueError
    if not TOKEN.fullmatch(view["token"]) or view["source"] and not TOKEN.fullmatch(view["source"]):
        raise ValueError
    lib = view["library"]
    if lib and lib not in LIBRARIES:
        raise ValueError
    metric = view["metric"]
    if metric not in ("p", "q", ""):
        raise ValueError
    if not re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", view["cutoff"]):
        raise ValueError
    cutoff = float(view["cutoff"])
    if not 0 < cutoff <= 1:
        raise ValueError
    zh = bool(re.search("[一-鿿]", q))
    t = lambda a, b: a if zh else b
    q0 = re.sub(r"^(?:回到第\s*\d+\s*轮，|Back to turn \d+, )", "", q, flags=re.I)
    if blocked(q) or CLINIC.search(q0) or EXTERNAL.search(q0):
        return
    short = bool(re.search(r"呢[？? ]*$|^(?:what about|how about)\b", q0.strip(), re.I))
    wanted = ENRICH.search(q0)
    if not (
        re.search(r"倍|fold change", q0, re.I)
        or MISSING.search(q0)
        or EFFICACY.search(q0)
        or ABSOLUTE.search(q0)
        or HIGH.search(q0)
        or LOW.search(q0)
        or CHART.search(q0)
        or short
        or wanted
        or SAMPLE.search(q0)
        or AXES.search(q0)
        or STATS.search(q0)
        or DESIGN.search(q0)
        or TOP.search(q0)
    ):
        return
    item = reg.get(view["token"])
    if not item:
        return expired(zh, view, history)
    m = item.meta
    if not m or bool(metric) == bool(m.get("descriptive")):
        raise ValueError
    project = m["project"].split("/")[-1]
    explicit = re.findall(r"(?:GSE|CRA|PRJNA|E-MTAB-)[0-9]+", q0, re.I)
    if any(v.upper() != project.upper() for v in explicit):
        return
    plan = agent.route(q0)
    pointed = re.search(
        r"这[张幅些个组两边里次]|当前|上图|此图|图中|火山|\b(?:here|volcano|this|these|plot)\b",
        q0,
        re.I,
    )
    names = item.names.split("\n")
    aliases = item.aliases.split("\n") if item.aliases else []
    requested = feature_names(q0, names + aliases, plan)
    if not requested and (MISSING.search(q0) or pointed or short):
        guesses = re.findall(r"(?<![A-Za-z0-9_])([A-Z][A-Z0-9_.-]{1,32})(?![A-Za-z0-9_])", q0)
        requested = [
            k
            for k in guesses
            if re.search(r"\d", k)
            and not re.match(r"^(GSE|GSM|CRA|GPL|PRJNA|D\d|CD[48]$|UMAP|FDR|[0-9])", k)
        ][:2]
    ask_gene = requested[0] if requested else ""
    if (
        not pointed
        and not ask_gene
        and not EFFICACY.search(q0)
        and not ABSOLUTE.search(q0)
        and (plan["diseases"] or plan.tissues or plan["programs"])
    ):
        return
    if (
        short
        and not ask_gene
        and not (
            CHART.search(q0)
            or wanted
            or SAMPLE.search(q0)
            or DESIGN.search(q0)
            or MISSING.search(q0)
        )
    ):
        return
    sign = requested_direction(q0, m)
    efficacy = EFFICACY.search(q0)
    groups = m["group1"] + " vs " + m["group2"]

    def note(a, b, tip=""):
        return pack(zh, view, history, project, m["url"], [], t(a, b), tip)

    pop = m["caption"].split(" · ")[-1]
    if plan["populations"] and any(x.casefold() != pop.casefold() for x in plan["populations"]):
        if not (pointed or ask_gene or pop):
            return
        scope = m["caption"] or m["assay"]
        return note(
            f"本次比较范围为 {scope}，没有单独检验所问的细胞群。",
            f"This comparison covers {scope}. It does not test the requested population separately.",
            t("请切换细胞群后再比较。", "Select that population before comparing."),
        )
    if pop and re.search(r"CD4|CD8|Treg|调节性T", q0, re.I) and pop == "T cells":
        return note(
            "当前结果合并了 T 细胞，没有单独检验该亚群。",
            "These results cover T cells collectively. The requested subtype was not tested separately.",
        )
    set_cut = 0.05
    thresholds = QUERY_RULE.findall(q0)
    metric_new, cut_new, changed = request_rule(q0, metric, cutoff)
    if changed is None:
        return note(
            "每次可指定一个严格小于的阈值，例如 P < 0.01 或 q < 0.05。阈值应大于 0 且不超过 1。",
            "Use a single strict cutoff above zero and at most one, such as P < 0.01 or q < 0.05.",
        )
    if wanted:
        if thresholds and (metric_new != "q" or cut_new > 0.05) and metric:
            return note(
                "富集使用 BH q < 0.05 的基因。可进一步指定更严格的基因集 q 阈值。",
                "The gene filter is fixed at BH q < 0.05. A stricter q cutoff can be used for gene sets.",
            )
        if thresholds:
            set_cut = cut_new
        changed = False
    elif changed:
        metric, cutoff = metric_new, cut_new
        view = dict(view, metric=metric, cutoff=str(cutoff))
    ora = item.ora
    if view["source"]:
        extra = reg.get(view["source"])
        if not extra:
            return expired(zh, view, history)
        if extra.meta or extra.key != item.key:
            raise ValueError
        ora = extra.ora
    if lib != ora.get("library", ""):
        raise ValueError
    if ora:
        if wanted and len(requested) > 1:
            return note(
                "请每次查询一个基因在富集结果中的命中情况。",
                "Query one gene at a time to inspect hits in enriched sets.",
            )
        ora = selected_sets(ora, set_cut, sign if wanted else 0, ask_gene if wanted else "")
    active = "Raw P" if metric == "p" else "BH q"
    number = str(cutoff)
    origin = m["url"]
    if metric:
        origin += "&" + urlencode(dict(color72=metric, cut72=number))
        if lib:
            origin += "&lib72=" + lib
    label = " · ".join(
        filter(None, [project, m["caption"], f"{active} < {number}" if metric else "Group means"])
    )
    entries = []
    common = dict(
        project=m["project"],
        group1=m["group1"],
        group2=m["group2"],
        n1=m["n1"],
        n2=m["n2"],
        unit=m["unit"],
        group_field=m["group_field"],
        project_materials=m.get("materials", ""),
        paired=m["paired"],
        population=m["caption"],
        tissue=m.get("tissue", ""),
        method=m["method"],
        scale=m["scale"],
    )

    def record(title, text, **stats):
        entries.append(
            dict(
                kind="Study contrast",
                id="V" + str(len(entries) + 1),
                title=title,
                finding=text,
                url=origin,
                stats={**common, **stats},
            )
        )

    n1, n2 = m["n1"], m["n2"]
    units = {
        "arrays": "张芯片",
        "participants": "名参与者",
        "samples": "个样本",
        "donors": "名供者",
        "measurements": "次测量",
        "cells": "个细胞",
        "nuclei": "个细胞核",
        "profiles": "条表达谱",
    }
    unit = t(units.get(m["unit"], m["unit"]), m["unit"])
    n = (
        t(f"{n1} 对配对观测", f"{n1} pairs")
        if m["paired"]
        else t(f"{n1} 与 {n2} {unit}", f"{n1} vs {n2} {unit}")
    )
    if m["paired"] and m["unit"] == "donors":
        n = t(f"{n1} 名配对供者", f"{n1} paired donors")
    pop = m["caption"]
    context = " · ".join(filter(None, [project, m.get("tissue"), pop]))
    title = context + " · " + groups
    feature = m["feature"]
    unit_name = {
        "gene": ("基因", "genes"),
        "probe": ("探针", "probes"),
        "taxon": ("分类单元", "taxa"),
        "feature": ("特征", "features"),
    }[feature]
    noun = t(*unit_name)
    data = item.data

    def find(target):
        return [
            i
            for i, g in enumerate(names)
            if g.upper() == target.upper() or (aliases and aliases[i].upper() == target.upper())
        ]

    matched = {k: find(k) for k in requested}
    targets = list(dict.fromkeys(i for rows in matched.values() for i in rows))

    def describe(i):
        eff, p, bh, lo, hi = data[i].tolist()
        stats = dict(name=names[i], effect=eff)
        if aliases:
            stats.update(mapped_gene=aliases[i])
        summary = f"{m['scale']} {eff:+.4g}"
        if metric:
            stats.update(p=p, bh_q=bh)
            if math.isfinite(lo) and math.isfinite(hi):
                stats.update(ci_lower=lo, ci_upper=hi)
                summary += f" (95% CI {lo:.3g}, {hi:.3g})"
            summary += f" · P {probability(p)} · BH q {probability(bh)}"
        record(names[i], summary, **stats)

    tip = ""
    if not metric:
        donors = m.get("donors")
        dn = (
            t(
                f"对应 {donors[0]} 与 {donors[1]} 名供者",
                f"from {donors[0]} vs {donors[1]} linked donors",
            )
            if donors
            else t("缺少完整供者信息", "without complete donor links")
        )
        lead = t(
            f"这是均值差异图。两组有 {n}，{dn}。由于{describe_population(m, t)}，只能比较均值，无法计算供者级 P 值。",
            f"This is a mean–difference plot. There are {n}, {dn}. The analysis is descriptive because {describe_population(m, t)}. No donor-level P values are available.",
        )
        if AXES.search(q0) or "火山" in q0:
            lead += t(
                "横轴为两组均值的平均，纵轴为第一组减去第二组的差值。",
                " The x-axis averages the two means. The y-axis shows group 1 minus group 2.",
            )
        if targets:
            values = ", ".join(f"{names[i]} {data[i, 0]:+.3g}" for i in targets[:4])
            lead = t(f"两组均值差为 {values}。", f"Mean differences were {values}. ") + lead
        if efficacy:
            lead = (
                t(
                    "仅凭这两组均值无法判断临床疗效。",
                    "These group means cannot establish clinical benefit. ",
                )
                + lead
            )
        if wanted:
            lead = (
                t(
                    "没有供者级检验结果，未做显著性富集分析。",
                    "No enrichment based on donor significance was performed. ",
                )
                + lead
            )
        if DESIGN.search(q0):
            lead = title + " · " + lead
        record(
            title,
            m["method"] + " · " + n + " · " + dn,
            reason=m.get("reason"),
            linked_donors=str(donors),
        )
        ids = np.argsort(-np.abs(data[:, 0]))[:3]
        if ask_gene:
            ids = targets[:4]
        for i in ids:
            describe(i)
        if ask_gene and not targets:
            lead += t("当前结果没有该基因的记录。", " There is no result for that gene.")
        return pack(zh, view, history, label, origin, entries, lead, "", ask_gene)
    counts, rp, bq = reg.counts(item, cutoff)
    total, p, bh = counts or (len(data), int(rp.sum()), int(bq.sum()))
    mask = rp if metric == "p" else bq
    up = int(np.count_nonzero(mask & (data[:, 0] > 0)))
    down = int(np.count_nonzero(mask & (data[:, 0] < 0)))
    unit_text = t("完整检验集", "all tests") if counts else t("仅绘制部分", "plotted rows only")
    summary = f"{total:,} {noun} · P < {number}   {p:,} · BH q < {number}   {bh:,}"
    partial = len(data) < m["total"]

    if ask_gene and not wanted:
        fragments = []
        for target in requested:
            ix = matched[target]
            if not ix:
                fragments.append(t(f"图中未找到 {target}。", f"No plotted result for {target}. "))
                fragments.append(
                    t("不能据此判断为零表达。", "This does not imply zero expression. ")
                )
                if partial:
                    tip = t("请在完整结果表中检索该名称。", "Search the full comparison table.")
                continue
            if len(ix) > 1:
                if aliases:
                    ids = ", ".join(names[i] for i in ix[:4])
                    fragments.append(
                        t(
                            f"{target} 在图中对应 {len(ix)} 个探针（{ids}），各自独立列示。",
                            f"{target} maps to {len(ix)} plotted probes ({ids}). Results are per probe. ",
                        )
                    )
                    continue
                fragments.append(
                    t(
                        f"{target} 匹配 {len(ix)} 行，需按原始编号区分。",
                        f"{target} matches {len(ix)} rows. Check individual source IDs. ",
                    )
                )
                continue
            i = ix[0]
            eff, p0, q0v = data[i, :3]
            direction = (
                t("估计值更高", "higher in group 1")
                if eff > 0
                else t("估计值更低", "lower in group 1")
                if eff < 0
                else t("估计值相同", "unchanged")
            )
            label_name = target + (f" ({names[i]})" if target.upper() != names[i].upper() else "")
            change = t(
                f"{label_name} 在 {m['group1']} 中相对 {m['group2']} 的{direction}",
                f"{label_name} was {direction}",
            )
            value = p0 if metric == "p" else q0v
            passed = t("达到", "passed") if mask[i] else t("未达到", "did not pass")
            change += t(
                f"，{passed} {active} < {number}（{probability(value)}）",
                f" and {passed} {active} < {number} ({probability(value)})",
            )
            if metric == "p":
                adj = t("通过", "passed") if bq[i] else t("未通过", "did not pass")
                change += t(
                    f"，{adj} BH 校正阈值（q = {probability(q0v)}）",
                    f" and {adj} the BH threshold (q = {probability(q0v)})",
                )
            fragments.append(change + t("。", ". "))
        if len(requested) > 1:
            fragments.append(
                t(
                    "每项效应均比较两组，不能据此排列不同基因的绝对表达量。",
                    "Each effect compares groups for one feature, without ranking absolute expression across features.",
                )
            )
        lead = "".join(fragments)
    elif AXES.search(q0) and not wanted:
        lead = t(
            f"横轴表示第一组相对第二组的效应（{m['scale']}），纵轴为 −log₁₀(P)。红点在第一组更高，蓝点在第二组更高。颜色按 {active} < {number} 判定。",
            f"The x-axis shows the effect for group 1 relative to group 2 ({m['scale']}). The y-axis is −log₁₀(P). Red indicates higher values in group 1, blue in group 2. Colors use {active} < {number}.",
        )
    elif (
        (DESIGN.search(q0) or SAMPLE.search(q))
        and not wanted
        and not (TOP.search(q0) or re.search("显著|significant", q0, re.I) and not efficacy)
    ):
        paired = t("配对", "paired") if m["paired"] else t("非配对", "unpaired")
        lead = t(
            f"{groups}，{n}。{paired}比较，采用 {m['method']}。",
            f"{groups}, {n}. This {paired} comparison used {m['method']}.",
        )
        if pop:
            lead = m["caption"] + " · " + lead
        if m.get("tissue"):
            lead += t(f"取材为 {m['tissue']}。", f" Tissue or material: {m['tissue']}.")
        elif m.get("materials"):
            lead += t(
                f"项目收录组织为 {m['materials']}。",
                f" Project materials include {m['materials']}.",
            )
        elif re.search("组织|取材|tissue|collected", q0, re.I):
            lead += t("结果未标明取材组织。", " No tissue label is recorded.")
        if re.search("健康|healthy", q0, re.I) and not re.search("healthy|健康", groups, re.I):
            lead += t(
                "当前标签未明确写明健康状态。", " The group labels do not specify healthy status."
            )
        if m.get("collapsed"):
            lead += t(
                f"原始两组各有 {m['columns1']} 和 {m['columns2']} 次测量，按供者与组别合并重复测量。",
                f" Repeated observations ({m['columns1']} vs {m['columns2']}) were averaged by donor within group.",
            )
        if m.get("unknown") and m["unit"] != "donors":
            lead += t(
                "无法从这些记录确认独立供者数。",
                " Independent donor numbers are unavailable for these observations.",
            )
    elif (
        (TOP.search(q0) or sign and not re.search("多少|几[个项]|how many", q0, re.I))
        and not wanted
        and not efficacy
    ):
        by = 1 if metric == "p" else 2
        count = re.search(r"(?:前|top\s*)([1-4一二三四])", q0, re.I)
        cap = dict(zip("1234一二三四", (1, 2, 3, 4) * 2)).get(count[1] if count else "", 4)
        sides = [sign] if sign else [1, -1] if HIGH.search(q0) and LOW.search(q0) else [0]
        targets = []
        parts = []
        for side in sides:
            picks = np.flatnonzero(mask & ((data[:, 0] * side > 0) if side else True))
            ix = sorted(picks, key=lambda i: (data[i, by], data[i, 1]))[: min(cap, 4 // len(sides))]
            name = m["group1"] if side == 1 else m["group2"]
            heading = (
                t(f"{name} 中更高", f"higher in {name}")
                if side
                else t("两方向合计", "both directions")
            )
            label_count = t(
                f"{heading}的{noun}有 {len(picks):,} 个", f"{len(picks):,} {noun} ({heading})"
            )
            if ix:
                label_count += t("，排名靠前的有 ", " including ") + ", ".join(
                    names[i] + " (" + active + " = " + probability(data[i, by]) + ")" for i in ix
                )
            parts.append(label_count + t("。", ". "))
            targets.extend(ix)
        lead = t(
            f"图中按 {active} < {number} 筛选，", f"Plotted at {active} < {number}, "
        ) + "".join(parts)
        if metric == "p" and not bh and p:
            lead += t(
                "这些是名义关联，BH 校正后无一通过。",
                "These are nominal associations. None passed BH correction.",
            )
    else:
        lead = t(
            f"{total:,} 个{noun}中，原始 P < {number} 的有 {p:,} 个，BH q < {number} 的有 {bh:,} 个。",
            f"Of {total:,} tested {noun}, {p:,} passed raw P < {number} and {bh:,} passed BH q < {number}.",
        )
        if not counts:
            lead = t("仅统计图中点。", "Plotted points only. ") + lead
        if not bh and p:
            least = min(data[:, 2])
            if not partial:
                lead += t(
                    f"最小 q 为 {probability(least)}。",
                    f" The smallest q was {probability(least)}.",
                )
        if STATS.search(q0):
            lead += t(
                "原始 P 针对单项检验，BH q 考虑同次比较中的多重检验。",
                " Raw P tests one feature. BH q accounts for multiple tests within this comparison.",
            )
        if up + down:
            lead += t(
                f"按 {active} 筛选，图中 {up:,} 个在第一组更高，{down:,} 个在第二组更高。",
                f" Under the {active} rule, {up:,} plotted points are higher in group 1 and {down:,} in group 2.",
            )
        elif not np.any(mask):
            lead += t("该条件下所有点均为灰色。", " This rule leaves all points grey.")
    if (
        sign
        and not (
            ask_gene
            or wanted
            or efficacy
            or TOP.search(q0)
            or STATS.search(q0)
            or AXES.search(q0)
            or SAMPLE.search(q0)
            or DESIGN.search(q0)
        )
        and re.search("多少|几[个项]|how many", q0, re.I)
    ):
        num = up if sign == 1 else down
        group = m["group1"] if sign == 1 else m["group2"]
        lead = t(
            f"按 {active} < {number}，图中有 {num:,} 个{noun}在 {group} 中更高。",
            f"At {active} < {number}, {num:,} plotted {noun} were higher in {group}.",
        )
    if wanted or not (
        sign
        or ask_gene
        or SAMPLE.search(q)
        or AXES.search(q0)
        or DESIGN.search(q0)
        or TOP.search(q0)
        or STATS.search(q0)
        or changed
    ):
        if ora:
            if wanted:
                lead = sets_text(ora, LIBRARIES[lib], sign, t)
                if targets and len(targets) == 1:
                    i = targets[0]
                    effect = data[i, 0]
                    gene_group = m["group1"] if effect > 0 else m["group2"]
                    if effect:
                        lead = (
                            t(
                                f"{names[i]} 的估计值在 {gene_group} 中更高（q = {probability(data[i, 2])}）。",
                                f"{names[i]} was higher in {gene_group} (q = {probability(data[i, 2])}). ",
                            )
                            + lead
                        )
                if ora["up_n"] + ora["down_n"]:
                    lead += t(
                        f"富集输入固定为 BH q < 0.05 的基因，两个方向各 {ora['up_n']} 和 {ora['down_n']} 个。",
                        f" Inputs are fixed at gene BH q < 0.05 ({ora['up_n']} up, {ora['down_n']} down).",
                    )
                if not (ora.get("up", 0) + ora.get("down", 0)) and re.search(
                    "没有生物学|没有变化|no biological", q0, re.I
                ):
                    lead += t(
                        "这并不意味着没有生物学变化。",
                        " This does not establish absence of a biological change.",
                    )
            elif not ora["up_n"] + ora["down_n"]:
                lead += t("没有基因达到富集输入标准。", " No genes qualified for enrichment.")
            else:
                lead += t(
                    f"上调和下调基因分别有 {ora['up']} 和 {ora['down']} 个富集基因集。",
                    f" Enriched sets numbered {ora['up']} among upregulated genes and {ora['down']} among downregulated genes.",
                )
        elif wanted:
            lead = t(
                "本次比较未提供基因集富集结果。",
                "No gene-set enrichment is available for this comparison.",
            )
    if efficacy:
        lead = (
            t(
                f"本次仅比较 {groups} 的分子指标，无法据此判断临床获益或因果关系。",
                f"This molecular comparison ({groups}) cannot establish clinical benefit or causality. ",
            )
            + lead
        )
        if (
            m["paired"]
            and re.search("安慰剂|placebo|treatment effect", q0, re.I)
            and not re.search("placebo|安慰剂", groups, re.I)
        ):
            lead = (
                t(
                    "这项配对比较未单列安慰剂对照。",
                    "This paired comparison has no separate placebo arm. ",
                )
                + lead
            )
    if (
        feature == "taxon"
        and "CLR" in m["scale"]
        and len(targets) == 1
        and re.search(r"倍|fold", q0, re.I)
    ):
        eff = data[targets[0], 0]
        lead = (
            t(
                f"log₂ CLR 的效应 {eff:+.3g} 对应约 {2**eff:.3g} 倍的相对比值，不能当作绝对菌量的倍数。",
                f"A log₂ CLR effect of {eff:+.3g} corresponds to a relative ratio of about {2**eff:.3g}, not an absolute count ratio. ",
            )
            + lead
        )
    if feature == "taxon" and ABSOLUTE.search(q0):
        lead = (
            t(
                f"本次测量使用 {m['scale']}，不能直接判断绝对菌量。",
                f"This comparison uses {m['scale']} and cannot establish absolute microbial abundance. ",
            )
            + lead
        )
    if partial:
        lead += t(
            f"图中仅画出 {len(data):,}/{m['total']:,} 个{noun}，方向计数限于图中点。",
            f" Only {len(data):,} of {m['total']:,} features are plotted. Direction counts refer to plotted points.",
        )
    if wanted and ora and set_cut != 0.05:
        tip = t(
            "表格中按基因集 q 值核对，原图设置保持不变。",
            "Check the set q values in the table. Plot settings are unchanged.",
        )
    table = common["method"] + " · " + n + " · " + summary
    record(
        title,
        table,
        stat_scope=unit_text,
        cutoff=cutoff,
        color=metric,
        total=m["total"],
        plotted=len(data),
        raw_p_hits=p,
        bh_hits=bh,
        higher_group1_plotted=up,
        higher_group2_plotted=down,
    )
    if (ask_gene or targets) and not wanted:
        for i in targets[:4]:
            describe(i)
    elif not wanted and not SAMPLE.search(q) and not DESIGN.search(q0) and not sign:
        for sign in (1, -1):
            ix = np.flatnonzero(mask & (data[:, 0] * sign > 0))
            if len(ix):
                describe(ix[np.argmin(data[ix, 1])])
    if ora:
        text = (
            t("背景基因", "Background")
            + f" {ora['background']} · BH q < 0.05 · ↑ {ora['up_n']} ↓ {ora['down_n']} · "
            + t("基因集", "Sets")
            + f" q < {set_cut} "
        )
        if ora.get("input_gene"):
            text += ora["input_gene"] + " "
        text += " ".join(
            symbol + " " + str(ora[k]) for k, symbol in [("up", "↑"), ("down", "↓")] if k in ora
        )
        if ora.get("up_term") or ora.get("down_term"):
            text += " · " + " / ".join(
                ora[k + "_term"].replace("_", " ") + " (q=" + probability(ora[k + "_q"]) + ")"
                for k in ("up", "down")
                if k + "_term" in ora
            )
        record(LIBRARIES[lib], text, **ora)
    return pack(zh, view, history, label, origin, entries, lead, tip, ask_gene)


def pack(zh, view, history, label, url, entries, answer, tip, gene=""):
    refs = [
        dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in entries[:4]
    ]
    return dict(
        version="HiMOAgent 72",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(zh=zh, genes=[gene] if gene else []),
        records=entries,
        chart=view,
        view71=dict(url=url, label=label),
        memory=dict(topic=label, available=len(history), intent="chart", reset=True),
        trace=[dict(role="Public comparison", status="ok", count=len(entries))],
        literature=dict(status="off", items=[]),
        result=dict(
            mode="records", answer=answer, evidence=refs, next=tip, ids=[r["id"] for r in entries]
        ),
    )


def expired(zh, view, history):
    answer = (
        "这次比较的临时结果已过期。请在原页面重新点击 Compare。"
        if zh
        else "This comparison has expired. Select Compare again on its study page."
    )
    out = pack(zh, view, history, "", "", [], answer, "")
    del out["view71"]
    out["result"]["mode"] = "no_match"
    return out


def install(agent, cat, service, matrix, details):
    reg = Registry(agent, cat, service, matrix, details)
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "comparison":
            data = answer_view(reg, agent, question, chart, history)
            if data:
                return data
            chart = None
        return old(question, online, emit, history, chart)

    agent.run = run
    return reg
