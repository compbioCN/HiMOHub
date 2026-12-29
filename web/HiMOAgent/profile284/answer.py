"""Answer only questions that can be grounded in the two plotted variables."""

import re


def intent(q):
    if not isinstance(q, str) or len(q) > 180:
        return
    if re.search(r"(?<![A-Za-z0-9])(?!(?:TSV|RNA|HOLM|FDR|P)\b)[A-Z]{2,}(?![a-z])", q):
        return
    s = re.sub(r"[?？。！!.,，]+$", "", q.lower().strip()).strip()
    if re.fullmatch(
        r"(?:please )?(?:explain|interpret|summari[sz]e|read)(?: this| the| these)?(?: chart| view| result| plot| correlations?| figure| data| associations?| results)?|(?:请|帮我|请帮我)?(?:解释|解读|总结|分析|说明|看看)(?:一下|下)?(?:现在|这|当前|本)?(?:一)?(?:张|个|组|幅)?(?:图|数据|视图|结果|相关性|散点图|相关图|图的结果)?(?:呢)?|(?:这张图|结果|这图)(?:怎么看|说明什么|是什么意思|怎么样|如何解读|呢)|(?:what does|how do i read) this (?:show|mean|plot|chart|figure)",
        s,
    ):
        return "show"
    if re.search(
        r"切换|换成|换为|换到|细胞群|表达量差异|疗效|诊断|治疗|为何|为什么|机制|如何治疗|因果|预测|文献|marker|pathway|diagnos|caus|treat|literature|why|mechanism|predict|\b[a-z]+\d+\w*\b",
        s,
    ):
        return
    if re.fullmatch(
        r"(?:how (?:many|are)|which|what|are|do|does|is|show|compare|can|tell|were|did|and|give|after|p |holm|correlation|sample|donor|n\b|rho\b|where|download|reproduc).*",
        s,
    ) or re.search("[\u3400-\u9fff]", s):
        for k, r in (
            (
                "between",
                r"组间|相差|差异|比.*强|强弱|是否不同|有区别|交互|比较两组|比较各组|between groups|differ|stronger|weaker|interaction|compare groups",
            ),
            (
                "unit",
                r"几个|供者|样本|人数|多少人|多少例|配对|缺失|排除|分析单位|donors?|patients?|pairs?|samples?|participants?|observations?|excluded|omitted|\bn\b|units?",
            ),
            (
                "method",
                r"复现|重算|导出|下载|怎么计算|方法|怎么算|检验方法|置换|method|permut|download|export|reproduc|calculat",
            ),
            (
                "show",
                r"相关|关联|校正|矫正|显著|方向|阳性|p值|p 值|统计学|rho|holm|spearman|correlat|adjust|significan|association|\bp[- ]?values?\b",
            ),
        ):
            if re.search(r, s):
                return k


def describe(rec, zh, kind):
    def tr(c, e):
        return c if zh else e

    def join(words):
        return tr("，", ", ").join(words)

    def unit(row):
        return tr("名供者", "donors") if row["unit"] == "donor" else tr("次测量", "measurements")

    def arm(r):
        return tr("全部样本", "All samples") if r["arm"] == "All samples" else r["arm"]

    def f(v):
        return str(v) if v < 0.05 and float(f"{v:.3g}") >= 0.05 else f"{v:.3g}"

    def reason(row):
        v = row.get("reason281")
        return (
            {
                "First profile constant": "第一项无变异",
                "Second profile constant": "第二项无变异",
                "Both profiles constant": "两项均无变异",
                "Fewer than 3 complete observations": "完整观测不足 3 个",
                "No complete observations": "没有完整观测",
            }.get(v, "无法估计")
            if zh
            else v or "Not estimable"
        )

    rows = rec["rows"]
    usable = [g for g in rows if g["holm"] is not None]
    hits = sum(g["holm"] < 0.05 for g in usable)
    dropped = sum(g["omitted"] for g in rows)
    names = " × ".join(rec["labels"])
    count = len(usable)
    pairs = (
        tr("两个组来自同一批配对供者。", "Both groups use the same paired donors. ")
        if rec["paired"]
        else ""
    )
    if len(rows) > 4:
        focus = sorted(rows, key=lambda g: g["holm"] if g["holm"] is not None else 2)[:3]
    else:
        focus = rows
    if not count:
        headline = tr("各组都无法估计相关性。", "No group had an estimable correlation.")
    elif hits:
        headline = tr(
            f"{count} 个可检验组中有 {hits} 个组的 Holm P < 0.05。",
            f"{hits} of {count} estimable groups had Holm P < 0.05.",
        )
    else:
        headline = tr("各组均未达到 Holm P < 0.05。", "No group met Holm P < 0.05.")
    details = []
    for r in focus:
        label = arm(r) + " · " + str(r["n"]) + " " + unit(r)
        if r["p"] is None:
            summary = reason(r)
        else:
            summary = join(["ρ = " + f(r["rho"]), "P = " + f(r["p"]), "Holm P = " + f(r["holm"])])
        details.append(label + " · " + summary)
    sep = tr("。", ". ")
    evidence = sep.join(details) + sep.strip()
    if len(rows) > 4:
        evidence = tr("按 Holm P 从小到大列出前三组。", "First three groups by Holm P. ") + evidence
    if dropped:
        evidence += tr(
            f"已排除 {dropped} 个缺少供者编号的样本。",
            f" Excluded {dropped} samples without donor identifiers.",
        )
    if rec["outside"]:
        evidence += tr(
            f"另有 {rec['outside']} 个样本未分组。",
            f" {rec['outside']} samples were outside the groups.",
        )
    if kind == "unit":
        text = pairs + tr(
            "各组按两项都有测量的完整观测计数，同组同一供者的重复测量取均值。",
            "Counts use complete observations. Repeated measurements are averaged within donor and group.",
        )
        if all(r["unit"] == "measurement" for r in rows):
            text = tr(
                "图中按完整测量计数。缺少供者编号，无法确认独立人数。",
                "These are complete measurements. Donor counts are unavailable.",
            )
    elif kind == "between":
        text = (
            tr("这里仅有一个组，无法做组间比较。", "There is only one group to evaluate.")
            if len(rows) == 1
            else tr(
                "各组分别检验了相关性，尚未检验组间的相关系数差异。",
                "These within-group tests do not establish a difference between correlations.",
            )
        )
        text += pairs
    elif kind == "method":
        text = tr(
            "下载 Correlations TSV 和 Values TSV。逐组置换计算双侧 Spearman P，对可检验组用 Holm 法校正。",
            "Download Correlations TSV and Values TSV. Two-sided Spearman permutation tests use Holm correction across estimable groups.",
        )
        if any(r.get("exact") for r in usable):
            text += tr(
                "3 至 8 个完整观测枚举所有排列。",
                " Groups of 3–8 complete observations use all permutations.",
            )
        if any(not r.get("exact") for r in usable):
            text += tr(
                "超过 8 个用固定种子置换 9,999 次。",
                " Larger groups use 9,999 seeded permutations.",
            )
    else:
        text = headline
        if hits and all(r["rho"] > 0 for r in usable if r["holm"] < 0.05):
            text += tr(
                "通过校正的组内均为正相关。", " The associations passing correction were positive."
            )
        if hits and all(r["rho"] < 0 for r in usable if r["holm"] < 0.05):
            text += tr(
                "通过校正的组内均为负相关。", " The associations passing correction were negative."
            )
        if len(usable) == 1 and not hits:
            text = f"ρ = {f(usable[0]['rho'])} · " + headline
    if rec.get("shared"):
        text += tr(
            "所选基因参与了该程序评分，相关性包含自身贡献。",
            " The gene contributes to the score, so this correlation includes its own contribution.",
        )
    elif rec["labels"][0] == rec["labels"][1]:
        text = tr(
            "两轴是同一个指标。请选择另一项以比较不同特征。",
            "Both axes show the same profile. Choose another variable to compare distinct features.",
        )
    stats = dict(
        shared=rec.get("shared", False),
        project=rec["project"],
        labels=rec["labels"],
        grouping=rec["field"],
        groups=len(rows),
        tested=count,
        passing=hits,
        paired=rec["paired"],
        arms=rows,
    )
    return names + " · " + text, evidence, stats
