"""Answer about one server-computed pair. Keep individual observations outside the chat."""

import re

import engine75
from answers74 import pack
from research66 import blocked
from scoped71 import CLINIC, probability


def pat(s):
    return re.compile(s, re.I)


GENERAL = pat(
    r"跨疾病|文献|全图谱|全库|药物剂量|该吃|治疗建议|怎么治疗|article|pubmed|literature|clinical advice|treatment advice|across studies|search online"
)
INTENT = pat(
    r"相关|关联|这[个张组里些两幅]|两组|哪[一两]?组|组间|对照|几个|多少|当前|证据|样本|供者|解读|结论|效应|显著|校正|差异|坐标|探针|问题|为什么|为何|怎么|怎么看|解释|图中|横轴|纵轴|分别|方向|负的|正的|缺失|方法|可信|说明|因果|导致|重复|配对|[Pp]值|秩|ρ|\b(view|here|plot|this|these|groups?|between|stronger|weaker|different|significant|association|associations|correlat\w*|why|interpret|probes?|paired|missing|constant|axis|axes|sample|donors?|n|r|p|rho|rank|results?|causal\w*)\b|Pearson|Spearman"
)
COMPARE = pat(
    r"组间|哪[一两]?组|相关.{0,6}(?:差异|区别|不同|更强)|差[别异]显著|一组显著|不同吗|更强|强弱|between|stronger|differ(?!ential)|weaker|compare"
)
METHOD = pat(
    r"方法|计算|怎么做|怎么检验|校正|秩|重复测量|[Pp]值|P[ -]?value|adjust|method|computed"
)
N = pat(
    r"几个|多少|样本|供者|人数|完整|缺失|配对|观测|\b(n|sample|missing|pairs?|donors?|paired|measurements?)\b"
)
PROBE = pat(r"探针|坐标|横轴|纵轴|来源|第几行|\b(probes?|axis|axes|rows?|accession)\b")
CAUSE = pat(r"因果|导致|调控|驱动|机制|引起|caus|regulat|drives?\b")
DIFF = pat(
    r"差异表达|上调|下调|表达更高|表达量|fold.change|differential expression|expression (?:higher|lower)|upregulated|downregulated"
)
SOURCE = pat(r"\b(?:GSE|GSM|CRA|PRJNA|E-MTAB-)\d+\b|\bILMN_\d+\b|#[1-9][0-9]*\b")
UNITS = {
    "arrays": "张芯片",
    "participants": "名参与者",
    "samples": "个样本",
    "donors": "名供者",
    "measurements": "次测量",
    "specimens": "份标本",
    "libraries": "个文库",
    "pairs": "对观测",
}
REASONS = {
    "insufficient": ("完整观测少于 3 个", "fewer than 3 complete observations"),
    "constant": ("至少一个变量在组内恒定", "at least one variable is constant"),
    "missing": ("没有共同有效观测", "no complete observations"),
    "unavailable": ("统计量不可用", "statistic unavailable"),
}


def value(v):
    if abs(v) == 1 or v == 0:
        return str(int(v))
    s = f"{v:.3g}"
    if abs(float(s)) == 1:
        s = f"{v:.6g}"
    return s


def pvalue(p):
    return "< 1e-15" if p == 0 else probability(p)


def axis(m, k):
    extra = m[k + "_source"]
    s = m[k]
    return s + (" · " + extra if extra != s else "") + " (#" + str(m[k + "_row"]) + ")"


def answer(view, q, history):
    if (
        set(view) - {"method"} != {"kind", "token"}
        or view.get("method", "spearman") != "spearman"
        or not isinstance(view["token"], str)
        or not re.fullmatch("[a-f0-9]{32}", view["token"])
    ):
        raise ValueError
    if (
        blocked(q)
        or CLINIC.search(q)
        or GENERAL.search(q)
        or not (INTENT.search(q) or CAUSE.search(q) or DIFF.search(q) or METHOD.search(q))
    ):
        return
    zh = bool(re.search("[一-鿿]", q))

    def t(a, b):
        return a if zh else b

    meta = engine75.resolve(dict(source="correlation", token=view["token"]))
    if not meta:
        out = pack(
            zh,
            view,
            history,
            "",
            "",
            [],
            t(
                "这张散点图的临时结果已过期。请在原页面重新点击 Plot。",
                "This result expired. Select Plot again on the comparison page.",
            ),
            "",
        )
        out.pop("view71")
        out["result"]["mode"] = "no_match"
        return out
    m = meta
    x, y = axis(m, "x"), axis(m, "y")
    label = m["project"].split("/")[-1] + " · " + x + " × " + y
    expected = {
        s.upper()
        for s in (
            m["project"].split("/")[-1],
            m["x_source"],
            m["y_source"],
            "#" + str(m["x_row"]),
            "#" + str(m["y_row"]),
        )
    }
    for k in ("x_source", "y_source"):
        expected.update(m[k].upper().split("|"))
    if any(i.upper() not in expected for i in SOURCE.findall(q)):
        return
    # Explicit genes outside the current pair belong to general research, not this plot.
    for word in re.findall(r"(?<![a-zA-Z0-9_])([A-Z][A-Z0-9-]{1,20})(?![a-zA-Z0-9_])", q):
        if word in (
            "PEARSON",
            "SPEARMAN",
            "TSV",
            "FDR",
            "PCA",
            "BH",
            "RNA",
            "DNA",
            "CLR",
            "UMAP",
            "CI",
            "ID",
            "FC",
            "DE",
            "GEO",
            "OR",
            "AND",
            "PLOT",
            "IF",
            "VS",
            "P",
            "R",
            "DO",
            "IN",
            "TWO",
        ):
            continue
        if word not in expected and not any(
            word in str(m[k]).upper() for k in ("group1", "group2", "x", "y", "assay")
        ):
            return
    names = [m["group1"], m["group2"]]
    groups = [m["one"], m["two"]]
    rank = (
        view.get("method") == "spearman" or bool(re.search("spearman|ρ|秩|rank", q, re.I))
    ) and not re.search("pearson|线性相关", q, re.I)
    view = dict(kind="correlation", token=view["token"])
    if rank:
        view["method"] = "spearman"
    key, pkey, mark = ("rho", "spearmanP", "ρ") if rank else ("r", "p", "r")
    pairname = (x + " × " + y) if m["x"] == m["y"] or PROBE.search(q) else m["x"] + " × " + m["y"]
    entries = []
    parts = []
    marks = []
    sig = []
    for j, (group, g) in enumerate(zip(names, groups), 1):
        n, total = g["n"], m["n" + str(j)]
        size = f"n={n}" if n == total else f"n={n}/{total}"
        stats = {
            k: m[k]
            for k in (
                "project",
                "idx",
                "level",
                "assay",
                "group_field",
                "x",
                "y",
                "x_source",
                "y_source",
                "x_row",
                "y_row",
                "unit",
                "paired",
                "scale",
                "method",
            )
        }
        stats.update(g, group=group, group_size=total)
        if g[key] is not None:
            coeff = f"{mark}={value(g[key])}"
            exact = g.get("spearmanMethod") == "exact"
            kind = (t("精确 P", "exact P") if exact else t("近似 P", "approx. P")) if rank else "P"
            parts.append(f"{group} {coeff} ({size}, {kind} {pvalue(g[pkey])})")
            marks.append(g[key])
            if g[pkey] < 0.05:
                sig.append(group)
        else:
            parts.append(
                group
                + t(" 无法估计", " not estimable")
                + f" ({size}, "
                + t(*REASONS[g["status"]])
                + ")"
            )
        detail = []
        if g["r"] is not None:
            detail.append("Pearson r=" + value(g["r"]) + ", P " + pvalue(g["p"]))
        if g["rho"] is not None:
            prefix = (
                t(", 精确置换 P ", ", exact permutation P ")
                if g.get("spearmanMethod") == "exact"
                else t(", 近似 P ", ", approx. P ")
            )
            detail.append("Spearman ρ=" + value(g["rho"]) + prefix + pvalue(g["spearmanP"]))
        if g["status"] != "ok":
            detail.append(t(*REASONS[g["status"]]))
        unit = t(UNITS.get(m["unit"], m["unit"]), " " + m["unit"])
        detail.insert(
            0,
            t(
                f"{total} {unit}中有 {n} 个完整观测",
                f"{n} complete observations from {total} {m['unit']}",
            ),
        )
        entries.append(
            dict(
                id=f"C{j}",
                title=group + " · " + label,
                kind="Within-group correlation",
                url=m["url"],
                finding=" · ".join(detail),
                stats=stats,
            )
        )
    if len(marks) == 1:
        direction = t("仅在一组可估计", "could be estimated for one group only")
    elif not marks:
        direction = t("两组均无法估计", "could not be estimated")
    elif min(marks) > 0:
        direction = t("在两组中均为正", "were positive in both groups")
    elif max(marks) < 0:
        direction = t("在两组中均为负", "were negative in both groups")
    elif min(marks) * max(marks) < 0:
        direction = t("在两组中符号相反", "had opposite signs in the two groups")
    else:
        direction = t("在至少一组为零", "were zero in at least one group")
    compare = t(
        "两组各自的 P 值检验组内相关，不能据此判断两组相关系数有显著差异。",
        "These P values test each group separately. They do not test a difference in correlations.",
    )
    method = t(
        "按组保留两个特征均有值的观测。Pearson r 衡量线性关系，Spearman ρ 衡量单调关系。两者均报告双侧未校正 P，ρ 在 3–8 个完整观测时使用精确置换检验，更多观测时采用近似检验。",
        "Each group uses complete observations. Pearson r measures linear association and Spearman ρ measures monotonic association. P values are two-sided and unadjusted. Spearman uses exact permutation P for 3–8 observations and an approximation above 8.",
    )
    if COMPARE.search(q):
        if len(marks) == 2:
            stronger = names[int(abs(marks[1]) > abs(marks[0]))]
            bigger = (
                t(f"{stronger} 组的 |{mark}| 较大。", f"{stronger} has the larger |{mark}|. ")
                if abs(marks[0]) != abs(marks[1])
                else t("两组相关系数的绝对值相同。", "The coefficients have equal magnitude. ")
            )
            lead = bigger + compare
        else:
            lead = t(
                "只有一组能计算相关系数，无法比较两组强弱。",
                "Only one group has an estimate, so the strengths cannot be compared.",
            )
    elif CAUSE.search(q):
        lead = t(
            "此图反映组内关联，无法确定谁调控谁。",
            "The plot measures association. It cannot establish a causal direction.",
        )
    elif DIFF.search(q):
        lead = t(
            "这里测量组内相关性。组间表达差异见上方火山图。",
            "The scatter plot measures within-group associations. See the volcano plot for expression differences.",
        )
    elif re.search(r"显著|significant|有意义|有统计学", q, re.I):
        head = t("、", ", ").join(sig)
        lead = t(
            (head + " 组的" if sig else "没有可估计的组达到")
            + ("组内相关达到原始 P < 0.05。" if sig else "原始 P < 0.05。"),
            (head + " met " if sig else "No estimable group met ")
            + "the unadjusted P < 0.05 threshold.",
        )
    elif N.search(q) and not rank:
        lead = t(
            f"两组分别有 {groups[0]['n']}/{m['n1']} 和 {groups[1]['n']}/{m['n2']} 个完整观测。",
            f"The two groups have {groups[0]['n']}/{m['n1']} and {groups[1]['n']}/{m['n2']} complete observations.",
        )
    elif METHOD.search(q) and not re.search("spearman|秩|ρ", q, re.I):
        lead = method
    else:
        method_name = "Spearman" if rank else "Pearson"
        lead = t(
            f"{pairname} 的 {method_name} 相关系数{direction}。",
            f"{pairname} · {method_name} correlations {direction}.",
        )
        if m["level"] == "gene":
            lead = t("按基因汇总后，", "At gene level, ") + lead
    if not marks:
        lead = t(
            pairname + " 在两组均无法估计相关性。",
            pairname + " cannot be estimated in either group.",
        )
    detail = t("，", ", ").join(parts) + t("。", ".")
    answer = lead + ("" if zh else " ") + detail
    if not marks:
        tip = t(
            "换一个在同一批样本中有测量值且存在变异的特征。",
            "Choose features with overlapping observations and within-group variation.",
        )
    elif COMPARE.search(q):
        tip = (
            t(
                "比较组间相关性时，需在配对分析中保留同一人的对应关系。",
                "To compare correlations, preserve matching within participants.",
            )
            if m["paired"]
            else t(
                "比较两组的相关系数差时，先核实两组的独立性，再按独立单位重抽样。",
                "Check whether groups are independent before resampling by independent unit to estimate the difference in correlations.",
            )
        )
    elif len(marks) == 1:
        tip = t(
            "查看每组有效观测数和两个变量的取值范围。",
            "Check the complete observations and range of each feature by group.",
        )
    elif lead == method or CAUSE.search(q) or DIFF.search(q):
        tip = compare
    elif min(g["n"] for g in groups) < 10:
        tip = t(
            "有组别的有效观测较少，结合散点检查是否由单个观测主导，并对照两种相关系数的方向。",
            "Check whether individual points drive the estimates and compare the directions of Pearson and Spearman correlations.",
        )
    else:
        tip = compare
    out = pack(zh, view, history, label, m["url"], entries, answer, tip)
    out["version"] = "HiMOAgent 75"
    out["scope"]["genes"] = list(dict.fromkeys(m[k] for k in ("x_gene", "y_gene") if m[k]))
    out["trace"][0]["role"] = "Within-group correlation"
    return out


def install(agent):
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "correlation":
            result = answer(chart, question, history)
            if result:
                return result
            chart = None
        return old(question, online, emit, history, chart)

    agent.run = run
