"""Evidence-linked, paired spatial skin comparisons for HiMOAgent."""

from functools import wraps
from pathlib import Path
from urllib.parse import urlencode
import json
import re
from . import route

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "facts.json").read_text(encoding="utf-8"))
FACTS = {(r["project"], r["disease"], r["gene"]): r for r in DATA["rows"]}
if len(FACTS) != 40:
    raise ValueError("Incomplete skin reference")


def fmt(value, digits, signed=False):
    if value is None:
        return "—"
    sign = "+" if signed and value > 0 else ""
    text = f"{value:.{digits}f}"
    if value and float(text) == 0:
        text = f"{value:.3g}"
    return sign + text.replace("-", "−")


def section_summary(row, metric, zh):
    pct = metric == "detection"
    label = ("检出率" if zh else "detection") if pct else "Moran’s I"

    def display(state):
        n = row[f"n_{metric}_{state}"]
        total = row[f"n_{state}_records"]
        value = row[f"median_{metric}_{state}"]
        if value is None:
            text = "无可用值" if zh else "unavailable"
        else:
            text = fmt(value, 2 if pct else 4) + ("%" if pct else "")
        return text + f" ({n}/{total})"

    a, b = (display(k) for k in route.STATES)
    return f"{label} {a} 与 {b}" if zh else f"{label} {a} vs {b}"


def paired_summary(row, metric, zh):
    n = row["n_" + metric]
    pct = metric == "detection"
    label = ("检出率" if zh else "detection") if pct else "Moran’s I"
    if not n:
        return (
            f"{label} 没有两侧都有值的供者，无法计算配对差"
            if zh
            else f"no donor has {label} on both sides, so a paired difference is unavailable"
        )
    value = row["median_delta_pp" if pct else "median_delta_I"]
    delta = fmt(value, 2 if pct else 4, True)
    if pct:
        delta += " 个百分点" if zh else " percentage points"
    up, down, tied = (row[metric + "_" + k] for k in ("up", "down", "tied"))
    if zh:
        counts = "、".join(
            f"{v} 人{msg}" for v, msg in [(up, "升高"), (down, "降低"), (tied, "不变")] if v
        )
        return f"{label} {delta}（{n} 对，{counts}）"
    counts = ", ".join(
        f"{v} {msg}" for v, msg in [(up, "higher"), (down, "lower"), (tied, "tied")] if v
    )
    return f"{label} {delta} ({n} paired, {counts})"


def provenance(row, zh):
    a, b = (row["n_" + s + "_records"] for s in route.STATES)
    d, p = row["n_donors"], row["n_pairs"]
    if row["project"] == "GSE206391":
        return (
            f"{a + b} 张切片来自 {d} 名供者。每人皮损和非皮损各有两张重复切片，先在每人每种状态内取中位数，再做配对比较（{p} 对）。"
            if zh
            else f"{a + b} sections represent {d} donors. Each donor contributed two replicate sections per state. "
            f"Taking their within-state median yields {p} paired comparisons."
        )
    return (
        f"{a + b} 条记录来自 {d} 名供者。先在每人每种状态内汇总重复记录，再对 {p} 名供者的皮损与非皮损做配对比较。另有 {d - p} 人仅有皮损记录。"
        if zh
        else f"{a + b} records represent {d} donors. Collapsing repeats by donor and state leaves {p} paired donors. "
        f"{d - p} additional donor had lesional data only."
    )


def explain(row, request, zh):
    metrics = request.metrics
    if request.level == "donors" or not request.genes:
        return provenance(row, zh)
    if not row["n_detection_lesional"] and not row["n_detection_nonlesional"]:
        return (
            "该标志物未列入测量面板，检出率、Moran’s I 和配对差均无可用值。"
            if zh
            else "This marker is absent from the panel. Detection, Moran’s I and paired differences are unavailable."
        )
    sep = "，" if zh else ", "
    bits = []
    if len(metrics) == 2:
        a, b = (row["median_" + m + "_lesional"] for m in metrics)
        c, d = (row["median_" + m + "_nonlesional"] for m in metrics)
        if all(v is not None for v in (a, b, c, d)) and a != c and b != d:
            if (a - c) * (b - d) < 0:
                bits.append(
                    (
                        "皮损切片检出率较高，空间聚集反而较弱。"
                        if a > c
                        else "皮损切片检出率较低，空间聚集反而较强。"
                    )
                    if zh
                    else (
                        "Lesional sections had higher detection but weaker clustering."
                        if a > c
                        else "Lesional sections had lower detection but stronger clustering."
                    )
                )
            else:
                bits.append(
                    (
                        "皮损切片的检出率和 Moran’s I 中位数均较高。"
                        if a > c
                        else "皮损切片的检出率和 Moran’s I 中位数均较低。"
                    )
                    if zh
                    else (
                        "Both section medians were higher in lesions."
                        if a > c
                        else "Both section medians were lower in lesions."
                    )
                )
    order = "切片中位数（皮损与非皮损）" if zh else "Section medians (lesional vs nonlesional) for "
    bits.append(
        order + sep.join(section_summary(row, m, zh) for m in metrics) + ("。" if zh else ".")
    )
    if request.level != "sections":
        pair = (
            "供者配对差中位数（皮损减非皮损）"
            if zh
            else "Median within-donor differences (lesional minus nonlesional) for "
        )
        bits.append(
            pair + sep.join(paired_summary(row, m, zh) for m in metrics) + ("。" if zh else ".")
        )
    return ("" if zh else " ").join(bits)


def cross_summary(req, zh):
    lines = []
    for gene in req.genes:
        for metric in req.metrics:
            label = ("检出率" if zh else "detection") if metric == "detection" else "Moran’s I"
            key = "median_delta_pp" if metric == "detection" else "median_delta_I"
            deltas = [FACTS[p, req.disease, gene][key] for p in req.projects]
            if all(d is None for d in deltas):
                continue
            if any(d is None for d in deltas):
                msg = (
                    "缺少完整配对数据，无法判断两项研究方向是否一致。"
                    if zh
                    else "cannot be compared across studies because paired data are incomplete."
                )
            elif min(deltas) > 0:
                msg = (
                    "在两项研究中的供者配对差中位数均为正。"
                    if zh
                    else "had a positive median paired difference in both studies."
                )
            elif max(deltas) < 0:
                msg = (
                    "在两项研究中的供者配对差中位数均为负。"
                    if zh
                    else "had a negative median paired difference in both studies."
                )
            else:
                msg = (
                    "在两项研究中的配对差中位数方向不一致。"
                    if zh
                    else "did not show the same direction in both studies."
                )
            lines.append(f"{gene} {label}" + ("" if zh else " ") + msg)
    return lines


def respond(a, q, h, req, start, online, emit):
    import molecule292

    zh = bool(re.search("[一-鿿]", q))

    def t(c, e):
        return c if zh else e

    join = "" if zh else " "
    dx = route.DX.get(req.disease)
    name = dx[0] if zh and dx else req.disease
    records, parts = [], []
    if req.needs:
        parts.append(
            {
                "gene": t(
                    "想比较哪个基因？可查 S100A8、S100A9、CXCL9、KRTDAP、IL7R、PTPRC 或 MZB1。",
                    "Which marker should I compare? Try S100A8, S100A9, CXCL9, KRTDAP, IL7R, PTPRC or MZB1.",
                ),
                "shorten": t(
                    "请选择一到两个基因进行比较。", "Select one or two markers for this comparison."
                ),
                "coverage": t(
                    f"{name} 只有 {'、'.join(route.COVER.get(req.disease, ()))} 有已核对的配对数据。",
                    f"Paired data for {name} are available only in {', '.join(route.COVER.get(req.disease, ()))}.",
                ),
                "disease": t(
                    "请指定皮肤病种。GSE206391 包含银屑病、特应性皮炎和扁平苔藓，GSE202011 包含银屑病和银屑病关节炎。",
                    "Which disease? GSE206391 covers psoriasis, atopic dermatitis and lichen planus. GSE202011 covers psoriasis and psoriatic arthritis.",
                ),
            }[req.needs]
        )
    else:
        if len(req.projects) > 1 and req.level == "default":
            parts.extend(cross_summary(req, zh))
        donors_only = req.level == "donors" or not req.genes
        for project in req.projects:
            for gene in (req.genes[:1] or (None,)) if donors_only else req.genes:
                ref = FACTS[project, req.disease, gene or route.GENES[0]]
                if donors_only:
                    stats = {
                        k: v
                        for k, v in ref.items()
                        if k
                        in (
                            "project",
                            "disease",
                            "section",
                            "n_pairs",
                            "n_donors",
                            "n_lesional_records",
                            "n_nonlesional_records",
                            "n_lesional_donors",
                            "n_nonlesional_donors",
                        )
                    }
                else:
                    stats = ref.copy()
                label = " · ".join(x for x in (project, name, gene if not donors_only else "") if x)
                parts.append(label + " · " + explain(ref, req, zh))
                query = dict(id=ref["section"])
                if gene and ref["n_detection"]:
                    query.update(view="expression", gene=gene, paired335=1)
                url = "/spatial?" + urlencode(query)
                if donors_only:
                    finding = t(
                        "供者来自研究内编号，按同一供者核对两侧切片。",
                        "Donor identifiers were matched within this study.",
                    )
                elif not ref["n_detection"]:
                    finding = t(
                        "未测量，查看原研究切片。", "Marker absent. Open the study section."
                    )
                else:
                    finding = t(
                        f"共 {ref['n_donors']} 名供者，{ref['n_pairs']} 对。括号内分数为有值切片数占该状态全部切片数。",
                        f"{ref['n_donors']} donors, {ref['n_pairs']} pairs. Fractions count sections with data out of all sections per state.",
                    )
                records.append(
                    dict(title=label, kind="Spatial RNA", url=url, finding=finding, stats=stats)
                )
        if req.infer:
            parts.append(
                t(
                    "这里报告配对方向和幅度，未检验组间显著性。",
                    "These are descriptive paired differences. No group significance test was performed.",
                )
            )
        if (
            len(req.metrics) == 2
            and not donors_only
            and any(r["stats"].get("n_detection") for r in records)
        ):
            parts.append(
                t(
                    "检出率衡量阳性位置占比，Moran’s I 衡量邻近位置的表达相似性。",
                    "Detection is the fraction of positive spots. Moran’s I measures expression similarity between neighboring spots.",
                )
            )
    context = dict(
        genes=list(req.genes),
        diseases=[dx[1]] if dx else [],
        sites=["Skin"],
        accessions=list(req.projects),
        zh=zh,
        origin=start,
    )
    follow = ""
    if not req.needs and req.genes and any(g != "MISSING322" for g in req.genes):
        if req.level == "donors":
            follow = t("检出率和空间聚集的方向一致吗？", "Do detection and Moran’s I agree?")
        elif len(req.projects) == 1 and req.disease == "Psoriasis":
            follow = t("跨研究比较这两个指标", "Compare both measures across studies")
        elif req.level != "sections":
            follow = t("有多少配对供者？", "How many paired donors?")
    extra = dict(
        space336=dict(
            projects=list(req.projects),
            disease=req.disease,
            genes=list(req.genes),
            level=req.level,
            metrics=list(req.metrics),
            needs=req.needs,
        )
    )
    data = molecule292.answer(
        a,
        q,
        h,
        context,
        "paired spatial skin",
        336,
        False,
        emit,
        join.join(parts),
        records,
        follow=follow,
        extra=extra,
    )
    if online and records and "MISSING322" not in req.genes:
        from research68 import search

        data["literature"] = search(
            " ".join(
                [req.disease, *req.genes, "spatial transcriptomics lesional skin", *req.projects]
            ),
            5,
        )
        for i, item in enumerate(data["literature"]["items"], 1):
            item["id"] = "W" + str(i)
    return data


def install(assistant65):
    if getattr(assistant65, "_space336", False):
        return
    old = assistant65.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None and isinstance(question, str) and 0 < len(question) <= 256:
            h = history or ()
            req, start = route.resolve(question, h)
            if req:
                return respond(assistant65, question, h, req, start, online, emit)
        return old(question, online, emit, history, chart)

    assistant65.run = run
    assistant65._space336 = True
