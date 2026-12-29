"""Bilingual, project-scoped answers. No per-cell records or user uploads go to the agent."""

import re
import conditions73 as cond
from datetime import datetime, timezone
from urllib.parse import urlencode
from atlas73 import Atlas, LEVELS, TITLES, ZH, mapped_link, marker_p, CLINIC, blocked, probability


def pattern(s):
    return re.compile(s, re.I)


UNRELATED = pattern(
    r"文献|跨疾病|全库|全图谱|研究设计|假说|用药建议|该吃|怎么治|剂量|literature|publication|study design|hypothesi|mechanism|across (?:projects|diseases)|what drug"
)
CONTEXT = pattern(
    r"这[些个张组群边部分里是]|当前|此群|图中|上图|多少|几个|哪些|为什么|来源|分群|标记|注释|同名|亚群|怎么解读|怎么理解|细胞类型|细胞数|供体|供者|样本|检出|表达|差异|UMAP|cluster|marker|cell type|\b(?:this|these|here|explain|selected|atlas|plot|cells|nuclei|mapped|samples?|donors?|genes?|populations?)\b"
)
MARKER = pattern(r"标记|标志|基因|表达|检出|阳性|marker|gene|express|detect|positive")
MATCH = pattern(
    r"注释|分群|一致|对应|同名|不同|一样|重叠|重合|交集|多出|多了|相差|差了|归入|图谱差|变成|去哪|属于|哪些亚群|哪些大类|overlap|match|where .*map|annotation|annotated|same cells|differences? between|agree|different|disagree"
)
SUB = pattern(r"亚群|亚型|精细|subtype|subset")
CLINICAL = pattern(
    r"供者|患者|样本|个人|多少人|病人|供体|样品|复本|独立个体|donors?|patients?|samples?|individuals?|participants?"
)
BREAK = pattern(
    r"疾病|病种|诊断|组别|组分|临床分组|访视|时间点|分组|包括哪些病|时点|哪几组|diseases?|diagnos|visit|clinical group|time points?"
)
MODEL = pattern(
    r"高于|低于|高过|between groups|compared (?:with|to)|higher than|lower than|组间差异|组间.*比较|组间.*变化|病例组|治疗后|差异显著|治疗有效|对治疗|\bvs\b|versus|显著变化|对照.*[高低]|对照.*差异|病例对照|差异表达|differential|efficacy|疗效|治疗前后|治疗效果|治疗有效|配对|差异分析|疾病差异|病例.*对照|患者.*对照|供[体者]级|供[体者]模型|对照.*病例|显著[升降上下]|上调|下调|变化|D28|M3|治疗反应|pseudobulk|donor model|donor.level|pairs?|paired|treatment|response to|after treatment|case vs|differential|after therapy|upregulat|downregulat"
)
POINTS = pattern(
    r"抽样|预览|显示|图上|点数|多少点|点这么|实际画|空白|几万个|drawn|plotted|sampled|preview|visible|displayed|dots|points"
)
RULES = pattern(r"准确率|可信度|置信度|accuracy|confidence")


def frac(x, y):
    p = 100 * x / y
    return "<0.01%" if 0 < p < 0.01 else ">99.99%" if 99.99 < p < 100 else f"{p:.2f}%"


def model_summary(items, genes, t):
    """Keep model direction in source order. The complete numerical answer is in the evidence."""
    if not genes:
        return t("现有供者比较包括 ", "Available donor comparisons include ") + t("，", " | ").join(
            x["tag"] + " · " + x["sample"] for x in items[:4]
        )
    known = [x for x in items if x["q"] is not None]
    passed = [x for x in known if x["q"] < 0.05]
    same = len(set(x["gene"] for x in items)) == 1
    gene = items[0]["gene"] if same else ""
    sites = {x["tissue"] for x in items}
    pairs = {(x["case"], x["ref"]) for x in items}
    if len(known) == len(items) and not passed and same:
        direction = (
            t("均低于", "lower than")
            if all(x["effect"] < 0 for x in items)
            else t("均高于", "higher than")
            if all(x["effect"] > 0 for x in items)
            else ""
        )
        if (
            len(sites) == 1
            and len(items) > 1
            and len(set(x["ref"] for x in items)) == 1
            and direction
            and len(pairs) == len(items)
        ):
            names = t("、", " and ").join(x["case"] for x in items)
            return t(
                f"{gene} 在 {names} 的表达估计{direction} {items[0]['ref']}，两两比较均未通过 BH 校正。",
                f"{gene} expression was estimated to be {direction} {items[0]['ref']} at {names}. None of these comparisons passed BH correction.",
            )
    if (
        len(items) > 1
        and len(pairs) == 1
        and len(sites) == len(items)
        and same
        and len(passed) == 1
        and len(known) == len(items)
    ):
        x = passed[0]
        trend = t("升高", "higher") if x["effect"] > 0 else t("降低", "lower")
        return t(
            f"{x['case']} 与 {x['ref']} 相比，{gene} 在 {len(items)} 个部位中仅在 {x['tissue']} 显著{trend}（BH q = {probability(x['q'])}）。",
            f"Comparing {x['case']} with {x['ref']}, {gene} was significantly {trend} only in {x['tissue']} among {len(items)} sites (BH q = {probability(x['q'])}).",
        )
    lines = []
    for x in items[:4]:
        if x["q"] is None:
            trend = t("校正值缺失", "no adjusted result")
        elif x["q"] >= 0.05:
            trend = t("未通过 BH 校正", "did not pass BH correction")
        else:
            trend = (
                t("显著升高", "significantly higher")
                if x["effect"] > 0
                else t("显著降低", "significantly lower")
            )
        lines.append(
            f"{x['tag']} · {x['gene']} {trend} (log₂ FC {x['effect']:+.3g}, q {probability(x['q'])})"
        )
    return t("。", " | ").join(lines) + t("。", ".")


def answer(a, q, v, history):
    i, k, j = a.select(v)
    x = a.data[i]
    if blocked(q) or CLINIC.search(q) or UNRELATED.search(q):
        return
    if any(
        key.upper() not in x["project"].upper().split("/")
        for key in re.findall(r"(?:GSE|CRA|PRJNA|E-MTAB-)[0-9]+", q, re.I)
    ):
        return
    explicit_models = {
        m["title"] for m in a.models.get(i, []) if m["title"].casefold() in q.casefold()
    }
    if not (
        explicit_models
        or cond.by_group(q)
        or CONTEXT.search(q)
        or CLINICAL.search(q)
        or MATCH.search(q)
        or MARKER.search(q)
        or BREAK.search(q)
        or MODEL.search(q)
        or POINTS.search(q)
        or RULES.search(q)
        or re.search(r"呢[?？ ]*$|what about|how about", q, re.I)
    ):
        return
    zh = bool(re.search("[一-鿿]", q))
    t = lambda z, e: z if zh else e
    levels = ZH if zh else TITLES
    for title in explicit_models:
        q = re.sub(re.escape(title), " donor model ", q, flags=re.I)
    plan = a.agent.route(q)
    # Exact, public population names take priority over a nickname or a substring.
    names = {name.casefold(): n for n, (name, size) in enumerate(x[k])}
    mentioned = [
        n
        for name, n in names.items()
        if len(name) > 2
        and re.search(r"(?<![a-z0-9])" + re.escape(name) + r"(?![a-z0-9])", q, re.I)
    ]
    if not mentioned or len(plan["populations"]) > 1:
        mentioned = list(
            dict.fromkeys(
                mentioned
                + [
                    names[name.casefold()]
                    for name in plan["populations"]
                    if name.casefold() in names
                ]
            )
        )
    if len(mentioned) == 1 and (j is None or not MATCH.search(q)):
        j = mentioned[0]
        v = dict(v, index=str(j))
    meta = a.context(i, k, j)
    selected = j is not None
    n = meta["n"]
    name = meta["group"]
    project = x["project"].split("/")[-1]
    if len(project) > 23:
        project = "Study " + str(i)
    ref = meta["map"]
    subtitle = " · ".join(filter(None, [project, TITLES[k], name]))
    base = " · ".join(filter(None, [levels[k], name]))
    unit = (
        t("个细胞核", "nuclei")
        if not meta["cells"]
        else t("个细胞", "cells")
        if not meta["nuclei"]
        else t("条表达谱", "profiles")
    )
    summary = t(f"{base} 包含 {n:,} {unit}", f"{base} · {n:,} {unit}")
    if selected:
        summary += t(f"，占项目总数的 {frac(n, x['n'])}。", f" ({frac(n, x['n'])} of the project).")
    else:
        summary += t(f"，共 {len(x[k])} 群。", f" in {len(x[k])} populations.")
    records = []

    def record(title, finding, url=ref, **kw):
        records.append(
            dict(
                id="A" + str(len(records) + 1),
                kind="Study UMAP",
                title=title,
                finding=finding,
                url=url,
                stats={**meta, **kw},
            )
        )

    def finish(lead, tip=""):
        items = [
            dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in records[:5]
        ]
        return dict(
            version="HiMOAgent 73",
            date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            scope=dict(zh=zh, genes=genes),
            records=records,
            chart=v,
            view71=dict(url=ref, label=subtitle),
            memory=dict(topic=subtitle, available=len(history), intent="chart", reset=True),
            trace=[dict(role="Study UMAP", status="ok", count=len(records))],
            literature=dict(status="off", items=[]),
            result=dict(
                mode="records",
                answer=lead,
                evidence=items,
                next=tip,
                ids=[r["id"] for r in records],
            ),
        )

    genes = [g.upper() for g in plan["genes"] if g.upper() in a.sc._GENEMAP][:3]
    for word in re.findall(r"[A-Za-z][A-Za-z0-9_.-]+", q):
        gene = word.rstrip(".").upper()
        if (
            gene in a.sc._GENEMAP
            and gene not in genes
            and gene
            not in (
                "GO",
                "ALL",
                "SET",
                "CAT",
                "REST",
                "IF",
                "WAS",
                "HAVE",
                "WITH",
                "VS",
                "DO",
                "AT",
                "D28",
                "M3",
                "CP",
                "RA",
                "T",
                "B",
                "AS",
                "IT",
                "KIT",
                "IS",
            )
            and (word.isupper() or any(r.isdigit() for r in word))
        ):
            genes.append(gene)
    if cond.has(q, r"markers?|标志|标记") and mentioned and name in q:
        genes = [g for g in genes if g.lower() in q.replace(name, "").lower()]
    genes = genes[:3]
    nt, ns = meta["donors"], meta["samples"]
    linked = []
    for count, key, zhword, enword in [
        (nt, "donor_profiles", "名供者", "donors"),
        (ns, "sample_profiles", "份样本", "samples"),
    ]:
        text = (
            t(f"{count:,} {zhword}", f"{count:,} {enword}")
            if count
            else t(
                "无可关联的供者编号" if key.startswith("donor") else "无可关联的样本编号",
                "no linked " + enword,
            )
        )
        if count and meta[key] != n:
            text += t(f"（关联 {meta[key]:,}/{n:,}）", f" ({meta[key]:,}/{n:,} linked)")
        linked.append(text)
    linked = " · ".join(linked)
    record(subtitle, f"{n:,} / {x['n']:,} · {frac(n, x['n'])} · " + linked)
    if (
        re.search(r"CD[48]\+?\s*T(?:\b|细胞|\s|$)", q, re.I)
        and not any("cd" in key and key in q.lower() for key in names)
        and not (
            k == "subtype"
            and any("CD" + m + " T" in name for m in re.findall(r"CD([48])", q, re.I))
        )
    ):
        related = [
            r
            for r in x["subtype"]
            if any("CD" + m + " T" in r[0] for m in re.findall(r"CD([48])\+?\s*T", q, re.I))
        ]
        for label, value in related:
            record(
                label,
                f"{value:,} / {x['n']:,}",
                mapped_link(i, "subtype", label),
                target=label,
                target_n=value,
            )
        return finish(
            t(
                "本项目按具体亚群统计，未把所有 CD4 或 CD8 T 细胞合成一个检验组。",
                "The project uses individual subtypes. There is no pooled CD4 or CD8 T cell test here.",
            ),
            t("请从图谱亚群选择对应名称。", "Select a named atlas subtype."),
        )
    if cond.has(q, r"调节性T|调节性 T|\bTregs?\b|regulatory T") and not cond.has(
        name, "regulatory|Treg"
    ):
        for label, value in x["subtype"]:
            if cond.has(label, "regulatory|Treg"):
                record(
                    label,
                    f"{value:,}",
                    mapped_link(i, "subtype", label),
                    target=label,
                    target_n=value,
                )
        return finish(
            t(
                "请查看本项目的调节性 T 细胞亚群，全部 T 细胞的结果不适用于该亚群。",
                "Check regulatory T cell subtypes. A result across all T cells does not describe this subgroup.",
            )
        )
    if len(mentioned) > 1:
        return finish(
            t(
                "请在图例中选一个群，再核对该群的统计结果。",
                "Select a single population in the legend to inspect its results.",
            )
        )
    if (
        plan["populations"]
        and not mentioned
        and not MATCH.search(q)
        and not any(p.casefold() in name.casefold() for p in plan["populations"])
    ):
        return finish(
            t(
                "当前层级没有与提问完全匹配的群。",
                "The requested population has no exact match at this level.",
            ),
            t("切换到相应的注释层级后再查。", "Switch to the relevant annotation level."),
        )
    number = cond.has(
        q,
        r"各有|多少|几个|几人|几名|几对|几份|几个|几位|数量|数目|占比|比例|细胞数|样本数|人数|多少组|how many|number of|proportion|percentage|counts?|fraction",
    )
    specific = cond.named_groups(a, i, q) if CLINICAL.search(q) else []
    memberships = cond.by_group(q) or specific or (plan["diseases"] and CLINICAL.search(q))
    if (
        memberships
        and (number or not MODEL.search(q))
        and not cond.has(q, r"模型|几对|多少对|配对|检验|models?|pairs?|paired|tests?")
        and not (genes and MODEL.search(q))
    ):
        return cond.grouping(a, i, k, j, q, base, unit, record, finish, t, n)
    if cond.has(
        q, r"治疗有效|疗效|治疗效果|对治疗有反应|efficacy|treatment effective|treatment work"
    ):
        return finish(
            t(
                "这张图展示细胞的分布，治疗效果需要对应的临床结局。",
                "The map shows population distributions. Assessing treatment efficacy requires clinical outcomes.",
            ),
            t(
                "可以查询同一群治疗前后的供者级表达差异。",
                "Check the donor-level expression change for the same population.",
            ),
        )
    if MODEL.search(q):
        models = cond.fits(a, i, k, j, q, plan)
        if explicit_models:
            models = [m for m in models if m["title"] in explicit_models]
        if k == "local" and selected:
            match = next((ix for ix, (key, _) in enumerate(x["lineage"]) if name == key), None)
            if match is not None:
                record(
                    TITLES["lineage"] + " · " + name,
                    t("查看图谱大类", "Open atlas population"),
                    mapped_link(i, "lineage", name),
                )
            return finish(
                t(
                    "项目分群和图谱分群的成员可能不同。现有供者模型按图谱注释建立，不能直接用于这组项目分群。",
                    "Donor models use atlas annotations. The project group may contain different profiles, so the model cannot be attributed to this selection.",
                )
            )
        lines = []
        for fit in models:
            for gene in genes or [""]:
                out = a.model_rows(fit["dx"], fit["site"], gene).get(fit["key"]) if gene else fit
                if not out:
                    continue
                target = "/study?" + urlencode(
                    dict(id=i, tab="genes", model=fit["key"], **(dict(gene=gene) if gene else {}))
                )
                tag = fit["title"]
                sample = (
                    t(f"{fit['n_donors']} 对", f"{fit['n_donors']} pairs")
                    if fit["paired"]
                    else t(
                        f"{fit['n_case']} 与 {fit['n_ref']} 名供者",
                        f"{fit['n_case']} vs {fit['n_ref']} donors",
                    )
                )
                vals = dict(
                    model=fit["key"],
                    model_profiles=fit["profiles"],
                    model_n1=fit["n_case"],
                    model_n2=fit["n_ref"],
                    paired=fit["paired"],
                    gene=gene,
                    model_population=fit["cluster"],
                    case=fit["case"],
                    reference=fit["ref"],
                    tissue=fit["tissue"],
                    modality=fit["mode"],
                )
                text = f"{sample} · {fit['profiles']:,} " + t("条表达谱", "profiles")
                if gene:
                    effect = out["effect"]
                    vals.update(
                        effect=effect,
                        ci_lower=out["lo"],
                        ci_upper=out["hi"],
                        p=out["p"],
                        bh_q=out["q"],
                    )
                    passed = out["q"] is not None and out["q"] < 0.05
                    text += f" · {gene} log₂ FC {effect:+.3g} (95% CI {out['lo']:.3g}, {out['hi']:.3g}) · P {probability(out['p'])} · BH q {probability(out['q'])}"
                    lines.append(
                        dict(
                            tag=tag,
                            gene=gene,
                            sample=sample,
                            case=fit["case"],
                            ref=fit["ref"],
                            tissue=fit["tissue"],
                            effect=effect,
                            q=out["q"],
                        )
                    )
                else:
                    lines.append(dict(tag=tag, sample=sample))
                record(fit["label"] + " · " + tag, text, target, **vals)
        if not models and len(cond.visits(q)) == 2:
            return finish(
                t(
                    "当前人群没有这两个访视之间的直接供者比较。分别与基线比较不能回答两次随访是否有差异。",
                    "No direct donor comparison between these visits is available. Separate baseline comparisons cannot establish a difference between visits.",
                )
            )
        if not lines:
            return finish(
                t(
                    "当前人群和条件下没有匹配的供者级检验。",
                    "No matching donor test is available for this population and selection.",
                )
            )
        return finish(
            model_summary(lines, genes, t),
            t(
                f"共 {len(lines)} 项，完整结果见下载表。",
                f"All {len(lines)} results are in the download.",
            )
            if len(lines) > 4
            else t("不同模型可能使用同一批供者。", "Models may share donors.")
            if len(models) > 1
            else "",
        )
    if BREAK.search(q):
        return cond.grouping(a, i, k, j, q, base, unit, record, finish, t, n)
    if CLINICAL.search(q):
        return finish(summary + " " + linked + t("。", "."))
    if POINTS.search(q) or re.search("为什么.*个点", q):
        default = meta["preview"]
        if not default:
            return finish(
                summary
                + t(
                    "默认预览未抽到该群，选中时已补入该群的全部真实坐标。",
                    " The preview missed this population. Selecting it adds all its coordinates.",
                )
            )
        return finish(
            summary
            + t(
                f"当前图中该范围绘出 {default:,} 个点，比例按完整项目计算。",
                f" The current map draws {default:,} points in this selection. Percentages use all project profiles.",
            )
        )
    if not selected:
        top = sorted(enumerate(x[k]), key=lambda item: -item[1][1])[:4]
        for ix, (label, count) in top:
            record(
                label,
                f"{count:,} · {frac(count, n)}",
                mapped_link(i, k, label),
                target=label,
                target_n=count,
            )
        lead = (
            summary
            + t(" 数量最多的是 ", " The largest group is ")
            + top[0][1][0]
            + f" ({top[0][1][1]:,})."
        )
        if genes or MARKER.search(q):
            lead = t(
                "请选择一个细胞群后查询该群的标记。", "Select a population to check its markers."
            )
        return finish(lead)
    if number and not (
        MATCH.search(q)
        or genes
        or MARKER.search(q)
        or RULES.search(q)
        or cond.has(q, r"多少个?亚群|how many subtypes")
    ):
        return finish(summary)
    if MATCH.search(q) or RULES.search(q) or SUB.search(q) and not (genes or MARKER.search(q)):
        rows = a.related(i, k, j)["rows"]
        target_level = "lineage" if k != "lineage" else "local"
        if SUB.search(q) and k != "subtype" and not re.search("同名|same name", q, re.I):
            target_level = "subtype"
        if k == "subtype" and re.search("项目|project", q, re.I):
            target_level = "local"
        matches = [r for r in rows if r["target_level"] == target_level]
        explicit = [p for p in plan["populations"] if p != name]
        if len(explicit) == 1 and any(key == explicit[0] for key, _ in x[target_level]):
            other = next((r for r in matches if r["target"] == explicit[0]), None)
            if other:
                record(
                    levels[target_level] + " · " + other["target"],
                    f"{other['shared']:,} / {n:,}",
                    other["url"],
                    **{key: val for key, val in other.items() if key != "url"},
                )
            value = other["shared"] if other else 0
            return finish(
                t(
                    f"{base} 中有 {value:,} 条在{levels[target_level]}中归入 {explicit[0]}。",
                    f"{value:,} profiles in {base} correspond to {explicit[0]} in {levels[target_level]}.",
                )
            )
        matches.sort(key=lambda r: r["target"] != name)
        best = matches[0]
        shared = best["shared"]
        total = best["target_total"]
        for other in matches:
            record(
                levels[target_level] + " · " + other["target"],
                f"{other['shared']:,} / {n:,} · {frac(other['shared'], n)}",
                other["url"],
                **{key: val for key, val in other.items() if key != "url"},
            )
        if target_level == "subtype":
            lead = t(
                f"{base} 对应 {len(matches)} 个图谱亚群。",
                f"{base} spans {len(matches)} atlas subtypes. ",
            ) + ", ".join(f"{r['target']} ({r['shared']:,})" for r in matches[:3])
        elif best["target"] == name:
            lead = t(
                f"{name} 在{levels[k]}中有 {n:,} 条，在{levels[target_level]}中有 {total:,} 条，重合 {shared:,} 条。仅按{levels[k]}归入 {best['selected_only']:,} 条，仅按{levels[target_level]}归入 {best['target_only']:,} 条。",
                f"The {name} label covers {n:,} profiles in {TITLES[k]} and {total:,} in {TITLES[target_level]}. Both include {shared:,}. {best['selected_only']:,} are unique to {TITLES[k]} and {best['target_only']:,} to {TITLES[target_level]}. ",
            )
            if re.search("去[了哪]|归到|归入|where|多出", q, re.I) and len(matches) > 1:
                lead += t("其中其他归属包括 ", "Other assignments include ") + ", ".join(
                    f"{r['target']} ({r['shared']:,})" for r in matches[1:4]
                )
        else:
            lead = t(
                f"{name} 中 {shared:,}/{n:,} 条在{levels[target_level]}归为 {best['target']}。",
                f"{shared:,} of {n:,} profiles in {name} map to {best['target']} in {levels[target_level]}.",
            )
        if target_level != "subtype" and "local" in (target_level, k):
            lead += t(
                "项目按 Leiden 簇的优势大类合并，图谱按单条表达谱归类。",
                " Project labels group Leiden clusters by dominant type. Atlas labels apply to individual profiles.",
            )
        if RULES.search(q):
            lead += t(
                "这里衡量的是两套标签的一致性，无法据此计算准确率。",
                " Agreement alone cannot establish accuracy.",
            )
        return finish(lead)
    if genes and (
        cond.has(q, "其他中性粒细胞|other neutrophils")
        or cond.has(q, r"(与|和|跟).*细胞.*相比")
        and not cond.has(q, "其余细胞|所有其他细胞")
    ):
        return finish(
            t(
                "现有标记检验的参照是该项目同层级的其余已测表达谱，未限定到所问的另一组。",
                "Markers compare this population with all remaining measured profiles at this level. The requested narrower reference was not tested.",
            )
        )
    rows, small = a.marker_rows(i, k, j, tuple(genes))
    prefix = "/study?" + urlencode(
        dict(
            id=i,
            tab="markers",
            group=k,
            index=j,
            sort="score",
            direction="all" if genes else "up",
            **(dict(gene=",".join(genes)) if genes else dict(q="0.05")),
        )
    )
    for row in rows:
        text = f"{frac(row['pct'], 100)} vs {frac(row['pct_rest'], 100)} · Δ {row['delta']:+.3g} · BH q {marker_p(row, 'q')}"
        record(
            row["gene"],
            text,
            prefix,
            gene=row["gene"],
            marker_n=row["n"],
            rest_n=row["n_rest"],
            detected_pct=row["pct"],
            rest_pct=row["pct_rest"],
            delta=row["delta"],
            p=marker_p(row, "p"),
            bh_q=marker_p(row, "q"),
            neg_log10_q=row.get("log10q"),
        )
    if genes:
        findings = []
        for g in genes:
            r = next((d for d in rows if d["gene"] == g), None)
            if not r:
                findings.append(
                    t(
                        f"本次没有 {g} 的可用标记检验，无法据此判断是否表达。",
                        f"No eligible marker result for {g}. This does not imply absence of expression.",
                    )
                )
            else:
                findings.append(
                    t(
                        f"{g} 在 {name} 中的检出率为 {frac(r['pct'], 100)}，其余已测细胞为 {frac(r['pct_rest'], 100)}。",
                        f"{g} was detected in {frac(r['pct'], 100)} of measured {name} profiles and {frac(r['pct_rest'], 100)} of other measured profiles. ",
                    )
                )
        return finish("".join(findings))
    if rows:
        names = ", ".join(r["gene"] for r in rows)
        lead = summary + t(
            f" 与本项目同层级的其余细胞相比，排名靠前的标记有 {names}。",
            f" Leading markers relative to other study profiles at this level include {names}.",
        )
    elif small:
        lead = summary + t(
            " 群内或其余已测表达谱不足 5 条，未作标记检验。",
            " Fewer than five measured profiles on one side precluded marker testing.",
        )
    else:
        lead = summary + t(
            " 在该条件下没有通过校正的正向标记。",
            " No positively enriched markers passed correction.",
        )
    return finish(lead)


def install(sc, markers, agent, svc):
    atlas = Atlas(sc, markers, agent, svc)
    original = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "map":
            result = answer(atlas, question, chart, history)
            if result:
                return result
            chart = None
        return original(question, online, emit, history, chart)

    agent.run = run
    return atlas
