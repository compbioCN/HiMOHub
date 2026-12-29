"""Fallbacks use named observations only. No generated measurements or certificates."""


def limitation(p, cards):
    zh = p["zh"]
    kinds = {c["kind"] for c in cards}
    if "Spatial RNA" in kinds:
        return (
            "抗体信号界定细胞区室，比较的指标是 RNA 分布。"
            if zh
            else "Antibody signals define the compartments. The endpoint is RNA distribution."
        )
    if "Methylation" in kinds:
        return (
            "各组学分别取自公开研究，不能据此推断同一供者内甲基化与转录的关系。"
            if zh
            else "Separate methylation and RNA cohorts cannot establish within-donor coupling."
        )
    if "Atlas" in kinds:
        return (
            "表达排名基于项目内所有测得的表达谱，不能据此判断病例与对照的差异。供者模型按研究设计和供者数选例。"
            if zh
            else "Expression ranks pool measured profiles within studies. Disease contrasts require donor models. Examples are selected by study design and donor count."
        )
    if "Program" in kinds:
        return (
            "程序的汇总效应涵盖多个疾病，不能直接外推到单一疾病。"
            if zh
            else "The pooled effect covers multiple diseases and does not establish an effect in a specific disease."
        )
    if "Microarray" in kinds:
        return (
            "无唯一映射的探针不纳入基因汇总。"
            if zh
            else "Only unambiguous assignments contribute to gene summaries."
        )
    if "Markers" in kinds:
        return "标志基因在项目内部排序。" if zh else "Markers are ranked within each project."
    if "Study" in kinds:
        return (
            "项目收录范围和组间效应需要分别核对。"
            if zh
            else "Study coverage alone cannot establish a group difference."
        )
    return ""


def proposal(p, cards):
    for k in ("Spatial RNA", "Methylation", "Atlas", "Program", "Markers"):
        card = next((r for r in cards if r["kind"] == k), None)
        if card:
            break
    if not card:
        return None
    zh = p["zh"]
    test = card["title"].split(" · ")[0]
    if k == "Atlas":
        cells = card["populations"][0]["population"]
        if zh:
            idea = f"{cells} 的相对丰度能否解释不同研究中 {test} 总体表达的差异？"
        else:
            idea = f"Does the abundance of {cells} explain between-study variation in overall {test} expression?"
        plan = (
            f"在有供者标识的同组织队列中，按供者汇总 {test} 表达，比较加入该细胞群比例前后的组间效应。"
            if zh
            else f"Within matched tissues, aggregate {test} by donor and compare group effects before and after adjusting for this cell fraction."
        )
    elif k == "Spatial RNA":
        idea = (
            "不同组织的区室构成是否解释观察到的转录本定位差异？"
            if zh
            else "Can variation in compartment abundance explain transcript localization across tissues?"
        )
        plan = (
            "在独立公开切片中沿用相同区室定义，按供者比较校正区室细胞数前后的定位差异。"
            if zh
            else "Use identical gates in public sections and compare compartment enrichment by donor before and after adjustment for compartment size."
        )
    elif k == "Methylation":
        idea = (
            f"{test} 程序成员基因的启动子甲基化的组间差异是否随组织变化？"
            if zh
            else f"Does the promoter methylation contrast for genes in {test} vary by tissue?"
        )
        plan = (
            "限定相同探针与测量尺度，按研究拟合疾病与组织的交互项，校正细胞比例并控制多重检验。"
            if zh
            else "Match probes and scales, fit a disease-by-tissue interaction per study, adjust for cell fractions and control multiplicity."
        )
    elif k == "Markers":
        cells = card["title"].split(" · ")[-1]
        idea = (
            f"这些标志基因在独立研究中能否区分 {cells} 与其他细胞群？"
            if zh
            else f"Do these markers distinguish {cells} from other populations in another study?"
        )
        plan = (
            "固定标志基因列表，在同组织的公开队列中按供者比较各细胞群表达。"
            if zh
            else "Fix the marker set and compare expression between populations within donors in a public cohort from the same tissue."
        )
    else:
        idea = (
            f"{test} 的信号在调整细胞构成后是否仍能区分同组织病例与对照？"
            if zh
            else f"Does the {test} signal differ between cases and controls after accounting for cellular composition?"
        )
        plan = (
            "预先固定基因集，在有独立供者标识的公开队列中做同组织比较，校正细胞比例和多重检验。"
            if zh
            else "Prespecify the gene set, compare donors in the same tissue and adjust for cell fractions and multiple tests."
        )
    validation = (
        "留出一组供者不重叠的公开队列，检查效应方向和置信区间。若方向稳定反转，则不支持原假说。"
        if zh
        else "Reserve a public cohort with non-overlapping donors. Check confidence intervals and treat a reproducible reversal as evidence against the hypothesis."
    )
    return dict(
        hypothesis=idea, test=plan, validation=validation, ids=[card["id"]], origin="template"
    )
