"""Short, source-grounded answers. Preserve tab-local context and opt-in literature searches."""

from pathlib import Path
from collections import defaultdict, Counter
import json, re, time
from datetime import datetime, timezone
from research66 import Research as Base, frame, blocked, window, JOBS, search, LOG, proposal
from evidence65 import item, fmt
import questions68 as focused
from evidence68 import Evidence68, resolve

BULK = json.loads(Path(__file__).with_name("recurrence.json").read_text())
ZH = {
    "MonoMac": "单核细胞和巨噬细胞",
    "Epithelial": "上皮细胞",
    "T": "T 细胞",
    "B": "B 细胞",
    "Plasma": "浆细胞",
    "Endothelial": "内皮细胞",
    "Stromal": "基质细胞",
    "Rheumatoid Arthritis": "类风湿关节炎",
    "mucosa of sigmoid colon": "乙状结肠黏膜",
    "Intestine_unspecified": "肠道（部位未细分）",
    "All profiles": "全部表达谱",
    "Bronchus": "支气管",
    "PBMC": "外周血单个核细胞",
    "Epithelial stress response": "上皮应激应答",
    "Cytotoxic lymphocyte activity": "细胞毒性淋巴细胞活性",
    "Cellular stress response": "细胞应激应答",
    "Immediate early inflammatory response": "即刻早期炎症应答",
    "normal": "正常对照",
    "ulcerative colitis": "溃疡性结肠炎",
    "Mixed colon": "混合诊断结肠样本",
    "ileum": "回肠",
    "synovium": "滑膜",
    "gingiva": "牙龈",
    "lung": "肺",
    "rectum": "直肠",
    "gut": "肠道",
    "Rheumatoid arthritis": "类风湿关节炎",
    "Systemic lupus erythematosus": "系统性红斑狼疮",
    "Monocytes / macrophages": "单核细胞和巨噬细胞",
    "Neutrophils": "中性粒细胞",
    "T cells": "T 细胞",
    "B cells": "B 细胞",
    "Plasma cells / plasmablasts": "浆细胞和浆母细胞",
    "Epithelial cells": "上皮细胞",
    "Fibroblasts": "成纤维细胞",
    "Endothelial cells": "内皮细胞",
    "Dendritic cells": "树突状细胞",
    "Natural killer cells": "自然杀伤细胞",
    "Mast cells": "肥大细胞",
    "blood": "血液",
    "skin": "皮肤",
    "colon": "结肠",
    "colon mucosa": "结肠黏膜",
    "peripheral blood": "外周血",
    "UC colon": "溃疡性结肠炎结肠组织",
    "Psoriatic skin": "银屑病皮肤",
    "Psoriasis": "银屑病",
    "Healthy controls": "健康对照",
    "Healthy Control": "健康对照",
    "Study controls": "研究对照",
    "Ulcerative colitis": "溃疡性结肠炎",
    "Ulcerative Colitis": "溃疡性结肠炎",
    "Interferon response": "干扰素应答",
    "S100 inflammatory response": "S100 炎症应答",
    "Vascular inflammatory response": "血管炎症应答",
    "Mitotic cell cycle": "有丝分裂细胞周期",
    "All named profiles": "全部已注释细胞和细胞核",
    "Baseline · Lesional": "基线皮损",
    "Baseline · Non-lesional": "基线非皮损",
}
ZH.update(
    {
        "CST6 and PDLIM3 expression": "CST6 和 PDLIM3 表达程序",
        "IL1R2-associated myeloid response": "IL1R2 相关髓系应答",
        "Lymphatic endothelial identity": "淋巴管内皮细胞特征",
        "Perivascular matrix organization": "血管周围基质组织程序",
        "GPNMB-associated lipid remodeling": "GPNMB 相关脂质重塑",
        "PKHD1L1-associated vascular identity": "PKHD1L1 相关血管细胞特征",
        "Airway_epithelium": "气道上皮",
        "Bladder": "膀胱",
        "Cortex": "皮层",
        "Endometrium": "子宫内膜",
        "Kidney": "肾脏",
        "Liver": "肝脏",
        "Muscle": "肌肉",
        "Nose": "鼻部",
        "Oral_mucosa": "口腔黏膜",
        "Pulp": "牙髓",
        "Salivary": "唾液腺",
        "Sputum": "痰液",
        "Tubulointerstitium": "肾小管间质",
        "White_matter": "白质",
    }
)


def brief(t):
    k = t.split("/")[-1]
    return k[:8] if len(k) == 36 else k


def why(q):
    return bool(
        re.search(
            r"机制|为什么|解释|mechanism|explain|why\b|hypothes|如何验证|研究设计|怎么验证|design a|propose|验证方案",
            q,
            re.I,
        )
    )


def short(q):
    return bool(
        re.search(
            r"精简|简短|一句话|简洁|简要|简略|简明|说重点|shorter|briefly|one sentence|summari[zs]e briefly",
            q,
            re.I,
        )
    )


def has(q, rx):
    return bool(re.search(rx, q, re.I))


def want_genes(q):
    return has(
        q,
        "哪些基因|成员基因|基因集|基因列表|包含|gene list|which genes|genes (?:in|make|are|define|represent)|member genes",
    )


def want_shared(q, p):
    return (
        not (p["programs"] or p["genes"] or p["accessions"] or p["diseases"])
        and has(q, "程序|program|模块")
        and has(q, "跨病|跨疾病|多个疾病|共享|共性|共有|共同|cross.disease|across disease|shared")
    )


def help_topic(q, p):
    if not (p["genes"] or p["diseases"] or p["accessions"] or p["programs"] or p["populations"]):
        if has(
            q, "上传|自己的数据|自己.*矩阵|upload|my (?:own )?(?:data|matrix|cells)|h5ad|seurat"
        ):
            return "upload"
        if has(q, "差异|组间比较|分组比较|differential|compare groups"):
            return "compare"
        if has(q, "空间|spatial"):
            return "spatial"
        if has(
            q,
            "有哪些数据|多少数据|数据集.*哪些|what datasets|which datasets|how many data|平台.*功能|你能做什么|what can you",
        ):
            return "overview"
    return ""


class Research(Evidence68, Base):
    def extra(self, q, p):
        zh = p["zh"]
        yield from focused.extra(self, q, p)
        if (
            p["genes"]
            and has(q, "作用|功能|机制|role|function|mechanism")
            and not (p["methyl"] or p["spatial"])
        ):
            from urllib.parse import urlencode

            for g in p["genes"]:
                lst = [k for k, v in self.programs.items() if g in v["genes"]]
                if lst:
                    title = lst[0]
                    yield item(
                        "Program membership",
                        title,
                        g + " · " + ", ".join(lst),
                        "/replication?" + urlencode(dict(tab="catalog", program=title)),
                        gene=g,
                        names=lst,
                    )
        if want_shared(q, p):
            for x in BULK["hits"]:
                title = x["name"]
                from urllib.parse import urlencode

                msg = (
                    f"{x['up_contexts']} 个疾病与组织组合中升高"
                    if zh
                    else f"Higher in {x['up_contexts']} disease–tissue contexts"
                ) + f" · BH q = {fmt(x['q'])}"
                yield item(
                    "Bulk recurrence",
                    title,
                    msg,
                    "/replication?" + urlencode(dict(tab="catalog", program=title)),
                    bulk=x,
                )
        kind = help_topic(q, p)
        if kind == "spatial":
            n = sum(r["assay"] == "Spatial RNA" for r in self.cat["rows"])
            yield item(
                "Navigation",
                "Spatial RNA",
                f"目录中有 {n} 条空间转录组记录。"
                if zh
                else f"The catalogue lists {n} spatial RNA records.",
                "/spatial",
            )
            yield item(
                "Navigation",
                "Spatial protein",
                "按研究查看蛋白定位及细胞邻域。"
                if zh
                else "Explore protein localization and cellular neighborhoods by study.",
                "/spatial-protein",
            )
        elif kind in ("compare", "upload"):
            choices = (
                [
                    (
                        "Compare groups",
                        "在表达矩阵中选择病例和对照，检查分组人数。",
                        "Choose case and reference groups in the expression matrix and check group sizes.",
                        "/datasets",
                    ),
                    (
                        "Compare expression",
                        "单细胞项目按细胞类型和供者比较表达。",
                        "Compare single-cell expression by population and donor.",
                        "/datasets?access=sc",
                    ),
                ]
                if kind == "compare"
                else [
                    (
                        "Matrix analysis",
                        "在浏览器中分析 CSV 或 TSV 表达矩阵。",
                        "Analyze CSV or TSV matrices in your browser.",
                        "/workspace",
                    ),
                    (
                        "Single-cell mapping",
                        "提交去标识化矩阵，在服务器上进行参考映射。",
                        "Send a de-identified matrix to the server for mapping.",
                        "/mapping",
                    ),
                ]
            )
            for title, cn, en, url in choices:
                yield item("Navigation", title, cn if zh else en, url)
        if (
            not (p["accessions"] or p["genes"] or p["populations"] or p["methyl"] or p["spatial"])
            and set(p["diseases"]) in (set(), {"CD", "UC"})
            and has(q, "肠|gut|bowel|IBD|MSCCR")
            and has(q, "血|blood")
            and not has(q, "AUROC|缓解|remission|S100")
        ):
            for axis in ["IFN response"]:
                t = self.old.science.runplan([dict(tool="blood", axis=axis)])[1][0]
                yield item(
                    "Blood and gut",
                    "MSCCR · " + axis,
                    f"n = {t['people']}, Spearman ρ = {t['rho']:.3f}, BH q = {fmt(t['q'])}",
                    "/validation28",
                    result=t,
                    table=self.old.science.sources["blood"],
                )

    def result(self, question, p, info, records):
        zh = p["zh"]

        def t(c, e):
            return c if zh else e

        def local(v):
            return ZH.get(v, ZH.get(v.lower(), v)) if zh else v

        def join(values):
            return t("、", ", ").join(dict.fromkeys(values))

        def match(pattern):
            return has(question, pattern)

        kinds = defaultdict(list)
        for r in records:
            kinds[r["kind"]].append(r)

        def fact(r, msg=None, title=None, url=None):
            return dict(
                id=r["id"], label=title or r["title"], text=msg or r["finding"], url=url or r["url"]
            )

        def reply(answer, items=(), suggest="", follow="", more=()):
            items = list(items)
            return dict(
                mode="records" if items else "no_match",
                answer=answer,
                ids=[x["id"] for x in items],
                evidence=items[:4] if not short(question) else [],
                next="" if short(question) else suggest,
                follow="" if short(question) else follow,
                more=list(more),
            )

        def end(parts):
            return t("。", ". ").join(parts) + t("。", ".")

        atlas = kinds["Atlas"]
        models = kinds["Donor model"]
        cats = kinds["Catalogue"]
        studies = kinds["Study"]
        prog = kinds["Program"]
        markers = kinds["Markers"]
        arrays = kinds["Microarray"]
        gene = join(p["genes"])
        specific = p["populations"] or getattr(p, "subtypes", ())
        loc = join(self.dx[k]["disease" if zh else "label"] for k in p["diseases"] if k in self.dx)
        action = help_topic(question, p)
        nav = kinds["Navigation"]
        if action == "compare":
            return reply(
                t(
                    "先选数据集，再按研究设计选择两组。单细胞项目进入 Differential analysis，其他表达矩阵进入 Compare groups。",
                    "Open a dataset and choose two groups. Use Differential analysis for single-cell studies or Compare groups for expression matrices.",
                ),
                map(fact, nav),
                t(
                    "优先选择有供者编号的比较，结合效应量、置信区间和 BH q 判断差异。",
                    "Use donor-level comparisons when available. Check the effect size, confidence interval and BH q together.",
                ),
            )
        if action == "upload":
            return reply(
                t(
                    "表达矩阵可以做组间比较和程序评分，单细胞数据可以映射到参考图谱。",
                    "Compare groups or score programs in expression matrices, or map individual cells to the atlas.",
                ),
                map(fact, nav),
                t(
                    "先下载对应组学的示例矩阵，核对行名和样本编号。",
                    "Download the example for your assay to check feature names and sample IDs.",
                ),
            )
        if action == "spatial" and nav:
            return reply(
                nav[0]["finding"]
                + t(
                    "空间蛋白模块还可以查看蛋白定位和细胞邻域。",
                    " The spatial protein explorer also shows protein localization and cell neighborhoods.",
                ),
                [
                    fact(nav[0], t("按研究查看组织切片。", "Browse tissue sections by study.")),
                    fact(nav[1]),
                ],
                follow=t(
                    "银屑病和溃疡性结肠炎中 S100A8/A9 的空间定位有何不同？",
                    "How does S100A8/A9 spatial localization differ in psoriasis and ulcerative colitis?",
                ),
            )
        bulk = kinds["Bulk recurrence"]
        if bulk:
            n = len(bulk)
            total = BULK["tested"]
            names = join(local(r["title"]) for r in bulk[:4])
            return reply(
                t(
                    f"在 {total} 个可检验的转录程序中，{n} 个在多个疾病与组织组合中反复升高，包括{names}。",
                    f"{n} of {total} programs tested in bulk tissue showed recurrent increases across disease–tissue contexts, including {names.lower()}.",
                ),
                map(fact, bulk[:3]),
                t(
                    "按细胞谱系比较这些程序，区分细胞比例变化与同类细胞内的应答。",
                    "Compare each program within lineages to separate changes in composition from changes in cell state.",
                ),
                t(
                    "干扰素应答程序包含哪些基因？",
                    "Which genes define the interferon response program?",
                ),
                [r["title"] for r in bulk],
            )
        if kinds["Blood and gut"]:
            r = kinds["Blood and gut"][0]
            x = r["result"]
            if x["rho"] > 0 and x["q"] < 0.05:
                return reply(
                    t(
                        "在 MSCCR 炎症性肠病队列中，血液和肠道的干扰素应答呈弱正相关。血液信号只能反映部分肠道差异。",
                        "Blood and gut interferon responses were weakly positively correlated in MSCCR participants with inflammatory bowel disease. Blood captured only part of the variation in gut responses.",
                    ),
                    [fact(r)],
                    t(
                        "按病种和取材部位分层，再与局部组织学评分比较。",
                        "Stratify by diagnosis and tissue site, then compare with local histology scores.",
                    ),
                )
        special = focused.specific(question, p, kinds, reply, fact, local, t, join, loc)
        if special:
            return special
        if (
            not p["diseases"]
            and not p["genes"]
            and not p["accessions"]
            and match("你好|^hello|^hi[ !,.?]*$|^嗨")
        ):
            return reply(
                t(
                    "可以查询炎症疾病、基因和细胞群，也可以比较队列或设计验证分析。",
                    "Explore diseases, genes and cell populations, compare studies or plan a validation analysis.",
                ),
                follow=t(
                    "哪些炎症程序在多种疾病中共同升高？",
                    "Which programs are shared across diseases?",
                ),
            )
        if arrays and (p["probes"] or not p["genes"] or match("探针|probe")):
            if p["accessions"] and match("哪些分析|能做什么|can I analy|what analy"):
                return reply(
                    t(
                        "这个芯片项目可按基因查看表达、比较分组，也可查看探针映射和相关性。",
                        "Explore gene expression, group comparisons, probe mapping and correlations in this microarray study.",
                    ),
                    map(fact, arrays),
                )
            rows = []
            for r in arrays:
                for probe, symbol in r.get("mappings", {}).items():
                    rows.append(
                        probe + t(" 对应 ", " maps to ") + symbol
                        if symbol
                        else probe + t(" 暂无唯一基因匹配", " has no unique match")
                    )
            return reply(
                end(rows) if rows else arrays[0]["finding"],
                map(fact, arrays),
                t(
                    "在表达页用基因符号查询，并核对原始探针。",
                    "Search the expression view by gene symbol and check the source probe.",
                ),
            )
        if kinds["Spatial RNA"]:
            rows = kinds["Spatial RNA"]
            by = defaultdict(list)
            facts = []
            for r in rows:
                x = r["comparison"]
                g = x["test"].replace("pair", "S100A8/A9")
                target = "PanCK-high" if x["odds_ratio"] > 1 else "CD45-high"
                by[
                    local(x["tissue"]), target if x["q"] is not None and x["q"] < 0.05 else ""
                ].append(g)
                facts.append(
                    fact(
                        r,
                        f"{g} · OR {x['odds_ratio']:.3g} · n = {x['n']} · BH q = {fmt(x['q'])}",
                        x["project"],
                        r["url"] + "&project=" + x["project"],
                    )
                )
            parts = []
            for (tissue, target), genes in by.items():
                g = join(genes)
                if target:
                    parts.append(
                        t(
                            f"{tissue}中的 {g} 转录本偏向 {target} 区室",
                            f"{g} transcripts favored the {target} compartment in {tissue}",
                        )
                    )
                else:
                    parts.append(
                        t(
                            f"{tissue}的 {g} 区室差异未通过多重检验校正",
                            f"{g} compartment enrichment did not pass correction in {tissue}",
                        )
                    )
            merged = {}
            for entry in facts:
                k = entry["label"]
                if k in merged:
                    merged[k]["text"] += " / " + entry["text"]
                else:
                    merged[k] = entry
            if len(by) > 1 and len({tuple(g) for g in by.values()}) == 1 and all(k[1] for k in by):
                genes = join(next(iter(by.values())))
                parts = [
                    t(f"在{tissue}中偏向 {target} 区室", f"{target} in {tissue}")
                    for tissue, target in by
                ]
                msg = t(
                    f"与同一程序的其他转录本相比，{genes} 转录本" + "，".join(parts) + "。",
                    f"Relative to other S100 program transcripts, {genes} transcripts favored "
                    + " and ".join(parts)
                    + ".",
                )
            else:
                msg = (
                    t(
                        "与同一程序的其他转录本相比，",
                        "Relative to other S100 program transcripts, ",
                    )
                    + t("，而", ", whereas ").join(parts)
                    + t("。", ".")
                )
            return reply(
                msg,
                merged.values(),
                t(
                    "查看切片中 PanCK 和 CD45 的分布，再按供者核对定位差异。",
                    "Inspect PanCK and CD45 on the tissue sections and check compartment differences by donor.",
                ),
            )
        if kinds["Methylation"]:
            rows = kinds["Methylation"]
            tested = [r for r in rows if r["contrast"]["q"] is not None]
            hits = [r for r in tested if r["contrast"]["q"] < 0.05]
            ordered = hits + [r for r in rows if r not in hits]
            name = local(ordered[0]["title"].split(" · ")[0])
            desc = t(
                f"{loc}的 {len(tested)} 项{name}程序启动子甲基化比较中，{len(hits)} 项通过多重检验校正。",
                f"{len(hits)} of {len(tested)} promoter methylation contrasts for {name}"
                + (f" in {loc}" if loc else "")
                + " passed BH correction.",
            )
            if hits:
                x = hits[0]["contrast"]
                tissue = local(x["tissue"])
                up = x["effect"] > 0
                desc += t(
                    f"{x['gse']} 的{tissue}中，{x['case']} 组较 {x['reference']} 组"
                    + ("升高。" if up else "降低。"),
                    f" In {x['gse']} ({tissue}), methylation was "
                    + ("higher" if up else "lower")
                    + f" in {x['case']} than in {x['reference']}.",
                )
            return reply(
                desc,
                [fact(r, title=r["contrast"]["gse"], url=r["contrast"]["url"]) for r in ordered],
                t(
                    "优先核对同一组织的探针覆盖、细胞组成和效应方向。",
                    "Check probe coverage, cell composition and effect directions within each tissue.",
                ),
            )
        if markers and p["marker"]:
            r = markers[0]
            cell = local(r["title"].split(" · ")[-1])
            top = Counter(
                g
                for x in markers
                if x["title"].split(" · ")[-1] == r["title"].split(" · ")[-1]
                for g in x["markers"]
            )
            names = join(g for g, n in top.most_common(5))
            excludes = any(x.get("omit_ribo") for x in markers)
            prefix = (
                t("略去核糖体和线粒体基因后，", "Excluding ribosomal and mitochondrial genes, ")
                if excludes
                else ""
            )
            return reply(
                prefix
                + t(
                    f"{cell}的高分标记包括 {names}。",
                    f"top markers for {cell} include {names}."
                    if prefix
                    else f"Top markers for {cell} include {names}.",
                ),
                [fact(x, join(x["markers"][:5])) for x in markers],
                t(
                    "结合检出率和其他细胞群的表达量判断标记的特异性。",
                    "Check detection rates and expression in other populations for specificity.",
                ),
            )
        cellq = info.get("intent") == "cells" or match(
            "细胞来源|什么细胞|哪些细胞|哪个细胞|哪些亚群|主要.*细胞|which (?:cells?|population)|cell source|cell type|cellular source|where.*express"
        )
        if (
            prog
            and not p["diseases"]
            and (cellq or match("哪些细胞群|哪些谱系|参与.*应答|which lineage"))
            and not p["genes"]
        ):
            name = prog[0]["title"]
            rows = [
                r
                for r in self.programs[name]["rna"]
                if r["cluster"] != "Total"
                and r.get("q") is not None
                and r["q"] < 0.05
                and r["mean"] > 0
            ]
            if rows:
                cells = join(local(r["cluster"]) for r in rows)
                return reply(
                    t(
                        f"跨疾病汇总中，{local(name)}程序在 {cells} 中的活性较对照升高。",
                        f"Pooled {name.lower()} activity was higher in cases for {cells}.",
                    ),
                    [
                        fact(
                            prog[0],
                            f"{r['sources']} sources · Δ {r['mean']:+.3f} · BH q = {fmt(r['q'])}",
                            r["cluster"],
                        )
                        for r in rows
                    ],
                )
        if (
            len(prog) > 1
            and not p["genes"]
            and not want_genes(question)
            and not p["methyl"]
            and not p["spatial"]
        ):
            hits = [
                local(r["title"])
                for r in prog
                if r.get("pooled")
                and r["pooled"].get("q") is not None
                and r["pooled"]["q"] < 0.05
                and r["pooled"]["mean"] > 0
            ]
            if hits:
                return reply(
                    t(
                        "跨疾病汇总中，病例组表达升高的程序包括" + join(hits) + "。",
                        "Pooled activity was higher in cases for " + join(hits) + ".",
                    ),
                    map(fact, prog),
                )
        if prog and (
            want_genes(question)
            or not p["genes"]
            and not p["populations"]
            and not (p["methyl"] or p["spatial"])
        ):
            r = prog[0]
            g = r.get("genes", [])
            a = r.get("pooled")
            name = local(r["title"])
            reps = sorted(
                g,
                key=lambda k: 0
                if k.upper().startswith(("S100", "IFIT", "ISG", "MX1", "STAT", "CXCL", "OAS"))
                else 1,
            )
            if want_genes(question) or not a:
                names = join(reps[:6])
                return reply(
                    t(
                        f"{name}程序包含 {len(g)} 个基因，包括 {names}。",
                        f"The {name.lower()} program contains {len(g)} genes, including {names}.",
                    ),
                    [fact(x) for x in prog],
                    t(
                        "打开基因列表，查看各基因在不同细胞群的表达。",
                        "Open the gene list to compare expression across populations.",
                    ),
                    more=g,
                )
            if a.get("q") is not None and a["q"] < 0.05:
                dr = t("升高", "higher") if a["mean"] > 0 else t("降低", "lower")
                msg = t(
                    f"汇总 {a['sources']} 个来源，病例组的{name}程序活性较对照组{dr}。",
                    f"Across {a['sources']} sources, {name.lower()} activity was {dr} in cases than controls.",
                )
            else:
                msg = t(
                    f"{name}程序的跨疾病汇总差异未通过多重检验校正。",
                    f"The pooled difference in {name.lower()} activity did not pass multiple-testing correction.",
                )
            if loc:
                msg += t(
                    f" 该估计覆盖多种疾病，{loc}的单独效应需分层查看。",
                    f" Check {loc} separately for disease-specific effects.",
                )
            return reply(
                msg,
                [
                    fact(
                        r,
                        f"Δ log₂(CPM + 1) {a['mean']:+.3f} · 95% CI {a['lo']:.3f} – {a['hi']:.3f} · BH q = {fmt(a['q'])}",
                    )
                ],
                t(
                    "分谱系查看髓系、淋巴和上皮细胞的应答。",
                    "Compare the response across myeloid, lymphoid and epithelial cells.",
                ),
                t(f"{name}程序包含哪些基因？", f"Which genes define the {name} program?"),
            )
        if p["spatial"] or p["methyl"]:
            return reply(
                t(
                    "当前筛选下没有匹配的"
                    + ("空间定位" if p["spatial"] else "启动子甲基化")
                    + "比较。可先按组织查找对应项目。",
                    "No matching "
                    + ("spatial localization" if p["spatial"] else "promoter methylation")
                    + " contrast. Look up studies for this tissue first.",
                ),
                [fact(r) for r in cats],
            )
        if models and not (cellq and atlas) and (p.want_donor or not atlas):
            facts = []
            unique_models = {(r["gene"], r["model"]["project"]): r for r in models}
            # Include the contrasts used in the summary, including those outside the first two examples.
            seen = set()
            for r in models:
                g = r["gene"]
                for x in r["stats"]["projects"]:
                    key = (g, x["project"], x["key"])
                    if key in seen:
                        continue
                    seen.add(key)
                    n = (
                        f"{x['n_case']}" + t(" 对", " pairs")
                        if x["paired"]
                        else f"{x['n_case']} vs {x['n_ref']}"
                    )
                    facts.append(
                        fact(
                            unique_models.get((g, x["project"]), r),
                            f"{g} · {local(x['tissue'])} · {local(x['case'])} vs {local(x['ref'])} · n = {n} · log₂FC {x['effect']:+.2f} · BH q = {fmt(x['q'])}",
                            brief(x["project"]),
                            x["url"],
                        )
                    )
            facts.sort(
                key=lambda a: a["label"] not in [brief(r["model"]["project"]) for r in models]
            )
            outcomes = defaultdict(list)
            used = set()
            for r in models:
                g = r["gene"]
                x = r["model"]
                d = r.get("disease", "")
                if (g, d) in used:
                    continue
                used.add((g, d))
                a = r["stats"]
                n = a["sources"]
                pos = a["positive"]
                neg = a["negative"]
                passed = a["q05"]
                if n > 1:
                    direction = t(
                        f"{n} 个来源中有 {pos} 个升高、{neg} 个降低",
                        f"expression was higher in {pos} of {n} sources and lower in {neg}",
                    )
                    if pos == n or neg == n:
                        direction = t(
                            f"在 {n} 个来源中均" + ("升高" if pos else "降低"),
                            f"expression was "
                            + ("higher" if pos else "lower")
                            + f" in all {n} sources",
                        )
                    posq = a.get("positive_q05", 0)
                    negq = a.get("negative_q05", 0)
                    dr = (
                        t("升高", "higher")
                        if posq == passed
                        else t("降低", "lower")
                        if negq == passed
                        else ""
                    )
                    if not passed:
                        direction += t(
                            "，但没有一项通过 BH 校正", ", but none passed BH correction"
                        )
                        if short(question):
                            direction = t(
                                "未检出通过 BH 校正的表达差异", "no contrast passed BH correction"
                            )
                    else:
                        direction += t(
                            f"，其中 {passed} 个通过 BH 校正" + (f"（{dr}）" if dr else ""),
                            f", with {passed} meeting the adjusted threshold"
                            + (f" ({dr})" if dr else ""),
                        )
                else:
                    context = local(x["tissue"]) + (
                        f" · {local(x['label'])}" if x["level"] != "all" else ""
                    )
                    dr = t("较高", "higher") if x["effect"] > 0 else t("较低", "lower")
                    direction = t(
                        f"在{context}中，{local(x['case'])}组表达{dr}（相对{local(x['ref'])}）",
                        f"expression in {context} was {dr} in {x['case']} than in {x['ref']}",
                    )
                    if not passed:
                        direction += t(
                            "，但未通过多重检验校正", ", without meeting the adjusted threshold"
                        )
                outcomes[d if n > 1 else "", direction].append(g)
            parts = [
                t(
                    (d + "中，" if d else "")
                    + join(genes)
                    + (" " if direction.startswith(("在", "未")) else " 的表达比较显示，")
                    + direction,
                    join(genes) + " " + direction + (f" ({d})" if d else ""),
                )
                for (d, direction), genes in outcomes.items()
            ]
            return reply(
                end(parts[:4]),
                facts,
                t(
                    "按细胞类型复查差异，判断结果是否随细胞组成变化。",
                    "Check within each population for changes that persist after accounting for cell composition.",
                ),
                t(
                    f"{loc}中 {gene} 主要在哪些细胞表达？",
                    f"Which cells express {gene}" + (f" in {loc}" if loc else "") + "?",
                ),
            )
        if gene and p.want_donor and not cellq and not models and not p["design"]:
            return reply(
                t(
                    f"当前筛选下没有 {gene} 的匹配供者比较，无法判断表达是否升高。",
                    f"No matching donor comparison establishes a direction for {gene} under these filters.",
                ),
                [fact(r) for r in cats[:2]],
                follow=t(
                    f"{loc}中 {gene} 主要在哪些细胞表达？",
                    f"Which cells express {gene}" + (f" in {loc}" if loc else "") + "?",
                ),
            )
        if atlas:
            groups = defaultdict(list)
            facts = []
            for r in atlas:
                x = r["populations"][0]
                n = r["comparable"]
                best = x["top_projects"]
                top = (
                    join(
                        local(a["population"])
                        for a in r["populations"]
                        if a["top_projects"] == best
                    )
                    if best
                    else local(x["population"])
                )
                name = local(x["population"])
                where = join(filter(None, [r["disease"], local(r["tissue"])]))
                if p["accessions"]:
                    where = join(brief(k) for k in p["accessions"])
                pct = f"{x['median_detection_pct']:.1f}%"
                if best and not specific:
                    desc = (
                        t(
                            f"{top}在 {best}/{n} 个可比项目中居首",
                            f"{top} had the highest mean expression in {best} of {n} comparable studies",
                        )
                        if n > 1
                        else t(f"{top}的平均表达量最高", f"{top} had the highest mean expression")
                    )
                    peers = [
                        a
                        for a in r["populations"][1:]
                        if a["top_projects"] and a["top_projects"] != best
                    ][:2]
                    sub = t(
                        f"{name}在 {x['projects']} 个项目中的检出率中位数为 {pct}",
                        f"{name} · median detection {pct} in {x['projects']} studies",
                    )
                    if peers:
                        sub += t("。其他居首细胞群有 ", " · Other leaders include ") + join(
                            local(a["population"]) + f" ({a['top_projects']}/{n})" for a in peers
                        )
                else:
                    desc = t(
                        f"{name}的检出率中位数为 {pct}（{x['projects']} 个项目）",
                        f"median detection in {name} was {pct} across {x['projects']} studies",
                    )
                    sub = t(
                        f"{x['measured']:,} 条{name}表达谱", f"{x['measured']:,} {name} profiles"
                    )
                groups[where, desc].append(r["gene"])
                facts.append(fact(r, sub))
            parts = []
            for (where, desc), genes in groups.items():
                g = join(genes)
                if zh:
                    prefix = where + "中，" if where else ""
                    parts.append(
                        prefix
                        + (
                            "按 " + g + " 平均表达量排名，" + desc
                            if "居首" in desc
                            else g + " 在" + desc
                        )
                    )
                else:
                    text = desc.replace("mean expression", f"mean {g} expression")
                    if "detection" in desc:
                        text = desc.replace("median detection", "median " + g + " detection")
                    parts.append(
                        text[:1].upper() + text[1:] + (" (" + where + ")" if where else "")
                    )
            if kinds["Program membership"]:
                membership = kinds["Program membership"][0]
                names = join(local(k) for k in membership["names"])
                parts.insert(
                    0,
                    t(
                        f"{membership['gene']} 属于{names}程序",
                        f"{membership['gene']} is a member of the {names} program",
                    ),
                )
                facts.insert(0, fact(membership))
            suggestion = t(
                "按组织和供者分组，检查高表达是否也出现在病例与对照的比较中。",
                "Compare cases with controls by tissue and donor within each population.",
            )
            follow = (
                t(
                    f"{loc}中 {gene} 与对照相比是否上调？",
                    f"Is {gene} elevated" + (f" in {loc}" if loc else "") + " versus controls?",
                )
                if models and loc
                else ""
            )
            return reply(end(parts[:4]), facts, suggestion, follow)
        if p["genes"] or p["probes"] or p["marker"]:
            return reply(
                t(
                    "当前条件下没有匹配的"
                    + ("标记基因" if p["marker"] else "表达记录")
                    + "。可以按项目或细胞类型重新查找。",
                    "No matching "
                    + ("markers" if p["marker"] else "expression records")
                    + ". Try another study or population.",
                ),
                [fact(r) for r in cats],
            )

        def study(r):
            if "profiles" not in r:
                return fact(r)
            text = t(
                "{profiles:,} 条表达谱 · {donors} 个供者 ID · {types} 种细胞类型 · {comparisons} 项供者比较",
                "{profiles:,} profiles · {donors} donor IDs · {types} cell types · {comparisons} donor comparisons",
            ).format(**r)
            if not r["donors"]:
                text = text.replace(" · 0 个供者 ID", "").replace(" · 0 donor IDs", "")
            if not r["comparisons"]:
                text = text.replace(" · 0 项供者比较", "").replace(" · 0 donor comparisons", "")
            c = r.get("primary")
            if c:
                text += f" · {c['case']} vs {c['ref']}"
            return fact(r, text, brief(r["title"].split(" · ")[0]) + " · " + r["tissue"])

        if studies and p["accessions"]:
            a = studies[0]
            k = brief(a["title"].split(" · ")[0])
            if "profiles" in a:
                msg = t(
                    f"{k} 可用于比较细胞组成、标记基因和细胞群内表达。",
                    f"Use {k} to compare cell composition, markers and expression within populations.",
                )
                if a["comparisons"]:
                    msg += t(
                        f"另有 {a['comparisons']} 项供者级表达比较。",
                        f" It also includes {a['comparisons']} donor-level expression comparisons.",
                    )
                if match("多少|几种|how many|count|size"):
                    msg = k + " · " + study(a)["text"]
                return reply(
                    msg,
                    map(study, studies),
                    t(
                        "先查看细胞组成，再对照各细胞群的标记基因。",
                        "Compare cell composition and inspect markers for each population.",
                    )
                    if not a["comparisons"]
                    else t(
                        "先看细胞组成，再进入差异分析选择同一细胞类型。",
                        "Check composition, then select a population under Differential analysis.",
                    ),
                )
            return reply(studies[0]["finding"], map(study, studies))
        if cats:
            rows = [study(r) for r in studies]
            msg = []
            tip = ""
            for r in cats:
                if r["title"] == "HiMOHub" and not p["diseases"]:
                    if match("转录组|transcriptom"):
                        keys = ["sc/snRNA", "Bulk RNA", "Microarray", "Spatial RNA"]
                        msg.append(
                            t("转录组相关检测记录包括 ", "Transcriptomic records include ")
                            + join(f"{k} ({r['assays'].get(k, 0)})" for k in keys)
                            + t("。", ".")
                        )
                    else:
                        msg.append(r["finding"])
                    continue
                n = sum(r["assays"].values())
                name = r["title"]
                sc = r["sc"]
                c = r.get("matching_models", r["models"])
                if sc and n == sc:
                    msg.append(
                        t(
                            f"{name}共有 {sc} 个项目，{c} 个提供符合条件的供者比较。",
                            f"{name} includes {sc} projects, with matching donor contrasts in {c}.",
                        )
                    )
                else:
                    msg.append(
                        t(
                            f"{name}有 {n} 条检测记录"
                            + (
                                f"，含 {sc} 个单细胞或单核项目，其中 {r['models']} 个有供者模型，{c} 个匹配当前比较"
                                if sc
                                else ""
                            )
                            + "。",
                            f"{name} has {n} assay records."
                            + (
                                f" Of {sc} atlas projects, {r['models']} have donor models and {c} match these filters."
                                if sc
                                else ""
                            ),
                        )
                    )
                if c:
                    tip = t(
                        "比较病例与对照时，优先选同一组织、有供者分组的研究。",
                        "For case–control analyses, choose studies with donor groups from the same tissue.",
                    )
            facts = [
                fact(r, " · ".join(f"{k} ({n})" for k, n in Counter(r["assays"]).most_common(5)))
                for r in cats
            ] + rows
            if studies and match("推荐|recommend") and len(cats) == 1:
                best = studies[0]
                k = brief(best["title"].split(" · ")[0])
                msg.insert(0, t(f"可以先看 {k}。", f"Start with {k}. "))
            if (
                studies
                and match("研究思路|课题设计|研究方向|研究方案|research idea")
                and studies[0].get("primary")
            ):
                st = studies[0]
                c = st["primary"]
                k = brief(st["title"].split(" · ")[0])
                msg = [
                    t(
                        f"可以从 {k} 的{local(c['tissue'])}数据入手，比较{local(c['case'])}和{local(c['ref'])}两组的细胞组成，再检验同一细胞群内的干扰素应答是否有差异。",
                        f"Use {k} ({c['tissue']}) to compare cellular composition between {c['case']} and {c['ref']}, then test the interferon response within lineages.",
                    )
                ]
                tip = t(
                    "按供者汇总表达，在另一来源、相同组织的公开队列中检验效应方向。",
                    "Aggregate by donor and check the direction in an independent public cohort from the same tissue.",
                )
            return reply(" ".join(msg), facts, tip)
        if studies:
            return reply(studies[0]["finding"], map(study, studies))
        if kinds["Curated analysis"]:
            r = kinds["Curated analysis"][0]
            return reply(r["finding"], map(fact, kinds["Curated analysis"]))
        return reply(
            t(
                "请给出疾病、基因或项目编号，例如“银屑病中哪些细胞表达 S100A8？”",
                "Name a disease, gene or accession, for example “Which cells express S100A8 in psoriasis?”",
            )
        )

    def run(self, question, online=False, emit=None, history=()):
        start = time.monotonic()
        p, info = resolve(self, question, history)
        zh = p["zh"]
        if help_topic(question, p) == "overview":
            p["overview"] = True
        trace = []
        out = dict(
            version="HiMOAgent 68",
            date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            trace=trace,
            scope=p,
            records=[],
            literature={"status": "off", "items": []},
        )
        if info.get("missing_disease") or info.get("unsupported_disease"):
            msg = (
                "想换成哪种疾病？直接输入病名或缩写即可。"
                if zh
                else "Which disease would you like to look at next?"
            )
            if info.get("unsupported_disease"):
                key = info["unsupported_disease"]
                msg = (
                    f"目录未单列{key}，现有糖尿病分类为 2 型。"
                    if zh
                    else f"{key} has no separate category. The diabetes category covers type 2."
                )
            out["result"] = dict(mode="no_match", answer=msg, ids=[])
            return out
        if blocked(question) or has(
            question,
            r"我.*(?:吃什么药|怎么用药|如何用药|药物剂量)|what (?:drug|medicine).*should i",
        ):
            out["result"] = dict(
                mode="scope",
                answer=(
                    "可以查询公开研究结果。个人用药和诊疗请咨询医生。"
                    if zh
                    else "Use public aggregate research questions only. Do not submit personal identifiers or clinical requests."
                ),
                ids=[],
            )
            return out
        if info.get("missing_turn"):
            out["result"] = dict(
                mode="scope",
                answer=(
                    "当前会话没有这一轮。请查看消息编号，或点击之前回答下方的追问按钮。"
                    if zh
                    else "This turn is outside the current chat. Check its number or use the follow-up button below an earlier answer."
                ),
                ids=[],
            )
            return out
        prior = window(history, info)
        # Returning explicitly to an older topic starts a fresh segment for
        # subsequent replies. Keep the actual selected context in this request.
        if prior and prior[-1]["turn"] < len(history):
            info["reset"] = True
        out["memory"] = dict(info, available=len(history), context_turns=len(prior))
        terms = self.literature_terms(p)
        p["keywords"] = terms
        trace.append(dict(role="Scope", status="ok" if terms else "limited"))
        future = JOBS.submit(search, terms, 5) if online and terms else None
        jobs = [
            ("Catalogue", self.study),
            ("Arrays", self.arrays),
            ("Atlas", self.atlas),
            ("Donor models", self.donors),
            ("Programs", self.programs_for),
            ("Curated", lambda p: self.curated(p, question)),
        ]

        def bundle(fn):
            return list(fn(p))

        missing = [a for a in p["accessions"] if not self.index.get(a)]
        if missing or not (
            p.tissues
            or p.platforms
            or p.recommend
            or p["overview"]
            or p["genes"]
            or p["diseases"]
            or p["accessions"]
            or p["programs"]
            or (p["populations"] and p["marker"])
        ):
            jobs = [] if missing else jobs[-1:]
        if getattr(p, "assays", ()) and not missing and not any(k == "Catalogue" for k, j in jobs):
            jobs.append(("Catalogue", self.study))
        if not missing:
            jobs.append(("Curated comparisons", lambda p: self.extra(question, p)))
        tasks = [(name, JOBS.submit(bundle, fn)) for name, fn in jobs]
        records = out["records"]
        for role, f in tasks:
            try:
                rows = f.result()
            except Exception as err:
                LOG.warning("research tool %s failed (%s)", role, type(err).__name__)
                trace.append(dict(role=role, status="unavailable"))
                continue
            if rows:
                trace.append(dict(role=role, status="ok", count=len(rows)))
            for r in rows:
                r["id"] = "D" + str(len(records) + 1)
                records.append(r)
        result = out["result"] = self.result(question, p, info, records)
        if (
            result.get("mode") == "no_match"
            and not records
            and any(x["status"] == "unavailable" for x in trace)
        ):
            result.update(
                answer="数据查询暂时未完成，请重试。"
                if zh
                else "The data query could not finish. Please retry."
            )
        if missing and not records:
            result.update(
                answer=(
                    "没有查到该项目，请核对项目编号。"
                    if zh
                    else "Study not found. Check the accession."
                )
            )
        if (
            history
            and result.get("follow")
            and info.get("from_turn")
            and any(
                h.get("scope", {}).get("diseases") == p["diseases"]
                and h.get("scope", {}).get("genes") == p["genes"]
                and (
                    has(
                        h["question"] + " " + h.get("answer", ""),
                        "哪些细胞|细胞来源|which cells|平均表达量排名|highest mean",
                    )
                    and p.want_donor
                    or has(
                        h["question"] + " " + h.get("answer", ""),
                        "对照|上调|升高|control|elevated|通过 BH 校正|adjusted threshold",
                    )
                    and not p.want_donor
                )
                for h in history[-4:]
            )
        ):
            result["follow"] = ""
        if emit and records:
            emit(
                dict(
                    phase="database",
                    preview=result["answer"],
                    records=records,
                    scope=p,
                    memory=out["memory"],
                )
            )
        if future:
            out["literature"] = future.result()
            for j, r in enumerate(out["literature"]["items"]):
                r["id"] = "W" + str(j + 1)
            trace.append(
                dict(
                    role="Literature",
                    status=out["literature"]["status"],
                    count=len(out["literature"]["items"]),
                )
            )
        elif online:
            out["literature"]["status"] = "no_terms"
        if emit and records and p["design"]:
            emit(dict(phase="review", literature=out["literature"]))
        out["model"] = self.old.engine29.MODEL
        if records and result["ids"] and not short(question) and (p["design"] or why(question)):
            reviewed = super().assemble(
                question, p, records, out["literature"], trace, prior, info.get("from_turn")
            )
            if p["design"] or has(
                question,
                "如何验证|怎么验证|研究设计|验证方案|设计研究|design|hypothes|propose|how (?:can|would).*test",
            ):
                plan = reviewed.get("design") or proposal(p, records)
                if plan and not re.search(
                    "不显著.{0,8}(?:证伪|推翻)|non.?significan.{0,25}(?:disprov|falsif)",
                    plan["validation"],
                    re.I,
                ):
                    if p["genes"] and has(
                        question,
                        "细胞组成|细胞比例|比例变|cell composition|cell.type proportion|abundance|cell fraction",
                    ):
                        gene = "/".join(p["genes"])
                        target = "、".join(ZH.get(k, k) for k in p["populations"]) or "各细胞群"
                        pop = ", ".join(p["populations"]) or "each population"
                        plan = dict(
                            origin="template",
                            ids=result["ids"],
                            hypothesis=(
                                f"{target}的比例差异可以解释部分 {gene} 总体表达差异。"
                                if zh
                                else f"Differences in the abundance of {pop.lower()} explain part of the overall {gene} contrast."
                            ),
                            test=(
                                f"在同一组织内，以供者为单位比较校正{target}比例前后的组间效应和置信区间，并检查细胞群内表达。"
                                if zh
                                else "Within the same tissue, compare donor-level effects and confidence intervals before and after adjustment for cell fractions. Check within-population expression."
                            ),
                            validation=(
                                "在独立公开队列复核。若校正前后效应基本不变，且同类细胞内仍有表达差异，则组成变化解释有限。"
                                if zh
                                else "Repeat in a separate public cohort. A stable effect after adjustment and a persistent within-population difference argue against composition alone."
                            ),
                        )
                        if has(question, "^如何|^怎么|how (?:can|would)"):
                            result["answer"] = (
                                f"把 {gene} 的总体表达差异拆成两部分检验，一是细胞比例变化，二是同类细胞内的表达变化。"
                                if zh
                                else f"Test two explanations for the overall {gene} difference by examining cell abundance and expression within each population."
                            )
                    result.update(design=plan, next="", follow="")
            elif reviewed.get("mode") == "reviewed" and reviewed.get("ids"):
                result["next"] = reviewed["answer"]
        out["elapsed"] = round(time.monotonic() - start, 2)
        return out
