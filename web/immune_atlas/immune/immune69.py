"""Question-specific summaries built from single-cell atlas rows and donor models.
Install per assistant. User choices and history never mutate the global index.
"""

from collections import Counter, defaultdict
from copy import copy
from contextvars import ContextVar
from statistics import median
from pathlib import Path
import re

from context66 import CELLS, RESET, _ordinal, FOLLOW
from evidence65 import item, fmt, url, version15, COMMON
from evidence68 import _matches_tissue
from research68 import ZH, brief, short, blocked
from bulk69 import ProgramIndex, MEMBERS

# Protein names are converted to human RNA symbols for expression lookups.
# Keep the original question intact for consent checks and UI history.
ALIASES = [
    (r"PD[ -]?L1|CD274", "CD274"),
    (r"PD[ -]?L2", "PDCD1LG2"),
    (r"PD[ -]?1|CD279", "PDCD1"),
    (r"CTLA[ -]4|CD152", "CTLA4"),
    (r"CD25", "IL2RA"),
    (r"CD127", "IL7R"),
    (r"CD20", "MS4A1"),
    (r"CD16A", "FCGR3A"),
    (r"CD11C", "ITGAX"),
    (r"CD11B", "ITGAM"),
    (r"IL[ -]?1[ -]?(?:beta|β)", "IL1B"),
    (r"IL[ -]?1[ -]?(?:alpha|α)", "IL1A"),
    (r"IL[ -]?17[ -]?A", "IL17A"),
    (r"(?:IFN|interferon)[ -]?(?:gamma|γ)", "IFNG"),
    (r"TNF[ -]?(?:alpha|α)", "TNF"),
    (r"IFN[ -]?(?:beta|β)", "IFNB1"),
    (r"IL[ -]?8", "CXCL8"),
    (r"CXCL[ -]10|IP[ -]?10", "CXCL10"),
    (r"LAG[ -]3", "LAG3"),
    (r"TIM[ -]?3", "HAVCR2"),
    (r"GM[ -]?CSF", "CSF2"),
]
ALIASES = [
    (re.compile(r"(?<![a-zA-Z0-9])(?:" + pat + r")(?![a-zA-Z0-9])", re.I), gene)
    for pat, gene in ALIASES
]
GENES = re.compile(r"(?<![a-zA-Z0-9_-])[a-zA-Z][a-zA-Z0-9._-]{1,48}(?![a-zA-Z0-9_-])")
SUPPORT = re.compile(
    r"(?:(?:有|请问|请列出|具体|给出|列出|那|有哪些|哪些|哪个|什么|是哪些|还有|数据集|研究|真实|具体的|原始|独立|是|数据|项目|来源|队列|证据|支持|证明|这个结论|结果|可以|能|的|呢|吗|有|再列一次|再说一次|研究编号|编号|来自|可供|查看|看一下|对应|复现|显著|通过校正|[\s，、?？。])|(?:show |list |what |which |the |any |other |datasets?|studies|cohorts?|projects?|sources?|evidence|support|that|this|for |finding|replicate|are |there|significant|please|[?., ]))",
    re.I,
)
SUPPORT_WORD = re.compile(
    "支持|哪些研究|哪些数据|数据来源|项目编号|证据|通过校正|再列一次|哪些队列|哪些项目|来自|来源|证明|support|sources?|evidence|which (?:studies|datasets?|cohorts?|projects?)",
    re.I,
)
DIFF = re.compile(
    r"上调|下调|升高|降低|显著|增加|减少|下降|差异|调高|调低|高于|低于|健康|对照|相比|相较|差别|up[- ]?regulat|down[- ]?regulat|induc(?:ed|tion)|elevat|differential|increas|decreas|healthy|controls?|significant",
    re.I,
)
DOWN = re.compile(r"下调|降低|减少|下降|低于|down[- ]?regulat|lower|decreas|reduc", re.I)
UP = re.compile(r"上调|升高|增加|高于|up[- ]?regulat|higher|increas|elevat", re.I)
CELL_SET = re.compile(
    r"哪些(?:大类|亚群|谱系)|哪(?:些|类|种|个).*?(?:细胞|群体)|按(?:细胞|谱系)|各(?:细胞|谱系)|细胞(?:群|类型|亚群)中|which (?:lineages?|subtypes?|populations?|cell)|by (?:cell type|lineage)|what cell",
    re.I,
)
COMPOSITION = re.compile(
    r"(?:细胞|亚群|谱系)(?:类型|群|组成)?(?:都)?有哪些|有哪些(?:细胞|亚群|谱系)|细胞组成|细胞(?:类型|种类|群|亚群)?(?:最|占|比例|数量|有多少|最多)|比例最高|细胞占比|细胞构成|哪个最多|多少(?:种|个).*细胞|which (?:cell types?|cells?|lineages?|subtypes?) (?:are|is)|most (?:common|abundant)|cell composition|cell counts?|cell proportions?|what cell types|most frequent|how many cells",
    re.I,
)
UNSUPPORTED = re.compile(
    r"(?:不明|未知|虚构)(?:炎症性?|免疫性?)?疾病|(?:不明|未知|虚构)(?:炎症|免疫)病|unknown disease|made.up disease",
    re.I,
)
SPATIAL_PROTEIN = re.compile(
    r"空间蛋白|蛋白质?(?:的)?(?:定位|空间|共定位)|protein(?:s)? (?:co-?)?locali[sz]ation|spatial (?:distribution of (?:the )?)?protein",
    re.I,
)
PROTEIN = re.compile(
    r"蛋白质?组|蛋白(?:呢|有没有|表达|水平|丰度|定位)|proteomics?|protein (?:level|expression|abundance|localization)",
    re.I,
)
GENE_SCREEN = re.compile(r"哪些基因|哪个基因|成员基因|which (?:member )?genes|what genes", re.I)
CASE_FOLLOW = re.compile(
    r"^(?:与|和|相比|相对于|比较|对照|健康|相较|只看|仅看|限制|换成|compared|versus|vs\b|relative to|restrict to|only|and |what about|how about)",
    re.I,
)
BAD_GENE = re.compile(r"表达|检出|哪些细胞|在哪些|expression|expressed|which cells|gene|基因", re.I)
LIMIT_IDENTIFIERS = (
    set(
        "HLA MHC HLA-I HLA-II NK IL IFN PBMC PBMCS RNA MRNA DNA ATAC FDR LOG2FC DE DEG DEGS WHO GEO HCA SCRA SCRNA SNRNA SEQ IHC IFN-I IFN-II IBD S100 PDAC PDX UMAP PCA CD4 CD8 DC TREG TCGA SARS COVID TNFALPHA IFNAR UC UK PBMC BULK CELL CELLS GO IPF IFNG".split()
    )
    | COMMON
)
TRANSLATE = {
    "Mural cells": "血管壁细胞",
    "Eosinophils": "嗜酸性粒细胞",
    "Astrocytes": "星形胶质细胞",
    "Microglia": "小胶质细胞",
    "Neurons": "神经元",
    "Platelets / megakaryocytes": "血小板和巨核细胞",
    "Keratinocytes": "角质形成细胞",
    "Macrophages": "巨噬细胞",
    "Monocytes": "单核细胞",
    "Regulatory T cells": "调节性 T 细胞",
    "CD4 T cells": "CD4 T 细胞",
    "CD8 T cells": "CD8 T 细胞",
}


def loc(p, s):
    return TRANSLATE.get(s, ZH.get(s, ZH.get(s.lower(), s))) if p["zh"] else s


def ftext(p, cn, en):
    return cn if p["zh"] else en


def as_list(p, items):
    return ftext(p, "、", ", ").join(items)


def title(p, d):
    return d.get("disease" if p["zh"] else "label", "")


def detail(r, txt=None):
    return dict(id=r["id"], label=r["title"], text=txt or r["finding"], url=r["url"])


def response(q, lines, facts=(), suggest="", more=(), follow=""):
    ids = list(dict.fromkeys(r["id"] for r in facts))
    return dict(
        mode="records" if facts else "no_match",
        answer=" ".join(lines),
        ids=ids,
        evidence=[] if short(q) else list(facts[:4]),
        next="" if short(q) else suggest,
        more=[] if short(q) else list(more),
        follow="" if short(q) else follow,
    )


def standardize(q, a):
    q = re.sub("(?<!非)角质细胞", "角质形成细胞", q)
    # “CD4 and CD8 T cells” has two groups, not a CD4 gene in a CD8 population.
    q = re.sub(
        r"(?i)(?<![a-zA-Z0-9])(CD[48])\s*\+?\s*((?:和|与|及|、|/|and|vs\.?|versus)\s*CD[48]\s*\+?\s*T)",
        r"\1 T cells \2",
        q,
    )
    q = re.sub(
        r"(?i)(?<![a-zA-Z0-9])([TB])\s*((?:和|与|及|、|/|and|vs\.?|versus)\s*[TB]\s*(?:细胞|cells?))",
        r"\1 cells \2",
        q,
    )
    for pattern, gene in ALIASES:
        if gene in a.gset:
            q = pattern.sub(gene, q)
    return q


def question_type(p):
    q = p.message69
    if p["design"] or p["probes"] or p["methyl"]:
        return ""
    if not p["diseases"] and UNSUPPORTED.search(q):
        return "not_indexed"
    if SPATIAL_PROTEIN.search(q) and not re.search("转录|transcript|RNA", q, re.I):
        return "spatial_protein"
    if p["genes"] and PROTEIN.search(q) and not re.search("转录|transcript|RNA", q, re.I):
        return "protein"
    if p["spatial"]:
        return ""
    if (
        not p["genes"]
        and not p["programs"]
        and not p["marker"]
        and COMPOSITION.search(q)
        and (p["diseases"] or p["accessions"])
        and not p.treatment
    ):
        return "composition"
    if (
        p["programs"]
        and not p["genes"]
        and GENE_SCREEN.search(q)
        and DIFF.search(q)
        and (p["diseases"] or p["accessions"])
    ):
        return "screen"
    if (
        not p["genes"]
        or p["marker"]
        or re.search("共表达|相关性|是否相关|相关吗|correlat|co.?express", q, re.I)
    ):
        return ""
    if not p.want_donor and (len(p["populations"]) >= 2 or len(p.subtypes) > 1):
        return "pair"
    if (p.want_donor or DIFF.search(q)) and (p["diseases"] or p["accessions"]):
        if (
            CELL_SET.search(q)
            or (CELLS.search(q) and DIFF.search(q))
            or len(p["populations"]) > 1
            or len(p.subtypes) > 1
            or len(p.tissues) > 1
        ):
            return "lineage"
    return ""


def composition(a, p):
    import numpy as np

    for disease, _, projects in a.scopes(p):
        group = "subtype" if p.fine else "lineage"
        counts = Counter()
        ids = []
        for x in a._sc(p, projects):
            i = x["sc"]
            fields = a.b.sc.info(i)["fields"]
            if not p.tissues or all(_matches_tissue(p, s) for s in a.b.S[i]["tissue"]):
                cnt = [r["n"] for r in fields[group]]
            else:
                kept = [j for j, r in enumerate(fields["tissue"]) if _matches_tissue(p, r["label"])]
                if not kept:
                    continue
                with np.load(a.b.sc.path(i) / "layout.npz") as values:
                    mask = np.isin(values["tissue"], kept)
                    cnt = np.bincount(values[group][mask], minlength=len(fields[group])).tolist()
            if sum(cnt) == 0:
                continue
            ids.append(i)
            counts.update({row["label"]: v for row, v in zip(fields[group], cnt) if v})
        total = sum(counts.values())
        if not total:
            continue
        selected = [(k, n) for k, n in counts.most_common() if a._pop(p, k)]
        if not selected:
            continue
        label = " · ".join(list(map(brief, p["accessions"])) or [title(p, disease)])
        if p.tissues:
            label += " · " + as_list(p, [loc(p, k) for k in p.tissues])
        name = ftext(p, "亚群", "subtypes") if p.fine else ftext(p, "细胞大类", "cell types")
        first = as_list(p, [f"{loc(p, k)} ({n / total:.1%})" for k, n in selected[:3]])
        finding = ftext(
            p,
            f"{len(ids)} 个项目共 {total:,} 条表达谱，覆盖 {len(counts)} 种{name}。{first}。",
            f"{len(ids)} projects contributed {total:,} profiles across {len(counts)} {name}. {first}.",
        )
        link = (
            url("/study", id=ids[0], tab="composition", group=group)
            if len(ids) == 1
            else url("/datasets", dx=disease.get("disease_id", ""), access="sc")
        )
        yield item(
            "Atlas composition",
            label,
            finding,
            link,
            counts=dict(counts.most_common()),
            profiles=total,
            level=group,
            selected=dict(selected),
            projects=ids,
        )


def groups(a, p):
    """Construct disjoint named subsets. Never mix parent and child denominators."""
    parts = {}
    if not p.subtypes:
        return {x: {x} for x in p["populations"]}
    for name in p.subtypes:
        group = name
        for rx, target in [
            (r"keratinocytes$", "Keratinocytes"),
            (r"\bCD4 T cells$", "CD4 T cells"),
            (r"\bCD8 T cells$", "CD8 T cells"),
            (r"\bmacrophages$", "Macrophages"),
            (r"\bmonocytes$", "Monocytes"),
        ]:
            if (
                re.search(rx, name, re.I)
                and sum(bool(re.search(rx, x, re.I)) for x in p.subtypes) > 1
            ):
                group = target
                break
        if re.search(r"regulatory .*T cells", name, re.I) and all(
            re.search(r"regulatory .*T cells", n, re.I) for n in p.subtypes
        ):
            group = "Regulatory T cells"
        parts.setdefault(group, set()).add(name)
    parents = {a.cat["subtypes"][x] for x in p.subtypes}
    for name in p["populations"]:
        if name not in parents:
            parts[name] = {lab for lab, parent in a.cat["subtypes"].items() if parent == name}
    return parts


def compare_populations(a, p):
    # Query one level only. Sum means using actual measured profiles, then
    # compare populations within each study with both populations present.
    selected = groups(a, p)
    labels = {child: name for name, s in selected.items() for child in s}
    level = "subtype" if p.subtypes else "lineage"
    for disease, _, projects in a.scopes(p):
        studies = a._sc(p, projects)
        if not studies:
            continue
        byid = {s["sc"]: s for s in studies}
        for gene in p["genes"]:
            table = defaultdict(lambda: defaultdict(lambda: [0, 0.0, 0.0]))
            for row in a._gene_rows(studies, level, p, gene):
                if not row["measured"] or row["population"] not in labels:
                    continue
                v = table[int(row["id"])][labels[row["population"]]]
                v[0] += row["measured"]
                v[1] += row["mean"] * row["measured"]
                v[2] += row["pct"] * row["measured"]
            pairs = []
            for i, v in sorted(table.items()):
                if set(v) != set(selected):
                    continue
                members = {
                    name: dict(n=n, mean=round(sm / n, 6), detection=round(det / n, 4))
                    for name, (n, sm, det) in v.items()
                }
                pairs.append(dict(id=i, project=byid[i]["project"], values=members))
            wins = Counter()
            for pair in pairs:
                v = pair["values"]
                high = max(row["mean"] for row in v.values())
                top = [k for k in v if v[k]["mean"] == high]
                if high > 0 and len(top) == 1:
                    wins[top[0]] += 1
            summary = []
            for name in selected:
                array = [pair["values"][name] for pair in pairs]
                summary.append(
                    dict(
                        population=name,
                        projects=len(array),
                        top_projects=wins[name],
                        median_detection_pct=round(median(r["detection"] for r in array), 3)
                        if array
                        else "—",
                    )
                )
            if len(summary) == 1 and summary[0]["projects"]:
                msg = (
                    ftext(p, "各项目检出率中位数", "Median within-project detection")
                    + f" · {summary[0]['median_detection_pct']}% · n = {len(pairs)}"
                )
            elif pairs:
                msg = (
                    ftext(p, "平均表达量居首的项目数", "Studies with highest mean expression")
                    + " · "
                    + " · ".join(f"{loc(p, n)} {wins[n]}/{len(pairs)}" for n in selected)
                )
            else:
                msg = ftext(
                    p, "没有同时测到所选细胞群的项目。", "No project measured all selected groups."
                )
            scope = title(p, disease) or ", ".join(map(brief, p["accessions"]))
            head = " · ".join(filter(None, [scope, *map(lambda x: loc(p, x), p.tissues), gene]))
            link = url(
                "/gene",
                gene=gene,
                dx=disease.get("disease_id", ""),
                ids=",".join(str(r["id"]) for r in pairs) if pairs else ",".join(map(str, byid)),
                level=level,
                view="dot",
            )
            yield item(
                "Population comparison",
                head,
                msg,
                link,
                populations=summary,
                members={k: sorted(v) for k, v in selected.items()},
                studies=pairs,
                scope=scope,
                gene=gene,
            )


import json

TISSUE_PROTEINS = json.loads(Path(__file__).with_name("tissue_protein.json").read_text())
PROTEIN_PROJECTS = (
    ("PsO", "Skin", "PXD021673", "10.1371/journal.pone.0240956", 5, 5),
    ("UC", "Colon", "PMC6350310", "10.1186/s12014-019-9224-6", 17, 15),
)


def proteins(a, p):
    if p.treatment or p["populations"]:
        return
    for key, tissue, study, doi, case, ref in PROTEIN_PROJECTS:
        if p["diseases"] and key not in p["diseases"]:
            continue
        if p["accessions"] and study not in p["accessions"]:
            continue
        if not _matches_tissue(p, tissue):
            continue
        dx = title(p, a.dx[key])
        for gene in p["genes"]:
            entry = TISSUE_PROTEINS.get(gene)
            if not entry:
                continue
            skin = key == "PsO"
            ratio = entry["skin_fc" if skin else "gut_fc"]
            screen = entry["skin_screen" if skin else "gut_author_hit"]
            label = (
                ftext(p, "银屑病皮损", "psoriatic skin")
                if skin
                else ftext(p, "溃疡性结肠炎结肠黏膜", "colonic mucosa in untreated UC")
            )
            text = f"{gene} · {ratio:.3g}× · n = {case} vs {ref} · "
            if skin:
                text += (
                    ftext(p, "通过皮肤筛选", "met skin screen")
                    if screen
                    else ftext(p, "未通过皮肤筛选", "did not meet skin screen")
                )
                if entry["skin_extra_BH"] is not None:
                    text += (
                        ftext(p, " · 敏感性分析", " · sensitivity analysis")
                        + f" BH q = {fmt(entry['skin_extra_BH'])}"
                    )
            else:
                text += (
                    ftext(p, "原研究标记为显著", "reported significant")
                    if screen
                    else ftext(p, "原研究未标记显著", "not flagged significant in the study")
                )
            yield item(
                "Tissue proteomics",
                study + " · " + label,
                text,
                "https://doi.org/" + doi,
                gene=gene,
                disease=dx,
                dx=key,
                tissue=tissue,
                site=label,
                fc=ratio,
                passed=screen,
                doi=doi,
                n_case=case,
                n_ref=ref,
                reference="Healthy controls",
                study=study,
                **entry,
            )


def protein_answer(q, p, records):
    rows = [r for r in records if r["kind"] == "Tissue proteomics"]
    if not rows:
        return response(
            q,
            [
                ftext(
                    p,
                    "没有匹配的组织蛋白比值。可查该病种的蛋白质组项目。",
                    "No tissue protein ratios matched. Check the proteomics studies for this condition.",
                )
            ],
            [detail(x) for x in records if x["kind"] == "Catalogue"][:2],
        )
    grouped = defaultdict(list)
    for r in rows:
        grouped[r["site"]].append(r)
    parts = [
        site + " · " + as_list(p, [r["gene"] + f" {r['fc']:.3g}×" for r in items])
        for site, items in grouped.items()
    ]
    missing = [g for g in p["genes"] if g not in {r["gene"] for r in rows}]
    head = ftext(
        p,
        "与各自健康对照相比，组织蛋白丰度比为",
        "Tissue protein ratios relative to respective healthy controls were ",
    )
    lines = [head + ftext(p, "，", ". ").join(parts) + ftext(p, "。", ".")]
    if missing:
        lines.append(
            as_list(p, missing)
            + ftext(p, " 未纳入这两组蛋白比值。", " had no matched protein ratio.")
        )
    return response(
        q,
        lines,
        [detail(x) for x in rows],
        ftext(
            p,
            "两项研究的筛选标准不同。可结合空间转录本定位检查细胞来源。",
            "The two screens used different criteria. Check spatial RNA for cellular localization.",
        ),
    )


def contrast_records(a, p, screen=False):
    level = "subtype" if p.fine else "class"
    if (screen and not p["populations"]) or (
        len(p.tissues) > 1
        and not p["populations"]
        and not CELL_SET.search(p.message69)
        and not CELLS.search(p.message69)
    ):
        level = "all"
    genes = (
        tuple(dict.fromkeys(g for name in p["programs"] for g in a.programs[name]["genes"]))
        if screen
        else tuple(p["genes"])
    )
    if not genes:
        return
    # When the question requests a case/control comparison no other disease
    # or a treated time point can silently stand in as the reference arm.
    query = copy(p)
    if not p.treatment and not p["accessions"]:
        query.controls = True
    scopes = []
    for d, _, studies in a.scopes(p):
        projects = {x["project"]: x for x in studies}
        label = title(p, d) or ", ".join(map(brief, p["accessions"]))
        for tissue in p.tissues or ("",):
            part = copy(query)
            part.tissues = (tissue,) if tissue else ()
            scopes.append((part, d, projects, " · ".join(x for x in (label, loc(p, tissue)) if x)))
    # Version 67 stores a single model table and gene-indexed arrays. Filter
    # model metadata once per scope before indexing the requested genes.
    lookup, metadata, offsets, indices, values = version15.model_index()
    for part, d, projects, tag in scopes:
        eligible = {}
        for i, r in enumerate(metadata):
            if r["level"] != level or r["project"] not in projects:
                continue
            if level != "all" and not a._pop(p, r["label"]):
                continue
            if a._contrast(part, d, projects[r["project"]], r):
                eligible[i] = r
        figures = []
        for gene in genes:
            if gene not in lookup:
                continue
            j = lookup[gene]
            l, h = offsets[j : j + 2]
            matches = []
            for ix, v in zip(indices[l:h], values[l:h]):
                if ix in eligible:
                    matches.append(
                        eligible[ix] | dict(zip(("effect", "lo", "hi", "p", "q"), v.tolist()))
                    )
            seen = set()
            for r in sorted(matches, key=a._rank):
                # Independent sources count once PER population and gene.
                key = (r["source"] or r["project"], r["label"])
                if key in seen:
                    continue
                seen.add(key)
                r["url"] = url(
                    "/study",
                    id=projects[r["project"]]["sc"],
                    tab="genes",
                    model=r["key"],
                    gene=gene,
                )
                r["gene"] = gene
                r["parent69"] = a.cat["subtypes"].get(r["label"], r["label"])
                figures.append(r)
        buckets = defaultdict(list)
        if screen:
            buckets["program"] = figures
        else:
            for gene in genes:
                buckets[gene] = [r for r in figures if r["gene"] == gene]
        for key, rows in buckets.items():
            if not rows:
                continue
            hits = [r for r in rows if r["q"] is not None and r["q"] < 0.05]
            # Rank examples only after all per-source selections are fixed.
            ordered = sorted(rows, key=lambda x: (x["q"] if x["q"] is not None else 1, a._rank(x)))
            field = "gene" if screen else "label"
            title1 = (
                tag
                + " · "
                + (as_list(p, list(map(lambda n: loc(p, n), p["programs"]))) if screen else key)
            )
            num = len({x[field] for x in rows})
            label1 = (
                ftext(p, "成员基因", "member genes")
                if screen
                else ftext(p, "细胞群", "populations")
            )
            hint = ftext(
                p,
                f"{num} 个{label1}，共 {len(rows)} 项供者比较，{len(hits)} 项 BH q < 0.05。",
                f"{num} {label1}, {len(rows)} donor contrasts, {len(hits)} with BH q < 0.05.",
            )
            yield item(
                "Program members" if screen else "Donor comparisons by population",
                title1,
                hint,
                ordered[0]["url"],
                level=level,
                scope_label=tag,
                targets=list(genes),
                gene=key,
                stats=dict(sources=len(rows), projects=ordered),
            )


def contrast_summary(q, p, records, screen=False):
    cards = [
        x
        for x in records
        if x["kind"] == ("Program members" if screen else "Donor comparisons by population")
    ]
    if not cards:
        what = (
            ftext(p, "所选细胞群", "the selected populations")
            if not screen
            else ftext(p, "程序成员基因", "the program genes")
        )
        return response(
            q,
            [
                ftext(
                    p,
                    "没有匹配" + what + "的供者比较。",
                    "No matching donor contrast for " + what + ".",
                )
            ],
            [detail(x) for x in records if x["kind"] == "Catalogue"][:2],
            ftext(
                p,
                "可先查看表达分布或选择其他组织。",
                "Check expression distributions or choose another tissue.",
            ),
        )
    parts = []
    facts = []
    display = []
    target = "gene" if screen else "label"
    want_up, want_down = bool(UP.search(q)), bool(DOWN.search(q))
    for card in cards:
        rows = card["stats"]["projects"]
        passed = [x for x in rows if x["q"] is not None and x["q"] < 0.05]
        names = set(r[target] for r in rows)
        label = (
            ftext(p, "个程序成员基因", "program genes")
            if screen
            else ftext(p, "个细胞群", "populations")
        )
        denominator = f"{len(names)}/{len(card['targets'])}" if screen else str(len(names))
        tag = card["title"]
        wins = []
        for sign in (1, -1):
            if sign < 0 and want_up and not want_down or sign > 0 and want_down and not want_up:
                continue
            winners = list(dict.fromkeys(r[target] for r in passed if r["effect"] * sign > 0))
            if winners:
                if screen and len(cards) == 1 and want_up != want_down:
                    display = winners
                action = ftext(p, "升高", "higher") if sign > 0 else ftext(p, "降低", "lower")
                prefix = as_list(p, [loc(p, x) for x in winners[:3]])
                extra = (
                    ftext(p, f"等 {len(winners)} 项", f" and {len(winners) - 3} others")
                    if len(winners) > 3
                    else ""
                )
                wins.append(
                    prefix
                    + extra
                    + ftext(p, "在至少一个来源中", " were ")
                    + action
                    + ftext(p, "", " in at least one source")
                )
        if card["level"] == "all" and not screen:
            status = ftext(
                p,
                f"{sum(r['effect'] > 0 for r in rows)}/{len(rows)} 个来源表达较高，{len(passed)} 项通过 BH 校正。",
                f"{sum(r['effect'] > 0 for r in rows)}/{len(rows)} sources had positive effects and {len(passed)} passed BH correction.",
            )
        elif wins:
            status = (
                ftext(
                    p,
                    f"检验了 {denominator} {label}，",
                    "Across " + denominator + " " + label + ", ",
                )
                + ftext(p, "，", ", ").join(wins)
                + ftext(p, "（各供者模型 BH q < 0.05）。", " (BH q < 0.05 per model).")
            )
        else:
            change = (
                ftext(p, "升高", "increases")
                if want_up and not want_down
                else ftext(p, "降低", "decreases")
                if want_down and not want_up
                else ftext(p, "差异", "differences")
            )
            status = ftext(
                p,
                f"所检验的 {denominator} {label}中，没有通过 BH 校正的{change}。",
                f"Across {denominator} {label}, no {change} passed BH correction.",
            )
        if not screen and len(p["populations"]) > 1:
            miss = [x for x in p["populations"] if x not in {r["parent69"] for r in rows}]
            if miss:
                status += as_list(p, [loc(p, x) for x in miss]) + ftext(
                    p, "未找到匹配的供者模型。", " had no matching donor model."
                )
        parts.append(tag + " · " + status)
        shown = [
            x
            for x in rows
            if (
                x["effect"] > 0
                if want_up and not want_down
                else x["effect"] < 0
                if want_down and not want_up
                else True
            )
        ]
        examples = shown or rows
        distinct = {}
        rest = []
        for x in examples:
            if x[target] in distinct:
                rest.append(x)
            else:
                distinct[x[target]] = x
        for r in (list(distinct.values()) + rest)[: max(1, 4 // len(cards))]:
            n = (
                f"{r['n_case']}" + ftext(p, " 对", " pairs")
                if r["paired"]
                else f"{r['n_case']} vs {r['n_ref']}"
            )
            info = " · ".join(
                [
                    r["gene"],
                    loc(p, r["label"]),
                    loc(p, r["tissue"]),
                    f"{r['case']} vs {r['ref']}",
                    f"n = {n}",
                    f"log₂FC {r['effect']:+.2f}",
                    f"BH q = {fmt(r['q'])}",
                ]
            )
            facts.append(dict(id=card["id"], url=r["url"], label=brief(r["project"]), text=info))
    suggestion = ftext(
        p,
        "按供者查看效应方向和置信区间，再在独立来源复核。",
        "Compare effect directions and intervals across independent donor cohorts.",
    )
    return response(q, parts, facts, suggestion, more=display if len(display) > 3 else ())


def population_answer(q, p, records):
    cards = [x for x in records if x["kind"] == "Population comparison"]
    if not cards:
        return response(
            q,
            [
                ftext(
                    p, "没有符合组织条件的细胞群。", "No cell groups matched the tissue selection."
                )
            ],
        )
    lines = []
    facts = []
    for card in cards:
        n = len(card["studies"])
        entries = card["populations"]
        key = card["title"]
        if not n:
            lines.append(key + " · " + card["finding"])
        elif len(entries) == 1:
            v = entries[0]
            name = loc(p, v["population"])
            rate = v["median_detection_pct"]
            lines.append(
                key
                + " · "
                + ftext(
                    p,
                    f"合并 {len(card['members'][v['population']])} 个命名亚群后，{name}在 {n} 个项目的检出率中位数为 {rate:.2g}%。",
                    f"In {name}, median detection was {rate:.3g}% across {n} projects after combining named subtypes.",
                )
            )
        else:
            parts = [
                loc(p, v["population"]) + f" {v['top_projects']}/{n}"
                for v in sorted(entries, key=lambda v: -v["top_projects"])
            ]
            ties = n - sum(v["top_projects"] for v in entries)
            if ties:
                parts.append(ftext(p, "并列或均未检出", "tied or undetected") + f" {ties}/{n}")
            lines.append(
                key
                + " · "
                + ftext(
                    p,
                    "在同时测到各群的项目中，平均表达量居首的次数为 ",
                    "Highest mean expression in projects measuring all groups was observed for ",
                )
                + as_list(p, parts)
                + ftext(p, "。", ".")
            )
        text = " · ".join(
            f"{loc(p, v['population'])} {v['median_detection_pct']}%" for v in entries
        )
        facts.append(
            detail(
                card,
                ftext(p, "项目内检出率中位数", "Median detection across projects") + " · " + text
                if n
                else card["finding"],
            )
        )
    return response(
        q,
        lines,
        facts,
        ftext(
            p,
            "在各项目内按供者复核，避免样本量大的供者主导结果。",
            "Check donor-level expression within studies to account for unequal cell yields.",
        ),
    )


def marker_answer(q, p, records):
    groups = defaultdict(list)
    for x in records:
        if x["kind"] == "Markers":
            groups[x["population"]].append(x)
    if not groups:
        return
    lines = []
    facts = []
    for cell, cards in groups.items():
        names = Counter(g for x in cards for g in x["markers"])
        lines.append(
            loc(p, cell)
            + " · "
            + ", ".join(k for k, v in names.most_common(5))
            + ftext(p, "。", ".")
        )
        facts.extend(detail(x, ", ".join(x["markers"])) for x in cards)
    missing = [x for x in p["populations"] if x not in groups]
    if missing and not p.fine:
        lines.append(
            as_list(p, [loc(p, x) for x in missing])
            + ftext(p, " 缺少匹配的标记排名。", " had no matching marker ranking.")
        )
    if any(x.get("omit_ribo") for x in records):
        lines.append(
            ftext(
                p,
                "摘要略去高频核糖体和线粒体基因，原排名见来源。",
                "Ribosomal and mitochondrial genes were omitted from affected summaries. See the source for original ranks.",
            )
        )
    return response(
        q,
        lines,
        facts,
        ftext(
            p,
            "同时检查目标群和其他细胞群的检出率。",
            "Compare detection in the target group and other populations.",
        ),
    )


def unknown(q, a, p):
    if (
        not BAD_GENE.search(q)
        or any(p[k] for k in ("accessions", "spatial", "methyl", "marker", "programs", "probes"))
        or p.platforms
    ):
        return []
    if p["genes"] or p["populations"] or p["design"]:
        return []
    ids = [m[0].rstrip(".") for m in GENES.finditer(q)]
    return [
        x
        for x in ids
        if (
            x.isupper()
            and x not in LIMIT_IDENTIFIERS
            and len(x) > 3
            and x not in a.gset
            and x not in a.b.sym
            and x not in a.index
            and x not in {k.upper() for k in a.dx}
            and re.fullmatch(r"[A-Z][A-Z0-9.-]{3,30}", x)
        )
    ]


def supporting(q, p, records):
    cards = [x for x in records if x["kind"] == "Donor model"]
    if not cards:
        return
    used = set()
    rows = []
    for card in cards:
        for x in card["stats"]["projects"]:
            key = (card["gene"], x["key"])
            if key not in used:
                rows.append((card, x))
                used.add(key)
    hits = [(r, x) for r, x in rows if x.get("q") is not None and x["q"] < 0.05]
    names = list(dict.fromkeys(brief(x["project"]) for r, x in hits))
    if names:
        msg = ftext(
            p,
            f"有 {len(hits)}/{len(rows)} 项比较通过 BH 校正，来自 "
            + as_list(p, names[:5])
            + (" 等" if len(names) > 5 else "")
            + "。",
            f"{len(hits)}/{len(rows)} comparisons passed BH correction, from "
            + as_list(p, names[:5])
            + (" and others" if len(names) > 5 else "")
            + ".",
        )
    else:
        msg = ftext(
            p,
            f"共 {len(rows)} 项比较，均未通过 BH 校正。",
            f"None of the {len(rows)} comparisons passed BH correction.",
        )
    facts = []
    for r, x in hits or rows:
        info = " · ".join(
            [
                r["gene"],
                loc(p, x["tissue"]),
                x["case"] + " vs " + x["ref"],
                f"log₂FC {x['effect']:+.2f}",
                "BH q = " + fmt(x["q"]),
            ]
        )
        facts.append(dict(id=r["id"], label=brief(x["project"]), text=info, url=x["url"]))
    return response(q, [msg], facts)


def is_support(q):
    s = q.strip()
    return len(s) <= 70 and bool(SUPPORT_WORD.search(s)) and not SUPPORT.sub("", s)


def install(assistant, byprogram=None):
    """Extend one running agent, keeping local filters off the history wire."""
    if getattr(assistant, "_immune69", False):
        return assistant
    a = assistant
    index = ProgramIndex(a, byprogram)
    paired_sites = ContextVar("paired_sites", default=None)

    def previous_sites(history, query):
        if not history or RESET.search(query) or _ordinal(query) is not None:
            return
        codes = history[-1].get("scope", {}).get("diseases", [])
        if len(codes) != 2:
            return
        for turn in reversed(history):
            if turn.get("scope", {}).get("diseases", []) != codes:
                break
            prior = index.resolve(turn["question"], old_route)
            if prior.sites69:
                return prior.sites69
            if prior.tissues or prior["diseases"] or turn.get("reset"):
                break

    old_route = a.route
    old_atlas = a.atlas
    old_donors = a.donors
    old_programs = a.programs_for
    old_extra = a.extra
    old_result = a.result
    old_run = a.run

    def route(q):
        query = standardize(q, a)
        p = index.resolve(query, old_route)
        p.message69 = q
        if not p.tissues and not p["diseases"]:
            p.sites69 = paired_sites.get() or {}
        p.aliases69 = {
            m[0]: name
            for pat, name in ALIASES
            if (m := pat.search(q)) and name in p["genes"] and m[0].upper() != name
        }
        if re.search(r"CD45", q, re.I) and "PTPRC" in p["genes"]:
            p.aliases69["CD45"] = "PTPRC"
        if (
            p["populations"]
            and not p["genes"]
            and not p["programs"]
            and re.search(
                "高表达哪些基因|有哪些高表达基因|哪些基因高表达|top genes in|highly expressed genes in",
                q,
                re.I,
            )
        ):
            p["marker"] = True
        p.unrecognized69 = unknown(query, a, p)
        if len(p["genes"]) == 3:
            symbols = list(
                dict.fromkeys(
                    m[0].rstrip(".").upper()
                    for m in GENES.finditer(query)
                    if m[0].rstrip(".").upper() in a.gset
                    and (m[0].isupper() or any(c.isdigit() for c in m[0]))
                )
            )
            p.dropped69 = [g for g in symbols if g not in p["genes"] and g not in {"CD4", "CD8"}]
        if PROTEIN.search(q) and p["genes"] and not re.search("转录|transcript|RNA", q, re.I):
            p["spatial"] = False
        if (
            ("CD274" in query or "PDCD1" in query)
            and "PD" in p["diseases"]
            and not re.search(r"帕金森|Parkinson|\bPD\b", query, re.I)
        ):
            p["diseases"].remove("PD")
        if (
            (len(p["populations"]) > 1 or len(p.subtypes) > 1)
            and not p.controls
            and not p.treatment
            and not re.search(
                "病例|患者组|差异表达基因|上调|下调|升高|降低|供者|case group|patient group|donor|up.?regulat|down.?regulat",
                q,
                re.I,
            )
        ):
            p.want_donor = False
        # Avoid dropping the second myeloid type when the user explicitly
        # compares them, while preserving the combined catalogue label.
        if re.search(
            "单核细胞.{0,10}巨噬细胞|巨噬细胞.{0,10}单核细胞|monocytes?.{1,14}macrophages?", q, re.I
        ) and not re.search(r"monocytes / macrophages", q, re.I):
            p.subtypes = tuple(
                k for k in a.cat["subtypes"] if re.search(r"\b(?:monocytes|macrophages)$", k, re.I)
            )
            p.fine = True
        return p

    def programs_for(p):
        if question_type(p) not in ("protein", "spatial_protein", "not_indexed"):
            yield from old_programs(p)

    def atlas(p):
        mode = question_type(p)
        if mode == "pair":
            yield from compare_populations(a, p)
        elif mode not in (
            "lineage",
            "composition",
            "screen",
            "protein",
            "spatial_protein",
            "not_indexed",
        ):
            yield from old_atlas(p)

    def donors(p):
        mode = question_type(p)
        if mode in ("lineage", "screen"):
            yield from contrast_records(a, p, mode == "screen")
        elif mode not in ("composition", "protein", "pair", "spatial_protein", "not_indexed"):
            yield from old_donors(p)

    def extra(q, p):
        mode = question_type(p)
        if mode == "spatial_protein":
            yield item(
                "Spatial protein",
                "Spatial protein",
                ftext(
                    p,
                    "查看切片中的蛋白分布、共定位与细胞邻域。",
                    "Explore measured protein distributions, overlap and cell neighborhoods.",
                ),
                "/spatial-protein",
            )
        elif mode == "composition":
            yield from composition(a, p)
        elif mode == "protein":
            yield from proteins(a, p)
        elif p["programs"] and MEMBERS.search(q):
            return
        elif (
            p.sites69
            and list(p.sites69) == p["diseases"]
            and set(p.tissues) == set().union(*p.sites69.values())
            and not p.unknown_program69
            and not mode
        ):
            for key, tissues in p.sites69.items():
                scope = copy(p)
                scope.tissues = tissues
                for card in old_extra(q, scope):
                    if card.get("key") == key:
                        yield card
        elif not p.unknown_program69 and mode not in ("lineage", "screen", "pair", "not_indexed"):
            yield from old_extra(q, p)

    def result(q, p, info, records):
        mode = question_type(p)
        if p.unknown_program69:
            return index.answer(a, q, p, records)
        if mode == "not_indexed":
            return response(
                q,
                [
                    ftext(
                        p,
                        "未识别病种。请输入疾病名称或缩写。",
                        "Choose a disease name or abbreviation.",
                    )
                ],
            )
        if (
            p.aliases69
            and re.search(
                "对应|是什么基因|基因名|哪个基因|什么基因|gene symbol|which gene|what gene", q, re.I
            )
            and not p["programs"]
            and not p["marker"]
        ):
            msg = as_list(p, [k + " → " + v for k, v in p.aliases69.items()])
            return response(
                q, [msg + ftext(p, "。", ".")], [detail(r) for r in records if r["kind"] == "Atlas"]
            )
        if mode == "spatial_protein":
            return response(
                q,
                [
                    ftext(
                        p,
                        "请在空间蛋白页选择切片和已测抗体，核对蛋白在组织中的位置。",
                        "Select a tissue section and a measured antibody in the spatial protein viewer.",
                    )
                ],
                [detail(r) for r in records if r["kind"] == "Spatial protein"],
            )
        if mode == "protein":
            return protein_answer(q, p, records)
        if mode in ("lineage", "screen"):
            return contrast_summary(q, p, records, mode == "screen")
        if mode == "pair":
            return population_answer(q, p, records)
        if mode == "composition":
            cards = [x for x in records if x["kind"] == "Atlas composition"]
            if not cards:
                return response(
                    q,
                    [
                        ftext(
                            p,
                            "没有符合条件的单细胞项目。",
                            "No single-cell project matched these filters.",
                        )
                    ],
                )
            return response(
                q,
                [x["title"] + " · " + x["finding"] for x in cards],
                [
                    detail(x, ftext(p, "按细胞群查看组成", "Explore composition by cell type"))
                    for x in cards
                ],
                ftext(
                    p,
                    "这里按项目汇总全部纳入表达谱。比较病例和对照时请按供者计算比例。",
                    "The project totals include all selected profiles. Compare group proportions at donor level.",
                ),
            )
        if p.unrecognized69:
            return response(
                q,
                [
                    as_list(p, p.unrecognized69[:3])
                    + ftext(
                        p,
                        " 未匹配到图谱基因。请核对人类基因符号。",
                        " did not match an atlas gene. Check the human gene symbol.",
                    )
                ],
            )
        if p.want_donor and is_support(re.sub(r"^(?:继续|continue)\s*", "", q, flags=re.I)):
            answer = supporting(q, p, records)
            if answer:
                return answer
        if p["marker"] and len(p["populations"]) > 1 and not p["genes"]:
            answer = marker_answer(q, p, records)
            if answer:
                return answer
        bulk = index.answer(a, q, p, records)
        if bulk:
            return bulk
        # Only shorten the display title passed to the legacy renderer. Keep
        # the original accession, catalogue provenance and URLs in the record.
        presentation = []
        for r in records:
            if r["kind"] == "Study" and r["title"].startswith("CELLxGENE/"):
                project, sep, rest = r["title"].partition(" · ")
                r = dict(r, title="CELLxGENE " + brief(project) + sep + rest)
            presentation.append(r)
        ans = old_result(q, p, info, presentation)
        if p.aliases69 and ans.get("mode") == "records" and not short(q):
            ans["answer"] = (
                as_list(p, [k + " → " + v for k, v in p.aliases69.items()])
                + ftext(p, "。", ". ")
                + ans["answer"]
            )
        return ans

    def run(question, online=False, emit=None, history=()):
        query = question
        if (
            history
            and len(question) < 180
            and not blocked(question)
            and not RESET.search(question)
            and _ordinal(question) is None
        ):
            old = history[-1].get("scope", {})
            support = is_support(question)
            prior = history[-1]["question"]
            if old.get("programs") and MEMBERS.search(question) and not FOLLOW.search(question):
                current = route(question)
                if not any(
                    current[k]
                    for k in (
                        "genes",
                        "diseases",
                        "accessions",
                        "programs",
                        "populations",
                        "methyl",
                        "spatial",
                        "design",
                    )
                ):
                    query = ftext(current, "继续 ", "continue ") + question
            if (
                PROTEIN.search(prior)
                and old.get("genes")
                and len(query) < 55
                and FOLLOW.search(query)
                and not re.search(
                    r"空间|转录|表达谱|RNA|transcript|spatial|细胞|单细胞|细胞来源|供者|cell|donor|甲基化|methylation",
                    query,
                    re.I,
                )
            ):
                query += " 蛋白质组" if re.search("[一-鿿]", query) else " proteomics"
            if (
                not support
                and len(query) < 50
                and re.match(r"^(?:只看|仅看|限定|restrict to|only )", query, re.I)
                and old.get("genes")
                and old.get("diseases")
            ):
                if re.search(r"健康|对照|healthy|control", query, re.I):
                    query = re.sub(r"^只看", "继续比较", query)
            if (
                support
                or CASE_FOLLOW.search(question)
                or COMPOSITION.search(question)
                or re.search("哪个最多|谁最多|最多的是|哪类最多|which is most", question, re.I)
            ):
                now = route(question)
                if (
                    not now["diseases"]
                    and not now["accessions"]
                    and not now["overview"]
                    and not now["probes"]
                    and not now.unrecognized69
                ):
                    if (
                        support
                        or (
                            CASE_FOLLOW.search(query)
                            and (now.want_donor or now["genes"] or now.tissues)
                        )
                        or re.search("哪个最多|谁最多|最多的是|哪类最多|which is most", query, re.I)
                    ):
                        # “只看” is a brevity instruction in agent evidence. A specific
                        # control arm must override the previous filter instead.
                        if now.controls:
                            query = re.sub("^只看", "", query)
                        query = ftext(now, "继续 ", "continue ") + query
                    if support and not any(
                        now[k]
                        for k in ("genes", "programs", "populations", "spatial", "methyl", "marker")
                    ):
                        prior = history[-1]["question"]
                        if old.get("genes"):
                            query = ftext(now, "继续 证据", "continue evidence")
                        if (
                            not old.get("genes")
                            and not old.get("programs")
                            and len(old.get("diseases", [])) == 2
                            and re.search("区别|不同|差异|differ", prior, re.I)
                        ):
                            query = ftext(
                                now, "继续 比较程序差异", "continue compare program differences"
                            )
                        if PROTEIN.search(prior):
                            query = ftext(now, "继续 蛋白质组", "continue proteomics")
                        if re.search("哪个最多|谁最多|哪类最多", question):
                            query = "继续 细胞组成"
        # Carry only the validated disease/tissue pair to this request's route.
        # The downstream workers use the resolved scope, never a shared conversation.
        token = paired_sites.set(previous_sites(history, query))
        try:
            d = old_run(query, online=online, emit=emit, history=history)
        finally:
            paired_sites.reset(token)
        p = d["scope"]
        if getattr(p, "dropped69", None) and d["result"].get("mode") == "records":
            others = as_list(p, p.dropped69[:4])
            d["result"]["answer"] += ftext(
                p,
                "本次查询了前三个基因，可继续查看 " + others + "。",
                " The first three genes were queried. You can follow up on " + others + ".",
            )
            d["result"]["follow"] = ftext(
                p, "换成 " + others + " 呢？", "What about " + others + "?"
            )
        return d

    a.programs_for = programs_for
    a.route = route
    a.atlas = atlas
    a.donors = donors
    a.extra = extra
    a.result = result
    a.run = run
    a._immune69 = True
    return a
