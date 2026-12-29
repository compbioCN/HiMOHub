"""Read-only HiMOHub specialists. Keep display units and directions from their source tables."""

from pathlib import Path
import collections, json, re, statistics, unicodedata
from urllib.parse import urlencode
import version15

BASE = Path(__file__).resolve().parents[2]
SHORT = "RA SLE axSpA SjD SSc PM DM BD PsA Gout Still AAV CD UC CG AIH PBC MASH AP CP CeD Asthma COPD IPF CF Rhinitis CRS MS NMOSD AD PD GBS ASCVD Myocarditis T2D Obesity PsO AtD Vitiligo Acne Pemphigus HS IgAN LN anti-GBM IC Endometriosis Prostatitis Perio Gingivitis PI OLP RAS MMP OSF OC Pulpitis Apical Sepsis MAS".split()
SYN = {
    "Perio": ["牙周病"],
    "CD": ["crohn's disease", "crohn", "克罗恩"],
    "UC": ["溃结"],
    "PsO": ["牛皮癣"],
    "SLE": ["狼疮", "lupus"],
    "RA": ["类风湿"],
    "SjD": ["sjogren syndrome"],
    "AtD": ["atopic eczema"],
}
COMMON = set(
    "IFN S100 IBD TNFALPHA RNA ATAC DNA GEO GEOID FDR CPM GO GEO TSNE GWAS OR AND NOT IS OF BY IN ARE MY A WITH CAN ALL DO AS ON AT TO WAS T B WHAT WHEN WE SET CELL DATA WHO HOW LUNG SKIN UMAP CD4T DE DEGS CASE HAS AGE FOR TEST LOW UP MAP ATP SEE P Q HLA VS ORG HUMAN PROTEIN SARS COVID PCR AI HLADEG STUDY ASK TISSUE".split()
)
CLASSES = {
    "T cells": r"(?<![a-z])t[ -]?cells?|T[ ]*细胞",
    "B cells": r"(?<![a-z])b[ -]?cells?|B[ ]*细胞",
    "Monocytes / macrophages": r"monocyte|macrophage|巨噬细胞|单核细胞",
    "Epithelial cells": r"epitheli|上皮细胞",
    "Neutrophils": r"neutrophil|中性粒",
    "Fibroblasts": r"fibroblast|成纤维",
    "Plasma cells / plasmablasts": r"plasma cells?|plasmablast|浆细胞",
    "Natural killer cells": r"\bnk\b|natural killer|自然杀伤",
    "Endothelial cells": r"endothel|内皮细胞",
    "Dendritic cells": r"dendritic|树突状",
}


def url(path, **fields):
    return path + "?" + urlencode({k: v for k, v in fields.items() if v != ""})


def item(kind, title, finding, link, **meta):
    return dict(kind=kind, title=title, finding=finding, url=link, **meta)


def match(q, t):
    return re.search(r"(?<![0-9a-z])" + re.escape(t) + r"(?![0-9a-z])", q, re.I)


def unique(a):
    return list(dict.fromkeys(a))


def fmt(n):
    if n is None:
        return "unavailable"
    return f"{n:.3g}" if n else "0 (rounded)"


def script(s):
    return re.sub(
        "[^a-zA-Z0-9. -]+", " ", unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode()
    ).strip()


class Evidence:
    def __init__(self, b, cat, metadata, old):
        self.b, self.cat, self.metadata, self.old = b, cat, metadata, old
        self.byid = {x["idx"]: x for x in cat["rows"]}
        self.gset = set(b.sym) - COMMON - set(x.upper() for x in SHORT)
        self.dx = {s: d for s, d in zip(SHORT, cat["diseases"], strict=True)}
        self.ev = json.loads((BASE / "donor_contrasts/portal/evidence.json").read_text())
        self.programs = {r["name"]: r for r in self.ev["catalog"]}
        self.index = collections.defaultdict(list)
        for r in cat["rows"]:
            self.index[r["project"].split("/")[-1].upper()].append(r)

    def route(self, q):
        zh = bool(re.search(r"[\u3400-\u9fff]", q))
        t = re.sub("S100A8[/／]A?9", "S100A8 S100A9", q, flags=re.I)
        ds = []
        for key, d in self.dx.items():
            if (
                d["disease"] in t
                or match(t, d["label"])
                or match(t, key)
                or any(match(t, x) for x in SYN.get(key, []))
            ):
                ds.append(key)
        if "PsA" in ds and "PsO" in ds and not re.search("psoriasis|PsO|银屑病(?!关节炎)", t, re.I):
            ds.remove("PsO")
        if (
            "LN" in ds
            and "SLE" in ds
            and not re.search("systemic lupus|SLE|系统性红斑狼疮", t, re.I)
        ):
            ds.remove("SLE")
        if (
            re.search("炎症性肠病|炎症性肠炎|inflammatory bowel|(?<![a-z])IBD(?![a-z])", t, re.I)
            and not ds
        ):
            ds = ["CD", "UC"]
        tokens = re.findall("[a-zA-Z][a-zA-Z0-9_.-]*", t)
        genes = unique(
            [
                a.rstrip(".").upper()
                for a in tokens
                if (a.isupper() or any(x.isdigit() for x in a))
                and a.rstrip(".").upper() in self.gset
            ]
        )[:3]
        acc = unique(
            [
                z.upper()
                for z in re.findall(
                    r"(?<![a-zA-Z0-9])(?:GSE\d+|E-(?:MTAB|GEOD|MEXP)-\d+|OMIX\d+|CRA\d+|PRJ(?:NA|EB|CA)\d+|PXD\d+|[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12})(?![a-zA-Z0-9])",
                    t,
                    re.I,
                )
            ]
        )
        names = [k for k in self.programs if match(t, k)]
        if re.search(r"(?<![a-z])IFN(?![a-z0-9])|interferon|干扰素", t, re.I):
            names.append("Interferon response")
        if match(t, "S100"):
            names.append("S100 inflammatory response")
        if re.search("程序|模块|program|module|signature", t, re.I):
            names.extend(k for k, v in self.programs.items() if set(v["genes"]) & set(genes))
        names = unique(names)[:3]
        pops = unique(
            [a for a, x in CLASSES.items() if re.search(x, t, re.I)]
            + [a for a in self.cat["lineages"] if match(t, a)]
        )[:3]
        probes = unique(
            re.findall(
                r"(?<![a-zA-Z0-9])(?:[0-9]+_(?:[asx]_)?at|ASH[A-Z0-9]{6,30}|A_\d+_P\d+)(?![a-zA-Z0-9])",
                q,
                re.I,
            )
        )
        overview = bool(
            re.search(
                "HiMOHub|数据库|炎症(?:性疾病|疾病|图谱|程序)|哪些疾病|炎症研究|inflammatory (?:diseases|programs)|disease atlas|multi-omics atlas|atlas coverage",
                t,
                re.I,
            )
        )
        return dict(
            zh=zh,
            overview=overview,
            genes=genes,
            probes=probes[:3],
            accessions=acc[:3],
            diseases=ds[:3],
            programs=names,
            populations=pops,
            spatial=bool(re.search("空间|spatial|panck|CD45|组织定位", t, re.I)),
            methyl=bool(re.search("甲基|表观|methyl|epigen", t, re.I)),
            marker=bool(re.search("标记|标志|markers?", t, re.I)),
            design=bool(
                re.search("假说|假设|设计|验证|hypothes|design|investigate|test whether", t, re.I)
            ),
        )

    def scopes(self, p):
        for k in p["diseases"] or [""]:
            d = self.dx.get(k, {})
            rows = [
                x
                for x in self.cat["rows"]
                if (not k or d["disease_id"] in x["codes"])
                and (not p["accessions"] or x["project"].split("/")[-1].upper() in p["accessions"])
            ]
            s = [x for x in rows if x["sc"] is not None]
            yield d, rows, s

    def study(self, p):
        zh = p["zh"]
        if p["overview"] and not (p["diseases"] or p["programs"] or p["accessions"] or p["genes"]):
            counts = (
                sum(d["entries"] > 0 for d in self.cat["diseases"]),
                len(self.cat["rows"]),
                len(self.b.S),
                sum(t["n"] for t in self.b.S),
                len(self.programs),
            )
            yield item(
                "Catalogue",
                "HiMOHub",
                (
                    "平台收录 {} 种疾病与 {:,} 条检测记录，{} 个单细胞和单核项目共含 {:,} 条表达谱，提供 {} 个转录程序。"
                    if zh
                    else "The catalogue spans {} diseases and {:,} assay records, including {} atlas projects, {:,} profiles and {} transcriptional programs."
                ).format(*counts),
                "/statistics",
            )
        for d, rows, s in self.scopes(p):
            if not rows or not (p["accessions"] or d):
                continue
            if d:
                nd = sum(bool(self.b.S[x["sc"]]["contrasts"]) for x in s)
                label = d["disease"] if zh else d["label"]
                ids = ",".join(str(x["sc"]) for x in s)
                link = url(
                    "/datasets",
                    dx=d["disease_id"],
                    q=p["accessions"][0] if len(p["accessions"]) == 1 else "",
                )
                yield item(
                    "Catalogue",
                    label,
                    (
                        f"匹配 {len(rows)} 条检测记录，含 {len(s)} 个单细胞或单核项目，其中 {nd} 个有供者模型。"
                        if zh
                        else f"{len(rows)} assay records, {len(s)} single-cell or single-nucleus projects and {nd} projects with donor models."
                    ),
                    link,
                    assays=dict(collections.Counter(r["assay"] for r in rows)),
                )
            candidates = (
                rows
                if p["accessions"]
                else sorted(s, key=lambda x: -self.b.S[x["sc"]]["contrasts"])
            )
            if not p["accessions"] and (p["genes"] or p["programs"]) and not p["design"]:
                continue
            for x in candidates[: (4 if p["accessions"] else 2)]:
                title = x["project"] + " · " + x["assay"]
                txt = x["title"]
                if x["sc"] is not None:
                    a = self.b.S[x["sc"]]
                    txt += (
                        "。表达谱 {:,} 条，供者 ID {} 个，细胞类型 {} 种，供者级比较 {} 项。"
                        if zh
                        else ". {:,} profiles, {} donor IDs, {} cell types, {} donor contrasts."
                    ).format(a["n"], a["donors"], len(a["lineage"]), a["contrasts"])
                    u = url("/study", id=x["sc"])
                else:
                    u = url("/assay", idx=x["idx"])
                yield item("Study", title, txt, u, source=x["url"])

    def atlas(self, p):
        zh = p["zh"]
        for d, rows, s in self.scopes(p):
            if not s:
                continue
            ids = ",".join(str(x["sc"]) for x in s)
            for g in p["genes"]:
                groups = collections.defaultdict(list)
                for r in self.b.rows(dict(ids=ids, level="lineage", gene=g)):
                    if r["measured"] and (
                        not p["populations"] or r["population"] in p["populations"]
                    ):
                        groups[r["id"]].append(r)
                if not groups:
                    continue
                top = collections.Counter()
                for recs in groups.values():
                    mx = max(r["mean"] for r in recs)
                    leaders = [r for r in recs if r["mean"] == mx]
                    if mx > 0 and len(leaders) == 1 and len(recs) > 1:
                        top[leaders[0]["population"]] += 1
                summary = []
                for name in sorted(set(r["population"] for a in groups.values() for r in a)):
                    v = [r for a in groups.values() for r in a if r["population"] == name]
                    summary.append(
                        dict(
                            population=name,
                            projects=len(v),
                            median_detection_pct=round(statistics.median(r["pct"] for r in v), 3),
                            top_projects=top[name],
                            measured=sum(r["measured"] for r in v),
                        )
                    )
                summary.sort(
                    key=lambda r: (-r["top_projects"], -r["projects"], -r["median_detection_pct"])
                )
                t = summary[0]
                z = t["population"]
                title = (
                    g
                    + " · "
                    + (
                        d.get("disease" if zh else "label")
                        or (", ".join(p["accessions"]) or "Atlas")
                    )
                )
                comparable = sum(len(v) > 1 for v in groups.values())
                within = "所选" if p["populations"] else ""
                rank = "selected populations" if p["populations"] else "cell populations"
                if t["top_projects"]:
                    msg = (
                        f"在可比较至少两种{within}细胞类型的 {comparable} 个项目中，{z} 有 {t['top_projects']} 次在项目内的 {g} 平均表达量排名中单独居首。"
                        if zh
                        else f"{z} ranked first by mean {g} expression in {t['top_projects']} of {comparable} projects with at least two {rank} measured (unique positive maxima only). "
                    )
                else:
                    msg = ""
                msg += (
                    f"{t['projects']} 个项目测得该细胞群，项目内检出率的中位数为 {t['median_detection_pct']}%。"
                    if zh
                    else f"Median detection in {z} was {t['median_detection_pct']}% across {t['projects']} projects."
                )
                if zh and not top:
                    msg = z + "。" + msg
                if top and list(top.values()).count(max(top.values())) > 1:
                    msg += (
                        (" 并列首位的细胞群为 " if zh else " Tied for most first-place rankings: ")
                        + ", ".join(k for k, n in top.items() if n == max(top.values()))
                        + "."
                    )
                yield item(
                    "Atlas",
                    title,
                    msg,
                    url(
                        "/gene",
                        gene=g,
                        dx=d.get("disease_id", ""),
                        ids=ids if p["accessions"] else "",
                        view="dot",
                    ),
                    populations=summary,
                )
            if p["marker"] and p["populations"] and not p["genes"]:
                import sc_service30

                for pop in p["populations"]:
                    pick = [a for a in s if pop in self.b.S[a["sc"]]["lineage"]]
                    for x in pick[:2]:
                        i = x["sc"]
                        r = sc_service30.query(
                            dict(
                                view="markers",
                                id=str(i),
                                group="lineage",
                                index=str(self.b.S[i]["lineage"].index(pop)),
                                limit="5",
                                direction="up",
                                sort="score",
                            )
                        )
                        names = [a["gene"] for a in r["rows"]]
                        if names:
                            yield item(
                                "Markers",
                                x["project"] + " · " + pop,
                                (
                                    "按标记分数排序，前列基因包括 "
                                    if zh
                                    else "Leading markers by score include "
                                )
                                + ", ".join(names),
                                url(
                                    "/study",
                                    id=i,
                                    tab="markers",
                                    group="lineage",
                                    index=self.b.S[i]["lineage"].index(pop),
                                ),
                            )

    def arrays(self, p):
        if not p["accessions"]:
            return
        import array59, cached46, arrays65

        seen = set()
        for _, rows, _ in self.scopes(p):
            keys = {r["idx"] for r in rows if r["assay"] == "Microarray"}
            for k, r in array59.ARRAYS.items():
                if r["idx"] not in keys or r["model"] or k in seen:
                    continue
                seen.add(k)
                link = url("/assay", idx=r["idx"], key=k, mode="expression")
                zh = p["zh"]
                if k in arrays65.NATIVE:
                    a = arrays65.NATIVE[k]
                    msg = f"{a['target_kind']} · {a['targets_named']:,} / {r['features']:,} " + (
                        "行有原生靶标名，保留探针级检验。"
                        if zh
                        else "rows have target labels. Tests are probe-based."
                    )
                else:
                    msg = (
                        f"{r['features']:,} 个原始特征中 {r['mapped_probes']:,} 个对应 {r['mapped_genes']:,} 个基因。"
                        if zh
                        else f"{r['mapped_probes']:,} of {r['features']:,} features map to {r['mapped_genes']:,} genes. "
                    )
                if (p["probes"] or p["genes"]) and r["mapped_genes"]:
                    _, identifiers, symbols = cached46.svc.bulk.matrix(k)
                    byid = {v.upper(): j for j, v in enumerate(identifiers)}
                    for token in p["probes"]:
                        j = byid.get(token.upper())
                        if j is None:
                            msg += token + (
                                " 未命中该矩阵。" if zh else " is absent from this matrix. "
                            )
                            continue
                        msg += (
                            str(identifiers[j])
                            + " → "
                            + (symbols[j] or ("无唯一映射" if zh else "unmapped"))
                            + ". "
                        )
                        link = url(
                            "/assay",
                            idx=r["idx"],
                            key=k,
                            mode="expression",
                            gene=symbols[j] or identifiers[j],
                        )
                    for g in p["genes"]:
                        ids = [identifiers[j] for j, z in enumerate(symbols) if z.upper() == g]
                        if not ids:
                            msg += g + (
                                " 未命中映射表。" if zh else " is absent from the mapping. "
                            )
                            continue
                        msg += (
                            g + " ← " + ", ".join(ids[:6]) + (" …" if len(ids) > 6 else "") + ". "
                        )
                        link = url("/assay", idx=r["idx"], key=k, mode="expression", gene=g)
                yield item("Microarray", r["project"] + " · " + r["platform"], msg, link, key=k)

    def donors(self, p):
        zh = p["zh"]
        for g in p["genes"]:
            models = version15.effects(g)["rows"]
            for d, _, s in self.scopes(p):
                entries = {x["project"]: x for x in s}
                matches = [
                    r
                    for r in models
                    if r["project"] in entries
                    and (not p["populations"] or r["label"] in p["populations"])
                ]
                # A project can cover several diagnoses. Retain its exact contrast and tissue.
                if d:
                    key = next(k for k, v in self.dx.items() if v == d)
                    matches = [
                        r
                        for r in matches
                        if len(entries[r["project"]]["codes"]) == 1
                        or any(match(r["case"], a) for a in [d["label"], key, *SYN.get(key, [])])
                    ]
                chosen = sorted(
                    matches,
                    key=lambda x: (
                        x["tier"] != "Primary",
                        x["level"] != "all",
                        -x["n_donors"],
                        x["project"],
                        x["key"],
                    ),
                )
                by_project = {}
                for r in chosen:
                    by_project.setdefault(r["project"], r)
                for t in list(by_project.values())[:2]:
                    u = url("/gene", view="donor", gene=g, ids=entries[t["project"]]["sc"])
                    name = t["project"].split("/")[-1]
                    unit = ("对" if zh else " pairs") if t["paired"] else ""
                    counts = (
                        str(t["n_case"]) + unit if t["paired"] else f"{t['n_case']} vs {t['n_ref']}"
                    )
                    msg = (
                        f"{t['case']} − {t['ref']} · {t['tissue']} · {t['label']} · "
                        + ("供者 " if zh else "donors ")
                        + counts
                        + f". log₂FC = {t['effect']:.3f} (95% CI {t['lo']:.3f} – {t['hi']:.3f}), BH q = {fmt(t['q'])}."
                    )
                    yield item(
                        "Donor model",
                        g + " · " + name,
                        msg,
                        u,
                        model=t,
                        matching_models=len(matches),
                        matching_projects=len(by_project),
                    )

    def programs_for(self, p):
        zh = p["zh"]
        if p["accessions"] and any(not self.index.get(a) for a in p["accessions"]):
            return
        for name in p["programs"]:
            a = self.programs[name]
            link = url("/replication", tab="catalog", program=name)
            t = next((x for x in a["rna"] if x["cluster"] == "Total"), None)
            msg = (
                (
                    f"包含 {len(a['genes'])} 个基因，包括 "
                    if zh
                    else f"{len(a['genes'])} genes, including "
                )
                + ", ".join(a["genes"][:6])
                + "."
            )
            if t:
                msg += (
                    (" 跨疾病汇总，病例减对照" if zh else " Across diseases, case minus control")
                    + f" (n = {t['sources']} "
                    + ("个来源" if zh else "sources")
                    + f"), Δ log₂(CPM + 1) = {t['mean']:.3f}, BH q = {fmt(t['q'])}."
                )
            yield item("Program", name, msg, link, genes=a["genes"], pooled=t)
            if p["methyl"]:
                for d, rows, _ in self.scopes(p):
                    projects = {r["project"].split("/")[-1] for r in rows}
                    eligible = [
                        r
                        for r in a["dna"]
                        if r["gse"] in projects
                        and (
                            not d
                            or any(
                                match(r["case"], kw)
                                for key in p["diseases"]
                                if self.dx[key] == d
                                for kw in [d["label"], key, *SYN.get(key, [])]
                            )
                        )
                    ]
                    for r in sorted(eligible, key=lambda t: -(t["n_case"] + t["n_ref"]))[:4]:
                        yield item(
                            "Methylation",
                            name + " · " + r["gse"],
                            f"{r['case']} − {r['reference']} · {r['tissue']} · n = {r['n_case']} vs {r['n_ref']}. Δ {r['scale']} = {r['effect']:.4g}, BH q = {fmt(r['q'])}.",
                            link,
                            contrast=r,
                        )
        if p["spatial"]:
            for d, rows, _ in self.scopes(p):
                projects = {r["project"].split("/")[-1] for r in rows}
                for t in self.ev["spatial"]:
                    if (
                        (d and t["tissue"] == "Mixed colon")
                        or t["project"] not in projects
                        or (p["genes"] and t["test"] not in p["genes"])
                    ):
                        continue
                    if not p["genes"] and "S100 inflammatory response" not in p["programs"]:
                        continue
                    msg = (
                        (
                            "相对其他 S100 程序转录本的区室比值比"
                            if zh
                            else "Compartment odds ratio relative to other S100 program transcripts"
                        )
                        + f" (PanCK-high vs CD45-high) = {t['odds_ratio']:.3g}, n = {t['n']}, BH q = {fmt(t['q'])}."
                    )
                    yield item(
                        "Spatial RNA",
                        t["test"] + " · " + t["tissue"] + " · " + t["project"],
                        msg,
                        "/replication?tab=spatial",
                        comparison=t,
                    )

    def literature_terms(self, p):
        # Only public catalogue terms may leave this process. No user-provided prose.
        if any(not self.index.get(a) for a in p["accessions"]):
            return ""
        keys = [
            self.index[a][0]["project"].split("/")[-1] for a in p["accessions"] if self.index[a]
        ]
        dx = [self.dx[a]["label"] for a in p["diseases"]]
        elements = p["genes"][:2] or p["programs"][:1] or keys[:1] or p["populations"][:1]
        if not dx and not elements:
            return "human inflammatory disease single cell atlas" if p["overview"] else ""
        if not dx and keys and p["genes"]:
            elements = elements + keys[:1]
        terms = (
            elements
            + dx
            + (
                ["methylation"]
                if p["methyl"]
                else ["spatial transcriptomics"]
                if p["spatial"]
                else []
            )
        )
        return " ".join(
            t for t in script(" ".join(terms)).split() if t.lower() not in ("and", "or", "not")
        )[:180]

    def curated(self, p, q):
        # Submit only explicit supported aggregate questions to the existing validated tools.
        if p["accessions"] or p["diseases"] or p["genes"]:
            return
        if not re.search(
            "coordinat|协同|跨谱系|regional injury|损伤|gut.*blood|blood.*gut|血肠|肠血|AUROC|留一",
            q,
            re.I,
        ):
            return
        from rules import choose

        for step in choose(q):
            tool = step["tool"]
            if tool not in ("coordination", "injury", "blood", "clinical"):
                continue
            if tool == "clinical" and not re.search("S100|MSCCR", q, re.I):
                continue
            try:
                _, results = self.old.science.runplan([step])
            except (KeyError, ValueError):
                continue
            for t in results:
                tag = step.get("axis", step.get("program", "MSCCR S100A8/A9"))
                if tool == "blood":
                    msg = f"MSCCR · Gut vs blood · n = {t['people']}, ρ = {t['rho']:.3f}, BH q = {fmt(t['q'])}."
                if tool == "injury":
                    msg = " · ".join(
                        f"{k} n = {t[k]['people']}, β = {t[k]['beta']:.3f}, BH q = {fmt(t[k]['q'])}"
                        for k in ("IBDome", "MSCCR")
                    )
                if tool == "coordination":
                    msg = (
                        f"Held-out sources = {t['sources']}, mean r = {t['mean']:.3f}, BH q = {fmt(t['q'])}."
                        + (" Omitted " + t["omit"] if t["omit"] else "")
                    )
                if tool == "clinical":
                    msg = f"{t['scope']} · n = {t['people']} · AUROC tissue {t['tissue']:.3f} vs blood {t['blood']:.3f}, BH q = {fmt(t['q'])}."
                yield item(
                    "Curated analysis",
                    tag + " · " + tool,
                    msg,
                    "/validation28",
                    table=self.old.science.sources[tool],
                    result=t,
                )
