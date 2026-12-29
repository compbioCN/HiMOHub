"""Retrieve exact study, expression, donor and assay evidence for HiMOAgent.

All cells, summaries and subtype groups are read through the active Step 67
services. Filters added here are local to a request, never free-form query
terms forwarded to a literature service.
"""

from collections import Counter, defaultdict
from copy import copy
import re
from statistics import median

import numpy as np

from context66 import CELLS as CELL_QUERY, resolve as resolve66
from evidence65 import Evidence, SYN, match, item, url, unique, fmt, version15


class Scope(dict):
    """Keep the existing chat protocol while carrying validated local filters."""

    tissues = ()
    subtypes = ()
    assays = ()
    platforms = ()
    want_donor = False
    recommend = False
    healthy = False
    treatment = False
    controls = False
    fine = False
    treatment_day = None
    unsupported_disease = ""


# First pattern matches the question, second matches the stored specimen name.
TISSUES = {
    "Skin": (r"皮肤|皮损|皮疹|\bskin\b|\bcutaneous\b", r"skin|epiderm|dermis"),
    "Blood": (
        r"血液|全血|外周血|血中|血里|\b(?:blood|PBMCs?)\b",
        r"\bblood\b|PBMC|\bPBL\b|white blood cells",
    ),
    "PBMC": (r"\bPBMCs?\b|外周血单个核", r"PBMC|peripheral blood mononuclear"),
    "Colon": (r"结肠(?!炎)|\b(?:colon|colonic)\b", r"colon|UBERON_0000059"),
    "Rectum": (r"直肠|\b(?:rectum|rectal)\b", r"rectum|rectal"),
    "Ileum": (r"回肠|\b(?:ileum|ileal)\b", r"ileum|ileal"),
    "Gut": (
        r"肠道|肠[黏粘]膜|肠组织|\b(?:gut|intestin(?:e|al))\b",
        r"colon|rectum|rectal|ileum|ileal|intestin|caecum|duoden|UBERON_000(?:0059|2108)",
    ),
    "Lung": (
        r"肺(?:部|组织|内|里|中|泡)|(?<!阻)肺(?=和|、|与|的|有|是|上皮|[?？。 ]|$)|\blungs?\b|pulmonary tissue",
        r"lung|alveol|parenchyma",
    ),
    "Airway": (r"气道|支气管|\bairway|\bbronch", r"airway|bronch"),
    "Gingiva": (r"牙龈(?!炎)|\bgingiva(?:l)?\b", r"gingiva"),
    "Periodontium": (r"牙周组织|\bperiodontal tissues?\b", r"periodontal"),
    "Muscle": (r"骨骼肌|\bskeletal muscle\b", r"skeletal muscle"),
    "Oral mucosa": (r"口腔[黏粘]膜(?!下)|\boral mucosa", r"oral.mucosa|buccal.mucosa"),
    "Synovium": (
        r"滑膜|\bsynovium|\bsynovial (?:membrane|tissue)",
        r"synovium|synovial.membrane|synovial.tissue",
    ),
    "Synovial fluid": (r"滑液|关节液|\bsynovial fluid", r"synov[i]?al.fluid"),
    "Brain": (r"脑(?:组织|中|内|部)|\bbrain\b", r"brain|cortex|gyrus"),
    "Kidney": (r"肾(?:组织|脏|内|中)|\bkidney\b|\brenal\b", r"kidney|renal"),
    "Liver": (r"肝(?:组织|脏|内|中)|\bliver\b|\bhepatic\b", r"liver|hepatic"),
}
ASSAYS = {
    "sc/snRNA": r"单细胞|单核测序|单核转录|sc[ -]?RNA|sn[ -]?RNA|single[ -](?:cell|nucleus)",
    "Bulk RNA": r"bulk[ -]?RNA|群体转录组",
    "Microarray": r"microarray|表达芯片|基因芯片",
    "DNA methylation": r"甲基化|methylation",
    "Spatial RNA": r"空间(?:组学|转录)|spatial (?:RNA|transcript|omics)",
    "Proteomics": r"蛋白质?组|proteomics",
    "ATAC": r"ATAC",
    "16S": r"16S",
    "GWAS": r"GWAS|全基因组关联",
    "Metabolomics": r"metabolomics|代谢组",
}
CELLS = {
    "Neurons": r"神经元|\bneurons?\b",
    "Oligodendrocytes": r"少突胶质细胞(?!前体)|\boligodendrocytes?\b",
    "Oligodendrocyte precursors": r"少突胶质(?:细胞)?前体|\bOPCs?\b",
    "Mural cells": r"血管壁细胞|周细胞",
    "Astrocytes": r"星形胶质细胞|\bastrocyte\b",
    "Microglia": r"小胶质细胞",
    "Hepatocytes": r"肝细胞|\bhepatocyte\b",
    "Adipocytes": r"脂肪细胞|\badipocyte\b",
    "Mast cells": r"肥大细胞|\bmast cell\b",
    "Platelets / megakaryocytes": r"血小板|巨核细胞|\b(?:platelets?|megakaryocytes?)\b",
    "Melanocytes": r"黑色素细胞|\bmelanocyte\b",
    "Eosinophils": r"嗜酸(?:性粒)?细胞|\beosinophil\b",
    "Innate lymphoid cells": r"(?:先天|固有)淋巴细胞|\bILCs?\b",
    "Erythroid cells": r"红细胞|红系细胞|\berythrocytes?\b",
    "Chondrocytes": r"软骨细胞",
    "Mesothelial cells": r"间皮细胞",
    "Basophils": r"嗜碱(?:性粒)?细胞",
    "Cholangiocytes": r"胆管细胞",
    "Cardiomyocytes": r"心肌细胞",
    "Stellate cells": r"星状细胞",
    "Odontoblasts": r"成牙本质细胞",
    "Natural killer cells": r"NK\s*(?:细胞|cells?)",
    "Dendritic cells": r"(?<![a-z])DCs?(?![a-z])",
    "Epithelial cells": r"上皮(?!样)",
    "Endothelial cells": r"内皮(?!样)",
    "B cells": r"B\s*淋巴细胞",
    "T cells": r"T\s*淋巴细胞",
}
SUBTYPES = [
    (r"调节性?\s*T|(?<![a-z])T[ -]?regs?(?![a-z])|regulatory T", r"regulatory .*T cells"),
    (r"CD4\s*\+?\s*T(?:[ -]?cells?|细胞)?", r"\bCD4 T cells"),
    (r"CD8\s*\+?\s*T(?:[ -]?cells?|细胞)?", r"\bCD8 T cells"),
    (r"角质形成细胞|角朊细胞|keratinocytes?", r"keratinocytes"),
    (r"(?<![a-z])macrophages?(?![a-z])|巨噬细胞", r"macrophages"),
    (r"(?<![a-z])monocytes?(?![a-z])|(?<!个核)单核细胞", r"monocytes"),
]
DX_ALIASES = {
    "PsO": (r"psoriatic (?:skin|lesions?)", "psoriatic skin"),
    "SjD": (r"干燥综合征|sj[oö]gren.?s? (?:syndrome|disease)", "Sjögren disease"),
    "AtD": (r"特应性?皮炎|异位性皮炎", "atopic dermatitis"),
    "COPD": (r"慢阻肺|慢性阻塞性肺病|chronic obstructive pulmonary disease", "COPD"),
    "RA": (r"类风关|类风湿|rheumatoid arthritis", "rheumatoid arthritis"),
    "SLE": (r"红斑狼疮|系统性狼疮", "systemic lupus erythematosus"),
    "UC": (r"溃疡性结肠炎|溃结|溃疡性肠炎", "ulcerative colitis"),
    "T2D": (r"(?:2|II|二)\s*型糖尿病|T2DM|type[ -]?(?:2|II) diabetes", "type 2 diabetes"),
    "Perio": (r"牙周病|牙周炎|periodontal disease", "periodontitis"),
    "CD": (r"克罗(?:恩|氏)病|crohn[’\x27]?s? disease", "Crohn disease"),
    "LN": (r"狼疮肾炎|狼疮肾", "lupus nephritis"),
    "IgAN": (r"IgA\s*肾病", "IgA nephropathy"),
    "CRS": (r"慢性鼻窦炎|chronic rhinosinusitis", "rhinosinusitis"),
}
FOLLOWUP = re.compile(
    r"简短|简洁|一句话|说重点|只说结果|只看|讲详细|brief(?:er|ly)|shorter|summari[sz]e|in one sentence",
    re.I,
)
OTHER_DISEASE = re.compile(
    r"换(?:一)?(?:个|种)?(?:别的|其他)?疾病|换(?:一)?[个种]病|(?:another|a different|change(?: the)?) (?:disease|condition)",
    re.I,
)
TISSUE_ONLY = re.compile(
    r"\s*(?:只看)?(?:皮肤|结肠|滑膜|血液|外周血|肠道|血中|肺部|回肠|skin|colon|blood|gut|lung|ileum)[?？!！。. ]*",
    re.I,
)
BRIEF_TASK = re.compile(
    r"上调|下调|升高|降低|对照|显著|有(没有)?差异|有(没有)?变化|和健康|\b(?:control[s]?|healthy|up[ -]?regulated|down[ -]?regulated|higher|lower|increased|decreased|elevated|significant)\b",
    re.I,
)


def _matches_tissue(p, tissue):
    return not p.tissues or any(re.search(TISSUES[k][1], tissue, re.I) for k in p.tissues)


def resolve(engine, question, history):
    """Keep tissue and subtype on a follow-up, never across a reset or new disease."""
    concise = FOLLOWUP.search(question)
    text = question
    answering = bool(history and OTHER_DISEASE.search(history[-1].get("question", "")))
    if history and (
        answering
        or concise
        or TISSUE_ONLY.fullmatch(question)
        or BRIEF_TASK.search(question)
        or OTHER_DISEASE.search(question)
    ):
        explicit = engine.route(question)
        bare = not any(
            explicit[k]
            for k in (
                "accessions",
                "diseases",
                "programs",
                "genes",
                "populations",
                "probes",
                "overview",
            )
        )
        answering = (
            answering
            and explicit["diseases"]
            and len(question.strip()) < 32
            and not any(
                explicit[k]
                for k in ("accessions", "programs", "genes", "populations", "probes", "overview")
            )
        )
    else:
        bare = False
    if bare or answering:
        text = ("继续 " if re.search("[\u3400-\u9fff]", question) else "continue ") + question
    p, info = resolve66(engine, text, history)
    if not isinstance(p, Scope):
        return p, info
    if p.unsupported_disease:
        info.update(unsupported_disease=p.unsupported_disease, intent="", reset=True)
        return p, info
    donor = p.want_donor and not CELL_QUERY.search(question)
    if donor:
        info["intent"] = "donor"
    if OTHER_DISEASE.search(question) and (not p["diseases"] or "diseases" in info["inherited"]):
        p["diseases"] = []
        p["accessions"] = []
        info.update(
            missing_disease=True,
            intent="",
            topic=" · ".join(p["genes"] + p["programs"] + p["populations"]),
        )
        info["inherited"] = [k for k in info["inherited"] if k not in ("diseases", "accessions")]
        return p, info
    if not info.get("from_turn"):
        return p, info
    pos = info["from_turn"]
    rows = history[-100:]
    h = rows[pos - 1]
    # A request for shorter wording can repeat any number of times. Look at
    # prior *questions* until the last substantive one in the same segment.
    while (
        pos > 1
        and not h.get("reset")
        and FOLLOWUP.search(h.get("question", "") or "")
        and not re.search("只看", h.get("question", ""))
    ):
        pos -= 1
        h = rows[pos - 1]
    old = engine.route(h.get("question", "") or "")
    inherited = set(info["inherited"])
    # Local filters are intentionally absent from the serialized scope. Recover
    # only from user questions in the same topic, never from rendered replies.
    prior = h
    replay = {}
    for previous in reversed(rows[: pos - 1]):
        if prior.get("reset") or not isinstance(previous, dict):
            break
        old_text = prior.get("question", "") or ""
        if not (
            BRIEF_TASK.search(old_text)
            or re.search(r"继续|呢|\b(?:continue|what about|and in)\b", old_text, re.I)
        ):
            break
        previous_scope = previous.get("scope") or {}
        if not isinstance(previous_scope, dict):
            break
        if any(
            previous_scope.get(k) and previous_scope.get(k) != p[k]
            for k in ("diseases", "accessions", "populations")
        ):
            break
        prior = previous
        text = previous.get("question", "") or ""
        if text not in replay:
            replay[text] = engine.route(text)
        prev = replay[text]
        if not old.tissues and not re.search("所有组织|任意组织|all tissues", old_text, re.I):
            old.tissues = prev.tissues
        if not old["populations"] and prev["populations"]:
            old.subtypes = prev.subtypes
            old.fine = prev.fine
        if old.want_donor and prev.want_donor and not (old.controls or old.treatment):
            old.healthy, old.controls, old.treatment, old.treatment_day = (
                prev.healthy,
                prev.controls,
                prev.treatment,
                prev.treatment_day,
            )
        if prev["diseases"] or prev["accessions"]:
            break
    if (
        not p.tissues
        and not re.search("所有组织|任意组织|all tissues", question, re.I)
        and (
            ("diseases" in inherited or not p["diseases"])
            and ("accessions" in inherited or not p["accessions"])
        )
    ):
        p.tissues = old.tissues
    if "populations" in inherited:
        p.subtypes = old.subtypes
        p.fine = old.fine
    if (
        not p["genes"]
        and not p["accessions"]
        and not p.platforms
        and "diseases" in inherited
        and not p.assays
    ):
        p.assays = old.assays
    if concise and bare:
        for attr in (
            "healthy",
            "controls",
            "want_donor",
            "treatment",
            "treatment_day",
            "recommend",
            "assays",
        ):
            setattr(p, attr, getattr(old, attr))
        if not p["probes"] and "accessions" in inherited and not p["genes"]:
            p["probes"] = old["probes"]
    elif (
        old.want_donor
        and not (p.controls or p.treatment)
        and not CELL_QUERY.search(question)
        and not (p["spatial"] or p["methyl"] or p["marker"] or p["design"] or p.recommend)
        and "genes" in inherited
        and not re.search(r"表达量|检出率|detection|expression level", question, re.I)
    ):
        for attr in ("healthy", "controls", "want_donor", "treatment", "treatment_day"):
            setattr(p, attr, getattr(old, attr))
    if p.want_donor and not CELL_QUERY.search(question):
        info["intent"] = "donor"
    return p, info


class Evidence68(Evidence):
    def __init__(self, b, cat, metadata, old):
        super().__init__(b, cat, metadata, old)
        self.specimen = defaultdict(set)
        for program in self.programs.values():
            for r in program["dna"]:
                self.specimen[r["gse"], "DNA methylation"].add(r["tissue"])
        for r in self.ev["spatial"]:
            self.specimen[r["project"], "Spatial RNA"].add(r["tissue"])

    def route(self, q):
        # Require alphanumeric boundaries rather than Unicode word boundaries at
        # language changes, e.g. "皮肤S100A8" and "UC中PBMC表达".
        t = re.sub(
            r"(?<=[a-z0-9])(?=[\u3400-\u9fff])|(?<=[\u3400-\u9fff])(?=[a-z0-9])", " ", q, flags=re.I
        )
        t = re.sub(r"\bIL[ -]?1[ -]?β", "IL1B", t, flags=re.I)
        t = re.sub(r"\bIL[ -]?1[ -]?α", "IL1A", t, flags=re.I)
        t = re.sub(r"\bIL[ -](\d+[a-z]?)\b", r"IL\1", t, flags=re.I)
        t = re.sub(r"(?i)TNF[ -]?(?:alpha|α)", "TNF", t)
        t = re.sub(r"(?i)IFN[ -]?(?:gamma|γ)", "IFNG", t)
        t = re.sub(r"(?i)IFN[ -]?(?:beta|β)", "IFNB1", t)
        t = re.sub(r"(?i)TGF[ -]?(?:beta|β)1", "TGFB1", t)
        t = re.sub(r"(?i)S100A8\s*[/／]\s*(?:S100)?A?9(?!\d)", "S100A8 S100A9", t)
        t = re.sub(
            r"(?i)\b([a-z][a-z0-9]+)[-‐](?:positive|high|expressing|associated)\b", r"\1 ", t
        )

        # The portal abbreviates UUIDs to eight characters. Resolve only unique
        # catalogue prefixes and never interpret a complete UUID as a prefix.
        def expand_uuid(m):
            prefix = m[1].upper() + "-"
            hits = [k for k in self.index if k.startswith(prefix)]
            if len(hits) == 1:
                return hits[0]
            return m[0]

        t = re.sub(r"(?<![A-Za-z0-9])([0-9a-fA-F]{8})(?![a-zA-Z0-9-])", expand_uuid, t)
        # Avoid interpreting lineage qualifiers or subtype names as requested genes.
        lower = t.lower()
        exact = [name for name in self.cat["subtypes"] if name.lower() in lower and match(t, name)]
        query = t
        for key in exact:
            query = re.sub(re.escape(key), " ", query, flags=re.I)
        query = re.sub(r"(?i)\bCD[48]\s*\+?\s*(?=T(?:[ -]?cells?)?\b|T细胞)", " ", query)
        query = re.sub(
            r"(?i)\b(?:tnf|xist|icam1|vegfa|il6|ifng|stat1)\b", lambda m: m[0].upper(), query
        )
        p = Scope(super().route(query))
        extras = re.findall(
            r"(?<![a-zA-Z0-9])(?:E-GEAD-\d+|S-BIAD\d+|GCST\d+|MTBLS\d+|ST\d{6})(?![a-zA-Z0-9])",
            query,
            re.I,
        )
        extras += re.findall(r"(?i)(?:CELLxGENE|HCA)[\s/-]+([0-9a-f]{8})(?![a-z0-9-])", query)
        p["accessions"] = unique([*p["accessions"], *(k.upper() for k in extras)])[:3]
        for key, (pattern, _) in DX_ALIASES.items():
            if re.search(pattern, q, re.I) and key not in p["diseases"]:
                p["diseases"].append(key)
        # Type 2 is the only diabetes entry. Label this restriction explicitly
        # in all returned cards, and never match type 1 or gestational diabetes.
        if "T2D" not in p["diseases"]:
            if re.search(r"(?:1|I|一)\s*型糖尿病|type[ -]?(?:1|I) diabetes|T1DM?", q, re.I):
                p.unsupported_disease = "1 型糖尿病" if p["zh"] else "Type 1 diabetes"
            elif re.search(r"妊娠(?:期)?糖尿病|gestational diabetes", q, re.I):
                p.unsupported_disease = "妊娠期糖尿病" if p["zh"] else "Gestational diabetes"
            elif re.search(r"(?<!继发性)糖尿病|\bdiabetes\b", q, re.I):
                p["diseases"].append("T2D")
        if (
            "PD" in p["diseases"]
            and "Perio" in p["diseases"]
            and not re.search("帕金森|parkinson", q, re.I)
        ):
            p["diseases"].remove("PD")
        if (
            "LN" in p["diseases"]
            and "SLE" in p["diseases"]
            and not re.search(r"(?i)SLE|系统性红斑狼疮|systemic lupus", q)
        ):
            p["diseases"].remove("SLE")
        if (
            "AtD" in p["diseases"]
            and "AD" in p["diseases"]
            and not re.search("阿尔茨|alzheimer", q, re.I)
        ):
            p["diseases"].remove("AD")
        if (
            "Apical" in p["diseases"]
            and "Perio" in p["diseases"]
            and not re.search("牙周炎|(?<!apical )periodontitis", q, re.I)
        ):
            p["diseases"].remove("Perio")
        if len(p["diseases"]) > 1:

            def position(key):
                d = self.dx[key]
                names = [key, d["label"], d["disease"], *SYN.get(key, [])]
                hits = [m.start() for term in names if (m := match(t, term))]
                if key in DX_ALIASES and (m := re.search(DX_ALIASES[key][0], t, re.I)):
                    hits.append(m.start())
                return min(hits, default=len(t))

            p["diseases"].sort(key=position)
        p["diseases"] = p["diseases"][:3]
        p.tissues = tuple(k for k, (pattern, _) in TISSUES.items() if re.search(pattern, t, re.I))
        if (
            "PBMC" in p.tissues
            and "Blood" in p.tissues
            and not re.search(r"全血|whole blood", q, re.I)
        ):
            p.tissues = tuple(x for x in p.tissues if x != "Blood")
        p.assays = tuple(k for k, v in ASSAYS.items() if re.search(v, t, re.I))
        p.platforms = tuple(
            unique(re.findall(r"(?<![a-zA-Z0-9])GPL[0-9]+(?![a-zA-Z0-9])", t.upper()))[:3]
        )
        p.want_donor = bool(
            BRIEF_TASK.search(t)
            or re.search(
                r"供者|供体|差异|donor|up[ -]?regulat|down[ -]?regulat|elevat|increas|decreas|differential|control|significant",
                t,
                re.I,
            )
        )
        p.healthy = bool(re.search(r"健康|healthy", t, re.I))
        p.controls = p.healthy or bool(re.search(r"对照|controls?", t, re.I))
        p.treatment = bool(
            re.search(r"治疗前后|治疗后|治疗应答|治疗效果|treatment|pre[- ]?post|baseline", t, re.I)
        )
        day = re.search(r"(?:第\s*(\d+)\s*天|\bday\s*(\d+)\b)", t, re.I)
        if day:
            p.treatment_day = day[1] or day[2]
            p.treatment = True
        p.want_donor |= p.treatment or p.healthy
        p.recommend = bool(
            re.search(
                r"推荐|哪些(?:数据|队列|研究|项目)|有哪些.*(?:数据|队列|样本|项目)|数据集|recommend|datasets?|which (?:cohorts?|studies|projects?)",
                t,
                re.I,
            )
        )
        pops = p["populations"] + [k for k, pat in CELLS.items() if re.search(pat, t, re.I)]
        if not exact:
            selectors = [selector for pat, selector in SUBTYPES if re.search(pat, t, re.I)]
            if "macrophages" in selectors and "monocytes" in selectors:
                selectors = [x for x in selectors if x not in ("macrophages", "monocytes")]
            if "regulatory .*T cells" in selectors:
                selectors = [x for x in selectors if x != r"\bCD4 T cells"]
            if "macrophages" in selectors and re.search(r"肺泡巨噬|alveolar macrophage", t, re.I):
                selectors = ["alveolar macrophages" if x == "macrophages" else x for x in selectors]
            exact = [
                k for k in self.cat["subtypes"] if any(re.search(pat, k, re.I) for pat in selectors)
            ]
        p.subtypes = tuple(exact)
        p.fine = bool(exact or re.search("亚群|亚型|subtypes?|subpopulations?", t, re.I))
        pops.extend(self.cat["subtypes"][name] for name in p.subtypes)
        p["populations"] = unique(k for k in pops if k in self.cat["lineages"])[:3]
        if p.tissues and not any(
            p[k]
            for k in (
                "accessions",
                "diseases",
                "genes",
                "programs",
                "populations",
                "probes",
                "spatial",
                "methyl",
            )
        ):
            p.recommend = True
        if re.search(r"CD45", q, re.I) and not re.search(
            "空间|spatial|panck|组织定位|共定位", q, re.I
        ):
            p["spatial"] = False
            if not p["marker"] and not p["genes"] and "PTPRC" in self.gset:
                p["genes"] = unique([*p["genes"], "PTPRC"])[:3]
        return p

    def _sc(self, p, studies):
        return [
            x for x in studies if any(_matches_tissue(p, t) for t in self.b.S[x["sc"]]["tissue"])
        ]

    def _pop(self, p, label):
        if p.subtypes:
            return label in p.subtypes or (
                self.cat["subtypes"].get(label) in p["populations"]
                and self.cat["subtypes"].get(label)
                not in {self.cat["subtypes"][k] for k in p.subtypes}
            )
        return not p["populations"] or self.cat["subtypes"].get(label, label) in p["populations"]

    def _contrast(self, p, d, study, r):
        """Match the actual donor arms, not just the disease tag of a study."""
        if not _matches_tissue(p, r["tissue"]):
            return False
        if p.healthy and not re.search("healthy", r["ref"], re.I):
            return False
        if p.controls and not re.search("healthy|control|normal", r["ref"], re.I):
            return False
        treatment = bool(
            re.search(r"post|treatment|(?:week|day|month) \d+|\b(?:D28|M3)\b", r["case"], re.I)
        )
        if p.treatment and not treatment:
            return False
        if p.treatment_day and not re.search(
            r"\bD(?:ay )?" + p.treatment_day + r"\b", r["case"], re.I
        ):
            return False
        if not d:
            if p["accessions"] or p.treatment:
                return True
            return bool(re.search("healthy|control|normal", r["ref"], re.I))
        key = next(k for k, v in self.dx.items() if v == d)
        names = [d["label"], key, *SYN.get(key, [])]
        if key in DX_ALIASES:
            names.append(DX_ALIASES[key][1])
        if key == "CD":
            names.append("Crohn's Disease")
        if key == "Perio" and study["project"] == "GEO/GSE244515":
            names += ["PD", "PDDM"]
        if any(match(r["case"], name) for name in names):
            return not treatment or p.treatment or bool(p["accessions"])
        # A contrast in a multi-disease project must identify its diagnosis.
        return len(study["codes"]) == 1 and (p.treatment or bool(p["accessions"]))

    @staticmethod
    def _rank(r):
        # No ranking by magnitude, sign, P or q.
        ref = r["ref"].lower()
        control = 0 if "healthy" in ref else 1 if "control" in ref or "normal" in ref else 2
        return (
            control,
            r.get("level", "all") != "all",
            r["tier"] not in ("Primary", "Step 9"),
            r.get("small", False),
            -min(r["n_case"], r["n_ref"]),
            -r["n_donors"],
            r["key"],
        )

    def study(self, p):
        from differential import service as de

        if p.unsupported_disease:
            return
        zh = p["zh"]
        if (
            p["overview"]
            and not any(
                p[k] for k in ("diseases", "accessions", "genes", "programs", "populations")
            )
            and not p.assays
            and not p.tissues
        ):
            card = next(super().study(p))
            card.update(
                sc=len(self.b.S),
                models=sum(bool(a["contrasts"]) for a in self.b.S),
                profiles=sum(a["n"] for a in self.b.S),
                assays=dict(Counter(x["assay"] for x in self.cat["rows"])),
            )
            yield card
            return
        if not (p["accessions"] or p["diseases"] or p.recommend or p.assays):
            return
        de_projects = de.getdata()["projects"]
        for d, rows, sc in self.scopes(p):
            if not rows:
                continue
            label = d.get("disease" if zh else "label", "")
            if p.tissues and not p["accessions"]:

                def include(x):
                    if x["sc"] is not None:
                        return any(_matches_tissue(p, t) for t in self.b.S[x["sc"]]["tissue"])
                    key = (x["project"].split("/")[-1], x["assay"])
                    tissue = self.metadata.get(str(x["idx"]), {}).get("tissue", "")
                    return _matches_tissue(p, tissue) or any(
                        _matches_tissue(p, t) for t in self.specimen.get(key, ())
                    )

                rows = [x for x in rows if include(x)]
            if p.assays and not p["accessions"]:
                rows = [x for x in rows if x["assay"] in p.assays]
            if not rows:
                continue
            studies = [x for x in rows if x["sc"] is not None]
            info = {}
            if p["populations"] and (p.recommend or p["marker"]) and not p["accessions"]:
                studies = [
                    x
                    for x in studies
                    if any(v in self.b.S[x["sc"]]["lineage"] for v in p["populations"])
                ]
                rows = studies
                if not rows:
                    continue
            for x in studies:
                i = x["sc"]
                valid = [
                    r
                    for r in de_projects.get(str(i), {}).get("contrasts", [])
                    if self._contrast(p, d, x, r)
                ]
                if p["populations"]:
                    valid = [
                        r
                        for r in valid
                        if any(
                            self._pop(p, m["label"])
                            and m["level"] == ("subtype" if p.fine else "class")
                            for m in r["models"]
                        )
                    ]
                info[i] = min(valid, key=self._rank, default=None)
            if not p["accessions"] or d:
                suitable = sum(t is not None for t in info.values())
                nd = sum(bool(self.b.S[i]["contrasts"]) for i in info)
                title = (
                    " · ".join([v for v in (label, ", ".join(p.tissues), ", ".join(p.assays)) if v])
                    or "HiMOHub"
                )
                link = url(
                    "/datasets",
                    dx=d.get("disease_id", ""),
                    q=p["accessions"][0] if len(p["accessions"]) == 1 else "",
                )
                msg = (
                    f"{len(rows)} 条检测记录，{len(studies)} 个单细胞或单核项目，{nd} 个项目有供者比较。"
                    if zh
                    else f"{len(rows)} assay records, {len(studies)} single-cell or single-nucleus projects and {nd} projects with donor contrasts."
                )
                profiles = sum(self.b.S[x["sc"]]["n"] for x in studies)
                yield item(
                    "Catalogue",
                    title,
                    msg,
                    link,
                    assays=dict(Counter(x["assay"] for x in rows)),
                    sc=len(studies),
                    profiles=profiles,
                    models=nd,
                    matching_models=suitable,
                    disease=label,
                )
            if not p["accessions"] and (
                (p["genes"] or p["programs"]) and not (p["design"] or p.recommend) or p["marker"]
            ):
                continue

            def study_rank(x):
                i = x["sc"]
                a = self.b.S[i]
                return (
                    info[i] is None,
                    self._rank(info[i]) if info[i] else (),
                    -a["donors"],
                    -a["n"],
                )

            if p["accessions"]:
                candidates = sorted(
                    rows,
                    key=lambda x: (
                        p["accessions"].index(x["project"].split("/")[-1].upper()),
                        x["sc"] is None,
                    ),
                )
            elif studies:
                candidates = sorted(
                    (x for x in studies if info[x["sc"]] or not (p.treatment or p.controls)),
                    key=study_rank,
                )
            else:
                candidates = rows if p.assays else []
            used = set()
            for x in candidates:
                i = x["sc"]
                fields = dict(source=x["url"], disease=label)
                title = x["project"] + " · " + x["assay"]
                txt = x["title"].rstrip(".。")
                if i is not None:
                    a = self.b.S[i]
                    if a["source"] in used and not p["accessions"]:
                        continue
                    used.add(a["source"])
                    groups = self.b.sc.info(i)["fields"]
                    levels = {
                        k: len(v) for k, v in groups.items() if k in ("lineage", "local", "subtype")
                    }

                    def counts(level):
                        return [
                            dict(label=r["label"], n=r["n"])
                            for r in sorted(groups[level], key=lambda t: -t["n"])
                        ]

                    fields.update(
                        leader_lineage=counts("lineage")[:5], leader_subtype=counts("subtype")[:5]
                    )
                    if p["populations"]:
                        fields["selected_populations"] = [
                            r
                            for r in counts("subtype" if p.fine else "lineage")
                            if self._pop(p, r["label"])
                        ]
                    tissue = ", ".join(a["tissue"])
                    fields.update(
                        profiles=a["n"],
                        donors=a["donors"],
                        types=levels["lineage"],
                        comparisons=a["contrasts"],
                        tissue=tissue,
                        levels=levels,
                    )
                    txt += (
                        "。{} · {:,} 条表达谱，{} 个供者 ID，{} 种细胞类型，{} 项供者比较。"
                        if zh
                        else ". {} · {:,} profiles, {} donor IDs, {} cell types, {} donor contrasts."
                    ).format(tissue, a["n"], a["donors"], levels["lineage"], a["contrasts"])
                    if info[i]:
                        primary = fields["primary"] = {
                            k: info[i][k]
                            for k in ("case", "ref", "n_case", "n_ref", "paired", "tissue", "key")
                        }
                        txt += " {case} vs {ref} · {n_case} vs {n_ref} · {tissue}.".format(
                            **primary
                        )
                    link = url("/study", id=i)
                else:
                    used.add(x["idx"])
                    link = url("/assay", idx=x["idx"])
                yield item("Study", title, txt, link, **fields)
                if len(used) >= (6 if p["accessions"] else 2):
                    break

    def _gene_rows(self, studies, level, p, g):
        # Most requests can use indexed summaries. For projects spanning several
        # organs subset the named Step 67 rows *before* taking means and ranks.
        whole = []
        for x in studies:
            i = x["sc"]
            if all(_matches_tissue(p, t) for t in self.b.S[i]["tissue"]):
                whole.append(str(i))
                continue
            fields = self.b.sc.info(i)["fields"]
            tissues = [j for j, r in enumerate(fields["tissue"]) if _matches_tissue(p, r["label"])]
            if not tissues:
                continue
            with np.load(self.b.sc.path(i) / "layout.npz") as f:
                select = np.isin(f["tissue"], tissues)
                groups = f[level][select]
            values = self.b.sc.values(i, self.b.sc.parse(dict(gene=g)))[select, 0]
            valid = np.isfinite(values)
            counts = np.bincount(groups[valid])
            total = np.bincount(groups[valid], weights=values[valid])
            positive = np.bincount(groups[valid], weights=values[valid] > 0)
            for j in np.flatnonzero(counts):
                yield dict(
                    id=i,
                    population=fields[level][j]["label"],
                    measured=int(counts[j]),
                    mean=float(total[j] / counts[j]),
                    pct=float(100 * positive[j] / counts[j]),
                )
        if whole:
            yield from self.b.rows(dict(ids=",".join(whole), level=level, gene=g))

    def atlas(self, p):
        if p.unsupported_disease:
            return
        if len(p.tissues) > 1:
            for tissue in p.tissues:
                part = copy(p)
                part.tissues = (tissue,)
                yield from self.atlas(part)
            return
        zh = p["zh"]
        level = "subtype" if p.fine else "lineage"
        for d, _, s in self.scopes(p):
            studies = self._sc(p, s)
            if not studies:
                continue
            ids = ",".join(str(x["sc"]) for x in studies)
            label = d.get("disease" if zh else "label", "")
            scope = (
                " · ".join(
                    v for v in (label, ", ".join(p["accessions"]), ", ".join(p.tissues)) if v
                )
                or "Atlas"
            )
            for g in p["genes"]:
                grouped = defaultdict(list)
                pop = defaultdict(list)
                for row in self._gene_rows(studies, level, p, g):
                    if row["measured"] and self._pop(p, row["population"]):
                        grouped[row["id"]].append(row)
                        pop[row["population"]].append(row)
                if not grouped:
                    continue
                top = Counter()
                comparable = 0
                for group in grouped.values():
                    if len(group) < 2:
                        continue
                    comparable += 1
                    high = max(r["mean"] for r in group)
                    leaders = [r for r in group if r["mean"] == high]
                    if high > 0 and len(leaders) == 1:
                        top[leaders[0]["population"]] += 1
                summary = [
                    dict(
                        population=name,
                        projects=len(v),
                        median_detection_pct=round(median(r["pct"] for r in v), 3),
                        top_projects=top[name],
                        measured=sum(r["measured"] for r in v),
                    )
                    for name, v in pop.items()
                ]
                summary.sort(
                    key=lambda r: (-r["top_projects"], -r["projects"], -r["median_detection_pct"])
                )
                best = summary[0]
                name = best["population"]
                first = best["top_projects"]
                detection = best["median_detection_pct"]
                msg = (
                    (
                        f"{name} 在 {first}/{comparable} 个可比项目中平均表达量居首。"
                        if zh
                        else f"{name} ranked first for mean expression in {first}/{comparable} comparable projects. "
                    )
                    if first
                    else ""
                )
                msg += (
                    f"{name} 的项目内检出率中位数为 {detection}%（{best['projects']} 个项目）。"
                    if zh
                    else f"Median detection in {name} was {detection}% across {best['projects']} projects."
                )
                tied = [k for k, n in top.items() if n == first]
                if len(tied) > 1:
                    msg += (
                        (
                            " 并列居首次数最多的细胞群为 "
                            if zh
                            else " Most first-place ranks shared by "
                        )
                        + ", ".join(tied)
                        + "."
                    )
                link = url(
                    "/gene",
                    gene=g,
                    dx=d.get("disease_id", ""),
                    ids=ids if p["accessions"] or p.tissues else "",
                    view="dot",
                    level=level,
                )
                yield item(
                    "Atlas",
                    g + " · " + scope,
                    msg,
                    link,
                    populations=summary,
                    gene=g,
                    disease=label,
                    level=level,
                    comparable=comparable,
                    tissue=", ".join(p.tissues),
                )
            if p["marker"] and (p["populations"] or p["accessions"]) and not p["genes"]:
                import sc_service30

                candidates = []
                for x in studies:
                    i = x["sc"]
                    if not all(_matches_tissue(p, t) for t in self.b.S[i]["tissue"]):
                        continue
                    for j, r in enumerate(self.b.sc.info(i)["fields"][level]):
                        if self._pop(p, r["label"]):
                            candidates.append((r["n"], i, j, r["label"], x["project"]))
                used = Counter()
                for n, i, j, name, project in sorted(candidates, reverse=True):
                    cap = 1 if len(p["populations"]) > 1 or p.fine else 2
                    if used[name] >= cap:
                        continue
                    result = sc_service30.query(
                        dict(
                            view="markers",
                            id=str(i),
                            group=level,
                            index=str(j),
                            limit="50",
                            direction="up",
                            sort="score",
                        )
                    )
                    names = [row["gene"] for row in result["rows"]]
                    if not names:
                        continue
                    original = names[:5]
                    specific = [
                        g for g in names if not re.match(r"^(?:RPS[0-9]|RPL[0-9P]|MT-)", g, re.I)
                    ]
                    names = (
                        specific[:5]
                        if len(specific) >= 5 and len(set(original) - set(specific)) >= 3
                        else original
                    )
                    used[name] += 1
                    msg = (
                        "按标记分数排序，前列基因包括 "
                        if zh
                        else "Leading markers by score include "
                    ) + ", ".join(names)
                    if names != original:
                        msg += ("。原排名前五为 " if zh else ". Original top five: ") + ", ".join(
                            original
                        )
                    yield item(
                        "Markers",
                        project + " · " + name,
                        msg,
                        url("/study", id=i, tab="markers", group=level, index=j),
                        markers=names,
                        omit_ribo=names != original,
                        raw_leaders=original,
                        population=name,
                        project=project,
                        profiles=n,
                        disease=label,
                    )
                    if sum(used.values()) >= 3:
                        break

    def arrays(self, p):
        import array59, cached46, arrays65

        if not (p["accessions"] or p.platforms):
            return
        eligible = {
            x["idx"] for d, rows, s in self.scopes(p) for x in rows if x["assay"] == "Microarray"
        }
        seen = set()
        for k, r in array59.ARRAYS.items():
            if r["model"] or r["idx"] not in eligible:
                continue
            if p.platforms and r["platform"] not in p.platforms:
                continue
            if not p["accessions"] and r["platform"] in seen:
                continue
            seen.add(r["platform"])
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
                    else f"{r['mapped_probes']:,} of {r['features']:,} features map to {r['mapped_genes']:,} genes."
                )
            gene = ""
            mappings = {}
            absent = []
            if (p["probes"] or p["genes"]) and r["mapped_genes"]:
                _, identifiers, symbols = cached46.svc.bulk.matrix(k)
                byid = {v.upper(): j for j, v in enumerate(identifiers)}
                for token in p["probes"]:
                    j = byid.get(token.upper())
                    if j is None:
                        absent.append(token)
                        msg += (
                            " "
                            + token
                            + (" 未命中该矩阵。" if zh else " is absent from this matrix.")
                        )
                        continue
                    ident = str(identifiers[j])
                    symbol = symbols[j] or None
                    mappings[ident] = symbol
                    msg += (
                        " " + ident + " → " + (symbol or ("无唯一映射" if zh else "unmapped")) + "."
                    )
                    gene = gene or symbol or ident
                for g in p["genes"]:
                    ids = [identifiers[j] for j, z in enumerate(symbols) if z.upper() == g]
                    if not ids:
                        msg += (
                            " " + g + (" 未命中映射表。" if zh else " is absent from the mapping.")
                        )
                        continue
                    mappings.update((str(a), g) for a in ids)
                    msg += (
                        " " + g + " ← " + ", ".join(ids[:6]) + (" …" if len(ids) > 6 else "") + "."
                    )
                    gene = gene or g
            link = url("/assay", idx=r["idx"], key=k, mode="expression", gene=gene)
            yield item(
                "Microarray",
                r["project"] + " · " + r["platform"],
                msg,
                link,
                key=k,
                mappings=mappings,
                absent=absent,
                platform=r["platform"],
                features=r["features"],
                mapped_probes=r["mapped_probes"],
                mapped_genes=r["mapped_genes"],
            )

    def donors(self, p):
        if p.unsupported_disease:
            return
        if not (p["diseases"] or p["accessions"] or p.want_donor or p["design"]):
            return
        zh = p["zh"]
        for g in p["genes"]:
            models = version15.effects(g)["rows"]
            for d, _, s in self.scopes(p):
                entries = {x["project"]: x for x in s}
                if not entries:
                    continue
                matches = []
                for r in models:
                    study = entries.get(r["project"])
                    if study is None or not self._contrast(p, d, study, r):
                        continue
                    if p.fine or p["populations"]:
                        if r["level"] != ("subtype" if p.fine else "class") or not self._pop(
                            p, r["label"]
                        ):
                            continue
                    elif r["level"] != "all":
                        # A single selected lineage cannot answer a disease-wide
                        # question. A direct accession can ask about its only cohort.
                        if not p["accessions"]:
                            continue
                    matches.append(r)
                ordered = sorted(matches, key=self._rank)
                by_source = {}
                for r in ordered:
                    by_source.setdefault(r["source"] or r["project"], r)
                hits = [t for t in by_source.values() if t["q"] is not None and t["q"] < 0.05]
                projects = []
                for t in by_source.values():
                    summary = {
                        k: t[k]
                        for k in (
                            "project",
                            "case",
                            "ref",
                            "tissue",
                            "effect",
                            "q",
                            "source",
                            "label",
                            "n_case",
                            "n_ref",
                            "paired",
                            "key",
                        )
                    }
                    summary["url"] = url(
                        "/study",
                        id=entries[t["project"]]["sc"],
                        tab="genes",
                        model=t["key"],
                        gene=g,
                    )
                    projects.append(summary)
                stats = dict(
                    sources=len(by_source),
                    positive=sum(t["effect"] > 0 for t in by_source.values()),
                    negative=sum(t["effect"] < 0 for t in by_source.values()),
                    q05=len(hits),
                    positive_q05=sum(t["effect"] > 0 for t in hits),
                    negative_q05=sum(t["effect"] < 0 for t in hits),
                    projects=projects,
                )
                for t in list(by_source.values())[:2]:
                    i = entries[t["project"]]["sc"]
                    link = url("/study", id=i, tab="genes", model=t["key"], gene=g)
                    name = t["project"].split("/")[-1]
                    counts = (
                        str(t["n_case"]) + (" 对" if zh else " pairs")
                        if t["paired"]
                        else f"{t['n_case']} vs {t['n_ref']}"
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
                        link,
                        gene=g,
                        model=t,
                        disease=d.get("disease" if zh else "label", ""),
                        stats=stats,
                        matching_models=len(matches),
                        matching_projects=len({r["project"] for r in matches}),
                    )

    def programs_for(self, p):
        # Apply specimen filters BEFORE selecting the largest DNA comparisons.
        if p.unsupported_disease:
            return
        if p["accessions"] and any(not self.index.get(a) for a in p["accessions"]):
            return
        selected = p.copy()
        selected.update(methyl=False)
        spatial = []
        for card in super().programs_for(selected):
            if card["kind"] == "Spatial RNA":
                r = card["comparison"]
                if not _matches_tissue(p, r["tissue"]):
                    continue
                if p["accessions"] and r["project"] not in p["accessions"]:
                    continue
                spatial.append(card)
                continue
            yield card
        yield from sorted(spatial, key=lambda c: c["comparison"]["tissue"] == "Mixed colon")
        if not p["methyl"]:
            return
        for name in p["programs"]:
            for d, rows, _ in self.scopes(p):
                projects = {r["project"].split("/")[-1] for r in rows}
                allowed = [
                    a
                    for key in p["diseases"]
                    if self.dx[key] == d
                    for a in [d["label"], key, *SYN.get(key, [])]
                ]
                eligible = []
                for r in self.programs[name]["dna"]:
                    if r["gse"] not in projects or not _matches_tissue(p, r["tissue"]):
                        continue
                    if d and not any(match(r["case"], kw) for kw in allowed):
                        continue
                    if p["populations"]:
                        cells = re.sub(r"([BT])[- ]?cells?", r"\1 cells", r["tissue"], flags=re.I)
                        if not set(self.route(cells)["populations"]) & set(p["populations"]):
                            continue
                        if p.subtypes and not set(self.route(cells).subtypes) & set(p.subtypes):
                            continue
                    eligible.append(r)
                ordered = sorted(eligible, key=lambda t: -(t["n_case"] + t["n_ref"]))
                for r in ordered if d or p["accessions"] else ordered[:4]:
                    link = url("/replication", tab="catalog", program=name)
                    msg = f"{r['case']} − {r['reference']} · {r['tissue']} · n = {r['n_case']} vs {r['n_ref']}. Δ {r['scale']} = {r['effect']:.4g}, BH q = {fmt(r['q'])}."
                    yield item(
                        "Methylation",
                        name + " · " + r["gse"],
                        msg,
                        link,
                        contrast=r,
                        source=r.get("url", ""),
                        disease=d.get("disease" if p["zh"] else "label", ""),
                    )
