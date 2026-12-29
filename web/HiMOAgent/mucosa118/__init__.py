"""Scope the existing clinical inflammation contrast. No inference from project tags."""

import re
from dataclasses import dataclass, replace
from functools import lru_cache, wraps

rx = lambda pat: re.compile(pat, re.I)
MUCOSA = rx(r"[黏粘]膜|\bmucosa(?:e|l)?\b|\bintestinal lining\b")
BIOPSY = rx(r"活检|\bbiops(?:y|ies)\b")
STRICT = rx(
    r"只要明确|明确取自|明确标注|仅限明确|确认为|经(?:组织|病理)|病理证实|\b(?:only confirmed|confirmed mucosal|verified|histolog\w*|biopsy[- ]proven|explicitly|sample[- ]level|site[- ]matched|same segment|matched for age|age[- ]matched)\b|同一肠段|同一部位|年龄匹配"
)
ALL = rx(r"所有组织|全部(?:组织|部位)|哪些部位|所有部位|各部位|\ball (?:tissues|sites|locations)\b")
GUT = rx(r"肠道|肠组织|\b(?:gut|intestinal|intestines?|bowel)\b")
BLOOD = rx(r"血液|全血|外周血|血中|血里|\bblood\b")
PAIR_ONLY = rx(
    r"^(?:继续\s*|continue\s+|only\s+|只看|仅看|那|what about\s+|how about\s+|and\s+|those with\s+|show\s+|仅限|显示|列出)*(?:(?:un)?paired(?:\s+(?:donors?|patients?|comparisons?|studies|samples?|mucosa|(?:mucosal )?biopsies))?|independent donors?|(?:非|不)?配对(?:的|供者|研究|样本|活检|黏膜|粘膜)?|独立供者)(?:呢|吗)?[ ？?！!.。]*$"
)
GENE_ONLY = rx(
    r"^(?:(?:is|was)\s+([a-z][a-z0-9-]{1,25})\s+(?:higher|lower|upregulated|downregulated)|([a-z][a-z0-9-]{1,25})\s*(?:是否|有无|有没有)?(?:上调|下调|升高|降低)(?:吗|了|了吗)?)[ ?？。！!.]*$"
)
EXTRA_NEG = rx(
    r"未见炎症|无炎症|非炎性|未炎症|未受炎症|非炎(?:症)?区域|未发炎|未炎区|无炎区|\b(?:non[- ]?inflamed|un[- ]?inflamed)\b"
)
# One registered contrast can be available in ileum but lack a mucosal qualifier.
# Treat requests for explicit verification differently from requests for relevant studies.
GUT_SITES = ("Ileum", "Colon", "Rectum", "Duodenum")
NARROW = rx(
    r"回肠末端|末端回肠|回肠终末|升结肠|降结肠|乙状结肠|横结肠|盲肠|空肠|黏膜固有层|固有层|上皮组织|直乙交界|末段回肠|\b(?:terminal ile(?:um|al)|distal ile(?:um|al)|ascending colon|descending colon|sigmoid|transverse colon|caecum|cecum|jejunum|jejunal|lamina propria|ileal epithelium|epithelial layer)\b"
)
OTHER = rx(
    r"皮肤|牙龈|口腔|鼻腔|胃[黏粘]膜|食管|气道|支气管|肺组织|滑膜|肝脏|阴道|外周血单个核|\b(?:skin|gingival?|oral|buccal|nasal|gastric|stomach|[oe]+sophageal|airway|bronchial|pulmonary|lung|synovial|vaginal|PBMCs?|leukocytes?)\b"
)
EXACT = {
    "Ileum": rx(r"回肠|\b(?:ileum|ileal)\b"),
    "Colon": rx(r"结肠(?!炎)|大肠(?!炎)|\b(?:colon|colonic)\b"),
    "Rectum": rx(r"直肠|\b(?:rectum|rectal)\b"),
    "Duodenum": rx(r"十二指肠|\b(?:duodenum|duodenal)\b"),
}
IBDVERSE = "sc_1fd70461a2174d4bbc87"


@dataclass(frozen=True)
class Specimen:
    sites: tuple = ()
    mucosa: bool = False
    biopsy: bool = False
    strict: bool = False
    unsupported: bool = False


def specimen(q, previous=Specimen()):
    mucosa = bool(MUCOSA.search(q))
    biopsy = bool(BIOPSY.search(q))
    strict = bool(STRICT.search(q))
    if NARROW.search(q) or OTHER.search(q):
        # No clinical queries inflammation model has these specific sampling labels.
        return Specimen(mucosa=mucosa, biopsy=biopsy, strict=strict, unsupported=True)
    sites = tuple(k for k, r in EXACT.items() if r.search(q))
    if mucosa or biopsy or GUT.search(q):
        return Specimen(sites or GUT_SITES, mucosa, biopsy, strict)
    if BLOOD.search(q):
        return Specimen(("Blood",))
    if sites:
        return Specimen(sites)
    if ALL.search(q):
        return Specimen()
    return replace(previous, strict=True) if strict else previous


def install(agent):
    """Install after joint analysis. The original clinical route and response IDs are retained."""
    import agent70 as mod

    if getattr(mod, "_mucosa118", False):
        return agent
    parse0, relevant0, summary0, contrasts0 = mod.parse, mod.relevant, mod.summarize, mod.contrasts

    @dataclass(frozen=True)
    class Scoped(mod.Plan):
        specimen118: Specimen = Specimen()

    @lru_cache(maxsize=1)
    def catalog():
        return {r["key"]: r for r in mod.catalog()}

    def parse(q, prev=mod.Plan()):
        plan = parse0(q, prev)
        if (
            plan.kind == "pair"
            and prev.kind == "inflamed"
            and (PAIR_ONLY.fullmatch(q.strip()) or MUCOSA.search(q) or BIOPSY.search(q))
        ):
            plan = replace(plan, kind="inflamed")
        if not plan.kind and EXTRA_NEG.search(q):
            plan = replace(plan, kind="inflamed")
        switched = (
            plan.kind == "control" and prev.kind == "inflamed" and hasattr(prev, "specimen118")
        )
        if plan.kind != "inflamed" and not switched:
            return plan
        prior = getattr(prev, "specimen118", Specimen()) if prev.kind == "inflamed" else Specimen()
        return Scoped(**vars(plan), specimen118=specimen(q, prior))

    def relevant(a, p, c, r):
        if not hasattr(c, "specimen118"):
            return relevant0(a, p, c, r)
        s = c.specimen118
        if s.unsupported:
            return False
        if c.kind == "control":
            if r["category"] != "control":
                return False
            if s.mucosa and not MUCOSA.search(r["tissue"]):
                return False
            if s.biopsy and not BIOPSY.search(r["evidence"]):
                return False
        elif r["category"] != "activity":
            return False
        # Neither a clinical inflammation group nor an anatomical site proves
        # histology, mucosal layer, identical biopsy segment or a sample-level label.
        if s.strict:
            return False
        if s.sites:
            if r["site"] not in s.sites:
                return False
            # A short follow-up can change sites. Apply the new scope once,
            # preserving all of the original non-site and pairing constraints.
            c = replace(c, sites=(r["tissue"],))
        return relevant0(a, p, c, r)

    def contrasts(a, p, c):
        for rec in contrasts0(a, p, c):
            if c.kind == "inflamed":
                stats = rec["stats"]
                row = catalog()[stats["key"]]
                stats.update(
                    {
                        k: row[k]
                        for k in ("site", "dx", "ref_dx", "diagnosis_basis", "evidence", "note")
                    }
                )
                rec["finding"] += " · " + row["evidence"]
                if row["note"]:
                    rec["finding"] += " · " + row["note"]
            yield rec

    def summarize(a, q, p, c, records):
        out = summary0(a, q, p, c, records)
        if c.kind != "inflamed":
            if not records and getattr(c, "specimen118", Specimen()).mucosa:
                out["answer"] = (
                    "现有模型中没有取材明确为黏膜且对照组符合要求的比较。"
                    if p["zh"]
                    else "No model with explicitly documented mucosal sampling matches this comparator."
                )
            return out
        s = getattr(c, "specimen118", Specimen())
        tr = lambda en, cn: cn if p["zh"] else en
        if not records:
            if "GSE169136" in p["accessions"] and p["diseases"]:
                out["answer"] = tr(
                    "GSE169136 has a paired colon contrast without an arm-level diagnosis. It cannot establish this disease-specific comparison.",
                    "GSE169136 有结肠配对比较，模型两组未明确疾病归属，无法用于该病种的专属比较。",
                )
            elif c.pair == 1:
                out["answer"] = tr(
                    "No paired inflamed versus uninflamed contrast matches these criteria in the single-cell and single-nucleus models.",
                    "当前单细胞和单核模型中，没有符合这些条件的炎症与非炎症配对比较。",
                )
            elif s.strict or s.unsupported:
                out["answer"] = tr(
                    "No inflamed versus uninflamed model verifies the requested sampling criteria.",
                    "现有炎症与非炎症模型没有符合所要求取材条件的记录。",
                )
            return out
        rows = [r["stats"] for r in records]
        ibd = [r for r in rows if r["source"] == IBDVERSE]
        notes = []
        simple = not p["genes"] and all(r["level"] == "all" for r in rows)
        if ibd:
            multiple = len({r["project"] for r in ibd}) > 1
            if simple and len(rows) == len(ibd):
                units = []
                for r in ibd:
                    site = tr(r["tissue"], {"ileum": "回肠", "blood": "血液"}[r["tissue"]])
                    name = mod.brief(r["project"])
                    units.append(
                        tr(
                            f"{name} {site} ({r['n_case']} vs {r['n_ref']})",
                            f"{name} {site}（{r['n_case']} 人对 {r['n_ref']} 人）",
                        )
                    )
                lead = tr(
                    "IBDverse compared unpaired Crohn disease donor groups by clinical inflammation status (inflamed vs uninflamed). ",
                    "IBDverse 按临床炎症状态比较克罗恩病供者，分为炎症和非炎症两组，采用非配对设计。",
                )
                notes.append(lead + tr(", ", "、").join(units) + tr(".", "。"))
                out["answer"] = ""
            else:
                notes.append(
                    tr(
                        "IBDverse groups Crohn disease donors by clinical inflammation status.",
                        "IBDverse 按克罗恩病供者的临床炎症状态分组。",
                    )
                )
            if s.mucosa or s.biopsy:
                notes.append(
                    tr(
                        "The ileal records do not confirm mucosal sampling or biopsy-level inflammation.",
                        "回肠记录未明确取材是否限于黏膜，也未证实逐份活检的炎症状态。",
                    )
                )
            if multiple:
                notes.append(
                    tr(
                        "Both projects share one source. Do not pool donor counts.",
                        "两个项目同源，供者数不能相加。",
                    )
                )
        colon = [r for r in rows if r["project"] == "GEO/GSE169136"]
        if colon:
            if simple and len(rows) == 1:
                n = colon[0]["n_donors"]
                notes.append(
                    tr(
                        f"GSE169136 compared inflamed and non-inflamed colon biopsies from {n} paired donors by endoscopic status.",
                        f"GSE169136 按内镜炎症状态比较 {n} 名供者的炎症和非炎症结肠配对活检。",
                    )
                )
                out["answer"] = ""
            else:
                notes.append(
                    tr(
                        "GSE169136 uses endoscopic inflammation status in paired colon biopsies.",
                        "GSE169136 按内镜炎症状态比较配对结肠活检。",
                    )
                )
            notes.append(
                tr(
                    "Biopsy segments can differ, and the diagnosis is unspecified in the contrast.",
                    "取材可跨肠段，比较组未明确病种。",
                )
            )
        if notes:
            out["answer"] = tr(" ", "").join(notes + [out["answer"]]).strip()
        return out

    run0 = agent.run

    @wraps(run0)
    def run(question, online=False, emit=None, history=(), chart=None):
        # Preserve the inflamed/uninflamed task when the next request only
        # specifies pairing. The default "paired" route also includes treatment.
        if history and isinstance(question, str):

            def carry(text):
                m = GENE_ONLY.fullmatch(text.strip())
                if m:
                    gene = (m[1] or m[2]).upper()
                    if agent.route(gene)["genes"] == [gene]:
                        return gene + "呢？" if m[2] else "What about " + gene + "?"
                if PAIR_ONLY.fullmatch(text.strip()) and not mod.FOLLOW.search(text):
                    return ("只看" if re.search("[一-鿿]", text) else "Only ") + text
                return text

            # Short follow-ups can span multiple turns. Rephrase only the
            # internal history supplied to the resolver, never the saved text.
            local = list(history)
            active = False
            for i in range(max(0, len(local) - 8), len(local)):
                turn = local[i]
                if not isinstance(turn, dict):
                    active = False
                    continue
                text = turn.get("question", "")
                if not isinstance(text, str) or not text:
                    active = False
                    continue
                if turn.get("reset"):
                    active = False
                if (mod.INFLAMED.search(text) or EXTRA_NEG.search(text)) and parse0(text).kind in (
                    "",
                    "inflamed",
                ):
                    active = True
                elif active:
                    revised = carry(text)
                    if revised != text:
                        local[i] = dict(turn, question=revised)
                    if not mod.FOLLOW.search(revised) or parse0(revised).kind not in (
                        "",
                        "inflamed",
                        "pair",
                    ):
                        active = False
            if active:
                history = local
                question = carry(question)
        return run0(question, online=online, emit=emit, history=history, chart=chart)

    agent.run = run
    mod.parse, mod.relevant, mod.summarize, mod.contrasts = parse, relevant, summarize, contrasts
    mod._mucosa118 = True
    return agent
