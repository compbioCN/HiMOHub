"""Donor-resolved questions over HiMOHub's existing single-cell contrasts."""

import re
from contextvars import ContextVar
from dataclasses import dataclass, replace
from functools import lru_cache

from context66 import RESET, _ordinal
from evidence65 import fmt, item
from evidence68 import _matches_tissue
import clinical70
from immune69 import PROTEIN, brief, detail, ftext, loc, response

# Therapy is anchored to the stored project summary and the specific contrast.
# In particular, neither an untreated baseline comparison nor the placebo arm
# inherits a drug just because it is mentioned in the study abstract.
DRUGS = {
    "risankizumab": r"利生奇珠单抗|瑞莎珠单抗|利生奇单抗|risankizumab",
    "adalimumab": r"阿达木单抗|adalimumab",
    "tofacitinib": r"托法替布|托法西替尼|tofacitinib|(?<![a-z])TOFA(?![a-z])",
    "placebo": r"安慰剂|placebo|(?<![a-z])PBO(?![a-z])",
}
THERAPIES = {
    "GSE282122": "adalimumab",
    "GSE296117": "adalimumab",
    "GSE228421": "risankizumab",
    "GSE278330": "risankizumab",
}
ZH_DRUG = {
    "adalimumab": "阿达木单抗",
    "risankizumab": "利生奇珠单抗",
    "tofacitinib": "托法替布",
    "placebo": "安慰剂",
}
SITES = {
    "Ascending Colon": r"升结肠|ascending colon",
    "Descending Colon": r"降结肠|descending colon",
    "Rectum": r"直肠|rectum|rectal",
    "Sigmoid": r"乙状结肠|sigmoid",
    "Terminal Ileum": r"回肠末端|末端回肠|terminal ileum",
}
ZH_SITE = {s: r.split("|")[0] for s, r in SITES.items()}
ZH_SITE.update(
    {
        "skin": "皮肤",
        "colon": "结肠",
        "synovial fluid": "滑液",
        "blood": "血液",
        "lung": "肺",
        "lung parenchyma": "肺实质",
    }
)
PAIR = re.compile(
    r"(?<![非不])配对|同一?(?:个|名)?(?:患者|病人|供者|供体|受试者)|(?<![a-z])paired(?![a-z])|within[- ](?:donor|subject|patient)|same (?:donors?|subjects?|individuals?|patients?)",
    re.I,
)
UNPAIR = re.compile(r"非配对|不配对|独立供者|unpaired|independent donors?", re.I)
TREAT = re.compile(
    r"治疗前后|治疗组|treatment (?:response|in |effect)|on treatment|治疗后|用药前后|治疗前.*后|用药后|干预后|基线.*(?:治疗|随访)|post[- ]?treatment|after (?:the )?(?:treatment|therapy)|pre[- ]?(?:and|vs|/|to)\s*post|before and after",
    re.I,
)
LESION = re.compile(r"非皮损|非病损|非病灶|non[- ]?lesional|uninvolved skin", re.I)
INFLAMED = re.compile(r"非炎症|非炎性|非炎区|未发炎|非炎区|non[- ]?inflamed|uninflamed", re.I)
CONTROL = re.compile(r"健康|正常(?:人|对照)|对照|healthy|\bcontrols?\b", re.I)
HEALTHY = re.compile(r"健康|healthy", re.I)
FOLLOW = re.compile(
    r"呢|只看|仅看|继续|换成|再看|也有吗|^那|多少|^and |what about|how about|^only |^how many|^continue|^in (?:the )?",
    re.I,
)
UNSUPPORTED = re.compile(
    r"[\u4e00-\u9fff]{1,7}(?:单抗|替布|替尼)|[a-z]{3,}(?:mab|nib|cept)\b|依那西普|甲氨蝶呤|激素|methotrexate|corticosteroids?",
    re.I,
)
EXCLUDE = re.compile(
    r"bulk|microarray|蛋白质组|空间转录|甲基化|空间蛋白|治疗建议|怎么治疗|用什么药|怎么用药|should I (?:take|use)|treatment advice|疗效预测|分组比例|细胞比例|cell proportions?",
    re.I,
)
ANTI_TNF = re.compile(r"(?:抗|anti[ -]?)TNF(?:[ -]?(?:α|alpha))?", re.I)
CELL_TYPES = re.compile(
    r"哪些细胞|哪类细胞|哪种细胞|哪一类细胞|按细胞类型|各细胞群|which (?:types of )?(?:immune )?cells?|what cell types?|by cell type",
    re.I,
)
ARM = re.compile(r"(?:Week|Month|Day)\s*\d+|\b(?:D28|M3|T6)\b", re.I)
TIME = re.compile(
    r"(?<![a-z0-9])(\d{1,3})\s*(天|日|周|星期|个月|月|days?|weeks?|months?)|\b(day|week|month)\s*(\d+)|(?<![a-z0-9])([dwm])(\d+)(?![a-z0-9])",
    re.I,
)


def visits(s):
    out = []
    for m in TIME.finditer(s):
        n = m[1] or m[4] or m[6]
        unit = (m[2] or m[3] or m[5]).lower()[0]
        t = "day" if unit in "天日d" else "week" if unit in "周星w" else "month"
        out.append((t, int(n)))
    return tuple(out)


@dataclass(frozen=True)
class Plan:
    kind: str = ""
    drugs: tuple = ()
    times: tuple = ()
    sites: tuple = ()
    pair: int = 0
    healthy: bool = False
    unknown: bool = False
    inherited: bool = False
    classes: bool = False


def parse(q, prev=Plan()):
    drugs = tuple(k for k, v in DRUGS.items() if re.search(v, q, re.I))
    if not drugs and ANTI_TNF.search(q):
        drugs = ("adalimumab",)
    stripped = q
    for d in drugs:
        stripped = re.sub(DRUGS[d], "", stripped, flags=re.I)
    unknown = bool(UNSUPPORTED.search(stripped))
    times = visits(q)
    sites = tuple(k for k, v in SITES.items() if re.search(v, q, re.I))
    pair = 1 if PAIR.search(q) else -1 if UNPAIR.search(q) else 0
    if drugs or unknown or TREAT.search(q) or times:
        kind = "therapy"
    elif CONTROL.search(q):
        kind = "control"
    elif LESION.search(q):
        kind = "lesion"
    elif INFLAMED.search(q):
        kind = "inflamed"
    elif pair:
        kind = "pair"
    else:
        kind = ""
    if prev.kind and not kind:
        kind = prev.kind
    if kind == "therapy" and prev.kind == kind:
        if not drugs and not unknown:
            drugs, unknown = prev.drugs, prev.unknown
        if not times and not re.search(r"所有时间|全部时间|各时间|all (?:time|visit)", q, re.I):
            times = prev.times
    if not sites and not re.search(
        "所有组织|全部部位|哪些部位|所有部位|各部位|all tissues|all sites|all locations|皮肤|血液|结肠|皮损|skin|blood|colon",
        q,
        re.I,
    ):
        sites = prev.sites
    return Plan(
        kind,
        drugs,
        times,
        sites,
        pair or (prev.pair if kind == prev.kind else 0),
        bool(HEALTHY.search(q)) or (kind == prev.kind and prev.healthy and not CONTROL.search(q)),
        unknown,
        bool(prev.kind),
        bool(CELL_TYPES.search(q))
        or (prev.classes and not re.search("全部细胞|所有细胞|总体|all cells|overall", q, re.I)),
    )


def accession(row):
    return row["project"].rsplit("/", 1)[-1]


def therapy(row):
    if (
        not row["paired"]
        or not re.search(r"baseline", row["ref"], re.I)
        or not re.search(r"post|day |week |month ", row["case"], re.I)
    ):
        return ""
    acc = accession(row)
    if acc == "GSE209635":
        return {"TOFA": "tofacitinib", "PBO": "placebo"}.get(row["case"].split()[0], "")
    return THERAPIES.get(acc, "")


@lru_cache(maxsize=1)
def catalog():
    return tuple(clinical70.catalog())


def relevant(a, p, c, r):
    """Apply all specified filters before retrieving effect sizes."""
    if (
        re.search("单核测序|单核转录组|single[- ]nucleus|snRNA", p.message69, re.I)
        and r["mode"] == "cell"
    ):
        return False
    if (
        re.search("单细胞测序|单细胞转录组|single[- ]cell RNA|scRNA", p.message69, re.I)
        and r["mode"] != "cell"
    ):
        return False
    if p["accessions"] and accession(r).upper() not in p["accessions"]:
        return False
    if c.sites:
        if r["tissue"] not in c.sites:
            return False
    elif r["site"] not in p.tissues and not _matches_tissue(p, r["tissue"]):
        return False
    if p["populations"] or p.subtypes:
        if r["level"] != ("subtype" if p.fine else "class") or not a._pop(p, r["label"]):
            return False
    elif r["level"] != ("class" if c.classes and p["genes"] else "all"):
        return False
    dx = {a.dx[k]["disease_id"] for k in p["diseases"]}
    if c.kind == "direct":
        return r["category"] == "disease" and dx == {r["dx"], r["ref_dx"]}
    if dx and r["dx"] not in dx:
        return False
    if c.kind == "control":
        if not re.search(r"healthy" if c.healthy else r"healthy|control|normal", r["ref"], re.I):
            return False
    elif c.kind == "therapy":
        drug = therapy(r)
        if not drug or c.unknown or (c.drugs and drug not in c.drugs):
            return False
        if c.times and not set(visits(r["case"])).intersection(c.times):
            return False
    elif c.kind == "lesion" and not LESION.search(r["ref"]):
        return False
    elif c.kind == "inflamed" and not INFLAMED.search(r["ref"]):
        return False
    if c.pair and r["paired"] != (c.pair == 1):
        return False
    return True


def count(p, r):
    if r["paired"]:
        return ftext(p, f"{r['n_donors']} 名供者配对", f"{r['n_donors']} paired donors")
    return ftext(
        p,
        f"独立供者 {r['n_case']} 对 {r['n_ref']}",
        f"{r['n_case']} vs {r['n_ref']} independent donors",
    )


def label(p, r):
    drug = therapy(r)
    place = ZH_SITE.get(r["tissue"], r["tissue"]) if p["zh"] else r["tissue"]
    if drug:
        arm = ZH_DRUG[drug] if p["zh"] else drug
        t = ARM.search(r["case"])
        visit = t[0] if t else ftext(p, "治疗后", "post-treatment")
        if p["zh"] and t:
            unit, n = visits(t[0])[0]
            visit = "第" + str(n) + {"day": "天", "week": "周", "month": "个月"}[unit]
        dx = "UC " if "Ulcerative" in r["case"] else "CD " if "Crohn" in r["case"] else ""
        text = f"{dx}{place} · {arm} {visit}"
    elif LESION.search(r["ref"]):
        text = ftext(p, "基线皮损与非皮损", "lesional vs non-lesional skin at baseline")
    else:
        text = place + " · " + loc(p, r["case"]) + " vs " + loc(p, r["ref"])
    return text + (" · " + loc(p, r["label"]) if r["level"] != "all" else "")


def contrasts(a, p, c):
    if c.unknown:
        return
    matches = {r["key"]: r for r in catalog() if relevant(a, p, c, r)}
    if not matches and c.kind == "pair" and c.pair == 1 and p["accessions"] and not p["genes"]:
        matches = {r["key"]: r for r in catalog() if relevant(a, p, replace(c, pair=-1), r)}
    if not matches:
        return
    for gene in p["genes"] or [""]:
        if gene:
            dx = a.dx[p["diseases"][0]]["disease_id"] if len(p["diseases"]) == 1 else ""
            rows = (r for r in clinical70.query(dx=dx, gene=gene)["rows"] if r["key"] in matches)
        else:
            rows = matches.values()

        def order(r):
            return (
                accession(r),
                r["tissue"],
                r["label"],
                therapy(r),
                visits(r["case"]),
                a._rank(r),
            )

        for r in sorted(rows, key=order):
            loc = r["url"]
            title = brief(r["project"]) + " · " + label(p, r)
            if gene:
                title = gene + " · " + title
            finding = r["case"] + " vs " + r["ref"] + " · " + count(p, r)
            if gene:
                finding += f" · log₂FC {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P {fmt(r['p'])} · BH q {fmt(r['q'])}"
            finding += " · " + r["tier"]
            fields = (
                "key",
                "cid",
                "project",
                "source",
                "case",
                "ref",
                "tissue",
                "level",
                "label",
                "paired",
                "n_donors",
                "n_case",
                "n_ref",
                "tier",
                "effect",
                "lo",
                "hi",
                "p",
                "q",
            )
            yield item(
                "Clinical contrast",
                title,
                finding,
                loc,
                stats=dict(gene=gene, drug=therapy(r), **{k: r[k] for k in fields if k in r}),
            )


def summarize(a, q, p, c, records):
    t = lambda cn, en: ftext(p, cn, en)
    if not records:
        if not c.unknown and p["genes"] and any(relevant(a, p, c, r) for r in catalog()):
            return response(
                q,
                [
                    t(
                        "有匹配的供者模型，但没有所查基因的检验结果。",
                        "Matching donor models exist, but the requested genes have no reported test.",
                    )
                ],
            )
        if c.kind == "control" and c.pair == 1:
            return response(
                q,
                [
                    t(
                        "没有找到同一供者的病例与对照配对模型。皮损与非皮损属于患者内比较，非皮损不能替代健康供者。",
                        "No within-donor case–control contrast matched. Non-lesional skin from a patient is not healthy-donor skin.",
                    )
                    if LESION.search(q) or "PsO" in p["diseases"]
                    else t(
                        "没有匹配的同一供者病例与对照模型。",
                        "No within-donor case–control model matched.",
                    )
                ],
            )
        kind = {
            "therapy": t("治疗前后配对", "paired treatment"),
            "direct": t("疾病间直接", "direct disease"),
            "lesion": t("皮损与非皮损", "lesional vs non-lesional skin"),
            "pair": t(
                "配对" if c.pair > 0 else "独立供者",
                "paired" if c.pair > 0 else "independent-donor",
            ),
        }.get(c.kind, t("供者", "donor"))
        return response(
            q,
            [
                t(
                    f"当前单细胞和单核数据中没有符合这些条件的{kind}比较。",
                    f"No matching {kind} contrast in the single-cell and single-nucleus models.",
                )
            ],
        )
    rows = [x["stats"] for x in records]
    projects = {r["project"] for r in rows}
    same = all(r["paired"] for r in rows)
    if p["genes"]:
        sig = [r for r in rows if r["q"] is not None and r["q"] < 0.05]
        head = t("、", ", ").join(dict.fromkeys(r["gene"] for r in rows))
        if len(rows) > 1:
            if not sig:
                lead = t(
                    f"{head} 在 {len(rows)} 项比较中均未达到 BH q < 0.05。",
                    f"None of the {len(rows)} contrasts for {head} reached BH q < 0.05.",
                )
            else:
                up = sum(r["effect"] > 0 for r in sig)
                lead = t(
                    f"{head} 的 {len(rows)} 项比较中，{up} 项上调、{len(sig) - up} 项下调达到 BH q < 0.05。",
                    f"Of {len(rows)} contrasts for {head}, {up} increases and {len(sig) - up} decreases reached BH q < 0.05.",
                )
        else:
            r = rows[0]
            effect = r["effect"]
            change = (
                t("升高", "increased")
                if effect > 0
                else t("降低", "decreased")
                if effect < 0
                else t("无变化", "was unchanged")
            )
            comparison = label(p, r)
            base = (
                t("较同一供者的基线", " relative to the same donors at baseline")
                if r["drug"]
                else ""
            )
            qualifier = (
                t("", "")
                if sig
                else t("，差异未通过多重检验校正", ", without reaching the BH threshold")
            )
            summary = f"log₂FC {effect:+.3g}, BH q = {fmt(r['q'])}"
            lead = t(
                f"{brief(r['project'])} {comparison}，{head} 表达估计值{base}{change}{qualifier}（{summary}，{count(p, r)}）。",
                f"{brief(r['project'])} · {comparison}. Estimated {head} expression {change}{base}{qualifier} ({summary}, {count(p, r)}).",
            )

    else:
        unit = (
            t("同一供者配对", "paired within donors")
            if same
            else t("独立供者", "between independent donors")
            if all(not r["paired"] for r in rows)
            else t("不同设计", "across designs")
        )
        if c.pair == 1 and not same:
            lead = t(
                "该项目没有匹配的配对模型，现有比较使用独立供者。",
                "No paired model matched. The available contrasts use independent donors.",
            )
        elif len(rows) == 1:
            lead = t(
                f"此项比较使用{unit}设计。",
                "This comparison uses paired donors."
                if same
                else "This comparison uses independent donors.",
            )
        else:
            lead = t(
                f"{len(projects)} 个项目有 {len(rows)} 项{unit}比较。",
                f"{len(rows)} contrasts {unit} in {len(projects)} {'projects' if len(projects) > 1 else 'project'}.",
            )
    lines = [lead]
    if p["genes"] and c.classes and sig:
        for direction in (1, -1):
            names = list(
                dict.fromkeys(loc(p, r["label"]) for r in sig if r["effect"] * direction > 0)
            )
            if names:
                word = t("上调", "higher") if direction > 0 else t("下调", "lower")
                lines.append(
                    t(
                        "、".join(names) + "在至少一项比较中" + word + "。",
                        ", ".join(names)
                        + " showed "
                        + word
                        + " expression in at least one contrast.",
                    )
                )
    if all(r["drug"] for r in rows) and (len(rows) > 1 or not p["genes"]):
        lines.append(
            t("各组分别与自身基线比较。", "Each arm is compared with its own baseline.")
            if any(r["drug"] == "placebo" for r in rows)
            else t(
                "以下均与同一供者的治疗前基线比较。",
                "Each comparison uses the same donors at baseline.",
            )
        )
    if {"placebo", "tofacitinib"}.issubset({r["drug"] for r in rows}):
        lines.append(
            t(
                "未直接检验托法替布与安慰剂的组间差异。",
                "There is no direct tofacitinib versus placebo test here.",
            )
        )
    if p["genes"]:
        missing = [g for g in p["genes"] if g not in {r["gene"] for r in rows}]
        if missing:
            lines.append(
                t(
                    "未检验的基因有 " + "、".join(missing) + "。",
                    "No test available for " + ", ".join(missing) + ".",
                )
            )
    shown = []
    for r in rows[:8]:
        name = label(p, r)
        if len(projects) > 1 or not shown:
            name = brief(r["project"]) + " " + name
        if len(p["genes"]) > 1:
            name = r["gene"] + " " + name
        if r["gene"]:
            name += f" · log₂FC {r['effect']:+.3g} (q={fmt(r['q'])})"
        shown.append(name + " · " + count(p, r))
    if len(rows) > 1 or not p["genes"]:
        lines.append(t("。", ". ").join(shown) + t("。", "."))
    if len(rows) > 8:
        lines.append(
            t("仅列前 8 项，按项目和组织排序。", "Showing the first eight by study and tissue.")
        )
    if same and len(rows) > 1 and len(projects) < len(rows) and not p["genes"]:
        lines.append(
            t(
                "同一供者可参与多项比较，人数不能相加。",
                "Donors may contribute to several contrasts. Do not sum these counts.",
            )
        )
    tip = ""
    if len(p["genes"]) == 1 and all(r["level"] == "all" for r in rows):
        # Offer cell-type follow-up only for the same contrast, gene and time.
        ids = {r["cid"] for r in rows}
        gene = rows[0]["gene"]
        matches = [
            r
            for r in clinical70.query(gene=gene)["rows"]
            if r["cid"] in ids and r["level"] == "class"
        ]
        types = {r["label"] for r in matches}
        if types:
            tip = t(
                f"可按细胞类型查看 {gene}，这些比较中有 {len(types)} 种细胞提供了检验结果。",
                f"Explore {gene} by cell type. Tests are available for {len(types)} cell types across these contrasts.",
            )
    return response(q, lines, [detail(x) for x in records], tip)


def active(p, c):
    if (
        (p.assays and "sc/snRNA" not in p.assays)
        or not c.kind
        or p["design"]
        or p["probes"]
        or p["methyl"]
        or p["spatial"]
        or p["programs"]
    ):
        return False
    if EXCLUDE.search(p.message69) or PROTEIN.search(p.message69):
        return False
    if not (p["accessions"] or p["diseases"] or c.drugs):
        return False
    if c.kind == "control" and not c.pair and not p["accessions"] and not c.inherited:
        return False
    return True


def install(a):
    if getattr(a, "_clinical70", False):
        return a
    previous = ContextVar("clinical70", default=Plan())
    run69, route69, extra69, result69 = a.run, a.route, a.extra, a.result

    def route(q):
        c = parse(q, previous.get())
        p = route69(ANTI_TNF.sub("", q) if c.kind == "therapy" and ANTI_TNF.search(q) else q)
        p.message69 = q
        # An accession for an array, bulk assay or other non-cellular study
        # belongs to its existing handler, even if it mentions a control arm.
        if p["accessions"] and not any(
            x.get("assay") == "sc/snRNA" for k in p["accessions"] for x in a.index.get(k, ())
        ):
            p.clinical70 = Plan()
            return p
        if not c.kind and p["accessions"] and len(p["diseases"]) == 2:
            c = Plan("direct")
        p.clinical70 = c
        return p

    def skip_if_clinical(fn):
        def collect(p, *args, **kwargs):
            if not active(p, p.clinical70):
                yield from fn(p, *args, **kwargs)

        return collect

    def extra(q, p):
        if active(p, p.clinical70):
            yield from contrasts(a, p, p.clinical70)
        else:
            yield from extra69(q, p)

    def result(q, p, info, records):
        if active(p, p.clinical70):
            return summarize(a, q, p, p.clinical70, records)
        return result69(q, p, info, records)

    def run(question, online=False, emit=None, history=()):
        q = question
        prior = Plan()
        if history and len(q) < 120 and not RESET.search(q) and _ordinal(q) is None:
            now = route69(q)
            if not now["accessions"] and (
                FOLLOW.search(q)
                or visits(q)
                or (now.tissues and not now["diseases"] and not now["genes"])
                or re.search(r"安慰剂|placebo|\bPBO\b", q, re.I)
            ):
                recent = []
                for turn in reversed(history[-8:]):
                    text = turn.get("question", "")
                    recent.append(text)
                    if turn.get("reset") or RESET.search(text) or not FOLLOW.search(text):
                        break
                for text in reversed(recent):
                    prior = parse(text, prior)
                if prior.kind == "control" and not (
                    prior.pair or history[-1].get("scope", {}).get("accessions")
                ):
                    prior = Plan()
                if (
                    prior.kind
                    and not now["diseases"]
                    and not re.match(r"^(?:继续|continue )", q, re.I)
                ):
                    q = ftext(now, "继续 ", "continue ") + q
        token = previous.set(prior)
        try:
            packet = run69(q, online=online, emit=emit, history=history)
            packet["version"] = "HiMOAgent 70"
            return packet
        finally:
            previous.reset(token)

    for method in ("study", "arrays", "donors", "atlas", "programs_for", "curated"):
        setattr(a, method, skip_if_clinical(getattr(a, method)))
    a.route = route
    a.extra = extra
    a.result = result
    a.run = run
    a._clinical70 = True
    return a
