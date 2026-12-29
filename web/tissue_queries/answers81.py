"""Regional detection summaries with explicit sample labels. Keep disease and donor models separate."""

import re
from urllib.parse import urlencode
from context66 import RESET, _ordinal
from research66 import blocked, search
from atlas73 import CLINIC
from immune69 import loc, brief
import clinical70, engine81, tissue81, answers77, scoped71


def rx(s):
    return re.compile(s, re.I)


TOP = rx(
    r"亚群|亚型|细分|子群|sub.type|subtype|subset|which [bt]\s*[- ]?cells?|populations|subpopulation|精细"
)
HEALTH = rx(r"健康|\bhealthy\b")
DONOR = rx(
    r"供者模型|健康.*对照|相对健康|供者.*比较|donor (?:comparisons?|models?|tests?)|healthy (?:controls?|donors?)|versus healthy"
)
EXCLUDE = rx(
    r"蛋白|文献|治疗|给药|用药|共表达|显著相关|对照组治疗|相关性|甲基|富集|空间|机制|假说|研究设计|program|protein|treatment|drug|correlation|cell communication|co.?express|study design|hypothes|spatial|bulk|methylation|anti-|literature|PubMed|across (?:disease|all studies)|全库|全图谱|所有疾病|换个问题"
)
DESCRIBE = rx(
    r"\bin [a-z]|检出|表达|哪边高|多少|项目数|来源|数值|这张图|当前|该图|结果|解释|汇总|中位|解读|组间|比例|高低|阳性|比较|更高|分母|统计|测量|观测|表达率|检出率|which|expression|express|detect|percent|median|fraction|positiv|prevalence|explain|source|compared?|where|measur|denominator|breakdown|view|expressing"
)
FOLLOW = rx(
    r"呢|这[些种个两]|各自|这些|两者|它们?|换成|改看|限定|只看|这些部位|各组织|和之前|再看|比较|那个|继续|其他|对照|同样|^那|来源|in each tissue|what about|which|only|these|both|here|compare|those|how many|across tissues|per tissue|limit|sources?|same"
)
ABUNDANCE = rx(r"细胞占比|细胞比例|构成|细胞组成|abundance|proportion of [tb] cells|composi")
ROLE = rx(r"作用|功能|扮演|roles?|function")
INFLAMED = rx(
    r"(?<![a-z-])inflamed\b|炎症(?:部位|组织|区域|皮肤|肠道|肠黏膜|黏膜|粘膜|标注)|发炎|炎性(?:黏膜|粘膜|组织|部位|皮肤|肠)"
)
LESIONAL = rx(r"(?<!非)皮损|(?<![a-z-])lesional\b")
MUCOSA = rx(r"黏膜|粘膜|\bmucosa[l]?\b")
CLEAR = rx(
    r"不限|所有样本|全部样本|所有组织标签|取消筛选|all samples|all (?:tissue|sample) labels|unfiltered|any inflammation status"
)
UNSUPPORTED = rx(
    r"非皮损|非炎症|未发炎|非炎性|unaffected|non[- ]?(lesional|inflamed)|adjacent|normal skin|uninflamed|uninjured"
)
LABELS = {
    "all": ("全部取材", "all samples"),
    "lesional": ("皮损", "lesional"),
    "inflamed": ("明确炎症标注", "labeled inflamed"),
    "mucosa": ("黏膜", "mucosa"),
    "inflamed_mucosa": ("明确炎症标注的黏膜", "inflamed mucosa"),
}


def choose(q, site):
    if CLEAR.search(q):
        return "all"
    if LESIONAL.search(q) and site == "Skin":
        return "lesional"
    m = bool(MUCOSA.search(q)) and site not in ("Skin", "Blood", "PBMC", "Brain")
    i = bool(INFLAMED.search(q))
    return "inflamed_mucosa" if m and i else "mucosa" if m else "inflamed" if i else "all"


def fmt(v):
    if v is None:
        return "—"
    return answers77.pct(v)


def spec(a, q):
    p = a.route(q)
    if (
        any(
            p[k]
            for k in (
                "accessions",
                "programs",
                "methyl",
                "spatial",
                "marker",
                "probes",
                "design",
                "diseases",
            )
        )
        or p.unrecognized69
        or len(p["genes"]) > 1
    ):
        return
    if len(p["populations"]) > 1 or len(p.subtypes) > 1:
        return
    pop = next(iter(p.subtypes or p["populations"]), None)
    return next(iter(p["genes"]), ""), pop, "subtype" if p.subtypes else "lineage", list(p.tissues)


def allowed(q):
    return not (
        CLINIC.search(q)
        or blocked(q)
        or EXCLUDE.search(q)
        or ABUNDANCE.search(q)
        or UNSUPPORTED.search(q)
    )


class Tissue:
    def __init__(self, a, e):
        self.a, self.e = a, e

    def free(self, q, h):
        if (
            not allowed(q)
            or _ordinal(q)
            or not (
                DESCRIBE.search(q) or ROLE.search(q) or DONOR.search(q) or (h and FOLLOW.search(q))
            )
        ):
            return
        scope = spec(self.a, q)
        if not scope:
            return
        gene, pop, level, sites = scope
        prior = ""
        if h and FOLLOW.search(q) and not RESET.search(q) and not (pop and gene and sites):
            for row in reversed(h[-5:]):
                text = row["question"]
                if not allowed(text):
                    break
                other = spec(self.a, text)
                if not other:
                    break
                g, k, ll, ss = other
                if not pop and k:
                    pop, level = k, ll
                if not gene and g:
                    gene = g
                if not sites and ss:
                    sites = ss
                if ss and not prior:
                    prior = text
                if gene and pop and sites or row.get("reset"):
                    break
        if not sites or len(sites) > 4 or not pop or any(s not in engine81.SITES for s in sites):
            return
        if level == "lineage" and pop not in self.e.b.C["lineages"]:
            return
        if level == "subtype" and pop not in self.e.b.C["subtypes"]:
            return
        example = False
        if not gene:
            if pop != "T cells" or not ROLE.search(q) or len(sites) < 2:
                return
            gene = "IL7R"
            example = True
        if DONOR.search(q) and HEALTH.search(q) and level == "lineage":
            return self.models(q, h, gene, sites, pop)
        if HEALTH.search(q) or DONOR.search(q):
            return
        # Multiple anatomical phrases may carry different modifiers. Literal labels take precedence.
        query = (
            q
            if not prior
            or any(p.search(q) for p in (CLEAR, LESIONAL, MUCOSA, INFLAMED))
            or scope[3]
            else prior
        )
        filters = {s: choose(query, s) for s in sites}
        if len(sites) > 1:
            for piece in re.split(
                r"与|和|以及|、|，|\band\b|\bversus\b|\bvs\.?\s", query, flags=re.I
            ):
                if not piece.strip():
                    continue
                t = self.a.route(piece).tissues
                if (
                    len(t) == 1
                    and t[0] in filters
                    and (MUCOSA.search(piece) or INFLAMED.search(piece) or LESIONAL.search(piece))
                ):
                    filters[t[0]] = choose(piece, t[0])
        return self.summary(q, h, gene, pop, level, filters, example=example)

    def current(self, q, h, v):
        if set(v) != tissue81.FIELDS | {"kind"}:
            raise ValueError
        query = {k: v[k] for k in tissue81.FIELDS}
        gene, sites, pop, level, _ = tissue81.parse(query)
        tissue81.get(self.e, query)
        if not allowed(q):
            return
        sc = spec(self.a, q)
        if not sc:
            return
        g, k, ll, ss = sc
        if k and k != pop:
            return
        if g and g != gene:
            return
        if ss and set(ss) != set(sites):
            return
        if HEALTH.search(q) and DONOR.search(q) and level == "lineage":
            return self.models(q, h, gene, sites, pop, v)
        if HEALTH.search(q) or not (DESCRIBE.search(q) or TOP.search(q)):
            return
        return self.summary(q, h, gene, pop, level, dict.fromkeys(sites, query["filter"]), chart=v)

    def emit(self, q, h, gene, pop, lead, tip, records, caption, link, chart):
        zh = bool(re.search("[一-鿿]", q))
        for i, r in enumerate(records):
            r["id"] = "T" + str(i + 1)
        out = answers77.wrap(chart, h, zh, caption, link, records, lead, tip, [gene])
        out["version"] = "HiMOAgent 81"
        out["trace"][0]["role"] = "Tissue selection"
        out["scope"].update(zh=zh, populations=[self.e.b.C["subtypes"].get(pop, pop)])
        if not chart:
            out.pop("chart", None)
            out["memory"].update(reset=not bool(h and FOLLOW.search(q)), intent="tissue")
        if not records:
            out["result"]["mode"] = "no_match"
        return out

    def summary(self, q, h, gene, pop, level, filters, example=False, chart=None):
        zh = bool(re.search("[一-鿿]", q))

        def t(c, e):
            return c if zh else e

        if not all(s in engine81.SITES for s in filters) or not 1 <= len(filters) <= 4:
            raise ValueError
        same = len(set(filters.values())) == 1

        def url(s, k=pop, l=level):
            return tissue81.link(tissue81.selection(gene, k, [s], l, filters[s]))

        first = next(iter(filters))
        link = (
            tissue81.link(tissue81.selection(gene, pop, filters, level, filters[first]))
            if same
            else url(first)
        )
        caption = gene + " · " + pop + " · " + (", ".join(filters) if same else first)
        records = []
        lead = []
        ranking = TOP.search(q) and level == "lineage" and not example
        for site, sel in filters.items():
            key = loc(dict(zh=zh), site)
            region = self.e.resolve(gene, [site], pop, level, **tissue81.FILTERS[sel])["regions"][
                site
            ]
            r = region["summary"]
            title = key + (" · " + LABELS[sel][0 if zh else 1] if sel != "all" else "")
            meta = {k: v for k, v in r.items() if not isinstance(v, list)}
            meta.update(site=site, gene=gene, population=pop, level=level, labels=sel)
            name = title + " · " + pop
            if not r["measured"]:
                msg = (
                    t("无符合标签的测量记录。", "No measured profiles matched these labels.")
                    if sel != "all"
                    else t("没有该细胞群的测量值。", "No measured profiles in this population.")
                )
                lead.append(title + " · " + msg)
            else:
                n, f, u = (
                    r["measured_projects"],
                    fmt(r["median_project_pct"]),
                    r["measured_sources"],
                )
                msg = t(
                    f"合并检出 {r['detected']:,}/{r['measured']:,} ({fmt(r['pooled_pct'])})，项目中位数 {f}。",
                    f"Pooled detection {r['detected']:,}/{r['measured']:,} ({fmt(r['pooled_pct'])}). Project median {f}.",
                )
                if ranking:
                    values = self.e.subtypes(gene, [site], pop, **tissue81.FILTERS[sel])["regions"][
                        site
                    ]["subtypes"]
                    ranked = sorted(
                        ((k, x) for k, x in values.items() if x["median_pct_ge20"] is not None),
                        key=lambda z: (-z[1]["median_pct_ge20"], -z[1]["projects_ge20"], z[0]),
                    )
                    if ranked:
                        parts = []
                        for label, sub in ranked[:2]:
                            rate, count = fmt(sub["median_pct_ge20"]), sub["projects_ge20"]
                            parts.append(
                                label + " " + rate + t(f"（{count} 项）", f" ({count} projects)")
                            )
                            records.append(
                                dict(
                                    kind="Tissue subtype",
                                    title=title + " · " + label,
                                    finding=t(
                                        f"{count} 个项目中位检出率 {rate}。",
                                        f"Median {rate} across {count} projects with at least 20 measurements.",
                                    ),
                                    url=url(site, label, "subtype"),
                                    stats=dict(
                                        gene=gene,
                                        site=site,
                                        population=label,
                                        level="subtype",
                                        labels=sel,
                                        projects_ge20=count,
                                        median_pct_ge20=sub["median_pct_ge20"],
                                    ),
                                )
                            )
                        lead.append(title + " · " + " / ".join(parts) + t("。", "."))
                    else:
                        lead.append(
                            title
                            + t(
                                "没有亚群达到每项目 20 条测量记录。",
                                " had no subtype with 20 measured profiles in any project.",
                            )
                        )
                else:
                    text = t(
                        f"{title}的项目检出率中位数为 {f}（{n} 个项目，{u} 个来源）。",
                        f"{title} had median detection of {f} across {n} projects from {u} sources.",
                    )
                    if re.search("合并|总共|汇总|pooled|total|how many cells", q, re.I):
                        text = title + " · " + msg
                    lead.append(text)
            records.append(
                dict(kind="Tissue summary", title=name, finding=msg, url=url(site), stats=meta)
            )
        if not same:
            matched = next(
                (r for r in records if r["kind"] == "Tissue summary" and r["stats"]["measured"]),
                None,
            )
            if matched:
                caption, link = matched["title"], matched["url"]
        if example:
            lead.insert(
                0,
                t(
                    "可用 IL7R 检出情况描述 T 细胞分布，功能需要其他证据。",
                    "IL7R detection provides an example of T-cell distribution. It does not establish function.",
                ),
            )
        else:
            lead.insert(0, gene + " · " + pop + " ·")
        tip = t(
            "打开分组织结果，核对每个项目的分母。",
            "Open the tissue summary for project counts and denominators.",
        )
        if ranking:
            tip = t(
                "亚群按每项目至少 20 条实测表达谱的检出率中位数排序。",
                "Subtype ranks use median detection across projects with at least 20 measured profiles for that subtype.",
            )
        if (
            all(not row["stats"].get("measured") for row in records)
            and not chart
            and any(f != "all" for f in filters.values())
        ):
            link = tissue81.link(tissue81.selection(gene, pop, filters, level, "all"))
            caption = t("查看全部取材", "See all samples")
        if "Skin" in filters and filters["Skin"] == "inflamed":
            tip = t(
                "皮肤可单独选择皮损标签。皮损和明确炎症标注分别统计。",
                "For skin, select Lesional separately. Lesion labels and explicit inflammation labels are counted separately.",
            )
        if "Gut" in filters and {"Colon", "Rectum", "Ileum"}.intersection(filters):
            tip = t(
                "肠道包含所选肠段，不能相加。",
                "Gut includes the selected intestinal segments. Do not add their counts.",
            )
        return self.emit(q, h, gene, pop, " ".join(lead), tip, records, caption, link, chart)

    def models(self, q, h, gene, sites, pop, chart=None):
        zh = bool(re.search("[一-鿿]", q))

        def t(c, e):
            return c if zh else e

        rows = [
            r
            for r in clinical70.query(gene=gene)["rows"]
            if r["level"] == "class"
            and r["label"] == pop
            and r["unit"] == "donor"
            and r["category"] == "control"
            and re.search(r"\bhealthy\b", r["ref"], re.I)
        ]
        seen = set()
        results = []
        notes = []
        for site in sites:
            region = loc(dict(zh=zh), site)
            tests = [r for r in rows if engine81._PATTERNS[site].search(r["tissue"])]
            n = len(tests)
            hits = sum(r["q"] < 0.05 for r in tests)
            if n:
                notes.append(
                    t(
                        f"{region}有 {n} 个供者模型，其中 {hits} 个 BH q < 0.05。",
                        f"{region} had {n} donor models, {hits} with BH q < 0.05.",
                    )
                )
                for r in tests:
                    if r["key"] in seen:
                        continue
                    seen.add(r["key"])
                    text = f"{r['case']} vs {r['ref']} ({r['n_case']} vs {r['n_ref']}) · log₂FC {r['effect']:+.3g} · BH q {r['q']:.3g}"
                    if r["q"] < 0.05:
                        notes.append(brief(r["project"]) + " · " + text + ".")
                    st = {
                        k: r[k]
                        for k in (
                            "key",
                            "source",
                            "case",
                            "ref",
                            "tissue",
                            "label",
                            "n_case",
                            "n_ref",
                            "unit",
                            "gene",
                            "effect",
                            "p",
                            "q",
                            "lo",
                            "hi",
                        )
                    }
                    results.append(
                        dict(
                            kind="Donor model",
                            title=brief(r["project"]) + " · " + r["tissue"],
                            finding=text,
                            url=r["url"],
                            stats=st,
                        )
                    )
            else:
                notes.append(t(f"{region}未收录对应模型。", f"No matching model for {region}."))
        results.sort(key=lambda x: x["stats"]["q"])
        caption = gene + " · " + pop + " · " + t("健康对照", "Healthy controls")
        lead = caption + " · " + " ".join(notes)
        tip = t(
            "供者模型使用原研究分组与明确的健康对照，未沿用表达图的取材筛选，也未直接检验组织间差异。",
            "Donor models use original study groups and explicitly healthy controls. They do not reapply the sample filters or test between-tissue differences.",
        )
        url = results[0]["url"] if results else "/gene?" + urlencode(dict(gene=gene))
        return self.emit(q, h, gene, pop, lead, tip, results, caption, url, chart)


def install(agent, engine):
    tissue = Tissue(agent, engine)
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        out = None
        if isinstance(chart, dict) and chart.get("kind") == "tissue":
            out = tissue.current(question, history, chart)
            chart = None
        if chart is None and not out:
            out = tissue.free(question, history)
        if not out:
            return old(question, online, emit, history, chart)
        if online:
            params = agent.route(question)
            params.update(out["scope"])
            terms = agent.literature_terms(params)
            if emit:
                emit(dict(phase="database", preview=out["result"]["answer"], scope=out["scope"]))
            out["literature"] = search(terms, 5) if terms else dict(status="no_terms", items=[])
        return out

    agent.run = run
    return tissue
