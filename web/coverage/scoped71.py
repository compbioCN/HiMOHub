"""Rebuild visible public evidence from identifiers. Never trust chart estimates or URLs."""

from datetime import datetime, timezone
from urllib.parse import urlencode
from types import MethodType
from collections import Counter
import re
import clinical70
from research66 import blocked
from immune69 import loc, brief
from evidence65 import fmt
from wire71 import post

PAIR = {"kind", "program", "a", "b", "siteA", "siteB"}
LAYER = {"category", "level", "gene"}
FIELDS = {
    "bulk": PAIR,
    "donor": PAIR | LAYER | {"pop70"},
    "gene": LAYER | {"kind", "site70", "pair70", "dx", "ids", "tech", "has"},
    "study": {"kind", "key", "gene", "flip", "id"},
}
LABELS = {
    "control": "Study controls",
    "treatment": "Treatment",
    "activity": "Activity or lesion",
    "disease": "Other diseases",
    "followup": "Follow-up",
    "any": "All comparisons",
}
LEVELS = {"class": "Cell type", "subtype": "Cell subtype", "any": "All levels", "all": "All cells"}
INTENT = re.compile(
    r"这[张两些个里边组幅几份项一]|哪[边一两些个组]|当前|两边|两[种个条件组]?(?:疾病|组织|部位|边|组|侧)|共同|同向|反向|都[测有显上下]|对照组|供者[数有多]|多少[个名组]|几名|显著|解读|解释|总结|升高|降低|上调|下调|重复验证|复现|校正|校验|样本量|看图|这个结果|证据如何|怎么看|说明什么|统计学|同一个人|配对吗|\b(?:this|these|those|current|here|both|shown|displayed|shared|overlap|significant|higher|lower|replicated|direction|donors|sample size|paired|interpret|explain|summari[sz]e|tested|significance|upregulated|downregulated|confidence intervals?)\b",
    re.I,
)
POINT = re.compile(
    r"这[张两些个里边幅项]|两边|当前|图中|图上|此图|两[种个]?(?:疾病|组织|部位|边|组)|\b(?:this|these|those|both|current|here|shown|displayed)\b",
    re.I,
)
OTHER = re.compile(
    r"假说|研究设计|文献|检索|论文|机制|推荐|临床试验|干预方案|全库|整个图谱|哪[些个]数据集|富集|空间定位|\b(?:design|papers?|recent|hypotheses|hypothesis|literature|mechanism|atlas.wide|datasets?|which genes define|enrichment|pathways?)\b",
    re.I,
)
CLINIC = re.compile(
    r"我.*(?:吃什么药|怎么用药|如何用药|药物剂量)|what (?:drug|medicine).*should i", re.I
)


def simple(v, fields):
    if not isinstance(v, dict) or set(v) != fields:
        raise ValueError("Invalid chart fields")
    if any(
        not isinstance(x, str)
        or len(x) > (1200 if k == "ids" else 190)
        or re.search(r"[\x00-\x1f]", x)
        for k, x in v.items()
    ):
        raise ValueError("Invalid filter")
    for x in v.values():
        x.encode()


def url(path, d):
    return path + "?" + urlencode({k: v for k, v in d.items() if v and k != "kind"})


def probability(v):
    if v is None:
        return "—"
    if not v:
        return fmt(v)
    for n in range(3, 18):
        text = f"{v:.{n}g}"
        if float(text) != 0.05 or v == 0.05:
            return text
    return str(v)


def donor_record(r, origin):
    study = brief(r["project"])
    n = (
        str(r["n_donors"]) + " pairs"
        if r["paired"]
        else str(r["n_case"]) + " vs " + str(r["n_ref"]) + " donors"
    )
    title = " · ".join(filter(None, [r.get("side"), study, r["tissue"], r["label"]]))
    line = f"{r['case']} vs {r['ref']} · {n} · log₂FC {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P {probability(r['p'])} · BH q {probability(r['q'])}"
    return dict(
        kind="Donor model",
        title=title,
        finding=line,
        url=r["url"] + ("&" + urlencode({"from70": origin}) if origin else ""),
        stats=r,
    )


def direction(row):
    return 0 if not row or row["q"] >= 0.05 else row["direction"]


class Views:
    def __init__(self, a, release, cat):
        self.a = a
        self.release = release
        self.dx = {d["disease_id"]: dict(d, ab=k) for k, d in a.dx.items()}
        self.settings = {(r["dx"], r["site"]) for r in release.programs["rows"]}
        self.programs = release.programs["programs"]
        self.tests = {(r["dx"], r["site"], r["family"]): r for r in release.programs["rows"]}
        self.models = {r["key"]: r for r in clinical70.catalog()}
        self.pops = {r["label"] for r in self.models.values()}
        self.studies = {str(t["id"]): t for t in cat["studies"]}
        self.lineages = set(cat["lineages"])
        self.sites = {r["site"] or r["tissue"] for r in self.models.values()}

    def validate(self, v):
        kind = v.get("kind") if isinstance(v, dict) else None
        if not isinstance(kind, str) or kind not in FIELDS:
            raise ValueError("Unknown view")
        simple(v, FIELDS[kind])
        if kind in ("bulk", "donor"):
            pairs = self.pair(v)
            if len(set(pairs)) != 2 or not all(pair in self.settings for pair in pairs):
                raise ValueError("Unsupported tissue")
            if v["program"] not in self.programs:
                raise ValueError("Program not available")
            if kind == "donor":
                if v["gene"] not in self.programs[v["program"]]["genes"]:
                    raise ValueError("Not a program member")
                if v["pop70"] and v["pop70"] not in self.pops:
                    raise ValueError("Unknown population")
        if kind in ("donor", "gene"):
            if v["category"] not in LABELS or v["level"] not in LEVELS:
                raise ValueError("Unknown level")
        if kind in ("gene", "study") and not re.fullmatch(r"[A-Z0-9_.-]{1,60}", v["gene"]):
            raise ValueError("Invalid symbol")
        if kind == "gene":
            if (
                v["dx"]
                and v["dx"] not in self.dx
                or v["site70"] != "any"
                and v["site70"] not in self.sites
            ):
                raise ValueError("Unknown tissue")
            if v["tech"] not in ("", "nucleus", "cell") or (
                v["has"] and v["has"] not in self.lineages
            ):
                raise ValueError("Unsupported filter")
            if v["pair70"] not in ("any", "paired", "unpaired"):
                raise ValueError("Invalid design")
            if v["ids"] and not set(v["ids"].split(",")) <= self.studies.keys():
                raise ValueError("Invalid study")
        if kind == "study":
            m = self.models.get(v["key"])
            if not m or str(m["id"]) != v["id"] or v["flip"] not in ("0", "1"):
                raise ValueError("Invalid model")
        return dict(v)

    def pair(self, v):
        return [(v[k.lower()], v["site" + k]) for k in "AB"]

    def context(self, v):
        kind = v["kind"]
        if kind in ("bulk", "donor"):
            keys = [d for d, t in self.pair(v)]
            places = " / ".join(
                self.dx[d]["ab"] + " · " + site.replace("_", " ") for d, site in self.pair(v)
            )
            topics = [v["program"], places]
            if kind == "donor":
                topics.extend([v["gene"], LABELS[v["category"]], v["pop70"] or LEVELS[v["level"]]])
            dest = url("/program-compare", dict(v, layer="donor" if kind == "donor" else ""))
        elif kind == "gene":
            keys = [v["dx"]] if v["dx"] else []
            topics = [
                v["gene"],
                self.dx[v["dx"]]["ab"] if keys else "All diseases",
                v["site70"] if v["site70"] != "any" else "",
                LABELS[v["category"]],
                LEVELS[v["level"]],
                v["pair70"] if v["pair70"] != "any" else "",
                v["has"],
                v["tech"],
            ]
            dest = url(
                "/gene",
                dict(
                    view="donor",
                    **{("scope70" if k == "level" else k): x for k, x in v.items() if x != "any"},
                ),
            )
        else:
            m = self.models[v["key"]]
            keys = [m["dx"]] if m["dx"] else []
            topics = [v["gene"], brief(m["project"]), m["label"], m["tissue"]]
            dest = url(
                "/study",
                dict(id=m["id"], tab="genes", model=m["key"], reverse71=v["flip"], gene=v["gene"]),
            )
        return (
            " · ".join(filter(None, topics)),
            dest,
            [self.dx[k]["ab"] for k in dict.fromkeys(keys)],
        )

    def bulk(self, v, zh):
        tr = lambda cn, en: cn if zh else en
        key = v["program"]
        pairs = self.pair(v)
        tests = [self.tests.get((*pair, key)) for pair in pairs]
        records = []
        signals = []
        observed = []
        for side, (d, site), r in zip("AB", pairs, tests):
            place = self.dx[d]["ab"] + " · " + site.replace("_", " ")
            if not r:
                signals.append(place + tr(" 未做复现检验", " was not tested"))
                continue
            up = direction(r)
            change = (
                tr("升高", "higher")
                if up > 0
                else tr("降低", "lower")
                if up < 0
                else tr("未通过复现检验", "did not pass replication")
            )
            signals.append(f"{place} {change} (q={probability(r['q'])})")
            studies = self.release.sources["|".join((d, site, key))]
            observed.append({s["block"] for s in studies})
            for s in studies:
                stats = dict(side=side, dx=d, site=site, program=key, replication_q=r["q"], **s)
                line = f"{s['group1']} vs {s['group0']} · {s['case']} vs {s['ref']} {s['unit']} · Δ {s['effect']:+.3g} (95% CI {s['lo']:.3g}, {s['hi']:.3g}) · q {probability(s['q'])}"
                records.append(
                    dict(
                        kind="Program source",
                        title=side + " · " + place + " · " + brief(s["project"]),
                        finding=line,
                        url="/assay?idx=" + str(s["id"]),
                        stats=stats,
                    )
                )
        ab = direction(tests[0]) * direction(tests[1])
        if ab:
            lead = tr(
                "两项比较的程序变化方向" + ("一致。" if ab > 0 else "相反。"),
                "The program replicated in "
                + ("the same direction." if ab > 0 else "opposite directions."),
            )
        else:
            lead = tr(
                "没有两边均通过校正的复现证据。",
                "Replication was not established in both settings.",
            )
        overlap = len(observed[0] & observed[1]) if len(observed) == 2 else 0
        answer = (
            lead
            + " "
            + self.programs[key]["name"]
            + " · "
            + tr("，", ", ").join(signals)
            + tr("。", ". ")
        )
        if overlap:
            answer += tr(
                f"两边有 {overlap} 个来源组重叠。",
                f"The settings share {overlap} source group(s). ",
            )
        answer += tr(
            "各自与原研究参照组比较，未直接比较两组。",
            "Each setting uses its own reference. There is no direct comparison here.",
        )
        return answer, records, ""

    def gene(self, v, zh, q=""):
        import donor71

        ids = set(v["ids"].split(",")) if v["ids"] else set()

        def keep(r):
            study = self.studies[str(r["id"])]
            return (
                (not ids or str(r["id"]) in ids)
                and (not v["tech"] or v["tech"] in study["modality"])
                and (not v["has"] or v["has"] in study["lineage"])
                and v["site70"] in ("any", r["site"] or r["tissue"])
                and v["pair70"] in ("any", "paired" if r["paired"] else "unpaired")
                and v["category"] in ("any", r["category"])
                and v["level"] in ("any", r["level"])
            )

        d = clinical70.query(dx=v["dx"], gene=v["gene"])
        rows = [r for r in d["rows"] if keep(r)]
        tr = lambda c, e: c if zh else e
        if not rows:
            model = any(keep(r) for r in clinical70.catalog(dx=v["dx"]))
            return (
                tr(
                    "筛选范围内有供者模型，但没有这个基因的检验。",
                    "No test for this gene in the selected models.",
                )
                if model
                else tr(
                    "筛选范围内没有匹配的供者模型。", "No donor model matches the selected filters."
                ),
                [],
                "",
            )
        n = len(rows)
        nstudies = len({t["project"] for t in rows})
        groups = len({t["cid"] for t in rows})
        hit = [r for r in rows if r["q"] is not None and r["q"] < 0.05]
        up = sum(r["effect"] > 0 for r in hit)
        down = sum(r["effect"] < 0 for r in hit)
        g = v["gene"]
        answer = tr(
            f"{g} 在 {nstudies} 个项目的 {groups} 项比较中有 {n} 个模型。按各模型的第一组相对参照组，{up} 个模型升高，{down} 个降低（模型内 BH q < 0.05）。",
            f"{g} was tested in {n} models across {groups} contrasts in {nstudies} studies. The first group had higher expression in {up} models and lower expression in {down} (within-model BH q < 0.05).",
        )
        for level, cn, en in [("class", "细胞大类", "cell types"), ("subtype", "亚群", "subtypes")]:
            matches = Counter(
                (r["label"], r["effect"] > 0) for r in hit if r["level"] == level and r["effect"]
            )
            if not matches:
                continue

            def label(name):
                return donor71.POPULATIONS.get(name, name) if zh else name

            names = [
                f"{label(name)} {'↑' if pos else '↓'} ×{count}"
                for (name, pos), count in matches.most_common(3)
            ]
            if len(matches) > 3:
                names.append(tr("等", "…"))
            answer += tr(
                f"显著的{cn}模型包括" + "、".join(names) + "。",
                f" Significant {en} by model count include " + ", ".join(names) + ".",
            )
        if donor71.DONORS.search(q):
            answer = donor71._donors(rows, tr) + tr("。", ". ") + answer
        if donor71.STAT.search(q):
            raw = sum(r["p"] is not None and r["p"] < 0.05 for r in rows)
            answer = (
                tr(
                    f"按原始 P < 0.05 有 {raw}/{n} 个模型达标，按模型内 BH q < 0.05 有 {len(hit)}/{n} 个。",
                    f"{raw}/{n} models passed raw P < 0.05 and {len(hit)}/{n} passed within-model BH q < 0.05. ",
                )
                + answer
            )
        if len({r["category"] for r in rows}) > 1:
            answer += tr(
                "这里包含不同类型的比较，不能合并为同一个疾病效应。",
                " These comparisons address different questions and do not estimate a single disease effect.",
            )
        if n > groups:
            answer += tr(
                "同一比较的多个模型可能共用供者。", " Models from one contrast can share donors."
            )
        return answer, rows, ""

    def study(self, v, zh, origin):
        m = self.models[v["key"]]
        d = clinical70.query(m["dx"], m["site"], v["gene"])
        r = next((r for r in d["rows"] if r["key"] == v["key"]), None)
        if not r:
            return (
                (
                    "这个供者模型未检验所选基因。"
                    if zh
                    else "This donor model has no test for the selected gene."
                ),
                [],
                "",
            )
        if v["flip"] == "1":
            r = dict(
                r,
                case=r["ref"],
                ref=r["case"],
                effect=-r["effect"],
                lo=-r["hi"],
                hi=-r["lo"],
                n_case=r["n_ref"],
                n_ref=r["n_case"],
                dx=r["ref_dx"],
                ref_dx=r["dx"],
                disease=r["ref_disease"],
                ref_disease=r["disease"],
            )
        r = dict(r, url=origin, reversed=v["flip"] == "1")
        tr = lambda c, e: c if zh else e
        change = (
            tr("升高", "higher")
            if r["effect"] > 0
            else tr("降低", "lower")
            if r["effect"] < 0
            else tr("相同", "unchanged")
        )
        evidence = (
            tr("通过", "passed")
            if r["q"] is not None and r["q"] < 0.05
            else tr("未通过", "did not pass")
        )
        n = (
            tr(f"{r['n_donors']} 名供者配对", f"{r['n_donors']} paired donors")
            if r["paired"]
            else tr(
                f"{r['n_case']} 与 {r['n_ref']} 名供者", f"{r['n_case']} vs {r['n_ref']} donors"
            )
        )
        contrast = r["case"] + " vs " + r["ref"]
        measure = f"log₂FC {r['effect']:+.3g}, BH q = {probability(r['q'])}"
        return (
            tr(
                f"{contrast}（{n}），{r['label']} 中 {r['gene']} 的表达估计值{change}，{evidence}模型内多重检验校正（{measure}）。",
                f"{contrast} ({n}). Estimated {r['gene']} expression in {r['label']} was {change} and {evidence} the within-model BH threshold ({measure}).",
            ),
            [r],
            "",
        )

    def respond(self, q, v, history):
        import donor71

        zh = bool(re.search("[一-鿿]", q))
        q0 = re.sub(r"^(?:回到第\s*\d+\s*轮，|Back to turn \d+, )", "", q, flags=re.I)
        if blocked(q) or CLINIC.search(q) or OTHER.search(q0):
            return
        kind = v["kind"]
        plan = self.a.route(q0)
        short = (
            kind == "donor"
            and bool(plan["genes"] or plan["populations"])
            and bool(re.search(r"呢[?？。 ]*$|^(?:what about|how about)\b", q0.strip(), re.I))
        )
        hinted = (
            short
            or donor71.DONORS.search(q0)
            or donor71.STAT.search(q0)
            or donor71.TESTED.search(q0)
        )
        if not hinted and not INTENT.search(q0):
            return
        if (
            short
            and len(plan["genes"]) == 1
            and plan["genes"][0] in self.programs[v["program"]]["genes"]
        ):
            v = dict(v, gene=plan["genes"][0])
        caption, origin, ds = self.context(v)
        if (
            plan["accessions"]
            or set(plan["genes"]) - {v.get("gene")}
            or set(plan["diseases"]) - set(ds)
        ):
            return
        if plan["programs"] and any(
            x not in (v.get("program"), self.programs.get(v.get("program"), {}).get("name"))
            for x in plan["programs"]
        ):
            return
        if (
            not short
            and not POINT.search(q0)
            and (
                plan["diseases"]
                or plan.tissues
                or plan["populations"]
                or plan["genes"]
                and kind != "study"
            )
        ):
            return
        if (
            kind in ("donor", "bulk")
            and plan.tissues
            and not set(plan.tissues) <= {v["siteA"], v["siteB"]}
        ):
            return
        if kind == "donor" and len(plan["populations"]) == 1 and v["level"] in ("class", "any"):
            name = plan["populations"][0]
            if name not in self.pops:
                return
            v = dict(v, pop70=name, level="class")
            caption, origin, ds = self.context(v)
        elif plan["populations"] and (
            kind != "study" or plan["populations"] != [self.models[v["key"]]["label"]]
        ):
            return
        if kind == "bulk" and re.search(
            "哪些细胞|哪些亚群|cell types|cell groups|cell populations", q0, re.I
        ):
            answer = (
                "当前是组织层面的程序复现结果。切换到 Single-cell donor effects，再选择一个成员基因查看细胞群。"
                if zh
                else "These are tissue-level program results. Choose Single-cell donor effects and a program gene to compare cell populations."
            )
            records = []
            tip = ""
            focus = []
        elif kind == "bulk":
            answer, records, tip = self.bulk(v, zh)
            focus = [
                next((r["stats"]["id"] for r in records if r["stats"]["side"] == s), None)
                for s in "AB"
            ]
        else:
            if kind == "donor":
                data = donor71.summarize(q0, v)
                if not data:
                    return
                answer, rows, tip, focus = (data[k] for k in ("answer", "rows", "next", "focus"))
            else:
                if kind == "gene":
                    answer, rows, tip = self.gene(v, zh, q0)
                else:
                    answer, rows, tip = self.study(v, zh, origin)
                focus = [
                    r["key"]
                    for r in sorted(rows, key=lambda r: r["q"] if r["q"] is not None else 2)[:3]
                ]
            records = [donor_record(r, origin if kind != "study" else "") for r in rows]
        refs = []
        ids = []
        for i, r in enumerate(records, 1):
            r["id"] = "V" + str(i)
            ids.append(r["id"])
            if r["stats"].get("key", r["stats"]["id"]) in focus and len(refs) < 4:
                refs.append(dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]))
        scope = dict(
            zh=zh,
            genes=[v["gene"]] if "gene" in v else [],
            diseases=ds,
            programs=[self.programs[v["program"]]["name"]] if "program" in v else [],
            populations=[v["pop70"]] if v.get("pop70") else [],
        )
        return dict(
            version="HiMOAgent 71",
            date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            scope=scope,
            records=records,
            chart=v,
            view71=dict(url=origin, label=caption),
            memory=dict(topic=caption, available=len(history), intent="chart", reset=True),
            trace=[dict(role="Public chart", status="ok", count=len(records))],
            literature=dict(status="off", items=[]),
            result=dict(
                mode="records" if records else "no_match",
                answer=answer,
                next=tip,
                evidence=refs,
                ids=ids,
            ),
        )


def install(agent, release, cat):
    if hasattr(agent, "views71"):
        return
    core = agent.run
    views = agent.views71 = Views(agent, release, cat)

    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is not None:
            v = views.validate(chart)
            result = views.respond(question, v, history)
            if result is not None:
                return result
        return core(question, online, emit, history)

    agent.run = run
    agent.post = MethodType(post, agent)
