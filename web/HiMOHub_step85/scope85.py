"""Exact donor controls across the public assay result, conversation and return path."""

from urllib.parse import urlencode, urlsplit, parse_qsl
from collections import Counter
from datetime import datetime, timezone
import re
import answers81, tissue81, engine81, scoped71 as s, clinical70, donor71
from immune69 import brief

HEALTHY = {"healthy controls", "healthy control", "healthy donor", "healthy"}


def healthy(r):
    return r["category"] == "control" and r["ref"].strip().casefold() in HEALTHY


def rx(x):
    return re.compile(x, re.I)


HEALTH = rx(
    r"健康(?:参照|对照|样本|人|供者|个体|基线)|只看健康|(?:\bhealthy\b)(?!\s*(?:vs|versus))"
)
ALLCONTROL = rx(
    r"(?:回到|切换到|改成|改看|所有|全部|放宽|选择)(?:原有|所有|全部)?(?:研究|原研究)?(?:对照|参照)|study controls|all controls|study references"
)
SOURCE = rx(
    r"项目|来源|研究编号|哪个队列|哪些研究|数据集编号|studies|projects?|cohorts?|sources?|accessions?"
)
CONSIST = rx(
    r"一致|相反|都是|都升高|方向|都上调|都下调|升高|降低|上调|下调|higher|lower|concord|consisten|agree|disagree|direction|upregula|downregula"
)
LIT = rx(
    r"文献.*(?:矛盾|冲突|一致)|(?:原始|原文).*文献|(?:paper|literature|published|publication).*(?:contradict|conflict|agree|consistent)"
)
INTENT = rx(
    r"当前|这些|哪几|有多少|显著|检验|统计|哪个|结果|概括|回到|证据|这张|解读|供者|几人|分析|判断|效应|how many|summary|interpret|this|current|sample size|which|contrast|evidence|test|donor|models?|positive|significant|statistics"
)
SWITCH = rx(
    r"^(?:(?:那|换为|换成|改成|改为|改看|切换到|看一下|换到|再看|看下)\s*|(?:switch to|how about|what about|show|now|use|instead try)\s+)([A-Za-z0-9_.-]+?)(?:\s*(?:呢|如何|怎么样|instead|please))?[。？?. ]*$|^([a-zA-Z0-9_.-]+)\s*呢[？? ]*$"
)
DANGER = rx(
    r"药物|处方|给药|诊断|怎么治|机制|研究设计|推荐|怎么用|假说|个体建议|剂量|my treatment|diagnos|hypoth|design a study|mechanism|prescri"
)


def origin(views, value):
    if (
        not isinstance(value, str)
        or not value.startswith("/program-compare?")
        or len(value) > 1000
        or "#" in value
        or any(ord(ch) < 32 for ch in value)
    ):
        raise ValueError
    pairs = parse_qsl(
        urlsplit(value).query, max_num_fields=14, keep_blank_values=True, strict_parsing=True
    )
    v = dict(pairs)
    rules = {
        "a",
        "b",
        "siteA",
        "siteB",
        "program",
        "programB",
        "q",
        "show",
        "ref80",
        "layer",
        "gene",
        "category",
        "level",
        "pop70",
    }
    if set(v) - rules or len(v) != len(pairs):
        raise ValueError
    if any((v.get(k), v.get("site" + k.upper())) not in views.settings for k in ("a", "b")):
        raise ValueError
    if (
        v.get("program") not in views.programs
        or v.get("programB")
        and v["programB"] not in views.programs
    ):
        raise ValueError
    if v.get("layer") not in ("donor", "bulk", "", None) or v.get("ref80") not in (
        "healthy",
        "",
        None,
    ):
        raise ValueError
    if (
        v.get("level")
        and v["level"] not in s.LEVELS
        or v.get("category")
        and v["category"] not in s.LABELS
    ):
        raise ValueError
    if v.get("pop70") and v["pop70"] not in views.pops:
        raise ValueError
    if v.get("gene") and v["gene"] not in views.programs[v["program"]]["genes"]:
        raise ValueError
    if v.get("show") not in (
        "",
        "up",
        "down",
        "all",
        "opposite",
        "one",
        "neither",
        "missing",
        None,
    ):
        raise ValueError
    if not re.fullmatch(r"[\w +./-]{0,96}", v.get("q", "")):
        raise ValueError
    return "/program-compare?" + urlencode(pairs)


def subset(views, v, rows):
    projects = set(v["ids"].split(",")) if v["ids"] else None

    def keep(r):
        st = views.studies[str(r["id"])]
        return (
            (not projects or str(r["id"]) in projects)
            and (not v["tech"] or v["tech"] in st["modality"])
            and (not v["has"] or v["has"] in st["lineage"])
            and v["site70"] in ("any", r["site"] or r["tissue"])
            and v["pair70"] in ("any", "paired" if r["paired"] else "unpaired")
            and (
                healthy(r)
                if v["category"] == "healthy"
                else v["category"] in ("any", r["category"])
            )
            and v["level"] in ("any", r["level"])
            and (not v.get("cell84") or r["label"] == v["cell84"])
        )

    return [r for r in rows if keep(r)]


def signs(rows):
    n = len(rows)
    pos = sum(x["effect"] > 0 for x in rows)
    neg = sum(x["effect"] < 0 for x in rows)
    up = sum(x["effect"] > 0 and x["q"] is not None and x["q"] < 0.05 for x in rows)
    down = sum(x["effect"] < 0 and x["q"] is not None and x["q"] < 0.05 for x in rows)
    return n, pos, neg, up, down


def detail(q, rows, zh):
    if not rows:
        return ""

    def t(c, e):
        return c if zh else e

    extra = []
    if CONSIST.search(q):
        grouped = {}
        for x in rows:
            grouped.setdefault(x["project"], set()).add(int(x["effect"] > 0) - int(x["effect"] < 0))
        pos = sum(g == {1} for g in grouped.values())
        neg = sum(g == {-1} for g in grouped.values())
        n = len(grouped)
        phrase = (
            t(
                "只有一个项目，无法判断跨项目一致性。",
                "Only one project was tested. Cross-project agreement cannot be assessed.",
            )
            if n == 1
            else t(
                f"按效应方向，{n} 个项目中 {pos} 个全为正、{neg} 个全为负，其余存在零值或方向不一致。",
                f"By effect sign, {pos}/{n} projects were entirely positive and {neg}/{n} entirely negative. Any others had mixed signs or zero effects.",
            )
        )
        extra.append(phrase)
    if SOURCE.search(q):
        codes = list(dict.fromkeys(brief(r["project"]) for r in rows))
        extra.append(
            t("项目包括 ", "Projects include ")
            + ", ".join(codes[:8])
            + (" …" if len(codes) > 8 else "")
            + t("。", ".")
        )
    if LIT.search(q):
        extra.append(
            t(
                "当前结果来自原始供者模型。还需逐篇核对文献的取材、细胞群和比较方向，才能判断是否矛盾。",
                "The donor models alone cannot establish a conflict with a publication. Match its tissue, cell type and comparison direction.",
            )
        )
    return " ".join(extra)


def install(agent, tissue, genemap):
    views = agent.views71
    valid0, base0, respond0 = views.validate, views.context, views.respond

    def validate(v):
        if not isinstance(v, dict) or v.get("kind") != "gene":
            return valid0(v)
        current = v.copy()
        src = origin(views, current.pop("from85")) if "from85" in current else None
        explicit = current.get("category") == "healthy"
        if explicit:
            current["category"] = "control"
        out = valid0(current)
        if src:
            out["from85"] = src
        if explicit:
            out["category"] = "healthy"
        return out

    def context(v):
        if v["kind"] != "gene":
            return base0(v)
        use = v.copy()
        src = use.pop("from85", "")
        explicit = use["category"] == "healthy"
        if explicit:
            use["category"] = "control"
        label, link, disease = base0(use)
        if explicit:
            label = label.replace("Study controls", "Healthy controls")
            link = link.replace("category=control", "category=healthy")
        if src:
            link += "&" + urlencode(dict(from70=src))
        return label, link, disease

    views.validate, views.context = validate, context

    def update(question, gene):
        switch = SWITCH.fullmatch(question)
        if not switch:
            return gene
        sym = (switch[1] or switch[2]).rstrip(".").upper()
        if sym in genemap:
            return sym
        if sym in {
            "结果",
            "对照",
            "这些",
            "具体",
            "项目",
            "来源",
            "治疗前",
            "其他",
            "供者",
            "方向",
        }:
            return gene

    def respond(question, v, h):
        if v["kind"] != "gene":
            return respond0(question, v, h)
        q = re.sub(r"^(?:回到第\s*\d+\s*轮，|Back to turn \d+, )", "", question, flags=re.I).strip()
        if s.blocked(question) or DANGER.search(q) or s.CLINIC.search(q):
            return
        active = v["category"] == "healthy"
        healthy_only = bool(HEALTH.search(q))
        switch = SWITCH.fullmatch(q)
        if (
            not active
            and not healthy_only
            and not ALLCONTROL.search(q)
            and not SOURCE.search(q)
            and not CONSIST.search(q)
            and not LIT.search(q)
            and not switch
        ):
            return respond0(question, v, h)
        gene = update(q, v["gene"])
        if not gene:
            return
        text = re.sub(re.escape(v["cell84"]), " ", q, flags=re.I) if v.get("cell84") else q
        p = agent.route(text)
        if not switch:
            if set(p["genes"]) - {gene} or p["accessions"] or p["programs"] or p.subtypes:
                return
            if set(p["populations"]) - {v.get("cell84")}:
                return
            if p.tissues and set(p.tissues) != {v["site70"]}:
                return
            if p["diseases"] and set(p["diseases"]) - set(context(v)[2]):
                return
            if not any(
                k.search(q) for k in (HEALTH, ALLCONTROL, SOURCE, CONSIST, LIT, INTENT, s.INTENT)
            ):
                return
        if not active and not healthy_only and not v.get("cell84") and not switch:
            return respond0(question, v, h)
        if re.search(
            r"不要健康|排除健康|非健康|unhealthy|exclude healthy|without healthy|not healthy",
            q,
            re.I,
        ):
            return
        conflict = healthy_only and v["category"] not in ("any", "healthy", "control")
        category = (
            v["category"]
            if conflict
            else "healthy"
            if healthy_only
            else "control"
            if ALLCONTROL.search(q)
            else v["category"]
        )
        v = dict(v, category=category, gene=gene)
        caption, link, ds = context(v)
        zh = bool(re.search("[一-鿿]", q))

        def t(c, e):
            return c if zh else e

        rows = [] if conflict else subset(views, v, clinical70.query(dx=v["dx"], gene=gene)["rows"])
        parts = [
            gene,
            v.get("cell84"),
            ds[0] if ds else None,
            v["site70"] if v["site70"] != "any" else None,
        ]
        if category == "healthy":
            parts.append(t("健康对照", "Healthy controls"))
        if v["pair70"] != "any":
            parts.append(v["pair70"])
        title = " · ".join(x for x in parts if x)
        tip = ""
        if conflict:
            body = t(
                "当前比较类型与健康对照不重叠。保留当前分组，未合并治疗或随访记录。",
                "The selected comparison type and healthy controls do not overlap.",
            )
            tip = t(
                "在参照选择中切换至健康对照。", "Select healthy controls in the reference menu."
            )
        elif not rows:
            n = len(subset(views, v, clinical70.catalog(dx=v["dx"])))
            body = (
                t(
                    f"匹配的 {n} 个供者模型均未检验该基因。",
                    f"No matching model tested this gene ({n} eligible).",
                )
                if n
                else t("当前范围没有对应供者模型。", "No donor models matched these criteria.")
            )
        else:
            n, pos, neg, up, down = signs(rows)
            count = len(set(r["source"] for r in rows))
            if n == 1:
                r = rows[0]
                passed = r["q"] is not None and r["q"] < 0.05
                direction = t("升高", "higher") if r["effect"] > 0 else t("降低", "lower")
                effect = f"log₂FC {r['effect']:+.3g}, P {s.probability(r['p'])}, BH q {s.probability(r['q'])}"
                body = t(
                    f"仅 {brief(r['project'])} 有 1 个匹配模型。"
                    + (f"相对参照组{direction}" if passed else "未通过多重校正")
                    + f"（{effect}）。",
                    f"{brief(r['project'])} was the only match. "
                    + (
                        f"Expression was {direction} than in the reference"
                        if passed
                        else "The difference did not pass multiple-testing correction"
                    )
                    + f" ({effect}).",
                )
            else:
                body = t(
                    f"{count} 组来源有 {n} 个模型。与各自参照组相比，{up} 个显著上调，{down} 个显著下调（模型内 BH q < 0.05）。",
                    f"{n} models from {count} source"
                    + ("s" if count != 1 else "")
                    + f". Higher expression in {up}, lower in {down} (within-model BH q < 0.05).",
                )
                if donor71.STAT.search(q):
                    raw = sum(r["p"] is not None and r["p"] < 0.05 for r in rows)
                    body += t(f"原始 P < 0.05 有 {raw}/{n} 个。", f" Raw P < 0.05 in {raw}/{n}.")
                if len({r["category"] for r in rows}) > 1:
                    tip = t(
                        "不同研究问题按原分组分别解读。", "Interpret each study arm separately."
                    )
            if donor71.DONORS.search(q):
                body += " " + donor71._donors(rows, t) + t("。", ".")
            extra = detail(q, rows, zh)
            if extra:
                body += " " + extra
        body = title + " · " + body
        records = [dict(s.donor_record(r, link), id="V" + str(i + 1)) for i, r in enumerate(rows)]
        refs = [
            dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in records[:4]
        ]
        return dict(
            version="HiMOAgent 85",
            date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            scope=dict(
                zh=zh,
                genes=[gene],
                diseases=ds,
                populations=[v["cell84"]] if v.get("cell84") else [],
            ),
            records=records,
            chart=v,
            view71=dict(url=link, label=caption),
            memory=dict(topic=caption, available=len(h), intent="chart", reset=True),
            trace=[dict(role="Donor models", status="ok", count=len(records))],
            literature=dict(status="off", items=[]),
            result=dict(
                mode="records" if records else "no_match",
                answer=body,
                next=tip,
                evidence=refs,
                ids=[r["id"] for r in records],
            ),
        )

    views.respond = respond
    current0 = tissue.current

    def current(q, h, chart):
        v = chart.copy()
        mode = v.pop("evidence85", None)
        if "evidence85" in chart and mode != "healthy":
            raise ValueError
        if set(v) != tissue81.FIELDS | {"kind"}:
            raise ValueError
        query = {k: v[k] for k in tissue81.FIELDS}
        g, ss, pop, level, flags = tissue81.parse(query)
        if (
            level == "lineage"
            and (mode or HEALTH.search(q))
            and not DANGER.search(q)
            and not s.blocked(q)
            and not s.CLINIC.search(q)
        ):
            gene = update(q, g)
            if not gene:
                return
            info = agent.route(q)
            if not SWITCH.fullmatch(q):
                if (
                    set(info["genes"]) - {g}
                    or set(info["populations"]) - {pop}
                    or info["diseases"]
                    or info["accessions"]
                    or info["programs"]
                    or info.subtypes
                ):
                    return
                if info.tissues and set(info.tissues) != set(ss):
                    return
                if not any(k.search(q) for k in (HEALTH, INTENT, SOURCE, CONSIST, LIT)):
                    return current0(q, h, v)
            if re.search(r"非健康|排除健康|exclude healthy|without healthy|unhealthy", q, re.I):
                return
            tissue81.get(tissue.e, query)
            d = tissue.models(q, h, gene, ss, pop, dict(v, gene=gene, evidence85="healthy"))
            zh = d["scope"]["zh"]
            included = [r["stats"] for r in d["records"]]
            if included and (CONSIST.search(q) or SOURCE.search(q) or LIT.search(q)):
                raw = {r["key"]: r for r in clinical70.query(gene=gene)["rows"]}
                rows = [raw[r["key"]] for r in included]
                d["result"]["answer"] += " " + detail(q, rows, zh)
            d["version"] = "HiMOAgent 85"
            return d
        return current0(q, h, v)

    tissue.current = current
