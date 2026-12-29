"""Single-gene partner lookup from the existing project-means browser.

Each request supplies the gene and project scope explicitly. No context inference,
new statistics, user text, client-provided results or third-party calls.
"""

import re
from urllib.parse import urlencode
from math import ceil


def rx(s):
    return re.compile(s, re.I)


# Keep cell-level co-detection, named pairs and other analysis intents independent.
CORRELATION = rx(r"(?<![a-z])correlat(?:e[ds]?|ions?|ing)(?![a-z])|相关")
GENES = rx(r"(?<![a-z])(?:genes?|partners?)(?![a-z])|基因")
REQUEST = rx(
    r"(?<![a-z])(?:what|which|show|rank|list|find|top|strongest|most|partners)(?![a-z])|哪些|哪个|哪一?个|什么|列出|最强|最高|最相关|排序|排名|相关基因|前\s*\d+"
)
SEPARATE = rx(
    r"同一?(?:个)?细胞|逐细胞|细胞内|细胞层面|共表达|共检出|共同表达|相关通路|相关疾病|(?:co[- ]?(?:express|detect)|cell[- ]by[- ]cell|single[- ]cell|same cells?|individual cells?|per[- ]cell|within[- ]cell(?:s|\b)|within (?:each|the same|individual) cell|each cell|same-cell|cell[- ]level|cellular correlation|correlated (?:pathways|diseases)|leave[- ]one[- ]out)",
)
ALL = rx(
    r"全图谱|整个图谱|全部项目|所有项目|(?<![a-z])(?:the (?:whole |entire )?atlas|(?:all|across the) (?:atlas )?projects|atlas[- ]wide|all diseases)(?![a-z])"
)
NEG = rx(r"(?<![a-z])(?:negative(?:ly)?|inverse(?:ly)?)(?![a-z])|负相关")
POS = rx(r"(?<![a-z])positive(?:ly)?(?![a-z])|正相关")
NUM = rx(
    r"(?<![a-z])top\s*(\d+)(?![a-z0-9])|(?:前\s*)?(\d+)\s*个(?=\s*基因)|前\s*(\d+)(?![a-z0-9])"
)
SINGULAR = rx(r"\b(?:which|what) (?:other )?gene\b|哪一?个基因|的基因是什么")
# Only consume the standard wording. A remaining restriction cannot be dropped.
FILL = rx(
    r"(?<![a-z0-9_])(?:which|what|show|give|list|find|rank|me|please|are|is|does|do|that|have|has|with|of|on|in|within|among|from|for|across|by|the|a|its|other|these|expression|expressed|genes?|partners?|most|strongest|highest|strongly|strong|highly|top|pearson|mean|means|average|positive(?:ly)?|negative(?:ly)?|inverse(?:ly)?|correlat(?:e[ds]?|ions?|ing)|projects?|class|atlas|tagged)(?![a-z0-9_])|请问|帮我|给出|找出|列出|显示|强度|排序|排名|哪些|哪一?个|什么|其他|其它|基因|相关性?|表达量?|项目|图谱|皮尔逊|平均|最高|最强|最为|高度|关联|[请在与和中内里的是有最正负按对么呢吗呈]|[\s,.，。？?!！:：()（）]"
)


def parse(a, engine, q):
    if (
        not isinstance(q, str)
        or len(q) > 260
        or not CORRELATION.search(q)
        or not GENES.search(q)
        or not REQUEST.search(q)
        or SEPARATE.search(q)
    ):
        return
    from reply140 import detection
    from rank104 import scope104
    import free86, labels124

    text = free86.normalize(q)
    cell, body = labels124.extract(text, engine._lineages)
    plan = a.route(body)
    # Named pairs are handled by questions68, including donor comparisons and
    # sensitivity checks. Never answer their queries with a seed search.
    if len(plan["genes"]) != 1 or any(
        plan[k]
        for k in ("probes", "programs", "accessions", "spatial", "methyl", "marker", "design")
    ):
        return
    if (
        cell is None
        or plan.fine
        or plan["populations"]
        or plan.unsupported_disease
        or plan.assays
        or plan.platforms
        or plan.healthy
        or plan.controls
        or plan.want_donor
        or plan.treatment
        or len(plan["diseases"]) > 1
        or len(plan.tissues) > 1
    ):
        return {}
    gene = plan["genes"][0]
    if gene not in a.b.sc._GENEMAP:
        return {}
    body = detection.remove(body, gene)
    code = next(iter(plan["diseases"]), "")
    atlas = bool(ALL.search(body))
    if bool(code) == atlas:
        return {}
    if code:
        dx = a.dx[code]
        body = detection.remove(body, dx["label"]).replace(dx["disease"], " ")
        body = detection.remove(body, code)
        if code == "CD":
            body = re.sub("Crohn['’]s disease", " ", body, flags=re.I)
        if code == "SLE":
            body = detection.remove(body, "lupus")
    else:
        body = ALL.sub(" ", body)
    body, sites = scope104._find(body, scope104.SITES)
    if tuple(v.replace("_", " ") for v in sites) != tuple(plan.tissues):
        return {}
    pos, neg = bool(POS.search(body)), bool(NEG.search(body))
    if pos and neg:
        return {}
    counts = list(NUM.finditer(body))
    if len(counts) > 1:
        return {}
    limit = (
        int(next(n for n in counts[0].groups() if n))
        if counts
        else (1 if SINGULAR.search(body) else 3)
    )
    if not 1 <= limit <= 5 or FILL.sub("", NUM.sub(" ", body)).strip():
        return {}
    plan["populations"] = [cell] if cell else []
    return dict(
        p=plan,
        code=code,
        site=next(iter(plan.tissues), ""),
        gene=gene,
        cell=cell,
        limit=limit,
        direction=1 if pos else -1 if neg else 0,
    )


def result(a, question, history, spec):
    from guard89 import guard89
    import labels124
    from scope174 import SITES

    d = guard89.prompt(question, history, "entity")
    d["version"] = "HiMOAgent 179"
    zh = d["scope"]["zh"]

    def t(en, cn):
        return cn if zh else en

    if not spec:
        d["result"]["answer"] = t(
            "Specify one gene and one disease or the full atlas. Project means pool study groups. You can filter by a site tag and a broad cell class.",
            "请注明一个病种或全图谱、一个基因，可加一个部位和一个细胞大类。排名使用合并各研究组的项目均值。",
        )
        return d
    code, site, gene, cell, limit, sign = [
        spec[k] for k in ("code", "site", "gene", "cell", "limit", "direction")
    ]
    dx = a.dx[code]["disease_id"] if code else ""
    cellname = t(cell, labels124.ZH.get(cell, cell)) if cell else t("All profiles", "全部表达谱")
    tissue = t(site, SITES.get(site, site))
    label = " · ".join(s for s in [code or t("Full atlas", "全图谱"), tissue, cellname] if s)
    topic = label + " · " + gene
    d["memory"].update(topic=topic, reset=True, intent="partners")
    d["scope"].update(
        diseases=[code] if code else [], genes=[gene], populations=[cell] if cell else []
    )
    kwargs = dict(gene=gene, dx=dx, lineage=cell)
    if site:
        studies = [s["sc"] for _, _, sc in a.scopes(spec["p"]) for s in a._sc(spec["p"], sc)]
        if not studies:
            d["result"]["answer"] = (
                topic + " · " + t("No matching atlas projects.", "没有匹配的图谱项目。")
            )
            return d
        kwargs["ids"] = ",".join(map(str, studies))
    n = len(a.b.ids(kwargs))
    if not n:
        d["result"]["answer"] = (
            topic + " · " + t("No matching atlas projects.", "没有匹配的图谱项目。")
        )
        return d
    data = a.b.corr(kwargs)
    m = data["projects"]
    threshold = max(5, ceil(m * 0.6))
    ranked = [(i, v) for i, v in enumerate(data["rows"], 1) if not sign or sign * v["r"] > 0][
        :limit
    ]
    scope = (
        t(
            "Disease and site tags select projects. Means pool study groups and sites.",
            "病种和部位按项目标签筛选。均值合并项目中的研究组和部位。",
        )
        if site
        else t(
            "Disease tags select projects. Means pool study groups.",
            "病种按项目标签筛选，均值合并各研究组。",
        )
        if code
        else t("Means pool study groups in each project.", "项目内合并各研究组计算均值。")
    )
    coverage = t(
        f"{m} of {n} projects had a {gene} mean. Each pair needs ≥{threshold} projects (≥5 and ≥60%).",
        f"{n} 个项目中有 {m} 个可计算 {gene} 均值。每对需至少 {threshold} 个项目（≥5 且覆盖 ≥60%）。",
    )

    def link(seed):
        return "/gene?" + urlencode(dict(kwargs, gene=seed, view="corr"))

    def add(title, text, url, **extra):
        d["records"].append(
            dict(id="D" + str(len(d["records"]) + 1), title=title, finding=text, url=url, **extra)
        )

    add(
        t("Partner ranking", "相关基因排名"),
        coverage + " " + scope,
        link(gene),
        kind="Gene correlations",
        gene=gene,
        unit="projects",
        measured=m,
        total=n,
        minimum=threshold,
    )
    if ranked:
        suffix = (
            t("positive", "正相关") if sign == 1 else t("negative", "负相关") if sign == -1 else ""
        )
        for idx, row in ranked:
            g, r, count = row["gene"], row["r"], row["projects"]
            pair = gene + "," + g
            coeff = f"{r:+.6f}" if r else "0"
            details = a.b.corr(dict(kwargs, gene=pair))
            match = details["rows"]
            if not match or len(details["points"]) != count or abs(match[0]["r"] - r) > 1.1e-6:
                raise ValueError("Partner link and browser rank disagree")
            zeros = sum(v["x"] == v["y"] == 0 for v in details["points"])
            note = (
                t(
                    f" Both means were zero in {zeros} of {count}.",
                    f"其中 {zeros} 个项目的两个均值均为零。",
                )
                if zeros * 2 >= count
                else ""
            )
            add(
                g,
                t(
                    f"Pearson r = {coeff} across {count} paired projects.",
                    f"Pearson r = {coeff}，两个基因均可测的项目有 {count} 个。",
                )
                + note,
                link(pair),
                kind="Pearson correlation",
                unit="projects",
                gene=gene,
                partner=g,
                n=count,
                r=r,
                rank=idx,
                joint_zeros=zeros,
            )
        first = d["records"][1]
        leaders = sum(
            abs(x["r"]) == abs(first["r"]) and (not sign or sign * x["r"] > 0) for x in data["rows"]
        )
        g = first["partner"]
        r = f"{first['r']:+.6f}" if first["r"] else "0"
        count = first["n"]
        if sign:
            tag = t(
                f" among the top {len(data['rows'])} by |r|", f"在 |r| 前 {len(data['rows'])} 项中"
            )
            qualifier = t(" " + suffix, suffix)
        else:
            tag = qualifier = ""
        effect = t(f"Pearson r = {r}, {count} projects", f"Pearson r = {r}，{count} 个项目")
        if leaders == 1:
            answer = t(
                f"{label} · {g} had the strongest{qualifier} correlation with {gene} across project means{tag} ({effect}).",
                f"{label} · 按项目均值比较，{tag}{g} 与 {gene} 的{qualifier or '相关性'}最强（{effect}）。",
            )
        else:
            answer = t(
                f"{topic} · Multiple genes shared the largest{qualifier} |r| to six decimals{tag}, including {g} ({effect}).",
                f"{topic} · {tag}多个基因的{qualifier} |r| 保留六位小数后并列最高，包括 {g}（{effect}）。",
            )
        if first["joint_zeros"] * 2 >= count:
            zeros = first["joint_zeros"]
            answer += t(
                f" Both means were zero in {zeros} of {count} projects.",
                f"其中 {zeros} 个项目的两个均值均为零。",
            )
    elif m < 5:
        answer = (
            topic
            + " · "
            + t(
                f"Only {m} projects had a mean. Ranking requires at least 5.",
                f"仅 {m} 个项目有均值，至少需要 5 个项目才能排名。",
            )
        )
    elif not data["rows"]:
        answer = (
            topic
            + " · "
            + t(
                "No gene pair met both coverage and variability requirements.",
                "没有同时满足项目覆盖和表达变异要求的基因对。",
            )
        )
    else:
        direction = t("positive", "正") if sign == 1 else t("negative", "负")
        answer = (
            topic
            + " · "
            + t(
                f"No {direction} coefficient among the first {len(data['rows'])} entries ranked by absolute Pearson r.",
                f"按 Pearson |r| 排名的前 {len(data['rows'])} 个基因中未见{direction}相关。",
            )
        )
    entries = [
        dict(id=r["id"], label=r["title"], url=r["url"], text=r["finding"]) for r in d["records"]
    ]
    d["result"].update(
        mode="records" if ranked else "no_match",
        answer=answer,
        ids=[r["id"] for r in entries],
        evidence=entries,
    )
    return d


def install(assistant65, tissues81):
    if getattr(assistant65, "_top179", False):
        return
    old = assistant65.run

    def run(question, online=False, emit=None, history=(), chart=None):
        spec = None if online or chart is not None else parse(assistant65, tissues81, question)
        if spec is None:
            return old(question, online, emit, history, chart)
        return result(assistant65, question, history, spec)

    assistant65.run = run
    assistant65._top179 = True
