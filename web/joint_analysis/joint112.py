"""Two genes tested in the *same* public donor contrast. Model-level evidence only."""

import re
from collections import defaultdict
from rank104 import rank104 as single, scope104
import drill106, threshold108, free86
from guard89 import guard89

# Only the requested two symbols are read. Key, source and sample group must match.
IDENTITY = (
    "id",
    "key",
    "dx",
    "source",
    "project",
    "site",
    "tissue",
    "case",
    "ref",
    "label",
    "level",
    "paired",
    "n_case",
    "n_ref",
    "n_donors",
    "tier",
    "small",
    "mode",
    "category",
)
MEASURES = ("effect", "lo", "hi", "p", "q")


def matched(
    genes,
    category="control",
    site="",
    level="all",
    cell="",
    direction="higher",
    metric108=("q", "<", 0.05),
    dx="",
):
    labels, catalog, populations = single._reference()
    if (
        len(genes) != 2
        or len(set(genes)) != 2
        or category not in ("control", "healthy")
        or direction not in ("higher", "lower")
    ):
        raise ValueError("Expected two different genes, one reference and a common direction")
    if not (
        level == "all"
        and not cell
        or level in ("class", "subtype")
        and (level, cell) in populations
    ):
        return None
    if site and site not in single.clinical70.SITES:
        return None
    allowed = {
        m["key"]: m
        for m in catalog
        if m["level"] == level
        and (not cell or m["label"] == cell)
        and (not site or m["site"] == site)
        and (not dx or dx == m["dx"])
        and (category == "control" or m["ref"].strip().casefold() in single.HEALTHY)
    }
    per_gene = []
    for gene in genes:
        observed = {}
        if allowed:
            for model in single.clinical70.query(gene=gene, site=site)["rows"]:
                key = model["key"]
                if key not in allowed:
                    continue
                if (
                    key in observed
                    or model["gene"] != gene
                    or any(model[k] != allowed[key][k] for k in IDENTITY)
                ):
                    raise ValueError("Non-unique or inconsistent clinical model")
                observed[key] = model
        per_gene.append(observed)
    common = per_gene[0].keys() & per_gene[1].keys()
    assigned = {k for k, m in allowed.items() if m["dx"]}
    grouped = defaultdict(list)
    for k in sorted(assigned):
        grouped[allowed[k]["dx"]].append(k)
    rows = []
    sources = set()
    untested = []
    sign = 1 if direction == "higher" else -1
    for code, keys in sorted(grouped.items()):
        together = [k for k in keys if k in common]
        if not together:
            untested.append(code)
            continue
        reps = {}
        for k in sorted(together, key=lambda x: single.representative_key(allowed[x])):
            m = allowed[k]
            reps.setdefault(m["source"] or m["project"], k)
        sources.update(reps)
        pairs = []
        for src, key in reps.items():
            m = allowed[key]
            stats = {}
            for gene, collection in zip(genes, per_gene):
                origin = single.gene_link(gene, code, category, level, cell, site)
                r = single._evidence(collection[key], origin)
                stats[gene] = {f: r[f] for f in (*MEASURES, "url")}
            selected = threshold108.selections(list(stats.values()), metric108)
            flags = [
                all(m["effect"] * s > 0 for m in selected) and len(selected) == 2
                for s in (sign, -sign)
            ]
            pairs.append(
                dict(
                    {k: m[k] for k in IDENTITY},
                    stats=stats,
                    source_key=src,
                    requested=flags[0],
                    opposite=flags[1],
                    discordant=len(selected) == 2
                    and selected[0]["effect"] * selected[1]["effect"] < 0,
                )
            )
        rows.append(
            dict(
                dx=code,
                label=labels[code][0],
                disease=labels[code][1],
                eligible_models=len(keys),
                tested_models=len(together),
                sources=len(pairs),
                representatives=pairs,
                **{
                    flag: sum(p[flag] for p in pairs)
                    for flag in ("requested", "opposite", "discordant")
                },
            )
        )
    return dict(
        genes=genes,
        category=category,
        site=site,
        level=level,
        cell=cell,
        direction=direction,
        eligible_models=len(assigned),
        tested_models=len(common & assigned),
        unassigned_eligible=len(allowed) - len(assigned),
        unassigned_tested=len(common - assigned),
        individual_models=[len(m.keys() & assigned) for m in per_gene],
        untested=untested,
        source_disease_pairs=sum(r["sources"] for r in rows),
        distinct_sources=len(sources),
        tested_diseases=len(rows),
        rows=rows,
    )


BOTH = re.compile(
    r"(?<![a-z0-9_])(?:both|jointly|together|simultaneously|concurrently)(?![a-z0-9_])|两者|共同|同时|均|都",
    re.I,
)
JOIN = re.compile(r"(?:\s*(?:and|&|和|及|与|、|,|，|\+)\s*)", re.I)
WITNESS = re.compile(
    r"(?:which|show|list)(?: the)? (?:studies|sources|cohorts|datasets|projects)(?: support (?:both(?: genes)?|these genes|the pair))?|哪些(?:项目|来源|队列|数据集|研究)(?:同时|共同)?支持(?:这)?(?:两个基因|两者|这两个基因)?",
    re.I,
)


def explicit(a, q):
    if not scope104.FRAME.search(q) or not scope104.UP.search(q) and not scope104.DOWN.search(q):
        return
    text = free86.normalize(q)
    genes = a.route(text)["genes"]
    if len(genes) != 2 or len(set(genes)) != 2:
        return
    clean = BOTH.sub(" ", text)
    words = [(re.search(scope104.latin(re.escape(g)), clean, re.I), g) for g in genes]
    if not all(
        m and len(re.findall(scope104.latin(re.escape(g)), clean, re.I)) == 1 for m, g in words
    ):
        return
    (left, first), (right, second) = sorted(words, key=lambda pair: pair[0].start())
    if not JOIN.fullmatch(clean[left.end() : right.start()]):
        return

    # Each single-gene interpretation must resolve independently to the same scope.
    def parse(g):
        return scope104.parse(a, clean[: left.start()] + " " + g + " " + clean[right.end() :])

    p = parse(first)
    if not p or p.get("gene") != first or parse(second) != dict(p, gene=second):
        return
    p.pop("gene")
    return dict(p, genes=[first, second])


def update(a, q):
    bare = free86.normalize(q).strip(" ?？。.!").casefold()
    if bare in ("所有组织", "全部组织", "all tissues", "all sites"):
        return dict(site="")
    if bare in ("所有细胞", "全部细胞", "全部细胞类型", "all cells", "all cell types"):
        return dict(level="all", cell="")
    if bare in ("列出来源", "列出项目", "展示来源", "哪些项目支持两个基因"):
        return dict(sources106=True)
    if WITNESS.fullmatch(free86.normalize(q).strip(" ?？。.!")):
        return {"sources106": True}
    change = drill106.update(a, q)
    if change and "gene" not in change:
        return change


ADD = re.compile(
    r"(?:Add|Also test|Check both with|再?加上|加入|同时看)\s*([A-Za-z0-9-]{2,24})(?:\s*(?:in the same models?|一起看|看共同变化|共同筛查))?",
    re.I,
)


def added(a, q, h):
    match = ADD.fullmatch(free86.normalize(q).strip(" ?？。.!"))
    if not match or not h:
        return
    state = drill106.prior(a, q, h)
    if not state:
        return
    p, turn = state
    if "gene" not in p or p.get("error"):
        return
    other = match[1].upper()
    if a.route(other)["genes"] != [other] or other == p["gene"]:
        return dict(
            error=(
                "请指定另一个有效的基因符号。"
                if re.search("[一-鿿]", q)
                else "Enter a different, valid gene symbol."
            )
        ), turn
    p["genes"] = [p.pop("gene"), other]
    p["sources106"] = False
    return p, turn


def previous(a, h):
    updates = []
    for i in range(len(h) - 1, max(-1, len(h) - 21), -1):
        row = h[i]
        q = row.get("question", "")
        if not isinstance(q, str) or not q or len(q) > 300 or not free86.supported(q):
            return
        parsed = explicit(a, q)
        if not parsed and ADD.fullmatch(free86.normalize(q).strip(" ?？。.!")):
            state = added(a, q, h[:i])
            if state:
                parsed, origin = state
                if "error" in parsed:
                    return
                for step in reversed(updates):
                    parsed.update(step)
                return parsed, origin
        if parsed:
            for u in reversed(updates):
                parsed.update(u)
            return parsed, i + 1
        if row.get("reset"):
            return
        change = update(a, q)
        if not change or change.get("error"):
            return
        updates.append(change)


def respond(a, q, h, parsed, prior):
    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 112"
    if parsed.get("error"):
        d["result"]["answer"] = parsed["error"]
        return d
    zh = d["scope"]["zh"]
    t = lambda en, cn: cn if zh else en
    params = dict(parsed)
    code = params.pop("dx106", "")
    list_sources = params.pop("sources106", False)
    genes = params["genes"]
    dx = a.dx[code]["disease_id"] if code else ""
    data = matched(**params, dx=dx)
    ref = (
        t("healthy controls", "健康对照")
        if params["category"] == "healthy"
        else t("study controls", "研究对照")
    )
    title = " · ".join(
        i
        for i in [
            " + ".join(genes),
            a.dx[code]["disease" if zh else "label"] if code else "",
            params["site"].replace("_", " "),
            params["cell"],
            ref,
        ]
        if i
    )
    d["scope"].update(
        genes=genes,
        populations=[params["cell"]] if params["cell"] else [],
        diseases=[code] if code else [],
    )
    d["memory"].update(
        topic=title,
        intent="joint_models",
        from_turn=prior,
        source_turns=[prior] if prior else [],
        reset=prior is None,
    )
    if not data or not data["eligible_models"]:
        d["result"]["answer"] = title + t(
            " · No eligible donor comparison.", " · 没有符合条件的供者比较。"
        )
        return d
    key, op, value = params.get("metric108", ("q", "<", 0.05))
    label = (t("Nominal P", "未校正 P") if key == "p" else "BH q") + f" {op} {value:.14g}"
    high = params["direction"] == "higher"
    tag = t("higher", "升高") if high else t("lower", "降低")
    rows = data.pop("rows")
    d["joint112"] = dict(
        data, metric=key, op=op, value=value, criterion=label, focus=code, show_sources=list_sources
    )
    if not rows:
        eligible = data["eligible_models"]
        d["result"]["answer"] = title + t(
            f" · No model among {eligible} eligible comparisons tested both genes.",
            f" · {eligible} 个符合条件的比较中，没有同时检验两基因的模型。",
        )
        return d
    records = []
    ids = []
    projects = []
    for i, r in enumerate(rows, 1):
        name = r["disease" if zh else "label"]
        tested = r["sources"]
        hits = r["requested"]
        models = r.pop("representatives")
        eid = "J" + str(i)
        if hits:
            ids.append(eid)
        url = models[0]["stats"][genes[0]]["url"]
        for m in models:
            if m["requested"]:
                url = m["stats"][genes[0]]["url"]
                projects.append((name, m["project"]))
        finding = t(
            f"{hits}/{tested} sources with both {tag} in one model · {label} per gene",
            f"{hits}/{tested} 个来源在同一模型内均{tag} · 每个基因 {label}",
        )
        records.append(
            dict(
                kind="Joint model",
                title=name,
                id=eid,
                url=url,
                summary=r,
                models=models,
                finding=finding,
            )
        )
    total = len(rows)
    names = ("、" if zh else ", ").join(r["title"] for r in records if r["id"] in ids)
    cond = t(f"both {tag} in the same model", f"同一模型内两基因均{tag}")
    prefix = title + " · " + t("Each gene ", "每个基因 ") + label + " · "
    if code:
        n = records[0]["summary"]["sources"]
        line = t(
            f"{len(projects)}/{n} sources had {cond}.",
            f"{n} 个来源中有 {len(projects)} 个显示{cond}。",
        )
    elif ids:
        line = t(
            f"In {len(ids)}/{total} diseases ({names}), at least one source had {cond}.",
            f"在两基因共同受检的 {total} 种疾病中，{len(ids)} 种（{names}）至少有一个来源显示{cond}。",
        )
    else:
        line = t(
            f"No source across {total} tested diseases had {cond}.",
            f"两基因共同受检的 {total} 种疾病中，没有来源满足{cond}的条件。",
        )
    if projects and (code or list_sources):
        line += (
            t(" Representative projects include ", " 代表项目包括 ")
            + ("、" if zh else ", ").join(
                dict.fromkeys(
                    re.sub(r"^(CELLxGENE|HCA)/([0-9a-f]{8})-[0-9a-f-]{27}$", r"\1 \2", project)
                    for name, project in projects[:6]
                )
            )
            + t(".", "。")
        )
    d["records"] = records
    d["result"].update(answer=prefix + line, ids=ids, mode="records", evidence=[], next="")
    return d


def install(a):
    if getattr(a, "_joint112", False):
        return
    run = a.run

    def wrapped(question, online=False, emit=None, history=(), chart=None):
        local = (
            not online and chart is None and isinstance(question, str) and 0 < len(question) <= 300
        )
        if local and free86.supported(question):
            params = explicit(a, question)
            if params:
                return respond(a, question, history, params, None)
            if history and len(question) <= 125:
                state = added(a, question, history)
                if state:
                    return respond(a, question, history, *state)
                change = update(a, question)
                if change:
                    context = previous(a, history)
                    if context:
                        p, i = context
                        p["sources106"] = False
                        p.update(change)
                        return respond(a, question, history, p, i)
        if (
            local
            and scope104.FRAME.search(question)
            and BOTH.search(question)
            and (scope104.UP.search(question) or scope104.DOWN.search(question))
            and len(a.route(question)["genes"]) >= 2
        ):
            advice = (
                "请用两个基因、一个共同方向和研究对照或健康对照进行筛查。可限定一种组织和一种细胞。"
                if re.search("[一-鿿]", question)
                else "Specify two genes, one common direction and either study or healthy controls. You can select one tissue and one cell type."
            )
            return respond(a, question, history, dict(error=advice), None)
        return run(question, online, emit, history, chart)

    a.run = wrapped
    a._joint112 = True
