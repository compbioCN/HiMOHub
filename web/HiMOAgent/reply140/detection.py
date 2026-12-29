"""Explicit atlas specificity questions. Project-level detection, without donor inference."""

from .coverage import compare
from guard89 import guard89
from rank104 import scope104
import re, free86, labels124

REQUEST = re.compile(
    r"特异(?:性)?(?:表达|基因|标志物|标记物)?|特有|专一(?:性)?|只(?:在|见于|表达于)|仅(?:在|见于|表达于)|\b(?:specific(?:ity|ally)?|exclusive(?:ly)?|unique(?:ly)?|restricted to|only expressed|expressed only|expressed solely)\b",
    re.I,
)
FILL = re.compile(
    r"\b(?:expressed|expression|express|signal|a|an|is|are|does|gene|human|cells?|markers?|found|transcripts?|detectable|detected|detection|of|in|on|for|by|as|that|to|from|the|this|show|have|how|what|really|strictly|across|atlas|samples?|projects?|within|class|all|specific|only|among|test|please)\b|细胞群|信号|标记物|标志物|是不是真的|是否|真的|只|一个|一种|表达|基因|样本|项目|检测|检出|细胞|图谱|全部|所有|仅限|请问|请|限定|见于|[是在中于对的里有吗呢么]|[\s,.，。、?？！!：:(（）)‐–-]",
    re.I,
)
EXCLUDE = re.compile(
    r"治疗|干预|上调|用药|差异|病灶|皮损|对照|预后|炎症状态|健康|共表达|蛋白|抗体|比例|供者|患者|空间|配对|特异性免疫|转录因子|(?<![a-z])(?:treated|treatment|therapy|patients?|proteins?|markers? of response|antibody|diagnos\w+|predict\w*|not|healthy|control|drug|bulk|inflamed|lesional|donors?|spatial|vs\.?|versus|paired|ratio)\b",
    re.I,
)


def remove(text, name):
    return re.sub(scope104.latin(re.escape(name)), " ", text, flags=re.I)


def parse(a, engine, q):
    if (
        not isinstance(q, str)
        or not free86.supported(q)
        or not REQUEST.search(q)
        or EXCLUDE.search(q)
    ):
        return
    cell, q = labels124.extract(free86.normalize(q), engine._lineages)
    if not cell:
        return
    p = a.route(q)
    if (
        p.unsupported_disease
        or p.fine
        or p["accessions"]
        or p["programs"]
        or p["probes"]
        or len(p["genes"]) != 1
        or p["populations"]
        or len(p.tissues) > 1
        or len(p["diseases"]) > 1
    ):
        return
    gene = p["genes"][0]
    if gene not in engine.b.sc._GENEMAP or cell not in engine._lineages:
        return
    body = remove(free86.normalize(q), gene)
    code = p["diseases"][0] if p["diseases"] else ""
    if code:
        dx = a.dx[code]
        body = remove(body, dx["label"])
        body = remove(body, code)
        body = body.replace(dx["disease"], " ")
        if code == "CD":
            body = re.sub("Crohn['’]s disease", " ", body, flags=re.I)
        if code == "SLE":
            body = remove(body, "lupus")
    body, sites = scope104._find(body, scope104.SITES)
    if len(sites) > 1:
        return
    site = sites[0].replace("_", " ") if sites else ""
    if not site and p.tissues:
        return
    if site and site not in engine._index:
        return
    if FILL.sub("", REQUEST.sub(" ", body)).strip():
        return
    return dict(code=code, site=site, cell=cell, gene=gene, minimum=20)


def updated(a, engine, q):
    text = free86.normalize(q).strip(" ?？.。!")
    short = " ".join(text.split()).casefold()
    if re.fullmatch(
        r"(?:还|那|那么)?(?:有)?哪些(?:其他|其它)?细胞(?:类型|大类|群)?(?:也|还)?(?:能|可以|有)?(?:表达|检出)(?:它|这个基因|该基因)?(?:呢|吗)?|(?:其他|其它)哪些细胞(?:也)?(?:表达|检出)(?:它)?|(?:其他|其它)细胞(?:类型|呢)?|(?:what|which) other (?:cell types|cells|cell classes)(?: (?:also )?(?:express (?:it|this gene)|show expression))?|other cell types",
        short,
    ):
        return dict(breakdown=True)
    if short in ("back to specificity", "show specificity", "返回特异性比较", "查看特异性"):
        return dict(breakdown=False)
    hit = re.fullmatch(
        r"(?:at least |minimum |每类至少 |每类至少|至少)(1|20|50)(?: measured profiles(?: per class)?| 条已测表达谱| 个已测细胞|个细胞)",
        text,
        re.I,
    )
    if hit:
        return dict(minimum=int(hit[1]))
    if re.fullmatch(r"all tissues|all sites|全部组织|所有组织", text, re.I):
        return dict(site="")
    if re.fullmatch(r"all projects|all diseases|全图谱|全部项目|所有疾病", text, re.I):
        return dict(code="")
    name = re.fullmatch(
        r"(?:what about |how about |only in |and |那|仅看|只看|换成|在)?(.{1,65}?)(?:呢)?",
        text,
        re.I,
    )
    if not name:
        return
    frag = name[1].strip()
    import drill106

    code = drill106.exact(a, frag)
    if code:
        return dict(code=code)
    cell, rest = labels124.extract(frag, engine._lineages)
    if cell is None or (cell and rest.strip()):
        return
    if cell:
        return dict(cell=cell)
    left, sites = scope104._find(frag, scope104.SITES)
    if not left.strip() and len(sites) == 1 and sites[0].replace("_", " ") in engine._index:
        return dict(site=sites[0].replace("_", " "))
    entity = a.route(frag)
    if (
        frag.upper() in engine.b.sc._GENEMAP
        and entity["genes"] == [frag.upper()]
        and not (
            entity["populations"] or entity["diseases"] or entity.tissues or entity["programs"]
        )
    ):
        return dict(gene=frag.upper())


def request(a, e, q, h):
    params = parse(a, e, q)
    if params:
        return params, None
    if not h or len(q) > 115:
        return None, None
    edits = [updated(a, e, q)]
    if not edits[0]:
        return None, None
    for i in range(len(h) - 1, max(-1, len(h) - 21), -1):
        turn = h[i]
        text = turn.get("question", "")
        if not isinstance(text, str) or not free86.supported(text):
            break
        params = parse(a, e, text)
        if params:
            for edit in reversed(edits):
                params.update(edit)
            return params, i + 1
        if turn.get("reset"):
            break
        change = updated(a, e, text)
        if not change:
            break
        edits.append(change)
    return None, None


COLUMNS = "id project source measured detected pct others other_positive comparator comparator_ties other_measured other_detected other_pct gap_pp highest tied only shared both_zero url".split()


def report(a, e, q, h, scope, origin):
    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 123"
    zh = d["scope"]["zh"]
    t = lambda en, cn: cn if zh else en
    g = scope["gene"]
    cell = scope["cell"]
    site = scope["site"]
    cut = scope["minimum"]
    dx = scope["code"]
    disease = a.dx[dx]["disease" if zh else "label"] if dx else t("All projects", "全图谱")
    topic = " · ".join(p for p in (g, disease, site, cell) if p)
    d["scope"].update(genes=[g], populations=[cell], diseases=[dx] if dx else [])
    d["memory"].update(
        topic=topic,
        intent="detection_specificity",
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    if dx:
        plan = a.route(dx + " " + g)
        if plan["diseases"] != [dx]:
            d["result"]["answer"] = t("Specify one disease.", "请指定一种疾病。")
            return d
        ids = {x["sc"] for _, _, s in a.scopes(plan) for x in s}
    else:
        ids = range(len(e._studies))
    cache = {}
    s, rows = compare(e, ids, g, cell, site, cut, cache=cache)
    n = s["projects"]
    m = s["matched"]
    higher = s["higher"]
    also = s["shared"]
    only = s["only"]
    obs = s["observed"]
    named = labels124.ZH.get(cell, cell) if zh else cell
    header = topic.replace(cell, named) + t(
        f" · ≥{cut} measured profiles per class. ", f" · 每类至少 {cut} 条已测表达谱。"
    )
    if scope.get("breakdown") and rows:
        return class_report(d, s, rows, cache, dx, disease, header, t, zh)
    if not n:
        result = (
            t(
                f"No within-project comparison in {m} matched projects.",
                f"匹配的 {m} 个项目中，未找到同时满足条件的目标和对照细胞大类。",
            )
            if m
            else t("No project matched this selection.", "没有匹配这一范围的项目。")
        )
    elif not obs:
        result = t(
            f"{g} was not detected in {cell} in any of {n} comparable projects. Other classes showed detection in {s['elsewhere']}.",
            f"{n} 个可比项目均未在 {cell} 中检出 {g}，其中 {s['elsewhere']} 个在其他大类中检出。",
        )
    else:
        result = t(
            f"Detection in {cell} was higher than in every other eligible class in {higher}/{n} projects. ",
            f"{n} 个可比项目中，{higher} 个项目的 {cell} 检出率高于同项目所有其他合格大类。",
        )
        result += t(
            f"Of {obs} projects with detection in {cell}, {also} also detected {g} in other classes and {only} only in {cell}.",
            f"{obs} 个在 {cell} 中检出的项目里，{also} 个在其他大类也检出，{only} 个仅在 {cell} 中检出。",
        )
    if also:
        result = t(
            f"{g} was also detected outside {cell} in {also} of {obs} projects with detection in {cell}. {cell} had a strictly higher rate than all other eligible classes in {higher}/{n} comparable projects.",
            f"{obs} 个在{named}中检出 {g} 的项目中，{also} 个也在其他大类检出。{n} 个可比项目中，{higher} 个项目的{named}检出率高于所有其他合格大类。",
        )
    if zh:
        result = result.replace(cell, named)
    trials = []
    for threshold in (1, 20, 50):
        stat = s if threshold == cut else compare(e, ids, g, cell, site, threshold, cache=cache)[0]
        trials.append(
            {
                k: stat[k]
                for k in [
                    "minimum",
                    "higher",
                    "projects",
                    "shared",
                    "only",
                    "absent_both",
                    "median_gap",
                ]
            }
        )
    records = []
    for i, row in enumerate(sorted(rows, key=lambda r: r["gap_pp"], reverse=True)):
        if i not in (0, len(rows) // 2, len(rows) - 1):
            continue
        finding = (
            f"{cell} {row['detected']:,}/{row['measured']:,} ({row['pct']:.2f}%) · "
            f"{row['comparator']} {row['other_detected']:,}/{row['other_measured']:,} ({row['other_pct']:.2f}%)"
        )
        records.append(
            dict(
                id="A" + str(len(records) + 1),
                kind="Detection",
                title=row["project"],
                finding=finding,
                url=row["url"],
            )
        )
    d["records"] = records
    d["select123"] = dict(
        s,
        code=dx,
        disease=disease,
        sensitivity=trials,
        columns=COLUMNS,
        values=[[r[c] for c in COLUMNS] for r in rows],
    )
    d["result"].update(
        mode="records" if rows else "no_match",
        ids=[x["id"] for x in records],
        answer=header + result,
        next="",
        evidence=[],
    )
    return d


INTENT = re.compile(
    r"特异(?:性)?|专一性|特有|(?:只|仅)(?:在|见于|表达于).{0,24}(?:细胞|表达|检出)|\b(?:specific(?:ity|ally)?|exclusive(?:ly)?|unique(?:ly)? expressed|only expressed|expressed only|restricted to)\b",
    re.I,
)


def unsupported(a, e, question, h):
    if not INTENT.search(question):
        return
    plan = a.route(question)
    if not plan["genes"] or not (
        plan["populations"]
        or re.search(
            r"细胞|\b(?:plasma|cells?|myeloid|neutrophils?|lymphocytes?)\b", question, re.I
        )
    ):
        return
    if re.search(
        r"组织特异|疾病特异|性别特异|药物特异|抗原特异|特异性免疫|tissue.specific|disease.specific|antigen.specific|sex.specific|therapy.specific",
        question,
        re.I,
    ):
        return
    d = guard89.prompt(question, h, "entity")
    t = lambda en, cn: cn if d["scope"]["zh"] else en
    d["version"] = "HiMOAgent 123"
    if plan.fine or re.search(r"记忆|活化|\bmemory\b|na[iï]ve|\bCD[48]\b", question, re.I):
        s = t(
            "The specificity comparison covers 33 cell classes. For a subtype, open its expression map in a study.",
            "特异性比较覆盖 33 个细胞大类。查看亚群表达可进入单个项目的表达图。",
        )
    elif re.search(r"\bplasma\b(?!\s*cells?\s*/)|血浆", question, re.I):
        s = t(
            "For cellular detection, choose Plasma cells / plasmablasts. Blood plasma is a separate specimen type.",
            "细胞检出率请选“浆细胞／浆母细胞”。血浆属于样本类型。",
        )
    else:
        s = t(
            "No exact match for these conditions. To compare detection, specify one gene and one atlas cell class, optionally one disease and one tissue.",
            "没有与这些条件完全匹配的检出率比较。请指定一个基因和一个图谱细胞大类，可限定一种疾病和一个组织。",
        )
    d["result"]["answer"] = s
    return d


def install(a, e):
    if getattr(a, "_specific123", False):
        return
    run = a.run

    def routed(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None and isinstance(question, str) and len(question) <= 300:
            if free86.supported(question):
                params, origin = request(a, e, question, history)
                if params:
                    return report(a, e, question, history, params, origin)
            missing = unsupported(a, e, question, history)
            if missing:
                return missing
        return run(question, online, emit, history, chart)

    a.run = routed
    a._specific123 = True


def class_report(d, s, rows, cache, code, disease, header, t, zh):
    from collections import defaultdict
    from statistics import median
    from urllib.parse import urlencode

    groups = defaultdict(list)
    # Use integer counts and a compact project index, including measured zeroes.
    projects = []
    for idx, r in enumerate(rows):
        projects.append({k: r[k] for k in ("id", "project", "source", "detected", "measured")})
        for name, (hits, measured, total) in cache[r["id"]].items():
            if name != s["population"] and measured >= s["minimum"]:
                groups[name].append([idx, hits, measured])
    classes = []
    for name, values in groups.items():
        positives = sum(hits > 0 for _, hits, _ in values)
        classes.append(
            dict(
                name=name,
                label=labels124.ZH.get(name, name) if zh else name,
                positive=positives,
                eligible=len(values),
                median=median(100 * hits / n for _, hits, n in values),
                values=values,
            )
        )
    classes.sort(key=lambda r: (-r["positive"], -r["median"], r["name"]))
    n = s["projects"]
    positive = [r for r in classes if r["positive"]]
    if positive:
        items = [f"{r['label']} ({r['positive']}/{r['eligible']})" for r in positive[:3]]
        text = t(
            f"Across {n} comparable projects, {s['gene']} was detected in {len(positive)} of {len(classes)} other eligible classes. Examples by project count include "
            + ", ".join(items)
            + ".",
            f"{n} 个可比项目中，另外 {len(classes)} 个符合条件的大类中有 {len(positive)} 个检出 {s['gene']}，包括"
            + "、".join(items)
            + "。",
        )
    else:
        text = t(
            f"In {n} comparable projects, none of the {len(classes)} other eligible classes showed detection.",
            f"{n} 个可比项目中，其他 {len(classes)} 个符合条件的大类均未检出。",
        )
    records = []
    for row in (positive or classes)[:3]:
        i, k, measured = max(row["values"], key=lambda v: (v[1] > 0, v[2]))
        rr = projects[i]
        link = "/study?" + urlencode(
            dict(id=rr["id"], tab="map", gene=s["gene"], group="lineage", focus=row["name"])
        )
        records.append(
            dict(
                id="A" + str(len(records) + 1),
                kind="Detection",
                title=rr["project"],
                finding=f"{row['name']} · {k:,}/{measured:,} ({100 * k / measured:.2f}%)",
                url=link,
            )
        )
    d.update(
        version="HiMOAgent 140",
        records=records,
        classes140=dict(
            code=code,
            disease=disease,
            classes=classes,
            projects=projects,
            **{k: s[k] for k in ("gene", "population", "minimum", "site")},
        ),
    )
    d["result"].update(
        answer=header + text, mode="records", ids=[r["id"] for r in records], evidence=[], next=""
    )
    return d
