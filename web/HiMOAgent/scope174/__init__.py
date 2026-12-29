"""Scope checks for single-gene atlas rankings, built from the public project index."""

from collections import Counter
from copy import copy
from pathlib import Path
from functools import wraps
import re


D = Path(__file__).resolve().parent
PEAK = re.compile(
    r"(?:最高的是哪(?:一)?(?:类|种)(?:细胞|细胞群)?|(?:哪个|哪一类|哪种)细胞(?:群)?(?:的)?(?:平均)?表达(?:量)?最高|which (?:cell )?(?:type|class|population) (?:is highest|ranks first|has the highest (?:mean )?expression))",
    re.I,
)
SOURCES = re.compile(
    r"(?:哪些项目(?:被)?(?:去掉|排除|保留|剔除)了?|各项目的疾病和组织|查看项目标签|which (?:projects|studies) (?:were|are) (?:excluded|removed|retained|included)|show project labels)",
    re.I,
)
RESTORE = re.compile(
    r"(?:恢复全部项目|看全部项目|还原到全部项目|restore all projects|all projects again)", re.I
)
ZH = re.compile(
    r"(?:(?:如果|再|也|请|仅|只|同时)*)?(去掉|排除|剔除|去除|仅保留|只看|只保留|保留)((?:[多单](?:疾病|病种|部位|组织|取材部位)(?:[、/,，和或及与]+)?){1,2})(?:的)?(?:项目|研究|队列|数据集)(?:以?后)?(?:会怎样|结果会怎样|还有多少|会如何|有什么变化|结果如何|呢|怎么样)?"
)
EN = re.compile(
    r"(?:what (?:if we|happens if we) |after |also )?(exclude|excluding|remove|removing|drop|without|keep only|only|restrict to)(?: the)? ((?:(?:multi|single)[ -]?(?:disease|site|tissue)(?: and | or |/|, )?){1,2}) (?:studies|projects|datasets|cohorts)(?: only)?",
    re.I,
)
SITES = dict(
    zip(
        (
            "Skin",
            "Blood",
            "PBMC",
            "Colon",
            "Rectum",
            "Ileum",
            "Gut",
            "Lung",
            "Airway",
            "Gingiva",
            "Periodontium",
            "Muscle",
            "Oral mucosa",
            "Synovium",
            "Synovial fluid",
            "Brain",
            "Kidney",
            "Liver",
        ),
        (
            "皮肤",
            "血液",
            "外周血单个核细胞",
            "结肠",
            "直肠",
            "回肠",
            "肠道",
            "肺",
            "气道",
            "牙龈",
            "牙周组织",
            "骨骼肌",
            "口腔黏膜",
            "滑膜",
            "滑液",
            "脑",
            "肾",
            "肝",
        ),
    )
)


def action(question):
    s = " ".join(question.strip().rstrip("。？！.!?").split()).lower()
    if PEAK.fullmatch(s):
        return {"peak": True}
    if SOURCES.fullmatch(s):
        return {
            "labels": "kept"
            if re.search("保留|retained|included", s)
            else "dropped"
            if re.search("排除|剔除|去掉|excluded|removed", s)
            else "all"
        }
    if RESTORE.fullmatch(s):
        return {"filters": (), "replace": True}
    q = s.replace(" ", "")
    m = ZH.fullmatch(q)
    if m:
        keep = m[1] in ("仅保留", "只看", "只保留", "保留")
        if ("多" if keep else "单") in m[2]:
            return
        dx = "病" in m[2]
        sites = "部位" in m[2] or "组织" in m[2]
        replace = keep or q.startswith(("只", "仅"))
    else:
        m = EN.fullmatch(s)
        if not m:
            return
        keep = m[1] in ("keep only", "only", "restrict to")
        if ("multi" if keep else "single") in m[2]:
            return
        dx = "disease" in m[2]
        sites = "site" in m[2] or "tissue" in m[2]
        replace = keep
    return dict(
        filters=tuple(k for k, v in [("disease", dx), ("site", sites)] if v), replace=replace
    )


def follow(a, engine, question, history):
    """Follow only question text and explicit branches. A new full query starts a new scope."""
    if not history or not isinstance(question, str) or len(question) > 170:
        return
    i = len(history)
    floor = max(0, i - 100)
    edits = []
    origin = None
    q = question
    while isinstance(q, str) and 0 < len(q) <= 300:
        prefix = PREFIX.match(q)
        prev = i - 1
        if prefix:
            prev = int(prefix[1] or prefix[2]) - 1
            if not floor <= prev < i:
                return
            if i == len(history):
                origin = prev + 1
            q = q[prefix.end() :]
        if edits:
            base = rank.seed(a, engine, q)
            if base:
                if base[0] != "rank":
                    return
                p = base[1]
                break
            if history[i].get("reset"):
                return
        if prev < floor or not isinstance(history[prev], dict):
            return
        edit = action(q) or rank.edit(a, engine, q)
        if not edit:
            return
        edits.append(edit)
        i = prev
        q = history[i].get("question")
    else:
        return
    filters = set()
    for op in reversed(edits):
        if "filters" in op:
            if op.get("replace"):
                filters.clear()
            filters.update(op["filters"])
        elif "code" in op and op["code"]:
            p["diseases"] = [op["code"]]
            if "site" in op:
                p.tissues = (op["site"],)
        elif "site" in op:
            p.tissues = (op["site"],) if op["site"] else ()
        elif "gene" in op:
            p["genes"] = [op["gene"]]
        elif not (op.get("sources") or op.get("labels") or op.get("peak")):
            return
    return (
        p,
        origin or i + 1,
        bool(origin),
        bool(edits[0].get("sources")),
        filters,
        edits[0].get("labels"),
    )


def project_tags(a, p, rows):
    names = {d["disease_id"]: d["label"] for d in a.b.C["diseases"]}
    for row in rows:
        t = a.b.S[row["id"]]
        project = a.b.ROWS[t["idx"]]
        if project["project"] != row["project"]:
            raise ValueError("Study identity mismatch")
        codes = list(dict.fromkeys(project["codes"]))
        sites = list(dict.fromkeys(t["tissue"]))
        matched = [s for s in sites if evidence68._matches_tissue(p, s)]
        counts = a.b.sc.info(row["id"])["fields"]["tissue"]
        matched_n = sum(v["n"] for v in counts if v["label"] in matched)
        if not matched_n or not matched_n <= t["n"]:
            raise ValueError("Tissue provenance mismatch")
        yield dict(
            row,
            diseases=[names.get(k, k) for k in codes],
            codes=codes,
            tissues=sites,
            matched=matched,
            site_profiles=matched_n,
            project_profiles=t["n"],
        )


def request_view(a, p):
    # Capture only the project's public lineage summaries, scoped to this question.
    # Filtering a subset of projects never changes any other project's per-class means.
    view = copy(a)
    gene = p["genes"][0]
    rows = tuple(a._gene_rows(rank.studies(a, p), "lineage", p, gene))

    def summaries(studies, level, scope, g):
        if level != "lineage" or gene != g or p.tissues != scope.tissues:
            return a._gene_rows(studies, level, scope, g)
        ids = {v["sc"] for v in studies}
        return (row for row in rows if row["id"] in ids)

    view._gene_rows = summaries
    return view


def comparison(rows, filters):
    out = []
    kept = []
    for row in rows:
        why = []
        if "disease" in filters and len(row["codes"]) != 1:
            why.append("disease")
        if "site" in filters and len(row["tissues"]) != 1:
            why.append("site")
        if why:
            out.append(dict(row, excluded=why))
        else:
            kept.append(row)
    return kept, out


def score(rows):
    c = Counter(r["leader"] for r in rows if r["leader"])
    first = max(c.values(), default=0)
    return sorted(k for k, v in c.items() if v == first), first


def description(p, allrows, kept, filters, zh):
    name = p["diseases"][0]
    gene = p["genes"][0]
    site = "".join(p.tissues)
    n = len(kept)
    total = len(allrows)
    cn = SITES.get(site, site)
    intro = (
        f"在标注 {name} 的项目中，合并各研究组的{cn}表达谱，按细胞大类比较 {gene} 平均表达量。"
        if zh
        else f"Mean {gene} expression was ranked by cell class within {name}-tagged projects, pooling "
        + (site + " " if site else "")
        + "profiles across study groups."
    )
    if filters:
        limit = (
            (
                "一种疾病和一个部位"
                if len(filters) == 2
                else "一种疾病"
                if "disease" in filters
                else "一个部位"
            )
            if zh
            else (
                "one disease and one site"
                if len(filters) == 2
                else "one disease"
                if "disease" in filters
                else "one site"
            )
        )
        intro = (
            f"{name} {cn} · {gene}，仅纳入标注{limit}的项目，保留 {n}/{total} 个可比项目。"
            if zh
            else f"{gene} · {name}"
            + (" · " + site if site else "")
            + f". Restricting to projects tagged with {limit} retained {n} of {total} comparable projects."
        )
    leaders, _ = score(kept)

    def leader_text(rows):
        groups, high = score(rows)
        names = "、".join(labels124.ZH.get(x, x) for x in groups) if zh else " and ".join(groups)
        if not high:
            return (
                "未见唯一的非零最高均值。"
                if zh
                else "No single class had a unique positive maximum."
            )
        if len(groups) > 1:
            return (
                f"{names}并列，各在 {high}/{len(rows)} 个项目中居首。"
                if zh
                else f"{names} tied, each ranking first in {high} of {len(rows)} projects."
            )
        return (
            f"{names}在 {high}/{len(rows)} 个可比项目中居首。"
            if zh
            else f"{names} ranked first in {high} of {len(rows)} comparable projects."
        )

    parts = [intro]
    if n:
        parts.append(leader_text(kept))
    if filters and n != total:
        parts.append(("原范围内，" if zh else "Before filtering, ") + leader_text(allrows))
    return ("" if zh else " ").join(parts), leaders


def decorate(d, a, p, r, allrows, filters, kept, excluded, source=False, labels=False):
    zh = d["scope"]["zh"]
    answer, leaders = description(p, allrows, kept, filters, zh)
    if labels or source:
        matching = [row for row in kept if row["leader"] in leaders]
        group = excluded if labels == "dropped" else kept if labels else matching
        if group:
            title = {
                "dropped": ("剔除项目", "Excluded projects"),
                "kept": ("保留项目", "Retained projects"),
                "all": ("保留项目", "Retained projects"),
            }.get(labels, ("居首项目", "Supporting projects"))[0 if zh else 1]
            answer += (
                " "
                + title
                + ("包括 " if zh else " include ")
                + ", ".join(rank.short(x["project"], x["id"]) for x in group[:4])
                + ("。" if zh else ".")
            )
        elif labels == "dropped":
            answer += "没有项目被剔除。" if zh else " No projects were excluded."
    d["result"]["answer"] = answer
    d["scope174"] = dict(
        total=len(allrows),
        retained=len(kept),
        filters=sorted(filters),
        excluded=excluded,
        site="".join(p.tissues),
        disease=p["diseases"][0],
        gene=p["genes"][0],
    )
    if kept:
        if r["comparable"] != len(kept):
            raise ValueError("Rank denominator mismatch")
        totals = {
            row["population"]: row["top_projects"]
            for row in r["populations"]
            if row["top_projects"]
        }
        if totals != Counter(x["leader"] for x in kept if x["leader"]):
            raise ValueError("Rank counts mismatch")
        r["projects159"] = kept
        if filters:
            r["title"] = " · ".join(
                t
                for t in [
                    p["genes"][0],
                    p["diseases"][0],
                    *p.tissues,
                    "Single disease tag" if "disease" in filters else "",
                    "Single site label" if "site" in filters else "",
                ]
                if t
            )
        if filters or not d["result"].get("evidence"):
            d["result"]["evidence"] = [
                dict(
                    id=r["id"],
                    url=r["url"],
                    label=("完整项目表达图" if zh else "Whole-project expression"),
                    text=(
                        "合并各研究组的"
                        + SITES.get("".join(p.tissues), "".join(p.tissues))
                        + "表达谱排名。"
                        if zh
                        else "Ranks pool all study groups"
                        + (" at " + p.tissues[0] if p.tissues else "")
                        + "."
                    ),
                )
            ] + d["result"].get("evidence", [])
        else:
            for entry in d["result"]["evidence"]:
                if entry["id"] == r["id"]:
                    entry["label"] = "完整项目表达图" if zh else "Whole-project expression"
    if not labels and not source:
        if any(len(x["codes"]) > 1 or len(x["tissues"]) > 1 for x in kept):
            d["result"].update(
                follow="去掉多疾病和多部位项目会怎样？"
                if zh
                else "Exclude multi-disease and multi-site projects",
                next="",
            )
        elif filters and excluded:
            d["result"]["follow"] = "哪些项目被剔除了？" if zh else "Which projects were excluded?"
    return d


def install(agent, engine):
    global evidence68, labels124, rank, PREFIX
    import evidence68, labels124, tasks159 as rank
    from anchor151 import PREFIX

    if getattr(agent, "_scope174", False):
        return
    previous = agent.run

    @wraps(previous)
    def run(question, online=False, emit=None, history=(), chart=None):
        def standard():
            return previous(question, online, emit, history, chart)

        if online or chart is not None:
            return standard()
        change = follow(agent, engine, question, history)
        if change:
            p, origin, branch, sources, filters, labels = change
            view = request_view(agent, p)
            base = next(
                (r for r in view.atlas(p) if r["kind"] == "Atlas" and r.get("comparable")), None
            )
            if base:
                allrows = list(project_tags(agent, p, rank.evidence(view, p, base)))
                kept, excluded = comparison(allrows, filters)
                adjusted = copy(p)
                if filters and kept:
                    adjusted["accessions"] = [r["project"].split("/")[-1].upper() for r in kept]
                d = rank.render(
                    view,
                    adjusted,
                    "rank",
                    question,
                    history,
                    origin,
                    branch,
                    sources and bool(kept),
                )
                d["version"] = "HiMOAgent 159"
                if branch:
                    d["memory"]["branch151"] = True
                if not kept:
                    d["records"] = [
                        dict(
                            kind="Original projects",
                            title=base["title"],
                            url=base["url"],
                            finding=base["finding"],
                            id="D1",
                        )
                    ]
                    d["result"].update(ids=["D1"], evidence=[], mode="no_match")
                record = d["records"][0]
                return decorate(
                    d, agent, p, record, allrows, filters, kept, excluded, sources, labels
                )
        d = standard()
        rows = [
            r
            for r in d.get("records", [])
            if r.get("kind") == "Atlas"
            and r.get("level") == "lineage"
            and r.get("comparable")
            and r.get("id") in d["result"].get("ids", [])
        ]
        if len(rows) != 1 or len(d["result"].get("ids", ())) != 1:
            return d
        base = rank.seed(agent, engine, question)
        if not base or base[0] != "rank":
            return d
        p = base[1]
        r = rows[0]
        if p["genes"][0] != r["gene"] or tuple(p.tissues) != (
            (r.get("tissue"),) if r.get("tissue") else ()
        ):
            return d
        allrows = list(project_tags(agent, p, rank.evidence(agent, p, r)))
        return decorate(d, agent, p, r, allrows, set(), allrows, [])

    agent.run = run
    agent._scope174 = True


def js(s):
    if "function projectScope174(" in s:
        return s
    before = "     if(peak159){"
    columns = "         measured_classes:x.classes,highest_mean_expression:x.leader,"
    if s.count(before) != 1 or s.count(columns) != 1:
        raise ValueError("Need the reference atlas project export")
    return s.replace(before, (D / "scope.js").read_text() + before).replace(
        columns, columns + "\n         ...projectScope174(x),"
    )
