"""Reconstruct narrow public atlas follow-ups from user questions only.

No trust in previous answer text, client-supplied entities or cached counts.
"""

from collections import defaultdict
from functools import lru_cache
from types import SimpleNamespace
from urllib.parse import urlencode
import re
import engine81, free86, labels124, questions68, drill106
from rank104 import scope104
from anchor151 import PREFIX
from guard89 import guard89
from reply140 import detection


def rx(s):
    return re.compile(s, re.I)


SOURCE = rx(
    r"(?:(?:can i |how can i )?(?:export|download) (?:this|these|the) (?:table|data|results)|(?:which|what|how many) (?:studies|projects|datasets|accessions|cohorts)(?: (?:support(?:ed)? (?:it|this|that|this result)|contribut(?:ed|e)|measured (?:it|this gene)|are included))?|"
    r"(?:show|give|list|export|download)(?: me)? (?:the )?(?:accession numbers|accessions|projects|studies|datasets|sources)|sources?|"
    r"(?:(?:请|帮我|请帮我)?(?:列出|查看|显示|给出|提供|导出)?(?:支持(?:这个|这一|该)?(?:结果|结论)的)?(?:具体|对应|这些|所有|相关)?(?:是|有哪些|哪些|哪几个|多少|几个)?(?:项目|数据集|研究|队列|研究项目|来源)(?:编号|号|列表|有哪些|是什么|支持(?:这个结论|这一结论|该结论|这个结果)?)?)(?:呢|吗)?)"
)
PEAK = rx(
    r"(?:where is (?:it|expression) highest|which (?:cells?|cell types?) (?:rank first|are highest|express it most)|(?:哪里|哪类细胞|哪些细胞|哪种细胞|哪个细胞群)(?:的)?(?:表达(?:量)?)?最高|最高的是哪个)"
)
CELLS = rx(
    r"which (?:cell types?|cells?|populations?) (?:also )?(?:express|show|have)|where is .{1,18} (?:expressed|highest)|(?:哪些|哪种|哪个|哪类)细胞(?:群|类型|大类)?(?:中)?(?:表达|检出|的)|(?:在)?哪些细胞(?:类型)?(?:中|里)?(?:表达|检出)"
)
BLOCK = rx(
    r"出处文献|临床|治疗|干预|蛋白|比较组|药物|对照|疗效|病人|淋巴瘤|相关通路|甲基|染色质|空间|富集|细胞比例|标志物|机制|差异|上调|下调|程序|样本量|亚群|亚型|患者|供者|配对|秩相关|偏相关|显著|排除|去掉|单个项目|项目内|转录因子|诊断|文献|假设|假说|通路|相关疾病|通讯|风险|重置|重新开始|新话题|单个细胞|逐细胞|"
    r"\b(?:treat\w*|drug\w*|therap\w*|control\w*|healthy|clinical|donors?|patients?|proteins?|markers?|bulk|spatial|methyl\w*|programs?|pathways?|within|partial|spearman|kendall|significant\w*|diagnos\w*|communication|regulato\w*|risk|hypothes\w*|effects?|differen\w*|paired|pairs of donors|subtypes?|exclude\w*|without|papers?|literature|omics|individual cells?|cell.level|new topic|reset|start over)\b"
)
SMALL = rx(
    r"(?:only (?:in )?|just |and (?:in )?|what about |how about |switch to |restrict to |look at |in |只看|仅看|只要|改为|换成|换到|改看|只在|那)(.{1,65}?)(?:呢|中)?|(.{1,65}?)(?: only|呢)"
)


def normalized(q):
    return " ".join(free86.normalize(q).strip(" ?？.。！!").split())


def edit(a, engine, q):
    if not isinstance(q, str) or len(q) > 110 or not free86.supported(q):
        return
    text = normalized(q)
    if text and SOURCE.fullmatch(text):
        return {"sources": True}
    if PEAK.fullmatch(text):
        return {"peak": True}
    if BLOCK.search(text):
        return
    if text.lower() in ("all cells", "all cell types", "全部细胞", "所有细胞"):
        return {"cell": ""}
    m = SMALL.fullmatch(text)
    short = (m[1] or m[2]).strip() if m else text
    if m:
        rest, sites = scope104._find(short, scope104.SITES)
        if len(sites) == 1 and rest.strip() and sites[0].replace("_", " ") in engine._index:
            code = drill106.exact(a, rest.strip())
            if code:
                return dict(code=code, site=sites[0].replace("_", " "))
    # Reuse exact registered disease, tissue, gene and broad class matching.
    return detection.updated(a, engine, short) or (
        detection.updated(a, engine, text) if short != text else None
    )


def seed(a, engine, q):
    if not isinstance(q, str) or len(q) > 300 or BLOCK.search(q):
        return
    # The donor-specific helper rejects correlations. Screen all other terms as usual.
    nonpair = re.sub(
        r"相关性|是否相关|相关吗|共表达|\b(?:correlat\w*|co.?express\w*)\b", " ", q, flags=re.I
    )
    if not free86.supported(nonpair):
        return
    if detection.REQUEST.search(q):
        spec = detection.parse(a, engine, q)
        if spec:
            return "specific", spec
        return
    if not (
        CELLS.search(q) or re.search(r"相关吗|共表达|是否相关|相关性|correlat|co.?express", q, re.I)
    ):
        return
    p = a.route(q)
    if any(
        p[k] for k in ("probes", "programs", "accessions", "spatial", "methyl", "marker", "design")
    ):
        return
    if (
        p.fine
        or p.unsupported_disease
        or len(p["diseases"]) != 1
        or len(p.tissues) > 1
        or p.assays
        or p.platforms
        or p.want_donor
        or p.healthy
        or p.controls
        or p.treatment
        or any(g not in a.b.sc._GENEMAP for g in p["genes"])
    ):
        return
    if questions68.is_pair(q, p) and len(set(p["genes"])) == 2 and len(p["populations"]) <= 1:
        return "corr", p
    if CELLS.search(q) and len(p["genes"]) == 1 and not p["populations"]:
        return "rank", p


def follow(a, engine, q, history):
    if not history or not isinstance(q, str) or len(q) > 170:
        return
    edits = []
    j = len(history)
    target = None
    floor = max(0, j - 100)
    while True:
        if not isinstance(q, str) or not q or len(q) > 300:
            return
        prefix = PREFIX.match(q)
        if prefix:
            prev = int(prefix[1] or prefix[2]) - 1
            if not floor <= prev < j:
                return
            if j == len(history):
                target = prev + 1
            q = q[prefix.end() :]
        else:
            prev = j - 1
        if edits:
            base = seed(a, engine, q)
            if base:
                break
            if history[j].get("reset"):
                return
        e = edit(a, engine, q)
        if not e or prev < floor or not isinstance(history[prev], dict):
            return
        edits.append(e)
        j = prev
        q = history[j].get("question")
    kind, p = base
    for change in reversed(edits):
        if "sources" in change:
            continue
        if kind == "specific":
            if "peak" in change or change.get("cell") == "":
                return
            p.update(change)
        elif "code" in change and change["code"]:
            p["diseases"] = [change["code"]]
            if "site" in change:
                p.tissues = (change["site"],)
        elif "site" in change:
            p.tissues = (change["site"],) if change["site"] else ()
        elif kind == "rank" and "gene" in change:
            p["genes"] = [change["gene"]]
        elif kind == "corr" and "cell" in change:
            p["populations"] = [change["cell"]] if change["cell"] else []
        elif not (kind == "rank" and "peak" in change):
            return
    if kind == "specific" and not (
        target
        or any(e.get("sources") for e in edits)
        or any(PREFIX.match(str(t.get("question", ""))) for t in history[j:] if isinstance(t, dict))
    ):
        return
    return kind, p, target or j + 1, bool(target), bool(edits[0].get("sources"))


def short(name, i):
    base, _, key = name.partition("/")
    return base + " #" + str(i) if len(key) > 19 else (key or base)


def studies(a, p):
    dx, _, rows = next(iter(a.scopes(p)))
    return a._sc(p, rows)


def evidence(a, p, r):
    """Reproduce evidence68's per-project unique maximum, including unranked ties."""
    g = p["genes"][0]
    st = studies(a, p)
    projects = {row["sc"]: row["project"] for row in st}
    grouped = defaultdict(list)
    for row in a._gene_rows(st, "lineage", p, g):
        if row["measured"] and a._pop(p, row["population"]):
            grouped[row["id"]].append(row)
    details = []
    for i, items in grouped.items():
        if len(items) < 2:
            continue
        high = max(row["mean"] for row in items)
        leaders = [row for row in items if row["mean"] == high]
        focus = leaders[0]["population"] if high > 0 and len(leaders) == 1 else ""
        params = dict(id=i, tab="map", group="lineage", gene=g)
        if focus:
            params["focus"] = focus
        details.append(
            dict(
                id=i,
                project=projects[i],
                leader=focus,
                classes=len(items),
                url="/study?" + urlencode(params),
            )
        )
    if len(details) != r["comparable"]:
        raise ValueError("Atlas denominator mismatch")
    return sorted(details, key=lambda x: x["project"])


def render(a, p, kind, q, h, origin, branch, sources):
    d = guard89.prompt(q, h, "entity")
    zh = d["scope"]["zh"]
    t = lambda en, cn: cn if zh else en
    dx = p["diseases"][0]
    disease = a.dx[dx]["disease" if zh else "label"]
    p["zh"] = zh
    genes = p["genes"]
    pop = p["populations"]
    topic = " · ".join([disease, *p.tissues, *genes, *pop])
    d["scope"].update(genes=genes, diseases=[dx], populations=pop)
    d["memory"].update(
        intent="correlation" if kind == "corr" else "cells",
        topic=topic,
        from_turn=origin,
        source_turns=[origin],
        reset=False,
    )
    rows = []
    if kind == "corr":
        # Same study filter, paired set of measured genes and project means as the full question.
        rows = [
            r
            for r in questions68.extra(a, "Pearson correlation", p)
            if r["kind"] == "Coexpression" and r["unit"] == "projects" and r.get("r") is not None
        ]
        if rows:
            r = rows[0]
            # Avoid rounding a strong association to an apparent perfect correlation or zero.
            value = r["r"]
            display = (
                str(value) if 0.995 <= abs(value) < 1 or 0 < abs(value) < 0.005 else f"{value:.2f}"
            )
            response = t(
                f"{r['title']} · {genes[0]} and {genes[1]} had Pearson r = {display} across {r['n']} project means.",
                f"{r['title']}中，按 {r['n']} 个项目的平均表达量计算，{genes[0]} 与 {genes[1]} 的 Pearson 相关系数为 {display}。",
            )
        else:
            response = (
                topic
                + " · "
                + t(
                    "The correlation across project means cannot be estimated for this selection.",
                    "该范围内无法估计项目均值之间的相关性。",
                )
            )
    else:
        rows = list(a.atlas(p))
        if not rows:
            response = (
                topic
                + " · "
                + t("No measured profiles in this selection.", "当前范围没有实测表达谱。")
            )
        else:
            r = rows[0]
            first = r["populations"][0]["top_projects"]
            total = r["comparable"]
            leaders = [
                v["population"] for v in r["populations"] if v["top_projects"] == first and first
            ]
            names = ", ".join(labels124.ZH.get(x, x) if zh else x for x in leaders)
            response = topic + " · "
            if not first:
                response += t(
                    "No unique positive maximum among comparable projects.",
                    "可比项目中没有唯一且非零的最高表达细胞大类。",
                )
            elif len(leaders) > 1:
                response += t(
                    f"{names} each ranked first in {first} of {total} comparable projects.",
                    f"{names} 各在 {first}/{total} 个可比项目中平均表达量居首。",
                )
            else:
                response += t(
                    f"{names} had the highest mean expression in {first} of {total} comparable projects.",
                    f"{names} 在 {first}/{total} 个可比项目中平均表达量居首。",
                )
            if sources:
                allrows = evidence(a, p, r)
                r["projects159"] = allrows
                matched = [x for x in allrows if x["leader"] in leaders]
                if len(matched) != first * len(leaders):
                    raise ValueError("Atlas leader mismatch")
                if matched:
                    response += (
                        " "
                        + t("Supporting projects include ", "对应项目包括 ")
                        + ", ".join(short(x["project"], x["id"]) for x in matched[:4])
                        + t(".", "。")
                    )
                for x in matched[:4]:
                    rows.append(
                        dict(
                            kind="Study",
                            title=x["project"],
                            url=x["url"],
                            finding=genes[0] + " · " + x["leader"],
                        )
                    )
    for i, r in enumerate(rows, 1):
        r["id"] = "D" + str(i)
    d["records"] = rows
    links = [
        dict(id=r["id"], url=r["url"], label=r["title"], text=r["finding"])
        for r in rows
        if r["kind"] == "Study"
    ]
    d["result"].update(
        answer=response,
        mode="records" if rows else "no_match",
        ids=[r["id"] for r in rows],
        evidence=links,
        next="",
    )
    return d


def install(agent, engine=None):
    if getattr(agent, "_tasks159", False):
        return
    previous = agent.run
    lookup = engine or SimpleNamespace(
        b=agent.b, _lineages=set(agent.b.C["lineages"]), _index=engine81.SITES
    )

    @lru_cache(maxsize=1)
    def full():
        return engine or engine81.Engine(agent.b)

    def run(question, online=False, emit=None, history=(), chart=None):
        task = None if online or chart is not None else follow(agent, lookup, question, history)
        if task:
            kind, p, origin, branch, sources = task
            if kind == "specific":
                d = detection.report(agent, full(), question, history, p, origin)
                if sources:
                    if "classes140" in d:
                        projects = d["classes140"]["projects"]
                    elif "select123" in d:
                        tab = d["select123"]
                        projects = [dict(zip(tab["columns"], x)) for x in tab["values"]]
                    else:
                        projects = []
                    if projects:
                        labels = ", ".join(short(x["project"], x["id"]) for x in projects[:4])
                        phrase = (
                            f"{len(projects)} 个可比项目包括 {labels}。"
                            if d["scope"]["zh"]
                            else f"The {len(projects)} comparable projects include {labels}."
                        )
                        d["result"]["answer"] = d["memory"]["topic"] + " · " + phrase
            else:
                d = render(agent, p, kind, question, history, origin, branch, sources)
            d["version"] = "HiMOAgent 159"
            if branch:
                d["memory"]["branch151"] = True
            return d
        return previous(question, online, emit, history, chart)

    agent.run = run
    agent._tasks159 = True
