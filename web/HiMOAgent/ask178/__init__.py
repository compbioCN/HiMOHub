"""Respond to explicit within-profile questions from two public genes.

Project tags and profile-level anatomy are kept distinct. Derive old context from
the user's earlier questions only, and apply each explicit edit chronologically.
"""

import re
from functools import wraps
from urllib.parse import urlencode


def rx(s):
    return re.compile(s, re.I)


WITHIN = rx(
    r"同一?(?:个|一)?细胞(?:中|内|里)?|共同检出|同时检出|双阳|共检出|共表达|逐细胞|细胞内|细胞层面|同一条表达谱|\b(?:same (?:individual )?cells?|within[- ](?:the |a |each )?(?:same )?(?:cells?|stud(?:y|ies)|projects?)|co[- ]?(?:express\w*|detect\w*)|double[- ]positive|both (?:positive|detected|expressed)|per[- ]cell|cell[- ]level)\b"
)
CORR = rx(r"是否相关|相关吗|相关性|相关系数|\b(?:correlat\w*|associated with)\b")
EXCLUDE = rx(
    r"病例|患者|病人|健康|对照|病灶|病变|炎症区|非炎症|阴性对照|差异|信号通路|细胞间|供者|供体|样本间|治疗|干预|蛋白|染色质|空间|上调|下调|富集|机制|比较两|亚型|亚群|髓系|显著|统计学|前后|用药|甲基化|性别|仅限|去掉|删除|剔除|排除|拮抗|因果|关联疾病|(^|[^A-Za-z])(?:ranked|phenotypes?|cases?|patients?|controls?|healthy|inflamed|uninflamed|lesional|donors?|subjects?|significan\w*|p[- ]?value|partial|spearman|kendall|adjusted|treatment|treated|blood vs|between|differentia\w*|bulk|spatial|atac|methyl\w*|proteins?|programs?|pathways?|drugs?|subtypes?|exclude|excluding|without|response|responders?|myeloid|cell.cell|matching|markers?)\b"
)
LIST = rx(
    r"逐个项目(?:列出来|查看|列出)?|每个项目呢?|按项目(?:列出|看|分开)?|列出项目|哪些项目|项目明细|各项目(?:的结果|分别呢)?|下载明细|show (?:me )?(?:each project|the studies|the breakdown|the projects|project details)|by project|list (?:the )?(?:studies|projects)"
)
EXPAND = rx(
    r"纳入(?:全部|所有)(?:有结肠记录的|有部位记录的|匹配的?)?项目|所有匹配项目|包括所有匹配项目|include all matching projects|expand to all matching projects"
)
ONE = rx(r"(?:只看|仅看|看一下|in |just |what about |only )? *(GSE[0-9]{3,10}) *(?:呢|only)?")
BACK = rx(r"按项目均值呢?|项目间呢?|回到项目均值|across project means|across studies")


def direct(a, q):
    if not WITHIN.search(q) and not CORR.search(q):
        return
    if EXCLUDE.search(q) or len(q) > 300:
        return
    p = a.route(q)
    if (
        len(p["genes"]) != 2
        or len(p["diseases"]) != 1
        or len(p["populations"]) > 1
        or len(p.tissues) > 1
    ):
        return
    if (
        p.fine
        or p.unsupported_disease
        or p.assays
        or p.platforms
        or p.want_donor
        or p.healthy
        or p.controls
        or p.treatment
    ):
        return
    if any(
        p[k] for k in ("accessions", "probes", "programs", "spatial", "methyl", "marker", "design")
    ):
        return
    if any(g not in a.b.sc._GENEMAP for g in p["genes"]):
        return
    return dict(
        seed=q,
        genes=p["genes"],
        code=p["diseases"][0],
        site=next(iter(p.tissues), ""),
        cell=next(iter(p["populations"]), ""),
        within=bool(WITHIN.search(q)),
        preserve=not WITHIN.search(q),
        project="",
    )


def resolve(a, engine, q, h):
    from anchor151 import PREFIX
    from tasks159 import edit, normalized

    if not isinstance(q, str) or not q or len(q) > 300:
        return
    associated = bool(re.search(r"\bassociated with\b", q, re.I))
    if not h and not WITHIN.search(q) and not associated:
        return
    edits = []
    pos = len(h)
    branch = 0
    lower = max(0, pos - 100)
    while True:
        jump = PREFIX.match(q)
        prev = pos - 1
        if jump:
            prev = int(jump[1] or jump[2]) - 1
            if prev < lower or prev >= pos:
                return
            if pos == len(h):
                branch = prev + 1
            q = q[jump.end() :]
        s = normalized(q)
        if not jump:
            spec = direct(a, q)
            if spec:
                break
        if prev < lower or len(q) > 155:
            return
        if pos != len(h) and h[pos].get("reset"):
            return
        if LIST.fullmatch(s):
            change = {"list": True}
        elif EXPAND.fullmatch(s):
            change = {"expand": True}
        elif ONE.fullmatch(s):
            change = {"project": ONE.fullmatch(s)[1].upper()}
        elif BACK.fullmatch(s):
            change = {"back": True}
        elif WITHIN.search(s) and not EXCLUDE.search(s):
            p = a.route(q)
            if (
                p["genes"]
                or p["accessions"]
                or p.fine
                or p.unsupported_disease
                or p.assays
                or p["programs"]
                or p.platforms
                or p.want_donor
                or p.treatment
                or p.healthy
                or p.controls
            ):
                return
            if len(p["diseases"]) + len(p["populations"]) + len(p.tissues) > 0:
                return
            change = {"within": True}
        else:
            if pos == len(h) and not any(
                WITHIN.search(str(t.get("question", ""))[:300])
                for t in h[-100:]
                if isinstance(t, dict)
            ):
                return
            change = edit(a, engine, q)
            if not change or not set(change) <= {"code", "site", "cell", "sources"}:
                return
            if "sources" in change:
                change = {"list": True}
        edits.append(change)
        pos = prev
        if not isinstance(h[pos], dict):
            return
        q = h[pos].get("question")
        if not isinstance(q, str) or len(q) > 300:
            return
    prior = False
    for e in reversed(edits):
        prior = prior or spec["within"]
        if "back" in e:
            spec.update(within=False, project="", preserve=True)
        elif "expand" in e:
            spec.update(project="", preserve=False)
        elif "project" in e:
            spec["project"] = e["project"]
        elif "within" in e:
            spec["within"] = True
        elif "code" in e or "site" in e:
            spec.update(e, project="", preserve=not spec["within"])
        elif "cell" in e:
            spec["cell"] = e["cell"]
    if (
        not spec["within"]
        and not (prior and edits and "back" in edits[0])
        and not (associated and not edits)
    ):
        return
    spec.update(
        origin=branch or pos + 1, branch=bool(branch), listing=bool(edits and "list" in edits[0])
    )
    return spec


def result(a, q, h, s):
    from guard89 import guard89
    from tasks159 import studies
    from scope174 import SITES
    from labels124 import ZH

    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 178"

    def t(en, cn):
        return cn if d["scope"]["zh"] else en

    b = a.b
    genes, code, site, cell, project = (s[k] for k in ("genes", "code", "site", "cell", "project"))
    dx = a.dx[code]["disease_id"]
    title = " · ".join(
        v
        for v in (
            code,
            t(site, SITES.get(site, site)),
            t(cell, ZH.get(cell, cell)),
            project,
            " × ".join(genes),
        )
        if v
    )
    d["scope"].update(
        genes=genes,
        diseases=[code],
        populations=[cell] if cell else [],
        accessions=[project] if project else [],
    )
    origin = s["origin"]
    d["memory"].update(
        intent="co_detection",
        topic=title,
        from_turn=origin if origin <= len(h) else 0,
        source_turns=[origin] if origin <= len(h) else [],
        reset=origin > len(h),
    )

    def answer(msg, detail=None, follow=""):
        z = d["result"]
        if detail:
            d["records"] = [
                dict(
                    id="D1",
                    title=title,
                    kind="Within-study co-detection" if s["within"] else "Across-study correlation",
                    **detail,
                )
            ]
            z.update(
                mode="records",
                ids=["D1"],
                evidence=[dict(id="D1", label=title, text=detail["finding"], url=detail["url"])],
            )
        z.update(answer=title + " · " + msg, follow=follow, next="")
        return d

    filt = dict(gene=",".join(genes), dx=dx)
    if cell:
        filt["lineage"] = cell
    ids = list(b.ids(filt))
    if s["preserve"] and site:
        from copy import deepcopy

        p = deepcopy(a.route(s["seed"]))
        p["diseases"] = [code]
        p.tissues = (site,)
        ids = [r["sc"] for r in studies(a, p) if r["sc"] in ids]
        filt["ids"] = ",".join(map(str, ids))

    def name(i):
        return b.ROWS[b.S[i]["idx"]]["project"].split("/")[-1]

    if project:
        ids = [i for i in ids if name(i) == project]
    if not ids:
        return answer(t("No project matches this selection.", "当前筛选范围内没有匹配项目。"))
    if not s["within"]:
        data = b.corr(filt)
        n = len(data["points"])
        row = next(iter(data["rows"]), None)
        msg = (
            t(
                f"Pearson r = {row['r']:+.6f} across {n} paired project means.",
                f"按 {n} 个项目均值计算，Pearson r = {row['r']:+.6f}。",
            )
            if row
            else t(f"{n} paired projects. No estimate.", f"可配对项目 {n} 个，无法估计相关系数。")
        )
        note = t(
            "Each mean pools all study groups and sites within a project.",
            "每个项目合并各研究组及部位计算均值。",
        )
        return answer(
            msg,
            dict(
                url="/gene?" + urlencode(dict(filt, view="corr")),
                finding=note,
                n=n,
                r=row and row["r"],
            ),
        )
    ids = [
        i
        for i in ids
        if (not cell or cell in b.S[i]["lineage"]) and (not site or i in b._sites177.get(site, ()))
    ]
    if not ids:
        return answer(
            t("No matching profiles with this annotation.", "没有符合该部位和细胞注释的项目。")
        )
    filt.update(view="within", study=str(ids[0]) if project else "all")
    if site:
        filt["tissue177"] = site
    results = []
    for i in ids:
        rec = b.partners(dict(filt, id=i, pair172="1"))
        info = rec["paired172"]
        r = rec["rows"][0]["r"] if rec["rows"] else None
        results.append(dict(study=i, project=name(i), r=r, **info))
    n = sum(v["measured"] for v in results)
    both = sum(v["both"] for v in results)
    rs = [v["r"] for v in results if v["r"] is not None]
    k, m = len(rs), len(ids)
    if n:
        pct = f"{100 * both / n:.3g}%"
        msg = t(
            f"{both:,}/{n:,} jointly measured profiles were double positive ({pct}).",
            f"同时测量两个基因的表达谱中，双阳性为 {both:,}/{n:,}（{pct}）。",
        )
    else:
        msg = t("No jointly measured profiles.", "没有同时测量两个基因的表达谱。")
    if k:
        extrema = f"{min(rs):+.4f} … {max(rs):+.4f}" if k > 1 else f"{rs[0]:+.4f}"
        msg += t(
            f" Within-project Pearson r in {k}/{m} projects was {extrema}.",
            f"{k}/{m} 个项目可估计项目内 Pearson r（{extrema}）。",
        )
    elif n:
        msg += t(" No project met the Pearson criteria.", "没有项目满足相关性估计条件。")
    if s["listing"]:
        msg += (t(" First 10 projects. ", " 先列出 10 个项目。") if m > 10 else " ") + " · ".join(
            f"{v['project'][:12]} {v['both']:,}/{v['measured']:,}"
            if v["measured"]
            else v["project"][:12] + " —"
            for v in results[:10]
        )
    note = t(
        "Project tags select studies. Counts pool their study groups.",
        "疾病标签筛选项目，计数合并各研究组。",
    )
    if site:
        note += t(" Anatomy is filtered per profile.", "部位按表达谱筛选。")
    if s["preserve"] and site:
        note += t(
            " Restricted to the project list selected by site tags.", "限部位标签筛出的项目名单。"
        )
    if k < m:
        note += t(
            " Pearson needs ≥20 jointly measured profiles, ≥5 positive per gene and variation in both.",
            "估计 r 要求至少 20 条共同测量的表达谱，每个基因至少 5 条阳性且均有变异。",
        )
    follow = (
        t("Include all matching projects", "纳入所有匹配项目")
        if project or (site and s["preserve"])
        else t("List projects", "逐个项目列出来")
        if not s["listing"]
        else ""
    )
    return answer(
        msg,
        dict(
            url="/gene?" + urlencode(filt),
            finding=note,
            unit="profiles",
            measured=n,
            both=both,
            estimates=k,
            projects=m,
            breakdown=results,
        ),
        follow,
    )


def install(a, engine):
    if getattr(a, "_ask178", False):
        return
    previous = a.run

    @wraps(previous)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            spec = resolve(a, engine, question, history or ())
            if spec:
                return result(a, question, history or (), spec)
        return previous(question, online, emit, history, chart)

    a.run = run
    a._ask178 = True
