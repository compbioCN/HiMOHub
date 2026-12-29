"""Control reuse in two disease-specific arms of one named atlas study.

The overlap index checks row identity. Counts refer to the selected, verified
case and healthy rows, not the paper's enrollment or a differential model.
"""

import re
from urllib.parse import urlencode
import numpy as np
import ask193, ask178, compare186, donor188
from anchor151 import PREFIX


def rx(x):
    return re.compile(x, re.I)


CONTROL = rx(
    r"对照|健康(?:供者|供体|人|组|样本)|\b(?:controls?|healthy (?:donors?|subjects?|individuals?|participants?))\b"
)
SHARE = rx(
    r"共享|共用|重叠|同一(?:组|个|批|群|套|些)?|相同|复用|重复|独立|同批|\b(?:shar(?:e[ds]?|ing)|re[- ]?us(?:e[ds]?|ing)|same|overlap\w*|independent(?:ly)?|double[- ]count\w*|duplicat\w*)\b"
)
COUNT = rx(r"多少|几位|几名|人数|多少人|几人|供者数|\b(?:how many|count|number of)\b")
PROJECT = rx(r"\bGSE[0-9]+|GSE[0-9]+")
FOLLOW = rx(
    r"^\s*(?:涉及多少位供者|有多少(?:名|位)?(?:独立)?供者|多少供者|有多少供者|如何设计独立验证|排除后呢|how many (?:independent )?donors(?: are involved)?|how (?:can|would|should) (?:i|we|you) (?:test|design) (?:an )?independent (?:validation|replication)(?: study)?|independent validation)[?？。.\s]*$"
)
REFER = rx(
    r"这个(?:项目|研究)|该研究|这项研究|上述|这两(?:种|个)|刚才|之前|两个疾病|\b(?:this (?:study|project|cohort)|these (?:two|studies|diseases)|previous|the two (?:diseases|diagnoses))\b"
)
DESIGN = rx(
    r"设计|验证|排除|独立重复|剔除|去掉|\b(?:design|replicat\w*|validat\w*|exclude|excluding|without|remove)\b"
)
UNSUPPORTED = rx(
    r"治疗|用药|访视|反应者|未缓解|基线|效应|检验|病变|非炎症|已配对|配对供者|匹配供者|女(?:性|患者)|男性|儿童|年龄|仅限病|阴性对照|疾病对照|正常对照|无症状|乙状|降结肠|升结肠|脊髓液|脑脊液|\b(?:treated|treatments?|therapy|post[- ]treatment|baseline|follow[- ]up|inflammation|inflamed|non[- ]inflamed|women|men|female|male|children|aged?|sex|paired donors?|patient[- ]matched|unaffected|negative controls?|disease controls?|normal controls?|unhealthy|lesional|sigmoid|ascending|descending|csf|cerebrospinal|proteins?|bulk|effect sizes?|p[- ]?values?|significan\w*)\b"
)
UNSUPPORTED_NUM = rx(r"至少|不低于|>=|≥|\bat least\b")
ALL = rx(
    r"全部(?:表达谱|细胞|部位|组织)|不限制(?:基因|组织|细胞)|项目总体|整个项目|\b(?:whole (?:project|study)|all (?:profiles|cells|tissues|sites)|without (?:a )?gene filter)\b"
)
PRIOR = rx(
    r"病例|患者|供者|健康|项目|对照|换成|病种|研究|临床|\b(?:cases?|patients?|donors?|healthy|controls?|study|project|disease|what about|diagnoses|cohort|in cases)\b"
)


def _control(s):
    if not CONTROL.search(s):
        return False
    focus = re.sub(
        r"同一(?:个)?(?:细胞|条表达谱|项目|部位|组织|个体|研究)|\bsame (?:cells?|projects?|tissues?|sites?|study|studies|donors?|profile)\b",
        " ",
        s,
        flags=re.I,
    )
    return bool(SHARE.search(focus))


def _path(q, h):
    # Use only literal questions and explicit branch positions. A reset is the
    # last admissible turn. Old answers, projections and client scopes are inert.
    stop = max(0, len(h) - 100)
    j = len(h)
    for _ in range(12):
        jump = PREFIX.match(q)
        prev = int(jump[1] or jump[2]) - 1 if jump else j - 1
        if not stop <= prev < j or not isinstance(h[prev], dict):
            return
        q = h[prev].get("question")
        if not isinstance(q, str) or len(q) > 300:
            return
        yield prev, PREFIX.sub("", q)
        if h[prev].get("reset"):
            return
        j = prev


def _unsupported(p, body):
    return (
        UNSUPPORTED.search(body)
        or UNSUPPORTED_NUM.search(body)
        or p.unsupported_disease
        or p.fine
        or p.assays
        or p.platforms
        or p.treatment
        or p["programs"]
        or p["probes"]
        or p["methyl"]
        or p["spatial"]
        or len(p.tissues) > 1
        or len(p["populations"]) > 1
        or len(p["genes"]) > 2
        or len(p["accessions"]) > 1
    )


def resolve(a, engine, q, h):
    if not isinstance(q, str) or not q or len(q) > 300:
        return
    body = PREFIX.sub("", q)
    direct = _control(body)
    count = COUNT.search(body) and CONTROL.search(body)
    if not (direct or count or FOLLOW.fullmatch(body)):
        return
    path = list(_path(q, h))
    prior = bool(
        path
        and (
            _control(path[0][1])
            or (
                CONTROL.search(path[0][1])
                and COUNT.search(path[0][1])
                and len(a.route(path[0][1])["diseases"]) == 2
            )
        )
    )
    p = a.route(body)
    if not (direct or prior or count and len(p["diseases"]) >= 2):
        return
    if not direct and (ask178.WITHIN.search(body) or p.treatment or p["spatial"] or p["methyl"]):
        return
    if not direct and len(p["diseases"]) == 1:
        return
    if _unsupported(p, body):
        return "scope"
    if PREFIX.match(q) and not path:
        return "missing"
    codes = list(p["diseases"])
    specific = list(p["accessions"])
    project = next(iter(specific), "")
    cell = next(iter(p["populations"]), "")
    site = next(iter(p.tissues), "")
    genes = list(p["genes"])
    parent = 0
    floor = 1
    # An explicit independent question starts a new check. Carry a previous
    # selection only for a genuine follow-up or a back-reference.
    contextual = (not codes and not project) or REFER.search(body) or PREFIX.match(q)
    reuse_project = bool(REFER.search(body))
    if contextual and path:
        for j, old in path:
            if _control(old) or FOLLOW.fullmatch(old):
                reuse_project = reuse_project or bool(REFER.search(old))
                op = a.route(old)
                if _unsupported(op, old):
                    return "scope"
                if not codes:
                    codes = list(op["diseases"])
                if not project:
                    project = next(iter(op["accessions"]), "")
                if not ALL.search(body):
                    cell = cell or next(iter(op["populations"]), "")
                    site = site or next(iter(op.tissues), "")
                    genes = genes or list(op["genes"])
                parent = parent or j + 1
                if (
                    len(op["diseases"]) == 2
                    and not REFER.search(old)
                    and not PREFIX.match(h[j]["question"])
                ):
                    break
                continue
            turns = h[: j + 1]
            donor = ask193.resolve(a, engine, "List projects", turns)
            both = compare186.resolve(a, engine, "List projects", turns) if not donor else None
            spec = donor[0] if donor else both[0] if both and both[1] == "matched" else None
            if spec and spec["within"]:
                if donor:
                    floor = donor[1]
                if spec["preserve"] and spec["site"]:
                    return "scope"
                chain = [(k, v) for k, v in path if spec["origin"] - 1 <= k <= j]
                if not codes:
                    codes = list(
                        dict.fromkeys(
                            [spec["code"]] + [x for _, v in chain for x in a.route(v)["diseases"]]
                        )
                    )
                if spec["code"] not in codes or len(codes) > 2:
                    return "missing"
                project = project or spec["project"]
                if not project and reuse_project:
                    for _, v in chain:
                        if ask178.EXPAND.search(v):
                            break
                        if m := PROJECT.search(v):
                            project = m[0].upper()
                            break
                if not ALL.search(body):
                    genes = genes or spec["genes"]
                    cell = cell or spec["cell"]
                    site = site or spec["site"]
                parent = parent or j + 1
                break
            prev = a.route(old)
            if not (PRIOR.search(old) or _control(old) or prev["accessions"]):
                break
            if _unsupported(prev, old):
                return "scope"
            if prev["diseases"]:
                if codes and set(codes) != set(prev["diseases"]):
                    break
                codes = codes or list(prev["diseases"])
            if not project:
                project = next(iter(prev["accessions"]), "")
            if not ALL.search(body):
                genes = genes or list(prev["genes"])
                cell = cell or next(iter(prev["populations"]), "")
                site = site or next(iter(prev.tissues), "")
            parent = parent or j + 1
            if len(codes) >= 2 or project:
                break
    if len(codes) != 2 or len(set(codes)) != 2:
        return "missing"
    if any(t not in a.dx for t in codes):
        return "missing"
    if any(g not in a.b.sc._GENEMAP for g in genes):
        return "scope"
    if floor > 1:
        return "minimum"
    if project and not PROJECT.fullmatch(project):
        return "scope"
    return dict(
        codes=codes,
        project=project,
        cell=cell,
        site=site,
        genes=genes,
        parent=parent,
        design=bool(DESIGN.search(body)),
    )


def _row(a, engine, s, i, dxs):
    b = a.b
    cell, site, genes = s["cell"], s["site"], s["genes"]
    if cell and cell not in b.S[i]["lineage"] or site and i not in b._sites177.get(site, ()):
        return
    params = dict(lineage=cell) if cell else {}
    if site:
        params["tissue177"] = site
    project = b.ROWS[b.S[i]["idx"]]["project"].split("/")[-1]
    links = []
    checks = None
    if len(genes) == 2:
        f = dict(gene=",".join(genes), study=str(i), group181="matched", view="within", **params)
        d = b.partners(dict(f, dx=dxs[0], id=i, pair172="1", shared207="1"))
        other = next((r for r in d["shared207"] if r["dx"] == dxs[1]), None)
        if not other:
            return
        checks = [
            d["groups184"]["case"]["paired172"]["measured"],
            other["cases"],
            d["groups184"]["healthy"]["paired172"]["measured"],
        ]
        links = ["/gene?" + urlencode(dict(f, dx=dx)) for dx in dxs]
    else:
        args = dict(id=i)
        if cell or genes:
            args.update(tab="map", group="lineage")
            if cell:
                args["focus"] = cell
            if genes:
                args["gene"] = genes[0]
        links = ["/study?" + urlencode(args)]
    # Use the exact same atlas rows as the public control and donor summaries.
    # Never infer people from sample counts. Never return row indices or codes.
    with b._partner_lock:
        masks = [
            donor188._select(b, engine, i, dx, group, cell, site)
            for dx, group in [(dxs[0], "case"), (dxs[1], "case"), (dxs[0], "healthy")]
        ]
        if genes:
            measured = np.isfinite(b.sc.values(i, [b.sc._GENEMAP[g] for g in genes])).all(axis=1)
            masks = [m & measured for m in masks]
        sizes = [int(m.sum()) for m in masks]
        if checks is not None and sizes != checks:
            raise ValueError("Joint measurement scope changed")
        if not all(sizes):
            return
        donors = [None] * 3
        if donor188._study(i)["status"] == "verified":
            donor, _ = donor188._links(i)
            donors = [
                int(np.unique(donor[m]).size) if (donor[m] > 0).all() else None for m in masks
            ]
    return dict(id=i, project=project, profiles=sizes, donors=donors, links=links)


def result(a, engine, q, h, s):
    from guard89 import guard89
    from scope174 import SITES
    from labels124 import ZH

    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 210"

    def t(en, zh):
        return zh if d["scope"]["zh"] else en

    z = d["result"]
    if isinstance(s, str):
        z["answer"] = {
            "missing": t(
                "Which two diseases should I check for shared healthy controls? Include a study accession to limit the comparison.",
                "要核对哪两种疾病的健康对照？如限定一个研究，请一并提供项目编号。",
            ),
            "scope": t(
                "I can check two diseases within a project, with one supported tissue, one cell class and up to two genes. Which selection should I use?",
                "可核对同项目的两种疾病，限定一个已收录部位、一个细胞大类和至多两个基因。请确认筛选范围。",
            ),
            "minimum": t(
                "Control sharing is checked before a donor threshold. Should I use all jointly measured profiles?",
                "共用对照按设置供者门槛前的表达谱核对。是否用全部共同测量表达谱？",
            ),
        }[s]
        return d
    codes = s["codes"]
    project = s["project"]
    genes = s["genes"]
    site = s["site"]
    cell = s["cell"]
    title = " · ".join(
        x
        for x in (
            " / ".join(codes),
            project,
            t(site, SITES.get(site, site)),
            t(cell, ZH.get(cell, cell)),
            " × ".join(genes),
        )
        if x
    )
    d["scope"].update(
        diseases=codes,
        genes=genes,
        accessions=[project] if project else [],
        populations=[cell] if cell else [],
    )
    d["memory"].update(
        intent="shared_controls",
        topic=title,
        from_turn=s["parent"],
        source_turns=[s["parent"]] if s["parent"] else [],
        reset=not s["parent"],
    )
    dxs = [a.dx[k]["disease_id"] for k in codes]
    rows = []
    for i, dx in a.b._shared207.items():
        if not all(x in dx for x in dxs):
            continue
        if project and a.b.ROWS[a.b.S[i]["idx"]]["project"].split("/")[-1] != project:
            continue
        row = _row(a, engine, s, i, dxs)
        if row:
            rows.append(row)
    if not rows:
        z["answer"] = (
            title
            + " · "
            + t(
                "No project in this selection has verified cases for both diseases and the same healthy controls. Donor independence across studies is unknown.",
                "所选范围内没有核实到同一项目同时覆盖两病病例且共用明确健康对照。无法据此判断不同研究的供者是否独立。",
            )
        )
        if s["design"]:
            z["answer"] += t(
                " Verify the donor source and recruitment cohort for each project before choosing a separate validation set.",
                "请先核对各项目的供者来源和原始队列，再选择独立验证集。",
            )
        return d
    start = t(
        "The two comparisons reuse healthy controls. Count the control group once per project.",
        "两病比较共用健康对照，每个项目内的对照组只计一次。",
    )
    lines = [title + " · " + start]
    if not genes and not site and not cell:
        lines.append(
            t(
                "Counts cover atlas profiles with verified group labels. Other study groups are excluded.",
                "仅统计图谱中组别明确的表达谱，未纳入研究中的其他组别。",
            )
        )
    if genes:
        lines.append(
            t(
                "Counts use profiles measured for the selected gene"
                + ("s." if len(genes) > 1 else "."),
                "仅计所选基因均已测量的表达谱。",
            )
        )
    for row in rows:
        n, m, k = row["profiles"]
        x, y, z0 = row["donors"]
        detail = t(
            f"{codes[0]} {n:,} and {codes[1]} {m:,} case profiles, with {k:,} shared healthy profiles.",
            f"{codes[0]} 病例 {n:,} 条、{codes[1]} 病例 {m:,} 条，共用 {k:,} 条健康表达谱。",
        )
        if None not in row["donors"]:
            detail += t(
                f" Verified donors ‧ {codes[0]} {x}, {codes[1]} {y}, healthy {z0}.",
                f"核实供者为 {codes[0]} {x} 位、{codes[1]} {y} 位、健康 {z0} 位。",
            )
        else:
            detail += t(
                " Donor counts cannot be verified from these profiles.",
                "无法从这些表达谱核实供者人数。",
            )
        lines.append(row["project"] + " · " + detail)
        for idx, url in enumerate(row["links"]):
            label = (
                row["project"]
                + " · "
                + (
                    codes[idx] + t(" vs healthy", " 与健康对照")
                    if len(row["links"]) > 1
                    else t("Study overview", "研究概览")
                    if not genes and not cell
                    else t("Study map", "项目图谱")
                )
            )
            note = detail
            if len(row["links"]) > 1:
                ns = row["profiles"][idx]
                note = t(
                    f"{ns:,} case profiles and {k:,} shared healthy profiles.",
                    f"病例 {ns:,} 条，共用健康对照 {k:,} 条。",
                )
            d["records"].append(
                dict(
                    id="D" + str(len(d["records"]) + 1),
                    kind="Shared controls",
                    title=label,
                    finding=note,
                    url=url,
                )
            )
    if len(rows) > 1:
        lines.append(t("Do not add donor counts across projects.", "不同项目的供者数不相加。"))
    if s["design"]:
        lines.append(
            t(
                "Model both diagnoses against one control group per project. For independent validation, exclude "
                + ", ".join(r["project"] for r in rows)
                + " and check donor overlap in the remaining cohorts.",
                "每个项目用同一个对照组联合比较两病。做独立验证时，排除 "
                + "、".join(r["project"] for r in rows)
                + "，再核对其余队列的供者是否重叠。",
            )
        )
    d["shared210"] = dict(site=site, cell=cell, codes=codes, genes=genes, projects=rows)
    z.update(
        mode="records",
        answer="\n".join(lines),
        ids=[r["id"] for r in d["records"]],
        evidence=[
            dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"])
            for r in d["records"]
        ],
        follow=""
        if s["design"]
        else t(
            "How should I design independent validation without shared controls?",
            "排除这些共用对照后，如何设计独立验证？",
        ),
    )
    return d


def install(a, engine):
    if getattr(a, "_agent210", False):
        return
    if not hasattr(a.b, "_shared207"):
        raise ValueError("Install shared207 on the public browser first.")
    old = a.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            s = resolve(a, engine, question, history or ())
            if s:
                return result(a, engine, question, history or (), s)
        return old(question, online, emit, history, chart)

    a.run = run
    a._agent210 = True
