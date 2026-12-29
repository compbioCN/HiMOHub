"""Follow a within-project gene pair into a verified case and control stratum."""

import re
from functools import wraps
from urllib.parse import urlencode
import ask178, paired184


def rx(s):
    return re.compile(s, re.I)


CASE = rx(r"病例(?:组)?|病人|患者(?:组)?|\b(?:cases?|patients?)\b")
HEALTHY = rx(
    r"健康(?:组|人群|人|志愿者|者|供者|样本)?(?:对照组?)?|\bhealthy(?: (?:subjects?|people|donors?|controls?))?\b"
)
MATCH = rx(r"同(?:一|一个)?项目(?:内|中)?|(?:the )?same (?:studies|projects?)|matched projects?")
BLOCK = rx(
    r"疾病对照|正常对照|配对供者|供者|供体|样本量|病例数|非健康|排除|剔除|未治疗|对照组织|非病例|\b(?:paired donors?|unaffected|exclude|not|treatment|controls? only from|significant|donors?|bulk|normal|non[- ]?inflamed|tissue injury)\b"
)
ALL = rx(r"所有(?:研究)?组|全(?:部|项目)分?组|all (?:study )?groups")
COMPARE = rx(
    r"比较|对比|比一比|同时看|一起看|和|与|差别|分别|\b(?:and|compare|versus|vs\.?|both)\b"
)
FILL = rx(
    r"在|里|内|中|的|也|再|限|只|仅|请|问|看|按|一下|现在|呢|吗|如何|多少|各自|那|回到|改为|改成|换成|换到|跟|中有|情况|结果|再给我|给我|比例|分开|展示|显示|\b(?:what|how|about|only|please|just|in|of|the|for|with|restrict|to|show|me|switch|back|include|all|rates?|groups?|results?|now|them)\b|[ ,.，。?？!！:：]"
)


def clean(q):
    from anchor151 import PREFIX

    if not isinstance(q, str) or len(q) > 300:
        return (q, None)
    jump = PREFIX.match(q)
    prefix = jump[0] if jump else ""
    body = q[len(prefix) :]
    if BLOCK.search(body):
        return (q, None)
    case = CASE.search(body)
    health = HEALTHY.search(body)
    show = ALL.search(body)
    if not (case or health or show):
        return (q, None)
    if show and (case or health):
        return (q, None)
    if show:
        group = "all"
    elif health and (case or MATCH.search(body) or re.search(r"比较|对比|\bcompare\b", body, re.I)):
        group = "matched"
    else:
        group = "case" if case else "healthy"
    rest = MATCH.sub(" ", CASE.sub(" ", HEALTHY.sub(" ", ALL.sub(" ", body))))
    if ask178.EXCLUDE.search(rest):
        return (q, None)
    if not FILL.sub("", COMPARE.sub("", ask178.WITHIN.sub("", rest))).strip():
        return (prefix + "在同一个细胞里呢", group)
    if not ask178.WITHIN.search(rest):
        return (q, None)
    return (prefix + rest, group)


def resolve(a, engine, q, h):
    from anchor151 import PREFIX

    if not isinstance(q, str) or len(q) > 300:
        return
    now, arm = clean(q)
    if not arm:
        if not h or not any(
            (CASE.search(t) or HEALTHY.search(t) or ALL.search(t))
            for item in h[-100:]
            if isinstance(item, dict)
            and isinstance((t := item.get("question")), str)
            and len(t) <= 300
        ):
            return
        if ask178.direct(a, q):
            return
    if (
        arm
        and not ask178.WITHIN.search(q)
        and not any(
            ask178.WITHIN.search(v[:300])
            for e in h[-100:]
            if isinstance(e, dict) and isinstance((v := e.get("question")), str)
        )
    ):
        return
    items = list(h)
    explicit = bool(ask178.WITHIN.search(q))
    curr = q
    end = len(items)
    lower = max(0, end - 100)
    while True:
        jump = PREFIX.match(curr)
        i = int(jump[1] or jump[2]) - 1 if jump else end - 1
        if i < lower or i >= end or not isinstance(items[i], dict):
            break
        curr = items[i].get("question")
        if not isinstance(curr, str):
            return
        explicit = explicit or bool(ask178.WITHIN.search(curr[:300]))
        text, group = clean(curr)
        if group:
            items[i] = dict(items[i], question=text)
            if arm is None:
                arm = group
        if (
            not PREFIX.match(text)
            and (ask178.WITHIN.search(text) or ask178.CORR.search(text))
            and ask178.direct(a, text)
        ):
            break
        if items[i].get("reset"):
            break
        end = i
    if not arm or not explicit:
        return

    spec = ask178.resolve(a, engine, now, items)
    if not spec:
        return
    return spec, arm


def result(a, q, h, s, arm):
    from copy import deepcopy
    from guard89 import guard89
    from scope174 import SITES
    from labels124 import ZH
    from tasks159 import studies

    if arm == "all" or not s["within"]:
        return ask178.result(a, q, h, s)
    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 186"

    def t(en, cn):
        return cn if d["scope"]["zh"] else en

    b = a.b
    genes, code, site, cell, project = (s[k] for k in ("genes", "code", "site", "cell", "project"))
    dx = a.dx[code]["disease_id"]
    label = {
        "case": t("Cases", "病例"),
        "healthy": t("Healthy controls", "健康对照"),
        "matched": t("Cases vs healthy", "病例与健康对照"),
    }[arm]
    title = " · ".join(
        v
        for v in (
            code,
            t(site, SITES.get(site, site)),
            t(cell, ZH.get(cell, cell)),
            project,
            " × ".join(genes),
            label,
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
    filt = dict(gene=",".join(genes), dx=dx, group181=arm)
    if cell:
        filt["lineage"] = cell
    ids = list(b.ids(filt))
    if s["preserve"] and site:
        p = deepcopy(a.route(s["seed"]))
        p["diseases"] = [code]
        p.tissues = (site,)
        ids = [r["sc"] for r in studies(a, p) if r["sc"] in ids]
        filt["ids"] = ",".join(map(str, ids))

    def name(i):
        return b.ROWS[b.S[i]["idx"]]["project"].split("/")[-1]

    ids = [
        i
        for i in ids
        if (not project or name(i) == project)
        and (not cell or cell in b.S[i]["lineage"])
        and (not site or i in b._sites177.get(site, ()))
    ]
    if not ids:
        d["result"]["answer"] = title + " · " + t("No matching projects.", "没有匹配项目。")
        return d
    filt.update(view="within", study=str(ids[0]) if project else "all")
    if site:
        filt["tissue177"] = site
    url = "/gene?" + urlencode(filt)
    rows = [b.partners(dict(filt, id=i, pair172="1")) for i in ids]

    def ratio(p):
        n = p["measured"]
        return f"{p['both']:,}/{n:,} ({100 * p['both'] / n:.3g}%)" if n else "—"

    if arm == "matched":
        report = paired184.aggregate(rows)
        k = len(report["ids"])
        if k:
            c, u = ratio(report["case"]), ratio(report["healthy"])
            msg = t(
                f"Across {k} projects with both groups, double positives were {c} among cases and {u} among healthy controls.",
                f"在两组均有测量的 {k} 个项目中，病例双阳性为 {c}，健康对照为 {u}。",
            )
        else:
            msg = t(
                "No project measured both genes in both groups.",
                "没有一个项目在两组中都同时测量了两个基因。",
            )

        def item(v):
            return (
                name(v["id"])[:12]
                + " "
                + ratio(v["groups184"]["case"]["paired172"])
                + " / "
                + ratio(v["groups184"]["healthy"]["paired172"])
            )

        parts = [item(v) for v in rows if v["eligible"]]
        note = t(
            "Only projects with joint measurements in each group contribute. Counts are profiles, matched by project.",
            "按项目取两组共同覆盖范围。分母为同时测量两个基因的表达谱，未做供者配对。",
        )
    else:
        keep = [v for v in rows if v["paired172"]["measured"]]
        k = len(keep)
        stats = {
            key: sum(v["paired172"][key] for v in keep)
            for key in ("measured", "both", "positive_x", "positive_y")
        }
        report = dict(ids=[v["id"] for v in keep], projects=len(ids), **stats)
        parts = [name(v["id"])[:12] + " " + ratio(v["paired172"]) for v in keep]
        rs = [v["rows"][0]["r"] for v in keep if v["rows"]]
        if k:
            msg = t(
                f"{ratio(stats)} jointly measured profiles were double positive across {k} projects.",
                f"{k} 个项目中，双阳性为 {ratio(stats)}。",
            )
            if rs:
                span = f"{min(rs):+.4f} … {max(rs):+.4f}" if len(rs) > 1 else f"{rs[0]:+.4f}"
                msg += t(
                    f" Within-project Pearson r ({len(rs)}/{k}) {span}.",
                    f"{len(rs)}/{k} 个项目可估计项目内 Pearson r（{span}）。",
                )
            else:
                msg += t(
                    " No estimable within-project correlation.", "没有项目满足相关性估计条件。"
                )
            v = max(keep, key=lambda v: v["paired172"]["both"])
            n = v["paired172"]["both"]
            if k > 1 and n * 2 > stats["both"]:
                src = name(v["id"])[:12]
                msg += t(
                    f" {src} contributed {n:,} double positives.",
                    f"其中 {n:,} 条双阳性来自 {src}。",
                )
        else:
            msg = t(
                "No jointly measured profiles for this group.", "该组没有同时测量两个基因的表达谱。"
            )
        note = t(
            "Counts refer to profiles with verified group labels. Projects may differ between groups.",
            "按有明确组别记录的表达谱计数。单独筛选两组时，覆盖的项目可能不同。",
        )
    if s["listing"] and parts:
        msg += (" " + t("First 8. ", "先列出 8 项。") if len(parts) > 8 else " ") + " · ".join(
            parts[:8]
        )
    if s["preserve"] and site:
        note += t(" Retaining the original site-tagged studies.", "沿用原先按部位标签选取的项目。")
    d["records"] = [
        dict(
            id="D1",
            kind="Within-study co-detection",
            title=title,
            finding=note,
            url=url,
            arm=arm,
            summary186=report,
        )
    ]
    d["result"].update(
        answer=title + " · " + msg,
        mode="records",
        ids=["D1"],
        evidence=[dict(id="D1", label=title, text=note, url=url)],
        next="",
        follow=t("List projects", "逐个项目列出来")
        if arm == "matched" and not s["listing"]
        else t("Compare cases and healthy controls", "比较病例和健康对照")
        if arm != "matched"
        else "",
    )
    return d


def install(a, engine):
    if getattr(a, "_compare186", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            spec = resolve(a, engine, question, history or ())
            if spec:
                return result(a, question, history or (), *spec)
        return old(question, online, emit, history, chart)

    a.run = run
    a._compare186 = True
