"""Show studies with the requested specimen and control before describing effects."""

from functools import wraps
from pathlib import Path
import re
import molecule292 as mol
import methyl293 as methyl

D = Path(__file__).resolve().parent
scope_set = {
    ("RA", "Synovium"),
    ("Perio", "Gingiva"),
    ("Asthma", "Airway epithelium"),
    ("AtD", "Skin"),
    ("SjD", "Salivary gland"),
    ("UC", "Colon"),
    ("PsO", "Skin"),
}
SOURCES = mol.rx(
    r"来自|哪(?:些|个|几|一).{0,10}(?:来源|研究|项目|队列|数据集)|哪些研究|有无研究|研究来源|查来源|转录证据|队列证据|查研究|数据来源|\b(?:studies|sources|datasets|cohorts|projects|which (?:study|cohort|project)|source evidence)\b"
)
ONLY = mol.rx(
    r"只(?:保留|看|要)|仅(?:保留|看|要)|改成|换成|限定|还是|选用|\b(?:only|instead|just|restrict|keep|change|switch)\b"
)
OA = mol.rx(r"骨关节炎|\b(?:OA|osteoarthritis)\b")
HEALTHY = mol.rx(r"健康|\bhealthy\b")
UNSUPPORTED = mol.rx(
    r"单细胞|单核细胞|供者模型|血浆|滑液|程序|治疗|分期|非皮损|未发炎|炎症区域|基因集|滑膜液|成纤维|细胞比例|细胞亚型|亚群|预后|复发|相关性|网络|空间|临床诊断|用药|机制|设计|假说|(?:bulk|single[- ](?:cell|nucle)|scRNA|snRNA|donor model|plasma|synovial fluid|spatial|remission|drug|treatment|follow.up|relapse|design|mechanism|subtype|miRNA|program|rank|correlation|hypothesis|expression array|microarray|RNA.?seq|steroid)\b"
)
EXCLUDE = re.compile(
    r"(?:排除|不(?:看|含|要|包括)|去掉|\b(?:except|exclude|excluding|omit|without|not)\s*)([^，,。.?？]{1,42})",
    re.I,
)


def carry_pair(a, q, h):
    # Rebuild the pair from two adjacent question turns. Never trust answer text or client scopes.
    if (
        not h
        or a.route(q)["genes"]
        or re.search("新问题|reset|new (topic|question)|重新开始", q, re.I)
    ):
        return
    for i in range(len(h), max(-1, len(h) - 4), -1):
        t = q if i == len(h) else h[i]["question"]
        if len(t) > 320 or i < len(h) and h[i].get("reset"):
            break
        u = a.route(t)
        if u["accessions"] or u["genes"]:
            break
        if re.search(
            r"这两种蛋白|这两个基因|both (?:of these )?(?:proteins|genes)|these two (?:proteins|genes)",
            t,
            re.I,
        ):
            if i < 2 or h[i - 1].get("reset"):
                return
            v = [a.route(x["question"]) for x in h[i - 2 : i]]
            if any(x["accessions"] or len(x["genes"]) != 1 for x in v):
                return
            if not all(mol.PROT(x["question"]) or mol.RNA(x["question"]) for x in h[i - 2 : i]):
                return
            if v[0]["diseases"] and v[1]["diseases"] and v[0]["diseases"] != v[1]["diseases"]:
                return
            pair = list(dict.fromkeys(r["genes"][0] for r in v))
            if len(pair) == 2:
                return pair
            return
        if not (mol.PROT(t) or mol.RNA(t) or mol.REL(t)):
            break


def route(a, q, h):
    if not isinstance(q, str) or len(q) > 320 or UNSUPPORTED(q) or mol.PROT(q) or methyl.METH(q):
        return
    if not (SOURCES(q) and mol.RNA(q) or (OA(q) or HEALTHY(q)) and (mol.RNA(q) or ONLY(q))):
        return
    from research68 import blocked

    if blocked(q):
        return
    removed = EXCLUDE.findall(q)
    if any(
        not re.fullmatch(r"\s*(?:外周血|血液|血|(?:peripheral |whole )?blood)\s*", x, re.I)
        for x in removed
    ):
        return
    cleaned = EXCLUDE.sub(" ", q)
    s = mol.state(a, cleaned, h)
    if not s or s["accessions"] or not 1 <= len(s["genes"]) <= 3:
        return
    if not s["raw"]["genes"] and s["origin"]:
        s["genes"] = carry_pair(a, q, h) or s["genes"]
    if not mol.RNA(q) and not (h and mol.RNA(h[-1].get("question", ""))):
        return
    if s["raw"]["populations"] and s["sites"] != ["Airway epithelium"]:
        return
    if len(s["diseases"]) != 1 or len(s["sites"]) != 1:
        return
    dx, tissue = s["diseases"][0], s["sites"][0]
    if (dx, tissue) not in scope_set or OA(q) and dx != "RA":
        return
    if OA(q) and HEALTHY(q):
        return
    s["control"] = "OA" if OA(q) else "healthy" if HEALTHY(q) else "any"
    if s["origin"] and s["control"] == "any" and not s["raw"]["diseases"] and h:
        prev = h[-1].get("question", "")
        if mol.RNA(prev) or ONLY(prev):
            if OA(prev) and dx == "RA":
                s["control"] = "OA"
            elif HEALTHY(prev):
                s["control"] = "healthy"
    s["ref"] = "OA" if s["control"] == "OA" else ""
    return s


def results(a, s):
    import rnacatalog296 as api

    dx, site = s["diseases"][0], s["sites"][0]
    return [api.lookup(g, dx, site, s["control"]) for g in s["genes"]]


def dispatch(a, q, h, s, online, emit):
    info = results(a, s)
    if not info or any(not x or x.get("status") == "unsupported" for x in info):
        return
    zh = s["zh"]

    def t(c, e):
        return c if zh else e

    dx, site = s["diseases"][0], s["sites"][0]
    ref = {
        "OA": t("骨关节炎对照", "OA controls"),
        "healthy": t("明确健康对照", "explicit healthy controls"),
        "any": t("原研究分组", "study-defined groups"),
    }[s["control"]]
    head = " · ".join(
        [a.dx[dx]["disease" if zh else "label"], mol.SITE_ZH.get(site, site) if zh else site, ref]
    )
    records = []
    sentences = []
    for item in info:
        g = item["gene"]
        active = [r for r in item["rows"] if r["status"] in ("tested", "measured")]
        donors = [r for r in active if r["kind"] == "donor"]
        matrix = [r for r in active if r["kind"] != "donor"]
        n = len({r["project"] for r in active})
        if not active:
            sentences.append(
                t(
                    f"{g} 在逐项核对的研究中未匹配到可用比较。",
                    f"No verified comparison matched {g} in this subset.",
                )
            )
            continue

        def count(rows, singular, plural=None):
            return (
                str(len(rows)) + " " + (singular if len(rows) == 1 else (plural or singular + "s"))
            )

        projects = {r["project"] for r in active}
        studies = count(projects, "study", "studies")
        lines = []
        if donors:
            lines.append(t(f"{len(donors)} 个供者模型", count(donors, "donor model")))
        if matrix:
            lines.append(t(f"{len(matrix)} 组矩阵比较", count(matrix, "matrix comparison")))
        text = t(
            f"{g} 在 {n} 项已核对研究中有 " + "、".join(lines) + "。",
            f"{g} is covered by " + " and ".join(lines) + f" across {studies}.",
        )
        if not donors:
            ids = ", ".join(sorted(projects))
            text += t(
                f"{ids} 可查各组表达值，暂无供者模型判定差异。",
                f" {ids} provides group measurements. No donor model establishes a difference here."
                if n == 1
                else f" {ids} provide group measurements. No donor model establishes a difference here.",
            )
        if len(donors) == 1:
            r = donors[0]
            if r["q"] is not None and r["effect"] is not None:
                significance = t("通过", "met") if r["q"] < 0.05 else t("未通过", "did not meet")
                label = (
                    r["project"]
                    if len(r["project"]) < 30
                    else t("单细胞供者模型", "The donor model")
                )
                estimate = (
                    f"log₂FC {r['effect']:+.3g}"
                    + (f", P = {r['p']:.3g}" if r.get("p") is not None else "")
                    + f", BH q = {r['q']:.3g}"
                )
                text += t(
                    f" {label}（{r['n1']} 对 {r['n2']} 位供者）{estimate}，{significance} BH q < 0.05 阈值。",
                    f" {label} ({r['n1']} vs {r['n2']} donors) gave {estimate} and {significance} the BH q < 0.05 threshold.",
                )
        if len(donors) > 1:
            tested = [r for r in donors if r["q"] is not None]
            count = sum(r["q"] < 0.05 for r in tested)
            text += t(
                f"供者模型中 {count}/{len(tested)} 个达到 BH q < 0.05。",
                f" {count} of {len(tested)} models with q values met BH q < 0.05.",
            )
        sentences.append(text)
        for r in donors + matrix:
            kind = {
                "donor": t("供者模型", "Donor model"),
                "bulk": "Bulk RNA",
                "array": "Microarray",
            }[r["kind"]]
            size = f"{r['n1']} vs {r['n2']} {r['unit']}"
            msg = " · ".join([g, r["tissue"], r["case"] + " vs " + r["ref"], size])
            if r["status"] == "tested" and r["effect"] is not None:
                msg += f" · log₂FC {r['effect']:+.3g}"
                if r["p"] is not None:
                    msg += f" · P = {r['p']:.3g}"
                if r["q"] is not None:
                    msg += f" · BH q = {r['q']:.3g}"
            records.append(
                dict(
                    title=r["project"],
                    url=r["url"],
                    kind=kind,
                    finding=msg,
                    stats=dict(r, gene=g, diagnosis=dx),
                )
            )
    text = head + " · " + " ".join(sentences)
    if any(r["stats"]["status"] == "measured" for r in records) and any(
        r["stats"]["status"] == "tested" for r in records
    ):
        text += t("矩阵记录表示可查询表达值。", " Matrix entries indicate expression coverage.")
    d = mol.answer(
        a,
        q,
        h,
        s,
        "rna_studies",
        297,
        False,
        emit,
        text,
        records,
        extra=dict(rna297=dict(control=s["control"], site=site, disease=dx)),
    )
    if online:
        from research68 import search

        terms = s["genes"] + [a.dx[dx]["label"], site, "transcriptomics"]
        if s["control"] == "OA":
            terms.append("osteoarthritis")
        d["literature"] = search(" ".join(terms), 5)
        for i, row in enumerate(d["literature"]["items"], 1):
            row["id"] = "W" + str(i)
    return d


def install(a):
    if getattr(a, "_rna297", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and history
            and isinstance(question, str)
            and mol.PROT(question)
            and len(question) <= 320
            and (pair := carry_pair(a, question, history))
        ):
            target = mol.choose(a, question, history)
            if (
                target
                and not target.get("unknown")
                and target["sites"] == ["Skin"]
                and target["origin"]
                and not target["accessions"]
            ):
                target["genes"] = pair
                out = mol.dispatch(a, question, history, target, online, emit)
                if out:
                    return out
        if chart is None and (s := route(a, question, history or ())):
            out = dispatch(a, question, history or (), s, online, emit)
            if out:
                return out
        return old(question, online, emit, history, chart)

    a.run = run
    a._rna297 = True


def build(out):
    source = (D.parents[1] / "HiMOHub_step295/public/agent65.js").read_text()
    anchor = "     bindOverview90(root,data,zh)"
    assert source.count(anchor) == 1
    script = """     if(data.version==='HiMOAgent 297' && data.rna297 && data.records?.length &&
       data.records.every(r=>r.stats?.key && r.stats.project && r.stats.gene && r.url?.startsWith('/'))){
       const save=document.createElement('button')
       save.type='button';save.className='btn';save.dataset.rna297=''
       save.textContent=tr('RNA comparisons TSV','RNA 比较 TSV')
       save.onclick=()=>{
         const keys=[...new Set(data.records.flatMap(r=>Object.keys(r.stats)))].sort()
         const rows=data.records.map(r=>({...Object.fromEntries(keys.map(k=>[k,r.stats[k]??''])),comparison_url:new URL(r.url,location.origin).href}))
         saveRows('HiMOHub_RNA_'+data.rna297.disease+'_'+data.rna297.control,rows)
       }
       details.querySelector('.extra68').prepend(save)
     }
"""
    (out / "agent65.js").write_text(source.replace(anchor, script + anchor))
    matrix = (D.parents[1] / "HiMOHub_step289/public/matrix44.js").read_text()
    point = "rows:z.rows,lookup:active74,context:"
    assert matrix.count(point) == 1
    (out / "matrix44.js").write_text(
        matrix.replace(point, "rows:z.rows,lookup:active74,query:sampled?'':initial,context:")
    )
