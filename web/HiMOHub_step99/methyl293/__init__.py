"""Gene-region evidence in the original specimen, comparison and adjustment family."""

from functools import wraps, lru_cache
from pathlib import Path
from copy import deepcopy
import re
import molecule292 as m
import regions293 as reg
from regions293.scope import TARGETS, TISSUE_NAMES, BROAD, DISEASE_NAMES

D = Path(__file__).resolve().parent
METH = m.rx(r"甲基化|(?<![A-Za-z])(?:methylation|methylated|CpGs?|DMRs?)(?![A-Za-z])")
PROM = m.rx(r"启动子|\bpromoter|程序|program|histone|组蛋白|RNA 甲基化|RNA methylation")
SUBTYPE = m.rx(r"\bsle\s*(?:\+|with)\s*(?:ln|lupus nephritis)\b|系统性红斑狼疮伴狼疮性肾炎")
BLOCK = m.rx(
    r"排除|剔除|忽略|不(?:需要|包括|要|看)|\b(?:except|exclude|excluding|omit|not|without|ignore|instead of)\b|治疗前后|随访|严重程度|疗效|治疗应答|severity|follow.up|response|treatment|设计|机制|hypothes|mechanism|therapy"
)
expr = r"(?<![A-Za-z0-9]){}(?![A-Za-z0-9])"


def patterns():
    names = {k for d in TARGETS.values() for k in d} | set(BROAD)
    out = []
    for name in sorted(names):
        for alias in [name] + TISSUE_NAMES.get(name, "").split("|"):
            if len(alias) < 2:
                continue
            token = re.escape(alias).replace(r"\ ", r"[\s-]*")
            if re.search(r"[一-鿿]", alias):
                if alias == "结肠":
                    token = "结肠(?!炎)"
                if alias == "牙龈":
                    token = "牙龈(?!炎)"
                if alias == "唾液":
                    token = "唾液(?!腺)"
                if alias == "外周血":
                    token = "外周血(?!单核|单个核)"
            else:
                token = expr.format(token)
            out.append((name, re.compile(token, re.I)))
    return out


NAMES = patterns()


def match_tissues(q):
    matches = [(m.start(), m.end(), label) for label, p in NAMES for m in p.finditer(q)]
    matches.sort(key=lambda t: (t[0] - t[1], t[0]))
    kept = []
    for a, b, label in matches:
        if any(i <= a and b <= j for i, j, k in kept):
            continue
        kept.append((a, b, label))
    names = list(dict.fromkeys(k for _, _, k in kept))
    if "Blood" in names and any(k in names for k in ("PBMC", "Blood B cells")):
        names.remove("Blood")
    return names


@lru_cache(maxsize=192)
def _cached(g, dx, tissue):
    return reg.lookup(g, dx, tissue)


def chosen(s, q, h):
    if SUBTYPE(q):
        s["diseases"] = ["SLE+LN"]
    sites = match_tissues(q)
    if not sites and not m.tissue(q, s["raw"]) and s["origin"]:
        for turn in reversed(h[-8:]):
            t = turn.get("question", "")
            if sites := match_tissues(t):
                break
            if turn.get("reset"):
                break
    if sites:
        s["sites"] = sites
    if len(s["sites"]) != 1 or len(s["genes"]) != 1 or len(s["diseases"]) != 1:
        return
    gene, dx, site = s["genes"][0], s["diseases"][0], s["sites"][0]
    if dx not in TARGETS or s["ref"] not in ("", "OA"):
        return
    if (
        re.search(r"\b(?:CD4|CD8|CD3)\b", q, re.I)
        and gene in ("CD3", "CD4", "CD8")
        and "T cells" in site
    ):
        return
    if (
        not s["raw"]["genes"]
        and re.search(r"(?<![A-Za-z0-9])[A-Z]{2,8}[0-9]{1,6}(?![A-Za-z0-9])", q)
        and not re.search("CD[348]|GSE|GPL", q)
    ):
        return
    z = deepcopy(_cached(gene, dx, site))
    if not z["tissue"]:
        return
    gse = {k.upper() for k in re.findall(r"GSE[0-9]+", q, re.I)} or set(s["accessions"])
    gpl = {k.upper() for k in re.findall(r"GPL[0-9]+", q, re.I)}
    healthy = bool(re.search(r"健康|\bhealthy\b", q, re.I))
    oa = bool(
        s["ref"] == "OA" or re.search(r"\bOA\b|骨关节炎|osteoarthritis", q, re.I) and dx == "RA"
    )
    restrict = lambda ref: (
        (not healthy or re.fullmatch("health?y( control)?|healty control", ref, re.I))
        and (not oa or re.search("^OA |osteoarthritis", ref, re.I))
    )
    if gse or gpl or healthy or oa:
        for name in ("rows", "comparisons"):
            z[name] = [
                r
                for r in z[name]
                if (not gse or r["project"] in gse)
                and (not gpl or r["platform"] in gpl)
                and restrict(r["group2"])
            ]
        z.update(
            projects=len({r["project"] for r in z["comparisons"]}),
            contrasts=len(z["comparisons"]),
            tested=len(z["rows"]),
            hits=sum(r["q"] < 0.05 for r in z["rows"]),
            status="tested" if z["rows"] else "no_region" if z["comparisons"] else "no_scope",
        )
    return z


def respond(a, q, h, s, z, online, emit):
    zh = s["zh"]

    def t(c, e):
        return c if zh else e

    dx, site, g = z["disease"], z["tissue"], z["gene"]
    label = a.dx[dx]["disease" if zh else "label"] if dx in a.dx else dx
    sitezh = m.SITE_ZH.get(
        site,
        next((w for w in TISSUE_NAMES.get(site, "").split("|") if re.search("[一-鿿]", w)), site),
    )
    lead = " · ".join([label, t(sitezh, site), g])
    pair = m.pairing(q, h) and (m.RNA(q) or h and m.RNA(h[-1].get("question", "")))
    if pair:
        text = t(
            "没有可核实的 RNA 与甲基化供者对应表，无法确定同人配对数。",
            "The RNA and methylation records lack a verified donor crosswalk. The paired count is unknown.",
        )
        return m.answer(
            a, q, h, s, "rna_methyl_pairing", 293, online, emit, lead + " · " + text, []
        )
    rows = z["rows"]
    parts = z["comparisons"]
    k, n, p, u = z["hits"], z["tested"], z["projects"], z["contrasts"]
    records = []

    def source(x):
        units = (
            t(f"{x['n1']} 对样本", f"{x['n1']} pairs")
            if x["unit"] == "pairs"
            else t(f"{x['n1']} 与 {x['n2']} 份样本", f"{x['n1']} vs {x['n2']} specimens")
        )
        return " · ".join([x["tissue"], x["group1"] + " vs " + x["group2"], units])

    if not parts:
        text = t(
            "目前核实的区域比较中没有符合这些条件的记录。",
            "No verified region contrast matches these filters.",
        )
    elif not rows:
        text = t(
            f"有 {p} 个研究、{u} 项比较，受检的 1 kb 区域中没有标注 {g} 的记录。",
            f"No tested 1 kb region was annotated to {g} (studies {p}, contrasts {u}).",
        )
    else:
        en = (
            f"{k} of {n} region tests across {p} "
            + ("studies" if p != 1 else "study")
            + " met BH q < 0.05."
        )
        text = t(f"{p} 个研究中有 {n} 项 1 kb 区域检验，其中 {k} 项达到 BH q < 0.05。", en)
        if k:
            r = rows[0]
            direction = {"Higher": t("较高", "higher"), "Lower": t("较低", "lower")}[r["direction"]]
            text += t(
                f" {r['project']} 的 {r['tissue']} 中，{r['region']} 在 {r['group1']} 相对 {r['group2']} 甲基化{direction}（q = {r['q']:.4g}）。",
                f" In {r['project']} ({r['tissue']}), methylation at {r['region']} was {direction} in {r['group1']} than in {r['group2']} (q = {r['q']:.4g}).",
            )
        if len({x["scale"] for x in rows}) > 1:
            text += t("各研究保留原始量纲。", " Each study retains its original scale.")
        for r in rows:
            line = (
                source(r)
                + " · "
                + r["region"]
                + f" · {r['cpgs']} CpGs · "
                + t("中位差 ", "median difference ")
                + f"{r['effect']:.4g} ({r['scale']}) · P = {r['p']:.4g} · BH q = {r['q']:.4g}"
            )
            records.append(
                dict(title=r["project"], kind="1 kb · GRCh37", url=r["url"], finding=line, stats=r)
            )
    for x in parts:
        if not x["tested"]:
            records.append(
                dict(
                    title=x["project"] + " · " + x["platform"],
                    kind=t("区域检验", "Region tests"),
                    url=x["url"],
                    finding=source(x) + t(" · 未匹配区域", " · no annotated region"),
                    stats=x,
                )
            )
    if rows and re.search("CpG|位点|site", q, re.I):
        text += t("这里的 P 和 q 对应区域检验。", " P and q apply to entire regions.")
    follow = (
        t(
            "甲基化和 RNA 是在同一批人中测量的吗？",
            "Were methylation and RNA measured in the same participants?",
        )
        if parts
        else ""
    )
    return m.answer(
        a,
        q,
        h,
        s,
        "methyl_regions",
        293,
        online,
        emit,
        lead + " · " + text,
        records,
        follow=follow,
        extra=dict(regions293={k: v for k, v in z.items() if k not in ("comparisons", "rows")}),
    )


def install(a):
    if getattr(a, "_methyl293", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        h = history or ()
        q = question
        if (
            chart is None
            and isinstance(q, str)
            and 0 < len(q) <= 360
            and not (PROM(q) or BLOCK(q) or m.PROT(q))
        ):
            if METH(q) or h and METH(h[-1].get("question", "")) and m.REL(q) and not m.RNA(q):
                from research68 import blocked

                if not blocked(q) and (s := m.state(a, q, h)) and (z := chosen(s, q, h)):
                    return respond(a, q, h, s, z, online, emit)
        return old(question, online, emit, history, chart)

    a.run = run
    a._methyl293 = True


def build(out):
    source = (D.parents[1] / "HiMOHub_step292/public/agent65.js").read_text()
    anchor = "     bindOverview90(root,data,zh)"
    assert source.count(anchor) == 1
    script = """     if(data.version==='HiMOAgent 293' && data.regions293 && data.records?.length && data.records.every(r=>r.stats?.dataset)){
       const save=document.createElement('button')
       save.type='button'; save.className='btn';save.dataset.region293=''
       save.textContent=tr('Methylation regions TSV','甲基化区域 TSV')
       save.onclick=()=>{
         const z=data.regions293
         const rows=data.records.map(({stats:v})=>({
           symbol:z.gene,disease:z.disease,specimen_filter:z.tissue,assembly:'GRCh37',dataset:v.dataset,
           project:v.project,platform:v.platform,tissue:v.tissue,group1:v.group1,group2:v.group2,
           unit:v.unit,n1:v.n1,n2:v.n2,scale:v.scale,adjustment:v.adjustment,
           tested_in_contrast:v.regions,region:v.region||'',genes:v.genes?.join('|')||'',probes:v.probes?.join('|')||'',
           cpgs:v.cpgs,direction:v.direction,median_difference:v.effect,P:v.p,BH_q:v.q,
           annotated_region:v.region?'yes':'no',result_url:new URL(v.url,location.origin).href,study_url:v.source
         }))
         saveRows('HiMOHub_methylation_'+z.gene,rows)
       }
       details.querySelector('.extra68').prepend(save)
     }
"""
    (out / "agent65.js").write_text(source.replace(anchor, script + anchor))
