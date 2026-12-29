"""Keep modality, comparison and tissue attached to evidence across turns."""

from pathlib import Path
from functools import wraps
import re

D = Path(__file__).resolve().parent


def rx(pattern):
    return re.compile(pattern, re.I).search


PROT = rx(
    r"蛋白(?:质组)?|(?<![a-z0-9])(?:proteins?|proteom(?:es?|ics?|ic[s]?)|mass spectrometry)(?![a-z0-9])"
)
METH = rx(r"甲基化|\bmethylation\b")
RNA = rx(r"转录|(?<![a-z])(?:(?:m|sc|sn)?rna|transcript(?:s|omic[s]?)?)(?![a-z])")
PAIR = rx(
    r"(?:同一|相同|同批|重合|配对|配上|多少人.*(?:一起|同时)|都测了|样本对应|对应.*受试者|participant.level|within (?:the )?(?:same )?(?:participants?|donors?|patients?|people)|(?:paired|matched) (?:measurements?|people|participants?|patients?|samples?|donors?)|(?:both|also).*(?:measured|assayed)|(?:same|common|shared|matched|overlapping) (?:set of )?(?:people|individuals?|subjects?|participants?|patients?|donors?|cohort|samples?|biopsies)|matched (?:to|with) (?:the )?(?:rna|protein)|link(?:ed)? (?:across|within)|how many (?:participants?|patients?|people|donors?) (?:(?:also )?(?:had|have) (?:both|rna)|also))"
)
NOTPAIR = rx(
    r"不限配对|不用配对|不看配对|不要求配对|regardless of pairing|ignore pairing|not paired"
)
BYPASS = rx(
    r"蛋白激酶|蛋白酶|蛋白互作|细胞通信|蛋白编码|蛋白定位|空间|(?:spatial|locali[zs]ation|protein[- ]coding|protein[- ]protein|receptor|interaction|protease)\b|受体|配体|排除(?:所有)?蛋白|不要(?:看)?蛋白|(?:exclude|without|not) protein"
)
REL = rx(
    r"同一|那|这些|这个|这几|这项|该研究|该病|也|还是|换成|换到|只看|仍|还有|另一个|呢|^and |^in |^for |\b(?:same|this|these|those|also|both|here|switch|instead|alone|about|what if)\b"
)
OA = rx(r"骨关节炎|osteoarthritis")
GING = rx(r"牙龈炎|gingivitis")
REF = rx(r"作?为?对照|相比|对比|比较|vs\.?|controls?|compar(?:ed|ator)|reference|versus")
TISSUES = [
    ("Salivary gland", r"涎腺|唇腺|唾液腺|salivary gland|labial gland"),
    ("Saliva", r"唾液(?!腺)|口水|\bsaliva(?:ry)?\b"),
    ("Plasma", r"血浆|\bplasma\b(?! cells?)"),
    ("Serum", r"血清|\bserum\b"),
    ("PBMC", r"外周血单(?:个)?核|PBMCs?"),
    ("Blood", r"血液|外周血|\bblood\b"),
    ("Synovium", r"滑膜|synovi(?:um|al membrane|al tissue)"),
    ("Airway epithelium", r"(?:气道|支气管)上皮|(?:airway|bronchial) epitheli"),
    ("Gingiva", r"牙龈(?!炎)|gingiv(?:a|al)\b"),
    ("Ileum", r"回肠|ileal|ileum"),
    ("Rectum", r"直肠|rectal|rectum"),
    ("Skin", r"皮损|皮肤|\bskin\b"),
    ("Colon", r"(?<!溃疡性)结肠(?!炎)|\bcolon(?:ic)?\b"),
]
SITES = [(label, rx(pattern)) for label, pattern in TISSUES]
SITE_ZH = dict(
    zip(
        [x[0] for x in SITES],
        [
            "唾液腺",
            "唾液",
            "血浆",
            "血清",
            "外周血单个核细胞",
            "血液",
            "滑膜",
            "气道上皮",
            "牙龈",
            "回肠",
            "直肠",
            "皮肤",
            "结肠",
        ],
    )
)


def tissue(q, p):
    sites = [s for s, f in SITES if f(q)]
    if "Salivary gland" in sites and "Saliva" in sites:
        sites.remove("Saliva")
    if "PBMC" in sites and "Blood" in sites:
        sites.remove("Blood")
    return sites or list(p.tissues)


def state(a, q, h):
    """Only a contiguous local question history can supply an omitted target."""
    from research68 import resolve

    raw = a.route(q)
    p, info = resolve(a, q, h)
    if any(info.get(k) for k in ("missing_turn", "missing_disease", "unsupported_disease")):
        return
    if p["programs"] or getattr(raw, "unrecognized69", []):
        return
    sites = tissue(q, raw)
    src = raw["accessions"]
    context = not info.get("reset") or REL(q)
    if re.search(
        r"重新开始|新问题|另一个问题|忽略.*前|reset|new (?:topic|question)|ignore (?:previous|earlier)",
        q,
        re.I,
    ):
        context = False
    ref = (
        "Gingivitis"
        if GING(q) and REF(q) and re.search(r"against|as (?:a |the )?control|作对照", q, re.I)
        else "OA"
        if OA(q) and REF(q)
        else ""
    )
    explicit = list(raw["diseases"])
    if ref in explicit:
        explicit.remove(ref)
    dx = explicit or ([] if ref else list(p["diseases"]))
    genes = raw["genes"] or p["genes"]
    if ref and h and not explicit:
        context = True
    origin = None
    if h and context and not src:
        for i in range(len(h) - 1, max(-1, len(h) - 9), -1):
            prev = h[i]
            t = prev.get("question", "")
            if not isinstance(t, str) or not t or len(t) > 400:
                break
            u = a.route(t)
            if not origin:
                origin = i + 1
            if not sites:
                sites = tissue(t, u)
                if PROT(t) and len(sites) > 1:
                    for part in re.split(r"\band\b|和|与", t, flags=re.I):
                        if PROT(part) and len(v := tissue(part, a.route(part))) == 1:
                            sites = v
            if not genes:
                genes = u["genes"]
            if not dx:
                dx = [k for k in u["diseases"] if k != ref]
            if not ref and OA(t) and REF(t):
                ref = "OA"
            if not src and u["accessions"] and REL(q):
                src = u["accessions"]
            if prev.get("reset") or u["accessions"] or (sites and dx and genes and not REF(t)):
                break
    if ref and ref in dx:
        dx = [k for k in dx if k != ref]
    if len(sites) > 1 and PROT(q) and PAIR(q):
        # Use the specimen qualified as protein when both were explicitly given.
        for part in re.split(r"\band\b|和|与", q, flags=re.I):
            if PROT(part) and len(v := tissue(part, a.route(part))) == 1:
                sites = v
    return dict(
        genes=list(genes),
        diseases=dx,
        sites=sites,
        accessions=src,
        ref=ref,
        origin=origin,
        zh=p["zh"],
        raw=raw,
    )


def answer(
    a, q, h, s, mode, version, online, emit, txt, records, follow="", nextstep="", extra=None
):
    from guard89 import guard89

    d = guard89.prompt(q, h, "entity")
    origin = s["origin"]
    genes = s["genes"]
    diseases = s["diseases"]
    sites = s["sites"]
    d["scope"].update(
        genes=genes,
        diseases=diseases,
        accessions=s["accessions"],
        zh=s["zh"],
        methyl="methyl" in mode,
    )
    d["memory"].update(
        topic=" · ".join(genes + diseases + sites + [mode]),
        intent=mode,
        reset=not origin,
        from_turn=origin,
        source_turns=[origin] if origin else [],
    )
    d["version"] = "HiMOAgent " + str(version)
    facts = []
    for i, r in enumerate(records, 1):
        r.update(id="D" + str(i))
        facts.append(dict(id=r["id"], label=r["title"], url=r["url"], text=r["finding"]))
    d["trace"] = [dict(role=mode, status="ok" if facts else "limited", count=len(records))]
    d["records"] = records
    d["result"].update(
        mode="records" if facts else "no_match",
        answer=txt,
        ids=[x["id"] for x in facts],
        evidence=facts[:4],
        follow=follow,
        next=nextstep,
    )
    if extra:
        d.update(extra)
    if emit and facts:
        emit(
            dict(
                phase="database", preview=txt, records=records, scope=d["scope"], memory=d["memory"]
            )
        )
    if online:
        from research68 import search

        # Use only entity names selected from the local catalog.
        terms = [
            g for g in genes if re.fullmatch("[A-Z0-9-]{2,18}", g) and g in a.route(g)["genes"]
        ]
        terms.extend(a.dx[k]["label"] for k in diseases if k in a.dx)
        terms.extend(k for k in sites if k in SITE_ZH)
        if terms:
            terms.append("DNA methylation" if "methyl" in mode else "proteomics")
            d["literature"] = search(" ".join(terms), 5)
            for j, r in enumerate(d["literature"]["items"], 1):
                r["id"] = "W" + str(j)
        else:
            d["literature"]["status"] = "no_terms"
    return d


def pairing(q, h):
    if NOTPAIR(q):
        return False
    pair = PAIR(q)
    if (
        pair
        and pair.group(0) == "同一"
        and re.search("同一个?组织", q)
        and not PAIR(re.sub("同一个?组织", "", q))
    ):
        return False
    if pair and (
        "配对" in q
        or RNA(q)
        or re.search(
            r"人|患者|样本|供者|受试者|donor|individ|participant|patients?|people", q, re.I
        )
    ):
        return True
    return False


def paired_context(q, h):
    if not h:
        return False
    prev = h[-1].get("question", "")
    return (
        pairing(prev, h[:-1])
        and PROT(prev)
        and RNA(prev)
        and REL(q)
        and not NOTPAIR(q)
        and not (PROT(q) or RNA(q) or METH(q))
    )


def choose(a, q, h):
    if not isinstance(q, str) or len(q) > 380 or BYPASS(q) or METH(q):
        return
    for previous_turn in reversed(h[-8:]):
        t = previous_turn.get("question", "")
        if not t or BYPASS(t) or METH(t) or RNA(t) and not PROT(t):
            break
        if PROT(t):
            break
        if previous_turn.get("reset") or not REL(t) or len(t) > 78:
            break
    previous = ""
    if h and PROT(t) and not BYPASS(t) and not METH(t):
        previous = t
    pair = pairing(q, h)
    inherited = paired_context(q, h)
    if not (
        PROT(q)
        or inherited
        or (PROT(previous) and (pair or (not RNA(q) and len(q) < 78 and REL(q))))
    ):
        return
    if RNA(q) and not pair:
        return
    from research68 import blocked

    if blocked(q) or re.search(
        "怎么用药|如何用药|药物剂量|what (?:drug|medicine).*should i|研究设计|假说|机制|hypothes|design a|mechanism",
        q,
        re.I,
    ):
        return
    s = state(a, q, h)
    if not s:
        return
    # A new symbol that cannot be resolved must never silently re-use the old one.
    candidates = re.findall(r"(?<![A-Za-z0-9])[A-Z][A-Z0-9-]{2,20}(?![A-Za-z0-9])", q)
    allowed = (
        {
            "RNA",
            "DNA",
            "MRNA",
            "PBMC",
            "BIOPSY",
            "FDR",
            "ELISA",
            "AND",
            "THE",
            "PROTEIN",
            "PROTEINS",
            "LC-MS",
            "MS",
        }
        | set(s["raw"]["genes"])
        | set(s["raw"]["accessions"])
        | {v.upper() for v in s["raw"]["diseases"]}
    )
    if any(
        k not in allowed
        and any(c.isdigit() for c in k)
        and not k.startswith(("GSE", "GPL", "PXD", "PMC"))
        for k in candidates
    ):
        s.update(genes=[], unknown=True, paired=False)
        return s
    if not PROT(q) and not pair and not inherited:
        if (
            s["raw"]["populations"]
            or s["raw"]["accessions"]
            or not (s["raw"]["genes"] or s["raw"]["diseases"] or tissue(q, s["raw"]))
        ):
            return
    if not s["genes"] and not s["accessions"]:
        return
    if (pair or inherited) and not (RNA(q) or RNA(previous) or inherited):
        return
    if not s["diseases"] and not s["accessions"] and not s["sites"]:
        return
    s["paired"] = bool(pair or inherited)
    return s


def dispatch(a, q, h, s, online, emit):
    import proteins292

    zh = s["zh"]

    def t(c, e):
        return c if zh else e

    def finish(text, records=(), **kw):
        return answer(
            a,
            q,
            h,
            s,
            "rna_protein_pairing" if s["paired"] else "protein",
            292,
            online,
            emit,
            text,
            list(records),
            **kw,
        )

    genes = s["genes"]
    dx = s["diseases"]
    sites = s["sites"]
    ref = s["ref"]
    if s.get("unknown"):
        return finish(
            t(
                "未匹配到所问蛋白的基因符号。请核对人类基因符号。",
                "No protein matched the requested symbol. Check the human gene symbol.",
            )
        )
    if s["accessions"]:
        projects = [r for r in a.byid.values() if r["project"].split("/")[-1] in s["accessions"]]
        if len(projects) != 1 or projects[0]["assay"] != "Microarray":
            return
        r = projects[0]
        acc = r["project"].split("/")[-1]
        return finish(
            t(
                f"{acc} 在库中登记为表达芯片。该记录没有蛋白测量值，无法据此判断蛋白变化。",
                f"{acc} is an expression microarray record. It contains no protein measurements to assess protein changes.",
            ),
            [dict(title=acc, kind=r["assay"], finding=r["title"], url=r["url"])],
        )
    if len(dx) != 1 or len(sites) > 1 or len(genes) > 6:
        return
    code = dx[0]
    if code not in a.dx:
        return
    default = {"UC": "Colon", "PsO": "Skin"}.get(code)
    site = sites[0] if sites else default
    if site:
        s["sites"] = [site]
    name = a.dx[code]["disease" if zh else "label"]
    group = " · ".join(
        x for x in (name, (SITE_ZH.get(site, site) if zh else site), ", ".join(genes), ref) if x
    )
    if s["paired"]:
        records = []
        if site and site == default:
            import panel132

            hits = [r for r in panel132.query() if r["dx"] == code and r["gene"] in genes]
            if hits and not ref:
                r = hits[0]
                for x, label in [
                    ("protein", t("组织蛋白", "Tissue protein")),
                    ("spatial", t("空间 RNA", "Spatial RNA")),
                ]:
                    z = r[x]
                    records.append(
                        dict(
                            title=z["study" if x == "protein" else "project"],
                            kind=label,
                            url=z["url" if x == "protein" else "source_url"],
                            finding=label + " · " + ", ".join(v["gene"] for v in hits),
                        )
                    )
        msg = t(
            "没有可核实的跨组学供者对应表，无法确定同一批人中同时测过 RNA 和蛋白的人数。",
            "No donor crosswalk is available here, so the number with both RNA and protein measurements is unknown.",
        )
        if records:
            msg += t(
                "匹配到的空间 RNA 与组织蛋白来自不同研究。",
                " The matched spatial RNA and tissue protein records come from separate studies.",
            )
        return finish(group + " · " + msg, records)
    if not genes:
        return
    restricted = (
        ref
        or s["raw"]["populations"]
        or re.search(
            r"非皮损|非病变|未受累|未发炎|non.?lesional|uninvolved|unaffected|un(?:in)?flamed|治疗后|post.treatment|治疗前后|pre.?post|vs\.? (?:CD|Crohn|UC)\b|细胞内|肠段|蛋白定位",
            q,
            re.I,
        )
    )
    hits = (
        [] if restricted else [z for gene in genes if (z := proteins292.lookup(gene, code, site))]
    )
    if not hits:
        records = []
        msg = t(
            "当前组织蛋白原表索引没有符合这些条件的定量比值。",
            "No protein abundance ratio matches these filters in the indexed tissue protein tables.",
        )
        if ref == "Gingivitis":
            msg = t(
                "未核实以牙龈炎作对照的唾液蛋白比较。",
                "No salivary protein contrast with gingivitis as the comparator was verified here.",
            )
        if code == "Perio" and site == "Saliva":
            r = a.byid[1809]
            if r["project"] == "PRIDE/PXD043901":
                records.append(
                    dict(
                        title="PXD043901",
                        kind=t("研究目录", "Study catalogue"),
                        url=r["url"],
                        finding=r["title"],
                    )
                )
                msg += t(
                    "库中登记了唾液蛋白质组 PXD043901，项目标题不能确认具体靶标或对照。",
                    " PXD043901 is a salivary proteomics study. Its title does not establish target coverage or the comparator.",
                )
        return finish(group + " · " + msg, records)
    records = []
    for z in hits:
        n = z["n_quantified"]
        uc = z["dx"] == "UC"
        flag = z["passed"]
        detail = t(
            f"研究分组 {z['n_case']} 对 {z['n_ref']} 人",
            f"Cohort {z['n_case']} vs {z['n_ref']} participants",
        )
        if uc:
            detail += t(f"，合计 {n} 份样本定量", f", {n} samples quantified overall")
            rule = (
                t("原研究标记显著", "marked significant by the authors")
                if flag
                else t("原研究未标记显著", "not marked significant by the authors")
            )
        else:
            detail += t(
                "，原表采用插补，单蛋白实测人数未列出",
                ", imputation used, measured n per protein unavailable",
            )
            rule = (
                t("通过皮肤筛选", "met the skin screen")
                if flag
                else t("未通过皮肤筛选", "did not meet the skin screen")
            )
        line = " · ".join(
            [z["gene"], detail, rule, z["sheet"] + t(f" 第 {z['row']} 行", f" row {z['row']}")]
        )
        records.append(
            dict(
                title=z["study"],
                kind=t("组织蛋白", "Tissue protein"),
                url=z["url"],
                finding=line,
                stats=z,
            )
        )
    label = (
        t("未治疗的溃疡性结肠炎结肠黏膜", "Untreated UC colonic mucosa")
        if code == "UC"
        else t("银屑病皮损", "Psoriatic lesions")
    )
    text = (
        t(
            label + "相对健康对照的蛋白丰度比为 ",
            "Protein abundance in "
            + label[0].lower()
            + label[1:]
            + " relative to healthy controls was ",
        )
        + ", ".join(f"{z['gene']} {z['fc']:.4g}×" for z in hits)
        + t("。", ".")
    )
    skipped = [g for g in genes if not any(z["gene"] == g for z in hits)]
    if skipped:
        text += " " + ", ".join(skipped) + t(" 无匹配比值。", " had no matched ratio.")
    return finish(
        text,
        records,
        follow=t(
            "RNA 和蛋白是在同一批人里测的吗？", "Were RNA and protein measured in the same donors?"
        ),
    )


def install(a):
    if getattr(a, "_molecule292", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None and (s := choose(a, question, history or ())):
            out = dispatch(a, question, history or (), s, online, emit)
            if out:
                return out
        return old(question, online, emit, history, chart)

    a.run = run
    a._molecule292 = True


def build(out):
    source = (D.parents[1] / "agent_sensitivity/public/agent65.js").read_text()
    anchor = "     bindOverview90(root,data,zh)"
    assert source.count(anchor) == 1
    script = """     if(data.version==='HiMOAgent 292'&&data.records?.length&&data.records.every(r=>r.stats?.assay==='Tissue proteomics'&&Number.isFinite(r.stats.fc))){
       const save=document.createElement('button')
       save.type='button'; save.className='btn';save.dataset.proteins292=''
       save.textContent=tr('Protein ratios TSV','蛋白丰度比 TSV')
       save.onclick=()=>saveRows('HiMOHub_tissue_proteins',data.records.map(r=>({...r.stats,skin_S2_rows:(r.stats.skin_S2_rows||[]).join('|')})))
       details.querySelector('.extra68').prepend(save)
     }
"""
    (out / "agent65.js").write_text(source.replace(anchor, script + anchor))
