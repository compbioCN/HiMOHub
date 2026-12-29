"""Apply a follow-up filter to the last explicit molecular question.

Replay only structured entities extracted from user questions. Never parse
the prior assistant answer for measurements or accept a client-supplied ratio.
"""

import re
from functools import wraps
import molecule292 as prot, methyl293 as meth


def pattern(x):
    return re.compile(x, re.I)


RESET = pattern(
    "重新开始|新问题|清空|重置|忽略.*之前|reset|new topic|start (?:again|over)|forget previous"
)
EDIT = pattern(
    r"清空|改成|换成|更换|换到|仍看|(?:只|仅|再|接着)(?:保留|查|看|要)|排除|不要|合并|其他条件|其他不变|对照改|还是|同一|不变|其他不改|^那|\b(?:keep|retain|instead|rather than|change|switch|same|drop|exclude|restrict|only|not|now|back to|use|show that|and for|what about|how about|also in)\b"
)
REMOVE = pattern(
    r"(?:不要|排除|剔除|不看|不包括|\b(?:not|exclude|excluding|instead of|rather than|except)\s+)([^，。,.?？;；]{1,50})"
)
REFUSE = pattern(
    r"非(?:皮损|病变|活动期|炎症|发炎)|正常外观|未(?:受累|发炎|炎症)|无炎症|缓解期|未见炎症|邻近组织|病变旁|不发炎|安慰剂|(?:non|un)[ -]?(?:involved|lesional|affected|inflamed|inflammatory)|normally[ -]looking|uninvolved|remission|adjacent|placebo|non[ -]?(?:uc|pso)\b"
)
HEALTHY = pattern(r"\bhealthy\b|健康")
ROLE = pattern(
    r"对照(?:组)?(?:改|换|设|变|为)|(?:用|以).{1,16}作(?:为)?对照|against|as (?:the |a )?(?:reference|control)|vs\.?|versus|relative to|comparator|reference group|相对|相比"
)
LN = pattern("狼疮(?:性)?肾炎|肾炎|lupus nephritis|nephritis|(?<![A-Za-z])LN(?![A-Za-z])")
NO_LN = pattern(
    "排除.{0,5}肾炎|不(?:合并|含|伴).{0,5}肾炎|(?:excluding|exclude|without|no|not).{0,10}(?:nephritis|\\bLN\\b)"
)
JOINED = pattern("(?:合并|伴).{0,6}肾炎|(?:with|plus|including|\\+).{0,9}(?:nephritis|\\bLN\\b)")
SITE = pattern(
    "空间蛋白|蛋白.{0,3}空间定位|蛋白定位|spatially locali[sz]ed|protein locali[sz]ation|spatial protein"
)
MATCH = pattern(
    r"匹配.{0,7}(?:人|供者|患者)|同一批人|配对人数|配对样本|same donors?|same people|matched participants?"
)
DROP_ACC = pattern(
    r"(drop|remove|clear).{0,18}(?:accession|study filter)|取消.{0,9}(?:项目|研究|编号)"
)
ACC = pattern(r"(?<![a-z])GSE\d+\b")
LIMIT = pattern(
    r"药物|治疗反应|治疗前后|设计|剂量|干预|机制|假说|hypothes|mechanism|treatment response|drug|design|prescrib|how (?:can|should) (?:i|we)|program|程序|模块"
)


def _prior(h):
    chain = []
    for prev in reversed(h[-6:]):
        q = prev.get("question", "")
        if not q or len(q) > 350 or LIMIT.search(q):
            break
        chain.append(q)
        if RESET.search(q) or prev.get("reset") or (not EDIT.search(q) and not MATCH.search(q)):
            break
    return list(reversed(chain))


def _panel(a, q, h):
    """Narrow the existing joint panel without conflating protein location and RNA."""
    import extended132 as panel

    if not h:
        return
    follow = h[-1].get("question", "")
    if SITE.search(q) and len(h) > 1:
        follow = h[-2].get("question", "")
    if not re.search("空间|spatial", follow, re.I) or not prot.PROT(follow):
        return
    parsed = panel.parse(follow)
    if not parsed or len(parsed["dx"]) != 1:
        return
    raw = a.route(q)
    if raw["diseases"] or raw["accessions"] or raw["programs"]:
        return
    genes = raw["genes"]
    if len(genes) != 1 or genes[0] not in panel.NAMES:
        return
    if SITE.search(q):
        zh = raw["zh"]
        label = (
            "这些研究测量了组织蛋白丰度和空间 RNA，无法确定 " + genes[0] + " 蛋白的空间定位。"
            if zh
            else "These studies measured tissue protein and spatial RNA. The spatial distribution of "
            + genes[0]
            + " protein cannot be inferred."
        )
        s = dict(zh=zh, genes=genes, diseases=parsed["dx"], sites=[], accessions=[], origin=len(h))
        return prot.answer(a, q, h, s, "tissue_localization", 297, False, None, label, [])
    if not re.fullmatch(
        r"(?:keep |show |只看|仅保留|仅看|只保留)?"
        + re.escape(genes[0])
        + r"(?: only)?[.。 ]*(?:show both (?:measurements|assays)|两个都看|两种都看)?[.。?？ ]*",
        q.strip(),
        re.I,
    ):
        return
    parsed.update(genes=genes, paired=False)
    return panel.answer(q, h, parsed, len(h))


def resolve(a, q, h):
    from research68 import blocked

    if not isinstance(q, str) or len(q) > 350 or blocked(q) or LIMIT.search(q) or meth.PROM(q):
        return
    prior = [] if RESET.search(q) else _prior(h)
    explicit = bool(prot.PROT(q) or meth.METH(q))
    if not explicit and not (prior and EDIT.search(q)):
        return
    if prot.RNA(q) and not (MATCH.search(q) and prot.PROT(q)):
        return
    base = next((t for t in prior[::-1] if prot.PROT(t) or meth.METH(t)), "")
    if not explicit and not base:
        return
    methyl = bool(meth.METH(q) if explicit else meth.METH(base))
    if prot.BYPASS(q) or (not explicit and prot.BYPASS(base)):
        return
    # Keep established gene and donor routes for ordinary, unedited questions.
    changed = bool(
        REMOVE.search(q)
        or REFUSE.search(q)
        or MATCH.search(q)
        and prot.RNA(q)
        or prior
        and EDIT.search(q)
        and (not explicit or ROLE.search(q) or LN.search(q) or HEALTHY.search(q))
    )
    if not changed:
        return
    if methyl and prot.RNA(q):
        return
    if not methyl and not (
        REFUSE.search(q)
        or MATCH.search(q)
        or REMOVE.search(q)
        or ROLE.search(q)
        or re.search(r"ileum|colon|skin|皮损|结肠|回肠|皮肤|比较组|对照|reference|ratio", q, re.I)
    ):
        return
    # Limit inheritance to context with an explicit molecular assay.
    if not base and not explicit:
        return
    prev_dx = []
    prev_sites = []
    prev_genes = []
    acc = []
    control = ""
    for text in prior:
        u = a.route(text)
        if u["genes"]:
            prev_genes = u["genes"]
        clean = REMOVE.sub(" ", text)
        v = a.route(clean)
        if v["diseases"]:
            prev_dx = v["diseases"]
        prev_sites = (
            (meth.match_tissues(clean) if methyl else []) or prot.tissue(clean, v) or prev_sites
        )
        acc = ACC.findall(clean) or acc
        if REFUSE.search(text):
            control = "unmatched"
        elif HEALTHY.search(text):
            control = "healthy"
    clean = REMOVE.sub(" ", q)
    raw = a.route(clean)
    if raw["programs"] or raw["probes"]:
        return
    genes = raw["genes"] or prev_genes
    if len(genes) != 1:
        return
    if not raw["genes"] and re.search(r"(?<![a-zA-Z])(?!(?:GSE|GPL)\d)[A-Z]{2,7}\d{1,8}", q):
        return
    dx = raw["diseases"] or prev_dx
    if methyl and LN.search(q) and ("SLE" in prev_dx or "SLE" in dx):
        if NO_LN.search(q):
            dx = ["SLE"]
        elif JOINED.search(q):
            dx = ["SLE+LN"]
    if not methyl and ROLE.search(q) and prev_dx and dx and dx != prev_dx and not HEALTHY.search(q):
        if re.search("对照.{0,5}(?:改|换)|(?:change|switch).{0,10}(?:control|reference)", q, re.I):
            control = dx[-1]
            dx = prev_dx
    if len(dx) != 1:
        return
    if re.search("明确健康|健康人|健康对照|healthy", clean, re.I):
        control = "healthy"
    if REFUSE.search(clean):
        control = "unmatched"
    explicit_sites = (meth.match_tissues(clean) if methyl else []) or prot.tissue(clean, raw)
    sites = explicit_sites or prev_sites
    for exclude in REMOVE.findall(q):
        old = a.route(exclude)
        if any(g in old["genes"] for g in genes) or any(k in old["diseases"] for k in dx):
            return
        if not explicit_sites and any(k in prot.tissue(exclude, old) for k in sites):
            return
    if len(sites) != 1:
        return
    src = [] if DROP_ACC.search(q) else (ACC.findall(q) or acc)
    if src and not methyl:
        return
    if not methyl and sites[0] not in ("Colon", "Skin", "Ileum", "Rectum"):
        return
    if not methyl and dx[0] not in ("UC", "PsO", "AtD", "CD"):
        return
    s = dict(
        genes=genes,
        diseases=dx,
        sites=sites,
        accessions=src,
        ref=control if control != "healthy" else "",
        raw=raw,
        zh=raw["zh"],
        origin=len(h) if prior else None,
        paired=bool(MATCH.search(q) and prot.RNA(q)),
    )
    return s, methyl, control


def install(a):
    if getattr(a, "_switch297", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        h = history or ()
        if chart is None and isinstance(question, str) and len(question) < 350:
            if h and not online and (output := _panel(a, question, h)):
                return output
            if spec := resolve(a, question, h):
                s, methyl, control = spec
                if methyl:
                    # The matching step accepts the explicitly resolved tissue and accession.
                    query = "healthy" if control == "healthy" else ""
                    z = meth.chosen(s, query, ())
                    if z:
                        return meth.respond(a, question, h, s, z, online, emit)
                elif control and control != "healthy":
                    txt = (
                        "当前原表只提供相对健康对照的比值，没有所选对照的蛋白比较。"
                        if s["zh"]
                        else "The indexed ratio uses healthy controls. The requested protein comparison is unavailable."
                    )
                    text = " · ".join(
                        [s["diseases"][0], s["sites"][0], s["genes"][0]]
                        + ([control] if control != "unmatched" else [])
                        + [txt]
                    )
                    return prot.answer(
                        a, question, h, s, "protein_comparator", 297, online, emit, text, []
                    )
                elif out := prot.dispatch(a, question, h, s, online, emit):
                    return out
        return old(question, online, emit, history, chart)

    a.run = run
    a._switch297 = True
