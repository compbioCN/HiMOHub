"""Same organ, independent assays. Keep abundance ratios separate from spatial RNA allocation."""

import re
from guard89 import guard89
import omics126


def reg(x):
    return re.compile(x, re.I)


GENE = reg(r"(?<![A-Za-z0-9])S100A[89](?![A-Za-z0-9])")
SPATIAL = reg(
    r"空间(?:转录组|转录本|转录|RNA|组学)?|\b(?:spatial(?:ly)?(?: +transcriptomics?| +rna| +expression| +transcripts?)?|cosmx)\b"
)
PROTEIN = reg(
    r"组织蛋白(?:质组|组)?|蛋白(?:质组学|质组|组学|组|质)?|\b(?:proteins?|proteomics?|proteome)\b"
)
DIRECT = reg(
    r"空间蛋白|蛋白(?:质)?(?:的)?(?:细胞|空间)?定位|蛋白(?:质)?(?:的)?空间分布|\bspatial (?:protein|proteom)|\bprotein (?:co-)?locali[zs]ation|\bwhere is .* protein\b"
)
SAME = reg(
    r"(?:同一批|同批)(?:患者|供者|队列|个体|样本|人)|同一(?:患者|个体|样本|人|批|队列|供者)|同一组人|相同(?:患者|个体|样本|人|批|队列|供者)|同批|匹配供者|\b(?:same|matched|paired) (?:donors?|specimens?|subjects?|patients?|cohorts?|people|samples?|individuals?)\b"
)
DX = {
    "PsO": reg(r"银屑病|\b(?:psoriasis|psoriatic|pso)\b"),
    "UC": reg(r"溃疡性结肠炎|溃结|\b(?:uc|ulcerative colitis)\b"),
}
SITES = {"PsO": reg(r"皮肤|\bskin\b"), "UC": reg(r"结肠|\bcolon(?:ic)?\b")}
FILL = reg(
    r"""\b(?:in|on|within|for|of|to|which|where|what|a|the|is|it|are|has|have|does|do|that|disease[s]?|conditions?|tissues?|organs?|evidence|results?|data|and|both|cohorts?|mucosa|at|or|any|show|higher|levels?|increase[ds]?|abundance|ratios?|support|confirmed|available|also|overlap|shared|same|joint|combine[ds]?|compare|by|with|how|across|analysis|expression|distribution|studies|please|rna|transcript[s]?|measured|measurements?|together|all|too|locali[sz]ation|can|you|find|provide|direct|cross-omic|multi-omic|fold|change[s]?)\b|转录本|转录组|哪些|哪种|什么|是否|炎症性|疾病|研究|共同|证据|结果|支持|同时|提供|直接|分析|定位|哪里|怎么|有没有|哪个|数据|多组学|跨组学|组学|同一|同队列|组织|器官|部位|黏膜|表达|一致|如何|升高|相关|验证|丰度|变化|上调|倍数|参照|相同|分布|检测|测量|请问|显示|比较|交集|一起|查看|总结|以及|还是|两者|可用|可以|\bRNA\b|[在和的是否有中与上也并看请都又还里能既了呢吗及或]|[?？。!,，/、:：；;\s（）()＋+.-]"""
)


def parse(q):
    if not isinstance(q, str) or len(q) > 270:
        return
    q = re.sub(r"(?i)(S100A8)\s*/\s*(?:A)?9(?![A-Za-z0-9])", r"\1 / S100A9", q)
    genes = list(dict.fromkeys(g.upper() for g in GENE.findall(q)))
    if not genes or not (DIRECT.search(q) or (SPATIAL.search(q) and PROTEIN.search(q))):
        return
    disease = {k for k, v in DX.items() if v.search(q)}
    # Do not infer a different organ when an explicit tissue is unsupported.
    if re.search(r"黏膜|粘膜|mucosa", q, re.I) and not re.search(
        r"结肠黏膜|结肠粘膜|colon(?:ic)? mucosa", q, re.I
    ):
        return {"error": "scope"}
    if re.search(
        r"(银屑病|psoria(?:sis|tic)|\bpso\b)\s*(的|中|in|of)?\s*(结肠|colon)|(?:溃疡性结肠炎|ulcerative colitis|\bUC\b)\s*(的|中|in|of)?\s*(皮肤|skin)",
        q,
        re.I,
    ):
        return {"error": "scope"}
    if re.search(
        r"skin (?:in|of|from) (?:UC|ulcerative colitis)|colon (?:in|of|from) (?:psoriasis|pso)|皮肤(?:中的|的)溃疡性结肠炎|结肠(?:中的|的)银屑病",
        q,
        re.I,
    ):
        return {"error": "scope"}
    text = q.replace("粘膜", "黏膜")
    for dx in DX.values():
        text = dx.sub(" ", text)
    site = {k for k, v in SITES.items() if v.search(text)}
    if site and disease and not site.issubset(disease):
        return {"error": "scope"}
    mode = (
        "location"
        if DIRECT.search(q)
        else (
            "paired"
            if SAME.search(q)
            else (
                "increase"
                if re.search(r"都升高|均升高|上调|higher|both increase|both elevated", q, re.I)
                else "joint"
            )
        )
    )
    for rx in [GENE, SAME, SPATIAL, PROTEIN, *SITES.values()]:
        text = rx.sub(" ", text)
    if FILL.sub("", text).strip():
        return {"error": "scope"}
    return dict(genes=genes, dx=sorted(site or disease), mode=mode)


def edit(q):
    if not isinstance(q, str) or len(q) > 80:
        return
    q = re.sub(
        r"^(?:what about |how about |only in |only |show |just |只看|仅看|只要|换成|那|在)",
        "",
        q.strip(),
        flags=re.I,
    ).strip(" ？?。!呢")
    if GENE.fullmatch(q):
        return dict(genes=[q.upper()])
    if re.fullmatch(r"两个基因|两个都看|both genes|S100A8\s*[和与+/]\s*(?:S100A)?9", q, re.I):
        return dict(genes=["S100A8", "S100A9"])
    if re.fullmatch(r"全部疾病|两个病种|所有病种|both diseases|all diseases", q, re.I):
        return dict(dx=[])
    for dx in DX:
        if DX[dx].fullmatch(q) or SITES[dx].fullmatch(q):
            return dict(dx=[dx])
    if re.fullmatch(
        r"(?:这些|两项研究|两者|它们)?(?:是|来自|属于)?(?:同一批|同一|同批|相同)(?:人|患者|供者|样本|个体|队列)(?:吗)?|(?:(?:are|were|do) (?:these|they|both) (?:from |use )?)?(?:the )?same (?:cohorts?|donors?|patients?|people|samples?|individuals?)",
        q,
        re.I,
    ):
        return dict(mode="paired")
    if re.fullmatch(r"蛋白定位|空间蛋白|protein localization|spatial protein", q, re.I):
        return dict(mode="location")
    if re.fullmatch(r"组织蛋白与空间转录组|tissue protein and spatial RNA", q, re.I):
        return dict(mode="joint")


def request(q, h):
    direct = parse(q)
    if direct:
        return direct, None
    if not h or not (change := edit(q)):
        return None, None
    changes = [change]
    for i in range(len(h) - 1, max(-1, len(h) - 101), -1):
        turn = h[i]
        text = turn.get("question", "")
        base = parse(text)
        if base:
            if "error" in base:
                return None, None
            for op in reversed(changes):
                base.update(op)
            return base, i + 1
        if turn.get("reset") or not (op := edit(text)):
            break
        changes.append(op)
    return None, None


def answer(q, h, scope, origin):
    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 126"
    zh = d["scope"]["zh"]
    t = lambda en, cn: cn if zh else en
    if scope.get("error"):
        d["result"]["answer"] = t(
            "No exact match in this comparison. It covers S100A8 and S100A9 in psoriatic skin and ulcerative colitis colon.",
            "未找到符合全部条件的比较。已核对的范围包括银屑病皮肤和溃疡性结肠炎结肠的 S100A8、S100A9。",
        )
        return d
    genes = scope["genes"]
    dx = scope["dx"]
    mode = scope["mode"]
    rows = [x for x in omics126.query() if x["gene"] in genes and (not dx or x["dx"] in dx)]
    d["scope"].update(genes=genes, diseases=dx, spatial=True)
    d["memory"].update(
        topic=" · ".join(genes + dx),
        intent="organ_matched",
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    records = []
    sentences = []
    for code in ("PsO", "UC"):
        group = [x for x in rows if x["dx"] == code]
        if not group:
            continue
        skin = code == "PsO"
        label = (
            t("Psoriatic skin", "银屑病皮肤")
            if skin
            else t("Ulcerative colitis colon", "溃疡性结肠炎结肠")
        )
        names = " / ".join(r["gene"] for r in group)
        folds = " / ".join(f"{r['protein']['fc']:.3g}×" for r in group)
        side = "PanCK" + t("-high", " 高") if skin else "CD45" + t("-high", " 高")
        for row in group:
            gene = row["gene"]
            p = row["protein"]
            s = row["spatial"]
            s["study_url"] += "&target=PanCK"
            s["url"] += "&project=" + s["project"]
            if not skin:
                s["sampling"] = "UC left colon at colectomy"
            index = len(records) // 2 + 1
            records.append(
                dict(
                    id="P" + str(index),
                    kind=t("Tissue protein", "组织蛋白"),
                    url=p["url"],
                    title=gene + " · " + p["study"],
                    finding=f"{label} · {p['case']} / {p['reference']} · {p['fc']:.3g}× · n = {p['n_case']} vs {p['n_ref']} · {p['sheet']} #{p['row']}",
                    protein=p,
                )
            )
            records.append(
                dict(
                    id="R" + str(index),
                    kind=t("Spatial RNA", "空间 RNA"),
                    url=s["url"],
                    title=gene + " · " + s["project"],
                    finding=f"{label} · PanCK-high CD45-low / CD45-high PanCK-low · OR {s['odds_ratio']:.3g} (95% CI {s['odds_ratio_lo']:.3g}–{s['odds_ratio_hi']:.3g}) · BH q = {s['q']:.3g} · n = {s['n']}",
                    spatial=s,
                )
            )
        if mode == "joint":
            sentences.append(
                t(
                    f"{label} had {folds} the tissue abundance of {names} in healthy controls. The relative transcript share was higher in the {side} compartment.",
                    f"{label}中 {names} 的组织蛋白丰度为健康对照的 {folds}，转录本相对份额在 {side} 表达区室更高。",
                )
            )
    if mode == "paired":
        line = t(
            "The measurements come from separate studies matched by disease and organ. They cannot be paired by donor.",
            "空间 RNA 与组织蛋白来自不同研究，只能按疾病和器官对照，无法逐人配对。",
        )
    elif mode == "location":
        line = t(
            "The spatial assay localizes RNA. PanCK and CD45 staining define the compartments. The tissue proteomes give abundance without cellular localization.",
            "空间实验定位的是转录本。PanCK 和 CD45 染色界定细胞区室，组织蛋白质组提供丰度，无法确定目标蛋白位于哪类细胞。",
        )
    else:
        line = ("" if zh else " ").join(sentences) + t(
            " The two assays used separate cohorts.", "两类检测来自独立队列。"
        )
    if mode == "increase":
        line += t(
            " The spatial test compares cellular compartments within tissue. It does not test RNA elevation versus healthy controls.",
            "空间检验比较组织内的两个细胞区室，不能据此判断 RNA 是否较健康对照升高。",
        )
    d["records"] = records
    d["cross126"] = dict(scope, rows=rows)
    d["result"].update(
        mode="records", answer=line, ids=[r["id"] for r in records], evidence=[], next=""
    )
    return d


def install(agent):
    if getattr(agent, "_cross126", False):
        return
    run = agent.run

    def dispatch(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None and isinstance(question, str) and len(question) <= 270:
            scope, origin = request(question, history)
            if scope:
                return answer(question, history, scope, origin)
        return run(question, online, emit, history, chart)

    agent.run = dispatch
    agent._cross126 = True
