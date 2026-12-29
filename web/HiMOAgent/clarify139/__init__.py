"""Offline, opt-in extension. Join by exact disease, organ and symbol before any screening."""

import re
import cross126 as primary
import panel132
from guard89 import guard89

reg = primary.reg
NAMES = {r["gene"] for r in panel132.query()}
GENE = reg(r"(?<![a-z0-9])(?:" + "|".join(map(re.escape, sorted(NAMES))) + r")(?![a-z0-9])")
EXT = reg(
    r"扩展(?:证据|分析|面板|基因面板|版|筛查)|\b(?:extended|expanded|exploratory) (?:gene )?(?:panel|analysis|screen|evidence)\b"
)
ASK = reg(
    r"哪些基因|什么基因|基因列表|多少(?:个)?基因|哪几个基因|哪些(?:蛋白|靶点)|\b(?:(?:which|what|how many|list|show|all)(?: of the| the)? (?:target )?genes|genes with|gene list)\b"
)
WORDS = reg(
    r"\b(?:genes?|significant|significance|showing|pass|meet|criteria|screens?|include[ds]?|list|any|only|see|view|get|give|me|from|these|they|were|cohort|study|participants?|how many|extended|panel|findings?|corresponding|sources?|matching|matched|detect(?:ed)?|contain|covered|assays?)\b|显著性|显著|通过|筛选|达标|统计学意义|基因|来自|是不是|两种|一共|分别|列出|展示|筛选|筛出|两项|范围|匹配|扩展|包含|其中|这些|数量|还有|样本|只|仅|查|下|个|种|可|份|都|我|帮|给|找|让|了|是|和|有|[：,！、&]"
)


# A whitelist leaves unrecognised genes, anatomy, intervention, clinical requests and negatives to the original handler.
def norm(q):
    if not isinstance(q, str) or len(q) > 270:
        return ""
    q = re.sub(r"(?<=[一-鿿])(?=[A-Za-z0-9])|(?<=[A-Za-z0-9])(?=[一-鿿])", " ", q.strip())
    return re.sub(r"(?i)(S100A8)\s*/\s*(?:A)?9(?![A-Za-z0-9])", r"\1 / S100A9", q)


# Explicit pairs only. Do not reinterpret an arbitrary cross-organ question as skin and colon.
SKIN = r"(?:银屑病\s*皮肤|(?:psoriatic|psoriasis|pso)\s+skin)"
GUT = r"(?:(?:溃疡性结肠炎|UC)\s*结肠|(?:ulcerative colitis|uc)\s+colon)"
ORDER = r"(?:\s*(?:and|和|与|及|、|&)\s*)"


def pair(a, b):
    return "(?:" + a + ORDER + b + "|" + b + ORDER + a + ")"


TWO = reg(
    pair(SKIN, GUT)
    + "|"
    + pair(r"(?:皮肤|\bskin\b)", r"(?:结肠|\bcolon\b)")
    + "|"
    + pair(r"(?:银屑病|\b(?:psoriasis|pso)\b)", r"(?:溃疡性结肠炎|\b(?:ulcerative colitis|uc)\b)")
)
COMMON = reg(
    r"在两地|两地|两个(?:器官|组织|部位|病种|疾病)|这两种疾病|两种疾病|\bboth (?:organs|diseases|tissues|sites)\b"
)


def intersection(q):
    pair = TWO.search(q)
    if not pair and not COMMON.search(q):
        return None
    if pair and not re.search(
        r"都|均|共同|同时|交集|共有|\b(?:shared|common|overlap)\b|\bboth\s+" + re.escape(pair[0]),
        q,
        re.I,
    ):
        return None
    if not (primary.SPATIAL.search(q) and primary.PROTEIN.search(q)) or primary.DIRECT.search(q):
        return None
    if not (ASK.search(q) or GENE.search(q) or EXT.search(q)):
        return None
    if (
        GENE.search(q)
        and not EXT.search(q)
        and all(x.upper() in ("S100A8", "S100A9") for x in GENE.findall(q))
    ):
        return None
    text = (TWO if pair else COMMON).sub(" ", q, count=1)
    if re.search(
        r"不|未|没有|单独|仅|只|only|升高|上调|higher|同一|same|定位|分布|locali[sz]|distribution|paired",
        text,
        re.I,
    ):
        return None
    for rx in (
        GENE,
        EXT,
        ASK,
        primary.SPATIAL,
        primary.PROTEIN,
        reg(r"共同|共有|均|交集|\b(?:shared|common)\b"),
        WORDS,
        primary.FILL,
    ):
        text = rx.sub(" ", text)
    if text.strip():
        return None
    return dict(
        dx=[],
        genes=list(dict.fromkeys(x.upper() for x in GENE.findall(q))),
        paired=False,
        overlap=True,
    )


def parse(q):
    q = norm(q)
    if shared := intersection(q):
        return shared
    if (
        not q
        or primary.DIRECT.search(q)
        or re.search(
            r"不显著|未显著|不通过|未通过|不达标|非显著|无统计|单独显著|仅.*显著|只.*显著|only.*significant|[<>≤≥=]",
            q,
            re.I,
        )
        or re.search(
            r"空间\s*蛋白|定位|locali[sz]|上调|升高|higher|increase|fold|ratio|变化|分布|distribution|同一组织|same tissue|相同组织|共同|shared|both diseases|both organs|两个病种|都有哪些疾病",
            q,
            re.I,
        )
    ):
        return
    genes = list(dict.fromkeys(g.upper() for g in GENE.findall(q)))
    extended = bool(EXT.search(q))
    if not (primary.SPATIAL.search(q) and primary.PROTEIN.search(q)):
        return
    if not extended and (
        not genes and not ASK.search(q) or genes and all(g in ("S100A8", "S100A9") for g in genes)
    ):
        return
    disease = {k for k, rx in primary.DX.items() if rx.search(q)}
    text = q
    for rx in primary.DX.values():
        text = rx.sub(" ", text)
    site = {k for k, rx in primary.SITES.items() if rx.search(text)}
    if site and disease and site != disease:
        return
    if len(site) > 1 and disease:
        return
    if re.search(r"mucosa|黏膜|粘膜", text, re.I):
        return
    for rx in (
        GENE,
        EXT,
        ASK,
        primary.SAME,
        primary.SPATIAL,
        primary.PROTEIN,
        *primary.SITES.values(),
        WORDS,
        primary.FILL,
    ):
        text = rx.sub(" ", text)
    if text.strip():
        return
    return dict(genes=genes, dx=sorted(disease or site), paired=bool(primary.SAME.search(q)))


def edit(q):
    q = norm(q)
    if not q or len(q) > 85:
        return
    short = q.strip(" ?？。!呢吗.！")
    short = TWO.sub("两地", short, count=1)
    if re.fullmatch(
        r"(?:在)?两地(?:都|均)(?:显著|有记录|有证据|有|通过)(?:的)?(?:基因)?(?:有哪些|是什么|是哪几个)|which genes (?:are )?(?:significant|present|measured) in (?:both )?两地|what about (?:both )?两地",
        short,
        re.I,
    ):
        return dict(overlap=True, dx=[], paired=False)
    if re.fullmatch(
        r"(?:有|那|请问|看|只看|查看)?(?:哪些|哪些基因|哪几个|什么基因)?(?:在)?(?:两地|两个部位|两个病种|两个组织|两种疾病|两个器官)(?:都有|共有|均有|都显著|都通过|均显著|共同|一致通过)(?:的|的基因|证据|记录)?|(?:有哪些|哪些是|有哪些是|哪些|哪些基因是|有何|查看|只看)?(?:共同基因|共同的|交集|共有基因)|(?:what about |which genes (?:are |occur )?|which (?:ones )?(?:are )?)?(?:shared |present )?(?:in )?both (?:tissues|organs|diseases|sites)|shared genes|which (?:ones|genes) are shared|both 两地|which (?:ones|genes) (?:are )?(?:shared )?in (?:both )?两地",
        short,
        re.I,
    ):
        return dict(overlap=True, dx=[], paired=False)
    x = re.sub(r"\s+", " ", q.strip(" ?？。!呢吗.！"))
    if re.fullmatch(
        r"Which (?:studies|cohorts|sources|datasets)(?: were used| are these| support this)?|(?:show |what are )?(?:the )?(?:studies|sources|accessions|study ids)|(?:数据|证据|结果)?(?:来源|出处)(?:是什么|有哪些|在哪|是哪里)?|(?:来自|用的|用了|是|有)?(?:哪两|哪些|哪几)(?:个|项)?(?:研究|项目|队列|数据集)|研究编号",
        x,
        re.I,
    ):
        return dict(clarify="source", paired=False)
    if re.fullmatch(
        r"(?:(?:报告中|这里|表中|上面)的?)?\s*(?:\d{1,3}\s*(?:和|与|/|、)\s*\d{1,3}\s*(?:分别)?(?:是什么意思|是什么|代表什么|指什么|怎么解释)|(?:多少人|各有多少人|样本量|实测人数|供者数|实测多少人|各有几人|样本数)(?:是多少|分别是多少)?)|(?:what (?:do|does|are) (?:the )?\d{1,3}\s*(?:and|/)\s*\d{1,3}(?: mean| represent)?|how many (?:people|patients|participants|samples|donors)(?: were measured| were quantified)?|sample sizes?|cohort sizes?|protein coverage)",
        x,
        re.I,
    ):
        return dict(clarify="counts", paired=False)
    if re.fullmatch(
        r"(?:did |do |are |were )?both (?:tissues|organs|sites) (?:pass(?: both screens)?|significant)|which genes (?:passed|pass) in both tissues|两个组织都通过了|两边都显著|两个部位都通过了",
        x,
        re.I,
    ):
        return dict(overlap=True, dx=[], paired=False)
    if primary.SAME.search(q):
        if re.fullmatch(
            r"(?:是|这|这些|两者|两项研究|两种检测|都|来自|用的|吗|呢|同一个|[？?。! ]|\b(?:are|were|they|these|the|from|both|do|use|in|it)\b)*",
            primary.SAME.sub(" ", q),
            re.I,
        ):
            return dict(paired=True)
        return
    x = re.sub(
        r"^(?:(?:只看|仅看|仅限|只有|只要|换成|那|在|看|查看|限定|再看|只|换到|仅|和|只要|显示)|(?:how about|what about|only in|only|just|show|in|the|and|for)\b)\s*",
        "",
        q,
        flags=re.I,
    )
    x = x.strip(" ?？。!呢吗.！")
    if re.fullmatch(r"所有基因|全部基因|all genes|which genes|哪些基因", x, re.I):
        return dict(genes=[], paired=False)
    if re.fullmatch(
        r"全部疾病|两个病种|所有病种|所有疾病|both diseases|all diseases|both tissues", x, re.I
    ):
        return dict(dx=[], paired=False)
    genes = list(dict.fromkeys(g.upper() for g in GENE.findall(x)))
    dx = []
    for key in primary.DX:
        for rx in [primary.DX[key], primary.SITES[key]]:
            if rx.search(x):
                if key not in dx:
                    dx.append(key)
                x = rx.sub(" ", x)
    if (
        not genes
        and not dx
        or len(dx) > 1
        and len(re.findall(r"\b(?:skin|colon|colonic)\b|皮肤|结肠", q, re.I))
    ):
        return
    if not re.fullmatch(
        r"(?:[\s、,，和与+/的中]|里面|只看|\b(?:and|in|the|only|just|for)\b)*",
        GENE.sub(" ", x),
        re.I,
    ):
        return
    op = dict(paired=False)
    if dx:
        op.update(dx=dx)
    if genes:
        op.update(genes=genes)
    return op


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
            for op in reversed(changes):
                if "dx" in op or "genes" in op:
                    base.pop("overlap", None)
                base.pop("clarify", None)
                base.update(op)
            return base, i + 1
        if turn.get("reset") or not (op := edit(text)):
            break
        changes.append(op)
    return None, None


def answer(q, h, scope, origin):
    d = guard89.prompt(q, h, "entity")
    zh = d["scope"]["zh"]
    if (
        origin
        and not re.search("[一-鿿]", q)
        and edit(q)
        and not re.search(
            r"\b(?:which|did|studies|sources|sample|sizes|what|how|only|same|please|show|just|the|about|diseases|genes)\b",
            q,
            re.I,
        )
    ):
        zh = bool(re.search("[一-鿿]", h[origin - 1].get("question", "")))
    t = lambda en, cn: cn if zh else en
    genes, dx = scope["genes"], scope["dx"]
    rows = [
        r
        for r in panel132.query()
        if (not genes or r["gene"] in genes) and (not dx or r["dx"] in dx)
    ]
    overlap = scope.get("overlap", False)
    if overlap:
        names = sorted(
            set.intersection(
                *[{r["gene"] for r in rows if r["dx"] == key} for key in ("UC", "PsO")]
            )
        )
        rows = [r for r in rows if r["gene"] in names]
    d["version"] = "HiMOAgent 132"
    d["scope"].update(genes=genes, diseases=dx, spatial=True, zh=zh)
    d["memory"].update(
        topic=" · ".join(["Extended panel"] + genes + dx),
        intent="extended_panel",
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    d["panel132"] = dict(overlap=overlap, rows=rows, dx=dx, genes=genes)
    records = []
    phrases = []
    for key in ("PsO", "UC"):
        group = [r for r in rows if r["dx"] == key]
        if not group:
            continue
        label = (
            t("psoriatic skin", "银屑病皮肤") if key == "PsO" else t("UC colon", "溃疡性结肠炎结肠")
        )
        names = ", ".join(r["gene"] for r in group)
        n = len(group)
        phrases.append(f"{label} " + (names if genes and n <= 4 else t(f"({n})", f"{n} 个")))
        s = group[0]["spatial"]
        p = group[0]["protein"]
        records.append(
            dict(
                id="R" + key,
                kind=t("Spatial RNA", "空间 RNA"),
                title=label + " · " + s["project"],
                url=s["source_url"],
                finding=t(
                    f"{s['n']} participants · BH across 67 gene–program tests",
                    f"{s['n']} 人 · 67 项基因与程序组合检验内 BH 校正",
                ),
            )
        )
        records.append(
            dict(
                id="P" + key,
                kind=t("Tissue protein", "组织蛋白"),
                title=label + " · " + p["study"],
                url=p["url"],
                finding=f"{p['case']} / {p['reference']} · {p['sheet']}",
            )
        )
    missing = [x for x in genes if not any(r["gene"] == x for r in rows)]
    if overlap and not rows:
        line = t(
            "No selected gene has both assays in both sites. Check individual sites for partial coverage.",
            "所选基因没有在两个部位都匹配到两类检测，可分部位查看已有记录。",
        )
    elif not rows:
        line = t(
            "No matched spatial RNA and tissue protein records for this selection in the extended panel.",
            "扩展面板中未找到符合当前条件的空间 RNA 与组织蛋白配套记录。",
        )
    elif scope.get("clarify"):
        parts = []
        for code in ("PsO", "UC"):
            group = [r for r in rows if r["dx"] == code]
            if not group:
                continue
            a = group[0]["spatial"]
            p = group[0]["protein"]
            label = t("UC colon", "UC 结肠") if code == "UC" else t("Psoriatic skin", "银屑病皮肤")
            if scope["clarify"] == "source":
                parts.append(
                    f"{label} · "
                    + t("spatial RNA ", "空间 RNA ")
                    + a["project"]
                    + t(", tissue protein ", "，组织蛋白 ")
                    + p["study"]
                    + t(".", "。")
                )
            else:
                size = p["n_case"] + p["n_ref"]
                n = sorted(
                    {
                        r["protein"]["n_quantified"]
                        for r in group
                        if r["protein"]["n_quantified"] is not None
                    }
                )
                if n:
                    measured = str(n[0]) if len(n) == 1 else f"{min(n)}–{max(n)}"
                    count = t(
                        f"Quantified in {measured} of {size} people per protein across both arms.",
                        f"合并两组后，每种蛋白实测 {measured}/{size} 人。",
                    )
                else:
                    count = t(
                        "Per-protein coverage was not reported. The study used imputation.",
                        "原研究使用了插补，未报告各蛋白实测人数。",
                    )
                parts.append(
                    t(
                        f"{label} · Spatial RNA used {a['n']} participants. The protein cohorts comprised {p['n_case']} and {p['n_ref']} people. ",
                        f"{label}的空间 RNA 研究纳入 {a['n']} 人。蛋白研究中病例 {p['n_case']} 人、健康对照 {p['n_ref']} 人。",
                    )
                    + count
                )
        line = ("" if zh else " ").join(parts) + t(
            " The assays used different cohorts.", "两类检测来自不同队列。"
        )
        if scope["clarify"] == "counts" and re.search(r"\d", q):
            numbers = list(map(int, re.findall(r"\d+", q)))
            if not any(
                [r["protein"]["n_quantified"], r["protein"]["n_case"] + r["protein"]["n_ref"]]
                == numbers
                for r in rows
            ):
                line = (
                    t(
                        "Those numbers do not match a measured and total count here. ",
                        "当前记录没有这组实测人数与总人数。",
                    )
                    + line
                )
    elif scope["paired"]:
        line = t(
            "The assays come from separate studies matched by disease and organ. Donors cannot be paired across assays.",
            "两类检测来自不同研究，按疾病和器官匹配，无法逐人配对。",
        )
    elif overlap:
        names = sorted({r["gene"] for r in rows})
        joined = ", ".join(names)
        line = t(
            f"Both psoriatic skin and UC colon have spatial RNA and tissue protein records for {joined}.",
            f"银屑病皮肤和 UC 结肠均有 {joined} 的空间 RNA 和组织蛋白记录。",
        )
        hits = {
            dx: {
                r["gene"]
                for r in rows
                if r["dx"] == dx and r["protein"]["passed"] and r["spatial"]["q"] < 0.05
            }
            for dx in ("UC", "PsO")
        }
        matched = sorted(hits["UC"] & hits["PsO"])
        if not matched:
            line += t(
                " None passed both the tissue protein screen and spatial BH q < 0.05 at both sites.",
                "没有基因在两地均通过组织蛋白筛选和空间 BH q < 0.05。",
            )
        else:
            line += (
                t(" Passed both screens at both sites: ", "两地均通过两项筛选的基因包括 ")
                + ", ".join(matched)
                + t(".", "。")
            )
        if missing:
            line += (
                t(" No two-site match for ", "缺少双部位匹配的基因包括 ")
                + ", ".join(missing)
                + t(".", "。")
            )
        for code in ("UC", "PsO"):
            if hits[code]:
                label = (
                    t("UC colon", "UC 结肠") if code == "UC" else t("psoriatic skin", "银屑病皮肤")
                )
                group = ", ".join(sorted(hits[code]))
                line += t(
                    f" In {label}, {group} passed both.", f"{label}中 {group} 同时通过两项筛选。"
                )
        line += t(" The assays used different cohorts.", "两项检测来自不同队列。")
    elif len(genes) == 1:
        detail = []
        for r in rows:
            p = r["protein"]
            s = r["spatial"]
            label = (
                t("Psoriatic skin", "银屑病皮肤") if r["dx"] == "PsO" else t("UC colon", "UC 结肠")
            )
            protein = t("passed", "通过") if p["passed"] else t("failed", "未通过")
            spatial = t("passed", "通过") if s["q"] < 0.05 else t("failed", "未通过")
            detail.append(
                t(
                    f"{label} · tissue protein {p['fc']:.3g}× healthy controls ({protein} protein screen), spatial RNA OR {s['odds_ratio']:.4g}, BH q = {s['q']:.3g} ({spatial} q < 0.05).",
                    f"{label}的组织蛋白为健康对照的 {p['fc']:.3g} 倍，{protein}蛋白筛选。空间 RNA 的 OR 为 {s['odds_ratio']:.4g}，BH q = {s['q']:.3g}，{spatial} q < 0.05 阈值。",
                )
            )
        line = genes[0] + t(" · Extended panel. ", " 扩展面板。") + ("" if zh else " ").join(detail)
        if any(r["overlaps_main126"] for r in rows):
            line += t(
                " The extended and main analyses use the same data with different comparator genes.",
                "扩展分析与主分析共用数据，参照基因不同。",
            )
    else:
        count = len({r["gene"] for r in rows})
        summary = ("，" if zh else ", ").join(phrases)
        line = t(
            f"The extended panel matches spatial RNA and tissue protein for {count} genes across separate studies in {summary}.",
            f"扩展面板有 {count} 个基因在不同研究中同时有空间 RNA 和组织蛋白记录，其中{summary}。",
        )
        if missing:
            line += t(
                " No match for " + ", ".join(missing) + ".",
                "其中 " + ", ".join(missing) + " 在此范围无匹配。",
            )
        passed = [r for r in rows if r["protein"]["passed"] and r["spatial"]["q"] < 0.05]
        if passed:
            groups = []
            for key in dict.fromkeys(r["dx"] for r in passed):
                label = (
                    t("UC colon", "UC 结肠") if key == "UC" else t("psoriatic skin", "银屑病皮肤")
                )
                names = t(" and ", " 和 ").join(r["gene"] for r in passed if r["dx"] == key)
                groups.append(t(f"{names} in {label}", f"{label}的 {names}"))
            names = t(" and ", "、").join(groups)
            line += t(
                f" Only {names} passed both the study-specific protein screen and the spatial RNA threshold of BH q < 0.05.",
                f"仅 {names} 同时通过该研究的蛋白筛选和空间 RNA 的 BH q < 0.05 阈值。",
            )
        else:
            line += t(
                " No match passed both the protein screen and spatial RNA BH q < 0.05.",
                "没有基因同时通过蛋白筛选和空间 RNA 的 BH q < 0.05 阈值。",
            )
    if (
        rows
        and not scope["paired"]
        and re.search(r"显著|统计学意义|通过|达标|significan|criteria|screen", q, re.I)
    ):
        methods = []
        if any(r["dx"] == "PsO" for r in rows):
            methods.append(
                t(
                    "Skin uses S2, reported T < 0.05 and a ≥1.5-fold change in either direction",
                    "皮肤要求入选 S2、报告 T < 0.05 且 FC ≥ 1.5 或 ≤ 1/1.5",
                )
            )
        if any(r["dx"] == "UC" for r in rows):
            methods.append(
                t(
                    "UC uses the authors’ Significant UC_K flag",
                    "UC 沿用作者的 Significant UC_K 标记",
                )
            )
        line += t(
            " "
            + ". ".join(methods)
            + ". Spatial BH covers 67 tests per study. All matches are shown.",
            "。".join(methods) + "。空间 BH 校正在各研究内覆盖 67 项检验。下方保留全部匹配记录。",
        )
    d["records"] = records
    d["result"].update(
        mode="records" if rows else "no_match",
        answer=line,
        ids=[r["id"] for r in records],
        evidence=[],
        next="",
    )
    return d


def install(agent):
    if getattr(agent, "_extended132", False):
        return
    run = agent.run

    def dispatch(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None and isinstance(question, str) and len(question) <= 270:
            scope, origin = request(question, history)
            if scope:
                return answer(question, history, scope, origin)
        return run(question, online, emit, history, chart)

    agent.run = dispatch
    agent._extended132 = True
