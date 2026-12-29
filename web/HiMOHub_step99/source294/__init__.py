"""Study design and source group questions on the verified public biopsy matrices."""

from functools import lru_cache, wraps
from pathlib import Path
from urllib.parse import urlencode
import csv, re

D = Path(__file__).resolve().parent


def read(name):
    with (D.parent / "recheck278" / (name + ".tsv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


CAT = {r["study"]: r for r in read("studies")}
EXAMPLES = read("comparisons")
A, B = "GSE20881", "GSE66407"


def search(pattern):
    return re.compile(pattern, re.I).search


ACC = re.compile(r"(?<![a-z0-9])GSE\s*(\d{3,8})(?![a-z0-9])", re.I)
STOP = search(
    r"探针|映射|注释|转换|覆盖率|符号|差异基因|蛋白|甲基化|代谢组|染色质|空间|标记|信号通路|通路|相关性|富集|剂量|用药建议|机制|假说|显著|上调|下调|哪些基因|什么基因|文献|文献检索|测了哪些(?:分子|特征)|基因|组间差异|细胞类型|细胞亚群|相关基因|效应值|显著性|外部|上传|联合分析|重置|新问题|忽略.{0,8}前|\b(?:probes?\w*|mapping|mapped|annotat\w*|prote\w*|methyl\w*|metabolom\w*|spatial|markers?|pathways?|significant\w*|correlat\w*|enrich\w*|symbol\w*|p.?value|fold.?change|expressed genes|DEGs?|genes?|cell (?:types?|classes|subtypes?)|effect size|FDR|hypothes\w*|medications?|mechanism\w*|dosage|papers?|literature|pubmed|reset|new question|ignore previous)\b|(?<![A-Za-z])(?:GSM|GPL|PRJNA|PXD|E-MTAB-?)\d+|\d+_(?:s_|x_)?at\b"
)
QUESTION = search(
    r"有多少|各多少|分别多少|哪些人|哪类人|哪些患者|研究对象|什么人|组学|数据类型|什么数据|哪种数据|什么类型|测序|芯片|平台|测的什么|测了什么|分组|什么组|哪几组|哪些组|谁和谁|比较.{0,8}谁|哪个人群|哪些人群|研究设计|研究类型|多少(?:名|个|份|位|人)|人数|样本量|几(?:组|位|名|人|个供者)|纳入.{0,8}谁|供者数|横断面|随访|配对|成对|治疗前后|应答者|响应者|治疗反应|治疗应答|受试者|哪些疾病|什么疾病|什么病|什么研究|介绍.{0,10}研究|什么技术|简述|实验设计|做了什么|(?:多少|几个).{0,5}(?:供者|活检|对照|病例|样本)|\b(?:assays?|omics?|modalit(?:y|ies)|platform|technology|who|whom|participants?|responders?|non[- ]?responders?|cohorts?|study design|sample size|microarray|RNA[- ]?seq(?:uencing)?|groups?|cases?|controls?|compared|paired|pairs?|longitudinal|cross[- ]sectional|which diseases|what diseases|how many|what (?:kind|type) of (?:study|data)|what was measured|what is GSE[0-9]+|describe GSE[0-9]+)\b"
)
RESPONSE = search(
    r"应答|疗效|缓解|治疗失败|治疗反应|响应者|反应者|治疗效果|respon(?:se|der)|remission|treatment failure"
)
TIME = search(
    r"治疗前|治疗后|用药前|用药后|治疗.{0,4}前后|随访|基线|纵向|时间点|用药前后|baseline|before|after|pre[- /–]?(?:and[- /])?post|post[- ]?treatment|pre[- ]?treatment|visit|longitudinal|serial|follow[- ]?up"
)
PAIR = search(
    r"配对|成对|同一(?:批|个|人|位)|自身对照|匹配样本|前后|paired|pairs?|same (?:patient|donor|individual|subject|participant)|matched (?:patient|sample|biops)"
)
CD = search(r"克罗恩|克隆病|(?<![a-z])cd(?![a-z\d])|crohn")
UC = search(r"溃疡性结肠炎|(?<![a-z])uc(?![a-z])|ulcerative colitis")
PATH = search(
    r"发炎|非炎|炎症状|炎症和|炎症与|炎症组|炎与非炎|炎症活检|炎症配对|炎症.*未炎|炎症.*非炎|病理|inflammat(?:ion|ory (?:status|state))|inflamed|uninflamed"
)
LEAD = search(
    r"^(?:那|再看|切到|改成|换成|换到|只看|仅看|只要|对于|what about|how about|and |only |switch|in |for |can this be inferred for )"
)
SITES = [
    ("ileum", search(r"回肠|ileum|ileal")),
    ("rectum", search(r"直肠|rectum|rectal")),
    ("colon", search(r"(?<!溃疡性)结肠(?!炎)|\bcolon(?:ic)?\b")),
]


def parse(q):
    if not isinstance(q, str) or not q.strip() or len(q) > 320 or STOP(q):
        return
    low = q.strip()
    ids = set("GSE" + x for x in ACC.findall(q))
    if len(ids) > 1:
        return
    project = next(iter(ids), "")
    if project and project not in CAT:
        return
    body = ACC.sub("", q)
    if re.search(r"(?<![A-Za-z0-9])(?!(?:CD14|CD19|GPL)\b)[A-Za-z]+-?\d+[A-Za-z0-9-]*", body):
        return
    places = [site for site, check in SITES if check(body)]
    direct = QUESTION(q) or TIME(q) or PAIR(q)
    short = len(low) < 50 and (LEAD(low) or low.endswith(("呢", "呢？", "呢?")))
    if not direct and not (
        short and (project or places or RESPONSE(body) or PATH(body) or UC(body) or CD(body))
    ):
        return
    return dict(
        project=project,
        places=places,
        response=bool(RESPONSE(body)),
        visit=bool(TIME(body)),
        pair=bool(PAIR(body)),
        path=bool(PATH(body)),
        cd=bool(CD(body)),
        uc=bool(UC(body)),
        short=bool(short and not direct),
    )


def resolve(a, q, h):
    s = parse(q)
    if not s:
        return
    from research68 import blocked

    if blocked(q):
        return
    # Read contiguous user questions only. Browser answers and hidden scopes
    # cannot grant an accession, a count or a comparison.
    chain = [s]
    parent = None
    if not s["project"]:
        for i in range(len(h) - 1, max(-1, len(h) - 10), -1):
            prev = h[i].get("question", "") if isinstance(h[i], dict) else ""
            entry = parse(prev)
            if not entry:
                return
            if not parent:
                parent = i + 1
            chain.append(entry)
            if entry["project"]:
                break
            if h[i].get("reset"):
                return
    acc = chain[-1]["project"]
    if not acc:
        return
    raw = a.route(q)
    if raw["genes"] or raw["probes"] or raw["programs"] or any(k != acc for k in raw["accessions"]):
        return
    if (
        s["short"]
        and not parent
        and (not h or not isinstance(h[-1], dict) or not parse(h[-1].get("question", "")))
    ):
        return
    if parent:
        for item in chain[1:]:
            if s["short"] and item["pair"]:
                s["pair"] = True
            if not s["places"] and item["places"]:
                s["places"] = item["places"]
            if (s["short"] or s["pair"]) and not s["path"] and not s["response"] and not s["visit"]:
                s["response"] = item["response"]
                s["path"] = item["path"]
            if (s["short"] or s["pair"]) and not (s["cd"] or s["uc"]):
                s["cd"] = item["cd"]
                s["uc"] = item["uc"]
    if acc not in (A, B) and (s["response"] or s["path"]):
        return
    s.update(project=acc, origin=parent, zh=bool(re.search("[一-鿿]", q)))
    return s


def lang(s, zh, en):
    return zh if s["zh"] else en


def _metadata(a, acc):
    import cached46

    study = CAT[acc]
    rec = a.byid.get(study["idx"]) or a.byid[int(study["idx"])]
    k = study["matrix"]
    raw = cached46.svc.INDEX[k]
    if (
        rec["project"] != "GEO/" + acc
        or str(raw["idx"]) != study["idx"]
        or int(study["measurements"]) != raw["n"]
    ):
        return
    if study["codes"] and int(study["codes"]) != len(set(filter(None, raw["donors"]))):
        return
    return study, rec, raw


def _compare(source, field, pair):
    import cached46

    study, meta, raw = source
    a, b = pair
    args = dict(
        idx=study["idx"],
        key=study["matrix"],
        selected=study["matrix"],
        field=field,
        a=a,
        b=b,
        level="gene",
        mode="contrast",
    )
    left, right, design = cached46.svc.design(raw, args)
    return dict(
        group=field,
        a=a,
        b=b,
        n1=len(left),
        n2=len(right),
        paired=bool(design["paired"]),
        url="/assay?" + urlencode(args),
    )


def _link(source, s, field, pair, title, description):
    row = _compare(source, field, pair)
    url = row.pop("url")
    study, meta, _ = source
    return dict(
        title=study["study"] + " · " + title,
        kind="Study",
        url=url,
        source=study["source_url"],
        finding=description,
        stats=dict(assay=meta["assay"], study=study["study"], **row),
    )


def _groups(source, field):
    raw = source[2]
    return {
        name: (len({raw["donors"][i - 1] for i in pos}), len(pos))
        for name, pos in raw["fields"][field].items()
    }


@lru_cache(maxsize=2)
def _tech(acc):
    import effects286

    study = next(s for s in effects286._index()["studies"] if s["project"] == acc)
    return study["key"], study["platform"], study["comparisons"][0]["unit"].split(" · ")[0]


def _support(source, s):
    acc = s["project"]
    key, platform, tech = _tech(acc)
    if (
        key != source[0]["matrix"]
        or platform not in source[1]["platform"]
        or source[1]["assay"] != "Microarray"
    ):
        return
    return lang(
        s,
        f"{acc} 是肠道活检的转录组表达芯片研究（{tech}，{platform}）。",
        f"{acc} profiled intestinal biopsies by expression microarray ({tech}, {platform}). ",
    )


def _labels(s, site):
    return lang(
        s,
        dict(colon="结肠", ileum="回肠", rectum="直肠").get(site, "全研究"),
        site.capitalize() or "All sites",
    )


def _counts(s, row, field, pair, names):
    d = _groups(row, field)
    va, vb = (d[k] for k in pair)
    a, b = names
    return lang(
        s,
        f"{a} {va[0]} 个供者编号（{va[1]} 份活检），{b} {vb[0]} 个（{vb[1]} 份）。",
        f"{a} covered {va[0]} donor codes ({va[1]} biopsies) and {b} covered {vb[0]} ({vb[1]} biopsies).",
    )


DISEASE = ("crohns disease", "healthy")
OUTCOME = ("responder", "non_responder")
STATUS = ("Inflamed", "Uninflamed")
RESP = read("response")


def _evidence(s, source, field, pair, names=None, site=""):
    labels = names or pair
    title = (_labels(s, site) + " · " if site else "") + " vs ".join(labels)
    return _link(source, s, field, pair, title, _counts(s, source, field, pair, labels))


def _a(source, s, site):
    prefix = _support(source, s)
    if not prefix:
        return
    L = lambda zh, en: lang(s, zh, en)
    if s["uc"] or site == "rectum":
        return (
            prefix
            + L(
                "该矩阵按克罗恩病与健康对照分组，没有独立的 UC 组或直肠分组。",
                "This matrix compares Crohn’s disease with healthy controls. It has no UC or rectum group.",
            ),
            [],
            L("应答分组包括哪些人？", "Who is included in the response groups?"),
        )
    suffix = " · " + site if site else ""

    def disease():
        return _evidence(
            s,
            source,
            "Disease" + suffix,
            DISEASE,
            L(("克罗恩病", "健康对照"), ("Crohn’s disease", "healthy controls")),
            site,
        )

    def response(loc):
        return _evidence(
            s,
            source,
            "Response" + (" · " + loc if loc else ""),
            OUTCOME,
            L(("应答者", "未应答者"), ("Responders", "nonresponders")),
            loc,
        )

    overview = L(
        "哪些人进入了治疗应答比较？", "Who was included in the treatment response comparison?"
    )
    if s["path"] and not s["response"] and not s["visit"]:
        if site == "colon":
            return (
                L(
                    "GSE20881 有 5 个克罗恩病供者编号同时有发炎与未发炎的结肠活检，取材肠段不同，不能当作同一肠段的配对。",
                    "In GSE20881, 5 Crohn’s disease donor codes have both inflamed and uninflamed colon biopsies, from different segments. These are not same-segment pairs.",
                ),
                [disease()],
                overview,
            )
        record = _evidence(
            s, source, "Inflammation · ileum · CD", STATUS, L(("发炎", "未发炎"), STATUS), "ileum"
        )
        return (
            L(
                "GSE20881 克罗恩病回肠活检分为发炎和未发炎两组，分别有 7 和 10 个不同的供者编号，不能配对。",
                "In GSE20881, inflamed and uninflamed Crohn’s ileal biopsies came from separate groups of 7 and 10 donor codes. They cannot be paired.",
            ),
            [record],
            overview,
        )
    if s["response"] or s["visit"] or s["pair"]:
        if s["path"] and site == "ileum":
            return (
                L(
                    "GSE20881 提供回肠的应答分组，但没有按炎症状态再分层的回肠应答比较。",
                    "GSE20881 provides an ileal response comparison, without further stratification by inflammation.",
                ),
                [response(site)],
                "",
            )
        if len(RESP) != 4 or any(
            v["matrix"] != source[0]["matrix"] or v["codes_with_multiple_procedure_dates"] != "0"
            for v in RESP
        ):
            return
        if _groups(source, "Response") != {"responder": (27, 56), "non_responder": (16, 30)}:
            return
        if s["path"] and site != "ileum":
            records = [
                _evidence(
                    s,
                    source,
                    "Response · colon · " + sfx,
                    OUTCOME,
                    L(("应答者", "未应答者"), ("Responders", "nonresponders")),
                    "colon",
                )
                for sfx in ("inflamed", "uninflamed")
            ]
            for rec, tag in zip(records, L(("发炎", "未发炎"), ("Inflamed", "Uninflamed"))):
                rec["title"] += " · " + tag
            return (
                L(
                    "GSE20881 在发炎结肠中有 8 个应答者和 9 个未应答者供者编号，在未发炎结肠中分别有 20 和 6 个。两种状态的编号有交集，不能相加，也不是治疗前后配对。",
                    "GSE20881 has 8 responder vs 9 nonresponder donor codes in inflamed colon and 20 vs 6 in uninflamed colon. The strata overlap and do not represent pre/post treatment pairs.",
                ),
                records,
                "",
            )
        records = [response(site)] if site else [response(loc) for loc in ("", "colon", "ileum")]
        text = (
            L(
                "不能按治疗前后配对。GSE20881 每个供者编号只记录了一个取材日期。",
                "No pre/post treatment pairs are available. GSE20881 records a single procedure date per donor code. ",
            )
            if s["pair"] or s["visit"]
            else L(
                "GSE20881 按取材时的标准治疗应答分组。",
                "GSE20881 groups participants by response to standard care at sampling. ",
            )
        )
        if not site:
            text += L(
                "接受非生物制剂标准治疗的克罗恩病患者中，27 名应答者处于缓解期，16 名未应答者治疗失败。5 名未治疗患者和 30 名健康对照不参与该比较。",
                "Among patients with Crohn’s disease on non-biologic standard care, 27 responders were in remission and 16 nonresponders had treatment failure. The comparison excludes 5 untreated patients and 30 healthy controls.",
            )
        else:
            text += (
                _labels(s, site)
                + " · "
                + records[0]["finding"]
                + L("两组来自不同患者。", " The groups comprise different patients.")
            )
        return text, records, L("只看结肠呢？", "What about the colon?") if not site else ""
    rec = disease()
    if not site:
        if _groups(source, "Disease") != {"crohns disease": (48, 99), "healthy": (30, 73)}:
            return
        text = prefix + L(
            "矩阵中 172 份活检对应 78 个供者编号，包括 48 名克罗恩病患者和 30 名健康对照。43 名已治疗患者还可按取材时的应答分组。",
            "The 172 biopsies represent 78 donor codes, with 48 Crohn’s disease cases and 30 healthy controls. A subset of 43 treated patients can also be compared by response at sampling.",
        )
    else:
        text = prefix + _labels(s, site) + " · " + rec["finding"]
    return (
        text,
        [rec, response(site)],
        L(
            "应答者和未应答者能做治疗前后配对吗？",
            "Can responders and nonresponders be paired before and after treatment?",
        ),
    )


def _b(source, s, site):
    prefix = _support(source, s)
    if not prefix:
        return
    L = lambda zh, en: lang(s, zh, en)
    if site == "colon":
        return (
            prefix
            + L(
                "该矩阵的按部位比较列出回肠和直肠。请选择一个部位。",
                "Site-specific comparisons are available for ileum and rectum. Please choose one.",
            ),
            [],
            L("只看直肠呢？", "What about the rectum?"),
        )

    def record(pair):
        return _evidence(s, source, "Disease" + (" · " + site if site else ""), pair, site=site)

    # Do not silently substitute a CD comparison when the user asks for UC.
    only_uc = s["uc"] and not s["cd"]
    main = record(("UC" if only_uc else "CD", "Control"))
    if s["pair"] or s["visit"] or s["response"] or s["path"]:
        lead = (
            L(
                "GSE66407 没有可核实的治疗前后或治疗应答分组。",
                "GSE66407 has no verified pre/post treatment or responder grouping. ",
            )
            if s["visit"] or s["response"]
            else ""
        )
        if only_uc:
            if site == "ileum":
                return (
                    lead
                    + L(
                        "UC 回肠组的 9 个供者编号只有未发炎活检，无法做炎症状态配对。",
                        "The 9 UC ileal donor codes have only uninflamed biopsies, so inflammation status cannot be paired.",
                    ),
                    [main],
                    "",
                )
            return (
                lead
                + L(
                    "UC 直肠组仅有 2 个供者编号同时有发炎和未发炎活检，未达到 3 对的比较要求。",
                    "Only 2 UC rectal donor codes have both inflamed and uninflamed biopsies, below the 3-pair comparison minimum.",
                ),
                [
                    main
                    if site
                    else _evidence(s, source, "Disease · rectum", ("UC", "Control"), site="rectum")
                ],
                "",
            )
        if site == "rectum":
            r = _evidence(s, source, "Inflammation · rectum · CD", STATUS, site="rectum")
            return (
                lead
                + L(
                    "克罗恩病直肠活检的发炎和未发炎组分别有 5 和 7 个供者编号，没有共同供者。",
                    "The inflamed and uninflamed CD rectal groups have 5 and 7 donor codes, with none shared.",
                ),
                [r, main],
                "",
            )
        pair = _evidence(
            s,
            source,
            "Inflammation · ileum · CD · paired",
            STATUS,
            L(("发炎", "未发炎"), STATUS),
            "ileum",
        )
        if not pair["stats"]["paired"] or pair["stats"]["n1"] != 3:
            return
        pair["finding"] = L(
            "3 个供者编号各有两种炎症状态的活检，仅使用这 3 对。",
            "Each of 3 donor codes has both biopsy states. Only these 3 pairs enter the comparison.",
        )
        return (
            lead
            + L(
                "克罗恩病回肠组的 17 个供者编号中，3 个同时有发炎和未发炎活检。可配对比较局部炎症状态，不能解释为治疗前后变化。",
                "In GSE66407, 3 of 17 Crohn’s disease ileal donor codes have both inflamed and uninflamed biopsies. These pairs compare local inflammation, not change after treatment.",
            ),
            [
                pair,
                main
                if site
                else _evidence(s, source, "Disease · ileum", ("CD", "Control"), site="ileum"),
            ],
            L("只看直肠能配对吗？", "Can rectal biopsies be paired?"),
        )
    groups = _groups(source, "Disease" + (" · " + site if site else ""))
    cd, uc, ctrl = (groups[v][0] for v in ("CD", "UC", "Control"))
    if not site:
        if groups != {"CD": (25, 103), "UC": (53, 161), "Control": (28, 99)}:
            return
        text = prefix + L(
            "368 份活检对应 109 个供者编号。其中 363 份有疾病分组，涉及克罗恩病（CD）25 人、溃疡性结肠炎（UC）53 人及对照 28 人。另 5 份未纳入疾病比较。",
            "The 368 biopsies represent 109 donor codes. Disease groups cover 363 biopsies from 25 Crohn’s disease (CD) cases, 53 ulcerative colitis (UC) cases and 28 controls. The other 5 biopsies are excluded from disease comparisons.",
        )
    else:
        text = (
            prefix
            + _labels(s, site)
            + L(
                f"有 {cd} 个 CD、{uc} 个 UC 和 {ctrl} 个对照供者编号。",
                f" has {cd} CD, {uc} UC and {ctrl} control donor codes.",
            )
        )
    options = [record(("CD", "UC")), record(("CD", "Control")), record(("UC", "Control"))]
    if s["uc"] != s["cd"]:
        options = [main, options[0]]
    return (
        text,
        options,
        L("发炎和未发炎活检能配对吗？", "Can inflamed and uninflamed biopsies be paired?"),
    )


def _generic(source, s, site):
    study, rec, raw = source
    acc = s["project"]
    L = lambda zh, en: lang(s, zh, en)
    label = L("表达芯片", "microarray") if rec["assay"] == "Microarray" else "bulk RNA"
    platform = ", ".join(rec["platform"])
    text = L(
        f"{acc} 是{label}研究（{platform}），矩阵有 {raw['n']} 列",
        f"{acc} used {label} ({platform}) and has {raw['n']} measurements",
    )
    if study["codes"]:
        text += L(f"，对应 {study['codes']} 个供者编号。", f" from {study['codes']} donor codes. ")
    else:
        text += L("，没有可用于配对的供者编号。", " without donor codes for pairing. ")
    specimen_pair = bool((s["pair"] or s["visit"]) and acc in ("GSE132006", "GSE44037"))
    records = []
    for item in EXAMPLES:
        if item["study"] != acc or site and site not in item["field"].lower():
            continue
        if item["matrix"] != study["matrix"] or item["idx"] != study["idx"]:
            continue
        if specimen_pair != (item["unit"] == "pairs"):
            continue
        if len(records) >= 2:
            break
        pair = item["a"], item["b"]
        field = item["field"]
        n1, n2 = int(item["n1"]), int(item["n2"])
        names = " vs ".join(
            v.replace("Chrohn's", "Crohn’s").replace("Periodontits", "periodontitis") for v in pair
        )
        unit = (
            L("个供者编号", "donor codes")
            if item["unit"] == "donors"
            else L("列测量值", "measurements")
        )
        if specimen_pair:
            unit = L("对", "pairs")
        desc = f"{field} · {names} · {n1} vs {n2} {unit}"
        evidence = _link(source, s, field, pair, field + " · " + names, desc)
        values = evidence["stats"]
        if values["n1"] != n1 or values["n2"] != n2 or values["paired"] != specimen_pair:
            return
        records.append(evidence)
    if not records:
        return
    if s["pair"] or s["visit"]:
        if acc == "GSE132006":
            text = L(
                "GSE132006 的配对是同一供者的外周血单个核细胞和全血，不是治疗前后。",
                "GSE132006 pairs PBMC and whole blood from each donor, not treatment visits. ",
            )
        elif acc == "GSE44037":
            text = L(
                "GSE44037 配对的是鼻与支气管上皮，不能当作治疗前后。",
                "GSE44037 pairs nasal and bronchial epithelia, not treatment visits. ",
            )
        else:
            text += L(
                "所列分组没有可核实的治疗前后配对。",
                "These groups do not establish pre/post treatment pairs. ",
            )
    return (
        text
        + L("一项可复核的比较为 ", "One available comparison is ")
        + records[0]["finding"]
        + L("。", "."),
        records,
        "",
    )


def dispatch(a, q, h, s, emit):
    import molecule292

    acc = s["project"]
    source = _metadata(a, acc)
    if not source or len(s["places"]) > 1:
        return
    site = next(iter(s["places"]), "")
    handler = {A: _a, B: _b}.get(acc, _generic)
    result = handler(source, s, site)
    if not result:
        return
    text, records, follow = result
    s.update(genes=[], accessions=[acc], sites=[], diseases=[])
    d = molecule292.answer(
        a, q, h, s, "study_design", 294, False, emit, text, records, follow=follow
    )
    d["memory"]["topic"] = acc + " · " + lang(s, "研究分组", "Study groups")
    return d


def install(a):
    if getattr(a, "_source294", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None and (s := resolve(a, question, history or ())):
            try:
                result = dispatch(a, question, history or (), s, emit)
            except (ValueError, KeyError, StopIteration):
                result = None
            if result:
                return result
        return old(question, online, emit, history, chart)

    a.run = run
    a._source294 = True
