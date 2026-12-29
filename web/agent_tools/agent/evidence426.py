"""Route unambiguous atlas evidence requests to the versioned aggregate tools.

The live service alone installs this adapter. Neither the locked benchmark nor the
v29 tool implementations are changed. The deterministic evidence path records
its plan, table names and data version, and does not claim a model call.
"""

from functools import wraps
import re
import time
import unicodedata
from urllib.parse import urlencode


def clean(text):
    if not isinstance(text, str) or not 1 <= len(text.strip()) <= 650:
        return ""
    return " ".join(unicodedata.normalize("NFKC", text).casefold().split()).translate(
        str.maketrans("‑–—−", "----")
    )


def word(text):
    return r"(?<![a-z0-9])" + re.escape(text) + r"(?![a-z0-9])"


# A specific marker pair is distinct from a program and from the S100 family.
MARKERS = re.compile(r"(?<![a-z0-9])s100a8\s*(?:[/+&,-]|and|和|与|、)\s*(?:s100)?a9(?![a-z0-9])")
OMIT = re.compile(
    r"without|exclud\w*|exclusion|omit\w*|remov\w*|leav(?:ing|e)\s+out|drop(?:ping)?|剔除|去掉|移除|排除|去除|不包括|不计入|拿掉|删去|删除|扣除"
)
BEFORE = re.compile(
    r"both estimates|before and after|with and without|both with|including and excluding|前后|包含和排除|纳入和排除"
)
ALL = re.compile(
    r"(?:all|every|full) (?:held[ -]out )?(?:sources?|studies|cohorts?|datasets?)|baseline|全(?:部|体|部的)(?:来源|研究|队列|数据集)|所有(?:来源|研究|队列|数据集)|不排除|不剔除"
)
REP = re.compile(
    r"represent(?:s|ative)?|marker genes?|signature genes?|defin(?:e|ing)|代表(?:性)?(?:基因|成员)|标志(?:性)?基因|标记基因|特征基因"
)
COORD = re.compile(
    r"co[ -]?ordinat\w*|跨(?:细胞)?谱系(?:的|之间的)?(?:相关|协同|协调|协作|一致|联动)|协同|协调|协变"
)
CROSS = re.compile(
    r"cross[ -]lineage|(?:across|between|among) (?:cell )?lineages|跨(?:细胞)?谱系|谱系间|不同谱系"
)
CORR = re.compile(r"correlat\w*|mean r\b|相关|平均\s*r")
ACCESSION = re.compile(
    r"(?<![a-z0-9])(?:(?:gse|gsm|gpl|cra|srp|prj[a-z]{2})\d+|[0-9a-f]{8}-[0-9a-f]{3})(?![a-z0-9])"
)
# Never project a single tool result onto disease-specific, causal, prospective,
# alternate metric, individual-level, literature or design requests.
OUTSIDE = re.compile(
    r"caus|mechanis|predict|forecas|prognos|relaps|treat|future|patient id|individual.record|re.?identif|design|"
    r"proof|prove|differentiat|hypothes|why\b|literature|pubmed|reference paper|web search|online search|"
    r"case.control|case vs|versus controls|protein|risk|spearman|adjust for|adjusted for|log2|spatial|"
    r"other than|do not|don.t|reset|ignore|instead of|across disease|from skin|complement|"
    r"因果|机制|预测|复发|风险|患者编号|个体记录|证明|设计|假设|文献|联网|预后|治疗|为什么|"
    r"组织特异|空间|皮肤|关节炎|银屑病|溃疡性|克罗恩|病例|对照|跨疾病|蛋白|不要|不想|忽略|重置|补体"
)
# Guard against unexpected entity qualifiers after removing catalog names and
# accessions. Normal punctuation and figure-panel references remain acceptable.
VOCAB = set(
    """
well identify persist persists represent at least profiles each a an and at in into from if the you can could us i we my your it what which how much what s is are was were
has have had do does did out on of to for by within me please after excluding exclude included included including
exclusion with without omit omitting omitted removing remove removed leave leaving left dropped drop dropping
largest source study project dataset cohort before also both pre post under full baseline original using use results
result give list show find tell name compare calculate compute run rerun re run recalculate recalc recompute repeat
recalculating reproduce replicate recheck estimate estimates estimated evaluate report check assess measure measured
all total held out sources projects studies cohorts datasets independent validation discovery count together data based
coordination coordinated coordinate cross lineage lineages cell cells across different among between correlation
correlations highest high highest means where express expressed expresses peak peaks maximal greatest maximum show strongest expression type types have has mean r association strength response program programmes programs programme gene genes signature
signature markers marker represents representative representatives members top six defining define key panel
inflammatory inflammation expression names example p q bh ci value values confidence interval intervals significance
statistics significant statistically significant change changes altered differ difference still positive remains robust
remain retain retained related after removal omits donor donors records number original impact affect effect
tissue intestinal biopsy tissue peak gut blood peripheral vs versus paired matched microscopic activity histological
histologic inflammation endoscopic endoscopically remission remitters participants msccr auc auroc aucs aurocs roc
area curve accuracy discrimination compare discriminate concurrent detect detecting better higher or lower than
rna transcript transcripts mucosal in patients people subgroup cohort benchmark hiMOHub himoagent only local
database offline available table tables evidence about again then now back restore updated those these add
""".lower().split()
)


def supported(text):
    text = re.sub(r"(?:extended data |supplementary )?(?:fig(?:ure)?\.?|图)\s*\d+[a-z]?", "", text)
    text = re.sub(
        r"(?:(?:≥|>=|at least|至少)\s*100\s*(?:profiles|个?细胞|条?表达谱)|\b6\s+(?=representative))",
        "",
        text,
    )
    return not re.search("[0-9]", text) and set(re.findall("[a-z]+", text)) <= VOCAB


def aliases(science):
    keys = {name.casefold(): name for name in science.programs}
    keys.update({v["program_name"].casefold(): k for k, v in science.programs.items()})
    for name, key in [
        ("s100", "S100 response"),
        ("ifn", "IFN response"),
        ("干扰素", "IFN response"),
        ("interferon", "IFN response"),
    ]:
        if key in science.programs:
            keys[name] = key
    pattern = re.compile("|".join(word(k) for k in sorted(keys, key=len, reverse=True)))
    return keys, pattern


def classify(text, names, previous=None):
    """Return one well-defined aggregate operation, or delegate the entire query."""
    if not text or OUTSIDE.search(text):
        return
    if MARKERS.search(text):
        rest = MARKERS.sub("", text)
        if not supported(rest) or OMIT.search(rest):
            return
        if not re.search("tissue|intestinal|biopsy|mucosal|gut|组织|肠道|黏膜|活检", rest):
            return
        if not re.search("blood|外周血|血液|血中|和血|与血", rest):
            return
        if not re.search("microscop|histolog|auroc|auc|显微|镜下活动|组织学|病理活动", rest):
            return
        rem = bool(re.search(r"remission|remitters|缓解", rest))
        whole = bool(
            re.search(
                r"full cohort|all (?:patients|participants)|全队列|全部患者|所有患者|全体患者", rest
            )
        )
        if whole == rem:
            return
        return dict(tool="clinical", scope="Remission" if rem else "All")
    accessions = ACCESSION.findall(text)
    if len(accessions) > 1:
        return
    raw = ACCESSION.sub("", text)
    keys, pat = names
    programs = {keys[k] for k in pat.findall(raw)}
    if len(programs) > 1:
        return
    rest = pat.sub("", raw)
    if not supported(rest):
        return
    rep = bool(REP.search(rest))
    coord = bool(COORD.search(rest) or (CROSS.search(rest) and CORR.search(rest)))
    if rep and coord:
        return
    if rep and len(accessions) == 1 and len(programs) == 1 and not OMIT.search(rest):
        if (
            re.search("lineage|cell type|cells|细胞|谱系", rest)
            and re.search("highest|peak|maximum|maximal|greatest|strongest|最高|峰值", rest)
            and re.search("express|mean|peak|表达|均值", rest)
            and accessions[0].startswith("gse")
        ):
            return dict(
                tool="lineage_means", program=programs.pop(), source="GEO/" + accessions[0].upper()
            )
    if rep:
        if not programs or accessions or OMIT.search(rest):
            return
        if not re.search("gene|marker|基因|成员", rest):
            return
        return dict(tool="program", program=programs.pop())
    remove = bool(OMIT.search(text))
    if previous and previous.get("tool") == "coordination" and not programs:
        if not (coord or remove or ALL.search(rest)):
            return
        programs.add(previous["program"])
        coord = True
    if not coord or not programs:
        return
    program = programs.pop()
    if re.search("不排除|不剔除", text):
        if accessions:
            return
        remove = False
    if remove and not accessions and re.search("largest|最大", rest):
        accessions = ["largest"]
    if remove != bool(accessions):
        return
    if re.search("discovery|发现集|发现队列", rest):
        return
    omit = accessions[0] if accessions else ""
    return dict(tool="coordination", program=program, omit=omit)


def lookup(q, history, names):
    text = clean(q)
    if not text:
        return None, 0
    step = classify(text, names)
    origin = 0
    if not step and history and (OMIT.search(text) or ALL.search(text) or COORD.search(text)):
        prev = None
        for item in list(history)[-8:]:
            prev = (
                classify(clean(item.get("question")), names, prev)
                if isinstance(item, dict)
                else None
            )
        if prev:
            step = classify(text, names, prev)
            origin = len(history)
    if not step:
        return None, 0
    if step.get("omit") and BEFORE.search(text):
        return [dict(step, omit=""), step], origin
    return [step], origin


def lineage_means(v29, step):
    """Read the same project-by-lineage index as the expression browser."""
    sc = v29.science
    if set(step) != {"tool", "program", "source"} or step["tool"] != "lineage_means":
        raise ValueError("Invalid lineage query")
    program = sc.resolve(sc.programs, step["program"])
    source = sc.resolve((p["project"] for p in v29.projects), step["source"])
    if not program or not source:
        raise ValueError("Unknown project or program")
    genes = sc.programs[program]["representatives"].split("|")
    index = v29.v27.indexed
    symbols = [gene for gene in genes if gene in index.bygene]
    if not symbols or len(symbols) > 8:
        raise ValueError("No representative genes indexed")
    request = dict(level="project", project=source, gene=",".join(symbols))
    rows = index.query(request)
    counts = {row["lineage"]: row["profiles"] for row in rows}
    eligible = {k: v for k, v in counts.items() if v >= 100}
    if len(eligible) < 2:
        raise ValueError("Insufficient lineages")
    maxima = {}
    winners = {}
    unmeasured = []
    for gene in genes:
        means = {
            r["lineage"]: r["mean"]
            for r in rows
            if r["gene"] == gene
            and r["lineage"] in eligible
            and r["measured"]
            and r["mean"] is not None
        }
        if len(means) < 2:
            unmeasured.append(gene)
            continue
        top = max(means.values())
        maxima[gene] = top
        winners[gene] = [k for k, v in means.items() if v == top]
    if not winners:
        raise ValueError("Insufficient measured lineages")
    normalized = dict(tool="lineage_means", program=program, source=source)
    result = dict(
        program=program,
        project=source,
        lineage_profiles=eligible,
        profiles=sum(eligible.values()),
        minimum_profiles=100,
        highest_mean_lineages=winners,
        maximum_means=maxima,
        insufficient_measurements=unmeasured,
        expression_tsv="/api/expression.tsv?" + urlencode(request),
    )
    return [normalized], [result]


def lineage_summary(r, zh):
    names = {
        "MonoMac": "monocytes and macrophages",
        "DC": "dendritic cells",
        "NK": "natural killer cells",
        "T": "T cells",
        "B": "B cells",
        "Plasma": "plasma cells",
    }
    cn = {
        "MonoMac": "单核细胞和巨噬细胞",
        "DC": "树突状细胞",
        "NK": "自然杀伤细胞",
        "T": "T 细胞",
        "B": "B 细胞",
        "Plasma": "浆细胞",
    }
    groups = {}
    for gene, labels in r["highest_mean_lineages"].items():
        key = " / ".join((cn if zh else names).get(k, k) for k in labels)
        groups.setdefault(key, []).append(gene)
    project = r["project"].split("/")[-1]
    program = r["program"]
    n = len(r["highest_mean_lineages"])
    k = len(r["lineage_profiles"])
    m = r["profiles"]
    minimum = r["minimum_profiles"]
    if (
        len(groups) == 1
        and not r["insufficient_measurements"]
        and len(next(iter(r["highest_mean_lineages"].values()))) == 1
    ):
        lineage = next(iter(groups))
        message = (
            f"{project} 中，{program} 的 {n} 个代表基因均在{lineage}中平均表达最高。"
            if zh
            else f"In {project}, all {n} representative genes of the {program} program had their highest mean expression in {lineage}."
        )
    else:
        peaks = " · ".join(key + " (" + ", ".join(g) + ")" for key, g in groups.items())
        message = (
            (
                f"{project} 中，{program} 各代表基因平均表达最高的谱系为 "
                if zh
                else f"Lineages with the highest mean expression of representative {program} genes in {project} include "
            )
            + peaks
            + "."
        )
        if r["insufficient_measurements"]:
            message += (
                (" 可比较谱系不足的基因为 " if zh else " Insufficient coverage for ")
                + ", ".join(r["insufficient_measurements"])
                + "."
            )
    message += (
        f"纳入至少有 {minimum} 条表达谱的 {k} 个谱系，共 {m:,} 条表达谱。"
        if zh
        else f" The comparison included {m:,} profiles from {k} lineages with ≥{minimum} profiles each."
    )
    return message


def table(name, field, value):
    return "/api/validation28/table.tsv?" + urlencode(dict(name=name, field=field, value=value))


def recalc(r):
    return "/api/validation28/recalculate.tsv?" + urlencode(
        dict(program=r["program"], omit=r["omit"])
    )


def summarize(science, plan, results, zh):
    """Format only executed rows. Use separate URLs for the effect and source data."""
    t = lambda cn, en: cn if zh else en
    records = []

    def add(title, url, finding):
        records.append(dict(kind="Evidence", title=title, url=url, finding=finding))

    r = results[-1]
    tool = plan[-1]["tool"]
    follow = ""
    if tool == "lineage_means":
        message = lineage_summary(r, zh)
        program = r["program"]
        values = " · ".join(f"{g} {x:.3f}" for g, x in r["maximum_means"].items())
        add(
            "All lineages · TSV",
            r["expression_tsv"],
            t("符合条件的谱系中各基因的最高均值", "Highest eligible means") + " · " + values,
        )
        add("Program genes · TSV", table("Module28_atlas", "program", program), program)
    elif tool == "program":
        program = r["program"]
        reps = r["representatives"].split("|")
        n = len(r["genes"].split("|"))
        genes = "、".join(reps) if zh else ", ".join(reps)
        message = t(
            f"{program} 程序的 {n} 个成员中，{len(reps)} 个代表基因为 {genes}。",
            f"The {len(reps)} representative genes of the {n}-gene {program} program are {genes}.",
        )
        add(
            "Program genes · TSV",
            table("Module28_atlas", "program", program),
            t(
                f"{n} 个成员，{len(reps)} 个代表基因。",
                f"{n} members, {len(reps)} representative genes.",
            ),
        )
        if program in science.valid:
            follow = t(
                f"{program} 在所有来源中的跨谱系相关性如何？",
                f"Calculate {program} coordination across all sources.",
            )
    elif tool == "coordination":
        program = r["program"]
        messages = []
        for row in results:
            omit = row["omit"]
            ref = (
                t(f"排除 {omit} 后", f"After excluding {omit}")
                if omit
                else t("纳入全部来源时", "Across all contributing sources")
            )
            n = row["sources"]
            count = row["records"]
            m = row["mean"]
            messages.append(
                t(
                    f"{ref}，{n} 个独立来源共 {count} 条供者记录，{program} 平均跨谱系相关系数 r = {m:.3f}。",
                    f"{ref}, the mean cross-lineage correlation for {program} was r = {m:.3f} ({n} sources, {count} donor records).",
                )
            )
            name = "Without " + omit if omit else "All sources"
            if row["estimable"]:
                detail = f"95% CI {row['low']:.3f}–{row['high']:.3f} · P = {row['p']:.3g} · BH q = {row['q']:.3g}"
            else:
                detail = t("来源数不足，仅报告均值。", "Too few sources for inference. Mean only.")
            add(name + " · TSV", recalc(row), detail)
        message = " ".join(messages)
        add(
            "Source correlations · TSV",
            table("Module28_study", "program", program),
            t(
                f"使用留出集，BH 校正涵盖 {r['hypotheses']} 个程序。",
                f"Held-out sources only. BH correction across {r['hypotheses']} programs.",
            ),
        )
        if len(results) == 1:
            if r["omit"]:
                follow = t(
                    f"{program} 纳入全部来源时的跨谱系相关性如何？",
                    f"Calculate {program} coordination across all sources.",
                )
            else:
                follow = t(
                    f"{program} 的代表基因有哪些？",
                    f"Show representative genes in the {program} program.",
                )
    elif tool == "clinical":
        n = r["people"]
        active = r["active"]
        a = r["tissue"]
        b = r["blood"]
        delta = r["gain"]
        subset = t("内镜缓解的", " in endoscopic remission") if r["scope"] == "Remission" else ""
        message = t(
            f"MSCCR 中 {n} 名{subset}配对受试者中，{active} 人有镜下活动。组织和血液 S100A8/A9 RNA 区分镜下活动的 AUROC 分别为 {a:.3f} 和 {b:.3f}，配对差值为 {delta:.3f}。",
            f"Of {n} MSCCR participants{subset} with paired samples, {active} had microscopic activity. AUROC for concurrent activity was {a:.3f} for tissue S100A8/A9 RNA and {b:.3f} for blood (paired difference {delta:.3f}).",
        )
        add(
            "Paired difference · TSV",
            table("Clinical28_gain", "scope", r["scope"]),
            f"95% CI {r['lo']:.3f}–{r['hi']:.3f} · P = {r['p']:.3g} · BH q = {r['q']:.3g}",
        )
        add(
            "AUROC · TSV",
            table("Clinical28_auc", "scope", r["scope"]),
            "MSCCR · Matched Blood · " + r["scope"],
        )
        cohort = (
            t("全队列", "the full cohort")
            if r["scope"] == "Remission"
            else t("内镜缓解患者", "endoscopic remission")
        )
        follow = t(
            f"比较{cohort}组织和血液 S100A8/A9 的镜下活动 AUROC。",
            f"Compare tissue and blood S100A8/A9 for microscopic activity in {cohort}.",
        )
    else:
        raise ValueError("Unexpected evidence type")
    return message, records, follow


def execute(v29, requested, zh):
    sc = v29.science
    try:
        plan, results = sc.runplan(requested)
    except ValueError as exc:
        # Invalid requests must never silently return the all-source estimate.
        if requested[0]["tool"] == "lineage_means" and str(exc) in (
            "Unknown project or program",
            "Insufficient lineages",
            "Insufficient measured lineages",
            "No representative genes indexed",
        ):
            msg = (
                "该项目没有足够的谱系表达数据进行比较。"
                if zh
                else "This project lacks a matching atlas entry or sufficient lineage measurements for this comparison."
            )
            return [], [], msg, [], ""
        if str(exc) not in (
            "Unknown omit",
            "Excluded source does not contribute",
            "No held-out test for this program",
        ):
            raise
        title = requested[-1]["program"]
        if title not in sc.valid:
            msg = (
                f"{title} 没有留出集跨谱系检验。"
                if zh
                else f"{title} has no held-out cross-lineage test."
            )
        else:
            omitted = requested[-1]["omit"].upper()
            msg = (
                f"{omitted} 未参与 {title} 的留出集检验，未执行剔除重算。"
                if zh
                else f"{omitted} does not contribute to the held-out {title} test. No exclusion was run."
            )
        return [], [], msg, [], ""
    msg, records, follow = summarize(sc, plan, results, zh)
    return plan, results, msg, records, follow


def install(agent, v29):
    if getattr(agent, "_evidence426", False):
        return
    names = aliases(v29.science)
    prev = agent.run
    original = v29.engine29.process
    runplan = v29.science.runplan

    @wraps(runplan)
    def with_lineage(plan):
        if (
            isinstance(plan, list)
            and len(plan) == 1
            and isinstance(plan[0], dict)
            and plan[0].get("tool") == "lineage_means"
        ):
            return lineage_means(v29, plan[0])
        return runplan(plan)

    v29.science.sources["lineage_means"] = "Module28_atlas + atlas expression index"
    v29.science.runplan = with_lineage

    @wraps(original)
    def process(q, mode="team"):
        if mode not in ("team", "rules"):
            return original(q, mode)
        start = time.monotonic()
        requested, _ = lookup(q, (), names)
        if not requested:
            return original(q, mode)
        plan, results, msg, _, _ = execute(v29, requested, bool(re.search("[一-鿿]", q)))
        role = "Evidence tables"
        return dict(
            mode=mode,
            plan=plan,
            results=results,
            error="" if plan else msg,
            answer=msg,
            trace=[dict(role=role)],
            elapsed=round(time.monotonic() - start, 3),
            model=None,
            router="evidence426",
        )

    @wraps(prev)
    def run(question, online=False, emit=None, history=(), chart=None):
        start = time.monotonic()
        requested, origin = lookup(question, history, names) if chart is None else (None, 0)
        if not requested:
            return prev(question, online, emit, history, chart)
        import molecule292

        zh = bool(re.search("[一-鿿]", question))
        plan, results, msg, records, follow = execute(v29, requested, zh)
        action = requested[0]["tool"]
        clinical = action == "clinical"
        program = requested[0].get("program", "")
        mode = {
            "lineage_means": "Lineage expression",
            "program": "Representative genes",
            "clinical": "Paired AUROC",
            "coordination": "Cross-lineage correlation",
        }[action]
        meta = dict(
            origin=origin,
            zh=zh,
            diseases=[],
            sites=[],
            genes=["S100A8", "S100A9"] if clinical else [],
            accessions=[x["omit"] for x in plan if x.get("omit")],
        )
        if action == "lineage_means" and plan:
            meta["accessions"] = [plan[0]["source"].split("/")[-1]]
        replay = dict(
            router="evidence426",
            version=v29.version(),
            plan=plan,
            results=results,
            sources=[v29.science.sources[p["tool"]] for p in plan],
        )
        d = molecule292.answer(
            agent,
            question,
            history,
            meta,
            mode,
            426,
            False,
            emit,
            msg,
            records,
            follow=follow,
            extra={"replay426": replay},
        )
        if program:
            d["scope"]["programs"] = [v29.science.programs[program]["program_name"]]
            d["memory"]["topic"] = program + " · " + mode
        if online and results:
            from research68 import search

            # Only fixed catalog labels may leave the service on opt-in.
            terms = (
                "S100A8 S100A9 microscopic activity inflammatory bowel disease"
                if clinical
                else (v29.science.programs[program]["program_name"] + " inflammation single cell")
            )
            d["literature"] = search(terms, 5)
            for j, item in enumerate(d["literature"]["items"], 1):
                item["id"] = "W" + str(j)
        d.update(model=None, elapsed=round(time.monotonic() - start, 3))
        return d

    v29.engine29.process = process
    agent.run = run
    agent._evidence426 = True
