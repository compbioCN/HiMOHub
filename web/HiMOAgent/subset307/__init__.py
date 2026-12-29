"""Narrow an active study-level RNA result without changing the tissue or reference silently."""

from functools import wraps
from pathlib import Path
from collections import defaultdict
import re
import transcript300 as t3
from transcript300 import src, mol

D = Path(__file__).resolve().parent


def rx(w):
    return re.compile(w, re.I).search


ACCESSION = re.compile(r"(?<![A-Za-z0-9])(?:GSE[0-9]{3,10}|E-MTAB-[0-9]{1,9})(?![A-Za-z0-9])", re.I)
RESET = rx(
    r"重新开始|新问题|忽略之前|新话题|其它问题|reset|ignore previous|new (?:topic|question|chat)"
)
DONOR = rx(r"供者|患者人数|\bdonor(?:s|[- ]level)?\b")
CONTROL = rx(r"对照|controls?|versus")
NO = rx(r"排除|去掉|剔除|除外|不保留|\b(?:exclud(?:e|ing)|omit|drop|without|remove)\b")
ARRAY = rx(r"芯片|microarrays?|array studies")
BULK = rx(r"bulk[- ]?rna(?:-?seq)?|群体转录组")
STUDIES = rx(r"全部研究|所有研究|全部项目|所有项目|\ball (?:the )?(?:studies|projects|cohorts)\b")
SHARED = rx(
    r"重叠|重复|复用|共用|相同样本|是否独立|同一批|overlap|shared|reused|same (?:controls|patients)|independent"
)
SIGNF = rx(r"哪些.*(?:显著|校正|通过)|which .*(?:adjust|significant|pass|FDR|BH)")
MEASURE = rx(
    r"人数|样本数|多少(?:人|位|个供者|份)|独立供者|有几人|名患者|名供者|\bpeople\b|how many (?:samples?|subjects?|patients?|measurements?|donors?|participants?)|as [0-9]+ (?:people|patients|donors|participants)|count .+as"
)
CI = rx(r"置信区间|confidence interval|\bCI\b")
ABSENT = rx(r"支持.*结果|does (?:it|that study) support|符合条件吗")
SUMMARY = rx(
    r"哪(?:一)?组更高|有显著差异|哪组高|方向|显著吗|校正后|significant|which .*higher|\bconfidence interval"
)
BLOCK = rx(
    r"蛋白|甲基化|细胞类型|单细胞|空间|基因集|病变|未发炎|治疗|疗效|处方|剂量|危险|给药|随访|排除血液|策略|诊断|预后|年龄|性别|亚组|严重|非皮损|随时间|分期|用药|设计|病因|机制|\b(?:protein|spatial|single.cell|drug|age|sex|severe|treat|therapy|associations?|mechanism|clinical|medication|untreated|unaffected|lesional|paired|pairing|inflamed|biopsy sites?|uninfla\w+|methylation|cancer|design|dose|tissues?|protocol|time.off|longitudinal)\b"
)
GENE = re.compile(
    r"(?:(?:现在)?(?:再|改|仅|只)?(?:看|查|换成|换为|改成|改为|比较|把基因换成|换一个基因|换基因|换基因为)|(?i:what about|how about|show|check|switch to|change (?:the )?gene to|use)\s+)?\s*([A-Za-z][A-Za-z0-9_-]{1,36})\s*(?:呢|怎么样|如何|(?i:in (?:that|this|the same) (?:subset|comparison|study|group)|instead|too|here))?"
)
STUDY_ONLY = re.compile(
    r"(?i)(?:(?:请|仅看|只看|先看|仅保留|只保留|看看|看|筛选|保留|限于|仅限于|就看|限制到|那|只用|仅限|排除|剔除|去掉|查看|这项研究|只要|把|考虑|除外|呢|的结果|那项|还有|和|与)|(?:what if we |what about |how about |only|show|keep|just|limit to|study|restrict to|please|include|excluding|exclude|except|omit|drop|without|remove|use|and|the|in|from|results for|results|alone|instead|focus on)|[\s，,+、.？?。])*"
)
KNOWN = rx(
    r"改成|换为|换成|切换|使用|只用|仅用|健康|骨关节炎|作为对照|作对照|只看|只保留|改看|同一研究|在这项研究里|same study|switch|show|use|only|instead"
)

FILTERS = rx(
    r"性别|男性|女性|儿童|成人|岁|年轻|老年|重症|分子|亚组|细胞|血液|血浆|血清|关节液|外周血|皮肤|气道|肠道|结肠|牙龈|唾液|芯片平台|种族|对比度|什么是|为什么|哪些基因|\b(?:women|men|male|female|paediatric|pediatric|aged|adults?|children|replicated|longitudinal|early|late|advanced|active|severity|stages?|genotypes?|genetic|cell|cells|blood|PBMCs?|plasma|serum|saliva|colon|lung|skin|airway|gingiva|mucosa|why|what is a|which genes|treatments?|timepoints?|time points?|years|gender|etanercept)\b"
)
CRIT = re.compile(r"""(?ix)(?:which(?:\s+(?:of|these|them|the|studies|ones|contrasts|results|comparisons|are|significant|at|meet|pass|threshold|have|show))*|show(?:\s+only)?|哪些(?:研究|比较|项目|结果|通过|符合|达到|有|满足|在|按)*|只看|改为|仅看|如果|按|用)?\s*
    (?P<kind>bh\s*q|q|(?:raw\s+|原始)?p|fdr)\s*(?:值)?\s*(?:[<＜]|小于|低于|below)\s*(?P<cut>0?\.[0-9]{1,6})(?:\s*(?:呢|时|的|显著|哪些通过|哪些显著|的研究))*""")


def parse(a, q):
    if not isinstance(q, str) or not q or len(q) > 136 or RESET(q) or BLOCK(q):
        return
    from research68 import blocked

    if blocked(q):
        return
    x = q.strip().strip(" ?.。？！!")
    ids = [u.upper() for u in ACCESSION.findall(x)]
    rest = ACCESSION.sub(" ", x)
    if len(ids) > 4:
        return
    # Exact index and symbol operations require a short, bounded utterance.
    if ids:
        if any(w(x) for w in (src.HEALTHY, src.OA, SHARED)) or len(set(ids)) != len(ids):
            return
        if NO(x) and DONOR(rest):
            if not re.fullmatch(
                r"(?i)\s*(?:exclude|omit|drop|排除|去掉)\s*[,.，。 ]*(?:do we have any donor analyses left|还有供者模型吗|还剩多少供者模型|还有供者级比较吗)",
                rest,
            ):
                return
            return dict(exclude=ids, donors=True, intent="units")
        if not STUDY_ONLY.fullmatch(rest):
            return
        return dict(exclude=ids) if NO(x) or re.search(r"\bexcept\b", x, re.I) else dict(only=ids)
    if p := GENE.fullmatch(x):
        text = p[1]
        raw = a.route(text)
        if not raw["accessions"] and not raw["diseases"] and not raw["programs"]:
            if len(raw["genes"]) == 1 and raw["genes"][0].upper() == text.upper():
                return dict(gene=raw["genes"][0])
            if re.fullmatch("[A-Z][A-Z0-9_-]{1,36}", text) and any(c.isdigit() for c in text):
                return dict(invalid_gene=True)
    if re.fullmatch(
        r"(?i)does (?:it|that study) support the (colon|gingival|skin|synovial|airway) result", x
    ):
        return dict(intent="direction", site_query=x.split()[-2].lower())
    if FILTERS(x):
        return
    if re.fullmatch(r"(?i)(?:show (?:me )?(?:the )?)?95\s*% (?:CI|confidence intervals?)", x):
        return dict(intent="interval")
    lim = CRIT.fullmatch(x)
    if lim:
        val = float(lim["cut"])
        if 0 < val <= 0.5:
            return dict(
                intent="adjusted", metric="p" if lim["kind"].lower().endswith("p") else "q", cut=val
            )
        return
    if re.search(
        r"[<>=≤≥%＜＞]|[.][0-9]|[0-9]个以上|fdr|threshold|阈值", x, re.I
    ) and not t3.follow(x):
        return
    if NO(x):
        return
    if t3.follow(x) and t3.ALL(x):
        return dict(all=True, standard=True)
    if t3.follow(x) and not (STUDIES(x) or t3.ALL(x) or STUDY_ONLY.fullmatch(x)):
        out = {"standard": True}
        if t3.BOTH(x):
            out["ref"] = "both"
        elif src.OA(x):
            out["ref"] = "OA"
        elif src.HEALTHY(x):
            out["ref"] = "healthy"
        elif t3.STUDY(x):
            out["ref"] = "study"
        if DONOR(x):
            out["donors"] = True
        if SHARED(x):
            out["intent"] = "reuse"
        elif SIGNF(x):
            out["intent"] = "adjusted"
        elif CI(x):
            out["intent"] = "interval"
        return out
    u = a.route(x)
    if u["genes"] or u["accessions"] or u["programs"] or set(u["diseases"]) - {"OA"}:
        return
    if SHARED(x) and not re.search("人群特征|疾病|across diseases", x, re.I):
        return dict(
            intent="reuse", revisit=bool(t3.BOTH(x) or rx(r"两个对照|不同对照|both comparators")(x))
        )
    if ARRAY(x) or BULK(x):
        if ARRAY(x) and BULK(x) or DONOR(x):
            return
        return dict(kind="array" if ARRAY(x) else "bulk")
    if STUDIES(x) or t3.ALL(x):
        return dict(all=True, ref="healthy" if src.HEALTHY(x) else "OA" if src.OA(x) else None)
    if t3.BOTH(x):
        return dict(ref="both")
    if (src.OA(x) or src.HEALTHY(x)) and (CONTROL(x) or KNOWN(x)):
        if src.OA(x) and src.HEALTHY(x):
            return
        return dict(ref="OA" if src.OA(x) else "healthy")
    if rx(r"which (?:one|group).*higher|哪(?:一)?组.*高")(x):
        return dict(intent="direction")
    if SIGNF(x):
        return dict(intent="adjusted")
    if CI(x):
        return dict(intent="interval")
    if MEASURE(x):
        return dict(intent="size")
    if (
        DONOR(x)
        and re.search(r"供者(?:编号|标识|ID)|哪些.*供者|\bwhich .*donor|donor IDs?", x, re.I)
        and not rx("只看|只保留|仅|仅限|restrict|only|limit")(x)
    ):
        return dict(check_units=True, intent="units")
    if DONOR(x) and not re.search("多少|How many", x, re.I):
        return dict(donors=True, intent="units")
    if ABSENT(x) or SUMMARY(x):
        return dict(intent="direction")


def state(a, q, h):
    if not h:
        return
    op = parse(a, q)
    if not op:
        return
    ops = [op]
    for i in range(len(h) - 1, max(-1, len(h) - 25), -1):
        turn = h[i]
        prior = turn.get("question", "")
        op = parse(a, prior)
        if op and not turn.get("reset"):
            ops.append(op)
            continue
        s = src.route(a, prior, h[:i])
        if not s:
            return
        break
    else:
        return
    # Leave the standard S300 path unchanged unless the user entered a subset
    # or an additional supported question type.
    if all(x.get("standard") for x in ops):
        return
    s.update(
        only=[],
        exclude=[],
        kind="",
        donors=False,
        invalid=False,
        zh=bool(re.search("[一-龥]", q)),
        origin=len(h),
    )
    for step in reversed(ops):
        if step.get("site_query") and s["sites"][0].lower().split()[0] not in (
            {"gingival": "gingiva", "synovial": "synovium"}.get(
                step["site_query"], step["site_query"]
            ),
        ):
            return
        if step.get("all"):
            s.update(only=[], exclude=[], kind="", donors=False)
        if step.get("gene"):
            s.update(genes=[step["gene"]], invalid=False)
        if step.get("invalid_gene"):
            s["invalid"] = True
        if step.get("only"):
            s.update(only=step["only"], exclude=[])
        if step.get("exclude"):
            s["exclude"] += step["exclude"]
        if step.get("kind"):
            s["kind"] = step["kind"]
        if step.get("donors"):
            s["donors"] = True
        if step.get("ref"):
            if step["ref"] in ("OA", "both") and s["diseases"] != ["RA"]:
                return
            s["control"] = step["ref"]
        if step.get("revisit") and s["diseases"] == ["RA"]:
            s["control"] = "both"
    if ops[0].get("check_units"):
        s["donors"] = True
    s.update(metric=ops[0].get("metric", "q"), cut=ops[0].get("cut", 0.05))
    s["intent"] = ops[0].get("intent", "direction")
    return s


def reply(a, q, h, s, online, emit):
    import rnaeffects300 as db

    zh = s["zh"]
    dx = s["diseases"][0]
    site = s["sites"][0]

    def t(c, e):
        return c if zh else e

    ref = s["control"]
    labels = {
        "OA": t("骨关节炎对照", "OA controls"),
        "healthy": t("健康对照", "Healthy controls"),
        "study": t("原研究对照", "Study controls"),
        "any": t("按研究分组", "Study-defined groups"),
        "both": t("健康与骨关节炎对照", "Healthy and OA controls"),
    }
    head = [
        a.dx[dx]["disease" if zh else "label"],
        mol.SITE_ZH.get(site, site) if zh else site,
        labels[ref],
    ]
    if s["only"]:
        head.append(", ".join(s["only"]))
    if s["exclude"]:
        head.append(t("排除 ", "Excluding ") + ", ".join(s["exclude"]))
    if s["kind"]:
        head.append("Microarray" if s["kind"] == "array" else "Bulk RNA")
    if s["donors"]:
        head.append(t("供者级", "Donor level"))
    intent = s["intent"]
    extra = {k: s[k] for k in ("only", "exclude", "kind", "control", "donors", "intent")}
    extra.update(disease=dx, site=site, shared=[], threshold=s["cut"], metric=s["metric"])
    messages = []
    records = []
    symbols = []

    def join(x):
        return ("" if zh else " ").join(x)

    if s["invalid"]:
        s["genes"] = []
        messages.append(
            t(
                "没有识别到这个基因名，请核对后再查。",
                "The requested gene symbol could not be verified. Check its spelling.",
            )
        )
    for g in s["genes"]:
        result = db.lookup(g, dx, site, "any" if ref == "both" else ref)

        def matches(r):
            return (
                (ref != "both" or r["control"] in ("healthy", "OA"))
                and (not s["only"] or r["project"] in s["only"])
                and r["project"] not in s["exclude"]
                and (not s["kind"] or r["kind"] == s["kind"])
            )

        eligible = [r for r in result["rows"] if matches(r)]
        tested = [r for r in eligible if r["effect_status"] == "tested"]
        rows = [r for r in tested if not s["donors"] or r["test_unit"] == "donors"]
        if not rows:
            if s["donors"] and tested:
                messages.append(
                    t(
                        f"{g} 剩下的 {len(tested)} 组比较按测量值检验，没有可核对的供者级结果。",
                        f"No donor-level test remains for {g}. The remaining {len(tested)} comparisons use measurements.",
                    )
                )
            elif eligible:
                messages.append(
                    t(
                        f"所选比较没有 {g} 的可用检验。",
                        f"No test result is available for {g} in the selected comparisons.",
                    )
                )
            else:
                messages.append(
                    t(
                        f"已核对目录内没有同时符合这些条件的 {g} 比较。",
                        f"No verified {g} comparison matches all of these filters.",
                    )
                )
            continue
        symbols.append(g)
        per = defaultdict(list)
        for r in rows:
            per[r["project"]].append(r)
        shared = [
            name
            for name, vals in per.items()
            if len(vals) > 1 and all(r.get("reuse") for r in vals)
        ]
        extra["shared"] = sorted(set(extra["shared"]) | set(shared))
        label = (
            lambda r: r["project"] if len(r["project"]) < 30 else "CELLxGENE " + r["project"][:8]
        )
        if s["only"] and len(s["only"]) > 1:
            missing = [name for name in s["only"] if name not in per]
            if missing:
                ids = ", ".join(missing)
                messages.append(
                    t(f"{ids} 没有符合条件的 {g} 检验。", f"No matching {g} test for {ids}.")
                )
        passed = [r for r in rows if r["q"] is not None and r["q"] < 0.05]
        n = len(rows)
        up = sum(r["effect"] > 0 for r in rows)
        down = sum(r["effect"] < 0 for r in rows)
        if intent == "interval":
            for r in rows[:4]:
                if r["lo"] is None or r["hi"] is None:
                    messages.append(
                        t(
                            f"{label(r)} 未提供 {g} 的区间。",
                            f"No interval was reported for {g} in {label(r)}.",
                        )
                    )
                    continue
                ci = f"{label(r)} · {g} {t3.effect(r)} (95% CI {t3.fmt(r['lo'])} – {t3.fmt(r['hi'])})"
                messages.append(ci + "。" if zh else ci + ".")
        elif intent == "size":
            for r in rows[:4]:
                n1, n2 = r["test_n1"], r["test_n2"]
                if r["test_unit"] == "donors":
                    if r.get("units_averaged"):
                        messages.append(
                            t(
                                f"{label(r)} 的 {r['n1']} 和 {r['n2']} 份测量按供者汇总，分别为 {n1} 和 {n2} 人。",
                                f"{label(r)} has {n1} and {n2} donors, respectively, contributing {r['n1']} and {r['n2']} measurements. The test used donor means.",
                            )
                        )
                    else:
                        messages.append(
                            t(
                                f"{label(r)} 的两组分别为 {n1}、{n2} 位供者。",
                                f"The two groups in {label(r)} contain {n1} and {n2} donors.",
                            )
                        )
                else:
                    messages.append(
                        t(
                            f"{label(r)} 有 {n1} 和 {n2} 份测量，无法确定是否为 {n1 + n2} 位不同受试者。",
                            f"{label(r)} has {n1} and {n2} measurements. We cannot establish that these represent {n1 + n2} distinct people.",
                        )
                    )
        elif intent == "units":
            ids = ", ".join(dict.fromkeys(label(r) for r in rows))
            messages.append(
                t(
                    f"{ids} 提供 {g} 供者级比较。",
                    f"{ids} provides donor-level evidence for {g}."
                    if len(per) == 1
                    else f"{ids} provide donor-level evidence for {g}.",
                )
            )
        elif intent == "reuse":
            if not shared:
                messages.append(
                    t(
                        "没有已核实的受试者对应表，不能确认是否共用供者。",
                        "Participant overlap is unknown for this selection.",
                    )
                )
        elif intent == "adjusted":
            metric = s["metric"]
            cut = s["cut"]
            selected = [r for r in rows if r[metric] is not None and r[metric] < cut]
            criterion = ("BH q" if metric == "q" else t("原始 P", "raw P")) + f" < {cut:g}"
            hits = ", ".join(
                f"{label(r)} ({r['case']}, P = {t3.fmt(r['p'])}, BH q = {t3.fmt(r['q'])})"
                for r in selected
            )
            messages.append(
                t(
                    f"{g} 有 {len(selected)}/{n} 组达到 {criterion}。",
                    f"{len(selected)} of {n} comparisons for {g} met {criterion}.",
                )
            )
            if hits:
                messages.append(hits + t("。", "."))
            if metric == "p":
                k = sum(r["q"] is not None and r["q"] < cut for r in rows)
                messages.append(
                    t(f"BH q < {cut:g} 的有 {k}/{n} 组。", f"{k} of {n} met BH q < {cut:g}.")
                )
        elif n == 1:
            r = rows[0]
            msg = (
                t(
                    f"{g} 在 {r['case'] if up else r['ref']} 组偏高",
                    f"{g} was higher in {r['case'] if up else r['ref']}",
                )
                if up or down
                else t(f"{g} 两组估计相同", f"{g} estimates were equal")
            )
            msg += f" ({t3.effect(r)}, P = {t3.fmt(r['p'])}, BH q = {t3.fmt(r['q'])})"
            if r["q"] is not None:
                msg += t(
                    "，通过校正" if passed else "，未达到校正阈值",
                    " and met BH q < 0.05" if passed else " and did not meet BH q < 0.05",
                )
            messages.append(msg + ("。" if zh else "."))
        else:
            result = t(
                f"{g} 的 {n} 组比较中，{up} 组偏高、{down} 组偏低",
                f"{g} was higher in {up} and lower in {down} of {n} comparisons",
            )
            if n > up + down:
                result += t(f"、{n - up - down} 组相同", f", with {n - up - down} tied")
            result += t(
                f"，{len(passed)} 组达到 BH q < 0.05。", f". {len(passed)} met BH q < 0.05."
            )
            messages.append(result)
        for r in rows:
            unit = t("供者", "donors") if r["test_unit"] == "donors" else t("测量", "measurements")
            text = " · ".join(
                [
                    g,
                    r["case"] + " vs " + r["ref"],
                    f"{r['test_n1']} vs {r['test_n2']} {unit}",
                    t3.effect(r),
                    r["scale"],
                    f"P = {t3.fmt(r['p'])}",
                    f"BH q = {t3.fmt(r['q'])}",
                ]
            )
            records.append(
                dict(
                    title=r["project"],
                    url=r["url"],
                    kind={"donor": "Donor model", "bulk": "Bulk RNA", "array": "Microarray"}[
                        r["kind"]
                    ],
                    finding=text,
                    stats=r,
                )
            )
    if "GSE55235" in extra["shared"]:
        messages.append(
            t(
                "两次比较共用 10 份 RA 测量。健康与 OA 是不同对照，不能把两次比较当作独立复现。",
                "Both comparisons reuse ten RA measurements, with separate healthy and OA controls. They are not independent replications.",
            )
        )
    if "GSE75890" in extra["shared"]:
        messages.append(
            t(
                "两项比较共用 8 份健康对照测量。",
                "Both comparisons reuse eight healthy control measurements.",
            )
        )
    if any(r["title"] == "GSE179285" for r in records):
        messages.append(
            t(
                "该研究混合不同肠段和炎症状态，样本未按供者合并。",
                "GSE179285 combines sites and inflammation states, without collapsing repeat biopsies by donor.",
            )
        )
    d = mol.answer(
        a,
        q,
        h,
        s,
        "rna_subset",
        307,
        False,
        emit,
        " · ".join(head) + " · " + join(messages),
        records,
        extra=dict(transcript300=extra),
    )
    if online and symbols:
        from research68 import search

        terms = symbols + [a.dx[dx]["label"], site, "transcriptomics"]
        if ref in ("both", "OA"):
            terms.append("osteoarthritis")
        if ref in ("both", "healthy"):
            terms.append("healthy")
        terms += (
            list(dict.fromkeys(r["title"] for r in records if ACCESSION.fullmatch(r["title"])))[:1]
            if s["only"]
            else []
        )
        d["literature"] = search(" ".join(terms), 5)
        for j, row in enumerate(d["literature"]["items"], 1):
            row["id"] = "W" + str(j)
    return d


def install(a):
    if getattr(a, "_rna307", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None and history and (s := state(a, question, history)):
            return reply(a, question, history, s, online, emit)
        return old(question, online, emit, history, chart)

    a.run = run
    a._rna307 = True


def build(out):
    s = (D.parents[1] / "agent_rnaeffects/public/agent65.js").read_text()
    key = "if(data.version==='HiMOAgent 300' && data.transcript300"
    assert s.count(key) == 1
    (out / "agent65.js").write_text(
        s.replace(
            key, "if(['HiMOAgent 300','HiMOAgent 307'].includes(data.version) && data.transcript300"
        )
    )
