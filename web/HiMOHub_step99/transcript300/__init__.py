"""Reproduce gene-level study results without averaging across incompatible designs."""

from functools import wraps
from pathlib import Path
import re
import rna297 as src
from rna297 import mol

D = Path(__file__).resolve().parent
FOLLOW = re.compile(r"""(?ix)(?:请|帮我|再|那|这些研究|这些比较|这些结果|各项研究|这些队列|其他队列|那么|那其他队列|其他研究|其他研究的|其他队列的|总体|在其他研究中|这几个研究|这几项|各个队列|这些研究的|这几个队列的|其余研究|这种情况下|只看|还有|仅看|仅保留|只保留|只要|我想看|改为|换成|改成|换为|仍然|还是|比较|显示|两种对照|在这些项目中|在这些研究中|and\s+|what\s+about\s+|how\s+about\s+|show\s+|keep\s+|compare\s+|restrict\s+to\s+|only\s+|use\s+|are\s+|is\s+|do\s+|how\s+many\s+|the\s+|[\s，,])*
    (方向一致|方向相同|方向是否一致|结果一致|一致|同向|方向|效应方向|样本重复|有重复样本|共用样本|有样本重叠|能算独立验证|可以独立验证|哪些有统计学意义|显著|显著性|校正后|校正后显著|通过校正|哪些通过校正|有几个显著|有几个通过校正|实际差异|差异|结果|P值|q值|供者模型|供者级|供者级比较|供者级结果|全部研究|全部比较|全部组学层级|健康对照|健康人作对照|健康人|骨关节炎对照|骨关节炎作对照|OA对照|研究对照|对照都看|健康人和骨关节炎两种对照|一起看|都看|transcript\s+levels|donor\s+(?:models?|level|results?)|donor-level(?:\s+results)?|all\s+(?:studies|comparisons)|healthy(?:\s+controls?)?|OA(?:\s+controls?)?|osteoarthritis(?:\s+controls?)?|both\s+controls?|study\s+controls?|the\s+other\s+studies|directions?\s+(?:agree|consistent)|they\s+(?:consistent|independent|significant)|adjusted\s+(?:P|q)\s*values?|results\s+(?:consistent|significant)|after\s+correction|pass\s+correction|shared\s+samples?|FDR|BH\s+q|[Pq]\s*values?)
    (?:一样|吗|的|呢|如何|情况|怎么样|有什么结果|的数据|的研究|的比较|的结果|\s+only|\s+instead|\s+across\s+studies|\s+after\s+correction|[\s？?。.！!])*
""")
BOTH = mol.rx(r"两种对照|对照都看|both controls?|健康人和骨关节炎")
DONORS = mol.rx(r"供者|\bdonor")
STUDY = mol.rx(r"研究对照|\bstudy control")
ALL = mol.rx(r"全部研究|全部比较|all studies|all comparisons")


def follow(q):
    return isinstance(q, str) and 0 < len(q) <= 78 and bool(FOLLOW.fullmatch(q.strip()))


def resolve(agent, q, h):
    if not isinstance(q, str) or len(q) > 320:
        return
    if h and follow(q):
        tail = [q]
        for i in range(len(h) - 1, max(-1, len(h) - 25), -1):
            t = h[i].get("question", "")
            if not follow(t) or h[i].get("reset"):
                state = src.route(agent, t, h[:i])
                if not state:
                    return
                break
            tail.append(t)
        else:
            return
        # Do not inherit a restriction across a new topic, chart or accession.
        for t in reversed(tail):
            if BOTH(t):
                if state["diseases"] != ["RA"]:
                    return
                state["control"] = "both"
            elif src.OA(t):
                if state["diseases"] != ["RA"]:
                    return
                state["control"] = "OA"
            elif src.HEALTHY(t):
                state["control"] = "healthy"
            elif STUDY(t):
                state["control"] = "study"
            if DONORS(t):
                state["donors"] = True
            if ALL(t):
                state["donors"] = False
        state.update(origin=len(h), zh=bool(re.search("[一-龥]", q)))
        return state
    return src.route(agent, q, h)


def fmt(x):
    if x is None:
        return "—"
    if x < 0.05 and float(f"{x:.3g}") >= 0.05:
        return str(x)
    return f"{x:.3g}"


def effect(r):
    return ("log₂FC " if r["kind"] == "donor" else "Δ ") + f"{r['effect']:+.3g}"


def dispatch(agent, q, h, s, online, emit):
    import rnaeffects300 as db

    dx, site = s["diseases"][0], s["sites"][0]
    zh = s["zh"]
    control = s["control"]

    def t(c, e):
        return c if zh else e

    def join(vals):
        return ("" if zh else " ").join(vals)

    labels = {
        "OA": t("骨关节炎对照", "OA controls"),
        "healthy": t("健康对照", "Healthy controls"),
        "study": t("原研究对照", "Study controls"),
        "any": t("按各研究分组", "Study-defined groups"),
        "both": t("健康与骨关节炎对照", "Healthy and OA controls"),
    }
    prefix = " · ".join(
        [
            agent.dx[dx]["disease" if zh else "label"],
            mol.SITE_ZH.get(site, site) if zh else site,
            labels[control],
        ]
    )
    messages = []
    records = []
    reuse = set()
    seen = {}
    for g in s["genes"]:
        data = db.lookup(g, dx, site, "any" if control == "both" else control)
        if data["status"] == "unsupported":
            return
        rows = [
            r
            for r in data["rows"]
            if r["effect_status"] == "tested"
            and (control != "both" or r["control"] in ("OA", "healthy"))
            and (not s.get("donors") or r["test_unit"] == "donors")
        ]
        if not rows:
            messages.append(
                t(
                    f"{g} 没有匹配该条件的可用检验。",
                    f"No verified test matches these filters for {g}.",
                )
            )
            continue
        n = len(rows)
        nup = sum(r["effect"] > 0 for r in rows)
        ndown = sum(r["effect"] < 0 for r in rows)
        nstudies = len({r["project"] for r in rows})
        passed = [r for r in rows if r["q"] is not None and r["q"] < 0.05]
        numq = sum(r["q"] is not None for r in rows)
        if n == 1:
            r = rows[0]
            unit = (
                t("位供者", "donors") if r["test_unit"] == "donors" else t("份测量", "measurements")
            )
            size = f"{r['test_n1']} vs {r['test_n2']}"
            scale = (
                ""
                if r["kind"] == "donor"
                else " "
                + (
                    t("原始单位", "original units")
                    if "original units" in r["scale"]
                    else r["scale"]
                )
            )
            stats = f"{effect(r)}{scale}, P = {fmt(r['p'])}, BH q = {fmt(r['q'])}"
            label = r["project"] if len(r["project"]) < 30 else t("供者模型", "Donor model")
            sig = t("达到", "met") if passed else t("未达到", "did not meet")
            messages.append(
                t(
                    f"{label} 中 {g}（{size} {unit}）{stats}"
                    + (f"，{sig}校正阈值。" if numq else "。"),
                    f"{label} ({size} {unit}) gave {stats} for {g}"
                    + (f" and {sig} the BH q < 0.05 threshold." if numq else "."),
                )
            )
        else:
            direction = (
                t("全部偏高", "higher in every comparison")
                if nup == n
                else t("全部偏低", "lower in every comparison")
                if ndown == n
                else t(f"，{nup} 项偏高，{ndown} 项偏低", f"higher in {nup} and lower in {ndown}")
            )
            if nup + ndown < n:
                direction += t(f"，{n - nup - ndown} 项无差异", f", with {n - nup - ndown} tied")
            amount = f"{nstudies} 项研究的 {n} 组比较" if nstudies != n else f"{n} 项研究"
            message = t(
                f"{g} 在 {amount}中{direction}。",
                f"{g} was {direction} ({n} comparisons from {nstudies} "
                + ("studies" if nstudies > 1 else "study")
                + ").",
            )
            if numq:
                if passed:
                    message += t(
                        f"{len(passed)}/{numq} 组达到 BH q < 0.05。",
                        f" {len(passed)} of {numq} met BH q < 0.05.",
                    )
                elif numq == n:
                    message += t("均未通过 BH q < 0.05 阈值。", " None met BH q < 0.05.")
                else:
                    message += t(
                        f"有 q 值的 {numq} 组均未通过校正。",
                        f" None of the {numq} comparisons with q values met BH q < 0.05.",
                    )
            if len(passed) == 1 and len(passed) < n:
                r = passed[0]
                name = r["project"] if len(r["project"]) < 30 else t("供者模型", "Donor model")
                message += t(
                    f" 达标的是 {name} 中的 {r['case']}（q = {fmt(r['q'])}）。",
                    f" This was {r['case']} in {name} (q = {fmt(r['q'])}).",
                )
            if len(s["genes"]) == 1:
                single = [r for r in rows if r["kind"] == "donor"]
                if len(single) == 1:
                    r = single[0]
                    name = r["project"] if len(r["project"]) < 30 else t("供者模型", "Donor model")
                    message += f" {name} ({r['test_n1']} vs {r['test_n2']}) {effect(r)}, P = {fmt(r['p'])}, BH q = {fmt(r['q'])}."
            messages.append(message)
        for r in rows:
            if r.get("reuse"):
                key = (g, r["project"])
                seen.setdefault(key, set()).add((r["case"], r["ref"]))
                if len(seen[key]) > 1:
                    reuse.add(r["project"])
            name = r["project"]
            unit = t("供者", "donors") if r["test_unit"] == "donors" else t("测量", "measurements")
            size = f"{r['test_n1']} vs {r['test_n2']} {unit}"
            if r.get("units_averaged"):
                size += t(
                    f"（{r['n1']} vs {r['n2']} 份测量）", f" ({r['n1']} vs {r['n2']} measurements)"
                )
            msg = " · ".join(
                [
                    g,
                    r["case"] + " vs " + r["ref"],
                    size,
                    effect(r),
                    r["scale"],
                    f"P = {fmt(r['p'])}",
                    f"BH q = {fmt(r['q'])}",
                ]
            )
            kind = {
                "donor": t("供者模型", "Donor model"),
                "bulk": "Bulk RNA",
                "array": "Microarray",
            }[r["kind"]]
            records.append(dict(title=name, url=r["url"], kind=kind, finding=msg, stats=r))
    if any(
        r["title"] == "GSE179285" and r["stats"]["case"] == "Ulcerative colitis" for r in records
    ):
        messages.append(
            t(
                "GSE179285 的 UC 组含 23 份发炎、32 份未发炎活检。比较混合不同肠段，重复取材未按人合并。",
                "GSE179285 combines 23 inflamed and 32 uninflamed UC biopsies across colon sites. This sample-level contrast does not account for repeated sampling.",
            )
        )
    if len(records) > 1 and all(r["stats"]["test_unit"] == "measurements" for r in records):
        messages.append(
            t(
                "各组数量为测量数，供者对应关系未知。",
                "Counts refer to measurements. Donor linkage is unknown.",
            )
        )
    if (
        s.get("donors")
        and control == "both"
        and not all(any(x["stats"]["control"] == k for x in records) for k in ("OA", "healthy"))
    ):
        available = {x["stats"]["control"] for x in records}
        for k in ("OA", "healthy"):
            if k not in available:
                messages.append(
                    t(f"暂无{labels[k]}的供者检验。", f" No donor test with {labels[k]}.")
                )
    if "GSE55235" in reuse:
        messages.append(
            t(
                "GSE55235 的两种对照共用同一组 10 份 RA 测量。",
                "The two GSE55235 contrasts reuse the same ten RA measurements.",
            )
        )
    if "GSE75890" in reuse:
        messages.append(
            t(
                "GSE75890 的两组比较共用 8 份健康对照测量。",
                "The GSE75890 contrasts share eight healthy control measurements.",
            )
        )
    text = prefix + " · " + join(messages)
    extra = dict(
        transcript300=dict(
            disease=dx,
            site=site,
            control=control,
            donors=s.get("donors", False),
            shared=sorted(reuse),
        )
    )
    d = mol.answer(agent, q, h, s, "rna_comparisons", 300, False, emit, text, records, extra=extra)
    if online:
        from research68 import search

        terms = s["genes"] + [agent.dx[dx]["label"], site, "transcriptomics"]
        if control in ("OA", "both"):
            terms.append("osteoarthritis")
        if control in ("healthy", "both"):
            terms.extend(["healthy", "controls"])
        d["literature"] = search(" ".join(terms), 5)
        for i, row in enumerate(d["literature"]["items"], 1):
            row["id"] = "W" + str(i)
    return d


def install(agent):
    if getattr(agent, "_transcript300", False):
        return
    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None and (s := resolve(agent, question, history or ())):
            out = dispatch(agent, question, history or (), s, online, emit)
            if out:
                return out
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._transcript300 = True


def build(out):
    src = (D.parents[1] / "HiMOHub_step297/public/agent65.js").read_text()
    point = "     bindOverview90(root,data,zh)"
    assert src.count(point) == 1
    (out / "agent65.js").write_text(src.replace(point, (D / "results.js").read_text() + point))
