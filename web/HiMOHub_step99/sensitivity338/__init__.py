"""Sensitivity of verified RNA results to omitting a registered source."""

from pathlib import Path
from functools import wraps
import re
import leave338, subset307
from subset307 import mol

D = Path(__file__).resolve().parent
QUERY = re.compile(r"""(?ix)逐(?:一|个|项|家|次)(?:排除|去掉|剔除|移除|留出|删掉)(?:每个|各个|每项|一个|一项)?(?:研究|来源|项目|队列)|
    每次(?:排除|去掉|剔除|移除|留出|删掉)(?:一项|一个)?(?:研究|来源|项目|队列)|
    哪(?:个|项)(?:研究|来源|项目|队列)(?:决定|驱动|影响最大)|是否依赖(?:某个|一个|单个|单一|某项|一项)(?:来源|研究|项目|队列)|
    结论稳健吗|结果稳健吗|稳健性如何|留一(?:法|研究|来源)|逐来源(?:排除|复核)|
    \b(?:leave[-\s]one[-\s](?:(?:study|source|cohort|project)[-\s])?out|
    (?:omit(?:ting)?|drop(?:ping)?|remov(?:e|ing)|exclud(?:e|ing))\s+(?:one|each)\s+(?:study|source|cohort|project)(?:\s+at\s+a\s+time)?|
    (?:depend\w*\s+on|driven\s+by)\s+(?:a\s+|one\s+)?single\s+(?:study|source|cohort|project)|
    which\s+(?:study|source|cohort|project)\s+(?:drives|matters\s+most)|(?:is|are)\s+(?:this|these|it|they|the\s+results?)\s+robust)\b""")


def requested(q):
    if not isinstance(q, str) or len(q) > 320 or not QUERY.search(q):
        return False
    if subset307.BLOCK(q) or re.search(
        r"(?i)(?:配对|细胞|蛋白|临床|疗法|干预|归一化|阈值|供者逐一|单个供者|[<>≤≥=]|\b(?:leave.one.donor|treatments?|patient.level|cutoff|normalization|drug|therapy|cells?)\b)",
        q,
    ):
        return False
    from research68 import blocked

    return not blocked(q)


def scope(s, records):
    # Reapply the server-side filters before looking up missing or untestable genes.
    import rnaeffects300 as db

    ref = s["control"]
    design = (s["diseases"][0], s["sites"][0], "any" if ref == "both" else ref)
    rows = []
    for g in s["genes"]:
        for r in db.lookup(g, *design)["rows"]:
            if ref == "both" and r["control"] not in ("healthy", "OA"):
                continue
            if s.get("donors") and r["test_unit"] != "donors":
                continue
            if s.get("only") and r["project"] not in s["only"]:
                continue
            if r["project"] in s.get("exclude", []):
                continue
            if s.get("kind") and r["kind"] != s["kind"]:
                continue
            rows.append(r)
    valid = [r for r in rows if r["effect_status"] == "tested"]
    if valid != [x["stats"] for x in records]:
        return []
    return leave338.review(rows)


def explain(r, zh):
    def t(c, e):
        return c if zh else e

    g = r["gene"]
    b = r["baseline"]
    m = b["sources"]
    n = b["comparisons"]
    ties = b["ties"]
    if m < 2:
        if m == 1:
            return t(
                f"{g} 只有一个可用来源，移除后没有剩余比较。",
                f"{g} has only one tested source. Omitting it leaves no comparison.",
            )
        return t(
            f"{g} 在当前范围没有可用检验。", f"No test was available for {g} in this selection."
        )
    pieces = [
        t(
            f"{g} 的 {m} 个登记来源共 {n} 组比较，{b['up']} 组偏高，{b['down']} 组偏低"
            + (f"，{ties} 组相同" if ties else "")
            + "。",
            f"{g} has {n} comparisons from {m} sources, with {b['up']} higher and {b['down']} lower"
            + (f" and {ties} tied" if ties else "")
            + ".",
        )
    ]

    def name(items):
        return ", ".join(o["label"] for o in items)

    if b["direction"] in ("higher", "lower"):
        pieces.append(
            t(
                "逐一排除任一来源后，其余比较仍同向。",
                "The direction is consistent after each omission.",
            )
        )
    else:
        uniform = [o for o in r["omissions"] if o["remaining"]["direction"] in ("higher", "lower")]
        if not uniform:
            pieces.append(
                t("逐一排除后仍未见一致方向。", "No single omission yields a uniform direction.")
            )
        elif len(uniform) == 1:
            item = uniform[0]
            positive = item["remaining"]["direction"] == "higher"
            pieces.append(
                t(
                    f"仅移除 {item['label']} 后，其余比较才全部"
                    + ("偏高。" if positive else "偏低。"),
                    f"Only after omitting {item['label']} are the remaining estimates all "
                    + ("higher." if positive else "lower."),
                )
            )
        else:
            pieces.append(
                t("移除不同来源可改变方向判断。", "Direction depends on the source omitted.")
            )
    if b["mixed_sources"]:
        pieces.append(
            t(
                f"{b['mixed_sources']} 个来源内部有相反方向。",
                "Within one source, estimates point in opposite directions."
                if b["mixed_sources"] == 1
                else f"{b['mixed_sources']} sources contain both directions.",
            )
        )
    if b["bh_sources"] == 1:
        driver = name(o for o in r["omissions"] if o["remaining"]["bh"] == 0)
        pieces.append(
            t(
                f"{b['bh']} 组 BH q < 0.05 均来自 {driver}，去掉该来源后为 0 组。",
                f"The only comparison meeting BH q < 0.05 came from {driver}."
                if b["bh"] == 1
                else f"All {b['bh']} results with BH q < 0.05 came from {driver}. None remain after its omission.",
            )
        )
    elif b["bh_sources"] == 0:
        pieces.append(t("没有比较达到 BH q < 0.05。", "No comparison met BH q < 0.05."))
    else:
        k = b["bh_sources"]
        pieces.append(
            t(
                f"{k} 个来源至少有一组 BH q < 0.05，排除任一来源后最少还剩 {k - 1} 个。",
                f"{k} sources have at least one result with BH q < 0.05. At least {k - 1} remain after each omission.",
            )
        )
    if r["untested"]:
        pieces.append(
            t(
                f"另有 {r['untested']} 组无可用检验。",
                f"{r['untested']} additional contrasts lacked a test.",
            )
        )
    return ("" if zh else " ").join(pieces)


def install(agent):
    if getattr(agent, "_review338", False):
        return
    prev_parse = subset307.parse
    previous = mol.answer

    @wraps(prev_parse)
    def parse(a, q):
        if (
            requested(q)
            and len(q) <= 120
            and not (subset307.RESET(q) or subset307.ACCESSION.search(q))
        ):
            entities = a.route(q)
            if not (
                entities["genes"]
                or entities["accessions"]
                or entities["programs"]
                or entities["diseases"]
                or entities["populations"]
                or subset307.FILTERS(q)
                or subset307.CONTROL(q)
                or subset307.DONOR(q)
            ):
                return dict(intent="sensitivity")
        return prev_parse(a, q)

    @wraps(previous)
    def answer(
        a, q, h, s, mode, version, online, emit, txt, records, follow="", nextstep="", extra=None
    ):
        if version in (300, 307) and extra and extra.get("transcript300") and records:
            explicit = s.get("intent") == "sensitivity" or requested(q)
            rev = scope(s, records)
            if rev and (explicit or any(r["baseline"]["sources"] >= 2 for r in rev)):
                extra["review338"] = dict(explicit=bool(explicit), reports=rev)
                if explicit:
                    zh = s["zh"]
                    prefix = txt.rsplit(" · ", 1)[0]
                    txt = prefix + " · " + ("" if zh else " ").join(explain(r, zh) for r in rev)
                    # Repeated comparison units remain available in the source table.
                    if any(r["baseline"]["comparisons"] > r["baseline"]["sources"] for r in rev):
                        txt += (
                            "同一来源的比较一并排除。"
                            if zh
                            else " Comparisons from the same source are removed together."
                        )
        return previous(
            a, q, h, s, mode, version, online, emit, txt, records, follow, nextstep, extra
        )

    mol.answer = answer
    subset307.parse = parse
    agent._review338 = True


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import sensitivity338\nsensitivity338.install(assistant65)\n" + at)


def build(out):
    src = (D.parents[1] / "HiMOHub_step336/public/agent65.js").read_text()
    k = "         facts.replaceChildren(list)\n       }\n     }\n     bindOverview90"
    assert src.count(k) == 1
    (out / "agent65.js").write_text(src.replace(k, (D / "review.js").read_text() + k))
