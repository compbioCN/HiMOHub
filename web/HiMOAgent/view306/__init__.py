"""Give the actual selected gene's estimates and direction before the row evidence."""

from functools import wraps
import re
from focus303 import answer, pretty

ASK = re.compile(r"""(?ix)(?:
    (?:它|它们|这个基因|这个探针|这几个探针|这三个探针|这些探针|各探针)?(?:哪(?:一)?组(?:的表达(?:量)?)?(?:更|较)?高|方向(?:是否|都)?一致吗|有几个(?:上调|下调)|差多少|差异多大|效应(?:量|值)?(?:和|及)?(?:区间)?(?:是多少|呢)?|置信区间(?:是多少|呢)?|(?:原始\s*)?p\s*值?(?:和|及|与|、|\s+and\s+)(?:BH\s*)?q\s*值?(?:是多少|呢)?|校正后(?:还)?显著吗)
   |(?:which\s+(?:group|arm)\s+(?:is|was|has)\s+(?:it\s+)?higher(?:\s+in)?|do\s+(?:the\s+)?probes\s+agree|(?:are\s+)?(?:the\s+)?directions?\s+consistent|how\s+(?:large|big)\s+(?:is|was)\s+the\s+(?:effect|difference)|(?:show\s+(?:me\s+)?(?:the\s+)?|what\s+(?:is|are)\s+(?:the\s+)?)?(?:(?:95\s*%\s*)?(?:CI|confidence\s+intervals?)|(?:raw\s+)?p(?:\s*values?)?\s*(?:and|vs|/)\s*(?:BH\s*)?q(?:\s*values?)?))
    )[.。!?？ \t]*""")


def compact(x, cut):
    if x is None:
        return "—"
    # Do not round an adjusted result to the same number as the chosen cutoff.
    if x != cut and float(pretty(x)) == cut:
        return next(
            (format(x, f".{n}g") for n in range(4, 18) if float(format(x, f".{n}g")) != cut),
            repr(x),
        )
    return pretty(x)


def describe(d):
    zh = d["scope"]["zh"]

    def t(c, e):
        return c if zh else e

    records = d["records"]
    row = records[0]["stats"]

    def group(s):
        return {
            "responder": t("应答者", "responders"),
            "non_responder": t("未应答者", "nonresponders"),
        }.get(s, s.replace("_", " "))

    first, second = group(row["group1"]), group(row["group2"])
    scale = (
        t("原始表达单位", "original units") if "original units" in row["scale"] else row["scale"]
    )
    tag = d["chart"]["feature74"]
    cut = row["threshold"]
    n = len(records)
    if n == 1:
        g = row["gene"] if row["gene"] and row["gene"].upper() != tag.upper() else ""
        if g:
            tag += f" ({g})"
        e = row["effect"]
        high = first if e and e > 0 else second
        if e is None:
            lead = t("效应不可用", "effect unavailable")
        elif e == 0:
            lead = t("两组点估计相同", "the two estimates are equal")
        else:
            lead = t(
                f"{high}组较高" if re.search("[一-龥]", high) else f"{high} 组较高",
                f"higher in {high}",
            )
        text = f"{row['project']} · {tag} · {lead}" + t("。", ". ")
        text += f"{first} − {second} · Δ {pretty(e)}"
        if row["lo"] is not None and row["hi"] is not None:
            text += f" (95% CI {pretty(row['lo'])} to {pretty(row['hi'])})"
        p, q = row["p"], row["q"]
        text += f" · P = {compact(p, cut)} · BH q = {compact(q, cut)}"
        if q is not None:
            yes = q < cut
            text += t(
                f"，{'达到' if yes else '未达到'} BH q < {cut:g}。",
                f". {'Met' if yes else 'Did not meet'} BH q < {cut:g}.",
            )
        else:
            text += t("。", ".")
        text += t(
            f" 单位为{scale}，校正范围为 {row['global_tests']:,} 项检验。",
            f" Scale · {scale}. BH adjustment covers {row['global_tests']:,} tests.",
        )
    else:
        text = d["result"]["answer"]
        vals = [r["stats"]["effect"] for r in records if r["stats"]["effect"] is not None]
        pos = sum(e > 0 for e in vals)
        neg = sum(e < 0 for e in vals)
        eq = len(vals) - pos - neg
        if pos == n or neg == n:
            which = first if pos else second
            label = t(
                f"{n} 个效应方向一致，均在 {which} 组较高。",
                f"All {n} estimates are higher in {which}.",
            )
        else:
            opts = [
                t(f"{first} 组较高 {pos} 个", f"{pos} higher in {first}"),
                t(f"{second} 组较高 {neg} 个", f"{neg} higher in {second}"),
            ]
            if eq:
                opts.append(t(f"{eq} 个相等", f"{eq} equal"))
            if len(vals) != n:
                opts.append(t(f"{n - len(vals)} 个无估计", f"{n - len(vals)} unavailable"))
            label = t("，".join(opts) + "。", ", ".join(opts) + ".")
        text = text.replace(
            t(" 效应以", " Effects use"), " " + label + t(" 效应以", " Effects use"), 1
        )
    d["result"]["answer"] = text
    return d


def install(a, reg):
    if getattr(a, "_selected306", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            isinstance(chart, dict)
            and chart.get("kind") == "comparison"
            and chart.get("feature74")
            and isinstance(question, str)
            and len(question) <= 120
        ):
            if ASK.fullmatch(question.strip()):
                prompt = "解释这个结果" if re.search("[一-龥]", question) else "Explain this view."
                data = answer(reg, prompt, chart, history)
                if data:
                    return describe(data) if data.get("focus303") else data
        data = old(question, online, emit, history, chart)
        if isinstance(data, dict) and data.get("focus303") and data.get("records"):
            return describe(data)
        return data

    a.run = run
    a._selected306 = True
