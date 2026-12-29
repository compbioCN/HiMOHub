"""Local follow-ups for the S304 biopsy comparisons and their own organ controls."""

from functools import wraps
from pathlib import Path
import re
import subset307, transcript300 as t3, focus303
from . import routing as rt, index310 as db
from .index310 import lookup, PROJECT

D = Path(__file__).resolve().parent
ZH = {
    "sigmoid colon": "乙状结肠",
    "ascending/descending colon": "升降结肠合并",
    "terminal ileum": "回肠末端",
    "inflamed": "发炎",
    "uninflamed": "未发炎",
    "colon": "全结肠",
    "ileum": "全回肠",
    "original": "原器官比较",
    "all": "所有批次",
    "shared": "共同批次",
}


def region(row, zh):
    x = row["segment"] or row["tissue"]
    return ZH[x] if zh else (x if row["segment"] else "whole " + x)


def batch(row, zh):
    b = row["batches"]
    return (
        ZH[b]
        if zh
        else {"shared": "shared batches", "all": "all batches", "original": "original comparison"}[
            b
        ]
    )


def scope(s):
    return {k: s[k] for k in ("gene", "dx", "organ", "region", "status", "batches", "reverse")}


def source(chart, reg):
    # Bind to a live, storage-backed gene-level comparison and confirm its values.
    if (
        not isinstance(chart, dict)
        or chart.get("kind") != "comparison"
        or not chart.get("feature74")
    ):
        return
    token = chart.get("token")
    if not isinstance(token, str) or not re.fullmatch("[0-9a-f]{32}", token):
        return
    item = reg.get(token)
    if not item or item.key[0] != "matrix":
        return
    m = item.meta
    if (
        not m
        or m.get("project", "").split("/")[-1] != PROJECT
        or m.get("feature") != "gene"
        or m.get("total") != 19185
        or m.get("unit") != "measurements"
        or m.get("paired")
        or m.get("collapsed")
    ):
        return
    g = db.symbol(chart["feature74"])
    if not g:
        return
    for k in db._catalog()[2]:
        if (
            k["field"] != m.get("group_field")
            or k["scale"] != m.get("scale")
            or {k["first"], k["second"]} != {m["group1"], m["group2"]}
        ):
            continue
        rev = k["first"] != m["group1"]
        if (m["n1"], m["n2"]) != ((k["n2"], k["n1"]) if rev else (k["n1"], k["n2"])):
            return
        return rt.from_row(k, g, rev)


def rows(s):
    return lookup(
        s["gene"],
        s["dx"],
        s["organ"],
        region=s["region"],
        status=s["status"],
        batches=s["batches"],
        reverse=s["reverse"],
    )


def verified(d, s):
    if not d or not d.get("focus303") or len(d.get("records", ())) != 1:
        return
    z = d["records"][0]["stats"]
    candidates = rows(s)
    if len(candidates) == 1 and all(
        z.get(k) == candidates[0][k] for k in ("effect", "lo", "hi", "p", "q")
    ):
        return candidates[0]


def explain(d, s):
    row = verified(d, s)
    if not row:
        return d
    zh = d["scope"]["zh"]
    label = region(row, zh) + " · " + batch(row, zh)
    counts = f"{row['n1']} vs {row['n2']}"
    intro = (
        f"{label}，{counts} 份测量。" if zh else f"{label.capitalize()}, {counts} measurements. "
    )
    if row["batches"] == "shared":
        intro += (
            "两组均有取材的批次合并计算，未配对。"
            if zh
            else "Batches represented in both groups are pooled without pairing. "
        )
    if row["batches"] == "original":
        intro += (
            "该比较合并了发炎和未发炎活检。"
            if zh
            else "This comparison pools inflamed and uninflamed biopsies. "
        )
    d["result"]["answer"] = intro + d["result"]["answer"]
    d["records"][0]["stats"].update(
        field=row["field"],
        segment=row["segment"],
        batches=row["batches"],
        common_batches=row["common_batches"],
    )
    d["colon310"] = scope(s)
    return d


def reply(a, q, h, s, online, emit, chart):
    zh = bool(re.search("[一-龥]", q))

    def t(c, e):
        return c if zh else e

    dx = s["dx"]
    site = s["organ"].capitalize()
    g = db.symbol(s["gene"])
    ctx = dict(
        genes=[g] if g else [],
        diseases=[dx],
        sites=[site],
        accessions=[PROJECT],
        zh=zh,
        origin=len(h) if not s.get("fresh") else 0,
    )
    error = s.get("error")
    if s.get("studies"):
        if dx == "UC" and site == "Colon" and g:
            # The S300 query may include other studies that have no segment annotations.
            ctx.update(
                accessions=[],
                control="healthy",
                donors=False,
                only=[],
                exclude=[],
                kind="",
                invalid=False,
                intent="adjusted" if s.get("cut") else "direction",
                metric=s.get("metric", "q"),
                cut=s.get("cut", 0.05),
            )
            return subset307.reply(a, q, h, ctx, online, emit)
        error = "all"
    result = [] if error else rows(s)
    messages = []
    records = []
    if not result:
        if not g:
            why = t(
                "这个基因名未在该表达表中精确匹配。",
                "No exact gene match in this expression table.",
            )
        elif error == "donors":
            why = t(
                "未提供可靠供者编号，无法给出供者级或配对检验。",
                "Donor identifiers are unavailable. There is no donor-level or paired test.",
            )
        elif error == "status":
            why = t(
                "现有分层各自比较未发炎对照，未直接检验发炎与未发炎病例的差异。",
                "Each stratum uses uninflamed controls. There is no direct test between inflamed and uninflamed cases.",
            )
        elif error == "site":
            why = t(
                "此处可核对的是升结肠与降结肠合并组，没有单一结肠段的该项比较。",
                "The ascending and descending colon were pooled. This comparison is unavailable for a single segment.",
            )
        elif error == "broad":
            why = t(
                "原器官比较不支持同时限定炎症状态或共同批次。请选择具体肠段。",
                "The original organ comparison pools inflammation states and batches. Select a specific segment to restrict it.",
            )
        elif error == "all":
            why = t(
                "此肠段的证据只核对了该项目，不能代表所有研究。",
                "Only this project has been checked here. A cross-study comparison is unavailable in this scope.",
            )
        else:
            why = t(
                "该部位与炎症状态没有对应的分层比较。",
                "No comparison is available for this disease, site and inflammation state.",
            )
        messages.append(" · ".join(v for v in (PROJECT, dx, g, why) if v))
    else:
        metric = s.get("metric", "q")
        cut = s.get("cut", 0.05)
        criterion = (t("原始 P", "raw P") if metric == "p" else "BH q") + f" < {cut:g}"
        tag = region(result[0], zh) + " · " + batch(result[0], zh)
        messages.append(f"{PROJECT} · {g} · {tag}" + t("。", "."))
        for row in result:
            e = row["effect"]
            n = f"{row['n1']} vs {row['n2']}"
            name = row["disease"] + (
                " " + (ZH[row["status"]] if zh else row["status"]) if row["status"] else ""
            )
            ctrl = (
                t("未发炎对照", "uninflamed controls")
                if row["segment"]
                else t("健康对照", "healthy controls")
            )
            x, y = (ctrl, name) if row["reverse"] else (name, ctrl)
            effect = (
                t("较高", "higher")
                if e > 0
                else t("较低", "lower")
                if e < 0
                else t("相同", "equal")
            )
            passed = row[metric] < cut
            row.update(metric=metric, threshold=cut, passed=passed)
            row["url"] += f"&color72={metric}&cut72={cut:g}"
            ci = f"95% CI {t3.fmt(row['lo'])} – {t3.fmt(row['hi'])}"
            stat = f"Δ {e:+.4g}, {ci}, P = {t3.fmt(row['p'])}, BH q = {t3.fmt(row['q'])}"
            mark = (t("达到 ", "met ") if passed else t("未达到 ", "did not meet ")) + criterion
            if metric == "p":
                mark += (
                    t("，BH 校正后也达到该阈值", " and met the same cutoff after BH adjustment")
                    if row["q"] < cut
                    else t(
                        "，BH 校正后未达到该阈值",
                        " and did not meet that cutoff after BH adjustment",
                    )
                )
            messages.append(
                t(
                    f"{x}与{y}相比表达{effect}（{n} 份测量，{stat}），{mark}。",
                    f"Expression was {effect} in {x} vs {y} ({n} measurements, {stat}) and {mark}.",
                )
            )
            finding = f"{g} · {tag} · {row['case']} vs {row['ref']} · {n} measurements · {stat} · {row['scale']} · BH {row['bh_tests']:,}"
            records.append(
                dict(
                    kind="Microarray",
                    title=PROJECT + " · " + row["field"],
                    finding=finding,
                    url=row["url"],
                    stats=row,
                )
            )
        if s["batches"] == "shared":
            messages.append(
                t(
                    "仅合并两组都有测量的批次，未做批次校正或供者配对。",
                    "Only batches represented in both groups were pooled, without adjustment or donor pairing.",
                )
            )
        if s["batches"] == "original":
            counts = {
                ("UC", "colon"): (23, 32),
                ("CD", "colon"): (14, 72),
                ("CD", "ileum"): (33, 49),
            }
            u, v = counts[dx, s["organ"]]
            messages.append(
                t(
                    f"病例合并 {u} 份发炎、{v} 份未发炎活检。",
                    f"Cases pool {u} inflamed and {v} uninflamed biopsies.",
                )
            )
        if dx == "CD" and s["organ"] == "colon" and s["batches"] != "original" and not s["status"]:
            messages.append(
                t(
                    "本肠段仅有未发炎病例的可核对比较。",
                    "Only uninflamed cases have a verified comparison in this segment.",
                )
            )
        if len(result) > 1:
            messages.append(
                t(
                    "两项比较复用同一对照组，未直接比较两类病例。",
                    "Both comparisons reuse controls and do not test the two case groups against each other.",
                )
            )
        if s.get("units"):
            messages.insert(
                0,
                t(
                    "没有可靠供者编号，无法识别独立人数或配对样本。",
                    "Donor identifiers are unavailable, so unique participant counts and paired biopsies cannot be established.",
                ),
            )
        messages.append(
            t(
                "Δ 为原始单位，每项对比按 19,185 个基因校正。",
                "Δ uses original units. BH covers 19,185 genes per contrast.",
            )
        )
    extra = dict(
        colon310=scope(s),
        transcript300=dict(disease=dx, site=site, control="healthy", only=[PROJECT], kind="array"),
    )
    if chart:
        extra.update(chart=chart)
    d = t3.mol.answer(
        a,
        q,
        h,
        ctx,
        "biopsy RNA",
        310,
        False,
        emit,
        t("", " ").join(messages),
        records,
        extra=extra,
    )
    if online and result:
        from research68 import search

        d["literature"] = search(
            " ".join(
                [g, a.dx[dx]["label"], result[0]["segment"] or site, "transcriptomics", PROJECT]
            ),
            5,
        )
        for j, item in enumerate(d["literature"]["items"], 1):
            item["id"] = "W" + str(j)
    return d


def install(a, reg):
    """Install after focus303, view306 and subset307, before latency190."""
    if getattr(a, "_colon310", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        def fallback():
            return old(question, online, emit, history, chart)

        if not isinstance(question, str) or len(question) > 220:
            return fallback()
        if chart is not None:
            anchor = source(chart, reg)
            if not anchor:
                return fallback()
            if re.match(r"(?i)^explain\b|^解读这张图|^解释这个结果", question.strip()):
                return explain(fallback(), anchor)
            s = rt.state(a, question, history, anchor)
            if (
                s
                and scope(s) == scope(anchor)
                and not (s.get("error") or s.get("studies") or s.get("units") or s.get("cut"))
            ):
                d = fallback()
                if d.get("focus303"):
                    return explain(d, anchor)
                if not s.get("stats"):
                    return d
            if s:
                proof = focus303.answer(reg, "Explain this view.", chart, history)
                if not verified(proof, anchor):
                    return fallback()
                return reply(a, question, history, s, online, emit, chart)
            return explain(fallback(), anchor)
        # A broad query belongs to transcript300 / subset307 unless it selects
        # this exact project or requests a biopsy restriction.
        if (
            not history
            and not rt.request.search(question)
            and not (
                any(z.search(question) for z in rt.segments.values()) or rt.status.search(question)
            )
        ):
            return fallback()
        if s := rt.state(a, question, history):
            return reply(a, question, history, s, online, emit, None)
        return fallback()

    a.run = run
    a._colon310 = True


def agent(js):
    tag = "['HiMOAgent 300','HiMOAgent 307'].includes(data.version) && data.transcript300"
    out = tag.replace("'HiMOAgent 307'", "'HiMOAgent 307','HiMOAgent 310'")
    if js.count(out) == 1:
        return js
    if js.count(tag) != 1:
        raise ValueError("Expected the S307 RNA result renderer.")
    return js.replace(tag, out)


def build(out, src):
    (Path(out) / "agent65.js").write_text(agent(Path(src).read_text()))
