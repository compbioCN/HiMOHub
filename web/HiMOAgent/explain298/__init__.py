"""Explanations tied to a verified, publicly accessible spatial review row."""

from functools import wraps
from pathlib import Path
from datetime import datetime, timezone
import re
from atlas298 import verify

D = Path(__file__).resolve().parent

QUESTIONS = {
    "Explain this section": "summary",
    "解读这张切片": "summary",
    "Why is this section included or excluded?": "eligibility",
    "这张切片为什么纳入或排除？": "eligibility",
    "How is this section colored?": "scale",
    "这张切片的色标如何确定？": "scale",
}


def describe(record, mode, zh):
    def t(c, e):
        return c if zh else e

    c = record["current"]
    r = record["reference"]
    k = record["comparison"]
    g = record["gene"]
    scale = record["scale"]
    units = record["position_unit"]
    a, b = k["groups"]
    A = a["top_reference"]
    B = b["top_reference"]
    num = c["positive"]
    den = c["positions"]
    m = k["minimum_per_side"]
    prev = k["previous_minimum_per_side"]
    pieces = []
    if mode == "summary":
        pieces.append(
            t(
                f"{c['id']} 有 {num:,}/{den:,} 个位置检出 {g}（{num / den:.1%}）。",
                f"{g} was detected at {num:,} of {den:,} {units} in {c['id']} ({num / den:.1%}).",
            )
        )
        if record["rendering"]["sampled"]:
            pieces.append(
                t(
                    "统计覆盖整张切片，图中仅抽样显示。",
                    "Counts cover the whole section. The map shows a sample.",
                )
            )
    if mode in ("summary", "eligibility"):
        na = a["n"]
        nb = b["n"]
        if k["eligible"]:
            delta = k["delta"]
            pieces.append(
                t(
                    f"以 {A} 和 {B} 为最高权重参考的空间位置分别有 {na:,} 和 {nb:,} 个，均达到每侧 {m} 个的要求。",
                    f"{A} and {B} are the top references at {na:,} and {nb:,} {units}, respectively. Both meet the minimum of {m}.",
                )
            )
            if mode == "summary":
                pieces.append(
                    t(
                        f"{g} 平均表达差（{A} − {B}）为 {delta:+.3g}（{record['measure']}）。",
                        f"The mean {g} difference ({A} − {B}) is {delta:+.3g} ({record['measure']}).",
                    )
                )
        else:
            why = "、" if zh else " and "
            misses = why.join(
                t(
                    f"{v['top_reference']} 侧有 {v['n']:,} 个，缺 {m - v['n']} 个",
                    f"{v['top_reference']} has {v['n']:,} (short by {m - v['n']})",
                )
                for v in (a, b)
                if v["n"] < m
            )
            pieces.append(
                t(
                    f"每侧至少需 {m} 个位置。{misses}，本切片不参与组间比较。",
                    f"Each side needs at least {m} {units}. {misses}. This section is excluded from the contrast.",
                )
            )
        if mode == "eligibility":
            if prev is not None:
                pieces.append(
                    t(
                        f"门槛从 {prev} 改为 {m} 后，{k['n_sections']} 张切片中的入选数从 {k['n_previous']} 变为 {k['n_eligible']}。",
                        f"Changing the minimum from {prev} to {m} changed eligibility from {k['n_previous']} to {k['n_eligible']} of {k['n_sections']} sections.",
                    )
                )
            else:
                pieces.append(
                    t(
                        f"当前有 {k['n_eligible']}/{k['n_sections']} 张切片达标。",
                        f"{k['n_eligible']} of {k['n_sections']} sections meet this minimum.",
                    )
                )
            pieces.append(
                t(
                    "两组按空间位置上权重最高的图谱参考划分。",
                    "Groups use the highest-weight atlas reference at each position.",
                )
            )
    if mode == "scale":
        if r:
            pieces.append(
                t(
                    f"色标锁定至 {r['id']}，上限为该切片 {r['positive']:,} 个阳性位置的第 98 百分位数（{scale['upper_limit']:.4g}）。",
                    f"The scale is locked to {r['id']}. The upper limit ({scale['upper_limit']:.4g}) is the 98th percentile across its {r['positive']:,} positive {units}.",
                )
            )
            if scale["reference_status"] == "below minimum":
                pieces.append(
                    t(
                        "参考切片未达到比较门槛，仍可作为配色参考。",
                        "The reference falls below the comparison minimum but still sets the colors.",
                    )
                )
            if scale["reference_status"] == "outside filter":
                pieces.append(
                    t(
                        "参考切片在本次筛选范围外，仅用于配色。",
                        "The reference sits outside the filter and only sets the colors.",
                    )
                )
            if num and c["id"] != r["id"]:
                pieces.append(
                    t(
                        f"本切片自身的阳性第 98 百分位数为 {c['positive_p98']:.4g}。",
                        f"This section’s own positive 98th percentile is {c['positive_p98']:.4g}.",
                    )
                )
        elif num:
            pieces.append(
                t(
                    f"色标上限 {c['positive_p98']:.4g} 取本切片全部 {num:,} 个阳性位置的第 98 百分位数，峰值为 {c['peak']:.4g}。",
                    f"The upper limit ({c['positive_p98']:.4g}) is the 98th percentile across all {num:,} positive {units} in this section. The peak is {c['peak']:.4g}.",
                )
            )
        if not num:
            pieces.append(
                t(
                    f"本切片未检出 {g}，无法提供阳性色标。",
                    f"There is no positive {g} value here to define a local scale.",
                )
            )
        elif c["peak"] > scale["upper_limit"]:
            pieces.append(
                t(
                    "超过上限的位置显示为同一深色，原始数值不变。",
                    "Values above the limit share the darkest color. Expression values are unchanged.",
                )
            )
    return ("" if zh else " ").join(pieces)


def respond(sp, q, v):
    zh = bool(re.search("[一-龥]", str(q)))
    mode = QUESTIONS.get(q) if isinstance(q, str) else None
    d = dict(
        version="HiMOAgent 298",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(zh=zh, genes=[], diseases=[], programs=[], populations=[]),
        records=[],
        memory=dict(topic="Spatial section", available=0, intent="chart", reset=True),
        trace=[],
        literature=dict(status="off", items=[]),
        result=dict(
            mode="no_match",
            answer="请重新打开切片再解读。" if zh else "Reopen the selected section and try again.",
            next="",
            evidence=[],
            ids=[],
        ),
    )
    if not mode:
        return d
    try:
        data = verify(sp, v)
    except ValueError:
        return d
    msg = describe(data, mode, zh)
    title = " · ".join([data["gene"], data["current"]["id"], data["current"]["condition"]])
    url = data["review_url"]
    ev = dict(id="V1", title=title, kind="Spatial RNA section", url=url, finding=msg, stats=data)
    d.update(
        records=[ev],
        chart=dict(v),
        view71=dict(url=url, label=title),
        trace=[dict(role="Spatial section", status="ok", count=1)],
        review298=mode,
    )
    d["scope"]["genes"] = [data["gene"]]
    d["result"].update(
        mode="records",
        answer=msg,
        evidence=[dict(id="V1", label=title, text=msg, url=url)],
        ids=["V1"],
    )
    return d


def install(agent):
    if getattr(agent, "_review298", False):
        return
    import spatial_service30 as sp

    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "review":
            return respond(sp, question, chart)
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._review298 = True


def build(out):
    src = (D.parents[1] / "spatial_browser/public/spatial30.js").read_text()

    def after(point, js):
        nonlocal src
        assert src.count(point) == 1
        src = src.replace(point, point + "\n" + js)

    after("     const save290=el('[data-export290]')", (D / "review.js").read_text())
    after("       fallback.value=link", "       clear298()")
    after("       save290.onclick=null", "       dialog.scrollTop=0;explain298.disabled=true")
    after("         ready283(positive)", "         explain298.disabled=false")
    (out / "spatial30.js").write_text(src)
