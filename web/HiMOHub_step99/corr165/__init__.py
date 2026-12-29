"""Sensitivity of Pearson correlations between means of publicly indexed projects."""

from collections import defaultdict
from math import fsum, sqrt
from urllib.parse import urlsplit, parse_qsl
import re
import tasks159


def display(value):
    return str(value) if 0.9995 <= abs(value) < 1 or 0 < abs(value) < 0.0005 else f"{value:.3f}"


ASK = re.compile(
    r"(?:(?:请|帮我)?(?:逐个|逐一|依次)?(?:去掉|剔除|排除)(?:单个|一个|每个|任一)?(?:来源|队列|项目|研究)(?:后|后呢|后还相关吗|后还稳定吗)?|(?:哪个|哪些)(?:来源|研究|项目|队列)(?:影响|对相关性影响|对结果影响)最大|(?:相关性|这个结果|结果)(?:稳健|稳定)吗|(?:which|what) (?:study|project|source|cohort) (?:has the most influence|matters most|drives (?:this|it|the correlation)|is most influential)|(?:is (?:it|this|the correlation) (?:robust|stable))|leave[- ]one[- ](?:source|study|project)[- ]out)",
    re.I,
)


def estimate(points):
    if len(points) < 5:
        return None
    xs = [r["x"] for r in points]
    ys = [r["y"] for r in points]
    n = len(xs)
    ax = fsum(xs) / n
    ay = fsum(ys) / n
    xx = fsum((x - ax) ** 2 for x in xs)
    yy = fsum((y - ay) ** 2 for y in ys)
    if min(xx, yy) <= 1e-12:
        return None
    xy = fsum((x - ax) * (y - ay) for x, y in zip(xs, ys))
    return round(xy / sqrt(xx * yy), 6)


def make(b, record):
    address = urlsplit(record["url"])
    if address.path != "/gene" or address.netloc or address.scheme:
        return
    kw = dict(parse_qsl(address.query))
    if kw.get("view") != "corr" or len(kw.get("gene", "").split(",")) != 2:
        return
    output = b.corr(kw)
    points = output["points"]
    if (
        len(points) != record["n"]
        or len(output["rows"]) != 1
        or output["rows"][0]["r"] != record["r"]
    ):
        return
    r = record["r"]
    sources = defaultdict(list)
    for p in points:
        sources[b.source[p["id"]]].append(p)
    groups = []
    for source, removed in sources.items():
        data = [p for p in points if b.source[p["id"]] != source]
        score = estimate(data)
        members = [
            [p["id"], b.ROWS[b.S[p["id"]]["idx"]]["project"], p["x"], p["y"]] for p in removed
        ]
        groups.append(dict(source=source, members=members, r=score, n=len(data)))
    groups.sort(key=lambda row: (-abs(row["r"] - r) if row["r"] is not None else 1, row["source"]))
    scores = [v["r"] for v in groups if v["r"] is not None]
    return dict(
        groups=groups,
        condition=record["title"],
        url=record["url"],
        n=len(points),
        r=r,
        measured_first=output["projects"],
        genes=kw["gene"].split(","),
        lineage=kw.get("lineage", ""),
        available=len(scores),
        low=min(scores, default=None),
        high=max(scores, default=None),
    )


def summary(x, zh):
    n = len(x["groups"])
    m = x["available"]
    if not m:
        return (
            "逐一剔除来源后，没有一组保留至少 5 个可比项目且两个基因均有足够变异。"
            if zh
            else "No omission retained at least 5 projects with variation in both genes."
        )
    lo, hi = display(x["low"]), display(x["high"])
    first = x["groups"][0]
    names = ", ".join(tasks159.short(p, i) for i, p, _, _ in first["members"])
    a = display(x["r"])
    b = display(first["r"])
    if zh:
        lines = [f"逐一剔除 {n} 个来源，{m} 次可计算，Pearson r 为 {lo} 至 {hi}。"]
        if abs(first["r"] - x["r"]) > 0:
            lines.append(f"剔除 {names} 所在来源后变化最大，r 从 {a} 变为 {b}。")
    else:
        lines = [f"Pearson r ranged from {lo} to {hi} in {m} of {n} single-source checks."]
        if abs(first["r"] - x["r"]) > 0:
            lines.append(
                f"Removing the source containing {names} had the largest effect (r from {a} to {b})."
            )
    return " ".join(lines)


def install(agent, engine):
    if getattr(agent, "_corr165", False):
        return
    prev = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if online or chart is not None:
            return prev(question, online, emit, history, chart)
        follow = None
        # A source request does not change which genes, tissue or population were selected.
        # Preserve indices so explicit turn references keep working.
        if any(
            isinstance(t, dict)
            and ASK.fullmatch(str(t.get("question", "")).strip().rstrip("。？！.!?"))
            for t in history[-100:]
        ):
            trial = [
                dict(t, question="Which studies?")
                if isinstance(t, dict)
                and not t.get("reset")
                and ASK.fullmatch(str(t.get("question", "")).strip().rstrip("。？！.!?"))
                else t
                for t in history
            ]
            active = tasks159.follow(agent, engine, "Which studies?", trial)
            if active and active[0] == "corr":
                history = trial
        if (
            history
            and isinstance(question, str)
            and ASK.fullmatch(question.strip().rstrip("。？！.!?"))
        ):
            zh = bool(re.search("[一-龥]", question))
            follow = tasks159.follow(
                agent, engine, "哪些研究支持这个结论？" if zh else "Which studies?", history
            )
            if follow and follow[0] != "corr":
                follow = None
        if follow:
            kind, p, origin, branch, sources = follow
            d = tasks159.render(agent, p, kind, question, history, origin, branch, sources)
            d["version"] = "HiMOAgent 165"
        else:
            d = prev(question, online, emit, history, chart)
        rec = [
            v
            for v in d.get("records", [])
            if v.get("kind") == "Coexpression"
            and v.get("unit") == "projects"
            and v.get("r") is not None
        ]
        if len(rec) != 1 or rec[0]["id"] not in d["result"].get("ids", []):
            return d
        info = make(agent.b, rec[0])
        if info:
            info["summary"] = summary(info, d["scope"]["zh"])
            d["corr165"] = info
            if follow:
                d["result"]["answer"] = (
                    info["condition"] + " · " + " / ".join(info["genes"]) + " · " + info["summary"]
                )
        return d

    agent.run = run
    agent._corr165 = True
