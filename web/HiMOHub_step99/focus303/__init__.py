"""Explain public, already-loaded matrix rows from the stored comparison snapshot."""

from pathlib import Path
from functools import wraps
from math import isfinite
from urllib.parse import urlencode
import re

D = Path(__file__).resolve().parent
EXACT = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,38}")
ASK = re.compile(r"""(?ix)(?:explain\s+(?:this\s+)?(?:view|plot|gene|probe|result)|
(?:is\s+(?:it|this)(?:\s+still)?\s+significant|are\s+(?:these|they)\s+significant)(?:\s+after\s+(?:BH\s+)?correction)?|
did\s+(?:it|they)\s+pass|how\s+many\s+probes|what\s+does\s+(?:this|it)\s+mean|
(?:show\s+)?(?:confidence\s+intervals?|effect\s+sizes?|[pq]\s*values?)|
(?:它|它们|这些|这几个探针|这三个探针|这个结果|这个基因|这个探针|这个点|这项)?(?:通过校正了吗|显著吗|有意义吗|有差异吗|通过了吗|校正后呢|显著不显著|表达量如何|是上调吗|是下调吗|怎么看|怎么解释|怎么解读|说明什么|结果如何|是哪个组更高|有几个探针|效应值是多少|[pPqQ]值(?:多少|呢)|有几个显著|置信区间呢)|
解读这张图|解释这个结果)[.。!?？ \t]*""")


def pretty(x):
    if x is None:
        return "—"
    if x and float(f"{x:.3g}") == 0.05 and x != 0.05:
        return f"{x:.7g}"
    return f"{x:.3g}"


def answer(reg, q, v, history):
    import answers74 as old

    if not isinstance(q, str) or len(q) > 120 or not ASK.fullmatch(q.strip()):
        return
    if not v.get("feature74"):
        return
    if set(v) != {"kind", "feature74", "token", "library", "source", "metric", "cutoff"} or not all(
        isinstance(s, str) and len(s) <= 40 for s in v.values()
    ):
        raise ValueError
    token = v["token"]
    g = v["feature74"]
    if not old.TOKEN.fullmatch(token) or v["source"] and not old.TOKEN.fullmatch(v["source"]):
        raise ValueError
    if v["library"] and v["library"] not in old.LIBRARIES:
        raise ValueError
    if not EXACT.fullmatch(g):
        return
    if not re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", v["cutoff"]):
        raise ValueError
    cut = float(v["cutoff"])
    if v["metric"] not in ("p", "q") or not 0 < cut <= 1:
        raise ValueError
    zh = bool(re.search("[一-龥]", q))

    def t(c, e):
        return c if zh else e

    item = reg.get(token)
    if not item:
        return old.expired(zh, v, history)
    m = item.meta
    if not m or item.key[0] != "matrix" or m.get("feature") not in ("gene", "probe"):
        return
    if m.get("tally", {}).get("token") and not m.get("subset"):
        return
    names = item.names.split("\n")
    aliases = item.aliases.split("\n") if item.aliases else []
    hit = [
        i
        for i, name in enumerate(names)
        if name.upper() == g.upper() or aliases and aliases[i].upper() == g.upper()
    ]
    if not hit:
        d = old.pack(
            zh,
            v,
            history,
            "",
            m["url"],
            [],
            t(
                "当前表中没有这个标识，请重新选择。",
                "This identifier is absent from the current table. Select a listed row.",
            ),
            "",
        )
        d["result"]["mode"] = "no_match"
        del d["view71"]
        return d
    project = m["project"].split("/")[-1]
    url = m["url"] + "&" + urlencode(dict(find74=g, color72=v["metric"], cut72=v["cutoff"]))
    rows = []
    active = "P" if v["metric"] == "p" else "BH q"

    def group_label(s):
        if s in ("responder", "non_responder"):
            return {
                "responder": t("应答者", "responders"),
                "non_responder": t("未应答者", "nonresponders"),
            }[s]
        return s.replace("_", " ")

    first, second = group_label(m["group1"]), group_label(m["group2"])
    for i in hit:
        e, p, bh, lo, hi = [float(x) if isfinite(x) else None for x in item.data[i, :5]]
        stat = dict(
            project=project,
            feature=names[i],
            gene=aliases[i] if aliases else names[i],
            group1=m["group1"],
            group2=m["group2"],
            method=m["method"],
            unit=m["unit"],
            group_n1=m["n1"],
            group_n2=m["n2"],
            scale=m["scale"],
            effect=e,
            p=p,
            q=bh,
            lo=lo,
            hi=hi,
            global_tests=m["total"],
            selected_rows=m["size"],
            metric=v["metric"],
            threshold=cut,
            limited=bool(m["subset"]),
        )
        desc = (
            f"Δ {pretty(e)}"
            + (f" (95% CI {pretty(lo)} – {pretty(hi)})" if lo != None and hi != None else "")
            + f" · P = {pretty(p)} · BH q = {pretty(bh)}"
        )
        rows.append(
            dict(
                id="D" + str(len(rows) + 1),
                title=names[i],
                kind=m["feature"],
                finding=desc,
                stats=stat,
                url=url,
            )
        )
    n = len(rows)
    lead = f"{project} · {first} − {second} · {g}"
    if n == 1:
        s = rows[0]["stats"]
        e = s["effect"]
        direction = (
            t("两组点估计相同", "equal estimates")
            if e == 0
            else t(
                f"{first if e > 0 else second} 组较高", f"higher in {first if e > 0 else second}"
            )
            if e is not None
            else t("无可用效应", "effect unavailable")
        )
        msg = t(f"{lead}，{direction}。", f"{lead} was {direction}.")
        if s["p"] is not None and s["q"] is not None:
            if s["q"] < cut:
                msg += t(f" 达到 BH q < {cut:g}。", f" It met BH q < {cut:g}.")
            elif s["p"] < cut:
                msg += t(
                    f" 原始 P < {cut:g}，BH 校正后未达到该阈值。",
                    f" Raw P was below {cut:g}. The BH-adjusted value did not meet that cutoff.",
                )
            else:
                msg += t(f" 未达到 {active} < {cut:g}。", f" It did not meet {active} < {cut:g}.")
    else:

        def count(k):
            return sum(r["stats"][k] is not None and r["stats"][k] < cut for r in rows)

        noun = t("探针", "probes") if aliases else t("行", "rows")
        msg = t(
            f"{lead} 匹配 {n} 个{noun}，{count('p')} 个达到 P < {cut:g}，{count('q')} 个达到 BH q < {cut:g}。",
            f"{lead} matched {n} {noun}. {count('p')} met P < {cut:g} and {count('q')} met BH q < {cut:g}.",
        )
    scale = t("原始表达单位", "original units") if "original units" in m["scale"] else m["scale"]
    msg += t(
        f" 效应以{scale}表示，校正范围为 {m['total']:,} 项检验。",
        f" Effects use {scale}. BH adjustment covers {m['total']:,} tests.",
    )
    d = old.pack(
        zh, v, history, project + " · " + g, url, rows, msg, "", rows[0]["stats"]["gene"] or ""
    )
    d.update(version="HiMOAgent 303", focus303=dict(features=n))
    return d


def install(agent, reg):
    if getattr(agent, "_focus303", False):
        return
    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "comparison" and chart.get("feature74"):
            result = answer(reg, question, chart, history)
            if result:
                return result
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._focus303 = True


def matrix(s):
    point = "       markers.repaint?.()"
    assert s.count(point) == 1
    add = """
       const exact=match?.name||''
       let name=''
       if(match&&/^[a-z0-9][a-z0-9_.-]{0,38}$/i.test(exact)){
         if(z.level==='gene'&&match.rows.every(r=>key(r.gene)===key(exact)))name=exact
         if(z.level==='probe'&&match.rows.every(r=>[key(r.feature),key(r.gene)].includes(key(exact))))name=exact
       }
       if(!name&&match?.rows.length===1){
         const r=match.rows[0]
         const label=z.level==='gene'?r.gene:z.level==='probe'?r.feature:''
         if(label&&/^[a-z0-9][a-z0-9_.-]{0,38}$/i.test(label)&&ids.get(key(label))?.rows.length===1)name=label
       }
       root.dispatchEvent(new CustomEvent('lookup74',{bubbles:true,detail:name}))"""
    return s.replace(point, point + add)


def build(out):
    f = D.parents[1] / "HiMOHub_step302/public/matrix44.js"
    (out / "matrix44.js").write_text(matrix(f.read_text()))
