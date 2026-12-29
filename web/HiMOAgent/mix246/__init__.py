"""Repeat a region calculation with shared label weights, from the selected section."""

from pathlib import Path
from functools import wraps
import re, subprocess

D = Path(__file__).resolve().parent
NAMES = {
    "domains": ("空间域", "spatial domain"),
    "atlas": ("最高权重图谱标签", "top atlas reference"),
    "native": ("原始标签", "original label"),
}


def intent(text):
    s = re.sub(r"[。！？,.，?；!\s]+", " ", text.lower()).strip()
    if s in (
        "哪个组贡献最大",
        "哪一组贡献最大",
        "哪个分组贡献最大",
        "哪个区域贡献最大",
        "哪个域贡献最大",
        "哪组影响最大",
        "谁贡献最大",
        "哪一组影响最大",
        "各组贡献呢",
        "which group contributes the most",
        "which group contributes most",
        "largest contribution",
        "top contributor",
        "which group has the largest contribution",
    ):
        return "largest"
    if s in (
        "哪些组共有",
        "哪些组纳入了",
        "哪些组被排除了",
        "哪些组没有纳入",
        "哪些组没纳入",
        "有多少共同组",
        "覆盖多少",
        "覆盖率呢",
        "有多少个组",
        "用了哪些组",
        "which groups are included",
        "which groups were excluded",
        "how many groups",
        "which groups overlap",
        "show group coverage",
        "what is the coverage",
    ):
        return "coverage"
    if s in (
        "匹配后呢",
        "调整后呢",
        "统一构成后呢",
        "按相同的区域构成比较 结果还一样吗",
        "统一构成后差异还在吗",
        "控制构成后呢",
        "构成相同呢",
        "组成相同还有差异吗",
        "组成一样后呢",
        "控制组成后呢",
        "同样构成下呢",
        "这能用构成差异解释吗",
        "考虑分组后呢",
        "调整后有什么变化",
        "构成一样呢",
        "考虑构成后差异还在吗",
        "加权后呢",
        "这个结果怎么理解",
        "这些差异来自组成吗",
        "what if group proportions were the same",
        "does the difference persist",
        "does it change after matching",
        "after matching",
        "compare at the same group proportions",
        "what about group composition",
        "explain the matched comparison",
    ):
        return "adjusted"


def signed(x):
    return f"{x:+.4g}" if x else "0"


def describe(t, task, zh):
    raw = t["raw_delta"]
    common = t["common_delta"]
    mix = t["equal_mix_delta"]
    factor = NAMES[t["factor"]][0 if zh else 1]
    g = t["gene"]
    n = t["labels"]
    shared = [r for r in t["rows"] if r["shared"]]
    other = [r for r in t["rows"] if not r["shared"]]

    def listed(rows):
        return ("、" if zh else ", ").join(r["label"] for r in rows[:10]) + (
            "…" if len(rows) > 10 else ""
        )

    coverage = (
        f"{t['common_n']:,}/{t['n']:,} "
        + ("和" if zh else "and")
        + f" {t['common_other']:,}/{t['other']:,}"
    )
    if zh:
        rule = f"按{factor}分组，每组在框内外各至少 {t['min_n']} 个位置。"
        covered = f"达标的 {n} 组分别覆盖框内外 {coverage} 个位置。"
        tip = "点击证据链接，展开分组表查看均值、位置数和权重。"
    else:
        rule = f"Groups use the {factor} with at least {t['min_n']} positions per side."
        covered = f"{n} shared groups cover {coverage} positions inside and outside."
        tip = "Follow the section link for means, counts and pooled weights."
    if not shared:
        msg = (
            f"{g} 的选区内外没有共同达标组，无法计算相同构成的差值。全选区减其余位置为 {signed(raw)}。"
            if zh
            else f"No group qualifies on both sides for {g}. The overall region-minus-rest difference is {signed(raw)}. A matched estimate is unavailable."
        )
        return msg, rule + " " + covered, tip
    if zh:
        sign = (
            "仍较高"
            if mix > 0 and raw > 0
            else "仍较低"
            if mix < 0 and raw < 0
            else "较高"
            if mix > 0
            else "较低"
            if mix < 0
            else "相同"
        )
        desc = (
            f"统一{factor}的比例后，选区内 {g} 平均表达{sign}，差值为 {signed(mix)}。"
            if mix
            else f"统一{factor}的比例后，框内外 {g} 平均表达相同。"
        )
        before = f"框内减框外的原始差值为 {signed(raw)}，只保留达标组时为 {signed(common)}。"
        basis = "各组权重为该组占两侧全部达标位置的比例。"
    else:
        desc = f"At the same {factor} proportions, the region-minus-rest mean difference for {g} is {signed(mix)}."
        before = f"Before weighting the difference was {signed(raw)} overall and {signed(common)} in shared groups."
        basis = "Each weight is the group's share of pooled matched positions."
    if t["n"] == t["common_n"] and t["other"] == t["common_other"]:
        before = f"加权前为 {signed(raw)}。" if zh else f"Before weighting it was {signed(raw)}."
    answer = desc + ("" if zh else " ") + before
    if task == "largest" and all(row["delta"] == 0 for row in shared):
        return (
            (
                "所有达标组的组内差均为零。"
                if zh
                else "All shared groups have zero within-group differences."
            ),
            rule + " " + covered,
            tip,
        )
    if task == "largest":
        x = max(shared, key=lambda x: abs(x["pooled_weight"] * x["delta"]))
        value = signed(x["pooled_weight"] * x["delta"])
        answer = (
            f"对 {g} 加权差值贡献的绝对值最大的是 {x['label']}，贡献为 {value}（组内差 {signed(x['delta'])} × 权重 {x['pooled_weight']:.3%}）。"
            if zh
            else f"{x['label']} has the largest absolute contribution for {g}, {value} (difference {signed(x['delta'])} × weight {x['pooled_weight']:.3%})."
        )
        basis += " " + desc + " " + before
    if task == "coverage":
        answer = (
            covered
            + (" 纳入 " if zh else " Included groups are ")
            + listed(shared)
            + ("。" if zh else ".")
        )
        if other:
            answer += (
                (" 未纳入 " if zh else " Excluded groups are ")
                + listed(other)
                + ("。" if zh else ".")
            )
        covered = desc + " " + before
    return answer, " ".join((rule, covered, basis)), tip


def answer(sp, q, history, chart):
    import region240 as region, strata241

    factor = chart.get("factor")
    min_n = chart.get("min_n")
    view = {k: v for k, v in chart.items() if k not in ("factor", "min_n")}
    if not isinstance(factor, str) or factor not in NAMES or min_n not in ("1", "5", "10", "25"):
        raise ValueError("Reselect the comparison on this section.")
    if factor == "native" and not region.context(sp, view)["native"]:
        raise ValueError("No original labels on this map.")
    task = intent(q)
    zh = bool(re.search("[一-鿿]", q))
    query = ("解释当前选区" if zh else "Explain this view") if task else q
    ret = region.reply(sp, query, history, view)
    if not ret:
        return
    current = dict(ret["chart"], factor=factor, min_n=min_n)
    ret["chart"] = current
    ret["version"] = "HiMOAgent 246"
    label = NAMES[factor][0 if zh else 1]
    url = ret["view71"]["url"] + "&within=" + factor + "&min_n=" + min_n
    title = ret["view71"]["label"] + " · " + label + " · n ≥ " + min_n
    ret["view71"].update(url=url, label=title)
    ret["memory"]["topic"] = title
    if not ret["records"]:
        return ret
    rec = ret["records"][0]
    rec.update(url=url, title=title)
    result = ret["result"]
    ev = result["evidence"][0]
    ev.update(url=url, label=title)
    if not task and region.parse(q)[0] in ("inference", "detected"):
        return ret
    t = strata241.summarize(sp, current)
    if (
        rec["stats"]["inside"] != t["n"]
        or rec["stats"]["outside"] != t["other"]
        or abs(rec["stats"]["difference"] - t["raw_delta"]) > 1e-8
    ):
        raise ValueError("Reopen the selected section.")
    msg, proof, tip = describe(t, task, zh)
    proof += (
        " 均值包括零值，按每万计数取 log1p。"
        if zh
        else " Means include zeros on the log1p per 10,000 scale."
    )
    rec["stats"]["matched"] = {k: v for k, v in t.items() if k != "rows"}
    rec["finding"] = ev["text"] = proof
    result.update(answer=msg, next=tip)
    return ret


def install(agent):
    import spatial_service30 as sp

    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            isinstance(chart, dict)
            and chart.get("kind") == "region"
            and ("factor" in chart or "min_n" in chart)
        ):
            result = answer(sp, question, history, chart)
            if result:
                return result
            chart = None
        return old(question, online, emit, history, chart)

    agent.run = run


def server_patch(src, once):
    key = "import latency190\nlatency190.install(assistant65)"
    return once(src, key, "import mix246\nmix246.install(assistant65)\n" + key)


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    def make(name, pairs):
        src = Path((assets or {}).get(name, D / "inputs" / name)).read_text()
        for a, b in pairs:
            if src.count(a) != 1:
                raise ValueError(a)
            src = src.replace(a, b)
        subprocess.run(["node", "--check"], input=src, text=True, check=True)
        (out / name).write_text(src)

    make("chat66.js", [("region:'id box gene'", "region:'id box gene factor min_n'")])
    make(
        "spatial30.js",
        [
            (
                "   let turn=0\n   function link241",
                """   let turn=0
   function present241(factor){
     if(!host.isConnected||!section.capture246)return
     section.capture246(factor,factor?min.value:'',factor?select.selectedOptions[0].textContent:'')
   }
   function link241""",
            ),
            (
                "     const path=link241(factor)",
                "     present241('')\n     const path=link241(factor)",
            ),
            (
                "       const note=factor==='atlas'",
                "       present241(factor)\n       const note=factor==='atlas'",
            ),
            (
                "       window.View71?.set(holder,view240,id+' · '+r.gene+' · '+fmt(r.region)+' '+m.unit,()=>serial===s&&holder.isConnected)",
                """       const cap246=id+' · '+r.gene+' · '+fmt(r.region)+' '+m.unit
       const valid246=()=>serial===s&&holder.isConnected
       holder.capture246=(factor,min_n,label)=>{
          if(!valid246())return
          const selected=factor?{...view240,factor,min_n}:view240
          window.View71?.set(holder,selected,cap246+(factor?' · '+label+' · n ≥ '+min_n:''),valid246)
       }
       holder.capture246('')""",
            ),
        ],
    )
