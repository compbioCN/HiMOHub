"""Cross-sectional remission and treatment-failure response results across biopsy sites."""

from functools import wraps
from pathlib import Path
import re
import focus303
import transcript300 as t
from .index import PROJECT, lookup, SITES
from . import route

D = Path(__file__).resolve().parent


def signed(x):
    return ("+" if x > 0 else "") + t.fmt(x)


def reply(a, q, h, s, online, emit, chart):
    zh = bool(re.search("[一-龥]", q))

    def tr(c, e):
        return c if zh else e

    data = lookup(s.gene, s.reverse)
    gene = data["gene"]
    over = data["overlap"]
    rows = [r for r in data["rows"] if r["site"] in s.sites]
    loc = {
        "all": tr("全范围", "All sites"),
        "colon": tr("结肠", "Colon"),
        "ileum": tr("回肠末端", "Terminal ileum"),
    }
    cases = tr("应答者（缓解）", "responders (remission)")
    refs = tr("未应答者（治疗失败）", "nonresponders (treatment failure)")
    if s.reverse:
        cases, refs = refs, cases
    ctx = dict(
        genes=[gene] if rows else [],
        diseases=["CD"],
        sites=[k.capitalize() for k in s.sites if k != "all"],
        accessions=[PROJECT],
        zh=zh,
        origin=0 if route.begin(route.parse(q) or {}) else len(h),
    )
    choice = dict(gene=gene, reverse=s.reverse, sites=list(s.sites), overlap=over)
    extra = dict(
        donors321=choice,
        transcript300=dict(
            disease="CD", site="Intestine", control="response", only=[PROJECT], kind="array"
        ),
    )
    if chart:
        extra["chart"] = chart
    messages = []
    records = []
    if not rows:
        messages.append(
            tr(
                f"{PROJECT} 未找到 {gene} 的精确基因映射，无法评价其表达差异或供者重叠。",
                f"{PROJECT} has no exact mapped row for {gene}. Expression and donor overlap cannot be assessed.",
            )
        )
    else:
        messages.append(f"{PROJECT} · {gene} · {cases} − {refs}" + tr("。", "."))
        tested = [r for r in rows if r["effect_status"] == "tested"]
        if tested and len(rows) > 1:
            up = sum(r["effect"] > 0 for r in tested)
            down = sum(r["effect"] < 0 for r in tested)
            n = len(tested)
            subject = tr(
                "未应答者" if s.reverse else "应答者",
                "nonresponders" if s.reverse else "responders",
            )
            if up == n or down == n:
                side = tr("较高", "higher") if up else tr("较低", "lower")
                locations = tr("、", ", ").join(loc[r["site"]] for r in tested)
                sign = tr("均" if n > 1 else "", "")
                messages.append(
                    tr(
                        f"{subject}在{locations}的表达估计值{sign}{side}。",
                        f"Expression estimates were {side} in {subject} ({locations.lower()}).",
                    )
                )
            else:
                messages.append(
                    tr(
                        f"{subject}在 {up} 项中较高、{down} 项中较低。",
                        f"Expression estimates in {subject} were higher in {up} comparisons and lower in {down}.",
                    )
                )
            passed = [loc[r["site"]] for r in tested if r["p"] < 0.05]
            bh = [loc[r["site"]] for r in tested if r["q"] < 0.05]
            if passed:
                labels = tr("、", ", ").join(passed)
                messages.append(
                    tr(f"{labels}的原始 P < 0.05。", f"Raw P < 0.05 for {labels.lower()}.")
                )
            if not bh:
                messages.append(tr("没有一项达到 BH q < 0.05。", "None met BH q < 0.05."))
            else:
                labels = tr("、", ", ").join(bh)
                messages.append(
                    tr(f"{labels}达到 BH q < 0.05。", f"BH q < 0.05 for {labels.lower()}.")
                )
        missing = [loc[r["site"]] for r in rows if r["effect_status"] != "tested"]
        if missing:
            messages.append(
                tr(
                    "、".join(missing) + "不满足检验条件，仅显示观测人数。",
                    ", ".join(missing)
                    + " could not be tested. Counts show observation coverage only.",
                )
            )
        if len(rows) == 1:
            row = rows[0]
            label = loc[row["site"]]
            n1, n2 = row["observed_n1"], row["observed_n2"]
            msg = tr(
                f"{label}有值供者编码 {n1} 对 {n2} 个，分组总数为 {row['design_n1']} 对 {row['design_n2']} 个",
                f"{label} had {n1} vs {n2} donor codes with measurements, from groups of {row['design_n1']} vs {row['design_n2']}",
            )
            if tested:
                msg += f" (Δ {signed(row['effect'])}, 95% CI {t.fmt(row['lo'])} – {t.fmt(row['hi'])}, P = {t.fmt(row['p'])}, BH q = {t.fmt(row['q'])})"
            messages.append(msg + tr("。", "."))
        else:
            one, other = over["observed_overlap1"], over["observed_overlap2"]
            total, shared = over["observed_union"], over["observed_overlap"]
            messages.append(
                tr(
                    f"43 个供者编码中有 {total} 个测得该基因，{shared} 个在两处均有值（按组别顺序 {one}、{other} 个）。",
                    f"{total} of 43 donor codes had measurements. {shared} contributed at both sites ({one} and {other} by group).",
                )
            )
            if "all" in s.sites:
                messages.append(
                    tr(
                        "全范围按供者合并同一研究的活检，这些结果不能当作独立验证。",
                        "The pooled result averages biopsies per donor from this same study. These are not independent replications.",
                    )
                )
            elif shared:
                messages.append(
                    tr(
                        "两处复用部分供者，不能视为独立复现。",
                        "The sites share donors and cannot establish independent replication.",
                    )
                )
            else:
                messages.append(
                    tr(
                        "该基因的有效观测没有交集，两个部位仍来自同一研究。",
                        "No donor had usable measurements at both sites for this gene. Both sites belong to the same study.",
                    )
                )
        messages.append(
            tr(
                "分组反映非生物制剂标准治疗下的横断面状态，未检验治疗前后变化。",
                "These cross-sectional groups under non-biologic standard care do not measure changes over time.",
            )
        )
        for row in rows:
            text = f"{row['case']} − {row['ref']} · {row['observed_n1']} vs {row['observed_n2']} observed donor codes"
            if row["effect_status"] == "tested":
                text += f" · Δ {signed(row['effect'])} · 95% CI {t.fmt(row['lo'])} – {t.fmt(row['hi'])} · P = {t.fmt(row['p'])} · BH q = {t.fmt(row['q'])} ({row['bh_tests']:,} tests)"
            else:
                text += " · not tested"
            records.append(
                dict(
                    title=f"{PROJECT} · {loc[row['site']]}",
                    kind="Microarray",
                    url=row["url"],
                    finding=text,
                    stats=row,
                )
            )
    d = t.mol.answer(
        a,
        q,
        h,
        ctx,
        "response by site",
        321,
        False,
        emit,
        tr("", " ").join(messages),
        records,
        extra=extra,
    )
    if online and rows:
        from research68 import search

        d["literature"] = search(
            " ".join([gene, "Crohn disease remission intestinal biopsies", PROJECT]), 5
        )
        for j, item in enumerate(d["literature"]["items"], 1):
            item["id"] = "W" + str(j)
    return d


def install(a, reg):
    if getattr(a, "_donors321", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        def fallback():
            return old(question, online, emit, history, chart)

        if not isinstance(question, str) or len(question) > 192:
            return fallback()
        anchor = None
        if chart is not None:
            anchor = route.source(reg, chart)
            if not anchor:
                return fallback()
        if anchor and route.RESET.search(question.strip()):
            d = fallback()
            if route.valid(d, anchor) and not d["result"].get("follow"):
                d["result"]["follow"] = route.BUTTON[int(bool(d["scope"]["zh"]))]
            return d
        if (
            not anchor
            and PROJECT not in question.upper()
            and not any(PROJECT in turn.get("question", "").upper() for turn in history[-24:])
        ):
            return fallback()
        s = route.state(question, history, anchor)
        if not s:
            return fallback()
        if anchor:
            original = focus303.answer(reg, "Explain this view.", chart, history)
            if not route.valid(original, anchor):
                return fallback()
        return reply(a, question, history, s, online, emit, chart)

    a.run = run
    a._donors321 = True


def agent(js):
    if "list.dataset.donors321" in js:
        return js
    anchors = [
        (
            "'HiMOAgent 316'].includes(data.version) && data.transcript300",
            "'HiMOAgent 316','HiMOAgent 321'].includes(data.version) && data.transcript300",
        ),
        (
            "r.stats.gene && r.stats.effect_status==='tested' &&",
            "r.stats.gene && (r.stats.effect_status==='tested'||data.version==='HiMOAgent 321'&&r.stats.effect_status==='untestable') &&",
        ),
    ]
    marker = "         if(data.version==='HiMOAgent 316'&&data.paired316&&"
    anchors.append((marker, (D / "table321.js").read_text() + marker))
    for src, replace in anchors:
        if js.count(src) != 1:
            raise ValueError("Expected the S316 RNA evidence renderer.")
        js = js.replace(src, replace)
    return js


def build(out, src):
    (Path(out) / "agent65.js").write_text(agent(Path(src).read_text()))
