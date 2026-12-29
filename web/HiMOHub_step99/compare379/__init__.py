"""One gene, separate paired contrasts. No combined test or duplicate source votes."""

from pathlib import Path
from functools import wraps
import re
from . import scope
import regional374 as data
from workflows356 import replace

D = Path(__file__).resolve().parent


def answer(a, q, h, s, online, emit):
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))
    t = lambda z, en: z if zh else en
    g = s.gene
    ctx = dict(
        genes=[g] if g else [],
        diseases=["CD"],
        sites=["Ileum"],
        origin=s.origin,
        accessions=["GSE134809", "GSE266616"],
        zh=zh,
    )
    records = []
    sets = data.compare(g) if g else None
    title = {
        "atlas": t("受累区减未受累区", "Involved − uninvolved"),
        "s362": t("炎症区减邻近区", "Inflamed − adjacent"),
        "geo": t("相同供者 · GEO 计数", "Same donors · GEO counts"),
        "v2": t("同一队列 · 仅 v2", "Same cohort · v2 subset"),
    }
    follow = (
        t("换成 IL1B 呢？", "What about IL1B?")
        if g != "IL1B"
        else t("换成 S100A8 呢？", "What about S100A8?")
    )

    def row(name):
        r = sets[name]
        if r["effect_status"] == "tested":
            line = f"log₂FC {r['effect']:+.3g} [{r['lo']:.3g}, {r['hi']:.3g}] · P {r['p']:.3g} · BH q {r['q']:.3g}"
            line += t(
                f" · {r['pairs_higher']}/{r['donors']} 人升高",
                f" · {r['pairs_higher']}/{r['donors']} higher",
            )
        else:
            line = {
                "outside_common_measurements": t("不在共同测量面板", "Outside shared panel"),
                "filtered_by_expression": t("未通过表达过滤", "Below expression filter"),
            }.get(r["reason"], t("未检验", "No test"))
        records.append(
            dict(
                kind="Ileal donor pairs",
                title=r["project"] + " · " + title[name],
                url=r["url"],
                finding=line,
                stats=dict(
                    r,
                    fit=name,
                    role="sensitivity" if name in ("geo", "v2") else "primary",
                    confidence_level=0.95,
                ),
            )
        )

    if s.task in ("scope", "library"):
        m = data.summary()
        base = data.query(g)["url"] if g else data.ANCHOR + "#regional374"
        message = t(
            "GSE134809 的受累和未受累回肠固有层来自同一批手术标本。两种计数和仅 v2 的分析共用病例。",
            "GSE134809 compares involved and uninvolved ileal lamina propria from the same resections. Both count sources and the v2 subset reuse participants. ",
        )
        if s.task == "library":
            message = t(
                "GSE134809 的 M08 两份文库在两个计数来源间都更接近对侧区域。排除整对 6,351 个细胞，保留 10 对、44,611 个细胞，未互换标签。",
                "Both M08 libraries matched the opposite region more closely between count sources. Excluding the entire pair removed 6,351 cells and retained 44,611 across ten pairs. No labels were swapped.",
            )
        records.append(
            dict(
                kind="Ileal donor pairs",
                title="GSE134809 · 10 " + t("对", "pairs"),
                url=base,
                finding=message,
                stats=dict(
                    project="GSE134809",
                    source_url=data.GEO,
                    donors=10,
                    profiles=m["profiles"],
                    source_profiles=m["source_profiles"],
                    excluded=m["conflict_profiles"],
                    excluded_libraries=", ".join(m["conflict_samples"]),
                    audit="/api/paired376/audit.tsv",
                    fit="atlas",
                ),
            )
        )
        text = message
        if s.task == "scope":
            import ileum362

            desc = t(
                "GSE266616 比较 11 人的炎症区与邻近区。两项区域比较均用同人组织作参照。项目不同，无法仅凭登记号确认跨研究供者独立。",
                "GSE266616 compares inflamed and adjacent regions in 11 people. Both studies use within-person controls. Different accessions alone cannot establish donor independence.",
            )
            text += desc
            records.append(
                dict(
                    kind="Ileal donor pairs",
                    title="GSE266616 · 11 " + t("对", "pairs"),
                    url=sets["s362"]["url"] if sets else ileum362.ANCHOR + "#regional362",
                    finding=desc,
                    stats=dict(project="GSE266616", source_url=ileum362.GEO, donors=11, fit="s362"),
                )
            )
        follow = t("这两个回肠队列的 S100A8 同向吗？", "Does S100A8 agree in both ileal cohorts?")
    elif s.task == "checks":
        for k in ("atlas", "geo", "v2"):
            row(k)
        hits = [r["stats"] for r in records if r["stats"]["effect_status"] == "tested"]
        if len(hits) < 3:
            text = t(
                f"{g} 的三项分析中有 {len(hits)} 项完成检验。",
                f"{g} was tested in {len(hits)} of three fits. ",
            )
        else:
            agree = all(r["effect"] * hits[0]["effect"] > 0 for r in hits)
            n = sum(r["q"] < 0.05 for r in hits)
            text = (
                g
                + t(
                    " 在三个模型中方向一致，" if agree else " 在三个模型中方向不完全一致，",
                    " agrees in direction across fits. "
                    if agree
                    else " differs in direction across fits. ",
                )
                + t(f"{n} 项通过各自的 BH 校正。", f"{n} pass BH q < 0.05. ")
            )
        text += t("这三项分析都来自 GSE134809。", "All three use GSE134809.")
        follow = t("为什么排除 M08？", "Why exclude M08?")
    else:
        for k in ("atlas", "s362"):
            row(k)
        x, y = sets["atlas"], sets["s362"]
        if x["status"] == "tested" and y["status"] == "tested":
            signs = [r["effect"] for r in (x, y)]
            direction = (
                t("均升高", "is higher in both")
                if min(signs) > 0
                else t("均降低", "is lower in both")
                if max(signs) < 0
                else t("方向不一致", "does not agree in direction")
            )
            hits = [r["project"] for r in (x, y) if r["q"] < 0.05]
            result = (
                t("两项均通过 BH 校正。", "Both pass BH q < 0.05. ")
                if len(hits) == 2
                else t(f"仅 {hits[0]} 通过 BH 校正。", f"Only {hits[0]} passes BH q < 0.05. ")
                if hits
                else t("两项均未通过 BH 校正。", "Neither passes BH q < 0.05. ")
            )
            text = (
                t(
                    f"{g} 在两项回肠区域比较中{direction}。",
                    f"{g} {direction} across the two ileal contrasts. ",
                )
                + result
            )
        else:
            text = t(
                f"{g} 缺少一项或两项区域检验，无法比较方向。",
                f"{g} lacks a test in at least one study. ",
            )
        text += t(
            "GSE134809 对比受累区与未受累区，GSE266616 对比炎症区与邻近区。",
            "GSE134809 compares involved with uninvolved regions. GSE266616 compares inflamed with adjacent tissue.",
        )
        follow = t("换用 GEO 计数或只保留 v2 呢？", "What about GEO counts or only v2?")
    extra = {"cross379": dict(gene=g, task=s.task)}
    out = mol.answer(
        a,
        q,
        h,
        ctx,
        "paired ileal studies",
        379,
        False,
        emit,
        text,
        records,
        follow=follow,
        extra=extra,
    )
    if online:
        from research68 import search

        key = "Crohn ileum paired single cell RNA"
        if g:
            key += " " + g
        if s.task in ("library", "checks"):
            key += " GSE134809"
        out["literature"] = search(key, 5)
        for i, r in enumerate(out["literature"]["items"], 1):
            r["id"] = "W" + str(i)
    return out


def install(a):
    old = a.run
    if getattr(old, "_regional379", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            s = scope.resolve(question, history)
            if s:
                return answer(a, question, history, s, online, emit)
        return old(question, online, emit, history, chart)

    run._regional379 = True
    a.run = run


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import compare379\ncompare379.install(assistant65)\n" + at)


def build(out):
    js = (D.parents[1] / "HiMOHub_step373/public/agent65.js").read_text()
    js = replace(js, "&&!d.pieces368)return", "&&!d.pieces368&&!d.cross379)return")
    js = replace(js, "'paired363','pieces368']", "'paired363','pieces368','cross379']")
    tag = "   if(d.pieces368){"
    js = replace(
        js,
        tag,
        """   if(d.cross379){
      const r=d.cross379
      return {...fields,task:'ileum_studies',mode:r.task,public_question:'GSE134809 · '+(r.gene||'sample matching')+(['compare','scope'].includes(r.task)?' · GSE266616':''),
       direction_rule:'Ileal resections, involved minus uninvolved | GSE266616, inflamed minus adjacent',
       test_basis:'95% CI and BH within each paired model. Two sensitivity fits reuse the resection study.'}
   }
"""
        + tag,
    )
    js = replace(
        js,
        "||info.task==='ileum_omit_pair'",
        "||info.task==='ileum_omit_pair'||info.task==='ileum_studies'",
    )
    tag = "     if(data.pieces368&&data.records?.length){"
    js = replace(js, tag, (D / "links.js").read_text() + tag)
    (out / "agent65.js").write_text(js)
