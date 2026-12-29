"""Two scientific questions in one study. Preserve separate estimates and original testing families."""

from functools import wraps
from pathlib import Path
from workflows356 import replace
import re
from . import scope
import regional362, ileum362, donors358

D = Path(__file__).resolve().parent


def reply(a, q, h, s, online, emit):
    import molecule292

    zh = bool(re.search("[一-鿿]", q))
    t = lambda cn, en: cn if zh else en
    if s.kind == "back":
        d = donors358.reply(
            a,
            q,
            h,
            scope.old.Scope("CD", "Ileum", s.gene, project="GSE266616", origin=s.origin),
            online,
            emit,
        )
        d["result"]["follow"] = t(
            "同一供者的炎症区与邻近区呢？", "What about paired inflamed and adjacent tissue?"
        )
        return d
    ctx = dict(
        genes=[s.gene] if s.gene else [],
        diseases=["CD"],
        sites=["Ileum"],
        origin=s.origin,
        accessions=["GSE266616"],
        zh=zh,
    )
    if s.kind == "noninflamed":
        text = t(
            "GSE266616 末端回肠有 11 位炎症区供者、8 位非炎症区供者，两组没有同一人。可配对的是炎症区与邻近区，共 11 对。",
            "In GSE266616, none of the 11 donors with inflamed terminal ileum also contributed non-inflamed tissue (8 donors). The 11 available pairs compare inflamed and adjacent tissue.",
        )
        return molecule292.answer(
            a,
            q,
            h,
            ctx,
            "ileum pair coverage",
            363,
            False,
            emit,
            text,
            [
                dict(
                    title="GSE266616 · Terminal ileum",
                    finding=text,
                    url=ileum362.ANCHOR + "#regional362",
                    stats=dict(
                        project="GSE266616",
                        donors_1=11,
                        donors_2=8,
                        shared=0,
                        source_url=ileum362.GEO,
                    ),
                )
            ],
            extra={"paired363": {"gene": "", "status": "no_pairs"}},
        )
    obj = regional362.compare(s.gene)
    r, m = obj["paired"], obj["overall"]
    fmt = donors358.fmt

    def finding(x):
        if x["effect_status"] != "tested":
            return {
                "filtered_by_expression": t(
                    "未通过配对表达过滤", "Below the paired expression filter"
                ),
                "outside_common_measurements": t(
                    "不在共同检测面板内", "Outside the common gene panel"
                ),
            }.get(x["reason"], t("原模型未列该检验", "Test absent from this model"))
        return f"log₂FC {fmt(x['effect'])} [95% CI {fmt(x['lo'])}, {fmt(x['hi'])}] · P {fmt(x['p'])} · BH q {fmt(x['q'])}"

    region = t("炎症区 − 邻近区 · 11 对", "Inflamed − adjacent · 11 pairs")
    overall = t("克罗恩病 − 健康对照 · 20 对 16 人", "Crohn’s disease − healthy · 20 vs 16 donors")
    gene = s.gene
    if r["effect_status"] == "tested":
        up = r["effect"] >= 0
        name = t("较高", "higher") if up else t("较低", "lower")
        n = r["pairs_higher" if up else "pairs_lower"]
        pair = t(
            f"11 位供者中有 {n} 位的 {gene} 在炎症区表达{name}，参照区域为邻近区",
            f"{gene} was {name} in inflamed than adjacent tissue for {n} of 11 donors",
        )
        text = (
            t("GSE266616 末端回肠，", "GSE266616 terminal ileum. ")
            + pair
            + f" (log₂FC {fmt(r['effect'])}, P {fmt(r['p'])}, BH q {fmt(r['q'])}). "
        )
        if r["q"] >= 0.05:
            text += t(
                "配对差异未达到 BH q < 0.05。", "The paired estimate did not pass BH q < 0.05. "
            )
    else:
        text = (
            t(
                f"GSE266616 末端回肠配对模型中，{gene} ",
                "GSE266616 paired terminal ileum · " + gene + " · ",
            )
            + finding(r)
            + t("。", ". ")
        )
    if m["effect_status"] == "tested":
        text += (
            t("病例相对健康供者的总体比较为 ", "The overall case versus healthy comparison gave ")
            + f"log₂FC {fmt(m['effect'])}, BH q {fmt(m['q'])}. "
        )
    text += t("两项模型共用这 11 位病例。", "Both models include these 11 patients.")
    records = [
        dict(
            title="GSE266616 · " + title,
            kind="Donor pseudobulk",
            url=row["url"],
            finding=finding(row),
            stats=row,
        )
        for title, row in [(region, r), (overall, m)]
    ]
    follow = t("回到总体模型", "Back to original model")
    return molecule292.answer(
        a,
        q,
        h,
        ctx,
        "paired terminal ileum",
        363,
        online,
        emit,
        text,
        records,
        follow=follow,
        extra={"paired363": dict(gene=gene, status=r["status"], shared=11)},
    )


def install(a):
    if getattr(a, "_paired363", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            s = scope.resolve(question, history)
            if s and s.kind != "overall":
                return reply(a, question, history, s, online, emit)
        d = old(question, online, emit, history, chart)
        if isinstance(d, dict) and d.get("donors358", {}).get("site") == "Ileum" and d["records"]:
            d["result"]["follow"] = (
                "同一供者的炎症区与邻近区呢？"
                if d["scope"]["zh"]
                else "What about paired inflamed and adjacent tissue?"
            )
        return d

    a.run = run
    a._paired363 = True


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import paired363\npaired363.install(assistant65)\n" + at)


def build(out):
    js = (D.parents[1] / "HiMOHub_step358/public/agent65.js").read_text()
    js = replace(js, "&&!d.donors358)return", "&&!d.donors358&&!d.paired363)return")
    tag = "   if(d.donors358){"
    js = replace(
        js,
        tag,
        """   if(d.paired363){
     const r=d.paired363
     return {...fields,task:'ileum_regions',model_status:r.status,public_question:'GSE266616 · '+(r.gene?r.gene+' · Inflamed vs adjacent terminal ileum':'Inflamed vs non-inflamed terminal ileum · pair coverage'),
       direction_rule:r.gene?'Inflamed minus adjacent tissue | CD minus healthy donors':'No inflamed/non-inflamed pair',
       test_basis:r.gene?'Two donor models with 11 shared cases · BH per model':'Pair counts only'}
   }
"""
        + tag,
    )
    js = replace(js, "'opposite356','donors358']", "'opposite356','donors358','paired363']")
    tag = "   if(info.task==='donor_tissue_RNA'){"
    js = replace(
        js,
        tag,
        """   if(info.task==='ileum_regions'){
     for(const r of d.records)lines.push([r.title,r.finding,new URL(r.url,location.origin).href,r.stats.source_url].join('\\n'))
     return lines.join('\\n\\n')
   }
"""
        + tag,
    )
    tag = "     if(data.donors358&&data.records?.length){"
    js = replace(js, tag, (D / "view.js").read_text() + tag)
    (out / "agent65.js").write_text(js)
