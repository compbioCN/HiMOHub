"""Show estimates in well-defined tissues. Never pool counts, effects or P values."""

from . import scope
from functools import wraps
from pathlib import Path
import re, expand357

D = Path(__file__).resolve().parent
ZH = {
    "COPD": "慢阻肺",
    "HS": "化脓性汗腺炎",
    "CD": "克罗恩病",
    "Perio": "牙周炎",
    "Sepsis": "脓毒症",
    "Periodontal tissue": "牙周组织",
    "Lung": "肺组织",
    "Ileum": "末端回肠",
    "Blood": "外周血",
    "Skin": "皮肤",
}
EN = {
    "COPD": "COPD",
    "HS": "Hidradenitis suppurativa",
    "CD": "Crohn’s disease",
    "Perio": "Periodontitis",
    "Sepsis": "Sepsis",
}


def fmt(v):
    if v is None:
        return "—"
    if 0 < v < 0.05 and float(f"{v:.3g}") >= 0.05:
        return "<0.05"
    return f"{v:.3g}"


def reply(a, q, h, s, online, emit):
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))
    tr = lambda c, e: c if zh else e
    label = lambda r, k: r[k + "_zh" if zh else k]
    name = tr(ZH[s.dx] + " · " + ZH[s.site], EN[s.dx] + " · " + s.site)
    item = expand357.query(s.gene, s.dx, s.site, s.control)
    cohort = [r for r in item["rows"] if not s.project or r["project"] == s.project]
    active = [r for r in cohort if r["effect_status"] == "tested"]
    up = sum(r["effect"] > 0 for r in active)
    down = sum(r["effect"] < 0 for r in active)
    n = len(active)
    detected = sum(r["q"] < 0.05 for r in active)
    raw = sum(r["p"] < 0.05 for r in active)
    msg = [s.gene + " · " + name + "。" if zh else s.gene + " · " + name + ". "]
    if not cohort:
        msg.append(
            tr("当前对照条件没有匹配的供者模型。", "No donor models match this control filter.")
        )
    elif not n:
        msg.append(
            tr(
                f"{len(cohort)} 项供者模型均未列出该基因的检验结果。",
                f"No test for this gene in the {len(cohort)} selected donor model(s).",
            )
        )
    elif n == 1:
        r = active[0]
        direction = (
            tr("较高", "higher") if up else tr("较低", "lower") if down else tr("相同", "unchanged")
        )
        stat = f"log₂FC {fmt(r['effect'])}，P {fmt(r['p'])}，BH q {fmt(r['q'])}"
        msg.append(
            tr(
                f"{r['project']} 中，{label(r, 'case_definition')}与{label(r, 'control_definition')}相比，表达估计值{direction}（{stat}）。",
                f"{r['project']} · {label(r, 'case_definition')} vs {label(r, 'control_definition')}. Estimated expression was {direction} ({stat.replace('，', ', ')}).",
            )
        )
        msg.append(
            tr(
                label(r, "preparation") + f"，{r['n1']} 对 {r['n2']} 位供者。",
                label(r, "preparation") + f" · {r['n1']} vs {r['n2']} donors. ",
            )
        )
        if len(cohort) > n:
            msg.append(
                tr(
                    f"另有 {len(cohort) - n} 项未列该基因。",
                    f"{len(cohort) - n} additional models did not report this gene. ",
                )
            )
    else:
        msg.append(
            tr(
                f"{len(cohort)} 项供者模型中 {n} 项有检验，病例组 {up} 项较高、{down} 项较低。{detected} 项达到 BH q < 0.05。",
                f"{n} of {len(cohort)} donor models tested this gene. Estimates were higher in {up} and lower in {down}. {detected} passed BH q < 0.05. ",
            )
        )
        if s.control == "any":
            msg.append(
                tr(
                    "仅 GSE168191 明确标注健康对照，另外两项使用研究定义的对照。",
                    "Only GSE168191 specifies healthy controls. The other studies use study-defined controls.",
                )
            )
        elif s.control == "study":
            msg.append(tr("两项均使用研究定义的对照。", "Both use study-defined controls."))
    report = dict(
        disease=s.dx,
        site=s.site,
        context=name,
        control=s.control,
        project=s.project,
        gene=s.gene,
        scope=item["scope"],
        models=len(cohort),
        tested=n,
        higher=up,
        lower=down,
        n_q=detected,
        n_p=raw,
        status="tested" if n else "not_in_model" if cohort else "no_model",
    )
    records = []
    for r in cohort:
        group = label(r, "case_definition") + " − " + label(r, "control_definition")
        size = f"{r['n1']} vs {r['n2']}" + tr(" 位供者", " donors")
        result = (
            f"log₂FC {fmt(r['effect'])} [95% CI {fmt(r['lo'])}, {fmt(r['hi'])}] · P {fmt(r['p'])} · BH q {fmt(r['q'])}"
            if r["effect_status"] == "tested"
            else tr("原模型未列", "Not listed in this model")
        )
        records.append(
            dict(
                title=r["project"] + " · " + group,
                kind="Donor pseudobulk",
                url=r["url"],
                finding=" · ".join([size, label(r, "preparation"), result]),
                stats=r,
            )
        )
    ctx = dict(
        genes=[s.gene],
        diseases=[s.dx],
        sites=[s.site],
        origin=s.origin,
        accessions=[r["project"] for r in cohort],
        zh=zh,
    )
    follow = ""
    if s.dx == "COPD":
        follow = (
            tr("只看健康对照", "Only healthy controls")
            if s.control == "any" and not s.project
            else tr("全部研究，所有对照", "All studies, all controls")
        )
    if s.dx == "CD":
        follow = (
            tr("只看回肠", "Only ileum")
            if s.site == "Blood"
            else tr("外周血单核细胞呢？", "What about blood monocytes?")
        )
    if not cohort:
        follow = tr("所有对照", "All controls")
    d = mol.answer(
        a,
        q,
        h,
        ctx,
        "public donor estimates",
        358,
        False,
        emit,
        "".join(msg),
        records,
        extra={"donors358": report},
        follow=follow,
    )
    if online:
        from research68 import search

        d["literature"] = search(
            " ".join([EN[s.dx], s.site, s.gene, "single cell RNA", *ctx["accessions"]]), 5
        )
        for i, r in enumerate(d["literature"]["items"], 1):
            r["id"] = "W" + str(i)
    return d


def install(a):
    if getattr(a, "_donors358", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and isinstance(question, str)
            and 0 < len(question) < 260
            and isinstance(history, (tuple, list))
        ):
            s = scope.resolve(question, history)
            if s:
                return reply(a, question, history, s, online, emit)
        return old(question, online, emit, history, chart)

    a.run = run
    a._donors358 = True


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import donors358\ndonors358.install(assistant65)\n" + at)


def build(out):
    s = (D.parents[1] / "agent_workflows/public/agent65.js").read_text()

    def edit(old, new):
        nonlocal s
        assert s.count(old) == 1, old
        s = s.replace(old, new)

    edit(
        "if(!rna&&!skin&&!spatial&&!shared)return",
        "if(!rna&&!skin&&!spatial&&!shared&&!d.donors358)return",
    )
    tag = "   if(d.missing354&&(!rows.length||d.missing354.explicit))"
    edit(
        tag,
        """   if(d.donors358){
       const t=d.donors358
       return {...fields,task:'donor_tissue_RNA',model_status:t.status,
         public_question:[t.gene,t.context,t.project,tr('Donor RNA','供者 RNA'),t.control].filter(Boolean).join(' · '),
         direction_rule:'Cases minus controls, per study',test_basis:'Original pseudobulk model and within-model BH adjustment',
         selected_control:t.control,selected_models:t.models,tested_models:t.tested}
   }
"""
        + tag,
    )
    edit("'missing354','opposite356']", "'missing354','opposite356','donors358']")
    tag = "   if(info.task==='shared_genes'||info.task==='opposite_signs'){"
    edit(
        tag,
        """   if(info.task==='donor_tissue_RNA'){
     for(const r of d.records){
       const s=r.stats
       lines.push([r.title,r.finding,s.adjustment,s.exposure,s.caveat,new URL(r.url,location.origin).href,s.source_url].join('\\n'))
     }
     return lines.join('\\n\\n')
   }
"""
        + tag,
    )
    tag = "     if(data.opposite356?.criterion){"
    edit(tag, (D / "donor.js").read_text() + tag)
    (out / "agent65.js").write_text(s)
