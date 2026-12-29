"""Interpret separately verified fluid protein models without pooling probes or visits."""

from functools import wraps
from pathlib import Path
from urllib.parse import urlencode
import re
import molecule292 as m
import saliva295 as data

D = Path(__file__).resolve().parent
SHORT = re.compile(
    r"(?i)^\s*(?:(?:那|就|再|换成|改成|仅|只|看|请|只保留|仅看|第|治疗后|随访|至|术后|的|结果|呢|吗|时|和|组|个月|月|访视|时点|时间点|基线|进展者|进展组|高危|早期|对照|全部|两个|[一六16])|\b(?:show|only|both|just|the|after|at|visits?|timepoints?|month[s]?|one|six|1|6|and|progressors?|nonprogressors?|what|how|about|early|ra|risk|baseline|controls?|please)\b|[\s？?。,.，!！-]){1,40}$"
)
MONTHS = {
    1: m.rx(r"(?<!\d)(?:一|1)\s*个?月|(?:month|第)\s*1(?!\d)|\b(?:one|1)[- ]months?\b"),
    6: m.rx(r"(?<!\d)(?:六|6)\s*个?月|(?:month|第)\s*6(?!\d)|\b(?:six|6)[- ]months?\b"),
}
EARLY = m.rx(r"早期|early|健康|healthy|control|对照")
RISK = m.rx(r"高危|进展|发病|at.risk|progress(?:or|ion)")
NO_MATCH = m.rx(
    r"牙龈炎|gingivitis|骨关节炎|\bOA\b|osteoarthritis|排除|非治疗|untreated|未治疗|exclude|placebo|安慰剂"
)


def select(q, z):
    keys = {r["key"] for r in z["models"]}
    if NO_MATCH(q):
        return set()
    if z["dx"] == "Perio":
        if re.search("健康|对照|healthy|control", q, re.I):
            return set()
        mentioned = set(
            int(x)
            for pair in re.findall(r"(?i)(?:\bmonth\s*(\d+)|(\d+)\s*(?:-?months?\b|个?月))", q)
            for x in pair
            if x
        )
        if mentioned - {1, 6}:
            return set()
        if re.search(
            "两次|两个|全部|both|1 (?:and|vs) 6 months?|[16一六][、和与][16一六]个?月", q, re.I
        ):
            return keys
        keep = {k for k, rx in MONTHS.items() if rx(q)}
        if keep:
            return {r["key"] for r in z["models"] if r["visit_month"] in keep}
    else:
        if re.search("follow.up|after treatment|随访后|治疗后", q, re.I):
            return set()
        if EARLY(q) and not RISK(q):
            return {"ar236"}
        if RISK(q) and not EARLY(q):
            return {"ar434"}
    return keys


def eligible(q, s):
    if (
        not s
        or s.get("unknown")
        or s["paired"]
        or len(s["genes"]) != 1
        or len(s["diseases"]) != 1
        or len(s["sites"]) != 1
    ):
        return
    if s["accessions"] and s["accessions"] != ["PXD043901"]:
        return
    if s["raw"]["populations"] or re.search("血浆细胞|plasma cells?", q, re.I):
        return
    return data.lookup(s["genes"][0], s["diseases"][0], s["sites"][0])


def reply(a, q, h, s, z, online, emit):
    zh = s["zh"]

    def t(c, e):
        return c if zh else e

    saliva = z["dx"] == "Perio"
    g = z["gene"]
    lead = (
        (t("牙周炎唾液", "Periodontitis saliva") if saliva else t("类风湿关节炎血浆", "RA plasma"))
        + " · "
        + g
        + " · "
    )
    keys = select(q, z)
    if s["ref"] and not (m.tissue(q, s["raw"]) and not (m.OA(q) or m.GING(q))):
        keys = set()
    if saliva and re.search(
        r"(?i)(?:vs\.?|versus|相比|相对).{0,8}(?:month\s*[16]|[16一六]\s*个?月)", q
    ):
        keys = set()

    def finish(txt, records, scope=""):
        return m.answer(
            a,
            q,
            h,
            s,
            "fluid_proteins",
            295,
            online,
            emit,
            lead + txt,
            records,
            extra=dict(
                fluids295=dict(
                    study=z["study"],
                    gene=g,
                    assay=z["assay"],
                    status=scope or z["coverage"],
                    models=sorted(keys),
                    doi=z["doi"],
                )
            ),
        )

    def study(msg):
        return dict(title=z["study"], url=z["url"], kind=z["assay"], finding=msg)

    intro = (
        t(
            "10 位参与者共 30 份唾液。第 1、6 个月各自与同一治疗前基线配对。",
            "30 saliva samples from 10 participants. Months 1 and 6 each use the same pretreatment baseline.",
        )
        if saliva
        else t(
            "两项基线比较分别为早期 RA 对研究对照、高危者中后续进展与未观察到进展。",
            "The baseline models compare early RA with study controls, and later progression with no observed progression among at-risk participants.",
        )
    )
    if not keys:
        msg = t("未核实指定的比较。", "The requested contrast is unavailable.")
        if s["ref"] == "Gingivitis" or m.GING(q):
            msg = t("没有以牙龈炎作对照的比较。", "No gingivitis comparator was used.")
        if s["ref"] == "OA" or m.OA(q):
            msg = t("此研究未将骨关节炎设为对照。", "This study has no osteoarthritis comparator.")
        return finish(msg, [study(intro)], "no_contrast")
    rows = [r for r in z["rows"] if r["key"] in keys]
    if not rows:
        if z["coverage"] == "no_exact_label":
            txt = t(
                "未在该研究的蛋白表中找到精确对应的标识，无法判断丰度变化。",
                "No exact identifier matched in this study’s protein inventory. Abundance change is unknown.",
            )
            if g == "IL1B" and saliva:
                txt = t(
                    "原始蛋白表中未找到 IL1B 或 P01584，无法估计其丰度变化。",
                    "Neither IL1B nor P01584 was identified in the original protein table. No change can be estimated.",
                )
        else:
            txt = t(
                "原表列有该靶标，所选比较中没有对应的有效检验。",
                "The study lists this target, but no test for it is available in this comparison.",
            )
        return finish(
            txt,
            [study(intro)],
            "no_exact_label" if z["coverage"] == "no_exact_label" else "matrix_only",
        )
    count = len(rows)
    passed = sum(r["q"] < 0.05 for r in rows)
    assays = len({r["feature"] for r in rows})
    labels = dict(
        ar435=t("第 1 个月对基线", "Month 1 vs baseline"),
        ar436=t("第 6 个月对基线", "Month 6 vs baseline"),
        ar236=t("早期 RA 对对照", "Early RA vs controls"),
        ar434=t("高危组后续进展对未进展", "At risk, progression vs no observed progression"),
    )
    records = []
    for r in rows:
        n = (
            t("10 位配对参与者", "10 paired participants")
            if saliva
            else t(
                f"{r['n_case']} 对 {r['n_ref']} 人", f"{r['n_case']} vs {r['n_ref']} participants"
            )
        )
        scale = "log₂ LFQ" if saliva else "NPX"
        stat = f"{r['feature']} · Δ {scale} {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P = {r['p']:.3g} · BH q = {r['q']:.3g}"
        stats = dict(
            study=z["study"],
            dx=z["dx"],
            tissue=z["tissue"],
            assay=z["assay"],
            **r,
            method=z["method"],
            adjustment=z["adjustment"],
            pairing=z.get("pairing", ""),
            doi=z["doi"],
            study_url=z["source_url"],
        )
        records.append(
            dict(
                title=labels[r["key"]],
                url="/assay?" + urlencode(dict(key=r["key"], gene=r["feature"])),
                kind=z["study"],
                finding=n + " · " + stat,
                stats=stats,
            )
        )
    if passed == count and len({r["effect"] > 0 for r in rows}) == 1 and saliva and assays == 1:
        direction = t("高于", "higher than") if rows[0]["effect"] > 0 else t("低于", "lower than")
        times = t("、", " and ").join(str(r["visit_month"]) for r in rows)
        txt = t(
            f"治疗后第 {times} 个月的丰度{direction}基线（BH q < 0.05）。",
            f"Abundance was {direction} baseline at month{'s' if count > 1 else ''} {times} (BH q < 0.05).",
        )
    elif not passed:
        txt = t(
            f"{count} 项检验均未达到 BH q < 0.05。", f"No test met BH q < 0.05 ({count} tested)."
        )
    else:
        txt = t(
            f"{count} 项检验中 {passed} 项达到 BH q < 0.05。",
            f"{passed} of {count} tests met BH q < 0.05.",
        )
    if assays > 1:
        txt += t(
            f"共 {assays} 个检测编号，逐项报告。", f" {assays} assays are reported separately."
        )
    if saliva:
        txt += t(
            "按访视与原始列名配对，无未治疗对照。",
            " Pairing uses visit and source labels. No untreated arm.",
        )
    else:
        txt += t(
            "仅分析基线，校正年龄、性别和批次。", " Baseline only, adjusted for age, sex and batch."
        )
    if len({r["key"] for r in rows}) < len(keys):
        txt += t("仅一项比较有对应结果。", " Only one contrast has a result for this target.")
    return finish(txt, records)


def install(a):
    if getattr(a, "_fluids295", False):
        return
    old = m.dispatch

    def dispatch(a, q, h, s, online, emit):
        if z := eligible(q, s):
            return reply(a, q, h, s, z, online, emit)
        return old(a, q, h, s, online, emit)

    m.dispatch = dispatch
    before = a.run

    @wraps(before)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and history
            and isinstance(question, str)
            and len(question) <= 60
            and SHORT.fullmatch(question)
        ):
            start = len(history) - 1
            while (
                start > max(0, len(history) - 8)
                and SHORT.fullmatch(history[start].get("question", ""))
                and not history[start].get("reset")
            ):
                start -= 1
            t = history[start].get("question", "")
            if t and (s := m.choose(a, t, history[:start])) and (z := eligible(t, s)):
                if (
                    z["dx"] == "Perio"
                    and re.search("月|month|visits?|[16]", question, re.I)
                    or z["dx"] == "RA"
                    and (EARLY(question) or RISK(question))
                ):
                    s.update(origin=len(history), ref="")
                    return reply(a, question, history, s, z, online, emit)
        return before(question, online, emit, history, chart)

    a.run = run
    a._fluids295 = True


def build(out):
    source = (D.parents[1] / "HiMOHub_step293/public/agent65.js").read_text()
    anchor = "     bindOverview90(root,data,zh)"
    assert source.count(anchor) == 1
    script = """     if(data.version==='HiMOAgent 295' && data.fluids295?.status==='tested' && data.records?.length &&
          data.records.every(r=>r.stats?.key && r.stats.feature && Number.isFinite(r.stats.effect))){
       const save=document.createElement('button')
       save.type='button'; save.className='btn';save.dataset.fluid295=''
       save.textContent=tr('Protein tests TSV','蛋白比较 TSV')
       save.onclick=()=>saveRows('HiMOHub_protein_'+data.fluids295.gene,data.records.map(r=>({...r.stats,result_url:new URL(r.url,location.origin).href})))
       details.querySelector('.extra68').prepend(save)
     }
"""
    (out / "agent65.js").write_text(source.replace(anchor, script + anchor))
