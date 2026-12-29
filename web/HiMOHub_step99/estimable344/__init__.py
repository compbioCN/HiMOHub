"""Trace a gene-level result to the measured source rows in a selected S300 matrix."""

from functools import wraps
import context341
import molecule292 as mol
import rnaeffects300 as db
import subset307 as sub
from . import rows, language


def _summary(r, p, zh):
    def t(c, e):
        return c if zh else e

    a, b = p["n"]
    u, v = p["observed"]
    many = p["source_rows"]
    variable = p["variable_rows"]
    flow = f"{r['case']} vs {r['ref']}"
    parts = []
    if many > 1:
        parts.append(
            t(
                f"{many} 条探针对应同一基因，每份样本取探针中位数。",
                f"{many} probes map to this gene. Each sample uses the median across probes.",
            )
        )
        if p["measurement_span"][0] == p["measurement_span"][1]:
            if variable:
                parts.append(
                    t(
                        f"{variable} 条探针的值随样本变化，但每份样本的中位数都为 {p['measurement_span'][0]:.6g}。",
                        f"{variable} of {many} probes varied across samples, but every sample had the same median of {p['measurement_span'][0]:.6g}.",
                    )
                )
            else:
                parts.append(
                    t(
                        f"每条探针在所选样本中均恒定，样本中位数均为 {p['measurement_span'][0]:.6g}。",
                        f"Each probe was constant across the selected samples. All sample medians were {p['measurement_span'][0]:.6g}.",
                    )
                )
    else:
        source = p["source"][0]["feature"]
        parts.append(
            t(f"该基因对应 1 行（{source}）。", f"One source row maps to this gene ({source}).")
        )
    if p["collapsed"]:
        parts.append(
            t(
                f"{flow} 共 {a} 和 {b} 份测量，分别按 {u} 和 {v} 位供者取均值。",
                f"{flow} had {a} and {b} measurements, averaged within {u} and {v} donors, respectively.",
            )
        )
    else:
        parts.append(t(f"{flow} 各有 {a} 和 {b} 份测量。", f"{flow} had {a} and {b} measurements."))
    if r["effect_status"] == "tested":
        parts.append(
            t(
                f"基因层面的 P = {r['p']:.3g}，BH q = {r['q']:.3g}。",
                f"The gene-level test gave P = {r['p']:.3g} and BH q = {r['q']:.3g}.",
            )
        )
    elif min(u, v) < 3:
        parts.append(
            t(
                "至少一组有效观测不足 3 个，无法检验。",
                "Fewer than three measured units in at least one group precluded a test.",
            )
        )
    elif p["constant"]:
        x, y = [v[0] for v in p["unit_ranges"]]
        if x != y:
            parts.append(
                t(
                    f"两组的组内值分别恒为 {x:.6g} 和 {y:.6g}。",
                    f"Each group was constant at {x:.6g} and {y:.6g}, respectively.",
                )
            )
        elif p["measurement_span"][0] != p["measurement_span"][1]:
            parts.append(
                t(
                    f"合并前测量值有变化，供者均值均为 {x:.6g}。",
                    f"Measurements varied, but donor means were constant at {x:.6g}.",
                )
            )
        elif many == 1:
            parts.append(
                t(
                    f"两组的测量值均为 {x:.6g}。",
                    f"Both groups had the same measured value of {x:.6g}.",
                )
            )
        if p["collapsed"] and p["measurement_span"][0] == p["measurement_span"][1]:
            parts.append(
                t(
                    "按供者合并前组内方差已为零，无法检验组间差异。",
                    "Within-group variance was zero before donor averaging, so no test of the difference is available.",
                )
            )
        else:
            parts.append(
                t(
                    "两组的组内方差均为零，无法检验组间差异。",
                    "Both groups had zero within-group variance, so no test of the difference is available.",
                )
            )
        if x == y == 0:
            parts.append(
                t(
                    "这些零值仅指该研究提供的矩阵。",
                    "These zeros refer only to the submitted matrix.",
                )
            )
    return ("" if zh else " ").join(parts)


def _candidate(a, q, h):
    # S307's general symbol resolver can miss a valid measured matrix symbol.
    # Accept only an exact catalog hit and only if traced to the selected matrix.
    for question in [q, *(turn["question"] for turn in reversed(h[-24:]))]:
        m = sub.GENE.fullmatch(question.strip(" .?。！？!"))
        if m and (sub.parse(a, question) or {}).get("invalid_gene"):
            symbol = m[1].upper()
            return symbol if symbol in db.R._catalog()[0] else None
        if sub.RESET(question) or mol.RNA(question):
            break


def _reply(a, q, h, s, emit, explicit):
    if len(s["genes"]) != 1 or len(s["diseases"]) != 1 or len(s["sites"]) != 1:
        return
    if s["invalid"]:
        symbol = _candidate(a, q, h) if len(s["only"]) == 1 else None
        if not symbol:
            if not explicit:
                return
            msg = "请先核对基因名。" if s["zh"] else "Verify the gene symbol first."
            return mol.answer(
                a, q, h, dict(s, genes=[]), "expression rows", 344, False, emit, msg, []
            )
        s = dict(s, genes=[symbol])
    gene = s["genes"][0]
    dx, site = s["diseases"][0], s["sites"][0]
    zh = s["zh"]
    if not explicit and len(s["only"]) != 1:
        return

    def t(c, e):
        return c if zh else e

    def answer(msg, records=(), project="", follow=""):
        ctx = dict(s, accessions=[project] if project else [])
        return mol.answer(
            a, q, h, ctx, "expression rows", 344, False, emit, msg, list(records), follow=follow
        )

    selected = [
        r
        for r in db.lookup(gene, dx, site, "any" if s["control"] == "both" else s["control"])[
            "rows"
        ]
        if r["kind"] in ("array", "bulk")
        and r["project"] not in s["exclude"]
        and (not s["only"] or r["project"] in s["only"])
        and (not s["kind"] or r["kind"] == s["kind"])
        and (s["control"] != "both" or r["control"] in ("healthy", "OA"))
        and (not s["donors"] or r["test_unit"] == "donors")
    ]
    if len(selected) != 1:
        if not explicit:
            return
        choices = sorted({r["project"] for r in selected if r["status"] == "measured"})
        if len(choices) > 1:
            return answer(
                t(
                    f"请指定 {gene} 的表达矩阵。可选 " + "、".join(choices) + "。",
                    f"Choose a study for {gene}. Available matrices include "
                    + ", ".join(choices)
                    + ".",
                ),
                follow=t("只看 ", "Only ") + choices[0],
            )
        return answer(
            t(
                f"当前范围没有唯一的 {gene} 矩阵比较，请指定项目和对照组。",
                f"The current selection has no unique matrix comparison for {gene}. Specify the study and control group.",
            )
        )
    r = selected[0]
    if not explicit and r["effect_status"] != "untestable":
        return
    project = r["project"]
    p = rows.get(r)
    if not p:
        if explicit:
            return answer(
                t(
                    f"{project} 当前没有 {gene} 可逐行核对的表达矩阵。",
                    f"No matched expression rows are available for {gene} in {project}.",
                ),
                project=project,
            )
        return
    if not explicit and r["kind"] == "array" and p["source_rows"] == 1:
        return
    text = _summary(r, p, zh)
    label = a.dx[dx]["disease" if zh else "label"]
    head = " · ".join([project, label, mol.SITE_ZH.get(site, site) if zh else site, gene])
    url = rows.link(r, gene)
    stats = dict(
        r,
        url=url,
        source_rows=p["source_rows"],
        variable_rows=p["variable_rows"],
        observed_n1=p["observed"][0],
        observed_n2=p["observed"][1],
        constant=p["constant"],
        measurement_span=p["measurement_span"],
        unit_ranges=p["unit_ranges"],
    )
    if r["effect_status"] == "tested":
        stats["comparison_url"] = r["url"]
    records = [
        dict(
            title=project + " · " + gene,
            kind="Microarray" if r["kind"] == "array" else "Bulk RNA",
            url=url,
            stats=stats,
            finding=text,
        )
    ]
    for info in p["source"]:
        if not info["accessible"]:
            continue
        feature = info["feature"]
        span = info["span"]
        desc = t(f"第 {info['row']} 行", f"Row {info['row']}")
        if span:
            desc += (
                " · "
                + t("所选两组的范围 ", "Range across selected groups ")
                + f"{span[0]:.7g}–{span[1]:.7g}"
            )
        records.append(
            dict(
                title=feature,
                kind="Source row",
                finding=desc,
                url=rows.link(r, feature),
                stats=dict(
                    project=project,
                    gene=gene,
                    field=r["field"],
                    case=r["case"],
                    ref=r["ref"],
                    scale=r["scale"],
                    **info,
                ),
            )
        )
    return answer(head + " · " + text, records, project)


def install(assistant65):
    if getattr(assistant65, "_estimable344", False):
        return
    edits = context341.edits
    measurement = context341.measurements
    original_parse, original_reply = edits.parse, measurement.reply

    @wraps(original_parse)
    def parse(q):
        if language.request(q):
            return edits.Edit("Which group is higher?", explain=True)
        if (
            isinstance(q, str)
            and len(q) <= 64
            and language.PROJECT.fullmatch(q.strip(" .。?!？！"))
        ):
            return edits.Edit(q)
        return original_parse(q)

    @wraps(original_reply)
    def reply(a, q, h, s, emit):
        explicit = language.request(q) or bool(
            h
            and language.request(h[-1]["question"])
            and language.PROJECT.fullmatch(q.strip(" .。?!？！"))
        )
        d = _reply(a, q, h, s, emit, explicit)
        if d is not None:
            return d
        return original_reply(a, q, h, s, emit)

    edits.parse = parse
    measurement.reply = reply
    assistant65._estimable344 = True
