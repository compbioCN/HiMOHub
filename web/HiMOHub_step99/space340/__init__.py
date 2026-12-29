"""Dynamic skin panel answers with request-local denominators and evidence URLs."""

from functools import wraps
from urllib.parse import urlencode
import re

import molecule292
import space336
from space336 import route
from .query import Catalog
from .routing import resolve


def cross(req, facts, zh):
    parts = []
    for gene in req.genes:
        rows = [facts[p, req.disease, gene] for p in req.projects]
        if not all(r["n_detection"] for r in rows):
            parts.append(
                f"{gene} 未在两套面板中同时测量，不能比较跨研究方向。"
                if zh
                else f"{gene} was not measured on both panels, so direction cannot be compared across studies."
            )
            continue
        for metric in req.metrics:
            label = ("检出率" if zh else "detection") if metric == "detection" else "Moran’s I"
            key = "median_delta_pp" if metric == "detection" else "median_delta_I"
            values = [r[key] for r in rows]
            if None in values:
                msg = (
                    "缺少完整配对，无法复核跨研究方向。"
                    if zh
                    else "has incomplete pairing across studies."
                )
            elif min(values) > 0 or max(values) < 0:
                direction = (
                    ("正" if min(values) > 0 else "负")
                    if zh
                    else ("positive" if min(values) > 0 else "negative")
                )
                msg = (
                    f"在两项研究的配对差中位数均为{direction}。"
                    if zh
                    else f"had a {direction} median paired difference in both studies."
                )
            elif values == [0, 0]:
                msg = (
                    "在两项研究的配对差中位数均为零。"
                    if zh
                    else "had a zero median paired difference in both studies."
                )
            else:
                msg = (
                    "在两项研究中的配对差中位数方向不一致。"
                    if zh
                    else "did not show a consistent paired direction across studies."
                )
            parts.append(f"{gene} {label} {msg}")
    return parts


def render(req, facts, zh):
    records = []
    parts = []
    sep = "" if zh else " "
    dx = route.DX[req.disease][0] if zh else req.disease
    if len(req.projects) > 1 and req.level == "default":
        parts.extend(cross(req, facts, zh))
    for p in req.projects:
        for g in req.genes:
            row = facts[p, req.disease, g]
            gene = row["gene"]
            label = " · ".join([p, dx, gene])
            params = dict(id=row["section"])
            if row["n_detection"]:
                params.update(view="expression", gene=gene, paired335=1)
                if req.level == "donors":
                    bits = [space336.provenance(row, zh)]
                    for m in req.metrics:
                        n = row["n_" + m]
                        what = (
                            ("检出率" if zh else "Detection") if m == "detection" else "Moran’s I"
                        )
                        bits.append(
                            f"{what} 可用 {n} 对。" if zh else f"{what} has {n} usable pairs."
                        )
                    msg = sep.join(bits)
                else:
                    msg = space336.explain(row, req, zh)
                if "moran" in req.metrics and not row["n_moran"]:
                    reason = (
                        "已测量该基因。未检验的切片不计入 Moran’s I。"
                        if zh
                        else "The gene was measured. Untested sections are excluded from Moran’s I."
                    )
                else:
                    reason = (
                        f"{row['n_donors']} 名供者，{row['n_pairs']} 对。分数为有值切片数占该状态全部切片数。"
                        if zh
                        else f"{row['n_donors']} donors, {row['n_pairs']} pairs. Fractions show usable sections per state."
                    )
            else:
                msg = (
                    "该面板未测量此符号，无法计算检出率、Moran’s I 或配对差。"
                    if zh
                    else "The panel does not measure this symbol. Detection, Moran’s I and paired differences are unavailable."
                )
                reason = "查看研究切片。" if zh else "Open the study section."
            parts.append(label + " · " + msg)
            records.append(
                dict(
                    title=label,
                    kind="Spatial RNA",
                    url="/spatial?" + urlencode(params),
                    finding=reason,
                    stats=dict(row),
                )
            )
    if req.infer:
        parts.append(
            "这里报告配对差，未检验组间显著性。"
            if zh
            else "These are descriptive paired differences. No group significance test was performed."
        )
    if (
        len(req.metrics) == 2
        and req.level == "default"
        and any(r["stats"]["n_detection"] for r in records)
    ):
        parts.append(
            "检出率衡量阳性位置占比，Moran’s I 衡量邻近位置的表达相似性。"
            if zh
            else "Detection is the fraction of positive spots. Moran’s I measures expression similarity between neighboring spots."
        )
    return sep.join(parts), records


def respond(a, q, h, req, start, online, emit, catalog):
    if req.needs not in ("unmatched", "format") and (
        req.needs or all(g in route.GENES for g in req.genes)
    ):
        return space336.respond(a, q, h, req, start, online, emit)
    zh = bool(re.search("[一-鿿]", q))

    def tr(c, e):
        return c if zh else e

    records = []
    follow = ""
    status = req.needs
    if req.needs == "format":
        text = tr(
            "THRA1/BTR 是面板中的一个原始名称。当前比较页不接受斜杠，无法对该项进行比较。",
            "THRA1/BTR is a single feature name in the panel. The comparison page cannot accept a slash in a symbol.",
        )
    elif req.needs == "unmatched":
        text = tr(
            "两个皮肤面板中都没找到这个符号，请核对原始基因名。未匹配不能解释为零表达。",
            "Neither skin panel matched this symbol. Check the deposited gene name. A missing match does not indicate zero expression.",
        )
    else:
        try:
            facts = catalog.read(req)
            text, records = render(req, facts, zh)
        except (OSError, KeyError, TypeError, ValueError, IndexError):
            status = "unverified"
            text = tr(
                "当前未能核对切片、面板和供者关系，暂不报告配对结果。",
                "The sections, panel and donor mapping could not be reconciled. Paired results are unavailable.",
            )
        if records:
            if len(req.projects) == 1 and req.disease == "Psoriasis":
                follow = tr("跨研究比较这两个指标", "Compare both measures across studies")
            elif req.level == "donors":
                follow = tr("检出率和空间聚集的方向一致吗？", "Do detection and Moran’s I agree?")
            elif req.level != "sections":
                follow = tr("有多少配对供者？", "How many paired donors?")
    dx = route.DX.get(req.disease)
    context = dict(
        genes=list(req.genes),
        diseases=[dx[1]] if dx else [],
        sites=["Skin"],
        accessions=list(req.projects),
        zh=zh,
        origin=start,
    )
    extra = dict(
        space340=dict(
            projects=list(req.projects),
            disease=req.disease,
            genes=list(req.genes),
            level=req.level,
            metrics=list(req.metrics),
            needs=status,
        )
    )
    data = molecule292.answer(
        a,
        q,
        h,
        context,
        "paired spatial skin",
        340,
        False,
        emit,
        text,
        records,
        follow=follow,
        extra=extra,
    )
    # The opt-in literature query contains catalog entities only. No user prose or history is sent.
    if online and records and all(r["stats"]["n_detection"] for r in records):
        from research68 import search

        data["literature"] = search(
            " ".join(
                [req.disease, *req.genes, "spatial transcriptomics lesional skin", *req.projects]
            ),
            5,
        )
        for i, item in enumerate(data["literature"]["items"], 1):
            item["id"] = "W" + str(i)
    return data


def install(assistant65, sp):
    if getattr(assistant65, "_space340", False):
        return
    catalog = Catalog(sp, getattr(assistant65, "dx", None))
    old = assistant65.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None and isinstance(question, str) and 0 < len(question) <= 256:
            h = history or ()
            req, start = resolve(question, h, catalog)
            if req:
                return respond(assistant65, question, h, req, start, online, emit, catalog)
        return old(question, online, emit, history, chart)

    assistant65.run = run
    assistant65._space340 = True
