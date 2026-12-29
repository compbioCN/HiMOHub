"""Record-choice sensitivity within one named donor in one spatial study."""

from fractions import Fraction
from itertools import product
from statistics import median
import re
from ask403.response import links, fmt, delta, label
from ask403.scope import NAMES
from spacepair394.schema import registry, SourceError, require
import spacepair394


def calculate(sp, s):
    d = spacepair394.query(sp, s.ids[0], *s.genes)
    require(d["project"] == s.project)
    rows = [dict(r) for r in d["sections"] if r["donor"] == s.code]
    require(
        tuple(r["id"] for r in rows) == s.ids and all((r["comparison"] or "") == s.dx for r in rows)
    )
    stats = dict(
        project=s.project,
        donor=s.code,
        disease=s.dx,
        source_url=d["source_url"],
        site=d["site"],
        x=d["x"],
        y=d["y"],
        unmeasured=d["unmeasured"],
        sections=rows,
        choices=[],
        observed=None,
        low=None,
        high=None,
        paired_study=d["paired"],
        status=rows[0]["status"],
        anchor=s.ids[0],
    )
    by = {}
    for r in rows:
        sid = r["id"]
        r["url"], tsv = links(d, sid)
        r["spots_url"] = tsv["spots"]
        require(r["status"] == stats["status"])
        if d["unmeasured"]:
            require(r["jointly_measured"] == 0 and r["both"] is None)
        else:
            require(r["jointly_measured"] == r["n_spots"] > 0 and 0 <= r["both"] <= r["n_spots"])
            by[sid] = Fraction(r["both"] * 100, r["n_spots"])
    stats["tables"] = links(d, s.ids[0])[1]
    if d["unmeasured"]:
        return stats
    stats["min_record_pct"] = float(min(by.values()))
    stats["max_record_pct"] = float(max(by.values()))
    if stats["status"] != "included" or not d["paired"]:
        stats["median_pct"] = float(median(by.values()))
        return stats
    group = next(g for g in d["groups"] if g["name"] == s.dx and g["weighting"] == "records")
    person = next(p for p in group["donors"] if p["donor"] == s.code)
    sides = {k: [r for r in rows if r["arm"] == k] for k in ("case", "ref")}
    require(person["status"] == "included" and all(sides.values()))
    med = {}
    for k, values in sides.items():
        ids = [r["id"] for r in values]
        require(ids == person[k]["ids"])
        med[k] = median(by[sid] for sid in ids)
        require(float(med[k]) == person[k]["joint_pct"])
    value = med["case"] - med["ref"]
    require(float(value) == person["delta_pp"])
    stats.update(
        observed=float(value), case_median=float(med["case"]), ref_median=float(med["ref"])
    )
    combos = []
    for a, b in product(sides["case"], sides["ref"]):
        v = by[a["id"]] - by[b["id"]]
        pair = dict(
            case=a["id"],
            ref=b["id"],
            delta_pp=float(v),
            url=a["url"] + "#pair402=" + b["id"] + ".both.0.0",
        )
        combos.append((v, pair))
    combos.sort(key=lambda r: r[0])
    require(combos[0][0] <= value <= combos[-1][0])
    if s.selected:
        stats["selected"] = next(
            pair for v, pair in combos if (pair["case"], pair["ref"]) == s.selected
        )
    stats.update(
        choices=[pair for v, pair in combos],
        low=combos[0][1],
        high=combos[-1][1],
        both_signs=combos[0][0] < 0 < combos[-1][0],
    )
    return stats


def answer(a, q, h, s, emit):
    import spatial_service30 as sp, molecule292

    zh = bool(re.search("[\u4e00-\u9fff]", q))
    t = lambda cn, en: cn if zh else en
    study = registry()[0].get(s.project)
    x, y = s.genes
    meta = dict(
        genes=list(s.genes),
        diseases=[NAMES[s.dx][0]] if s.dx else [],
        accessions=[label(s.project)] if study else [],
        sites=[study["site"]] if study else [],
        zh=zh,
        origin=s.origin,
    )
    info = dict(
        mode="record_choice" if s.choices else "donor",
        x=x,
        y=y,
        project=s.project,
        donor=s.code,
        issue=s.issue,
    )

    def finish(message, records=(), follow=""):
        return molecule292.answer(
            a,
            q,
            h,
            meta,
            "spatial donor records",
            409,
            False,
            emit,
            message,
            list(records),
            follow=follow,
            extra={"donor409": info},
        )

    if s.issue:
        return finish(
            {
                "study": t(
                    "供者编号只在研究内部有效。请补充研究编号和疾病，例如 GSE206391 特应性皮炎。",
                    "Donor codes are study-specific. Give the study and disease, such as GSE206391 atopic dermatitis.",
                ),
                "multiple": t(
                    "请指定一项研究、一个疾病和一个供者编号。",
                    "Specify one study, disease and donor at a time.",
                ),
                "scope": t(
                    "该编号与指定的疾病或组织不匹配，请核对研究、疾病和供者编号。",
                    "This code does not match the disease or tissue. Check the study, disease and donor code.",
                ),
                "different": t(
                    "无法将不同研究或不同供者的记录配成同一人。请分别指定研究与供者编号。",
                    "Records from different studies or donors cannot be matched as one person. Specify the study and donor separately.",
                ),
                "missing": t("这项研究没有该供者编号。", "No such donor code in this study."),
                "ad": t(
                    "如指特应性皮炎，请用 AtD 或疾病全称。",
                    "For atopic dermatitis, use AtD or the full name.",
                ),
                "block": t(
                    "此处按原记录展示单人结果。组织块等权比较请指定 GSE174647 的完整脑皮质队列。",
                    "This view uses each original record. Request the full GSE174647 cortex cohort for block weighting.",
                ),
                "sides": t(
                    "请选择同一供者的一条皮损记录和一条非皮损记录。",
                    "Choose one lesional and one nonlesional record from the same donor.",
                ),
                "code": t(
                    "请指定研究和供者编号，或给出一条记录编号。",
                    "Specify a study and donor code or one record ID.",
                ),
                "row": t(
                    "请同时指定原记录编号和位点行号。",
                    "Give both a record ID and a local spot row.",
                ),
            }[s.issue]
        )
    try:
        z = calculate(sp, s)
    except (SourceError, EOFError, OSError):
        info.update(issue="source")
        return finish(t("未能核实供者与记录的对应关系。", "Could not verify donor records."))
    rows = z["sections"]
    n = len(rows)
    title = (
        label(s.project)
        + " · "
        + s.code
        + " · "
        + (t(NAMES[s.dx][1], s.dx) if s.dx and z["paired_study"] else rows[0]["condition"])
    )
    title += " · " + x + " + " + y
    msg = title + t(
        f"。共 {n} 条同人空间记录。",
        f". {n} spatial record" + ("s" if n != 1 else "") + " from one donor. ",
    )
    follow = ""
    if z["unmeasured"]:
        msg += (
            t("面板未测量 ", "Panel missing ")
            + ", ".join(z["unmeasured"])
            + t("，无法计算同点检出率。", ". Joint detection is unavailable.")
        )
    elif z["observed"] is not None:
        a = fmt(z["case_median"])
        b = fmt(z["ref_median"])
        v = delta(z["observed"])
        msg += t(
            f"同点检出率中位数为皮损 {a}%、非皮损 {b}%，相差 {v} 个百分点。",
            f"Median same-spot detection was {a}% in lesional and {b}% in nonlesional tissue, a difference of {v} pp. ",
        )
        if z.get("selected"):
            a, b = s.selected
            d = delta(z["selected"]["delta_pp"])
            msg += t(
                f"指定记录 {a} 减 {b} 为 {d} 个百分点。",
                f"For the selected records, {a} minus {b} is {d} pp. ",
            )
        if len(z["choices"]) > 1:
            u = delta(z["low"]["delta_pp"])
            w = delta(z["high"]["delta_pp"])
            k = len(z["choices"])
            msg += t(
                f"两侧各选一条共有 {k} 种组合，差值范围 {u} 至 {w} 个百分点。",
                f"Choosing one record per side gives {k} combinations, spanning {u} to {w} pp. ",
            )
            if z["both_signs"]:
                msg += t("选片会改变差异方向。", "Record choice can reverse the direction. ")
            elif z["low"]["delta_pp"] * z["high"]["delta_pp"] > 0:
                msg += t("各组合方向一致。", "All combinations have the same direction. ")
        else:
            msg += t("两侧各一条记录，仅一种组合。", "One record per side gives one combination. ")
    else:
        lead = (
            t("同人缺少另一侧记录。", "No opposite-side record for this donor. ")
            if z["status"] == "unpaired"
            else t("该供者未纳入研究对照。", "This donor is outside the study contrast. ")
            if z["status"] == "outside_contrast"
            else t("独立组设计，无同人配对。", "Independent study groups, no matched tissue. ")
        )
        v = fmt(z["median_pct"])
        u = fmt(z["min_record_pct"])
        w = fmt(z["max_record_pct"])
        msg += lead + t(f"同点检出率中位数 {v}%。", f"Median same-spot detection {v}%. ")
        if n > 1:
            msg += t(f"单条记录范围 {u}% 至 {w}%。", f"Records span {u}% to {w}%. ")
    if not z["unmeasured"]:
        msg += t("一个空间位点可含多个细胞。", "A spot may contain multiple cells.")

    def detail(r):
        val = (
            t("未测", "not measured")
            if r["both"] is None
            else f"{r['both']}/{r['jointly_measured']} ({fmt(r['joint_pct'])}%)"
        )
        return r["id"] + " " + val

    line = " · ".join(detail(r) for r in rows)
    if z["choices"]:
        url = z["tables"]["donors"]
    else:
        url = z["tables"]["sections"]
    return finish(
        msg,
        [dict(kind="Spatial donor records", title=title, url=url, finding=line, stats=z)],
        follow,
    )
