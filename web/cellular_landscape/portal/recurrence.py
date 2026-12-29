"""Query original discovery tests and recompute directional partial conjunction for any eligible gene."""

import re, sqlite3
from engine import answer, records, R


def recurrence(sym, cl, skip=""):
    sym = sym.upper()
    with sqlite3.connect((R / "genome.sqlite").as_uri() + "?mode=ro", uri=True) as db:
        db.row_factory = sqlite3.Row
        ids = {int(r["id"]) for r in records("sample_anchor") if r["cluster"].lower() == cl.lower()}
        dataset = [
            dict(r)
            for r in db.execute(
                'select gene,cluster,dx,disease,m."case" cases,ref,tissue,modality,logFC,lo,hi,pvalue,q,project,block,tag,id from de join models m using(id) where gene=? order by pvalue',
                (sym,),
            )
            if r["id"] in ids
        ]
    if skip and skip not in {r["dx"] for r in dataset}:
        return answer("recurrence", status="absent_exclusion")
    rows = [r for r in dataset if r["dx"] != skip]
    parts = []
    for tech in ("cell", "nucleus"):
        sub = [r for r in rows if r["modality"] == tech]
        n = len(sub)
        if n < 2:
            continue
        assert len(set(r["block"] for r in sub)) == n == len(set(r["dx"] for r in sub))
        for sign in [1, -1]:
            p = min(
                1,
                (n - 1)
                * sorted(
                    (r["pvalue"] / 2 if sign * r["logFC"] > 0 else 1 - r["pvalue"] / 2) for r in sub
                )[1],
            )
            parts.append(f"{tech} {'up' if sign == 1 else 'down'} P = {p:.3g}")
            for r in sub:
                r["p_up" if sign > 0 else "p_down"] = p
    hits = [
        r
        for r in records("replicated")
        if r["gene"].upper() == sym and r["cluster"].lower() == cl.lower()
    ]
    note = "Two or more source groups and diseases, per assay. Recomputed directional P values are unadjusted. Each row gives a within-contrast q. Confidence intervals apply to log2 fold changes."
    if skip:
        note += " Omitted diagnosis " + skip + "."
    elif hits:
        note += (
            " Original screen, BH q < 0.05 for "
            + ", ".join(
                sorted(
                    set(
                        r["modality"] + (" up " if r["sign"] == "1" else " down ") + r["adj"]
                        for r in hits
                    )
                )
            )
            + "."
        )
    else:
        note += " No discovery in the original adjusted screen."
    return answer(
        "recurrence",
        " · ".join(parts),
        rows,
        "ok" if parts else "insufficient_sources",
        [r["project"] for r in rows],
        ["models", "sample_anchor", "replicated"],
        note,
    )


def ask(q):
    q = q.strip().rstrip("?？。")
    z = re.fullmatch(
        r"(?:recur|repeat|复算)\s+([a-z0-9.-]+)\s+([a-z0-9.]+)(?:\s+(?:omit|排除)\s+(\d\d\.\d\d))?",
        q,
        re.I,
    )
    if z:
        return recurrence(*z.groups(""))
    z = re.fullmatch(
        r"(?:does |is )?([a-z0-9.-]+) (?:recur|recurring) (?:across diseases )?in (monocytes|macrophages|T cells|B cells|plasma cells)|([a-z0-9.-]+)\s*在(髓系细胞|单核细胞|T细胞|B细胞|浆细胞)中(?:是否|能否)?跨病种重复",
        q,
        re.I,
    )
    if z:
        k = (z[2] or z[4]).lower()
        cl = {
            "t cells": "T",
            "b cells": "B",
            "plasma cells": "Plasma",
            "t细胞": "T",
            "b细胞": "B",
            "浆细胞": "Plasma",
        }.get(k, "MonoMac")
        return recurrence(z[1] or z[3], cl)
    return None
