"""One explicit selection per measured project and case-control contrast."""

from functools import wraps
from collections import defaultdict
import context341
import controls349
import estimable344
import molecule292 as mol
import subset307 as sub
from . import actions


def _menu(a, q, h, s, rows, emit):
    groups = defaultdict(dict)
    for r in rows:
        act = actions.action(r)
        if act.code:
            groups[act.project][act.code] = r
    gene, zh = s["genes"][0], s["zh"]
    n = len(set(r["key"] for r in rows))
    if n == 1:
        project = rows[0]["project"]
        found = groups.get(project)
        if len(rows) == 2 and found and len(found) == 2:
            d = controls349._options(a, q, h, dict(s, only=[project]), found, emit)
            # Preserve the shared-control explanation. Label both choices
            # with their accession because the study may not be narrowed yet.
            d["result"]["options102"] = [actions.button(r, zh) for r in rows]
            return d
    text = (
        f"{gene} 有 {n} 张矩阵、{len(rows)} 组比较。请选择要核对的分组。"
        if zh
        else f"Choose a comparison for {gene} from {n} matrices ({len(rows)} comparisons)."
    )
    for project, pair in groups.items():
        if len(pair) == 2:
            text += ("" if zh else " ") + project + " · " + controls349._reuse(pair, zh)
    d = mol.answer(a, q, h, dict(s, accessions=[]), "matrix choice", 352, False, emit, text, [])
    d["result"]["options102"] = [actions.button(r, zh) for r in rows]
    return d


def _values(a, q, h, s, r, emit):
    arm = actions.action(r)
    if arm.code and r["effect_status"] == "tested":
        return controls349._selected(a, q, h, s, {arm.code: r}, arm.code, emit, True)
    # Reuse S344's validated row mappings. Give the actual comparison a
    # distinct direct link, without creating a second statistical result.
    d = estimable344._reply(a, q, h, s, None, True)
    if not d or not d["records"]:
        return d
    if r["effect_status"] == "tested":
        title = r["case"] + " vs " + r["ref"]
        finding = "查看基因层面的组间比较。" if s["zh"] else "Open the gene-level comparison."
        rec = dict(
            title=title,
            kind="Comparison",
            finding=finding,
            url=r["url"],
            stats=dict(project=r["project"], gene=r["gene"]),
        )
        d = mol.answer(
            a,
            q,
            h,
            dict(s, accessions=[r["project"]]),
            "expression rows",
            352,
            False,
            emit,
            d["result"]["answer"],
            [d["records"][0], rec, *d["records"][1:]],
        )
    elif emit:
        emit(
            dict(
                phase="database",
                preview=d["result"]["answer"],
                records=d["records"],
                scope=d["scope"],
                memory=d["memory"],
            )
        )
    return d


def _expired(a, q, emit):
    zh = q.startswith("查看")
    text = (
        "请重新选择当前基因的表达矩阵。"
        if zh
        else "Select an expression matrix for the current gene again."
    )
    s = dict(genes=[], sites=[], diseases=[], accessions=[], origin=0, zh=zh)
    return mol.answer(a, q, (), s, "matrix choice", 352, False, emit, text, [])


def _history(h):
    # S349's existing subtype tracker recognizes the source comparison.
    out = []
    for turn in h:
        v = actions.candidate(turn["question"])
        if v and v[0].code:
            prompt = controls349.choices.prompt(controls349.choices.ARMS[v[0].code], False)
            turn = dict(turn, question=prompt)
        out.append(turn)
    return out


def install(assistant65):
    if getattr(assistant65, "_pick352", False):
        return
    edits, coverage = context341.edits, context341.measurements
    original_rna, old_parse, old_reply, base_parse = (
        context341._rna,
        edits.parse,
        coverage.reply,
        sub.parse,
    )

    @wraps(base_parse)
    def parse(a, q):
        picked = actions.candidate(q)
        if picked:
            item, _ = picked
            return dict(only=[item.project], ref=item.control, intent="direction")
        return base_parse(a, q)

    @wraps(old_parse)
    def edit(q):
        if actions.candidate(q):
            return edits.Edit(q)
        if actions.menu(q):
            return edits.Edit("Which group is higher?", explain=True)
        return old_parse(q)

    @wraps(old_reply)
    def reply(a, q, h, s, emit):
        chosen = actions.candidate(q)
        requested = actions.requested(q)
        valid = not s["invalid"] and len(s["genes"]) == len(s["diseases"]) == len(s["sites"]) == 1
        if chosen:
            item, gene = chosen
            if valid and s["genes"] == [gene] and s["diseases"] == [item.dx]:
                rows = [r for r in actions.available(s) if actions.action(r) == item]
                if len(rows) == 1:
                    return _values(a, q, h, s, rows[0], emit)
            return _expired(a, q, emit)
        if valid and requested and (len(s["only"]) != 1 or actions.menu(q)):
            if actions.switch(q):
                s = dict(s, only=[])
            rows = actions.available(s)
            if len(rows) > 1:
                return _menu(a, q, h, s, rows, emit)
            if len(rows) == 1:
                r = rows[0]
                return _values(a, q, h, dict(s, only=[r["project"]]), r, emit)
            if actions.menu(q):
                gene = s["genes"][0]
                text = (
                    f"当前筛选范围没有可核对的 {gene} 表达矩阵。"
                    if s["zh"]
                    else f"No measured {gene} matrix matches the current filters."
                )
                return mol.answer(a, q, h, s, "matrix choice", 352, False, emit, text, [])
        scoped = len(s["only"]) == 1 and s["only"][0] in controls349.choices.SCOPE
        return old_reply(a, q, _history(h) if scoped else h, s, emit)

    @wraps(original_rna)
    def rna(a, q, h, online, emit):
        if actions.ACTION.fullmatch(q):
            # Reconstruct the previous menu from the submitted questions.
            # Never trust a stale label, a prior answer or a client scope.
            if not h or h[-1].get("reset") or not actions.requested(h[-1]["question"]):
                return _expired(a, q, emit)
            d = original_rna(a, h[-1]["question"], h[:-1], False, None)
            if not d or not any(x["prompt"] == q for x in d["result"].get("options102", [])):
                return _expired(a, q, emit)
        return original_rna(a, q, h, online, emit)

    sub.parse = parse
    edits.parse = edit
    coverage.reply = reply
    context341._rna = rna
    assistant65._pick352 = True
