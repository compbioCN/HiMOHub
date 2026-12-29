"""Select an exact control or disease subtype when a matrix has two relevant contrasts."""

from functools import wraps
import cached46
import context341
import estimable344
import molecule292 as mol
import rnaeffects300 as db
import subset307 as sub
from . import choices


def _rows(gene, dx, site, project):
    found = {}
    for r in db.lookup(gene, dx, site, "any")["rows"]:
        if r["project"] != project or r["kind"] != "array":
            continue
        for code, arm in choices.ARMS.items():
            if (project, dx, r["case"], r["ref"], r["control"]) == (
                arm.project,
                arm.dx,
                arm.case,
                arm.ref,
                arm.control,
            ):
                if code in found:
                    return {}
                found[code] = r
    if len(found) != 2 or len({r["key"] for r in found.values()}) != 1:
        return {}
    return found


def _reuse(found, zh):
    def shared(group):
        blocks = []
        for r in found.values():
            cols = cached46.svc.INDEX[r["key"]]["fields"][r["field"]][r[group]]
            blocks.append(set(cols))
        return len(blocks[0] & blocks[1])

    a, b = shared("case"), shared("ref")
    if not (a or b) or (a and b):
        return ""
    en = "RA" if a else "healthy control"
    if zh:
        return f"两组比较共用 {a or b} 份{'类风湿关节炎' if a else '健康对照'}测量。"
    return f"The comparisons share {a or b} {en} measurements."


def _options(a, q, h, s, found, emit):
    zh = s["zh"]
    project = s["only"][0]
    gene = s["genes"][0]
    text = (
        f"{project} 的 {gene} 有两种比较，请选择一项。"
        if zh
        else f"Choose a comparison for {gene} in {project}. "
    ) + _reuse(found, zh)
    options = []
    for code, r in found.items():
        arm = choices.ARMS[code]
        n1, n2 = r["n1"], r["n2"]
        label = (
            arm.zh + f" · {n1} 与 {n2} 份测量" if zh else arm.en + f" · {n1} vs {n2} measurements"
        )
        options.append(
            dict(label=label, prompt=choices.prompt(arm, zh), population="arm349-" + code)
        )
    d = mol.answer(
        a, q, h, dict(s, accessions=[project]), "comparison choice", 349, False, emit, text, []
    )
    d["result"]["options102"] = options
    return d


def _selected(a, q, h, s, found, code, emit, probes):
    r = found[code]
    zh = s["zh"]

    def t(c, e):
        return c if zh else e

    gene = r["gene"]
    label = choices.ARMS[code]
    heading = " · ".join([r["project"], gene, label.zh if zh else label.case + " vs " + label.ref])

    def answer(text, records=()):
        return mol.answer(
            a,
            q,
            h,
            dict(s, accessions=[r["project"]]),
            "selected comparison",
            349,
            False,
            emit,
            heading + " · " + text,
            list(records),
        )

    if s["donors"]:
        return answer(
            t(
                "该比较按测量值检验，没有供者级结果。",
                "This comparison uses measurements. No donor-level result is available.",
            )
        )
    if r["effect_status"] != "tested":
        return answer(t("所选比较没有可用检验。", "No test is available for this comparison."))
    n, m = r["test_n1"], r["test_n2"]
    fmt = sub.t3.fmt
    values = " · ".join(
        [sub.t3.effect(r), r["scale"], f"P = {fmt(r['p'])}", f"BH q = {fmt(r['q'])}"]
    )
    evidence = " · ".join(
        [f"{r['case']} vs {r['ref']}", t(f"{n} 与 {m} 份测量", f"{n} vs {m} measurements"), values]
    )
    records = [
        dict(
            kind="Microarray",
            title=r["project"] + " · " + gene,
            url=r["url"],
            stats=r,
            finding=evidence,
        )
    ]
    if probes:
        p = estimable344.rows.get(r)
        if not p:
            return answer(
                t("没有可逐行核实的矩阵。", "The source rows could not be verified."), records
            )
        msg = estimable344._summary(r, p, zh)
        # Keep the gene-level test as the sole statistic. Source rows carry no tests.
        url = estimable344.rows.link(r, gene)
        records.append(
            dict(
                kind="Gene values",
                title=gene,
                url=url,
                finding=t("逐份测量的基因值。", "Gene values for each measurement."),
                stats=dict(
                    source_rows=p["source_rows"],
                    variable_rows=p["variable_rows"],
                    project=r["project"],
                    gene=gene,
                ),
            )
        )
        for src in p["source"]:
            if src["accessible"]:
                feature = src["feature"]
                records.append(
                    dict(
                        kind="Source row",
                        title=feature,
                        url=estimable344.rows.link(r, feature),
                        finding=t(f"矩阵第 {src['row']} 行", f"Matrix row {src['row']}"),
                        stats=dict(src),
                    )
                )
        return answer(msg, records)
    intent = s["intent"]
    if intent == "size":
        msg = t(
            f"两组分别有 {n} 和 {m} 份测量，无法据此确定独立供者人数。",
            f"The groups have {n} and {m} measurements. These counts do not establish the number of distinct donors.",
        )
    elif intent == "reuse":
        msg = _reuse(found, zh)
    elif intent == "adjusted":
        metric = s["metric"]
        cut = s["cut"]
        met = int(r[metric] < cut)
        rule = ("BH q" if metric == "q" else t("原始 P", "raw P")) + f" < {cut:g}"
        msg = t(f"{met}/1 组达到 {rule}。", f"{met} of 1 comparisons met {rule}.")
    else:
        group = r["case"] if r["effect"] > 0 else r["ref"]
        msg = (
            t(f"{group} 组较高。", f"{group} was higher.")
            if r["effect"]
            else t("两组均值相同。", "The group means were equal.")
        )
        if intent == "interval":
            msg += f" 95% CI [{fmt(r['lo'])}, {fmt(r['hi'])}]."
        msg += (
            t("达到 BH q < 0.05。", " The comparison met BH q < 0.05.")
            if r["q"] < 0.05
            else t("未达到 BH q < 0.05。", " The comparison did not meet BH q < 0.05.")
        )
    if intent in ("size", "reuse"):
        return answer(msg, records)
    return answer(msg + " " + values, records)


def handle(a, q, h, s, emit):
    now = choices.select(q)
    if now in choices.ARMS or now == "all":
        requested = choices.ARMS["internal" if now == "all" else now]
        valid = (
            s["only"] == [requested.project]
            and requested.project not in s["exclude"]
            and s["diseases"] == [requested.dx]
            and s["sites"] == [choices.SCOPE[requested.project][1]]
            and s["kind"] in ("", "array")
            and s["control"] in ("both", "any", requested.control)
        )
        if not valid:
            zh = s["zh"]
            msg = (
                f"当前筛选范围与 {requested.project} 的比较不匹配，请先指定疾病和项目。"
                if zh
                else f"The current filters do not match this comparison in {requested.project}. Specify the disease and study first."
            )
            return mol.answer(
                a,
                q,
                (),
                dict(s, origin=0, accessions=[]),
                "comparison scope",
                349,
                False,
                emit,
                msg,
                [],
            )
    if (
        len(s["only"]) != 1
        or len(s["genes"]) != 1
        or s["invalid"]
        or s["kind"] not in ("", "array")
    ):
        return
    project = s["only"][0]
    if project not in choices.SCOPE or project in s["exclude"]:
        return
    dx, site = choices.SCOPE[project]
    if s["diseases"] != [dx] or s["sites"] != [site]:
        return
    arm = choices.trace(q, h)
    probe = choices.evidence(q, h)
    if dx == "RA" and not now and arm in ("healthy", "oa"):
        arm = {"healthy": "healthy", "OA": "oa"}.get(s["control"])
    if dx == "RA" and not arm and h and choices.evidence(h[-1]["question"], h[:-1]):
        arm = now = choices.control(q)
    if not arm and not probe:
        return
    if arm == "all":
        return
    if arm in choices.ARMS and choices.ARMS[arm].project != project:
        return
    if (
        not arm
        and s["control"] not in ("both", "any")
        and not (dx == "AtD" and s["control"] == "healthy")
    ):
        return
    found = _rows(s["genes"][0], dx, site, project)
    if not found:
        return
    if arm not in choices.ARMS:
        if s["donors"] or not all(r["status"] == "measured" for r in found.values()):
            return
        return _options(a, q, h, s, found, emit)
    return _selected(a, q, h, s, found, arm, emit, probe or bool(now))


def install(assistant65):
    if getattr(assistant65, "_controls349", False):
        return
    edits = context341.edits
    coverage = context341.measurements
    original_rna = context341._rna
    old_parse, old_reply = edits.parse, coverage.reply

    @wraps(old_parse)
    def parse(q):
        code = choices.select(q)
        if code:
            normalized = {"healthy": "healthy controls only", "oa": "OA controls only"}.get(
                code, "Which group is higher?"
            )
            return edits.Edit(normalized)
        return old_parse(q)

    @wraps(old_reply)
    def reply(a, q, h, s, emit):
        d = handle(a, q, h, s, emit)
        return d if d is not None else old_reply(a, q, h, s, emit)

    @wraps(original_rna)
    def rna(a, q, h, online, emit):
        d = original_rna(a, q, h, online, emit)
        if d is None and "·" in q and (code := choices.select(q)) in choices.ARMS:
            # A stored button may be replayed after changing studies. S307
            # rejects an OA reference for a non-RA disease before handle().
            arm = choices.ARMS[code]
            zh = any("一" <= c <= "鿿" for c in q)
            msg = (
                f"请先指定 {arm.project} 中要比较的基因和疾病。"
                if zh
                else f"First select a gene and disease in {arm.project}."
            )
            scope = dict(origin=0, genes=[], diseases=[], sites=[], accessions=[arm.project], zh=zh)
            return mol.answer(a, q, (), scope, "comparison scope", 349, False, emit, msg, [])
        return d

    edits.parse = parse
    coverage.reply = reply
    context341._rna = rna
    assistant65._controls349 = True
