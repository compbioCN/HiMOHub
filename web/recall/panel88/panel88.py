"""Trace a multi-gene answer to each eligible donor model, including gaps."""

from pathlib import Path
import re, subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FAILED = re.compile(
    r"^(?:(?:哪些(?:项目|模型)?|哪几个|哪些比较|哪几个模型)(?:未|没有|没)通过(?:BH\s*)?(?:校正|多重校正)|which (?:ones?|models?|comparisons?|projects?) (?:did not pass|failed|didn.t pass)(?: (?:bh |multiple-testing )?correction)?)[?.。 ]*$",
    re.I,
)
PANEL_Q = re.compile(
    "缺少|缺乏|没有证据|没有检验|未检验|无检验|未测|lack|missing|not tested|untested", re.I
)


def install(agent):
    if getattr(agent, "_panel88", False):
        return agent
    from quality87 import multi87
    import free86, scope85, clinical70
    from privacy import privacy81

    old = agent.run

    def extended(q, h):
        if not h or len(q) > 120 or free86.RESET.search(q) or free86._ordinal(q) is not None:
            return
        if FAILED.fullmatch(q):
            task = multi87.resolve(agent, "哪些项目支持?", h)
            if task:
                return task
        if not PANEL_Q.search(q):
            return
        chosen = multi87.follow(agent, q)
        if not chosen or len(chosen) not in (2, 3):
            return
        previous = free86.normalize(h[-1]["question"])
        earlier = free86.resolve(agent, previous, h[:-1])
        if not earlier:
            return
        view = earlier[0]
        try:
            return [
                agent.views71.validate(dict(view, gene=g)) for g in agent.route(q)["genes"]
            ], len(h)
        except (KeyError, ValueError):
            return

    def annotate(d, views, q):
        first = views[0]
        eligible = scope85.subset(agent.views71, first, clinical70.catalog(dx=first["dx"]))
        # A missing gene has no inferential record. Keep its denominator and scope
        # out of the evidence records, in a separate list of eligible model keys.
        keys = (
            "project",
            "key",
            "source",
            "case",
            "ref",
            "n_case",
            "n_ref",
            "n_donors",
            "paired",
            "tissue",
            "tier",
        )
        meta = [{k: r.get(k) for k in keys} for r in eligible]
        links = []
        for v in views:
            g = v["gene"]
            rows = [r["stats"] for r in d["records"] if r["gene"] == g]
            _, url, _ = agent.views71.context(v)
            n, _, _, up, down = scope85.signs(rows)
            links.append(dict(gene=g, view=url, tested=n, up=up, down=down))
        d["panel88"] = dict(
            dx=first["dx"],
            site=first["site70"],
            population=first["cell84"],
            reference=first["category"],
            eligible=meta,
            links=links,
        )
        if FAILED.fullmatch(q):
            zh = d["scope"]["zh"]
            lines = [d["memory"]["topic"]]
            failed = []
            for panel in links:
                g = panel["gene"]
                matched = [
                    r for r in d["records"] if r["gene"] == g and r["stats"]["q"] is not None
                ]
                hits = [r for r in matched if r["stats"]["q"] >= 0.05]
                failed.extend(hits)
                if not panel["tested"]:
                    msg = "无检验结果" if zh else "No test reported"
                elif not matched:
                    msg = "无校正结果" if zh else "No adjusted values"
                else:
                    names = ", ".join(
                        dict.fromkeys(scope85.brief(r["stats"]["project"]) for r in hits)
                    )
                    msg = (
                        f"{len(hits)}/{len(matched)} "
                        + ("个模型未通过校正" if zh else "models did not pass correction")
                        + (" (" + names + ")" if names else "")
                    )
                lines.append(g + " " + msg)
            d["result"].update(
                answer=" · ".join(lines) + ("。" if zh else ". ") + " BH q ≥ 0.05.",
                evidence=[
                    dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"])
                    for r in failed[:4]
                ],
                ids=[r["id"] for r in failed],
            )
        return d

    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is not None:
            return old(question, online, emit, history, chart)
        q = free86.normalize(question)
        task = extended(q, history)
        if task:
            views, origin = task
            d = multi87.answer(agent, q, views, history, origin)
            if online is True and not privacy81.offline(q):
                p = agent.route(q)
                p.update(d["scope"])
                terms = agent.literature_terms(p)
                d["literature"] = (
                    free86.search(terms, 5) if terms else dict(status="no_terms", items=[])
                )
            return annotate(d, views, q)
        d = old(question, online, emit, history, chart)
        if (
            d.get("version") == "HiMOAgent 87"
            and not d.get("view71")
            and d.get("memory", {}).get("intent") == "donor"
        ):
            task = multi87.resolve(agent, q, history)
            if task:
                return annotate(d, task[0], q)
        return d

    agent.run = run
    agent._panel88 = True
    return agent


def build(out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    script = (ROOT / "answer_verification/public/agent65.js").read_text()

    def replace(a, b):
        nonlocal script
        if script.count(a) != 1:
            raise ValueError(a)
        script = script.replace(a, b)

    replace(
        " function report(d,q){", (HERE / "panel88.js").read_text() + "\n function report(d,q){"
    )
    replace("d.date,d.memory?.topic,d.view71", "d.date,d.memory?.topic,...trace88(d),d.view71")
    replace("return [a.answer,d.view71", "return [a.answer,...trace88(d),d.view71")
    replace(
        "   if(data.view71)body+",
        "   if(data.panel88)body+=panel88(data,zh)\n   if(data.view71)body+",
    )
    replace(
        "&&(data.records?.length||papersFound.length)",
        "&&(data.panel88||data.records?.length||papersFound.length)",
    )
    mark = "   trim82(root,data,q,older,zh)"
    replace(mark, mark + "\n   if(data.panel88)bind88(root,data)")
    css = (
        (ROOT / "query_scope/public/agent65.css").read_text()
        + "\n"
        + (HERE / "panel88.css").read_text()
    )
    subprocess.run(["node", "--check", "-"], input=script, text=True, check=True)
    for name, s in [("agent65.js", script), ("agent65.css", css)]:
        dest = out / name
        if dest.exists() and dest.read_text() == s:
            continue
        temp = dest.with_suffix(".tmp" + dest.suffix)
        temp.write_text(s)
        temp.replace(dest)
