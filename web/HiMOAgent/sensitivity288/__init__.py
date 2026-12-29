"""Keep the original program intact. Assess a single measured member on demand."""

from functools import wraps
from pathlib import Path
from urllib.parse import urlencode
import time, re
import profile284, leave288

D = Path(__file__).resolve().parent


def summary(svc, d, z):
    gene = leave288.matches(svc, d, z)
    if not gene or gene != d.get("without288"):
        raise ValueError("Select a single measured member of this score.")
    new = leave288.adjust(svc, d, z)
    status = new.get("reason288")
    info = new["loo288"]
    resp = dict(meta=info, reason=status, rows=[])
    if not status:
        units = z["units274"]
        adj = new["units274"]
        field = z["field274"]
        if len(adj) != len(units) or len(z["by_arm"]) != len(new["by_arm"]):
            raise ValueError("Inconsistent analysis units.")
        for a, b in zip(units, adj):
            if any(a.get(k) != b.get(k) for k in (field, "columns", "unit", "id")):
                raise ValueError("Changed group membership.")
        observed = {}
        for a, b in zip(units, adj):
            name = a.get(field) if field else "All samples"
            u = observed.setdefault(name, [0, 0, 0])
            if not (a["used"] and b["used"]):
                continue
            u[0] += 1
            if a["used"] != b["used"]:
                u[1] += 1
            if set(a["used"]) & set(b["used"]):
                u[2] += 1
        for a, b in zip(z["by_arm"], new["by_arm"]):
            arm = a["arm"]
            if arm != b["arm"]:
                raise ValueError("Unexpected group.")
            common, changed, shared = observed.get(arm, (0, 0, 0))
            row = dict(
                arm=arm,
                unit=a.get("unit") or units[0]["unit"],
                common=common,
                changed=changed,
                shared_samples=shared,
            )
            for prefix, g in [("before_", a), ("after_", b)]:
                row.update(
                    {
                        prefix + t: g.get(t)
                        for t in ("n", "rho", "p", "holm", "trials", "exact", "reason281")
                    }
                )
            resp["rows"].append(row)
    tok = z.get("profile284")
    if tok:
        with profile284.lock:
            if tok in profile284.store:
                expire, rec = profile284.store[tok]
                if expire > time.monotonic():
                    rec.update(
                        check288=dict(resp), url=rec["url"] + "&" + urlencode(dict(without288=gene))
                    )
                    resp["profile284"] = tok
                    resp["url"] = rec["url"]
    return resp


def reply(q, history, chart, rec):
    obj = profile284.respond(q, history, chart, "show")
    if not obj["records"]:
        return obj
    check = rec["check288"]
    zh = obj["scope"]["zh"]

    def tr(c, e):
        return c if zh else e

    m = check["meta"]
    gene = m["gene"]
    ev = obj["result"]["evidence"][0]
    r = obj["records"][0]
    title = tr("查看扣除前后", "Open sensitivity check") + " · " + gene
    head = m["program"] + " × " + rec["labels"][1] + " · "
    if check["reason"]:
        text = tr(f"无法去掉 {gene} 后重算。", f"The score without {gene} could not be evaluated. ")
        evidence = check["reason"]
    else:
        rows = check["rows"]
        done = [g for g in rows if g["after_holm"] is not None]
        passing = [g for g in done if g["after_holm"] < 0.05]
        text = tr(
            f"从评分中扣除 {gene} 后，{len(done)} 个可检验组中有 {len(passing)} 个组的 Holm P < 0.05。",
            f"After removing {gene} from the score, {len(passing)} of {len(done)} estimable groups had Holm P < 0.05.",
        )
        if not done:
            text = tr(
                f"去掉 {gene} 后没有可估计相关性的组。",
                f"No group was estimable after removing {gene}.",
            )
        if any(
            g["before_n"] != g["common"] or g["after_n"] != g["common"] or g["changed"]
            for g in rows
        ):
            text += tr("两次有完整数据的观测并不完全相同。", " The complete observations changed.")

        def f(x):
            return "–" if x is None else f"{x:.4g}"

        def change(g, k):
            return f(g["before_" + k]) + " → " + f(g["after_" + k])

        evidence = " · ".join(
            g["arm"]
            + " ("
            + tr("供者", "donors")
            + ")"
            + " ρ "
            + change(g, "rho")
            + ", n "
            + change(g, "n")
            + ", Holm P "
            + change(g, "holm")
            if g["unit"] == "donor"
            else g["arm"]
            + " ("
            + tr("测量", "measurements")
            + ") ρ "
            + change(g, "rho")
            + ", n "
            + change(g, "n")
            + ", Holm P "
            + change(g, "holm")
            for g in rows[:3]
        )
        if len(rows) > 3:
            evidence = tr("前 3 组 ", "First 3 groups ") + evidence
    obj["result"]["answer"] = head + text
    obj["view71"]["label"] = ev["label"] = r["title"] = obj["memory"]["topic"] = title
    ev["text"] = r["finding"] = evidence
    r["stats"].update(leave288=check)
    return obj


def install(cached, agent):
    if hasattr(agent, "_check288"):
        return
    svc = cached.svc
    bulk = svc.bulk
    old = bulk.query

    def query(d):
        z = old(d)
        if d.get("view") == "trace" and "by_arm" in z and d.get("gene", "").startswith("SET."):
            if d.get("without288"):
                return summary(svc, d, z)
            match = leave288.matches(svc, d, z)
            if match:
                return dict(z, member288=match)
        return z

    previous = agent.run

    @wraps(previous)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            type(chart) is dict
            and set(chart) == {"token", "kind"}
            and chart["kind"] == "profile284"
            and isinstance(chart["token"], str)
        ):
            exclude = bool(
                re.fullmatch(
                    r"(?:请|那|如果|把|这次|可以|再|试试)*(?:去掉|去除|扣除|排除|剔除|移除|不含)(?:这个|该|目标|自身|同一|所选|它|此)*(?:基因|指标)?(?:之后|以后|后|再算|重算|呢|如何|怎么样|结果|还有相关吗|相关性|还显著吗)*[？?。]?|(?:what (?:if|happens if) (?:we )?)?(?:remove|exclude|without|after removing|after excluding) (?:this |that |the )?(?:gene|member|it)[.?]?",
                    question.strip(),
                    re.I,
                )
            )
            with profile284.lock:
                deadline, rec = profile284.store.get(chart["token"], (0, None))
            if rec and deadline > time.monotonic() and rec["shared"]:
                if "check288" in rec and (exclude or profile284.intent(question) == "show"):
                    return reply(question, history or (), chart, rec)
                if exclude:
                    data = profile284.respond(question, history or (), chart, "show")
                    if data["records"]:
                        g = rec["labels"][1].split(" · ")[0]
                        data["result"]["answer"] = (
                            f"当前展示含 {g} 的原始分数。打开原图后选择 Check without {g} 可重新计算。"
                            if data["scope"]["zh"]
                            else f"This score includes {g}. Return to the plot and select Check without {g} to recalculate."
                        )
                    return data
        return previous(question, online, emit, history, chart)

    agent.run = run
    bulk.query = query
    agent._check288 = True


def build(out):
    for asset, patches in {
        "bk31.js": [
            (
                "       ask.onclick=()=>{if(current())window.askProfile284?.(z.profile284)}",
                (D / "sensitivity.js").read_text(),
            )
        ],
        "agent65.js": [
            (
                "         tsv.textContent=tr('Correlations TSV','组内相关 TSV')",
                "         tsv.textContent=s.leave288?tr('Original correlations TSV','原始相关 TSV'):tr('Correlations TSV','组内相关 TSV')",
            )
        ],
    }.items():
        code = (D.parents[1] / "frontend/agent_context" / asset).read_text()
        for old, new in patches:
            assert code.count(old) == 1
            code = code.replace(old, new)
        (out / asset).write_text(code)
