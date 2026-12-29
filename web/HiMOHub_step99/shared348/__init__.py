"""Concordance only. Preserve each source's own tested universe and correction."""

from pathlib import Path
from functools import wraps
import re
import skin342, agreement348
from . import route

D = Path(__file__).resolve().parent


def respond(a, q, h, scope, emit, online):
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))

    def tr(c, e):
        return c if zh else e

    ctx = dict(
        sites=["Skin"], genes=[], diseases=[scope.dx], accessions=[], origin=scope.origin, zh=zh
    )

    def answer(text, records, extra=None, follow=""):
        return mol.answer(
            a,
            q,
            h,
            ctx,
            "cell-specific study agreement",
            348,
            False,
            emit,
            text,
            records,
            extra=extra,
            follow=follow,
        )

    if scope.issue:
        return answer(
            tr(
                "这组比较提供同向结果、两项 BH q < 0.05 和两项原始 P < 0.05，暂不支持指定的筛选。",
                "Available screens are direction agreement, both BH q < 0.05 or both raw P < 0.05. The requested filter is unavailable.",
            ),
            [],
        )
    t = agreement348.query(scope.dx, scope.cell, scope.metric, limit=5)
    ctx["accessions"] = [m["project"] for m in t["models"]]
    is_pso = scope.dx == "PsO"
    contrast = (
        tr("银屑病基线皮损与同人非皮损", "Psoriasis, baseline lesional vs matched nonlesional skin")
        if is_pso
        else tr("系统性硬化症皮肤与健康皮肤", "Systemic sclerosis skin vs healthy skin")
    )
    cell = tr(skin342.NAMES[scope.cell], t["population"])
    rule = {
        "q": tr("同向且各自 BH q < 0.05", "concordant with both BH q < 0.05"),
        "p": tr("同向且各自原始 P < 0.05", "concordant with both raw P < 0.05"),
        "p_only": tr(
            "改看原始 P < 0.05 新增的同向基因", "additional concordant hits at raw P < 0.05"
        ),
        "same": tr("同向，不限显著性", "concordant without a significance filter"),
    }[scope.metric]
    count = t["matches"]
    summary = tr(
        f"{contrast}，{cell}。两项研究共同检验 {t['common']:,} 个基因，{t['concordant']:,} 个同向。",
        f"{contrast} · {cell}. Both studies tested {t['common']:,} genes and {t['concordant']:,} had the same direction.",
    )
    higher, lower = t["up"], t["down"]
    if count:
        result = tr(
            f"{rule}共 {count:,} 个，其中 {higher:,} 个较高，{lower:,} 个较低。",
            f"{count:,} were {rule}, with {higher:,} higher and {lower:,} lower.",
        )
    else:
        result = tr(f"没有基因符合“{rule}”。", f"No genes were {rule}.")
    if scope.metric == "same":
        result = tr(
            f"其中 {higher:,} 个均较高，{lower:,} 个均较低。未设显著性门槛。",
            f"{higher:,} were higher in both, {lower:,} lower in both. No significance filter was applied.",
        )
    top = ", ".join(row["gene"] for row in t["rows"])
    if top and scope.metric != "same":
        result += tr(f"包括 {top}。", f" Examples include {top}.")
    if scope.metric.startswith("p"):
        result += tr(
            f"原始 P 仅作探索。使用两项原 BH q 共 {t['n_q']:,} 个。",
            f" Raw P is exploratory. The dual BH q screen retained {t['n_q']:,}.",
        )
    elif scope.metric == "q":
        result += tr(
            "沿用各研究校正结果，未合并检验。",
            " Each study retains its own adjustment. No pooled test was performed.",
        )
    if not is_pso:
        result += tr(
            "模型未校正批次，用药状态未确定。",
            " Models lack batch adjustment. Treatment status is unknown.",
        )
    records = []
    for src in t["models"]:
        n = (
            tr(f"{src['donors']} 位供者配对", f"{src['donors']} paired donors")
            if src["paired"]
            else f"{src['n1']} vs {src['n2']}" + tr(" 位供者", " donors")
        )
        tests = tr(f"{src['genes']:,} 个受检基因", f"{src['genes']:,} genes tested")
        records.append(
            dict(
                title=f"{src['project']} · {cell}",
                kind="Donor pseudobulk",
                url=src["model_url"],
                finding=f"{n} · {tests} · {src['case']} − {src['ref']}",
                stats=src,
            )
        )
    report = {k: v for k, v in t.items() if k not in ("models", "rows")}
    report["examples"] = [r["gene"] for r in t["rows"]]
    follow = (
        tr("看原始 P 会新增哪些同向基因？", "Which additional genes agree at raw P < 0.05?")
        if scope.metric == "q"
        else tr(
            "哪些同向基因在两项研究中都达到 BH q < 0.05？",
            "Which genes agree with both BH q < 0.05?",
        )
    )
    d = answer(summary + tr("", " ") + result, records, extra={"shared348": report}, follow=follow)
    if online:
        from research68 import search

        d["literature"] = search(
            " ".join(
                [
                    "psoriasis" if is_pso else "systemic sclerosis",
                    t["population"],
                    "skin single cell",
                    *ctx["accessions"],
                ]
            ),
            5,
        )
        for j, item in enumerate(d["literature"]["items"], 1):
            item["id"] = "W" + str(j)
    return d


def install(a):
    if getattr(a, "_shared348", False):
        return
    original = a.run

    @wraps(original)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and isinstance(history, (list, tuple))
            and isinstance(question, str)
            and 0 < len(question) <= 250
        ):
            state = route.resolve(question, history)
            if isinstance(state, route.Query):
                return respond(a, question, history, state, emit, online)
            if isinstance(state, skin342.route.State):
                return skin342.reply(a, question, history, state, online, emit)
        return original(question, online, emit, history, chart)

    a.run = run
    a._shared348 = True


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import shared348\nshared348.install(assistant65)\n" + at)


def build(out):
    src = (D.parents[1] / "HiMOHub_step347/public/agent65.js").read_text()
    tag = "     if(data.skin342?.gene"
    head = "            if(part.length===2 && new Set(part.map(r=>r.stats.source)).size===2){"
    assert src.count(tag) == src.count(head) == 1
    call = "\n              details.before(agreementTable348(scope.disease,cell,'q',part[0].title.split(' · ').slice(1).join(' · ')))"
    (out / "agent65.js").write_text(
        src.replace(tag, (D / "table.js").read_text() + tag).replace(head, head + call)
    )
