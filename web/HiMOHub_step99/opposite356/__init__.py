"""Inspect both contrasts even if they have opposite nonzero signs."""

from functools import wraps
from pathlib import Path
import re
import shared348 as previous
from shared348 import route
from . import data

op = re.compile(
    r"方向(?:相反|不一致|相悖)|反向(?:变化|表达|效应|基因)|相反方向|opposite(?: effect)?(?: directions?| signs?)?|discordant|effects? disagree|directions? differ",
    re.I,
)
positive = re.compile(
    r"同向|方向一致|均上调或均下调|same direction|concordant|directions? agree", re.I
)
detail = re.compile(
    r"异质性检验|交互检验|显著逆转|heterogeneity test|treatment|interaction test|interaction p|after therapy|batch effect|机制|为什么|why|解释|meaning|原因|反向因果|标准误",
    re.I,
)


def converted(q):
    if not isinstance(q, str) or not op.search(q):
        return q
    # Reuse only the existing eligibility parser and selector. The answer is built separately.
    s = op.sub("同向" if re.search("[一-鿿]", q) else "same direction", q)
    if not route.GENES.search(s):
        s += " 哪些基因" if re.search("[一-鿿]", s) else " which genes"
    return s


def state(q, h):
    if not route.base.possible(q, h):
        return
    active = False
    turns = []
    for t in h[-24:]:
        if not isinstance(t, dict):
            active = False
            turns.append(t)
            continue
        t = t.copy()
        a = t.get("question", "")
        if not isinstance(a, str) or t.get("reset"):
            active = False
        if isinstance(a, str):
            if route.base.RESET.search(a) or positive.search(a):
                active = False
            if op.search(a) and not detail.search(a):
                t["question"] = converted(a)
                active = True
        turns.append(t)
    explicit = op.search(q)
    if not explicit and not active:
        return
    if detail.search(q) or (explicit and positive.search(q)):
        return
    if not explicit and (
        route.base.RESET.search(q)
        or positive.search(q)
        or route.base.DX["PsO"].search(q)
        or route.base.DX["SSc"].search(q)
    ):
        active = False
    s = route.resolve(converted(q), turns)
    if isinstance(s, route.base.State):
        return s
    if not isinstance(s, route.Query):
        return
    if not explicit and not active and not positive.search(q):
        return
    # Do not carry an old reversed screen past a new single-gene study question.
    if not explicit:
        last = next((t.get("question", "") for t in reversed(h) if isinstance(t, dict)), "")
        if (
            isinstance(last, str)
            and not op.search(last)
            and not isinstance(route.resolve(converted(last), turns[:-1]), route.Query)
        ):
            return
    # A terse "and opposite signs?" inherits an explicitly chosen threshold.
    if (
        explicit
        and not s.issue
        and s.metric == "same"
        and len(q) < 48
        and not route.GENES.search(q)
        and not route.ANY.search(q)
    ):
        latest = turns[-1] if turns else None
        if (
            isinstance(latest, dict)
            and isinstance(latest.get("question"), str)
            and not latest.get("reset")
            and not route.base.RESET.search(q)
        ):
            b = route.resolve(latest.get("question", ""), turns[:-1])
            if isinstance(b, route.Query) and not b.issue and b.dx == s.dx and b.cell == s.cell:
                s = route.Query(s.dx, s.cell, b.metric, s.origin)
    return s, bool(active or explicit)


def reply(a, q, h, s, emit, online):
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))
    tr = lambda c, e: c if zh else e
    t = data.api.query(s.dx, s.cell, limit=1)
    item = data.available(s.dx, s.cell)[0]
    rows = item["criteria"][s.metric]
    n = rows["matches"]
    both = item["criteria"]["same"]["matches"]
    one, two = t["models"]
    dx = (
        tr(
            "银屑病基线皮损减同人非皮损",
            "Psoriasis, baseline lesional minus matched nonlesional skin",
        )
        if s.dx == "PsO"
        else tr("系统性硬化症皮肤减健康皮肤", "Systemic sclerosis skin minus healthy skin")
    )
    pop = tr(previous.skin342.NAMES[s.cell], t["population"])
    count = tr(
        f"{dx}，{pop}。共同检验 {item['total']:,} 个基因，{both:,} 个效应方向相反。",
        f"{dx} · {pop}. Among {item['total']:,} genes tested by both studies, {both:,} had opposite signs.",
    )
    rule = {
        "q": tr("两项 BH q 均小于 0.05", "both BH q < 0.05"),
        "p": tr("两项原始 P 均小于 0.05", "both raw P < 0.05"),
        "p_only": tr("改用两项原始 P < 0.05 新增", "additional hits at raw P < 0.05"),
        "same": tr("不限显著性", "no significance cutoff"),
    }[s.metric]
    if s.metric != "same":
        count += tr(f"其中{rule}的有 {n:,} 个。", f" {n:,} met this screen ({rule}).")
    if n:
        title = one["project"] + " ↑ / " + two["project"] + " ↓"
        count += tr(
            f"{title} 有 {rows['up']:,} 个，反之 {n - rows['up']:,} 个。",
            f" {title} for {rows['up']:,} genes, the reverse for {n - rows['up']:,}.",
        )
    if rows["examples"] and s.metric != "same":
        count += tr("例如 ", " Examples include ") + ", ".join(rows["examples"]) + tr("。", ".")
    if s.metric.startswith("p"):
        count += tr("原始 P 只作探索。", " Raw P is exploratory.")
    count += tr(
        "方向相反本身不能证明研究间差异显著。",
        " Opposite signs alone do not establish significant heterogeneity.",
    )
    if s.dx == "SSc":
        count += tr(
            "模型未校正批次，用药状态未知。",
            " Models lack batch adjustment. Treatment status is unknown.",
        )
    ctx = dict(
        sites=["Skin"],
        genes=[],
        diseases=[s.dx],
        accessions=[one["project"], two["project"]],
        origin=s.origin,
        zh=zh,
    )
    reports = []
    for m in (one, two):
        ntext = (
            f"{m['donors']}" + tr(" 位配对供者", " paired donors")
            if m["paired"]
            else f"{m['n1']} vs {m['n2']}" + tr(" 位供者", " donors")
        )
        reports.append(
            dict(
                title=m["project"] + " · " + pop,
                kind="Donor pseudobulk",
                url=m["model_url"],
                stats=m,
                finding=f"{ntext} · {m['case']} − {m['ref']} · {m['genes']:,}"
                + tr(" 个受检基因", " genes tested"),
            )
        )
    metric = s.metric if s.metric != "same" else "opposite"
    meta = dict(
        disease=s.dx,
        cell=s.cell,
        population=t["population"],
        criterion=metric,
        common=t["common"],
        opposite=both,
        first_higher=rows["up"],
        first_lower=n - rows["up"],
        matches=n,
        examples=rows["examples"],
        download=t["download"],
        both_q=item["criteria"]["q"]["matches"],
        both_p=item["criteria"]["p"]["matches"],
    )
    follow = (
        tr(
            "两项研究中方向相反且 BH q < 0.05 的基因有哪些？",
            "Which genes have opposite signs with both BH q < 0.05?",
        )
        if s.metric != "q"
        else tr(
            "同向且均达到 BH q < 0.05 的基因呢？",
            "Which genes are concordant with both BH q < 0.05?",
        )
    )
    d = mol.answer(
        a,
        q,
        h,
        ctx,
        "opposite signs in public donor models",
        356,
        False,
        emit,
        count,
        reports,
        extra={"opposite356": meta},
        follow=follow,
    )
    if online:
        from research68 import search

        d["literature"] = search(
            " ".join(
                [
                    "psoriasis" if s.dx == "PsO" else "systemic sclerosis",
                    t["population"],
                    "skin single cell",
                    *ctx["accessions"],
                ]
            ),
            5,
        )
        for i, r in enumerate(d["literature"]["items"], 1):
            r["id"] = "W" + str(i)
    return d


def install(a):
    if getattr(a, "_opposite356", False):
        return
    base = a.run

    @wraps(base)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and isinstance(question, str)
            and 0 < len(question) <= 250
            and isinstance(history, (tuple, list))
        ):
            resolved = state(question, history)
            if isinstance(resolved, route.base.State):
                return previous.skin342.reply(a, question, history, resolved, online, emit)
            if resolved:
                s, opposed = resolved
                if s.issue or not opposed:
                    return previous.respond(a, question, history, s, emit, online)
                return reply(a, question, history, s, emit, online)
        return base(question, online, emit, history, chart)

    a.run = run
    a._opposite356 = True


def server_patch(src, once):
    target = "   if p=='/api/concordant355.json':"
    src = once(
        src,
        target,
        "   if p=='/api/opposing356.json':\n    import opposite356\n    return opposite356.data.endpoint(self,u,quality252)\n"
        + target,
    )
    point = "import latency190\nlatency190.install(assistant65)"
    return once(src, point, "import opposite356\nopposite356.install(assistant65)\n" + point)
