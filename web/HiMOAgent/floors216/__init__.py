"""Shared controls after a user-selected minimum of measured profiles per donor."""

from functools import wraps
import re
from urllib.parse import urlencode, parse_qsl, urlsplit
import numpy as np
import agent210 as base
import ask193, donor188
from anchor151 import PREFIX

_NUM = re.compile(r"至少|不少于|最低|不低于|>=|≥|\bat least\b|minimum", re.I)
_UNSUPPORTED = re.compile(
    r"阳性|双阳|双检出|双表达|表达量|检出率|[+-]\d|\b(?:double.positive|positive|expressing|ratio|percent|proportion)\b",
    re.I,
)


def part(body):
    m = ask193.FLOOR.search(body)
    if not m:
        return body, None
    # Do not reinterpret a positive profile requirement as a measurement floor.
    if (
        _UNSUPPORTED.search(body)
        or not re.search(r"供者|供体|each donor|per donor", m[0], re.I)
        or not re.search(r"条|细胞|表达谱|profiles?|cells?", m[0], re.I)
    ):
        return body, "scope"
    text = body[: m.start()] + " " + body[m.end() :]
    if _NUM.search(text) or re.search(r"^\s*[.,]\d", body[m.end() :]):
        return body, "scope"
    num = int(m[1] or m[2])
    if num not in ask193.MINIMA:
        return text, "minimum"
    return text, num


def resolve(a, e, q, h):
    if not isinstance(q, str) or not 0 < len(q) <= 300:
        return
    body = PREFIX.sub("", q)
    if not (
        base._control(body)
        or base.FOLLOW.fullmatch(body)
        or _NUM.search(body)
        or (base.CONTROL.search(body) and base.COUNT.search(body))
    ):
        return
    if not _NUM.search(q) and not any(
        isinstance(z, dict)
        and isinstance(z.get("question"), str)
        and _NUM.search(z["question"][:300])
        for z in h[-100:]
    ):
        return
    # Restrict inherited edits to the actual branch. Do not trust answer text or
    # deserialized scopes. Older unrelated questions cannot provide a threshold.
    path = list(base._path(q, h))
    floor = None
    scope = None
    parent = 0
    clean = list(h)
    for idx, raw in [(len(h), body)] + path:
        text, num = part(raw)
        direct = base._control(raw) or bool(
            base.CONTROL.search(raw)
            and base.COUNT.search(raw)
            and len(a.route(text)["diseases"]) == 2
        )
        if direct:
            if floor is None:
                floor = num
            full = q if idx == len(h) else h[idx]["question"]
            target = full[: len(full) - len(raw)] + text
            scope = base.resolve(a, e, target, clean[:idx])
            if not floor and scope != "minimum":
                return
            if scope == "minimum":
                # A selected floor may precede the question about control reuse.
                # Replace that edit with a donor-count turn for scope resolution.
                for j, old in base._path(full, h[:idx]):
                    intent = ask193._intent(old)
                    if intent and intent[1]:
                        if floor is None:
                            floor = intent[1]
                        prefix = h[j]["question"][: -len(old)]
                        clean[j] = dict(h[j], question=prefix + "How many donors?")
                scope = base.resolve(a, e, target, clean[:idx])
            break
        intent = ask193._intent(raw)
        if not intent and not base.FOLLOW.fullmatch(raw):
            return
        if intent and (intent[2] is True or intent[0]):
            num = intent[0] or "scope"
        if floor is None and num is not None:
            floor = num
        if idx == len(h) and path:
            parent = path[0][0] + 1
    if not scope or not floor:
        return
    if isinstance(floor, str):
        return floor
    if isinstance(scope, str):
        return scope
    return dict(
        scope,
        parent=parent or scope["parent"],
        minimum=floor,
        design=bool(base.DESIGN.search(body)),
    )


def coverage(a, e, s, r):
    i = r["id"]
    if None in r["donors"]:
        return None
    dx = [a.dx[k]["disease_id"] for k in s["codes"]]
    genes = s["genes"]
    counts = []
    with a.b._partner_lock:
        codes, _ = donor188._links(i)
        measured = (
            np.isfinite(a.b.sc.values(i, [a.b.sc._GENEMAP[g] for g in genes])).all(axis=1)
            if genes
            else True
        )
        for j, (dxid, arm) in enumerate([(dx[0], "case"), (dx[1], "case"), (dx[0], "healthy")]):
            mask = donor188._select(a.b, e, i, dxid, arm, s["cell"], s["site"]) & measured
            _, sizes = np.unique(codes[mask], return_counts=True)
            if not (
                np.all(codes[mask] > 0)
                and sizes.size == r["donors"][j]
                and sizes.sum() == r["profiles"][j]
            ):
                raise ValueError(
                    "Donor linkage or selected rows differ from the shared control scope"
                )
            kept = sizes[sizes >= s["minimum"]]
            counts.append(dict(qualified=int(kept.size), profiles=int(kept.sum())))
    return counts


def answer(a, e, q, h, s):
    d = base.result(a, e, q, h, s)
    d["version"] = "HiMOAgent 216"
    z = d["result"]

    def t(en, zh):
        return zh if d["scope"]["zh"] else en

    if isinstance(s, str):
        if s == "minimum":
            z["answer"] = t(
                "Choose 1, 10, 20, 50 or 100 profiles per donor.",
                "请选每位供者至少 1、10、20、50 或 100 条表达谱。",
            )
        return d
    if not d.get("records"):
        return d
    k = s["minimum"]
    rows = d["shared210"]["projects"]
    d["shared210"]["minimum"] = k
    title = d["memory"]["topic"]
    lines = [
        title
        + " · "
        + t(
            f"At least {k} measured profiles per donor, separately in each group.",
            f"各组分别要求每位供者至少有 {k} 条测量记录。",
        )
    ]
    if s["genes"]:
        lines.append(
            t(
                "Only profiles measured for all selected genes count.",
                "仅统计所选基因均有测量值的表达谱。",
            )
        )
    records = []
    eligible = []
    for row in rows:
        counts = coverage(a, e, s, row)
        row["floor216"] = counts
        notes = []
        if counts is None:
            notes.append(
                t(
                    "No verified donor count. The threshold cannot be applied.",
                    "供者数无法核实，未应用人数筛选。",
                )
            )
        else:
            for j, name in enumerate([*s["codes"], t("shared controls", "共用健康对照")]):
                x = counts[j]
                a1 = x["qualified"]
                a2 = row["donors"][j]
                n = x["profiles"]
                notes.append(
                    t(
                        f"{name} {a1}/{a2} donors ({n:,} profiles)",
                        f"{name} {a1}/{a2} 位（{n:,} 条）",
                    )
                )
            if all(n["qualified"] for n in counts):
                eligible.append(row["project"])
        lines.append(
            row["project"]
            + " · "
            + t(", ", "，").join(notes)
            + ("" if not counts else t(".", "。"))
        )
        for j, url in enumerate(row["links"]):
            r = dict(d["records"][len(records)])
            if len(s["genes"]) == 2 and counts is not None:
                filt = dict(parse_qsl(urlsplit(url).query), donor188=str(k))
                row["links"][j] = "/gene?" + urlencode(filt)
                r["url"] = row["links"][j]
            r["finding"] = (
                notes[0]
                if not counts
                else t("Eligible / verified donors", "达标 / 已核实供者")
                + " · "
                + " · ".join([notes[j], notes[2]] if len(row["links"]) > 1 else notes)
            )
            records.append(r)
    if eligible:
        lines.insert(
            1,
            t(
                "Each project below counts its shared control group once.",
                "同一项目的共用对照组仅计一次。",
            ),
        )
        if s["design"]:
            lines.append(
                t(
                    "For independent replication, set aside "
                    + ", ".join(eligible)
                    + " and check for donor overlap across the remaining cohorts.",
                    "独立复现时排除 " + "、".join(eligible) + "，再核对其余队列间的供者重叠。",
                )
            )
    else:
        lines.insert(
            1,
            t(
                "No study has verified eligible donors in all three groups.",
                "没有项目可核实三组均有达标供者。",
            ),
        )
    d["records"] = records
    z.update(
        answer="\n".join(lines),
        evidence=[
            dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in records
        ],
        follow="",
    )
    return d


def install(a, e):
    if getattr(a, "_floors216", False):
        return
    previous = a.run

    @wraps(previous)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            spec = resolve(a, e, question, history or ())
            if spec:
                return answer(a, e, question, history or (), spec)
        return previous(question, online, emit, history, chart)

    a.run = run
    a._floors216 = True
