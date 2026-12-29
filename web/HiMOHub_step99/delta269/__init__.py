"""Whole-section selection effects at two cutoffs. The initial median is fixed."""

from functools import wraps
import re
import withdraw265 as source
from .ui import build


def server_patch(src, once):
    point = "import latency190\nlatency190.install(assistant65)"
    return once(src, point, "import delta269\ndelta269.install(assistant65)\n" + point)


def direction(z):
    """Keep all eligible sections in the denominator, including zero differences."""
    first, last = z["before"], z["after"]
    m, n = first["eligible"], last["eligible"]

    def orientation(s):
        d = s["median"]
        if not s["eligible"]:
            return None
        return "A" if d > 0 else "B" if d < 0 else "tie"

    a, b = orientation(first), orientation(last)
    ref = a if a in ("A", "B") else None
    up = sum(o["difference"] > 0 for o in z["changed"])
    dn = sum(o["difference"] < 0 for o in z["changed"])
    ties = len(z["changed"]) - up - dn
    for field, value in zip(("higher_a", "higher_b", "ties"), (up, dn, ties)):
        if first[field] + (value if z["action"] == "added" else -value) != last[field]:
            raise ValueError("Changed sections do not explain the observed counts.")

    def align(s):
        return s["higher_" + ref.lower()] if ref and s["eligible"] else None

    x, y = align(first), align(last)
    diff = y * m - x * n if x is not None and y is not None else None
    return dict(
        basis="initial median A minus B",
        denominator="all eligible sections including ties",
        reference=ref,
        median_before=a,
        median_after=b,
        before_aligned=x,
        after_aligned=y,
        shared_sections=min(m, n),
        before_percent=x * 100 / m if x is not None else None,
        after_percent=y * 100 / n if y is not None else None,
        change_pp=diff * 100 / (m * n) if diff is not None else None,
        changed_a=up,
        changed_b=dn,
        changed_tied=ties,
    )


def fraction(n, d, signed=False):
    # Round display identically to JS, preserving a very small nonzero change.
    if not d:
        return "—"
    factor = 1000 if n and 2000 * abs(n) < d else 10
    mag = (abs(n) * 200 * factor + d) // (2 * d)
    sign = "−" if n < 0 else "+" if signed and n > 0 else ""
    return (
        sign
        + str(mag // factor)
        + ("." + str(mag % factor).zfill(len(str(factor)) - 1).rstrip("0") if mag % factor else "")
    )


def describe(z, data, u, zh):
    def tr(cn, en):
        return cn if zh else en

    first, last = z["before"], z["after"]
    m, n = first["eligible"], last["eligible"]
    x, y = u["before_aligned"], u["after_aligned"]
    a, b = data["first"], data["second"]
    side = a if u["reference"] == "A" else b
    ref = u["reference"]
    if not m or not n:
        return tr(
            f"两档可比切片数为 {m} → {n}。有门槛下无可比切片，无法计算占比变化。",
            f"Eligible sections · {m} → {n}. A share change requires eligible sections at both cutoffs.",
        )
    if ref is None:
        return tr(
            f"首档中位差为 0，没有同向参照。按 {a} 较高、{b} 较高、持平计，",
            f"The initial median is zero. No reference direction. Counts for {a} higher, {b} higher and tied · ",
        ) + "".join(
            [
                f"{first['higher_a']}/{first['higher_b']}/{first['ties']} → ",
                f"{last['higher_a']}/{last['higher_b']}/{last['ties']}",
                tr("。", "."),
            ]
        )
    percent = f"{x}/{m} ({fraction(x, m)}%) → {y}/{n} ({fraction(y, n)}%)"
    diff = fraction(y * m - x * n, m * n, True)
    text = tr(
        f"以首档 {side} 侧较高为同向，{percent}，相差 {diff} 个百分点。",
        f"Fixed to the initial median ({side} higher) · {percent} ({diff} pp).",
    )
    if u["median_after"] == "tie":
        text += tr("第二档中位差为 0。", " The second median is zero.")
    elif u["median_after"] != ref:
        text += tr("第二档中位差反向。", " The second median reverses sign.")
    if not z["changed"]:
        return text + tr("纳入的是同一批切片。", " Both cutoffs select the same sections.")
    align, opposite = (
        (u["changed_a"], u["changed_b"]) if ref == "A" else (u["changed_b"], u["changed_a"])
    )
    verb = tr("剔除", "Removed") if z["action"] == "removed" else tr("新增", "Added")
    shared = u["shared_sections"]
    text += tr(
        f"{verb} {align} 张同向、{opposite} 张反向、{u['changed_tied']} 张持平。保留的 {shared} 张差值不变。",
        f" {verb} {align} aligned, {opposite} opposite, {u['changed_tied']} tied. Differences in the {shared} retained sections are unchanged.",
    )
    return text


_QUERY = re.compile(
    r"占比|百分比|百分点|比例|更一致|一致率|更稳|方向变|方向反|反转|翻转|变号|符号|占多少|明细|下载|导出|\b(?:tsv|export|download|proportion|percentage|fraction|share|alignment|more consistent|less consistent|sign flip|reverse sign|sign change)\b",
    re.I,
)
_SCOPE = re.compile(
    r"门槛|每侧|达标|切片|张|两档|同向|方向|变动|剔除|新增|上一轮|\b(?:sections?|slides?|direction|eligible|cutoffs?|thresholds?|per side|changes?|removed|added)\b",
    re.I,
)
_AVOID = re.compile(
    r"患者|供者|治疗|病例|统计|区域|细胞来源|细胞比例|供体|框选|病种|分组|\b(?:donors?|patients?|cases?|treatment|p[ -]?value|cell proportion|cell fractions?|region|box)\b",
    re.I,
)


def parse(q, v, prior):
    if not isinstance(q, str) or len(q) > 200 or not _QUERY.search(q) or _AVOID.search(q):
        return
    if not prior and not _SCOPE.search(q) and len(source.base._NUM.findall(q)) != 2:
        return
    text = re.sub(r"(?i)(?<![a-z0-9])(?:TSV|RNA|CSV)(?![a-z0-9])", "", q)
    return source.intent(text + " 哪些切片被排除", v, prior)


def enrich(d, explicit):
    if d.get("version") != "HiMOAgent 265":
        return d
    if explicit:
        d["version"] = "HiMOAgent 269"
    if not d.get("records"):
        return d
    rec = d["records"][0]
    stats = rec["stats"]
    z = stats["change265"]
    info = z["direction269"] = direction(z)
    zh = d["scope"]["zh"]
    text = describe(z, stats, info, zh)
    ev = d["result"]["evidence"][0]
    if explicit:
        f = z["before"]["minimum"]
        t = z["after"]["minimum"]
        d["result"]["answer"] = f"{stats['gene']} · {f} → {t} · " + text
        d["result"]["next"] = ""
        _, sep, tail = rec["finding"].partition(stats["project"] + " · ")
        if sep and info["reference"] and info["after_aligned"] is not None:
            rec["finding"] = ev["text"] = sep + tail
    else:
        # The previous S265 evidence started with the breakdown of removed
        # sections. Replace it rather than repeat all directional counts.
        _, sep, tail = rec["finding"].partition(stats["project"] + " · ")
        rest = sep + tail if sep else rec["finding"]
        rec["finding"] = ev["text"] = text + ("" if zh else " ") + rest
    if z["changed"]:
        title = (
            ("变动表与 TSV" if zh else "Changes and TSV")
            + " · "
            + str(z["before"]["minimum"])
            + " → "
            + str(z["after"]["minimum"])
        )
        rec["title"] = ev["label"] = d["view71"]["label"] = d["memory"]["topic"] = title
    return d


def install(agent):
    if getattr(agent, "_delta269", False):
        return
    import spatial_service30 as sp

    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if type(chart) is not dict or chart.get("kind") != "sections":
            return old(question, online, emit, history, chart)
        view = dict(chart)
        raw = view.pop("previous265", None)
        prior = source.prior_floor(view, raw)
        new = parse(question, view, prior)
        if new:
            d = enrich(source.respond(sp, question, history or (), view, new), True)
            if (
                d["records"]
                and not d["records"][0]["stats"]["change265"]["changed"]
                and re.search("下载|明细|导出|tsv|download|export", question, re.I)
            ):
                d["result"]["answer"] += (
                    "没有变动明细可下载。" if d["scope"]["zh"] else " No changed rows to download."
                )
            return d
        return enrich(old(question, online, emit, history, chart), False)

    agent.run = run
    agent._delta269 = True
