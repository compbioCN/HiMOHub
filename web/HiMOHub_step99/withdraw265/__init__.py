"""Conditional changes in coverage between two whole-section position minima."""

from functools import wraps
from .ui import build
import json, re
import sections260 as base


def server_patch(src, once):
    point = "import latency190\nlatency190.install(assistant65)"
    return once(src, point, "import withdraw265\nwithdraw265.install(assistant65)\n" + point)


_FLOORS = base.FLOORS
_WORD = re.compile(
    r"剔除|被排|排除|去掉|筛选掉|移除|淘汰|排掉|筛掉|筛去|过滤掉|留下|保留|少了|不再|卡在|卡哪|哪一侧不足|哪侧不够|没过|没通过|不够|未达标|未通过|掉了|多了|减少|增加了哪|变少|新增|新纳入|新入选|重新纳入|恢复纳入|补回|多出|出局|缺在哪|哪边不足|达不到|落选|\b(?:lost|lose|dropped|drops?|dropping|filtered|failed|fails?|removed?|excluded|excludes?|exclusions?|retained|fewer|added|gained|now qualify|newly eligible|became eligible|no longer|fell short|fall short|shortfall|fell below|below the minimum|disappeared|recovered)\b",
    re.I,
)
_EXACT = re.compile(
    r"^(?:卡在哪里|各自卡在哪里|为什么少了|是哪几张|是哪一侧|哪侧不足|哪些被筛了|why fewer|which ones|which side and why|which ones and why|what changed)$",
    re.I,
)
_DONOR = re.compile(
    r"供者|患者|病人|受试者|供体|样本|病例|重复|来源|\b(?:patients?|donors?|subjects?|samples?|participants?|sources?)\b",
    re.I,
)
_IMPORTANT = re.compile(
    r"门槛|阈值|每侧|每组|位置|切片|达标|两档|前一轮|上一轮|刚才|这次|前后|哪些|各自|哪几张|哪几片|几张|哪侧|哪一侧|\b(?:cutoffs?|thresholds?|minimum|positions?|spots?|sections?|slides?|per side|earlier|previous|which|why|these)\b",
    re.I,
)
_SINGLE = re.compile(
    r"从|相较|相比|比起|原来|原先|上次|上一轮|previous|from|before|compared to|used to be", re.I
)
_GENE = re.compile(
    r"(?<![a-z0-9])(?:[A-Za-z][a-zA-Z0-9_\-.]*\d[a-zA-Z0-9_\-]*|[A-Z]{3,})(?![a-z0-9])"
)
_OTHER = re.compile(
    r"选区|框内|框外|方框|配对|治疗|药物|\b(?:control|healthy|roi|region|box|treatment|study|group|control|condition|donor)\b|对照|健康|疾病|组织|面板|换基因|另一个基因|\b(?:CD|UC|MS|RA|SLE|GSE|gene|panel|project)\b",
    re.I,
)
_CONTEXT = re.compile(
    r"切片|哪几张|哪些|哪侧|卡在|\b(?:sections?|slides?|which ones|which side)\b", re.I
)


def intent(q, view, prior):
    from anchor151 import PREFIX

    if not isinstance(q, str) or len(q) > 200:
        return
    text = PREFIX.sub("", q).strip().rstrip(".。！？? !")
    if _DONOR.search(text):
        return
    words = bool(_WORD.search(text) or prior and _EXACT.fullmatch(text))
    if not words or (not prior and not _IMPORTANT.search(text)):
        return
    if _OTHER.search(text):
        return "scope" if _CONTEXT.search(text) else None
    if re.search(
        r"换成\s*[a-z]|改成\s*[a-z]|(?:switch|change) (?:the )?(?:panel|gene|to [a-z])|\b(?:neutrophils?|epithelial|fibroblasts?|neurons?|macrophages?|microglia|nk|[tb] cells?)\b",
        text,
        re.I,
    ):
        return "scope"
    # Never carry a prior threshold into a query naming another gene or map.
    for named in _GENE.findall(text):
        if named.upper() not in (
            str(view.get("gene", "")).upper(),
            str(view.get("id", "")).upper(),
        ):
            return "scope"
    if re.search("基因|个项目|细胞类型|亚群|染色质|分组|胰腺|皮肤|小肠|结肠", text):
        return "scope"
    # Independent of direction, a count (including 1, 5 or 10) must not be
    # interpreted as a per-reference floor.
    numbers = re.sub(
        r"(?<![a-z0-9])\d+\s*(?:张|片|(?:(?:fewer|more|excluded|retained|added|removed|eligible) +)?(?:sections?|slides?)\b)",
        " ",
        text,
        flags=re.I,
    )
    nums = base._NUM.findall(numbers)
    if not nums and not prior:
        return "prior"
    if len(nums) > 2 or any(x not in _FLOORS for x in nums):
        return "minimum"
    selected = view.get("floor")
    if len(nums) == 2:
        first, last = nums
        if re.search(
            r"(?i)\bto\s*" + re.escape(first) + r"\s*from\s*" + re.escape(last) + r"\b", text
        ):
            first, last = last, first
    elif len(nums) == 1:
        n = nums[0]
        if _SINGLE.search(text) and n != selected:
            first, last = n, selected
        else:
            first, last = (prior if n == selected else selected), n
    else:
        first, last = prior, selected
    if not first:
        return "prior"
    if first == last:
        return "same"
    return first, last


def prior_floor(view, raw):
    if type(raw) is not str or len(raw) > 480:
        return
    try:
        prev = json.loads(raw)
    except (ValueError, RecursionError):
        return
    if not isinstance(prev, dict) or prev.get("floor") not in _FLOORS:
        return
    floor = prev["floor"]
    if floor == view.get("floor") or dict(prev, floor=view.get("floor")) != view:
        return
    return floor


def row_changes(r, v, first, last):
    a, b = (r["names"].index(v[k]) for k in ("a", "b"))
    cut0, cut1 = int(first), int(last)
    strict = max(cut0, cut1)
    source = [q for q in r["rows"] if not v["condition"] or q["condition"] == v["condition"]]
    old, new = (base.metric(source, a, b, n)[0] for n in (cut0, cut1))
    change = []
    for q in source:
        if not q["means"]:
            continue
        n, m = q["counts"][a], q["counts"][b]
        if (min(n, m) >= cut0) == (min(n, m) >= cut1):
            continue
        side = "both" if max(n, m) < strict else "A" if n < strict else "B"
        change.append(
            dict(
                section=q["id"], n_a=n, n_b=m, below=side, difference=q["means"][a] - q["means"][b]
            )
        )
    if len(change) != abs(old["eligible"] - new["eligible"]):
        raise ValueError("Section counts differ.")
    return dict(
        before=old,
        after=new,
        changed=change,
        total=len(source),
        stricter=strict,
        action="removed" if cut1 > cut0 else "added",
    )


def explain(r, v, z, zh):
    def say(cn, en):
        return cn if zh else en

    old, new, rows = z["before"], z["after"], z["changed"]
    a, b = v["a"], v["b"]
    strict = z["stricter"]
    counts = [sum(o["below"] == k for o in rows) for k in ("A", "B", "both")]
    positives = sum(o["difference"] > 0 for o in rows)
    negatives = sum(o["difference"] < 0 for o in rows)
    total = z["total"]
    m = len(rows)
    n = old["eligible"]
    after = new["eligible"]
    first, last = old["minimum"], new["minimum"]
    gene = r["gene"]
    removed = z["action"] == "removed"
    if zh:
        action = "剔除" if removed else "新增"
        head = f"{gene} · 每侧 {first} → {last} 个位置，达标切片从 {n}/{total} 变为 {after}/{total}，{action} {m} 张。"
        detail = "、".join(
            f"{name} {x} 张" for name, x in zip((f"仅 {a} 侧", f"仅 {b} 侧", "两侧均"), counts) if x
        )
        why = f"不足 {strict} 个位置的有{detail}。"
        if m in counts:
            side = (f"{a} 侧", f"{b} 侧", "两侧")[counts.index(m)]
            why = (
                f"两侧均不足 {strict} 个位置。"
                if side == "两侧"
                else f"仅 {side}不足 {strict} 个位置。"
            )
        tally = f"{action}切片中，{a} 侧较高 {positives} 张，{b} 侧较高 {negatives} 张，持平 {m - positives - negatives} 张。"
    else:
        action = "removed" if removed else "added"
        head = f"{gene} · {first} → {last} positions per side. Eligible sections changed from {n}/{total} to {after}/{total} ({m} {action}). "
        detail = ", ".join(
            f"{x} on {name}"
            for name, x in zip((a + " only", b + " only", "both sides"), counts)
            if x
        )
        why = f"Below {strict} positions in {detail}. "
        if m in counts:
            side = (f"the {a} side alone", f"the {b} side alone", "both sides")[counts.index(m)]
            why = ("Each" if m > 1 else "It") + f" had fewer than {strict} positions on {side}. "
        tally = f"Of the {m} {action}, {positives} had higher means on {a}, {negatives} on {b}, and {m - positives - negatives} were tied."
    if not rows:
        return head.rstrip(), say(
            "两档门槛纳入相同的切片。", "Both cutoffs select the same sections."
        )
    brief = head + why
    if m <= 4:
        details = " · ".join(f"{x['section']} ({x['n_a']}/{x['n_b']})" for x in rows)
        why2 = say(f"{a}/{b} 位置数为 ", f"{a}/{b} positions · ")
        brief += why2 + details + say("。", ".")
    else:
        brief += say("逐张位置数见变动表。", "Open the changes table for all section counts.")
    return brief, tally


def respond(sp, q, h, v, decision):
    import across253

    zh = bool(re.search("[一-鿿]", q))

    def tr(cn, en):
        return cn if zh else en

    if isinstance(decision, str):
        msg = {
            "prior": tr(
                "没有上一次相同条件下的门槛。请给出两档，例如从 10 到 25。",
                "Specify both minima for this comparison, for example 10 to 25.",
            ),
            "minimum": tr(
                "每侧位置数可用 1、5、10 或 25。请指定两档。",
                "Choose two minima from 1, 5, 10 and 25 positions per side.",
            ),
            "same": tr(
                "两档门槛相同。请选择不同的每侧位置数。",
                "These minima are identical. Choose two different values.",
            ),
            "scope": tr(
                "只比较同一基因、面板、切片范围与参考标签。请在当前选项下指定两档门槛。",
                "Keep the gene, panel, section set and reference pair fixed. Specify the two minima in this view.",
            ),
        }[decision]
        d = base.answer(sp, "换一个基因", h, v)
        d["scope"]["zh"] = zh
        if not zh:
            d["view71"]["label"] = d["memory"]["topic"] = "Open section table · " + v["gene"]
        d.update(version="HiMOAgent 265")
        d["result"]["answer"] = msg
        return d
    first, last = decision
    target = dict(v, floor=last)
    d = base.answer(sp, "解释这张图" if zh else "Explain this view", h, target)
    r = across253.summarize(sp, target)
    z = row_changes(r, v, first, last)
    msg, why = explain(r, v, z, zh)
    rec = d["records"][0]
    stats = rec["stats"]
    if z["total"] != stats["total"] or z["after"]["eligible"] != stats["eligible"]:
        raise ValueError("Unexpected comparison scope.")
    stats["change265"] = z
    ev = d["result"]["evidence"][0]
    link = rec["url"].split("&focus260=")[0] + "&from265=" + first + "&focus260=changes"
    title = tr("核对切片变动", "Check section changes") + f" · {first} → {last}"
    proof = why + tr("", " ") + rec["finding"]
    d.update(version="HiMOAgent 265", view71=dict(url=link, label=title))
    rec.update(url=link, title=title, finding=proof)
    ev.update(url=link, label=title, text=proof)
    d["memory"].update(previous265=first, topic=title)
    d["result"]["answer"] = msg
    return d


def install(agent):
    if getattr(agent, "_withdraw265", False):
        return
    import spatial_service30 as sp

    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "sections":
            chart = dict(chart)
            raw = chart.pop("previous265", None)
            prior = prior_floor(chart, raw)
            decision = intent(question, chart, prior)
            if decision:
                return respond(sp, question, history or (), chart, decision)
            d = old(question, online, emit, history, chart)
            if (
                d.get("records")
                and type(d.get("chart")) is dict
                and d["chart"].get("kind") == "sections"
            ):
                before = chart.get("floor")
                new = d["chart"]["floor"]
                if before != new and dict(d["chart"], floor=before) == chart:
                    d["memory"]["previous265"] = before
            return d
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._withdraw265 = True
