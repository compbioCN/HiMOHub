"""Verified donor coverage after a project-matched case and healthy comparison.

Reconstruct the matched scope from the user's questions. Never read answers,
records, URLs or scopes supplied by the client to select projects or counts.
"""

import re
from urllib.parse import parse_qsl, urlencode, urlsplit

import ask178
import compare186
from anchor151 import PREFIX

MINIMA = (1, 10, 20, 50, 100)
DONOR = re.compile(r"供者|供体|捐献者|\bdonors?\b", re.I)
POSITIVE = re.compile(
    r"双阳(?:性)?|共检出|共同检出|同时检出|同时表达|共表达|\b(?:double[- ]positive[s]?|co[- ]detect(?:ion|ed)|co[- ]express(?:ion|ed)|both genes (?:detected|expressed))\b",
    re.I,
)
# Reject unsupported qualifiers by matching the entire request after removal of
# exactly one measurement floor. Do not interpret a positive-profile minimum
# as a jointly-measured-profile minimum.
FLOOR = re.compile(
    r"(?:(?:每(?:位|名|个)?|各)(?:供者|供体|捐献者)(?:的)?\s*)?(?:至少(?:有)?|最低(?:为)?|不少于|>=|≥)\s*([0-9]+)\s*(?:条|个)?(?:同时测量两个基因的|共同测量的?|共同检测的?)?(?:表达谱|细胞)?"
    r"|(?:(?:each|per) donor (?:with |has )?)?(?:at least|minimum(?: of)?|>=|≥)\s*([0-9]+)\s*(?:jointly measured )?(?:profiles?|cells?)?(?: (?:each|per donor|for each donor))?",
    re.I,
)
COVER = re.compile(
    r"(?:涉及|包含|涵盖|有|共有|来自|覆盖|纳入|包括|一共|共|总共|分别|各|这里|其中|的|了|还|剩下|剩|能用|符合条件|可用|核实|已核实|满足条件|达标|实际|可核实|多少|几|位|名|个|数|人数|数量|是|这些|组|每个项目|各项目|按项目|列出|请|问|给我|看|呢|吗|如何|情况|怎么样|再|改为|改成|换成|如果|只看|至少一条|至少一个|一条|一个|细胞|表达谱|供者|供体|捐献者|双阳性?|同一(?:个)?细胞(?:内|中|里)?|共同检出|共检出|同时检出|同时表达|共表达|的结果|呢|门槛|阈值|为)"
    r"|\b(?:please|how|many|donors?|are|there|is|were|involved|with|included|did|do|this|that|total|number|count|across|in|by|each|project|projects|per|group|here|have|had|show|me|the|of|from|who|what|about|now|remain|remaining|meet|threshold|verified|eligible|qualify|qualified|contributed|contribute|any|a|one|at least one|double[- ]positives?|both genes (?:detected|expressed)|co[- ](?:detect(?:ion|ed)|express(?:ion|ed))|same|cells?|profiles?|and|if|use|set|to|coverage|minimum)\b"
    r"|[\s，、,.?？！!。:：]",
    re.I,
)


def _intent(text):
    """positive=True, False or inherit. A nonempty error must never be ignored."""
    if not DONOR.search(text):
        return None
    # An explicit one-positive requirement asks how many donors detect both.
    text = re.sub(r"至少(?:有)?(?:1|一)(?:条|个)(?=双阳|共检出)", "", text)
    text = re.sub(r"\bat least (?:1|one) (?=double[- ]positive)", "", text, flags=re.I)
    text = re.sub(
        r"\b(?:cells?|profiles?) positive for both genes\b",
        "double-positive profiles",
        text,
        flags=re.I,
    )
    floor = FLOOR.search(text)
    n = int(floor[1] or floor[2]) if floor else None
    tail = FLOOR.sub(" ", text, count=1)
    if COVER.sub("", tail).strip() or re.search(
        r"(?:至少|不少于|>=|≥)\s*[0-9]+\s*(?:条|个)?(?:双阳|共检出)|\b[0-9]+\s*double[- ]positive|\bacross\s+projects\b",
        text,
        re.I,
    ):
        return ("scope", None, None)
    if floor and not (
        re.search(r"每(?:位|名|个)?(?:供者|供体)|各(?:供者|供体)|(?:per|each) donor", text, re.I)
        and re.search(r"条|细胞|表达谱|\b(?:profiles?|cells?)\b", floor[0], re.I)
    ):
        return ("scope", None, None)
    if floor and n not in MINIMA:
        return ("minimum", None, None)
    return ("", n, True if POSITIVE.search(tail) else None if floor else False)


def _parts(q):
    jump = PREFIX.match(q)
    return (q[jump.end() :], jump[0], int(jump[1] or jump[2])) if jump else (q, "", None)


def resolve(a, engine, q, history):
    """Only inspect the selected branch. Translate donor turns into no-op listings
    before calling the original scope parser with the same turn numbers."""
    if not history or not isinstance(q, str) or len(q) > 300:
        return
    now, prefix, target = _parts(q)
    h = list(history)
    start = max(0, len(h) - 100)
    prev = len(h) - 1 if target is None else target - 1
    if not start <= prev < len(h):
        return
    current = _intent(now)
    if not current:
        # No added entity resolution on ordinary turns.
        if not any(
            isinstance(v, dict)
            and isinstance(v.get("question"), str)
            and DONOR.search(v["question"][:300])
            for v in h[start : prev + 1]
        ):
            return
        if not _scope_edit(a, engine, now):
            return
    minimum = current[1] if current else None
    positive = current[2] if current else None
    seen = False
    j = prev
    while start <= j < len(h):
        if (
            not isinstance(h[j], dict)
            or not isinstance((v := h[j].get("question")), str)
            or len(v) > 300
        ):
            return
        if h[j].get("reset"):
            break
        body, pre, back = _parts(v)
        old = _intent(body)
        if old:
            if old[0] == "scope":
                break
            seen = True
            if minimum is None:
                minimum = old[1]
            if positive is None:
                positive = old[2]
            h[j] = dict(question=pre + "List projects")
        elif not _scope_edit(a, engine, body):
            break
        if back is not None and not start < back <= j:
            return
        j = back - 1 if back is not None else j - 1
    if not seen and not current:
        return
    query = prefix + "List projects" if current else q
    resolved = compare186.resolve(a, engine, query, h)
    if not resolved:
        return
    spec, arm = resolved
    if arm != "matched" or not spec["within"]:
        return
    return spec, minimum or 1, bool(positive), current[0] if current else "", prev + 1


def _scope_edit(a, engine, q):
    import tasks159

    s = tasks159.normalized(q)
    if any(rule.fullmatch(s) for rule in (ask178.LIST, ask178.ONE, ask178.EXPAND)):
        return True
    edit = tasks159.edit(a, engine, q)
    return edit and set(edit) <= {"code", "cell", "site"}


def _group(row, minimum):
    u = row["donor188"]
    if (
        u["minimum"] != minimum
        or u["measured"] != row["paired172"]["measured"]
        or not u["measured"]
    ):
        raise ValueError("Donor selection disagrees with the measured group.")
    dist = u["distribution"]
    if bool(dist) != (u["qualified_donors"] >= 3):
        raise ValueError("Inconsistent donor coverage.")
    result = {
        k: u[k]
        for k in (
            "donors",
            "qualified_donors",
            "qualified_profiles",
            "sample_only_count",
            "linked_profiles",
            "measured",
            "reason",
            "source",
        )
    }
    result["detecting_donors"] = dist["both"]["detecting_donors"] if dist else None
    return result


def result(a, q, h, spec, minimum, positive, error, prev):
    from guard89 import guard89

    if error:
        d = guard89.prompt(q, h, "entity")
        d["version"] = "HiMOAgent 193"
        if error == "minimum":
            d["memory"].update(reset=False, from_turn=prev, source_turns=[prev])
        d["result"]["answer"] = (
            (
                "每位供者的最低共同测量数可选 1、10、20、50 或 100 条表达谱。"
                if error == "minimum"
                else f"无法应用这些附加条件。请先调整原比较，或问“回到第 {prev} 轮，涉及多少位供者？”查看各项目的两组人数。"
            )
            if d["scope"]["zh"]
            else (
                "Choose a minimum of 1, 10, 20, 50 or 100 jointly measured profiles per donor."
                if error == "minimum"
                else f"This summary cannot apply those conditions. Refine the original comparison or ask “Back to turn {prev}, how many donors?” for counts by project."
            )
        )
        return d
    # Source the eligible study list and URL from the same comparison as the
    # primary answer. No independent reconstruction of the tissue selector.
    d = compare186.result(a, q, h, dict(spec, listing=False), "matched")
    d["version"] = "HiMOAgent 193"

    def t(en, zh):
        return zh if d["scope"]["zh"] else en

    d["memory"].update(
        intent="donor_coverage",
        from_turn=prev,
        source_turns=sorted(set(d["memory"]["source_turns"] + [prev])),
    )
    if not d["records"]:
        return d
    rec = d["records"][0]
    ids = rec.pop("summary186")["ids"]
    filt = dict(parse_qsl(urlsplit(rec["url"]).query), donor188=str(minimum))
    url = "/gene?" + urlencode(filt)
    projects = []
    for i in ids:
        data = a.b.partners(dict(filt, id=i, pair172="1"))
        if data["id"] != i or not data["eligible"]:
            raise ValueError("Project no longer matches.")
        pid = a.b.ROWS[a.b.S[i]["idx"]]["project"].split("/")[-1]
        item = dict(id=i, project=pid)
        for key in ("case", "healthy"):
            item[key] = _group(data["groups184"][key], minimum)
        projects.append(item)

    def amount(g):
        n, k, p = (g[k] for k in ("donors", "qualified_donors", "detecting_donors"))
        if not n:
            samples = g["sample_only_count"]
            return (
                t(f"{samples} sample IDs only", f"仅 {samples} 个样本编号")
                if samples
                else t("no verified donor IDs", "无可核实供者编号")
            )
        if positive:
            if p is None:
                return t(
                    f"{k} eligible of {n} verified (coverage only)",
                    f"达标 {k} 位（已核实 {n} 位，仅列覆盖）",
                )
            return f"{p}/{k}"
        if minimum == 1:
            return t(f"{n} donor" + ("s" if n != 1 else ""), f"{n} 位")
        return t(f"{k}/{n} eligible", f"{k}/{n} 位达标")

    lines = []
    for row in projects:
        case, healthy = amount(row["case"]), amount(row["healthy"])
        lines.append(
            row["project"]
            + t(f" · cases {case}, healthy {healthy}.", f" · 病例 {case}，健康 {healthy}。")
        )
    intro = t(
        f"≥{minimum} jointly measured profile" + ("s" if minimum != 1 else "") + " per donor",
        f"每位供者至少 {minimum} 条共同测量表达谱",
    )
    if positive:
        intro += t(
            " · donors with ≥1 double-positive profile / eligible donors",
            " · 至少有一条双阳性表达谱的供者 / 达标供者",
        )
    elif minimum > 1:
        intro += t(" · eligible / verified donors", " · 达标 / 已核实供者")
    else:
        intro += t(" · verified donors", " · 已核实供者")
    if projects:
        intro += t(".", "。")
    else:
        intro = t(
            "No project measured both genes in both groups. Donor coverage is unavailable.",
            "没有项目在两组中均共同测量这两个基因，无法统计供者覆盖。",
        )
    note = t(
        "Counts are project-specific. Donors are not paired or summed across studies.",
        "按项目和组别分别计数，未配对供者，不能跨项目相加。",
    )
    if positive:
        note += t(
            " Double-positive donor counts require ≥3 eligible donors per group.",
            "每组至少 3 位供者达标才列出双阳性供者数。",
        )
    if spec["preserve"] and spec["site"]:
        note += t(" Original project filter retained.", "保留原项目筛选。")
    if len(lines) > 8:
        lines = lines[:8] + [
            t(
                f"All {len(projects)} studies in Donor coverage.",
                f"全部 {len(projects)} 项见 Donor coverage。",
            )
        ]
    rec.update(
        kind="Donor coverage",
        url=url,
        finding=note,
        summary193=dict(minimum=minimum, positive=positive, projects=projects),
    )
    d["result"]["evidence"][0].update(text=note, url=url)
    d["result"].update(
        answer="\n".join([rec["title"] + " · " + intro, *lines]),
        follow=t("How many donors had double-positive cells?", "有双阳性的供者有多少？")
        if projects and not positive
        else "",
    )
    return d


def install(a, engine):
    if getattr(a, "_ask193", False):
        return
    old = a.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            req = resolve(a, engine, question, history or ())
            if req:
                return result(a, question, history or (), *req)
        return old(question, online, emit, history, chart)

    a.run = run
    a._ask193 = True
