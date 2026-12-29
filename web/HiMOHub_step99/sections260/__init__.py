"""HiMOAgent, spatial RNA, public whole-section contrasts."""

from datetime import datetime, timezone
from functools import wraps
from urllib.parse import urlencode
from statistics import median
from .ui import build
import re

FLOORS = ("1", "5", "10", "25")


def install(agent):
    if getattr(agent, "_sections260", False):
        return
    import spatial_service30 as sp

    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "sections":
            data = answer(sp, question, history or (), chart)
            if data:
                return data
            chart = None
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._sections260 = True


def server_patch(src, once):
    point = "import latency190\nlatency190.install(assistant65)"
    return once(src, point, "import sections260\nsections260.install(assistant65)\n" + point)


def _rx(pattern):
    return re.compile(pattern, re.I)


_SYMBOL = _rx(r"[a-z][a-z0-9_.-]{0,59}")
_STOP = set(
    "YES NO STOP MENU HELP UC CD RA IPF MS SLE IBD B T DATA MORE WHY HERE WHAT IT THE THAT AND WHICH NOT START SOURCE OTHER DONORS CELLS CASE CONTROL TEAMS ME DATASET HI SKIN TB WHO ANALYSIS PAIR GENE ALL NEXT GSE RNA DNA LIMITS STABILITY NA MS OR NOW P Q TV HI HERE ARE YOU WHY HOW WHERE CHART PLOT CUTOFF SECTIONS COVERAGE OTHER HIGHER SHOW SUMMARY SOURCE".split()
)
_NO = _rx(
    r"疾病|克罗恩|治疗|病种|对照|健康|药物|蛋白|选区|框内|框外|局部|切换项目|框选|(?<![a-z0-9])(?:GSE[0-9]+|GSM[0-9]+|GPL[0-9]+|UC|CD|MS|RA|SLE|IBD|IPF|MS|psoriasis|treatment|disease|healthy|controls?|cases?|region|area|roi|box|protein|methylation|tissue|patients? with)(?![a-z0-9])"
)
_TOPIC = _rx(
    r"切片|方向|相反的有几张|反向|反了|反转|反过来|同向|相反|有几张|多少张|位置|达标|可比|中位|覆盖|哪几张|一致|门槛|阈值|稳健|稳定|敏感|稳吗|稳不稳|哪个更高|哪一侧|\b(?:sections?|slides?|direction\w*|opposite|agreement|ties?|sign|consistent|consistency|reverse\w*|disagree\w*|agree\w*|median|minimum|cutoff\w*|threshold\w*|sensitive|sensitivity|robust\w*|stable|stability|coverage|per side|positions?|spots?|eligible|comparable|which side)\b"
)
_ROBUST = _rx(
    r"门槛|阈值|稳健|稳定|敏感|稳吗|稳不稳|换个标准|改变每侧|\b(?:cutoff\w*|threshold\w*|sensitive|sensitivity|robust\w*|stable|stability|change|changing|vary\w*|different minimum)\b"
)
_REVERSE = _rx(
    r"反向|相反|反转|反了|反过来|逆向|不一致|相悖|不同方向|反着|\b(?:opposite|reverse\w*|disagree\w*|discordant|differ|inconsistent|go the other way|flip\w*|contrary)\b"
)
_REF = _rx(
    r"当前切片|这张切片|这张图|所选切片|当前这张|参考切片|与这张|和这张|\b(?:this|current|selected|anchor|reference) (?:section|slide)\b"
)
_INFER = _rx(
    r"供[体者]|独立|多少人|病人|患者|能证明|显著|p ?值|具体来源|\b(?:donors?|patients?|people|significant|significance|p[ -]?values?|independent\w*|cellular source|cell of origin|proves?|individuals?)\b"
)
_NAME = re.compile(r"(?<![A-Za-z0-9._-])[A-Za-z][A-Za-z0-9._-]{0,59}(?![A-Za-z0-9._-])")
_REQUEST = _rx(
    r"(?:(?>请问|换一个|换成|改成|切换到|改为|试试|换|看|再|请|只|那|用|查|基因|其他|测过|在|有没有|有|覆盖|比较|同一面板|这个面板|改用|测|这些切片|该|的|呢|如何|怎么样|过|到|另一个|换个|想|能|吗|这里|了|数据|结果|也|[ ,，]|\b(?:with|what|how|about|switch|to|and|try|compare|do|did|we|you|have|for|is|there|available|use|this|it|gene|also|measured|measuring|measure|here|coverage|the|covered|in|included|panel|please)\b)*)"
)


def gene_request(text):
    # Require one named target plus a small request vocabulary. Exclude short
    # disease names, accessions and common standalone words.
    symbols = []
    for m in _NAME.finditer(text):
        name = m[0]
        if (
            name.upper() in _STOP
            or name.lower()
            in (
                "what",
                "how",
                "about",
                "we",
                "use",
                "with",
                "for",
                "try",
                "you",
                "do",
                "to",
                "is",
                "gene",
                "are",
                "coverage",
            )
            or len(name) < 2
        ):
            continue
        if not (
            re.search(r"[0-9]", name) or name.isupper() or text != name and not _TOPIC.search(text)
        ):
            continue
        if _REQUEST.fullmatch(text[: m.start()] + " " + text[m.end() :]):
            symbols.append(name.upper())
    if len(symbols) == 1:
        return symbols[0]


_UNITS = _rx(
    r"每[一侧边组方]+|两侧|门槛|至少|最低|位置|位点|阈值|每类|\b(?:per side|on each side|each side|minimum|at least|positions?|spots?|cutoff|threshold)\b"
)
_NUM = _rx(r"(?<![a-z0-9])\d+(?:\.\d+)?(?![a-z0-9])")


def parse(q, v=None):
    if not isinstance(q, str) or len(q) > 200:
        return
    from anchor151 import PREFIX

    text = PREFIX.sub("", q).strip().rstrip("。?？!！.").strip()
    if v and isinstance(v.get("id"), str) and 1 <= len(v["id"]) <= 25:
        text = re.sub(
            r"(?<![a-z0-9])" + re.escape(v["id"]) + r"(?![a-z0-9])", "", text, flags=re.I
        ).strip()
    if not text or _NO.search(text):
        return
    if re.fullmatch(
        r"(?i)(?:(?:please )?(?:summari[sz]e|explain|describe|interpret|compare|show|analy[sz]e) (?:this|the|current|this current|the current) (?:view|chart|table|plot|map|result|results|figure|comparison)|(?:请|帮我|再|重新)*(?:解释|解读|总结|分析|比较|看|查看|打开|回到|恢复)(?:一下)?(?:这个|这张|本|当前|原始|原|选中|的|图|结果|视图|图表|页面|差异|数据|原表|表格|对比|比较)+|看原表|这张图说明什么)",
        text,
    ):
        return "summary", None
    if _INFER.search(text):
        return "inference", None
    if re.search(
        r"(?i)^(?:门槛|阈值|每侧|至少|最低|改为|改成|换成|per side|floor|cutoff|min(?:imum)?|at least)?\s*(?:≥|>=|=)?\s*[0-9]+(?:\s*(?:个)?(?:位置|位点|spots?|positions?)?(?:呢|怎么样|时)?| (?:per|on each) side)$",
        text,
    ):
        num = _NUM.search(text)[0]
        return ("summary", num) if num in FLOORS else ("floor", None)
    if name := gene_request(text):
        return "gene", name
    named = [
        x[0]
        for x in _NAME.finditer(text)
        if re.search("[0-9]", x[0]) or (x[0].isupper() and x[0] not in _STOP and len(x[0]) > 2)
    ]
    if named:
        if len(named) != 1 or not v or named[0].upper() != str(v.get("gene", "")).upper():
            if _TOPIC.search(text) and len(named) == 1 and not _NUM.search(text):
                return "gene", named[0].upper()
            return
    if re.search(r"另一个基因|换.*基因|其他基因|another gene|other gene", text, re.I):
        return "askgene", None
    numbers = _NUM.findall(text)
    if len(numbers) == 1 and (
        _UNITS.search(text)
        or re.fullmatch(
            r"(?i)(?:那|换成|改成|改为|如果是|只看|变成|what about |try )?\s*\d+\s*(?:呢|如何|怎么样)?",
            text,
        )
    ):
        if numbers[0] not in FLOORS:
            return "floor", None
        if not _ROBUST.search(text):
            return "summary", numbers[0]
    if not _TOPIC.search(text) and not _REVERSE.search(text):
        return
    if _REF.search(text):
        return "anchor", None
    if _ROBUST.search(text) or len(numbers) > 1 and _UNITS.search(text):
        return "robust", numbers[0] if len(numbers) == 1 else None
    if _REVERSE.search(text):
        return "reverse", None
    return "summary", None


def validated(sp, v):
    import across253 as api

    if set(v) != {"kind", "id", "a", "b", "gene", "floor", "condition"} or not all(
        type(x) is str and len(x) < 120 for x in v.values()
    ):
        raise ValueError("Unexpected spatial fields.")
    if v["kind"] != "sections" or v["floor"] not in FLOORS or not _SYMBOL.fullmatch(v["gene"]):
        raise ValueError("Unexpected section selection.")
    path, m = sp.get_id(v)
    panel = api.INDEX[m["id"]]
    sp.lookup(panel, v["gene"])
    names = sp.read(path / "association.json")["atlas"]["names"]
    if v["a"] == v["b"] or any(v[k] not in names for k in ("a", "b")):
        raise ValueError("Invalid reference pair.")
    pool = [x for x in sp.META.values() if api.cohort(x) == api.cohort(m)]
    members = [x for x in pool if api.INDEX[x["id"]] == panel]
    conditions = {x["condition"] for x in members}
    if (
        len(members) < 2
        or v["condition"]
        and (len(conditions) < 2 or v["condition"] not in conditions)
    ):
        raise ValueError("Invalid section filter.")
    return panel, pool


def metric(rows, i, j, cut):
    diffs = []
    for row in rows:
        if row["means"] and min(row["counts"][i], row["counts"][j]) >= cut:
            diffs.append((row["id"], row["means"][i] - row["means"][j]))
    diffs.sort(key=lambda x: -x[1])
    n = len(diffs)
    d = median(x for _, x in diffs) if n else None
    up = sum(y > 0 for _, y in diffs)
    down = sum(y < 0 for _, y in diffs)
    return dict(
        minimum=cut, eligible=n, higher_a=up, higher_b=down, ties=n - up - down, median=d
    ), diffs


def describe(r, v, task, zh):
    def say(zh_text, en_text):
        return zh_text if zh else en_text

    def delta(d):
        return "—" if d is None else f"{d:+.4g}" if d else "0"

    a, b = v["a"], v["b"]
    i, j = r["names"].index(a), r["names"].index(b)
    if any(not any(row["counts"][k] for row in r["rows"]) for k in (i, j)):
        raise ValueError("Reference missing in this section set.")
    rows = [x for x in r["rows"] if not v["condition"] or x["condition"] == v["condition"]]
    choices = {cut: metric(rows, i, j, int(cut)) for cut in FLOORS}
    cut = v["floor"]
    current, points = choices[cut]
    k, g = r["id"], r["gene"]
    n = current["eligible"]
    x = current["higher_a"]
    y = current["higher_b"]
    ties = n - x - y
    total = len(rows)
    d = current["median"]
    focus = "table"
    pre = say(
        f"{g} · 每侧至少 {cut} 个位置，{total} 张中 {n} 张可比。",
        f"{g} · {n}/{total} sections qualify at ≥{cut} positions per side. ",
    )
    brief = pre
    orientation = 0 if not d else (1 if d > 0 else -1)
    scope_name = (
        next(iter({m["condition"] for m in rows}))
        if len({m["condition"] for m in rows}) == 1
        else say("全部条件", "All conditions")
    )
    direction = say(
        f"{a} 侧较高 {x} 张，{b} 侧较高 {y} 张，持平 {ties} 张。",
        f"{a} higher in {x}, {b} higher in {y}, {ties} tied.",
    )
    if n:
        brief += direction
    else:
        brief += say(
            "没有满足两侧位置数要求的切片，方向无法判断。",
            "No direction can be assigned at this minimum.",
        )
    compare = orientation
    chosen = points
    if task == "anchor":
        chosen = [(s, x) for s, x in points if s != k]
        anchor = dict(points).get(k)
        compare = 0 if not anchor else (1 if anchor > 0 else -1)
    aligned = [s for s, z in chosen if z * compare > 0]
    reversed_ids = [s for s, z in chosen if z * compare < 0]
    if task == "anchor":
        if not compare:
            why = (
                say("当前切片不在达标范围内", "The current section is outside the eligible set")
                if anchor is None
                else say("当前切片两侧均值相同", "The current section is tied")
            )
            brief = (
                f"{k} · "
                + why
                + say("，无法用作方向参照。", ". It gives no direction for comparison.")
            )
        else:
            brief = say(
                f"{k} 的 {g} 在 {a if compare > 0 else b} 侧较高。另有 {len(aligned)} 张同向、{len(reversed_ids)} 张相反、{ties} 张持平。",
                f"{k} has higher {g} on the {a if compare > 0 else b} side. Of the other eligible sections, {len(aligned)} agree, {len(reversed_ids)} are opposite and {ties} are tied.",
            )
    elif task in ("summary", "reverse", "gene") and n:
        if n == 1:
            brief += say(
                "仅一张达标，无法比较跨切片方向。", " A single section cannot establish agreement."
            )
        elif not compare:
            brief += say(
                "差值中位数为 0，无法指定同向或相反。",
                " The median is zero, so it has no direction.",
            )
        elif task != "reverse":
            brief += say(
                f"{len(aligned)}/{n} 张与差值中位数同向。",
                f" {len(aligned)}/{n} agree with the median difference.",
            )
    if task in ("anchor", "reverse") and compare and chosen:
        if reversed_ids:
            shown = ("、" if zh else ", ").join(reversed_ids[:5]) + (
                "…" if len(reversed_ids) > 5 else ""
            )
            focus = reversed_ids[0]
            if task == "reverse":
                brief = pre + say(
                    f"其中 {len(reversed_ids)} 张与差值中位数方向相反，均为 {a if compare < 0 else b} 侧较高。",
                    f"{len(reversed_ids)} are opposite to the median, with higher expression on the {a if compare < 0 else b} side. ",
                )
            brief += say(
                "相反切片按表中顺序为 " + shown + ("。" if not shown.endswith("…") else ""),
                " Opposite sections in table order · "
                + shown
                + ("." if not shown.endswith("…") else ""),
            )
        elif n > 1:
            brief += say("没有方向相反的切片。", " No sections go in the opposite direction.")
    if task == "gene":
        measured = sum(bool(z["means"]) for z in rows)
        brief = (
            say(
                f"{g} 在 {measured} 张切片上有测量，每侧至少 {cut} 个位置时 {n} 张可比。",
                f"{g} was measured on {measured} sections. {n} qualify at ≥{cut} positions per side. ",
            )
            + brief[len(pre) :]
        )
    if task == "robust":
        focus = "limits"
        mm = [x[0] for x in choices.values()]
        medians = [x["median"] for x in mm]
        if any(x["eligible"] < 2 for x in mm):
            state = say(
                "部分门槛下不足两张可比切片，无法判断方向是否稳定。",
                "Fewer than two sections qualify at one or more cutoffs. Stability cannot be assessed.",
            )
        elif not all(medians):
            state = say(
                "有门槛下差值中位数为 0，方向并非始终明确。",
                "At least one median is zero. The direction is not defined at every cutoff.",
            )
        elif min(medians) < 0 < max(medians):
            state = say(
                "改变位置门槛后，中位差方向发生反转。",
                "The median difference changes sign across cutoffs.",
            )
        else:
            higher = a if medians[0] > 0 else b
            state = say(
                f"四个门槛下差值中位数均为{'正' if medians[0] > 0 else '负'}，{higher} 侧较高。",
                f"The median difference favors {higher} at all four cutoffs.",
            )
        counts = " / ".join(str(x["eligible"]) for x in mm)
        values = " / ".join(delta(x) for x in medians)
        brief = say(
            f"{g} · {state}每侧至少 1、5、10、25 个位置时，达标切片数依次为 {counts}，{a} − {b} 中位差为 {values}。",
            f"{g} · {state} At ≥1, 5, 10 and 25 positions per side, {counts} sections qualify, respectively. Median {a} − {b} differences are {values}.",
        )
    caution = say(
        "切片可来自同一供者。RNA 参考标签不能独立确认细胞来源。",
        "Sections may share donors. RNA reference labels cannot independently identify cellular origin.",
    )
    if task == "inference":
        brief = caution + say(
            "这里不能估计独立供者数或供者间显著性。",
            " These counts do not estimate donor numbers or between-donor significance.",
        )
    proof = f"{r['project']} · {r['tissue']} · {scope_name} · {g} · {a} − {b} · n ≥ {cut}"
    proof += say(f"。差值中位数 {delta(d)}。", f". Median difference {delta(d)}. ")
    if r["excluded"]:
        proof += say(
            f"另有 {r['excluded']} 张面板不同，未合并。",
            f"{r['excluded']} other sections use a different panel and were excluded. ",
        )
    if task != "inference":
        proof += caution
    stats = dict(
        current,
        total=total,
        measured=sum(bool(z["means"]) for z in rows),
        gene=g,
        project=r["project"],
        tissue=r["tissue"],
        condition=v["condition"],
        unit=r["unit"],
        first=a,
        second=b,
        section=k,
        excluded_panels=r["excluded"],
        direction_basis="anchor" if task == "anchor" else "median",
        same=len(aligned) if compare else None,
        opposite=(reversed_ids if compare else None),
        cutoffs=[x[0] for x in choices.values()],
    )
    return brief, proof, stats, focus


def answer(sp, q, history, v):
    import across253 as api

    task = parse(q, v)
    if not task:
        return
    panel, pool = validated(sp, v)
    kind, change = task
    zh = bool(re.search("[一-鿿]", q))

    def say(cn, en):
        return cn if zh else en

    chart = dict(v)
    alert = None
    if kind == "gene":
        if change not in sp.features(panel)[1]:
            other = sum(
                api.INDEX[m["id"]] != panel
                and (not v["condition"] or m["condition"] == v["condition"])
                and change in sp.features(api.INDEX[m["id"]])[1]
                for m in pool
            )
            alert = say(
                f"{change} 未列入当前基因面板。", f"{change} is absent from this gene panel. "
            )
            if other:
                alert += say(
                    f"另有 {other} 张使用其他面板的切片测过该基因，未合并。",
                    f"{other} sections on other panels measured this gene and were not pooled. ",
                )
            alert += say(f"当前仍为 {v['gene']}。", f"The active gene remains {v['gene']}.")
        else:
            chart["gene"] = change
    elif kind == "askgene":
        alert = say(
            "请给出一个基因名，沿用当前两侧标签、条件与门槛。",
            "Enter one gene symbol to check this panel with the same filters.",
        )
    elif kind == "floor":
        alert = say(
            "每侧位置门槛可选 1、5、10 或 25。", "Choose 1, 5, 10 or 25 positions per side."
        )
    elif change:
        chart["floor"] = change
    r = api.summarize(sp, chart)
    chart["gene"] = r["gene"]
    text, proof, stats, focus = describe(r, chart, kind, zh)
    params = dict(
        id=chart["id"],
        view="expression",
        gene=r["gene"],
        across=chart["a"] + "," + chart["b"],
        floor=chart["floor"],
    )
    if chart["condition"]:
        params["condition"] = chart["condition"]
    params["focus260"] = focus
    url = "/spatial?" + urlencode(params)
    title = say("核对切片表", "Open section table") + " · " + r["gene"]
    ev = dict(id="V1", label=title, text=proof, url=url)
    rec = dict(
        id="V1", title=title, kind="Spatial RNA sections", url=url, finding=proof, stats=stats
    )
    return dict(
        version="HiMOAgent 260",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(zh=zh, genes=[r["gene"]], diseases=[], programs=[], populations=[]),
        records=[] if alert else [rec],
        chart=chart,
        view71=dict(url=url, label=title),
        memory=dict(topic=title, available=len(history), intent="chart", reset=True),
        trace=[dict(role="Matched sections", status="ok", count=int(not alert))],
        literature=dict(status="off", items=[]),
        result=dict(
            mode="no_match" if alert else "records",
            answer=alert or text,
            next="",
            evidence=[] if alert else [ev],
            ids=[] if alert else ["V1"],
        ),
    )
