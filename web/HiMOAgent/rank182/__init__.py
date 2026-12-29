"""Follow an explicit public partner ranking using questions alone.

The quoted ordinal always belongs to the requested direction's filtered list.
Before pair selection, a change of scope reranks the original gene. Afterwards
a change keeps the pair fixed until the researcher requests the ranking again.
"""

from urllib.parse import urlencode, parse_qsl, urlsplit
from copy import copy
import re
import top179, tasks159, labels124, corr165
from anchor151 import PREFIX
from guard89 import guard89
from scope174 import SITES


def rx(s):
    return re.compile(s, re.I)


WORDS = "first second third fourth fifth sixth seventh eighth ninth tenth".split()
CN = "零一二三四五六七八九十"
ZH_RANK = rx(
    r"第\s*([0-9]{1,3}|[一二三四五六七八九十])\s*(?:个|名|项|位|条)?(?:结果|基因|伙伴|相关基因|基因对)?|首(?:位|项|个|名)(?:结果|基因)?"
)
EN_RANK = rx(
    r"(?<![A-Za-z0-9_])(?:("
    + "|".join(WORDS)
    + r")|(?:rank(?:ed)? |number |no\.? |#)\s*(\d{1,3})|(\d{1,3})(?:st|nd|rd|th))(?: (?:one|match|gene|result|partner|pair|hit|entry|correlation))?(?![A-Za-z0-9_])"
)
SYMBOL = rx(r"(?<![a-z0-9_.-])[A-Z][a-z0-9_.-]{0,40}(?![a-z0-9_.-])")
RESET = rx(
    r"(?:(?:show|back to|restore|return to)(?: me)? (?:the )?(?:ranking|gene ranking|list|partners|rankings|partner list)|(?:返回|恢复|查看|重新|看)(?:基因|伙伴|相关基因)?(?:排序|排名|列表))"
)
ROBUST = rx(
    r"(?:is |are )?(?:it |this |that |the |the result |the correlation )?(?:still )?(?:stable|robust|consistent)|(?:what if (?:we|you) |after |also )?(?:omit|leave out|remove|exclude|excluding|removing|dropping|drop) (?:each|a|one|one study|a single) (?:source|study|cohort)(?: at a time)?|(?:test|check|assess|show)(?: its| the)? (?:stability|robustness|source influence)|(?:逐一|逐个|按来源|再|如果|依次)?(?:剔除|去除|去掉|排除)(?:一个|单个|每个|任一)?(?:研究来源|来源|队列|研究)(?:后|后还稳定吗|后会怎样|会怎样)?|(?:这个|它的|该|这个结果|结果|相关性|相关)?(?:是否|还)?(?:稳健|稳定|可靠|一致)(?:性|吗|么|不|如何)?|(?:按来源|逐来源)(?:核查|检验|检查|复核|稳定性|剔除|去掉)|(?:核查|看看|查看)(?:稳定性|稳健性)"
)
SHOW = rx(
    r"(?:show|give|open|list|see|display|plot|export|download|check)?(?: me)?(?: the| its)? ?(?:scatter|scatter ?plot|source projects|project means|paired projects|projects|studies|sources|mean scatter ?plot|means|plot|results|details|evidence|correlation)(?: and (?:sources|projects|evidence))?|(?:which|what) (?:sources|projects|studies)(?: support (?:it|this|that))?|(?:查看|显示|给出|看看|看|打开|下载|列出|导出)?(?:项目均值散点图|均值散点图|项目散点图|项目均值|均值|散点图|来源|研究|研究来源|项目|证据|相关性|详情|项目列表|结果)(?:和来源|及来源|有哪些|是哪些)?|哪些(?:研究|来源|项目)(?:支持|支持这个结果)?"
)
WRAP = rx(
    r"^(?:(?:show me|what about|how about|is|open|show|and|for|plot|check|look at|which|the) |请问|请|帮我|看看|查看|看|那么|那|打开|验证|换成|只看|再看|排名)*$"
)
ASK_DRIVER = rx(r"影响|influenc|drives|matters most")


def norm(text):
    return " ".join(text.strip(" \t\r\n?？。.！!").split()).rstrip("呢").strip()


def action(s):
    s = re.sub(r" for(?: the)?$", "", s, flags=re.I)
    if corr165.ASK.fullmatch(s) or ROBUST.fullmatch(s):
        return "driver" if ASK_DRIVER.search(s) else "influence"
    if SHOW.fullmatch(s):
        return "means"


def around(s, hit):
    left = s[: hit.start()].strip(" ,，")
    right = s[hit.end() :].strip(" ,，的")
    if left and not WRAP.fullmatch(left + " " if left[-1].isascii() else left):
        if right:
            return
        right = left
    return action(right) if right else "means"


def op(a, engine, text):
    s = norm(text)
    if not s or len(s) > 126:
        return
    if RESET.fullmatch(s):
        return ("reset", None)
    direct = action(s)
    if direct:
        return (direct, None)
    for pattern in (ZH_RANK, EN_RANK):
        hit = pattern.search(s)
        if not hit:
            continue
        intent = around(s, hit)
        if not intent:
            return
        if pattern is ZH_RANK:
            raw = hit[1] or "1"
            ix = int(raw) if raw.isdigit() else CN.index(raw)
        else:
            ix = WORDS.index(hit[1].lower()) + 1 if hit[1] else int(hit[2] or hit[3])
        return (intent, ix)
    # Exact named scopes take precedence over gene-like short disease names.
    if s.lower() in (
        "all profiles",
        "all cell types",
        "all cells",
        "全部细胞",
        "所有细胞",
        "全部表达谱",
    ):
        return ("change", {"cell": ""})
    edit = tasks159.edit(a, engine, s)
    if edit and set(edit).issubset({"code", "cell", "site"}):
        return ("change", edit)
    for hit in SYMBOL.finditer(s):
        symbol = hit[0].upper()
        if symbol not in a.b.sc._GENEMAP:
            continue
        intent = around(s, hit)
        if intent:
            return (intent, symbol)


def follow(a, engine, q, h):
    if not isinstance(q, str) or len(q) > 175 or not h:
        return
    # A nominal ranking anchor is mandatory. Never consult client-provided
    # summaries, entities, URLs, source counts or project lists.
    floor = max(0, len(h) - 100)
    if not any(
        isinstance(x, dict)
        and isinstance(x.get("question"), str)
        and top179.CORRELATION.search(x["question"][:261])
        and top179.GENES.search(x["question"][:261])
        for x in h[floor:]
    ):
        return
    i = len(h)
    edits = []
    origin = None
    while isinstance(q, str) and 0 < len(q) <= 300:
        prefix = PREFIX.match(q)
        prev = i - 1
        if prefix:
            prev = int(prefix[1] or prefix[2]) - 1
            if not floor <= prev < i:
                return
            if not edits:
                origin = prev + 1
            q = q[prefix.end() :]
        if edits:
            spec = top179.parse(a, engine, q)
            if spec:
                break
            if spec is not None or h[i].get("reset"):
                return
        if prev < floor or not isinstance(h[prev], dict):
            return
        edit = op(a, engine, q)
        if not edit:
            return
        edits.append(edit)
        i = prev
        q = h[i].get("question")
    else:
        return
    selected = None
    for event, value in reversed(edits):
        if event == "reset":
            selected = None
        elif event == "change":
            spec.update(value)
        elif value is not None or selected is None:
            selected = (dict(spec), value if value is not None else 1, value is None)
    return spec, selected, edits[0][0], origin or i + 1, bool(origin)


def prepare(spec):
    p = copy(spec["p"])
    p["diseases"] = [spec["code"]] if spec["code"] else []
    p["populations"] = [spec["cell"]] if spec["cell"] else []
    p.tissues = (spec["site"],) if spec["site"] else ()
    return p


def context(a, spec):
    code, site = spec["code"], spec["site"]
    kw = dict(gene=spec["gene"], dx=a.dx[code]["disease_id"] if code else "", lineage=spec["cell"])
    if site:
        p = prepare(spec)
        ids = [s["sc"] for _, _, sc in a.scopes(p) for s in a._sc(p, sc)]
        if not ids:
            return
        kw["ids"] = ",".join(map(str, ids))
    return kw if a.b.ids(kw) else None


def url(kw):
    return "/gene?" + urlencode(dict(kw, view="corr"))


def answer(a, q, h, state):
    spec, selected, action, origin, branch = state

    def remember(d):
        d["version"] = "HiMOAgent 182"
        d["memory"].update(from_turn=origin, source_turns=[origin], reset=False)
        if branch:
            d["memory"]["branch151"] = True
        return d

    if not selected:
        return remember(top179.result(a, q, h, dict(spec, p=prepare(spec))))
    source, key, implicit = selected
    selection = context(a, source)
    candidates = a.b.corr(selection)["rows"] if selection else []
    direction = source["direction"]
    partners = [r["gene"] for r in candidates if not direction or direction * r["r"] > 0]
    index = key if isinstance(key, int) else partners.index(key) + 1 if key in partners else 0
    d = guard89.prompt(q, h, "entity")
    zh = d["scope"]["zh"]

    def t(en, cn):
        return cn if zh else en

    if not 1 <= index <= len(partners):
        msg = t(
            f"The requested partner is outside the {len(partners)} ranked results.",
            f"当前排名有 {len(partners)} 项，未找到指定结果。",
        )
        d["result"]["answer"] = msg
        if selection:
            link = url(selection)
            title = t("Partner ranking", "相关基因排名")
            d["records"] = [
                dict(id="D1", kind="Gene correlations", url=link, title=title, finding=msg)
            ]
            d["result"].update(
                ids=["D1"], evidence=[dict(id="D1", label=title, text=msg, url=link)]
            )
        return remember(d)
    first = spec["gene"]
    second = partners[index - 1]
    changed = any(spec[k] != source[k] for k in ("code", "site", "cell"))
    cell = t(spec["cell"], labels124.ZH.get(spec["cell"], spec["cell"])) or t(
        "All profiles", "全部表达谱"
    )
    tag = " · ".join(
        x
        for x in [
            spec["code"] or t("Full atlas", "全图谱"),
            t(spec["site"], SITES.get(spec["site"], spec["site"])),
            cell,
        ]
        if x
    )
    rank = t("Fixed pair", "固定基因对") if changed else t(f"Result {index}", f"第 {index} 项")
    if not changed and direction:
        rank = t(
            ("Positive" if direction == 1 else "Negative") + f" result {index}",
            ("正" if direction == 1 else "负") + "相关" + rank,
        )
    if not changed and implicit:
        rank += t(" (default)", "（默认）")

    pair = first + " / " + second
    title = " · ".join([tag, rank, pair])
    d["scope"].update(
        diseases=[spec["code"]] if spec["code"] else [],
        populations=[spec["cell"]] if spec["cell"] else [],
        genes=[first, second],
    )
    d["memory"].update(topic=title, intent="correlation")
    kw = context(a, spec) if changed else selection
    if not kw:
        d["result"]["answer"] = title + " · " + t("No matching projects.", "没有匹配项目。")
        return remember(d)
    xy = dict(kw, gene=first + "," + second)
    data = a.b.corr(xy)
    n = len(data["points"])
    r = data["rows"][0]["r"] if data["rows"] else None
    if r is None:
        msg = (
            t(
                f"Only {n} projects have both means. At least 5 are required.",
                f"两个基因均有均值的项目只有 {n} 个，至少需要 5 个。",
            )
            if n < 5
            else t("Too little variation across project means.", "项目均值的变异不足。")
        )
    else:
        msg = t(
            f"Pearson r = {r:+.6f} across {n} paired projects.",
            f"{n} 个项目的均值间 Pearson r = {r:+.6f}。",
        )
    row = dict(
        id="D1",
        kind="Coexpression",
        title=title,
        url=url(xy),
        finding=msg,
        unit="projects",
        n=n,
        r=r,
    )
    d["records"] = [row]
    note = t(
        "Project labels set the scope. Means pool all study groups and sites.",
        "按项目标签筛选，均值合并项目内各研究组和部位。",
    )
    d["result"].update(
        ids=["D1"],
        mode="records" if r is not None else "no_match",
        evidence=[
            dict(id="D1", label=t("Project means", "项目均值散点图"), text=note, url=row["url"])
        ],
    )
    text = title + " · " + msg
    if r is not None:
        check = corr165.make(a.b, row)
        if not check:
            raise ValueError("Project means and source influence disagree")
        check["summary"] = corr165.summary(check, zh)
        d["corr165"] = check
        valid = [x for x in check["groups"] if x["r"] is not None]
        count = len(valid)
        total = len(check["groups"])
        if action == "means":
            text += t(f" {total} study sources.", f"共 {total} 个来源。")
        elif action == "driver":
            text += " " + check["summary"]
        elif count:
            signs = sum(x["r"] * r > 0 for x in valid)
            span = (
                corr165.display(check["low"]) + t(" to ", " 至 ") + corr165.display(check["high"])
            )
            same = t(f" {signs} kept the original sign.", f"其中 {signs} 次方向不变。") if r else ""
            text += (
                t(
                    f" Removing one source at a time gave {count}/{total} estimates (r {span}).",
                    f"逐一剔除来源后，{count}/{total} 次可计算（r 为 {span}）。",
                )
                + same
            )
        else:
            text += " " + check["summary"]
    d["result"]["answer"] = text
    return remember(d)


def install(assistant65, tissues81):
    if getattr(assistant65, "_rank182", False):
        return
    old = assistant65.run

    def run(question, online=False, emit=None, history=(), chart=None):
        state = (
            None
            if online or chart is not None
            else follow(assistant65, tissues81, question, history)
        )
        return (
            answer(assistant65, question, history, state)
            if state
            else old(question, online, emit, history, chart)
        )

    assistant65.run = run
    assistant65._rank182 = True
