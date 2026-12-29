"""Follow a disease row without replacing its gene, reference, population or tissue."""

import re
import free86
import strata104 as old
from rank104 import scope104
from guard89 import guard89


def rx(s):
    return re.compile(s, re.I)


BYDX = rx(
    r"(?:show (?:the )?(?:(?:models?|studies|sources?) (?:in|for) )?|what about |how about |only (?:in )?|which (?:studies|sources|cohorts) (?:support (?:it|this) )?(?:for |in )?|what (?:is|are) the sources? (?:for |in )?|and |in |只看|那|换成|仅看|只想看|查看|看)?(.{1,90}?)(?:呢|的来源(?:有哪些)?|有哪些来源|有哪些研究|的研究|的数据|的模型|的证据| sources?| studies)?"
)
DIRECTION = rx(
    r"(?:which (?:diseases|conditions) (?:are |show )?(higher|lower|upregulated|downregulated)(?: expression)?|(?:那|那么)?(上调|降低|下调|升高)(?:的是|的有|的)?哪些(?:病种|疾病|病)|(?:那|那么)?哪些(?:疾病|病种|病)(?:会|有)?(上调|降低|下调|升高))(?:呢)?"
)
ALL = rx(
    r"(?:show )?(?:all (?:tested )?(?:diseases|conditions)|back to all diseases|(?:回到|查看)?(?:全部|所有)(?:受检)?(?:病种|疾病))"
)
SOURCES = rx(
    r"(?:which|show|list)(?: the)? (?:studies|projects|cohorts|sources|datasets)(?: support (?:it|this|that))?|哪些(?:项目|研究|来源|队列)(?:支持)?|(?:有哪些|查看)(?:来源|队列|项目)|来源(?:有哪些)?"
)


def exact(a, t):
    # Accept only an exact standalone name, abbreviation or known single
    # disease spelling; never strip unrecognized words from a mixed request.
    t = t.strip()
    if not t:
        return
    norm = lambda x: re.sub(r"[\s’'./‐‑–-]+", "", free86.normalize(x)).casefold()
    key = norm(t)
    lookup = getattr(a, "_names106", None)
    if lookup is None:
        lookup = {}
        for code, item in a.dx.items():
            for label in [code, item["disease"], item["label"]]:
                lookup.setdefault(norm(label), set()).add(code)
        a._names106 = lookup
    codes = lookup.get(key)
    if codes and len(codes) == 1:
        return next(iter(codes))
    if key in ("crohnsdisease", "crohns", "克罗恩"):
        return "CD"
    if key == "ulcerativecolitis":
        return "UC"


def update(a, q):
    t = free86.normalize(q).strip(" ?？.。!")
    if ALL.fullmatch(t):
        return dict(dx106="", sources106=False)
    if SOURCES.fullmatch(t):
        return dict(sources106=True)
    direction = DIRECTION.fullmatch(t)
    if direction:
        return dict(
            dx106="", direction="higher" if scope104.UP.search(t) else "lower", sources106=False
        )
    m = BYDX.fullmatch(t)
    if m:
        code = exact(a, m[1])
        if code:
            return dict(dx106=code, sources106=False)
    if old.REF.fullmatch(t.removesuffix("呢")):
        t = t.removesuffix("呢")
    if t.endswith("呢") and not old.CHANGE.fullmatch(t):
        t = "那" + t
    if len(t) > 105:
        return
    return old.switch(a, t)


def prior(a, q, h):
    if not h:
        return
    changes = []
    # Only replay short contiguous follow-ups after a recognized disease screen.
    # No stored answer text, identifiers, filter dictionaries or results are used.
    for i in range(len(h) - 1, max(-1, len(h) - 21), -1):
        row = h[i]
        text = row.get("question", "")
        if not isinstance(text, str) or len(text) > 350 or not text.strip():
            return
        candidate = scope104.parse(a, text) if scope104.FRAME.search(text) else None
        if candidate and "error" not in candidate:
            for patch in reversed(changes):
                candidate.update(patch)
            return candidate, i + 1
        if row.get("reset") or not free86.supported(text):
            return
        item = update(a, text)
        if not item or "error" in item:
            return
        changes.append(item)


def explain(a, q, h, params, origin):
    local = dict(params)
    code = local.pop("dx106", "")
    sources = local.pop("sources106", False)
    data = old.answer(a, q, h, local, origin)
    data["version"] = "HiMOAgent 106"
    if "error" in local:
        return data
    zh = data["scope"]["zh"]
    tr = lambda en, cn: cn if zh else en
    name = data["memory"]["topic"]
    if not code:
        if sources and data.get("strata104"):
            research = data["records"]
            higher = local["direction"] == "higher"
            supported = []
            for group in research:
                for m in group["models"]:
                    if m["q"] is None or m["q"] >= 0.05 or (1 if higher else -1) * m["effect"] <= 0:
                        continue
                    label = group["summary"]["disease" if zh else "label"]
                    supported.append(
                        dict(
                            id=group["id"],
                            label=label + " · " + m["project"].split("/")[-1][:12],
                            text=f"{m['case']} − {m['ref']} · {m['tissue']} · log₂FC {m['effect']:+.3g}, BH q = {m['q']:.3g}",
                            url=m["url"],
                        )
                    )
            # Links in an evidence card must always match its cited URL.
            if supported:
                extra = []
                for i, item in enumerate(supported):
                    item["id"] = "M" + str(i + 1)
                    extra.append(
                        dict(
                            kind="Source model",
                            title=item["label"],
                            url=item["url"],
                            finding=item["text"],
                            id=item["id"],
                        )
                    )
                data["records"] += extra
                data["result"]["ids"] = [x["id"] for x in extra]
                data["result"]["evidence"] = supported
        return data
    dx = a.dx[code]
    group = next((r for r in data["records"] if r["summary"]["dx"] == dx["disease_id"]), None)
    data.pop("strata104", None)
    data["scope"]["diseases"] = [code]
    name = dx["disease" if zh else "label"] + " · " + name
    data["memory"]["topic"] = name
    data["records"] = []
    data["result"].update(ids=[], evidence=[], mode="no_match")
    if not group:
        data["result"]["answer"] = name + tr(
            " · No tested donor comparison for this selection.", " · 该范围没有受检的供者比较。"
        )
        return data
    data["focus106"] = dict(
        code=code,
        level=local["level"],
        cell=local["cell"],
        category=local["category"],
        site=local["site"],
        direction=local["direction"],
        origin=group["url"],
    )
    r = group["summary"]
    n = r["sources"]
    direction = tr("higher", "升高") if local["direction"] == "higher" else tr("lower", "降低")
    up, down = r["positive_q05"], r["negative_q05"]
    line = tr(
        f"{r['positive']} of {n} sources showed higher expression and {r['negative']} lower. At BH q < 0.05, {up} were higher and {down} lower.",
        f"{n} 个来源中，{r['positive']} 个升高、{r['negative']} 个降低。按模型内 BH q < 0.05，{up} 个升高、{down} 个降低。",
    )
    evidence = []
    fmt = lambda x: f"{x:.3g}" if x is not None else "—"
    for i, m in enumerate(group["models"]):
        eid = "M" + str(i + 1)
        title = m["project"] + " · " + m["tissue"]
        ci = (
            f" (95% CI {fmt(m['lo'])}, {fmt(m['hi'])})"
            if m["lo"] is not None and m["hi"] is not None
            else ""
        )
        finding = f"{m['case']} − {m['ref']} · n = {m['n_case']} vs {m['n_ref']} · log₂FC {m['effect']:+.3g}{ci} · P = {fmt(m['p'])}, BH q = {fmt(m['q'])}"
        data["records"].append(
            dict(
                kind="Donor model",
                title=title,
                model=m,
                id=eid,
                gene=m["gene"],
                disease=dx["label"],
                url=m["url"],
                finding=finding,
            )
        )
        evidence.append(dict(id=eid, label=title, text=finding, url=m["url"]))
        if n == 1:
            effect = m["effect"]
            sign = (
                tr("Higher", "升高")
                if effect > 0
                else tr("Lower", "降低")
                if effect < 0
                else tr("No difference", "无差异")
            )
            decision = (
                tr("meets", "达到")
                if m["q"] is not None and m["q"] < 0.05
                else tr("does not meet", "未达到")
            )
            line = tr(
                f"{sign} in the only tested source (log₂FC {effect:+.3g}). This result {decision} the BH q < 0.05 threshold.",
                f"仅 1 个来源有检验，表达{sign}（log₂FC {effect:+.3g}），{decision} BH q < 0.05 阈值。",
            )
    data["result"].update(
        answer=name + " · " + line,
        ids=[x["id"] for x in evidence],
        evidence=evidence,
        mode="records",
    )
    return data


def install(agent):
    if getattr(agent, "_drill106", False):
        return
    run = agent.run

    def wrapped(question, online=False, emit=None, history=(), chart=None):
        if (
            not online
            and history
            and chart is None
            and isinstance(question, str)
            and len(question) < 125
            and free86.supported(question)
        ):
            change = update(agent, question)
            if change:
                initial = scope104.parse(agent, question)
                if (
                    not initial
                    or "error" in initial
                    and DIRECTION.fullmatch(free86.normalize(question).strip(" ?？.。!"))
                ):
                    state = prior(agent, question, history)
                    if state:
                        params, i = state
                        params["sources106"] = False
                        params.update(change)
                        return explain(agent, question, history, params, i)
        return run(question, online, emit, history, chart)

    agent.run = wrapped
    agent._drill106 = True
