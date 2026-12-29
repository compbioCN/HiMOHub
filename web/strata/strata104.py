"""Explain one-gene disease direction requests with scoped, inspectable donor evidence."""

import re
import free86
from rank104 import rows, scope104
from guard89 import guard89


def rx(value):
    return re.compile(value, re.I)


DIRECTION = rx(
    r"^(?:and |what about |how about |then |show |only |那|只看|看)?(higher|lower|upregulated|downregulated|升高|上调|增加|下调|降低|下降)(?: expression| diseases|的)?(?:呢|的疾病|在哪些疾病中)?$"
)
CHANGE = rx(
    r"^(?:what about |how about |only |restrict to |and |just |那|只看|换成|限于|仅限|仅看)(.{1,80}?)(?:呢)?$"
)
REF = rx(
    r"^(?:only )?(?:(?:compared with|vs\.?|versus|with) )?(healthy controls?|healthy donors?|study controls?|健康对照(?:组)?|研究对照(?:组)?)$"
)


def switch(a, question):
    t = free86.normalize(question).strip(" ?？。!.")
    d = DIRECTION.fullmatch(t)
    if d:
        return dict(direction="higher" if scope104.UP.search(d[1]) else "lower")
    change = CHANGE.fullmatch(t)
    part = change[1].strip() if change else t
    fresh = REF.fullmatch(part)
    if fresh:
        return dict(
            category="healthy" if fresh[1].lower().startswith(("healthy", "健康")) else "control"
        )
    if not change:
        return
    site = re.sub("^(in |for |在)", "", part, flags=re.I).strip()
    # Parse the candidate fragment against the same controlled vocabulary.
    residue, sites = scope104._find(site, scope104.SITES)
    if len(sites) == 1 and not residue.strip():
        return dict(site=sites[0])
    residue, labels = scope104._find(site, scope104.CLASSES)
    if len(labels) == 1 and not residue.strip():
        return dict(cell=labels[0], level="class")
    if rx("all tissues|all sites|所有组织|全部组织").fullmatch(site):
        return dict(site="")
    if rx("all cells|all cell types|所有细胞|全部细胞").fullmatch(site):
        return dict(cell="", level="all")
    if re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{1,39}", site):
        p = a.route(site)
        if p["genes"] == [site.upper()] and not (p["diseases"] or p["populations"] or p.tissues):
            return dict(gene=site.upper())
    return {
        "error": (
            "请核对组织或细胞类型，再选择单个范围。"
            if re.search("[一-鿿]", question)
            else "Choose one tissue or cell type in the atlas."
        )
    }


def request(a, q, h):
    params = scope104.parse(a, q)
    if params:
        return params, None
    if not h or len(q) > 110:
        return None, None
    change = switch(a, q)
    if not change:
        return None, None
    stack = [change]
    for i in range(len(h) - 1, max(-1, len(h) - 13), -1):
        turn = h[i]
        text = turn.get("question", "")
        if not isinstance(text, str) or not text or len(text) > 340:
            break
        seed = scope104.parse(a, text)
        if seed:
            if "error" in seed:
                break
            for update in reversed(stack):
                seed.update(update)
            return seed, i + 1
        if turn.get("reset"):
            break
        other = switch(a, text)
        if not other:
            break
        stack.append(other)
    return None, None


def answer(a, q, h, params, prior):
    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 104"
    if "error" in params:
        d["result"]["answer"] = params["error"]
        return d
    zh = d["scope"]["zh"]
    tr = lambda en, cn: cn if zh else en
    gene = params["gene"]
    up = params["direction"] == "higher"
    ref = (
        tr("healthy controls", "健康对照")
        if params["category"] == "healthy"
        else tr("study controls", "研究对照")
    )
    title = " · ".join(
        x for x in (gene, params.get("site", "").replace("_", " "), params["cell"], ref) if x
    )
    d["scope"].update(
        genes=[gene], populations=[params["cell"]] if params["cell"] else [], diseases=[]
    )
    d["memory"].update(
        topic=title,
        intent="disease_evidence",
        from_turn=prior,
        source_turns=[prior] if prior else [],
        reset=prior is None,
    )
    try:
        report = rows(**params)
    except ValueError as e:
        if "Select one exact population" not in str(e) and "Select exact clinical70" not in str(e):
            raise
        d["result"]["answer"] = title + tr(
            " · No donor model for this selection.", " · 未找到该范围的供者模型。"
        )
        return d
    if not report["rows"]:
        d["result"]["answer"] = title + tr(
            " · No disease with a tested donor comparison.", " · 没有可用于该比较的疾病供者检验。"
        )
        return d
    n = report["tested_diseases"]
    key = "disease" if zh else "label"
    picked = [r for r in report["rows"] if r["requested_q05"]]
    mixed = [r[key] for r in picked if r["mixed_q05"]]
    join = "、" if zh else ", "
    k = len(picked)
    direction = tr("higher", "升高") if up else tr("lower", "降低")
    names = join.join(r[key] for r in picked[:7]) + ("…" if k > 7 else "")
    namepart = tr(" (" + names + ")", "（" + names + "）") if k else ""
    lead = tr(
        f"In {k} of {n} tested diseases{namepart}, at least one source showed {direction} expression (model BH q < 0.05).",
        f"在受检的 {n} 种疾病中，{k} 种{namepart}至少有一个来源显示表达{direction}（模型内 BH q < 0.05）。",
    )
    if k == 1 and n == 1:
        disease = picked[0][key]
        lead = tr(
            f"Only {disease} was tested. At least one source showed {direction} expression (model BH q < 0.05).",
            f"仅{disease}有检验结果，至少一个来源显示表达{direction}（模型内 BH q < 0.05）。",
        )
    if k == 0:
        if n == 1:
            disease = report["rows"][0][key]
            lead = tr(
                f"Only {disease} was tested. No source showed {direction} expression at model BH q < 0.05.",
                f"仅{disease}有检验结果，未发现表达{direction}且模型内 BH q < 0.05 的来源。",
            )
        else:
            lead = tr(
                f"None of the {n} tested diseases had a source with {direction} expression at model BH q < 0.05.",
                f"受检的 {n} 种疾病中，未发现表达{direction}且模型内 BH q < 0.05 的来源。",
            )
    if mixed:
        lead += tr(
            " Sources in both directions passed this threshold in " + join.join(mixed) + ".",
            join.join(mixed) + "中，升高和降低均有来源达到该阈值。",
        )
    records = []
    citations = []
    for r in report["rows"]:
        title_dx = r[key]
        model_list = r.pop("representatives")
        url = next(iter(r.pop("links").values()))
        count = r["sources"]
        pos = r["positive_q05"]
        neg = r["negative_q05"]
        text = tr(
            f"{count} source"
            + ("s" if count != 1 else "")
            + f" · BH q < 0.05 in {pos} higher and {neg} lower models",
            f"{count} 个来源 · BH q < 0.05 的模型中，{pos} 个升高、{neg} 个降低",
        )
        eid = "D" + str(len(records) + 1)
        record = dict(
            kind="Disease evidence",
            title=title_dx + " · " + gene,
            id=eid,
            url=url,
            finding=text,
            summary=r,
            models=model_list,
        )
        records.append(record)
        if r["requested_q05"]:
            citations.append(eid)
    d["records"] = records
    d["strata104"] = {k: v for k, v in report.items() if k != "rows"}
    d["result"].update(
        mode="records", answer=title + " · " + lead, ids=citations, evidence=[], next=""
    )
    return d


def install(agent):
    if getattr(agent, "_strata104", False):
        return
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            not online
            and chart is None
            and isinstance(question, str)
            and len(question) < 360
            and free86.supported(question)
        ):
            params, i = request(agent, question, history)
            if params:
                return answer(agent, question, history, params, i)
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._strata104 = True
