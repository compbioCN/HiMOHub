"""Route exact project subtype requests to the stored, possibly pooled models."""

from functools import lru_cache, wraps
from copy import deepcopy
import re


def rx(s):
    return re.compile(s, re.I)


_ACC = rx(r"(?<![a-z0-9])GSE\d+(?![a-z0-9])")
_ZH = rx("[一-鿿]")
_HINT = rx(r"亚群|亚型|\b(?:subtypes?|subpopulations?|Tregs?)\b")
_MARKER = rx(r"(?<![a-z0-9])([a-z][a-z0-9-]{1,20})\+\s*(?:T|B|NK|CD[48])?\s*(?:cells?\b|细胞)")
_PROMPT = rx(
    r"治疗|用药|基线|药物|干预|单抗|替布|\b(?:therapy|treatment|baseline|tofacitinib|adalimumab|placebo|risankizumab)\b"
)
_FOLLOW = rx(
    r"^(?:(?:请|再|仅|那|只|查看|看|换成|改为|改成|换到|在|用|选择|和|与|的|呢|吗|亚群|亚型|编号|细胞|限|\b(?:only|in|for|what|how|about|switch|to|the|subtype|cells?|please|and|show|me)\b)|[\s.·。？！?,，!/:：()（）_-])*$"
)
_ID_HINT = rx(r"(?<![a-z0-9])[a-z][a-z0-9]{0,22}\.\d{1,3}(?![a-z0-9])")


@lru_cache(maxsize=1)
def labels():
    import groups67 as g

    code = {}
    for project in g.INDEX["projects"]:
        for row in project["subtypes"]:
            key = row["key"]
            label = g.name(row["label"])
            if code.setdefault(key.lower(), (key, label)) != (key, label):
                raise ValueError("Ambiguous atlas identifier")
    names = {label.lower(): label for key, label in code.values()}
    # Match the full label as an entity before resolving marker names as genes.
    pattern = rx(
        r"(?<![A-Za-z0-9])(?:"
        + "|".join(re.escape(x) for x in sorted(names, key=len, reverse=True))
        + r")(?![A-Za-z0-9])"
    )
    prefixes = {k.split(".")[0] for k in code}
    return code, names, pattern, prefixes


def extract(text):
    code, names, full, prefixes = labels()
    hits = {names[m[0].lower()] for m in full.finditer(text)}
    clean = full.sub(" ", text)
    ids = set()
    unknown = set()

    def remove(m):
        token = m[0].lower()
        if token in code:
            key, label = code[token]
            ids.add(key)
            hits.add(label)
        elif token.split(".")[0] in prefixes or re.fullmatch("[A-Z]{2,}\\.[0-9]{2}", m[0]):
            unknown.add(token)
        else:
            return m[0]
        return " "

    clean = _ID_HINT.sub(remove, clean)
    if not hits and not unknown:
        return None
    clean = re.sub(
        r"\b(?:subtype|subpopulation|cluster|ID)\b|亚群|亚型|编号", " ", clean, flags=re.I
    )
    return hits, ids, unknown, " ".join(clean.split())


def hint(q, h, why, choices=()):
    from guard89 import guard89

    d = guard89.prompt(q, h, "entity")
    zh = bool(_ZH.search(q))
    messages = {
        "study": (
            "请指定一个治疗研究的 GSE 编号和一个亚群。",
            "Specify one treatment study accession and one subtype.",
        ),
        "subtype": (
            "请指定一个完整的亚群名称或图谱编号。",
            "Specify one full subtype name or atlas code.",
        ),
        "missing": (
            "匹配范围内没有该亚群的治疗前后配对模型。",
            "No paired treatment model matches this subtype and selection.",
        ),
        "scope": (
            "请指定一个亚群、一个研究以及要查看的基因或配对模型。",
            "Specify one subtype and study, then a gene or paired model.",
        ),
    }
    d.update(version="HiMOAgent 232", subtypes232=dict(reason=why))
    if why == "subtype":
        d["memory"]["reset"] = False
    d["result"]["answer"] = messages[why][0 if zh else 1] + (
        " " + " · ".join(choices[:3]) if choices else ""
    )
    return d


def prepare(a, q, h):
    import therapy211 as s, agent70 as c, coverage228 as cov, scoped223 as missing
    from anchor151 import PREFIX

    if not isinstance(q, str) or len(q) > s.LIMIT:
        return
    # Only a treatment question or a short follow-up on that branch is eligible.
    text = PREFIX.sub("", q)
    if not (h or _PROMPT.search(text)):
        return
    branch = []
    for i, part, j in s.trail(q, h):
        branch.append((i, part, j))
        if _ACC.search(part):
            if not _PROMPT.search(part):
                return
            break
        if i < len(h) and h[i].get("reset"):
            return
    else:
        if _PROMPT.search(text) and (extract(text) or _HINT.search(text)):
            return hint(q, h, "study")
        return
    if not any(_ID_HINT.search(v) or "+" in v or _HINT.search(v) for _, v, _ in branch):
        return
    edits = list(h) + [dict(question=q)]
    chosen = None
    scope = None
    direction = None
    target = None
    focus = False
    adjust = False
    notes = []
    # Rebuild filters in order using only the public question text. Strip the
    # selector from syntax analysis so its marker never becomes a queried gene.
    for i, part, j in reversed(branch):
        selector = extract(part)
        if selector:
            hits, ids, bad, clean = selector
            chosen = (hits, ids, bad)
            scope = None
            focus = False
            if _FOLLOW.fullmatch(clean):
                clean = cov.proxy(part)
            elif a.route(clean)["populations"]:
                return hint(q, h, "subtype")
        elif _MARKER.search(part):
            marker = _MARKER.search(part)[1].upper() + "+"
            names = {v for v in a.cat["subtypes"] if v.upper().startswith(marker)}
            chosen = (names, set(), {"partial"})
            scope = None
            focus = False
            clean = _MARKER.sub(" ", part)
            if _FOLLOW.fullmatch(clean):
                clean = cov.proxy(part)
        elif _HINT.search(part) and not c.CELL_TYPES.search(part):
            parsed = a.route(part)
            if parsed.subtypes or re.search(r"亚群|亚型|\b(?:subtype|Tregs?)\b", part, re.I):
                chosen = (set(parsed.subtypes), set(), {"partial"})
                scope = None
                focus = False
            clean = part
            if _FOLLOW.fullmatch(_HINT.sub("", part)):
                clean = cov.proxy(part)
        else:
            clean = part
        if missing._EXTRA.search(clean) or s._DENY.search(clean) or c.EXCLUDE.search(clean):
            if i == len(h) and selector:
                return hint(q, h, "scope")
            return
        kind, named = cov.scoped_tag(clean)
        if named:
            notes.append(named)
        if kind:
            if kind in ("all", "missing", "tested"):
                scope = kind
            elif cov._ALL.search(clean):
                scope = "all"
            if kind == "largest":
                focus = True
            elif kind in ("all", "missing", "tested") or cov._ALL.search(clean):
                focus = False
            if selector and _FOLLOW.fullmatch(selector[-1]):
                kind = "filter"
            clean = cov.proxy(clean)
        else:
            ck = s.classify(clean, c)
            if (
                not selector
                and not _HINT.search(part)
                and not _MARKER.search(part)
                and chosen
                and ck == "filter"
            ):
                pp = a.route(clean)
                if pp["populations"] or pp.subtypes:
                    chosen = None
            if ck not in ("reference", "evidence"):
                scope = None
                focus = False
            kind = ck
        prefix = PREFIX.match(edits[i]["question"])
        edits[i] = dict(edits[i], question=(prefix[0] if prefix else "") + clean)
        if i == branch[-1][0]:
            anchor = clean
        if i == len(h):
            target = (
                "donors"
                if kind == "therapy"
                and s._N.search(clean)
                and re.search(r"多少|人数|几对|几人|how many|number of", clean, re.I)
                else kind
            )
            adjust = selector is not None or _HINT.search(part) or _MARKER.search(part)
    if not chosen:
        return
    hits, ids, bad = chosen
    if not target and not adjust:
        return
    acs = {k.upper() for k in _ACC.findall(anchor)}
    if len(acs) != 1:
        return hint(q, h, "study")
    if len(hits) != 1 or bad:
        return hint(q, h, "subtype", sorted(hits))
    label = next(iter(hits))
    if label not in a.cat["subtypes"]:
        return hint(q, h, "subtype")
    spec = s.resolve(a, cov.proxy(text), edits)
    if not spec:
        if adjust:
            return hint(q, h, "scope")
        return
    p, plan, _, _ = spec
    if (
        len(p["accessions"]) != 1
        or len(p["diseases"]) > 1
        or p["accessions"][0] not in acs
        or plan.unknown
        or plan.pair < 0
        or p.unsupported_disease
    ):
        return hint(q, h, "scope")
    if notes and any([gene] != p["genes"] for gene in notes):
        return hint(q, h, "scope")
    p["zh"] = bool(_ZH.search(text))
    p["populations"] = [a.cat["subtypes"][label]]
    p.fine = True
    p.subtypes = (label,)
    known = [m for m in c.catalog() if c.relevant(a, p, plan, m)]
    if not known:
        return hint(q, h, "missing", [p["accessions"][0], label])
    import groups67 as g

    codes = {m["cluster"] for m in known}
    if len(codes) != 1 or len({m["id"] for m in known}) != 1:
        return hint(q, h, "subtype")
    groups = [r for r in g.rows(known[0]["id"], "subtype") if r["label"] == label]
    if len(groups) != 1:
        return hint(q, h, "subtype")
    members = sorted(groups[0]["keys"])
    if not ids.issubset(members) or "_".join(members) not in codes:
        return hint(q, h, "missing", [p["accessions"][0], label])
    if not all(
        m["paired"]
        and m["n_case"] == m["n_ref"] == m["n_donors"] > 0
        and m["label"] == label
        and m["level"] == "subtype"
        and c.therapy(m)
        for m in known
    ):
        return hint(q, h, "missing")
    if not p["genes"] and target in ("filter", "therapy"):
        import leaders215

        base = leaders215.resolve(a, anchor)
        if base:
            direction = base[2]
    return p, plan, branch[0][2], target, direction, scope, focus, known, members


def answer(a, b, q, h, spec):
    import agent70 as c, therapy211, scoped223, coverage228, leaders215

    p, plan, origin, mode, direction, scope, focus, known, members = spec
    zh = p["zh"]

    def t(cn, en):
        return cn if zh else en

    name = p.subtypes[0]
    key = "_".join(members)
    gene = next(iter(p["genes"]), "")
    models = {m["key"]: m for m in known}
    pop = deepcopy(p)
    pop["genes"] = []
    records = list(c.contrasts(a, pop, plan))
    if {r["stats"]["key"] for r in records} != set(models):
        return hint(q, h, "missing")
    for r in records:
        r["stats"]["tested_genes"] = models[r["stats"]["key"]]["genes"]
    tests = (
        {r["key"]: r for r in c.clinical70.query(gene=gene)["rows"] if r["key"] in models}
        if gene
        else {}
    )
    k, n = len(tests), len(records)
    if direction:
        d = leaders215.result(a, b, q, h, p, plan, direction)
        if origin >= 0 and not _ACC.search(q):
            d["memory"].update(reset=False, from_turn=origin + 1, source_turns=[origin + 1])
    elif gene and mode in ("donors", "tables", "largest", "missing", "tested", "all"):
        if not k and not scope:
            d = scoped223.answer(q, h, p, plan, mode, origin, records, focus)
        else:
            d = coverage228.answer(q, h, (p, plan, origin, records, tests), scope or "all", focus)
    else:
        current = (
            mode if mode in ("reference", "evidence", "donors") else "filter" if gene else "donors"
        )
        d = therapy211.answer(a, q, h, p, plan, current, origin)
        if gene and not k:
            d["result"].update(
                answer=p["accessions"][0]
                + " · "
                + name
                + " · "
                + coverage228.summary(gene, n, k, zh),
                follow=scoped223.prompt(zh),
            )
        elif gene and k < n:
            d["result"]["answer"] += " " + coverage228.summary(gene, n, k, zh)
            if k > 1:
                d["result"]["answer"] += t(
                    " 同一供者可参与多项比较，人数不可相加。",
                    " Donors can recur across models, so counts cannot be added.",
                )
            d["result"]["follow"] = coverage228.prompt(zh)
        elif not gene:
            for r in d["records"]:
                r["url"] += "&reverse71=0"
            d["result"]["evidence"] = [c.detail(r) for r in d["records"]]
        if mode in ("reference", "donors") and name not in d["result"]["answer"]:
            d["result"]["answer"] = name + " · " + d["result"]["answer"]
    for r in d["records"]:
        s = r["stats"]
        if s["key"] not in models or s["label"] != name or s["level"] != "subtype":
            return hint(q, h, "missing")
        s["cluster"] = key
    d["subtypes232"] = dict(label=name, cluster=key, members=members, models=n)
    if len(members) > 1:
        d["result"]["answer"] = (
            t("合并模型", "Pooled model")
            + " "
            + " + ".join(members)
            + " · "
            + d["result"]["answer"]
        )
    d["memory"]["topic"] = name + " · " + p["accessions"][0] + (" · " + gene if gene else "")
    return d


def install(a, b):
    if getattr(a, "_subtypes232", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            h = history or ()
            spec = prepare(a, question, h)
            if isinstance(spec, dict):
                return spec
            if spec:
                return answer(a, b, question, h, spec)
        return old(question, online, emit, history, chart)

    a.run = run
    a._subtypes232 = True
