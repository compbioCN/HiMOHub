"""Test coverage for a single gene in paired treatment models, by site."""

from copy import deepcopy
from functools import wraps
import re


def rx(s):
    return re.compile(s, re.I)


_CN = rx(
    r"请问|请|帮我|给我|显示|列出|展开|查看|看看|看|告诉我|多少|几个|几|哪些|哪|这些|分别|所有|全部|每个|情况|其中|这个|那个|当前|上述|都|模型|部位|位置|组织|比较|基因|表达|检验|测过|检测|纳入|受检|测|过|做|在|未|没|不|缺失|缺少|也|被|覆盖率|覆盖|各|有|对|位|名|个|人|配对|供者|患者|人数|以及|和|该|它|为|是|的|呢|吗|了|原表|[，。？！,?.!\s]"
)
_EN = set(
    "what which where how many did do have had were was are is of a in at to the gene this it these those models model sites site tissues tissue locations location comparison comparisons contrasts contrast each per paired donors donor patients patient pairs pair include included contain contained number numbers counts count for their and tested testing tests test report reported missing lacked not no without left out please me can you could show list see view open original tables table coverage by across all also".split()
)
_NEG = rx(r"未|没|缺少|缺失|\b(?:not|no|missing|without|lacked|left out)\b")
_TEST = rx(r"测|检验|受检|纳入.*基因|基因.*纳入|覆盖|\b(?:test(?:s|ed|ing)?|coverage)\b")
_GROUP = rx(
    r"模型|部位|组织|比较|覆盖|\b(?:models?|sites?|locations?|tissues?|contrasts?|comparisons?|where|coverage)\b"
)
_ALL = rx(r"全部|所有|覆盖|\b(?:all|coverage)\b")
_GSE = rx(r"GSE\d+")


def tag(text):
    import scoped223

    if not isinstance(text, str) or len(text) > 130:
        return ""
    plain = (
        text.lower()
        .replace("’", "'")
        .replace("didn't", "did not")
        .replace("wasn't", "was not")
        .replace("weren't", "were not")
    )
    if _TEST.search(plain) and _GROUP.search(plain):
        if scoped223._ZH.search(plain):
            if _CN.sub("", plain):
                return ""
        elif set(re.sub(r"[?.,!]+", " ", plain.lower()).split()) - _EN:
            return ""
        return "missing" if _NEG.search(plain) else "all" if _ALL.search(plain) else "tested"
    return scoped223.intent(text) or ""


def proxy(q):
    from anchor151 import PREFIX

    m = PREFIX.match(q)
    return (m[0] if m else "") + (
        "有多少位配对供者？" if re.search("[一-鿿]", q) else "How many paired donors?"
    )


def scoped_tag(text):
    """A repeated gene is safe only if it matches the established gene exactly."""
    kind = tag(text)
    if kind:
        return kind, ""
    if len(text) <= 130 and _TEST.search(text) and _GROUP.search(text):
        names = re.findall(r"(?<![a-zA-Z0-9_.-])[A-Z][A-Z0-9_-]{2,49}(?![a-zA-Z0-9_-])", text)
        if len(names) == 1 and not _GSE.search(names[0]):
            kind = tag(
                text.replace(names[0], "该基因" if re.search("[一-鿿]", text) else "this gene")
            )
            if kind in ("tested", "missing", "all"):
                return kind, names[0]
    return "", ""


def trail(a, q, h):
    """Only normalize recognized informational follow-ups on the active branch."""
    import therapy211, scoped223

    prior = list(h)
    named = {}
    previous = ""
    custom = False
    retain = True
    maximum = False
    for i, text, parent in therapy211.trail(q, h):
        if scoped223._EXTRA.search(text):
            return
        if i == len(h):
            continue
        if _GSE.search(text):
            for j, gene in named.items():
                check = therapy211.resolve(a, proxy(h[j]["question"]), prior[:j])
                if not check or check[0]["genes"] != [gene]:
                    return
            return prior, previous, custom, maximum
        t, gene = scoped_tag(text)
        if gene:
            named[i] = gene
        if not t:
            retain = False
            continue
        if t in ("missing", "tested", "all"):
            custom = True
            if retain and not previous:
                previous = t
            retain = False
        if retain and t == "largest":
            maximum = True
        if retain and _ALL.search(text):
            retain = False
        prior[i] = dict(h[i], question=proxy(h[i]["question"]))


def models(a, q, h):
    import therapy211, agent70 as c

    spec = therapy211.resolve(a, proxy(q), h)
    if not spec:
        return
    p, plan, _, parent = spec
    if (
        len(p["genes"]) != 1
        or len(p["accessions"]) != 1
        or len(p["populations"]) > 1
        or len(p["diseases"]) > 1
        or plan.unknown
        or p.subtypes
        or plan.classes
        or plan.pair < 0
        or getattr(p, "unsupported_disease", False)
    ):
        return
    gene = p["genes"][0]
    pop = deepcopy(p)
    pop["genes"] = []
    rs = list(c.contrasts(a, pop, plan))
    if not rs or len({r["stats"]["label"] for r in rs}) != 1:
        return
    meta = [r["stats"] for r in rs]
    keys = {v["key"] for v in meta}
    if len(keys) != len(rs) or not all(
        v["paired"]
        and c.therapy(v)
        and v["n_case"] == v["n_ref"] == v["n_donors"] > 0
        and v["level"] == ("class" if p["populations"] else "all")
        for v in meta
    ):
        return
    tests = {r["key"]: r for r in c.clinical70.query(gene=gene)["rows"] if r["key"] in keys}
    for r in meta:
        hit = tests.get(r["key"])
        if hit and (
            hit["gene"] != gene
            or any(
                hit[k] != r[k]
                for k in ("project", "cid", "label", "n_donors", "case", "ref", "tissue")
            )
        ):
            return
    return p, plan, parent, rs, tests


def summary(gene, n, k, zh):
    if n == 1:
        if k:
            return f"该模型已检验 {gene}。" if zh else f"The model tested {gene}."
        return f"该模型未检验 {gene}。" if zh else f"The model did not test {gene}."
    if k == n:
        return f"{n} 个模型均检验了 {gene}。" if zh else f"All {n} models tested {gene}."
    if k == 0:
        return f"{n} 个模型均未检验 {gene}。" if zh else f"None of the {n} models tested {gene}."
    return (
        f"{n} 个模型中有 {k} 个检验了 {gene}，另 {n - k} 个未检验。"
        if zh
        else f"{gene} was tested in {k} of {n} models."
    )


def prompt(zh):
    return (
        "哪些模型未检验，各有几名配对供者？"
        if zh
        else "Which models did not test this gene, and how many donors were paired in each?"
    )


def annotate(a, q, h, d):
    """Leave every reported statistic, source and export in its original record."""
    if not d or d.get("version") not in ("HiMOAgent 70", "HiMOAgent 211") or not d.get("records"):
        return d
    rs = d["records"]
    if not all(
        r["kind"] == "Clinical contrast"
        and r.get("stats", {}).get("gene")
        and r["stats"].get("drug")
        for r in rs
    ):
        return d
    history = [*h, dict(question=q)]
    query = proxy(q)
    tr = trail(a, query, history)
    spec = tr and models(a, query, tr[0])
    if not spec:
        return d
    p, _, _, rows, tests = spec
    gene = p["genes"][0]
    k, n = len(tests), len(rows)
    if (
        not 0 < k < n
        or k != len(rs)
        or {(r["stats"]["key"], r["stats"]["gene"]) for r in rs} != {(key, gene) for key in tests}
    ):
        return d
    zh = d["scope"]["zh"]
    d["coverage228"] = dict(gene=gene, models=n, tested=k, untested=n - k)
    d["result"]["answer"] += " " + summary(gene, n, k, zh)
    if k > 1 and not re.search("不能相加|不可相加|cannot be added|not sum", d["result"]["answer"]):
        d["result"]["answer"] += (
            " 同一供者可参与多项比较，人数不可相加。"
            if zh
            else " Donors can recur across models, so counts cannot be added."
        )
    d["result"]["follow"] = prompt(zh)
    return d


def answer(q, h, spec, choice, maximum):
    from guard89 import guard89
    import agent70 as c

    p, plan, origin, rs, tests = spec
    gene = p["genes"][0]
    accession = p["accessions"][0]
    zh = p["zh"]

    def t(cn, en):
        return cn if zh else en

    n, k = len(rs), len(tests)
    rows = [
        r for r in rs if choice == "all" or (r["stats"]["key"] in tests) == (choice == "tested")
    ]
    if maximum and rows:
        hi = max(r["stats"]["n_donors"] for r in rows)
        rows = [r for r in rows if r["stats"]["n_donors"] == hi]
    rows.sort(key=lambda r: r["stats"]["key"] not in tests)
    same = len({(v["stats"]["drug"], tuple(c.visits(v["stats"]["case"]))) for v in rs}) == 1
    sections = {True: [], False: []}
    for i, r in enumerate(rows, 1):
        s = r["stats"]
        v = tests.get(s["key"])
        status = t("已检验", "Tested") if v else t("未检验", "Not tested")
        s.update(accession=accession, requested_gene=gene, gene_tested=bool(v))
        if v:
            s.update(
                gene=gene,
                unit="log2FC",
                **{key: v[key] for key in ("p", "q", "effect", "lo", "hi")},
            )
        r.update(
            id="T" + str(i),
            url=r["url"] + "&reverse71=0" + ("&gene=" + gene if v else ""),
            finding=gene
            + " · "
            + status
            + " · "
            + c.count(p, s)
            + " · "
            + s["case"]
            + " vs "
            + s["ref"],
        )
        site = (
            c.label(p, s).split(" · ")[0]
            if same
            else c.label(p, s).rsplit(" · ", 1)[0]
            if s["level"] == "class"
            else c.label(p, s)
        )
        sections[bool(v)].append(site + " " + str(s["n_donors"]) + t(" 人", ""))
    title = (
        accession
        + " · "
        + (
            c.loc(p, rs[0]["stats"]["label"])
            if p["populations"]
            else t("全部细胞", "All named profiles")
        )
    )
    if same:
        title += " · " + c.label(p, rs[0]["stats"]).split(" · ")[1]
    parts = [title + " · " + summary(gene, n, k, zh)]
    for ok, details in sections.items():
        if details:
            group = t("已检验", "Tested") if ok else t("未检验", "Not tested")
            measure = (
                t("配对供者最多", "most paired donors")
                if maximum
                else t("配对供者", "paired donors")
            )
            parts.append(
                group + " · " + measure + " · " + t("，", ", ").join(details) + t("。", ".")
            )
    if len(rows) > 1:
        parts.append(
            t(
                "同一供者可能重复纳入，人数不可相加。",
                "Donors can recur across models, so counts cannot be added.",
            )
        )
    d = guard89.prompt(q, h, "entity")
    d.update(
        version="HiMOAgent 228",
        records=rows,
        scope=dict(p),
        trace=[dict(role="Clinical contrasts", status="ok")],
        coverage228=dict(
            gene=gene, models=n, tested=k, untested=n - k, selection=choice, largest_only=maximum
        ),
        clinical158=dict(
            intent="paired_baseline",
            accession=accession,
            available=[r["stats"]["cid"] for r in rows],
            direct_response_model=None,
        ),
    )
    d["memory"].update(
        intent="donor",
        topic=title + " · " + gene,
        from_turn=origin + 1,
        source_turns=[origin + 1],
        reset=False,
        inherited=[
            x
            for x in [accession, gene, *p["populations"], *p["diseases"]]
            if x.lower() not in q.lower()
        ],
    )
    follow = (
        t("查看所有原表", "Show all original tables") if choice != "all" and k and k < n else ""
    )
    d["result"] = dict(
        mode="records",
        answer=" ".join(parts),
        ids=[r["id"] for r in rows],
        evidence=[c.detail(r) for r in rows],
        next="",
        follow=follow,
    )
    return d


def install(a):
    import therapy211
    from anchor151 import PREFIX

    if getattr(a, "_coverage228", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            online
            or chart is not None
            or not isinstance(question, str)
            or len(question) > therapy211.LIMIT
        ):
            return old(question, online, emit, history, chart)
        h = history or ()
        text = PREFIX.sub("", question)
        kind, named = scoped_tag(text)
        if (
            h
            and not _GSE.search(text)
            and (
                kind
                or therapy211._MORE.search(text)
                or therapy211._REF.search(text)
                or therapy211._EV.search(text)
            )
        ):
            tr = trail(a, question, h)
            if tr:
                prior, previous, custom, maximum = tr
                if kind:
                    spec = models(a, question, prior)
                    explicit = kind in ("missing", "tested", "all")
                    if (
                        spec
                        and (not named or spec[0]["genes"] == [named])
                        and (explicit or custom or 0 < len(spec[-1]) < len(spec[-2]))
                    ):
                        choice = (
                            kind if explicit else "all" if _ALL.search(text) else previous or "all"
                        )
                        largest = kind == "largest" or (
                            maximum and not explicit and not _ALL.search(text)
                        )
                        return answer(question, h, spec, choice, largest)
                elif custom and therapy211.resolve(a, question, prior):
                    h = prior
        d = old(question, online, emit, h, chart)
        return annotate(a, question, h, d)

    a.run = run
    a._coverage228 = True
