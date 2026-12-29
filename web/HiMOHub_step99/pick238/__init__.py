"""Browse only real, paired treatment subtype models in a single study."""

from pathlib import Path
from collections import defaultdict
from functools import wraps
from copy import deepcopy
import re, subprocess

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "HiMOHub_step219/public/agent65.js"


def rx(s):
    return re.compile(s, re.I)


_TYPE = rx(r"亚群|亚型|\b(?:subtypes?|subpopulations?|subsets?)\b")
_LIST = rx(
    r"哪些|哪个|什么|几种|几个|多少|哪几|可用|列出|列举|可选|选择|清单|列表|能看|可查|查看|\b(?:which|what|list|show|available|select|choose|how many|options?|supported|see|browse)\b"
)
_TREAT = rx(
    r"治疗|用药|干预|单抗|替布|替尼|\b(?:treatment|therapy|tofacitinib|risankizumab|adalimumab)\b"
)
_SKIP = rx(
    r"表达|升高|下降|降低|差异|改变|变化|炎症程序|检出|最高|最低|显著|相关|测过|检验|原表|没|未|无|不|排除|除外|新冠|原始|\b(?:express\w*|lower|higher|degs?|up|down|significan\w*|detect\w*|decrease\w*|increase\w*|chang\w*|correlat\w*|test\w*|most|least|without|not|exclud\w*|missing|tables?|original|enrich\w*|negativ\w*|positive\w*)\b"
)
# Remove only request vocabulary. Never discard a clinical restriction or a
# marker string just because it looks like a population.
_REMOVE = rx(
    r"亚群|亚型|细分|可供|哪个|请问|请|帮我|给我|告诉我|可选|可用|可以|选择|能看|可查|查看|列出|列举|有哪些|哪些|多少|哪几个|哪几种|几个|几种|什么|所有|全部|当前|这里|这个|这项|本次|本|该|项目|研究|比较|模型|配对|前后|治疗后?|用药后?|干预后?|清单|列表|同一供者|供者|还有|以及|和|的|有|里|中(?!性)|在|是|呢|吗|能|呀|都|看|可|\b(?:what|which|i|pick|show|how|many|list|available|availability|choose|select|view|see|look|can|could|give|you|me|models?|studies|study|comparisons?|contrasts?|subtypes?|subsets?|subpopulations?|treatment|therapy|pre|post|after|before|baseline|only|please|paired|pairs?|donors?|projects?|supported|options?|browse|current|present|data|matched|do|does|we|is|are|be|were|was|with|there|have|had|has|this|that|these|those|all|for|of|from|the|in|on|at|and|to|this|a|an|include|included|within)\b|[？?，,。！!、：:()（）]"
)
_CLASS = rx(
    r"(?<![a-z])(?:(?:[tb]|nk|CD[48]\s*t|plasma|mast|epithelial|endothelial|mural|natural killer|dendritic)\s*[- ]?\s*cells?|melanocytes?|neutrophils?|monocytes?|macrophages?|plasmablasts?|fibroblasts?)(?![a-z])|(?:[TB]|NK|CD[48]\s*T|浆|成纤维|上皮|内皮|树突状|单核|巨噬|自然杀伤|黑色素|肥大|中性粒|壁)\s*细胞"
)
_SHORT = rx(
    r"^(?:请|只看|仅看|查看|看看|看|那|呢|换成|换到|改为|改成|这个|的|\b(?:in|only|what|how|about|just|the|please|show|me|switch|to|now|for)\b|[?？。.\s!,，])*$"
)
_GENERIC = rx(r"^(?:细胞|群|细分|小|分|cell|cells|[\s.-])*$")
_ZH = rx("[一-鿿]")
_REF = rx(r"\bGSE\d+\b|(?<![a-z0-9])GSE\d+(?![a-z0-9])")


def _safe(s):
    import therapy211 as t, scoped223, agent70 as c

    return not any(
        r.search(s) for r in (t._DENY, scoped223._EXTRA, c.EXCLUDE, c.UNPAIR, c.CONTROL, c.LESION)
    )


def _menu(s):
    import subtypes232 as sub

    return (
        _TYPE.search(s)
        and _LIST.search(s)
        and not _SKIP.search(s)
        and _safe(s)
        and not sub._ID_HINT.search(s)
        and not sub._MARKER.search(s)
        and not sub.extract(s)
    )


def _class_only(text):
    return _CLASS.search(text) and _SHORT.fullmatch(_CLASS.sub("", text).replace("/", " "))


def _known(a, p, c, tail):
    """Reject extra qualifications even if a broad cell name is recognized."""
    remaining = _REF.sub(" ", tail)
    tokens = list(p["genes"]) + list(p["populations"]) + list(p.tissues)
    for dx in p["diseases"]:
        tokens.extend((dx, a.dx[dx]["label"], a.dx[dx]["disease"]))
    for pattern in (*c.DRUGS.values(), *c.SITES.values()):
        remaining = re.sub(pattern, " ", remaining, flags=re.I)
    remaining = c.TIME.sub(" ", re.sub(r"第(?=\s*\d+\s*[天日周月])", "", remaining))
    for token in sorted(tokens, key=len, reverse=True):
        if not token:
            continue
        remaining = re.sub(
            r"(?<![a-z0-9])" + re.escape(token) + r"(?![a-z0-9])", " ", remaining, flags=re.I
        )
    if p["populations"]:
        remaining = _CLASS.sub(" ", remaining)
    if p.tissues:
        remaining = re.sub("降结肠|升结肠|结肠|皮肤|滑液|直肠|回肠", " ", remaining)
    return not remaining.strip(" .-/")


def _shorten(a, text):
    """Make a standard S211 question. Compare interpreted constraints before accepting."""
    import agent70 as c

    p = a.route(text)
    if (
        len(p["genes"]) > 1
        or len(p["diseases"]) > 1
        or len(p["populations"]) > 1
        or p.subtypes
        or p.unsupported_disease
        or p["marker"]
        or c.parse(text).unknown
    ):
        return
    # A list of model options doesn't specify one gene being tested.
    tail = " ".join(_REMOVE.sub(" ", text).split()).strip(" .-")
    if _GENERIC.fullmatch(tail):
        tail = ""
    if not p["populations"]:
        tail = re.sub(r"\bcells?\b|细胞|细分", " ", tail, flags=re.I)
    if not _known(a, p, c, tail):
        return
    if p["accessions"]:
        # 'genes' tells the existing treatment resolver to accept a population
        # even before a gene has been selected. This isn't a DEG ranking prompt.
        clean = tail + " after treatment" + ("" if p["genes"] else " genes")
    elif any((p["populations"], p["diseases"], p["genes"], p.tissues, c.parse(text).sites)):
        clean = "Only " + tail
    elif c.parse(text).drugs or c.parse(text).times:
        clean = tail + " after treatment"
    elif tail.strip():
        return
    else:
        clean = "How many paired donors?"
    other = a.route(clean)
    if (
        any(p[k] != other[k] for k in ("accessions", "diseases", "populations", "genes"))
        or p.tissues != other.tissues
    ):
        return
    if any(
        getattr(c.parse(text), k) != getattr(c.parse(clean), k) for k in ("times", "drugs", "sites")
    ):
        return
    return clean


def _parse(a, q, h):
    import therapy211 as th, subtypes232 as sub, coverage228 as cov
    from anchor151 import PREFIX

    if not isinstance(q, str) or not 0 < len(q) <= th.LIMIT:
        return
    path = []
    for i, text, parent in th.trail(q, h):
        path.append((i, text, parent))
        if _REF.search(text):
            if not _TREAT.search(text):
                return
            break
        if i < len(h) and h[i].get("reset"):
            return
    else:
        return
    if not any(_TYPE.search(s) and _LIST.search(s) for _, s, _ in path):
        return
    original = list(h) + [dict(question=q)]
    first = len(path) - 1
    has_menu = False
    just_list = False
    current = False
    for idx in range(first, -1, -1):
        i, text, _ = path[idx]
        clean = text
        menu = _menu(text)
        if menu:
            clean = _shorten(a, text)
            if not clean:
                return
            has_menu = True
            just_list = True
        elif just_list and _class_only(text):
            p = a.route(text)
            if len(p["populations"]) != 1 or p.subtypes:
                return
            clean = "Only " + p["populations"][0]
        else:
            just_list = False
            if idx == first and _safe(text) and not sub.extract(text):
                # S211 allows 'genes' in a gene-free treatment anchor when a
                # subsequent filter narrows to a cell class.
                point = a.route(text)
                if not point["genes"] and not re.search(r"基因|genes?", text, re.I):
                    clean += " genes"
        if idx == 0:
            current = just_list
        if clean != text:
            m = PREFIX.match(original[i]["question"])
            original[i] = dict(original[i], question=(m[0] if m else "") + clean)
    if not has_menu:
        return
    if current:
        if any(not _safe(text) for _, text, _ in path):
            return
        for i, text, _ in path[1:]:
            if cov.tag(text):
                original[i] = dict(original[i], question=cov.proxy(original[i]["question"]))
        spec = th.resolve(a, "How many paired donors?", original)
        if not spec:
            return
        p, plan, _, _ = spec
        if (
            len(p["accessions"]) != 1
            or len(p["diseases"]) > 1
            or len(p["populations"]) > 1
            or p.unsupported_disease
            or plan.pair < 0
            or plan.unknown
        ):
            return
        if not any(x.get("assay") == "sc/snRNA" for x in a.index.get(p["accessions"][0], ())):
            return
        p["zh"] = bool(_ZH.search(path[0][1]))
        return "list", p, plan, path[0][2]
    # Forward only an explicit subtype choice and its own follow-ups. Leave
    # free text, different topics and direct project questions untouched.
    if not any(sub.extract(text) for _, text, _ in path):
        return
    spec = sub.prepare(a, q, original[:-1])
    if spec:
        return "choice", spec


def _items(a, p, plan):
    import agent70 as c, groups67 as g

    query = deepcopy(p)
    query.fine = True
    query.subtypes = tuple(
        k for k, v in a.cat["subtypes"].items() if not p["populations"] or v in p["populations"]
    )
    query["genes"] = []
    rows = [m for m in c.catalog() if m["level"] == "subtype" and c.relevant(a, query, plan, m)]
    if not rows:
        return []
    if len({r["id"] for r in rows}) != 1:
        raise ValueError("Ambiguous project")
    grouped = defaultdict(list)
    public = {r["label"]: sorted(r["keys"]) for r in g.rows(rows[0]["id"], "subtype")}
    for m in rows:
        if (
            not (m["paired"] and c.therapy(m) and m["n_case"] == m["n_ref"] == m["n_donors"] > 0)
            or "_".join(public.get(m["label"], ())) != m["cluster"]
        ):
            raise ValueError("Unverified paired model")
        grouped[m["label"]].append(m)
    tested = (
        {r["key"] for r in c.clinical70.query(gene=p["genes"][0])["rows"]} if p["genes"] else set()
    )
    items = [
        dict(
            label=k,
            population=a.cat["subtypes"][k],
            members=public[k],
            models=len(v),
            tested=sum(r["key"] in tested for r in v) if p["genes"] else None,
        )
        for k, v in grouped.items()
    ]
    return sorted(items, key=lambda x: (-x["models"], x["members"][0]))


def _answer(a, q, h, p, plan, parent):
    from guard89 import guard89

    zh = p["zh"]

    def t(cn, en):
        return cn if zh else en

    d = guard89.prompt(q, h, "entity")
    acc = p["accessions"][0]
    opts = _items(a, p, plan)
    n = len(opts)
    count = sum(row["models"] for row in opts)
    gene = next(iter(p["genes"]), "")
    groups = defaultdict(list)
    for row in opts:
        groups[row["population"]].append(row)
    broad = n > 8 and len(groups) > 1
    visits = [
        ("第" + str(v) + {"day": "天", "week": "周", "month": "个月"}[k])
        if zh
        else k.title() + " " + str(v)
        for k, v in plan.times
    ]
    title = " · ".join(
        [acc, *p["diseases"], *(plan.sites or p.tissues), *plan.drugs, *visits, *p["populations"]]
    )
    picks = []
    if not n:
        intro = t(
            "当前范围内没有亚群级治疗前后配对模型。",
            "No paired treatment model is available at subtype level for this selection.",
        )
    else:
        intro = t(
            f"{n} 个亚群，{count} 个治疗前后配对模型。",
            f"{n} subtype"
            + ("s" if n != 1 else "")
            + f" across {count} paired treatment model"
            + ("s" if count != 1 else "")
            + ".",
        )
        if broad:
            intro += t("按大类列出亚群数。", " Subtypes per cell class.")
            for pop, rows in sorted(groups.items(), key=lambda it: (-len(it[1]), it[0])):
                picks.append(dict(text=pop, count=str(len(rows)), value=pop))
        else:
            intro += (
                t("每行列出模型数。", " Counts are models per subtype.")
                if not gene
                else t(
                    f"末列为检验 {gene} 的模型数 / 总数。",
                    f" Counts show models testing {gene} / total.",
                )
            )
            if any(len(x["members"]) > 1 for x in opts):
                intro += t("“+” 为合并编号。", " “+” joins pooled IDs.")
            for row in opts:
                label = " + ".join(row["members"]) + " · " + row["label"]
                cells = (str(row["tested"]) + "/" if gene else "") + str(row["models"])
                picks.append(dict(text=label, count=cells, value=row["members"][0]))
    if gene and (broad or not n):
        title += " · " + gene
    answer = "\n".join(
        [title + " · " + intro, *[x["text"] + "  (" + x["count"] + ")" for x in picks]]
    )
    d.update(
        version="HiMOAgent 238",
        scope=dict(p),
        pick238=dict(
            level="class" if broad else "subtype",
            accession=acc,
            models=count,
            subtypes=n,
            choices=picks,
        ),
    )
    d["result"].update(mode="records" if n else "no_match", answer=answer, follow="")
    d["memory"].update(
        intent="donor",
        topic=title,
        from_turn=parent + 1,
        source_turns=[parent + 1] if parent >= 0 else [],
        reset=False,
    )
    return d


def install(a, b):
    if getattr(a, "_pick238", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            h = history or ()
            spec = _parse(a, question, h)
            if spec:
                if spec[0] == "list":
                    return _answer(a, question, h, *spec[1:])
                if isinstance(spec[1], dict):
                    return spec[1]
                import subtypes232

                return subtypes232.answer(a, b, question, h, spec[1])
        return old(question, online, emit, history, chart)

    a.run = run
    a._pick238 = True


def js(source):
    if "function pick238(" in source:
        return source
    before = " function render(out,q,data,older=false){"
    after = "   choice219(root,data,zh)"
    if source.count(before) != 1 or source.count(after) != 1 or "const targets219=" not in source:
        raise ValueError("Expected S219 agent65.js")
    return source.replace(before, (HERE / "choices.js").read_text() + before).replace(
        after, after + "\n   pick238(root,data,zh,older)"
    )


def build(out):
    source = js(BASE.read_text())
    subprocess.run(["node", "--check"], text=True, input=source, check=True)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "agent65.js").write_text(source)
