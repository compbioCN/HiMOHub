"""Paired and independent donor intersections within a single original contrast."""

from pathlib import Path
from functools import wraps, lru_cache
from urllib.parse import urlencode
from collections import defaultdict
import re, json, subprocess

D = Path(__file__).resolve().parent
BASE = D.parents[1] / "HiMOHub_step249/public/models243.js"


def js(src):
    if "function request254(" in src:
        return src

    def edit(a, b):
        nonlocal src
        if src.count(a) != 1:
            raise ValueError("Expected S249 comparator")
        src = src.replace(a, b)

    edit(" function dialog249(el){", " function dialog249(el,other254){")
    edit(
        "    for(const link of current.querySelectorAll('a')){",
        """    if(other254){
      const pos=table.findIndex(r=>r.other_model===other254)
      if(pos<0)throw Error()
      const exact=table[pos]
      // Start with the exact model key even if a shorter population label
      // matches several rows. Any edit restores the normal text search.
      search.value=exact.other_population
      shown=[exact]
      lines.forEach((el,i)=>{el.hidden=i!==pos})
      count.textContent='1 of '+table.length+' other models · '+fmt(exact.distinct_donors)+' distinct donors'
    }
    for(const link of current.querySelectorAll('a')){""",
    )
    edit(
        " for(const el of [...filter.elements,sort]){",
        (D / "deep.js").read_text() + " for(const el of [...filter.elements,sort]){",
    )
    edit(
        " }else render()\n}",
        """ }else{
   const pair=request254()
   if(pair)page=pair.page
   render()
   if(pair)locate254(pair)
 }
}""",
    )
    return src


def build(out, src=None):
    data = js(BASE.read_text() if src is None else src)
    subprocess.run(["node", "--check"], text=True, input=data, check=True)
    folder = Path(out)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "models243.js").write_text(data)


@lru_cache(1)
def index():
    """Use the released triangular aggregates only. Never load membership IDs."""
    import agent70 as ag

    matrix = json.loads((D.parent / "matched249/overlap.json").read_bytes())
    by_cid = defaultdict(dict)
    studies = defaultdict(list)
    for m in ag.catalog():
        cid = m["cid"]
        if m["key"] in by_cid[cid]:
            raise ValueError("Duplicate model")
        by_cid[cid][m["key"]] = m
    if set(by_cid) != set(matrix):
        raise ValueError("Rebuild the S249 aggregate index")
    data = {}
    for cid, models in by_cid.items():
        paired, keys, counts = matrix[cid]
        n = len(keys)
        if (
            type(paired) is not int
            or paired not in (0, 1)
            or keys != sorted(models)
            or len(counts) != (2 - paired) * n * (n - 1) // 2
        ):
            raise ValueError("Unexpected overlap table")
        one = models[keys[0]]
        for m in models.values():
            if (
                any(
                    m[k] != one[k]
                    for k in (
                        "id",
                        "project",
                        "source",
                        "case",
                        "ref",
                        "tissue",
                        "mode",
                        "paired",
                        "category",
                        "dx",
                    )
                )
                or int(m["paired"]) != paired
                or m["key"] != cid + "__" + m["cluster"]
                or min(m["n_case"], m["n_ref"]) <= 0
                or not (
                    m["n_case"] == m["n_ref"] == m["n_donors"]
                    if paired
                    else m["n_case"] + m["n_ref"] == m["n_donors"]
                )
            ):
                raise ValueError("Unverified model scope")
        data[cid] = (models, {k: i for i, k in enumerate(keys)}, counts)
        studies[one["project"]].append(one)
    return data, studies


def intersection(x, y):
    """Return an intersection only if both catalogued populations belong to this CID."""
    if x["cid"] != y["cid"] or x["key"] == y["key"]:
        return
    rows, pos, values = index()[0][x["cid"]]
    if any(m["level"] not in ("class", "subtype") or rows.get(m["key"]) != m for m in (x, y)):
        return
    i, j = sorted((pos[x["key"]], pos[y["key"]]))
    paired = bool(x["paired"])
    offset = (j * (j - 1) // 2 + i) * (1 if paired else 2)
    ca = values[offset]
    cb = ca if paired else values[offset + 1]
    if any(type(v) is not int or v < 0 for v in (ca, cb)):
        return
    if ca > min(x["n_case"], y["n_case"]) or cb > min(x["n_ref"], y["n_ref"]):
        return
    both = ca if paired else ca + cb
    na, nb = x["n_donors"], y["n_donors"]
    if both > min(na, nb):
        return
    return dict(
        project=x["project"],
        tissue=x["tissue"],
        design="paired" if paired else "independent",
        group_1=x["case"],
        group_2=x["ref"],
        shared_n1=ca,
        shared_n2=cb,
        selected_population=x["label"],
        selected_n=na,
        other_population=y["label"],
        other_n=nb,
        shared_donors=both,
        selected_only=na - both,
        other_only=nb - both,
        distinct_donors=na + nb - both,
    )


def url(x, y):
    return "/analysis?" + urlencode(
        dict(tool="models", project=x["id"], selected249=x["key"], other249=y["key"])
    )


def rx(s):
    return re.compile(s, re.I)


_ZH = rx("[一-鿿]")
_ACC = rx(r"(?<![a-z0-9])GSE\d+(?![a-z0-9])")
_INTER = rx(
    r"一样|同一批|同一组|同一群|同一套|同样的|独立供者|重叠|重合|相同|共同|共有|共享|共用|交集|并集|去重|独有|\b(?:overlap\w*|intersect\w*|union|same|shar(?:e|ed|ing)|common|unique|distinct|identical)\b"
)
_PAIRCOUNT = rx(r"各有|各自|分别|合计|一共|\beach\b")
_DONOR = rx(
    r"同一批人|供[者体]|患者|受试者|几人|多少人|\b(?:donors?|patients?|people|participants?|individuals?|subjects?)\b"
)
_PRIV = rx(
    r"名单|个人信息|身份|姓名|供[者体](?:的)?(?:编号|标识)|哪些供者|\b(?:ids?|identif\w*|names?|who|which donors?)\b"
)
_TREAT = rx(r"治疗|用药|干预|\b(?:treatment|therapy|treated)\b")
_SCOPE = rx(
    r"供者|供体|表达|模型|分析|治疗|配对|差异|\b(?:models?|expression|donors?|treat\w*|therapy|paired)\b"
)
_CN = rx(
    r"两者|二者|同一批人|研究|项目|数据集|参与|采用|用了|使用|来自|纳入|包含|比较|对比|配对|治疗|用药|干预|前后|基线|表达|分析|差异|模型|原表|大类|亚群|两类|两个|这两个|细胞|样|分别|各自|各|数|独立|一共|合计|一起|总共|只在|仅在|实际|情况|是否|是不是|有多少|几位|几名|几人|人数|多少|名|位|受试者|患者|供体|供者|一样|同一批|同一组|同一群|同一套|同样|重叠|重合|相同|共同|共有|共享|共用|交集|并集|去重|独有|之间|和|与|及|也|都|中|里|在|的|那|这|是|有|用|了|吗|呢|多少|看|同|一|批|前|后|时|个|第|请问|请|帮我|查看|如何|变化|怎么样"
)
_EN = set(
    "are is do does did would have had has used use using in for and at of on from by were with how many much what any number a the these this those two group groups cohort total only there actually same independent distinct unique each identical share shared sharing common overlaps overlapping overlap intersection union between as both also donors donor patients patient individuals individual participant participants subject subjects people subjects models model population populations cells cell classes class subtype subtypes study project treatment therapy after treated before paired expression included include analyzed used involved per analysis gene baseline change changed results differences differential count across within vs versus please compare me tell show about to did uses each contain including between".split()
)
_OTHER_SITES = {
    "PBMC": r"(?<![a-z])PBMCs?(?![a-z])|外周血单个核细胞",
    "CSF": r"(?<![a-z])CSF(?![a-z])|脑脊液",
    "colon": r"\bcolon\b|结肠",
    "ileum": r"\bileum\b|回肠",
    "skin": r"\bskin\b|皮肤",
    "lung": r"\blung\b|肺",
    "brain": r"\bbrain\b|脑",
    "blood": r"\bblood\b|血液",
    "white blood cells": r"\bwhite blood cells\b|白细胞",
}


# Cell order matters for the two exclusive counts. Resolve the longest exact
# annotation before any broad class contained within it, preserving user order.
def entities(text):
    import labels124 as lab, subtypes232 as sub

    codes, names, pattern, _ = sub.labels()
    matches = []

    def add(m, info):
        matches.append((m.start(), -m.end(), info))

    for m in sub._ID_HINT.finditer(text):
        key, label = codes.get(m[0].lower(), (m[0], None))
        add(m, ("subtype", label, key))
    for m in pattern.finditer(text):
        add(m, ("subtype", names[m[0].lower()], None))
    for name, pat in lab.PATTERNS.items():
        for m in pat.finditer(text):
            i, j = m.span()
            if (i and lab.LATIN.match(text[i]) and lab.LATIN.match(text[i - 1])) or (
                j < len(text) and lab.LATIN.match(text[j - 1]) and lab.LATIN.match(text[j])
            ):
                continue
            add(m, ("class", name, None))
    for m in re.finditer(
        r"(?<![a-z0-9])([bt])(?=\s*(?:和|与|及|、|and\b)\s*(?:[tb]|nk)\s*(?:细胞|cells?))",
        text,
        re.I,
    ):
        add(m, ("class", m[0].upper() + " cells", None))
    fields = []
    out = []
    cursor = 0
    for i, k, field in sorted(matches, key=lambda x: x[:2]):
        if i < cursor:
            continue
        fields.append(field)
        out.append(text[cursor:i])
        cursor = -k
    out.append(text[cursor:])
    return fields, " ".join(out)


def _projects(s):
    return ["GEO/" + x.upper() for x in _ACC.findall(s)]


def _limit(a, text, models, previous=False):
    """Resolve all explicit constraints before checking either population's fit."""
    import agent70 as c

    clean = _ACC.sub(" ", text)
    if previous:
        for gene in a.route(clean)["genes"]:
            if re.fullmatch("CD[48]", gene, re.I):
                return []
            clean = re.sub(
                r"(?<![a-z0-9])" + re.escape(gene) + r"(?![a-z0-9])", " ", clean, flags=re.I
            )
    # Treatment and time are not interchangeable with baseline lesion contrasts.
    plan = c.parse(clean)
    if plan.unknown or any(len(x) > 1 for x in (plan.times, plan.drugs, plan.sites)):
        return []
    if plan.drugs or plan.times or _TREAT.search(clean):
        models = [m for m in models if m["category"] == "treatment"]
    if plan.drugs:
        models = [m for m in models if c.therapy(m) in plan.drugs]
    if plan.times:
        models = [m for m in models if plan.times[0] in c.visits(m["case"])]
    if re.search(r"配对|\bpaired\b", clean, re.I):
        models = [m for m in models if m["paired"]]
    if plan.sites:
        models = [m for m in models if m["tissue"] in plan.sites]
    for pattern in (*c.SITES.values(), *c.DRUGS.values(), c.TIME.pattern):
        clean = re.sub(pattern, " ", clean, flags=re.I)
    for site in sorted(_OTHER_SITES, key=len, reverse=True):
        clean, n = re.subn(_OTHER_SITES[site], " ", clean, flags=re.I)
        if n:
            models = [m for m in models if m["tissue"] == site]
    if c.CONTROL.search(clean):
        models = [
            m
            for m in models
            if m["category"] == "control"
            and (not c.HEALTHY.search(clean) or c.HEALTHY.search(m["ref"]))
        ]
        clean = re.sub(r"健康|对照|\b(?:healthy|controls?)\b", " ", clean, flags=re.I)
    diagnoses = set()
    for name, info in a.dx.items():
        for tag in (name, info["label"], info["disease"]):
            if len(tag) < 2:
                continue
            clean, n = re.subn(
                r"(?<![a-z0-9])" + re.escape(tag) + r"(?![a-z0-9])", " ", clean, flags=re.I
            )
            if n:
                diagnoses.add(info["disease_id"])
    if len(diagnoses) > 1:
        return []
    if diagnoses:
        models = [m for m in models if m["dx"] in diagnoses or m.get("ref_dx") in diagnoses]
    clean = re.sub(r"[.?!。？！,，、:：()（）·\s-]+", " ", _CN.sub(" ", clean)).strip().lower()
    if any(word not in _EN for word in clean.split()):
        return []
    return models


def match(rows, token):
    level, label, code = token
    found = [
        m
        for m in rows
        if m["level"] == level
        and m["label"] == label
        and (not code or code in m["cluster"].split("_"))
    ]
    if len(found) == 1:
        return found[0]


def parsed_history(a, h):
    """Only replay trusted public-model selectors. Ignore stored answers and scopes."""
    import within245 as w, therapy211 as th, subtypes232 as sub, pick238, agent70 as ag

    if not h or not isinstance(h[-1], dict):
        return
    t = h[-1]
    q = t.get("question")
    if not isinstance(q, str) or len(q) > th.LIMIT or t.get("reset"):
        return
    if info := w._branch(a, q, h[:-1]):
        d = w._answer(a, q, h[:-1], *info)
        scope = d["within245"]
        cid = scope.get("cid")
        if not cid:
            return [], []
        rows = index()[0][cid][0]
        chosen = [rows[v["stats"]["key"]] for v in d["records"]]
        ref = rows[cid + "__" + scope["cluster"]]
        # Bare "same donors?" is answerable only if the evidence is exactly a pair.
        one = [ref] if scope["mode"] in ("same", "strong") else []
        return [ref], chosen if len(chosen) <= 2 else one
    raw, tail = entities(q)
    if len(raw) == 2 and len(_projects(q)) == 1:
        cidrows = _limit(a, tail, index()[1].get(_projects(q)[0], []), True)
        return cidrows, raw
    if len(raw) > 1:
        return
    proxy = "How many paired donors?"
    menu = pick238._parse(a, proxy, h)
    if menu and menu[0] != "choice":
        return
    spec = menu[1] if menu else sub.prepare(a, proxy, h)
    if isinstance(spec, tuple):
        p, plan, _, _, _, scope, largest, known, _ = spec
        if scope in ("tested", "missing") and len(p["genes"]) == 1:
            tests = {m["key"] for m in ag.clinical70.query(gene=p["genes"][0])["rows"]}
            known = [m for m in known if (m["key"] in tests) == (scope == "tested")]
        if largest and known:
            known = [m for m in known if m["n_donors"] == max(x["n_donors"] for x in known)]
        return known, [("subtype", p.subtypes[0], None)]
    if len(raw) == 1 and raw[0][0] == "subtype" and isinstance(spec, dict):
        return
    if len(_projects(q)) == 1 and _SCOPE.search(q):
        options = _limit(a, tail, index()[1].get(_projects(q)[0], []), True)
        if options:
            return options, raw
    if info := th.resolve(a, proxy, h):
        import agent70 as c

        p, plan, _, _ = info
        if len(p["accessions"]) == 1 and len(p["populations"]) == 1 and not p.subtypes:
            return [m for m in c.catalog() if c.relevant(a, p, plan, m)], [
                ("class", p["populations"][0], None)
            ]


def resolve(a, q, h):
    if (
        not isinstance(q, str)
        or len(q) > 240
        or not _DONOR.search(q)
        or not (_INTER.search(q) or _PAIRCOUNT.search(q))
    ):
        return
    from anchor151 import PREFIX
    import therapy211

    text = PREFIX.sub("", q)
    tokens, tail = entities(text)
    projects = _projects(text)
    if not _INTER.search(text) and len(tokens) < 2:
        return
    if len(tokens) > 2 or len(projects) > 1:
        if len(tokens) >= 2:
            return "scope"
        return
    if projects and len(tokens) < 2:
        return
    if _PRIV.search(text) and tokens:
        return "private"
    if projects:
        bases = index()[1].get(projects[0], [])
        chosen = tokens
        parent = -1
    else:
        link = next(therapy211.trail(q, h), None)
        parent = link[2] if link else -1
        prior = parsed_history(a, h[: parent + 1]) if parent >= 0 else None
        if not prior:
            return "scope" if len(tokens) == 2 else None
        bases, old = prior
        if not tokens and len(old) < 2:
            # Keep the existing cross-visit answers for a single named class.
            if not old or (len(bases) > 1 and isinstance(old[0], tuple) and old[0][0] == "class"):
                return
            return "pair"
        if len(tokens) == 1:
            if len(old) != 1:
                return "pair"
            chosen = [old[0], tokens[0]]
        else:
            chosen = tokens or old
    if len(chosen) != 2:
        return "pair"
    candidates = _limit(a, tail, bases)
    if len(candidates) != 1:
        return "scope"
    values = index()[0][candidates[0]["cid"]][0]
    pair = [
        match(values.values(), v) if isinstance(v, tuple) else values.get(v["key"]) for v in chosen
    ]
    if not all(pair):
        return "missing"
    if pair[0]["key"] == pair[1]["key"]:
        return "pooled"
    return pair[0], pair[1], parent


def answer(q, h, match_info):
    from guard89 import guard89
    import labels124, agent70 as c

    d = guard89.prompt(q, h, "entity")
    zh = bool(_ZH.search(q))

    def tr(cn, en):
        return cn if zh else en

    d.update(version="HiMOAgent 254")

    def hint(key):
        d["result"]["answer"] = {
            "scope": tr(
                "请指定同一项目下的一项表达比较，包括适用的疾病、部位或治疗时间。",
                "Specify one expression comparison in one project, including the disease, site or treatment visit where relevant.",
            ),
            "pair": tr(
                "请指定要核对的两个细胞大类或亚群。",
                "Specify two cell classes or subtypes to compare.",
            ),
            "missing": tr(
                "该比较中未找到两个对应的表达模型。",
                "Could not identify both expression models in this comparison.",
            ),
            "pooled": tr(
                "这两个名称对应同一个表达模型，只计一次。",
                "Both names resolve to one model and count once.",
            ),
            "private": tr(
                "可核对供者重叠人数，不提供个人标识。", "Only aggregate donor counts are available."
            ),
        }[key]
        return d

    if isinstance(match_info, str):
        return hint(match_info)
    x, y, parent = match_info
    stats = intersection(x, y)
    if stats is None:
        return hint("missing")

    def label(m):
        if m["level"] == "class":
            return labels124.ZH.get(m["label"], m["label"]) if zh else m["label"]
        return m["label"] + (tr("（合并亚群）", " (pooled)") if "_" in m["cluster"] else "")

    first, second = label(x), label(y)

    def short(m):
        if m["level"] == "class":
            return label(m)
        if "_" in m["cluster"]:
            return m["cluster"].split("_")[0] + tr(" 等合并群", " pooled group")
        return m["cluster"]

    key_a, key_b = short(x), short(y)
    n, m, shared, left, right, total = [
        stats[k]
        for k in (
            "selected_n",
            "other_n",
            "shared_donors",
            "selected_only",
            "other_only",
            "distinct_donors",
        )
    ]
    if n == m == shared:
        state = tr("供者完全相同", "Identical donor sets")
    elif not shared:
        state = tr("没有共同供者", "No donors in common")
    elif shared == min(n, m):
        state = tr(
            "较小模型的供者全部包含在另一模型中",
            "All donors in the smaller model were also in the larger model",
        )
    else:
        state = tr("供者部分重叠", "Partial donor overlap")
    acc = c.accession(x)
    nomen = c.label({"zh": zh}, x).rsplit(" · ", 1)[0]
    if c.therapy(x):
        nomen += tr("与基线比较", " vs baseline")
    if zh:
        nomen = nomen.replace("white blood cells", "白细胞").replace(" vs ", " 与 ")
    header = f"{acc} · {nomen}" + tr(" · 表达模型", " · Expression models")
    msg = tr(
        f"{state}。共同 {shared} 名，{key_a} 独有 {left} 名，{key_b} 独有 {right} 名，去重后 {total} 名。",
        f"{state}. {shared} shared, {left} only in {key_a}, {right} only in {key_b}, {total} distinct donors.",
    )
    arms = (
        tr("每名配对供者只计一次。", "Each complete pair counts once.")
        if x["paired"]
        else tr(
            f"共同供者中，{c.loc({'zh': True}, x['case'])}组 {stats['shared_n1']} 名，{c.loc({'zh': True}, x['ref'])}组 {stats['shared_n2']} 名。",
            f"Shared donors included {stats['shared_n1']} in {x['case']} and {stats['shared_n2']} in {x['ref']}.",
        )
    )
    first = (key_a + " · " if x["level"] == "subtype" else "") + first
    second = (key_b + " · " if y["level"] == "subtype" else "") + second
    finding = f"{first} (n={n}) · {second} (n={m})"
    rec = dict(
        id="M1",
        kind="Donor overlap",
        stats=stats,
        title=tr("核对两个表达模型", "Check both expression models"),
        url=url(x, y),
        finding=finding,
    )
    d.update(records=[rec], trace=[dict(role="Clinical contrasts", status="ok")], shared254=True)
    d["scope"].update(zh=zh, accessions=[acc], populations=[x["label"], y["label"]])
    d["memory"].update(
        reset=False,
        intent="donor",
        topic=header,
        from_turn=parent + 1 if parent >= 0 else None,
        source_turns=[parent + 1] if parent >= 0 else [],
    )
    d["result"] = dict(
        mode="records",
        answer=header + tr("。", ". ") + msg + tr("", " ") + arms,
        ids=["M1"],
        evidence=[c.detail(rec)],
        next="",
        follow="",
    )
    return d


def install(a, b):
    if getattr(a, "_shared254", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            info = resolve(a, question, history or ())
            if info:
                return answer(question, history or (), info)
        return old(question, online, emit, history, chart)

    a.run = run
    a._shared254 = True
