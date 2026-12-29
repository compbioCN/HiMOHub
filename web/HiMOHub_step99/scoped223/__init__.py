"""Recover paired expression model denominators when a gene was not tested."""

from copy import deepcopy
from functools import wraps
import re


def rx(s):
    return re.compile(s, re.I)


# Closed vocabulary. Named filters, other outcomes and standalone questions stay
# with the general routes. Previous scope is rebuilt only from the questions.
_CN = rx(
    r"请问|请|帮我|给我|告诉我|我想|打开|看看|查看|看|列出|展示|显示|链接|提供|给出|发我|回到|再|原始表格|原始结果表|原始表|原表|模型表|结果表|原模型|对应|这个|这组|这几个|上述|这里|这些|该|当前|那|全部|所有|每个|分别|哪一|各|哪个|哪|模型|受试者|供者|供体|患者|参与者|人数|人|配对|最多|最大|实际|纳入|入组|样本量|多少|几|数|名|位|对|部位|组织|位置|比较|有|个|为|是|和|的|了|中|里|用|在|呢|吗|一下|吧|按|各自|各有|表达|\s|[？?！!.，,。]"
)
_EN = set(
    "how many which what who the that these this those models model per paired pairs pair visits with for from to were are did was is contain contained included enrolled used actually have had has include in each by of sites site tissues tissue locations location arm arms comparisons comparison contrast contrasts number numbers people size participants participant subjects subject patients patient donor donors count counts sample largest highest most maximum show see give send please can could you me open view original full source tables table their corresponding links link to results expression all every".split()
)
_TABLE = rx(r"原始表|原表|原始结果表|结果表|模型表|原模型|\btables?\b")
_MAX = rx(r"最多|最大|\b(?:most|largest|highest|maximum)\b")
_COUNT = rx(
    r"供者|供体|患者|参与者|受试者|人数|样本量|几人|多少人|几对|\b(?:donors?|pairs?|subjects?|patients?|participants?|people|sample size)\b"
)
_EXTRA = rx(
    r"男|女|年龄|青少年|小儿|儿童|老年|成人|亚组|重症|轻症|疾病活动|复发|吸烟|严重度|种族|[<>≥≤]|\b(?:males?|females?|women|men|sex|gender|children|paediatric|pediatric|adults?|teenagers?|elderly|older|younger|years?|age|aged|smokers?|smoking|race|ethnic\w*|severe|mild|remission|relapse|refractory|severity|recurrent|subgroups?|stratif\w*)\b"
)
_ALL = rx(r"所有|全部|\ball\b")
_ZH = rx("[一-鿿]")


def intent(text):
    if not isinstance(text, str) or not 0 < len(text) <= 115:
        return
    if _ZH.search(text):
        if _CN.sub("", text):
            return
    elif set(re.sub(r"[?.,!]+", " ", text.lower()).split()) - _EN:
        return
    if _MAX.search(text) and _COUNT.search(text):
        return "largest"
    if _TABLE.search(text):
        return "tables"
    if _COUNT.search(text):
        return "donors"


def prompt(zh):
    return "这些模型实际有几对供者？" if zh else "How many donor pairs were in those models?"


def resolve(a, q, h):
    import agent70 as c, therapy211 as old
    from anchor151 import PREFIX

    if not h or not isinstance(q, str) or len(q) > old.LIMIT:
        return
    text = PREFIX.sub("", q)
    kind = intent(text)
    if not kind and not (
        old._REF.search(text)
        or old._MORE.search(text)
        or old._EV.search(text)
        or old._N.search(text)
        or c.TREAT.search(text)
    ):
        return
    # Translate only recognized shorthand for the existing treatment resolver.
    # Keep turn numbers, explicit branch prefixes and every clinical qualifier.
    prior = list(h)
    anchored = False
    prev = False
    focus = False
    inherit = kind in ("tables", "donors") and not _ALL.search(text)

    def proxy(question):
        prefix = PREFIX.match(question)
        return (prefix[0] if prefix else "") + (
            "有多少位配对供者？" if _ZH.search(question) else "How many paired donors?"
        )

    for i, part, _ in old.trail(q, h):
        if _EXTRA.search(part):
            return
        if i == len(h):
            continue
        tag = intent(part)
        if not tag:
            inherit = False
            if re.search("GSE[0-9]+", part, re.I):
                anchored = True
                break
            continue
        if inherit and tag == "largest":
            focus = True
        if _ALL.search(part):
            inherit = False
        prev = True
        prior[i] = dict(h[i], question=proxy(h[i]["question"]))
    if not anchored or (not kind and not prev and not old._REF.search(text)):
        return
    spec = old.resolve(a, proxy(q) if kind else q, prior)
    if not spec:
        return
    p, plan, mode, origin = spec
    if (
        len(p["accessions"]) != 1
        or len(p["genes"]) != 1
        or len(p["populations"]) != 1
        or len(p["diseases"]) > 1
    ):
        return
    if (
        plan.unknown
        or plan.pair < 0
        or plan.classes
        or p.subtypes
        or getattr(p, "unsupported_disease", False)
    ):
        return
    if not kind and mode != "reference" and not prev:
        return
    if mode == "filter" and not old._MORE.search(text):
        return
    model = deepcopy(p)
    model["genes"] = []
    selected = list(c.contrasts(a, model, plan))
    if not selected:
        return
    rows = [r["stats"] for r in selected]
    if len({r["label"] for r in rows}) != 1 or len({r["key"] for r in rows}) != len(rows):
        return
    if not all(
        r["level"] == "class"
        and r["paired"]
        and c.therapy(r)
        and r["n_case"] == r["n_ref"] == r["n_donors"] > 0
        and c.accession(r) == p["accessions"][0]
        for r in rows
    ):
        return
    keys = {v["key"] for v in rows}
    # Keep tests distinct from the underlying models. If a later edit moves
    # to a tested gene, continue via the established gene-specific answer.
    if any(r["key"] in keys for r in c.clinical70.query(gene=p["genes"][0])["rows"]):
        if prev and not kind and not old.resolve(a, q, h):
            return ("bridge", spec)
        return
    sizes = {m["key"]: m["genes"] for m in c.catalog() if m["key"] in keys}
    if set(sizes) != keys or any(type(n) is not int or n < 1 for n in sizes.values()):
        return
    for r in rows:
        r["tested_genes"] = sizes[r["key"]]
    return "missing", (p, plan, kind or mode, origin, selected, kind == "largest" or focus)


def answer(q, h, p, plan, mode, origin, selected, focus):
    import agent70 as c
    from guard89 import guard89

    zh = p["zh"]

    def t(cn, en):
        return cn if zh else en

    d = guard89.prompt(q, h, "entity")
    gene = p["genes"][0]
    acc = p["accessions"][0]
    label = c.loc(p, selected[0]["stats"]["label"])
    ordered = sorted(selected, key=lambda r: -r["stats"]["n_donors"])
    largest = ordered[0]["stats"]["n_donors"]
    records = [r for r in ordered if not focus or r["stats"]["n_donors"] == largest]
    for i, r in enumerate(records, 1):
        s = r["stats"]
        s.update(requested_gene=gene, gene_tested=False, accession=acc)
        r.update(id="T" + str(i), url=r["url"] + "&reverse71=0")
    same_visit = (
        len({(r["stats"]["drug"], tuple(c.visits(r["stats"]["case"]))) for r in ordered}) == 1
    )

    def group(v):
        s = v["stats"]
        site = c.label(p, s).split(" · ")[0]
        if not same_visit:
            site = c.label(p, s).rsplit(" · ", 1)[0]
        return site

    names = t("、", ", ").join(group(r) for r in records)
    n = len(ordered)
    if mode == "tables":
        parts = []
        for r in records:
            v = r["stats"]
            parts.append(
                group(r)
                + t(
                    f"（{v['n_donors']} 名配对供者，{v['tested_genes']:,} 个受检基因）",
                    f" ({v['n_donors']} paired donors, {v['tested_genes']:,} genes tested)",
                )
            )
        first = t("原表 · " + "，".join(parts) + "。", "Model tables · " + ", ".join(parts) + ".")
    elif focus:
        if len(records) > 1:
            first = t(
                f"{names}并列最多，各纳入 {largest} 名配对供者。",
                f"{names} tied for the most paired donors ({largest} each).",
            )
        elif n == 1:
            first = t(
                f"仅 {names} 符合条件，纳入 {largest} 名配对供者。",
                f"Only {names} matched, with {largest} paired donors.",
            )
        else:
            first = t(
                f"{names}纳入的配对供者最多，共 {largest} 人。",
                f"{names} had the most paired donors ({largest}).",
            )
    else:
        parts = [group(r) + " " + str(r["stats"]["n_donors"]) + t(" 人", "") for r in records]
        first = t(
            "配对供者人数为 " + "，".join(parts) + "。",
            "Paired donors by model · " + ", ".join(parts) + ".",
        )
    if mode == "reference":
        first = (
            t(
                "各模型均以同一供者在本组的治疗前基线为对照。",
                "Each model compares follow-up with the same donors at baseline within that arm. ",
            )
            + first
        )
    note = t(
        f"{gene} 未列入" + (f"这 {n} 个模型" if n > 1 else "该模型") + "的基因检验。",
        f"{gene} was not tested in " + (f"any of these {n} models." if n > 1 else "this model."),
    )
    if not focus and n > 1:
        note += t(
            "同一供者可能重复纳入，人数不可相加。",
            " Donors can recur across models, so counts cannot be added.",
        )
    title = " · ".join((acc, label))
    if same_visit:
        title += " · " + c.label(p, ordered[0]["stats"]).split(" · ")[1]
    body = title + " · " + first + t("", " ") + note
    if mode == "tables":
        follow = ""
    elif n > 1 and not focus and len({r["stats"]["tissue"] for r in selected}) > 1:
        follow = t("哪个部位纳入人数最多？", "Which site had the most donors?")
    else:
        follow = t("看原表", "Show the original tables")
    d.update(
        version="HiMOAgent 223",
        scope=dict(p),
        records=records,
        trace=[dict(role="Clinical contrasts", status="ok")],
        clinical158=dict(
            intent="paired_baseline",
            accession=acc,
            available=[r["stats"]["cid"] for r in records],
            direct_response_model=None,
        ),
        scoped223=dict(
            mode=mode,
            models=n,
            largest_only=focus,
            gene_tested=False,
            sites=plan.sites,
            times=plan.times,
            drugs=plan.drugs,
        ),
    )
    d["memory"].update(
        intent="donor",
        topic=title + " · " + gene,
        from_turn=origin + 1,
        source_turns=[origin + 1],
        reset=False,
        inherited=[
            x for x in [acc, gene, *p["populations"], *p["diseases"]] if x.lower() not in q.lower()
        ],
    )
    d["result"] = dict(
        mode="records",
        answer=body,
        evidence=[c.detail(r) for r in records],
        ids=[r["id"] for r in records],
        next="",
        follow=follow,
    )
    return d


def install(a):
    import therapy211

    if getattr(a, "_scoped223", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        h = history or ()
        public = not online and chart is None
        if public and h:
            found = resolve(a, question, h)
            if found:
                kind, spec = found
                if kind == "bridge":
                    return therapy211.answer(a, question, h, *spec)
                return answer(question, h, *spec)
        d = old(question, online, emit, history, chart)
        if (
            public
            and d.get("version") in ("HiMOAgent 70", "HiMOAgent 211")
            and not d.get("records")
            and not d["result"].get("follow")
        ):
            s = d.get("scope") or {}
            if (
                len(s.get("genes", ()))
                == len(s.get("accessions", ()))
                == len(s.get("populations", ()))
                == 1
            ):
                follow = prompt(s.get("zh"))
                found = resolve(a, follow, [*h, {"question": question}])
                if found and found[0] == "missing":
                    d["result"]["follow"] = follow
        return d

    a.run = run
    a._scoped223 = True
