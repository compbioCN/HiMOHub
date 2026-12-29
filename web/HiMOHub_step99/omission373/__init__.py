"""Answer sensitivity questions about a single named gene and the paired ileum data."""

import re
from dataclasses import dataclass
from functools import wraps
import explain368 as ex, influence371 as api, ileum362 as raw
from .build import build


def rx(s):
    return re.compile(s, re.I).search


INTENT = rx(
    r"逐(?:个|一|对|人|例)(?:去掉|剔除|排除|移除|删除|留一)|留一(?:法|对|人)|(?:剔除|去掉|排除|移除|删除).{0,9}(?:供者|患者|病人|一对|某人|一人|P\d+)|(?:单个|某个|一位|一名|哪[个位名])(?:供者|患者|病人|人).{0,10}(?:驱动|影响|改变|主导|翻转|反转)|leave[ -]one[ -](?:out|donor|pair)|(?:omit\w*|dropp?\w*|remov\w*|exclud\w*) (?:a |one |any |each |single |the )*(?:donor|participant|patient|pair|P\d+)|(?:one|single) (?:donor|pair) (?:drive|change|influence|driving|sensitive)"
)
EXCLUDE = rx(
    r"\b(?:other|age|sex|refit|adjusted|severity|model|controls?|non[ -]?inflamed|varia\w*|p[ -]?value|differential|FDR|log2fc|blood|skin|colon|plasma|protein\w*|UC|RA|IBD|healthy|epitheli\w*|monocytes?|macrophages?|T[ -]cells?|B[ -]cells?|CD[348]|fibroblast\w*|endotheli\w*|survival|bulk|biopsy|spatial|treatment|response)\b|健康|非炎症|非发炎|疗效|治疗|年龄|性别|生存|其他(?:研究|队列|数据)|原模型|重算|重拟|显著|校正|[Pq]值|差异分析|空间|结肠|肺|肝|肾|脑|血|小鼠|皮肤|蛋白|浆细胞|淋巴|巨噬|单核|上皮|成纤维|内皮|树突|[BT]\s*细胞|细胞比例|cell (?:fraction|proportion)|\b(?:two|three|both|several) (?:donor|patient|pair)|[两二三多2-9][个位名对]"
)


@dataclass
class State:
    gene: str
    neut: bool
    origin: int
    pair: str = ""


def resolve(q, h):
    if not isinstance(q, str) or not 0 < len(q) <= 220 or not isinstance(h, (list, tuple)):
        return
    if not (
        INTENT(q)
        or ex.paired.FOLLOW.fullmatch(q)
        or re.fullmatch(r"(?:那|如果)?\s*[pP]\d{1,2}\s*(?:呢)?[?？]?", q)
    ):
        return
    if not INTENT(q) and not any(
        isinstance(r, dict) and isinstance(r.get("question"), str) and INTENT(r["question"])
        for r in h[-24:]
    ):
        return
    from research68 import blocked

    history = h[-24:]
    last = None
    for i, t in enumerate([*history, dict(question=q)], len(h) - len(history)):
        if not isinstance(t, dict) or not isinstance(t.get("question"), str):
            last = None
            continue
        text = t["question"]
        if len(text) > 220 or blocked(text):
            last = None
            continue
        if t.get("reset") or ex.donor.RESET.match(text):
            last = None
            text = ex.donor.RESET.sub("", text)
        if not INTENT(text):
            match = ex.paired.FOLLOW.fullmatch(text)
            if isinstance(last, State):
                if re.fullmatch(r"(?:那|如果)?\s*[pP]\d{1,2}\s*(?:呢)?[?？]?", text):
                    n = int(re.search(r"\d+", text)[0])
                    last = State(last.gene, last.neut, i, f"P{n:02}") if 1 <= n <= 11 else None
                    continue
                if (
                    match
                    and match[1].upper() in ex.donor._genes()
                    and match[1].upper() not in ex.donor.SKIP
                ):
                    last = State(match[1].upper(), last.neut, i, last.pair)
                    continue
                last = ex.Selection(last.gene, "neut" if last.neut else "gene", last.origin)
            last = ex.advance(text, last, i)
            continue
        ids = {s.upper() for s in ex.donor.IDs.findall(text)}
        explicit = bool(ids or ex.donor.D["CD"](text) and ex.donor.T["Ileum"](text))
        if (
            not (explicit or last)
            or ids - {"GSE266616"}
            or EXCLUDE(text)
            or ex.paired.SWAP.search(
                re.sub(r"反向|(?i:reverse)(?!.*(?:order|contrast|groups))", "", text)
            )
            or any(r(text) for dx, r in ex.donor.D.items() if dx != "CD")
        ):
            last = None
            continue
        rest = ex.donor.IDs.sub(" ", text)
        pairs = re.findall(r"(?i)(?<![a-z0-9])P(\d+)(?![a-z0-9])", rest)
        if len(pairs) > 1 or pairs and not 1 <= int(pairs[0]) <= 11:
            last = None
            continue
        rest = re.sub(r"(?i)(?<![a-z0-9])P\d+(?![a-z0-9])", " ", rest)
        symbols = {
            tok.rstrip(".").upper()
            for tok in ex.donor.TOK.findall(rest)
            if tok.rstrip(".").upper() not in ex.donor.SKIP
            and (tok.rstrip(".").isupper() or any(c.isdigit() for c in tok))
        }
        if len(symbols) > 1:
            last = None
            continue
        g = next(iter(symbols), last.gene if last else "")
        if not g or g not in ex.donor._genes():
            last = None
            continue
        neut = bool(ex.NEUT(text)) or bool(
            not explicit
            and last
            and (last.neut if isinstance(last, State) else last.task == "neut")
            and not re.search("整体|全部|总差异|all classes|overall", text, re.I)
        )
        last = State(
            g, neut, 0 if explicit and symbols else i, f"P{int(pairs[0]):02}" if pairs else ""
        )
    if isinstance(last, State):
        return last


def reply(a, q, h, s, online, emit):
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))
    tr = lambda z, en: z if zh else en
    g = s.gene
    v = api.query(g, "Neutrophil" if s.neut else "All")
    if not v["rows"]:
        return ex.answer(a, q, h, ex.Selection(g, "gene", s.origin), online, emit)
    ctx = dict(
        genes=[g],
        diseases=["CD"],
        sites=["Ileum"],
        origin=s.origin,
        accessions=["GSE266616"],
        zh=zh,
    )
    rec = []
    titles = {
        "total": tr("总差异", "Total difference"),
        "composition": tr("组成", "Composition"),
        "within": tr("谱系内", "Within class"),
    }
    base = ex.api.query(g)["model"]["url"].split("#")[0]
    target = base + ("#neut373" if s.neut else "#omit373")
    row = next((r for r in v["rows"] if r["pair"] == s.pair), None)

    def fmt(x):
        return f"{x:+.3g}" if x is not None else "—"

    for key, name in titles.items():
        t = v["terms"][key]
        kept = row["remaining"][key] if row else None
        value = row["without"][key] if kept else None
        if row:
            desc = name + " " + fmt(t["estimate"]) + " → " + fmt(value)
            if not kept:
                desc += tr("（无达标供者）", " (no eligible donor)")
            elif s.pair in t["flipped_pairs"]:
                desc += tr("，方向翻转", ", sign reversed")
        else:
            desc = (
                name
                + " "
                + fmt(t["estimate"])
                + tr("，剔除后 ", " after omission ")
                + fmt(t["supported_low"])
                + tr(" 至 ", " to ")
                + fmt(t["supported_high"])
            )
            if t["lost_pairs"]:
                desc += tr("，剔除后无支持 ", " · no support without ") + ", ".join(t["lost_pairs"])
            elif t["flipped_pairs"]:
                desc += tr("，剔除后反向 ", " · sign reversed without ") + ", ".join(
                    t["flipped_pairs"]
                )
            elif t["status"] in ("negative", "positive"):
                desc += tr("，方向保持", " · sign retained")
        stats = dict(
            project="GSE266616",
            source_url=raw.GEO,
            gene=g,
            lineage=v["lineage"],
            term=key,
            estimate=t["estimate"],
            support=t["support"],
            low=t["supported_low"],
            high=t["supported_high"],
            reversed_without=",".join(t["flipped_pairs"]),
            lost_without=",".join(t["lost_pairs"]),
            omitted=s.pair,
            retained_support=kept,
            retained_mean=value,
            full_n=11,
            retained_n=10,
            unit=v["unit"],
        )
        rec.append(dict(kind="Paired donors", title=name, finding=desc, url=target, stats=stats))
    text = (
        (g + tr(" 中性粒细胞", " neutrophils") if s.neut else g)
        + " · "
        + (tr("去掉 ", "Omit ") + s.pair + " · " if row else "")
        + rec[0]["finding"]
        + tr("。", ". ")
    )
    if s.neut:
        n = v["terms"]["composition"]["support"]
        if n == 1 and v["terms"]["composition"]["lost_pairs"] == ["P03"]:
            text += tr(
                "组成和谱系内项只有 1 对达标。去掉 P03 后均无法估计。",
                "Only one pair qualifies for both components. Neither can be estimated without P03. ",
            )
    elif not row:
        diff = v["terms"]["composition"]["estimate"] - v["terms"]["within"]["estimate"]
        flips = [
            r["pair"]
            for r in v["rows"]
            if (r["without"]["composition"] - r["without"]["within"]) * diff < 0
        ]
        if flips:
            names = ", ".join(flips)
            text += tr(
                f"去掉 {names} 会改变组成和谱系内贡献的排序。",
                f"The two contributions switch order without {names}. ",
            )
    text += tr(
        "GSE266616 回肠，炎症区减邻近区，每次保留 10 对。单位为每细胞每万计数的均值差。",
        "GSE266616 ileum, inflamed minus adjacent, 10 retained pairs. Mean difference in counts per 10,000 per cell.",
    )
    follow = (
        tr("换成 JCHAIN 呢？", "What about JCHAIN?")
        if g != "JCHAIN"
        else (
            tr("去掉 P07 呢？", "What if we omit P07?")
            if s.pair != "P07"
            else tr("去掉 P08 呢？", "What if we omit P08?")
        )
    )
    return mol.answer(
        a,
        q,
        h,
        ctx,
        "paired donor sensitivity",
        373,
        online,
        emit,
        text,
        rec,
        follow=follow,
        extra=dict(
            pieces368=dict(gene=g, task="omit", status="tested", lineage=v["lineage"], pair=s.pair)
        ),
    )


def install(a):
    import molecule292 as mol

    previous = mol.answer
    if getattr(previous, "_omit373", False):
        return

    @wraps(previous)
    def answer(agent, q, h, ctx, mode, version, online, emit, *args, **kw):
        if version not in (363, 368, 373) or not online:
            return previous(agent, q, h, ctx, mode, version, online, emit, *args, **kw)
        result = previous(agent, q, h, ctx, mode, version, False, emit, *args, **kw)
        from research68 import search

        genes = [
            g
            for g in ctx["genes"]
            if g in ex.donor._genes() and re.fullmatch("[A-Z0-9.-]{1,28}", g)
        ]
        result["literature"] = search(
            " ".join(["Crohn disease", "ileum", "paired single cell RNA", "GSE266616", *genes]), 5
        )
        for i, r in enumerate(result["literature"]["items"], 1):
            r["id"] = "W" + str(i)
        return result

    answer._omit373 = True
    mol.answer = answer
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            state = resolve(question, history)
            if state:
                return reply(a, question, history, state, online, emit)
        return old(question, online, emit, history, chart)

    a.run = run


def server_patch(src, once):
    tag = "import latency190\nlatency190.install(assistant65)"
    return once(src, tag, "import omission373\nomission373.install(assistant65)\n" + tag)
