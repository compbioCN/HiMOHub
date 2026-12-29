"""Return only descriptive, study-local decompositions for the validated ileal series."""

import re
from functools import wraps
from pathlib import Path
from workflows356 import replace
from donors358 import scope as donor
from paired363 import scope as paired
from dataclasses import dataclass
import lineages367 as api

D = Path(__file__).resolve().parent


def rx(p):
    return re.compile(p, re.I).search


TERMS = rx(
    r"细胞(?:组[成分]|构成|比例)|谱系内|表达贡献|表达分解|分量|构成变化|cell (?:type )?(?:composition|fractions?|proportions?)|within[ -](?:lineage|class)|decompos\w*|expression components"
)
NEUT = rx(r"中性粒(?:细胞)?|neutrophils?")
OTHER = rx(
    r"非炎症|非炎性|非发炎|健康|配对疗效|药|治疗|临床|因果|总谱|结肠|血|皮肤|肺|肝|肾|脑|移除|去掉|排除|蛋白|淋巴|巨噬|单核|上皮|成纤维|内皮|浆细胞|树突|[BT]细胞|空间|严重|年龄|预后|调换|反过来|小鼠|其他项目|病例组|其他研究|原模型|(?<![a-z])(?:CD[348]|t[ -]cells?|b[ -]cells?|dendritic|monocytes?|macrophages?|epitheli\w*|fibroblasts?|endothel\w*|clinical|treatment|age|sex|therapy|after|exclude|excluded|drug|leave|remove|smok\w*|case|healthy|non[ -]?inflamed|risk|stage|plasma|serum|blood|skin|lung|colon|colonic|spatial|protein\w*|mice|brain|cancer|clinical|control\w*|UC|PsO|RA|IBD|SSc|COPD|reverse|swap|other stud\w*|bulk|microarray)(?![a-z])"
)


@dataclass
class Selection:
    gene: str
    task: str
    origin: int


def advance(q, v, i):
    from research68 import blocked

    if not isinstance(q, str) or len(q) > 240 or not q or blocked(q):
        return
    if donor.RESET.match(q):
        q = donor.RESET.sub("", q)
        v = None
    intent = bool(TERMS(q) or NEUT(q))
    if not intent:
        if v and v.task in ("gene", "neut") and paired.FOLLOW.fullmatch(q):
            gene = paired.FOLLOW.fullmatch(q)[1].upper()
            if gene not in donor.SKIP and gene in donor._genes():
                return Selection(gene, v.task, i)
        old = paired.step(q, paired.State(v.gene, "paired") if v and v.gene else None, i)
        if old and old.gene:
            return Selection(old.gene, "background", old.origin)
        return
    ids = {x.upper() for x in donor.IDs.findall(q)}
    if (
        ids - {"GSE266616"}
        or OTHER(q)
        or paired.SWAP.search(q)
        or any(r(q) for dx, r in donor.D.items() if dx != "CD")
    ):
        return
    explicit = ids or donor.D["CD"](q) and donor.T["Ileum"](q)
    if not explicit and not v:
        return
    if (
        NEUT(q)
        and not TERMS(q)
        and not (
            v
            or paired.SHAPE.search(q)
            and re.search(
                r"贡献|解释|驱动|足够|几对|支持|比例|多少|support|enough|explain|contribution",
                q,
                re.I,
            )
        )
    ):
        return
    if NEUT(q) and re.search(
        r"(?i)在中性粒.*表达|中性粒细胞内.*差异|express\w* in neutrophils?", q
    ):
        return
    text = donor.IDs.sub(" ", q)
    words = {
        t.rstrip(".").upper()
        for t in donor.TOK.findall(text)
        if t.rstrip(".").upper() not in donor.SKIP
        and (t.rstrip(".").isupper() or any(k.isdigit() for k in t))
    }
    if len(words) > 1 or words and next(iter(words)) not in donor._genes():
        return
    if words:
        g = next(iter(words))
        origin = 0 if explicit else i
    else:
        g = v.gene if v else ""
        origin = i if v else 0
    if not g and not (
        NEUT(q) or re.search(r"细胞组|细胞构成|细胞比例|cell (?:composition|propor)", q, re.I)
    ):
        return
    return Selection(g, "neut" if NEUT(q) else "gene", origin)


def resolve(q, h):
    if not isinstance(q, str) or not isinstance(h, (list, tuple)):
        return
    history = h[-24:]
    if not any(
        isinstance(t, str) and (NEUT(t) or TERMS(t))
        for t in [q] + [x.get("question") for x in history if isinstance(x, dict)]
    ):
        return
    v = None
    for i, x in enumerate(history, len(h) - len(history)):
        v = (
            advance(x.get("question"), None if x.get("reset") else v, i)
            if isinstance(x, dict)
            else None
        )
    s = advance(q, v, len(h))
    return s if s and s.task != "background" else None


def answer(a, q, h, s, online, emit):
    import molecule292 as mol, ileum362 as raw

    zh = bool(re.search("[一-鿿]", q))
    tr = lambda cn, en: cn if zh else en
    ctx = dict(
        genes=[s.gene] if s.gene else [],
        diseases=["CD"],
        sites=["Ileum"],
        origin=s.origin,
        accessions=["GSE266616"],
        zh=zh,
    )
    site = tr(
        "GSE266616 末端回肠，炎症区减邻近区，11 对。",
        "GSE266616 · Terminal ileum, inflamed minus adjacent, 11 donor pairs. ",
    )
    r = api.query(s.gene) if s.gene else None
    base = r["model"]["url"].split("#")[0] if r else raw.ANCHOR
    records = []

    def push(title, line, hashkey, item):
        url = base + "#" + hashkey
        stats = dict(
            project="GSE266616",
            source_url=raw.GEO,
            donors=11,
            gene=s.gene,
            url=url,
            site="Terminal ileum",
            **item,
        )
        records.append(dict(title=title, kind="Donor pairs", url=url, finding=line, stats=stats))

    detail = ""
    text = ""
    follow = ""
    if s.task == "neut":
        t = next(row for row in api.composition() if row["lineage"] == "Neutrophil")
        detail = tr(
            "中性粒细胞比例平均增加 1.97 个百分点，中位差为 +0.12 个百分点。19 类校正后未达显著。",
            "Neutrophil proportions rose by 1.97 percentage points on average (median change +0.12). The difference did not pass correction across 19 classes. ",
        )
        text = tr(
            "仅 5 对在两侧均观察到中性粒细胞，只有 1 对达到表达分解门槛。",
            "Only 5 pairs had neutrophils on both sides, and just 1 pair met both expression thresholds. ",
        )
        if s.gene:
            text += tr(
                f"无法据此判断中性粒细胞内的表达是否主导 {s.gene} 的区域差异。",
                f"This cannot establish whether the regional difference in {s.gene} is driven by expression within neutrophils. ",
            )
        if (t["both"], t["eligible"]) != (5, 1):
            raise ValueError("Check neutrophil coverage.")
        push(
            tr("中性粒细胞 · 供者比例差", "Neutrophils · change in proportions"),
            detail + f" P {t['p']:.4g} · Holm {t['holm']:.4g}",
            "proportions368",
            dict(t, unit="percentage points", family="19 observed classes, Holm"),
        )
    elif not r:
        t = api.summary()
        text = tr(
            "整体细胞组成的配对检验 P = 0.148。观察到的 19 个大类均未通过 Holm 校正。",
            "The paired global test for cell composition gave P = 0.148. None of the 19 observed classes passed Holm correction. ",
        )
        push(
            tr("细胞比例 · 11 对", "Cell proportions · 11 pairs"),
            tr(
                "304 / 2,048 种区域交换达到观察统计量。",
                "304 of 2,048 swaps met or exceeded the observed statistic.",
            ),
            "proportions368",
            {
                k: t[k]
                for k in ["global_p", "global_count", "permutations", "observed_lineages", "holm05"]
            },
        )
    if r and r["status"] == "tested":
        vals = {
            k: r[k]
            for k in [
                "total",
                "composition",
                "within",
                "sparse",
                "one_sided",
                "sensitive_composition",
                "sensitive_within",
                "unit",
                "panel_tested",
                "composition_p",
                "within_p",
                "composition_holm",
                "within_holm",
            ]
        }
        numbers = [
            f"{r[k]:+.3g}" for k in ["total", "composition", "within", "one_sided", "sparse"]
        ]
        total, comp, within, one, few = numbers
        desc = tr(
            f"{s.gene} 每细胞每万计数的平均差为 {total}。比例变化 {comp}，谱系内表达变化 {within}，单侧观察 {one}，双侧稀少 {few}。",
            f"{s.gene} changed by {total} counts per 10,000 per cell. Composition {comp}, within-class expression {within}, one-sided observations {one}, sparse pairs {few}. ",
        )
        if s.task != "neut":
            text = desc
            if r["composition"] * r["within"] < 0:
                text += tr(
                    "两个可分解分量方向相反。", "The two resolved components have opposite signs. "
                )
            follow = tr("中性粒细胞的配对支持够吗？", "Are there enough neutrophil pairs?")
        push(
            tr("11 对 · 组成与表达", "11 pairs · composition and expression"),
            desc,
            "components368",
            vals,
        )
        m = r["model"]
        push(
            tr("原始配对模型", "Paired pseudobulk"),
            f"log₂FC {m['effect']:.3g} · P {m['p']:.3g} · BH q {m['q']:.3g}",
            "regional362",
            {k: m[k] for k in ["effect", "p", "q", "genes", "method", "adjustment", "scale"]},
        )
    elif r:
        missing = tr(
            f"{s.gene} 未进入配对模型，没有可用的表达分解。",
            f"{s.gene} was not tested in the paired model. No expression components are available. ",
        )
        text += missing
        push(
            tr("配对检验范围", "Paired test coverage"),
            missing,
            "regional362",
            dict(reason=r["reason"]),
        )
    detail_text = text + site
    if detail:
        detail_text = text + detail + site
    return mol.answer(
        a,
        q,
        h,
        ctx,
        "paired lineage contributions",
        368,
        online,
        emit,
        detail_text,
        records,
        follow=follow,
        extra={
            "pieces368": dict(gene=s.gene, task=s.task, status=r["status"] if r else "proportions")
        },
    )


def install(a):
    current = a.run
    if getattr(current, "_pieces368", False):
        return

    @wraps(current)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            s = resolve(question, history)
            if s:
                return answer(a, question, history, s, online, emit)
        return current(question, online, emit, history, chart)

    run._pieces368 = True
    a.run = run


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import explain368\nexplain368.install(assistant65)\n" + at)


from .build import build
