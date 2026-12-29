"""Keep skin sampling site contrasts distinct from follow-up in donor evidence."""

from dataclasses import dataclass, replace
from functools import wraps
import re


def rx(pattern):
    return re.compile(pattern, re.I)


SKIN = rx(
    r"非皮损|非病损|非病灶(?:皮肤|皮损)|未受累皮肤|无皮损(?:区|皮肤)|\b(?:non[- ‐‑–]?lesional|uninvolved skin)\b"
)
BASE = rx(
    r"基线|治疗前(?!后)|用药前(?!后)|\b(?:baseline|pretreatment|pre-treatment|before treatment)\b"
)
POST = rx(
    r"治疗后|用药后|治疗前后|用药前后|随访|\b(?:post[- ]?(?:treatment|therapy)|after (?:treatment|therapy)|follow[- ]?up)\b"
)
SWITCH = rx(
    r"治疗前后|用药前后|(?:较|对|比|与|和)基线|基线(?:与|和|对比)|\b(?:before and after|pre[- ]?(?:vs|and|to|/)\s*post|vs\.? baseline|versus baseline|with baseline|to baseline|from baseline)\b"
)
NEXT_BASE = rx(
    r"^(?:at |only |what about |how about |那|只看|仅看)?(?:baseline|pretreatment|基线|治疗前)(?:呢|吗)?[ ？?!.。]*$"
)
BARE = rx(
    r"^(?:(?:at |on |第)?(?:\d+\s*(?:天|日|周|个月|月|days?|weeks?|months?)|(?:day|week|month|[dwm])\s*\d+)|(?:un)?paired(?: donors?)?|(?:非|不)?配对|after treatment|治疗后|用药后|post[- ]?treatment)(?:呢|吗)?[ ？?!.。]*$"
)
GENE = rx(
    r"^(?:is |was )?([a-z][a-z0-9-]{1,24})(?: (?:higher|lower|upregulated|downregulated)|\s*(?:是否)?(?:上调|下调|升高|降低)吗?)?[ ？?!.。]*$"
)
ADJ = rx(
    r"邻近|相邻|毗邻|邻接|周围|\b(?:adjacent|adjacency|adjoining|nearby|surrounding|perilesional)\b"
)
STRICT = rx(
    r"仅限|必须|只要明确|确认|明确标注|\b(?:confirmed|strictly|only|only verified|documented|explicitly)\b"
)
COMPARE = rx(
    r"更高|更低|升高|降低|比较|差异|相比|对比|\b(?:compare[ds]?|higher|lower|different|difference|versus|vs|than)\b"
)
INTERVAL = rx(
    r"(?:第|治疗|用药)[一二两三四五六七八九十百]+(?:天|日|周|月|个月)|\b(?:day|week|month)[ -]?(?:one|two|three|seven|fourteen)\b"
)
EXTERNAL = rx(
    r"健康|正常(?:人|皮肤|对照)|独立对照|\b(?:healthy|normal skin|independent controls?|study controls?)\b"
)


def install(agent):
    """Call once after query routing. Keep all model IDs, links and estimates unchanged."""
    import agent70 as mod

    if getattr(mod, "_scope121", False):
        return agent
    parse0, match0, summary0 = mod.parse, mod.relevant, mod.summarize

    @dataclass(frozen=True)
    class Skin(mod.Plan):
        later121: bool = False
        external121: bool = False
        nearby121: bool = False
        strict121: bool = False

    def parse(q, prev=mod.Plan()):
        c = parse0(q, prev)
        explicit = bool(SKIN.search(q))
        prior = isinstance(prev, Skin)
        if not explicit:
            if (
                not prior
                or POST.search(q)
                and c.kind == "therapy"
                or c.drugs
                or c.unknown
                or c.kind not in ("lesion", "pair", "therapy")
            ):
                return c
            if SWITCH.search(q):
                if c.kind == "lesion" and prev.later121 and BASE.search(q):
                    return replace(c, kind="therapy", times=prev.times)
                return c
            if c.kind == "therapy" and not c.times and not POST.search(q):
                return c
        # A time alone refines the site comparison. Explicitly switching to a
        # baseline-vs-follow-up test keeps the ordinary treatment handler.
        q = re.sub("不要(?:治疗后|用药后|随访)", " ", q)
        normalized = re.sub(
            r"(?<=\d)[-‐‑–](?=days?|weeks?|months?)|(?<=day)[-‐‑–](?=\d)|(?<=week)[-‐‑–](?=\d)|(?<=month)[-‐‑–](?=\d)",
            " ",
            q,
            flags=re.I,
        )
        times = mod.visits(normalized)
        baseline = bool(BASE.search(q) or times and all(n == 0 for _, n in times))
        later = bool(
            any(n > 0 for _, n in times)
            or POST.search(q)
            or INTERVAL.search(q)
            or c.drugs
            and not baseline
        )
        if prior and not times and not baseline and not later and not explicit:
            times, later = prev.times, prev.later121
        keep = prior and not explicit
        adjacent = bool(ADJ.search(q) or keep and prev.nearby121)
        fields = {k: getattr(c, k) for k in mod.Plan.__dataclass_fields__}
        fields.update(kind="lesion", times=times, pair=c.pair or (prev.pair if keep else 0))
        return Skin(
            **fields,
            later121=later,
            external121=bool(EXTERNAL.search(q) or keep and prev.external121),
            nearby121=adjacent,
            strict121=bool(adjacent and (STRICT.search(q) or keep and prev.strict121)),
        )

    def match(a, p, c, r):
        if not isinstance(c, Skin):
            return match0(a, p, c, r)
        # The only reviewed lesion/non-lesion models have both arms at baseline.
        # Do not infer adjacency, other visits or healthy status from study titles.
        if c.later121 or c.strict121:
            return False
        if c.external121 and (not getattr(p, "origin79", False) or COMPARE.search(p.message69)):
            return False
        if (r["category"], r["site"], r["case"], r["ref"]) != (
            "activity",
            "Skin",
            "Baseline · Lesional",
            "Baseline · Non-lesional",
        ):
            return False
        if c.drugs and mod.THERAPIES.get(mod.accession(r)) not in c.drugs:
            return False
        return match0(a, p, c, r)

    def summarize(a, q, p, c, records):
        out = summary0(a, q, p, c, records)
        if not isinstance(c, Skin) or c.unknown:
            return out
        tr = lambda en, zh: zh if p["zh"] else en
        if records:
            if c.nearby121:
                out["answer"] += tr(" ", "") + tr(
                    "The donor models document within-patient pairing. Proximity of the skin sites is unspecified.",
                    "模型记录了患者内配对，未标注两处皮肤是否相邻。",
                )
            return out
        if c.external121:
            out["answer"] = tr(
                "No donor model directly compares non-lesional skin with the requested controls. Non-lesional skin in the paired models comes from patients.",
                "没有直接比较非皮损皮肤与所要求对照组的供者模型。配对模型中的非皮损皮肤来自患者本人。",
            )
        elif c.strict121:
            out["answer"] = tr(
                "No registered skin contrast confirms that the two sampling sites were adjacent.",
                "现有皮肤比较未明确记录两处取材是否相邻。",
            )
        elif c.later121:
            out["answer"] = tr(
                "No donor model compares lesional and non-lesional skin at the requested follow-up.",
                "现有供者模型没有在所问随访时间比较皮损与非皮损皮肤。",
            )
            # Show only the available design, never substitute its effects or
            # cite it as evidence for the unsupported comparison.
            base = replace(c, later121=False, times=())
            studies = {r["project"] for r in mod.catalog() if match(a, p, base, r)}
            if studies:
                out["answer"] += tr(" ", "") + tr(
                    "The paired skin-site comparison is available at baseline.",
                    "可以查看基线皮损与非皮损配对比较。",
                )
                therapy = mod.Plan(
                    kind="therapy",
                    drugs=c.drugs,
                    times=c.times,
                    pair=c.pair,
                    sites=c.sites,
                    classes=c.classes,
                )
                alternatives = sorted(
                    {
                        mod.accession(r)
                        for r in mod.catalog()
                        if r["project"] in studies
                        and r["ref"] == "Lesional · Baseline"
                        and r["case"].startswith("Lesional · ")
                        and match0(a, p, therapy, r)
                    }
                )
                if alternatives and not INTERVAL.search(q):
                    out["answer"] += tr(" ", "") + tr(
                        ", ".join(alternatives)
                        + " compares lesional skin at follow-up with baseline lesional skin."
                        if len(alternatives) == 1
                        else ", ".join(alternatives)
                        + " compare lesional skin at follow-up with baseline lesional skin.",
                        "、".join(alternatives) + " 的随访比较以同一患者的基线皮损为参照。",
                    )
        return out

    run0 = agent.run

    def carry(q):
        if mod.FOLLOW.search(q):
            return q
        text = q.strip()
        gene = GENE.fullmatch(text)
        if (
            NEXT_BASE.fullmatch(text)
            or BARE.fullmatch(text)
            or gene
            and agent.route(gene[1].upper())["genes"] == [gene[1].upper()]
        ):
            return "只看" + q if re.search("[一-鿿]", q) else "What about " + q
        return q

    @wraps(run0)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None and history and isinstance(question, str):
            local = list(history)
            scoped = False
            for i in range(max(0, len(local) - 8), len(local)):
                turn = local[i]
                text = turn.get("question", "") if isinstance(turn, dict) else ""
                if not isinstance(text, str) or not text:
                    scoped = False
                    continue
                if turn.get("reset"):
                    scoped = False
                if SKIN.search(text):
                    scoped = True
                elif scoped:
                    revised = carry(text)
                    if revised != text:
                        local[i] = dict(turn, question=revised)
                    if (
                        SWITCH.search(text)
                        or mod.CONTROL.search(text)
                        or not mod.FOLLOW.search(revised)
                    ):
                        scoped = False
            if scoped:
                history = local
                question = carry(question)
        return run0(question, online=online, emit=emit, history=history, chart=chart)

    agent.run = run
    mod.parse, mod.relevant, mod.summarize = parse, match, summarize
    mod._scope121 = True
    return agent
