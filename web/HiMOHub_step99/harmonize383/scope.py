"""Reconstruct the two explicitly paired studies from the public scope only."""

from dataclasses import dataclass
from compare379 import scope as pair
from donors358 import scope as d
import re


@dataclass(frozen=True)
class State:
    scope: str = "all"
    criterion: str = "both"
    support: str = "all"
    direction: str = "all"
    origin: int = 0
    active: bool = True


def interpret(q, last, i):
    if not isinstance(q, str) or not 0 < len(q) <= 240:
        return
    if d.RESET.match(q):
        last = None
        q = d.RESET.sub("", q)
    ids = {s.upper() for s in d.IDs.findall(q)}
    if (
        ids - {"GSE134809", "GSE266616"}
        or pair.BAD(q)
        or pair.SCOPE(q)
        or pair.LIB(q)
        or any(f(q) for dx, f in d.D.items() if dx != "CD")
    ):
        return

    def test(s):
        return bool(re.search(s, q, re.I))

    anchored = len(ids) == 2 or (
        d.T["Ileum"](q) and (pair.CROSS(q) or test("两.*(?:数据集|区域比较)|two paired"))
    )
    if not (anchored or last):
        return
    if test(
        r"病例|患者与|显著性差异检验|健康|样本量|合并|总体效应|治疗|风险|平均|meta.anal|pool|donor.level count|overall effect|missing donors|<\s*(?!0?\.05(?:\D|$))\d"
    ):
        return
    scrub = d.IDs.sub(" ", q)
    ignored = {
        "DEGS",
        "GEO",
        "RESECTION",
        "GSE",
        "P",
        "Q",
        "BH",
        "FDR",
        "GEO",
        "V2",
        "RNA",
        "TSV",
        "DE",
        "LOG2FC",
        "HCA",
        "BH-Q",
        "P-VALUE",
        "Q-VALUE",
        "RAW",
        "SC",
        "GENES",
        "GENE",
    }
    if any(
        x.upper() not in d.SKIP | ignored and (x.isupper() or any(t.isdigit() for t in x))
        for term in d.TOK.findall(scrub)
        if (x := term.rstrip("."))
    ):
        return
    from research68 import blocked

    if blocked(q):
        return
    opp = test("反向|相反|不一致|opposite|discordant|disagree")
    same = not opp and test("同向|一致|相同方向|same direction|concordan|agree|shared")
    primary = test(
        "104|切除.*(?:过|校正|显著)|GSE134809.{0,10}(?:过|校正|显著|的 ?BH|hits|discoveries|significant)|resection (?:hits|discoveries)"
    )
    full = test("全部基因|所有基因|全表|全范围|全部重来|full index|all genes|reset filters")
    if not last or not last.active or full:
        last = State()
    base = "primary_q" if primary else last.scope
    sens = test("敏感性|两个变体|两种重算|sensitivity|both variants")
    missing = test("缺测|缺失检验|缺少检验|未检验|missing (?:a )?test|not tested")
    bh = test(r"BH|校正|FDR|(?<![A-Za-z])q(?![A-Za-z])")
    raw = test(r"原始\s*P|名义|nominal|raw p|(?<![a-z])p(?:\s*[<＜]|值|均|都|过)")
    up = test("都升高|均升高|共同上调|both higher|both up")
    down = test("都降低|均降低|共同下调|both lower|both down")
    if up and down:
        return
    if not (
        opp
        or same
        or primary
        or sens
        or missing
        or up
        or down
        or full
        or test(
            "多少基因|多少个基因|哪些基因|how many genes|which genes|both tested|均有检验|都检验"
        )
        or bh
        or raw
    ):
        if anchored:
            return State(active=False)
        return
    if (bh or raw) and not (
        primary or sens or test("两|都|均|各自|共同|both|each|across") or last != State()
    ):
        return
    if ids == {"GSE266616"} and not anchored and not sens:
        return
    if ids == {"GSE134809"} and not (primary or sens):
        return
    switch = test(
        "两项研究|两个研究|两项都|两边|两个队列|两个回肠|两项均|两个项目|both stud|both cohort|across stud|in each study"
    )
    if missing and sens:
        return State(base, "all", "missing", "all", i)
    if missing:
        return State(base, "missing", "all", "all", i)
    if primary and not (switch and (raw or bh)) and not (opp or same or sens):
        return State(base, origin=i)
    crit = "opposite" if opp else "same" if same or up or down else "both"
    if not (full or primary or sens or raw or bh) and test(
        "其中|只看|只要|仅看|里面|of those|only|among them|within these"
    ):
        if last.criterion in ("p", "q", "both_p", "both_q", "opposite_p", "opposite_q") and (
            same or opp or up or down
        ):
            method = last.criterion[-1]
            return State(
                base,
                ("opposite_" if opp else "") + method,
                last.support,
                "up" if up else "down" if down else "all",
                i,
            )
    if raw or bh and not (sens and not switch or primary and not switch):
        if not (opp or same or up or down) and not sens:
            crit = (
                "opposite"
                if last.criterion in ("opposite", "opposite_p")
                else "same"
                if last.criterion in ("same", "p", "q")
                else "both"
            )
        if crit == "both" and not sens:
            # Scope answers for both P or q must include opposite signs as well.
            crit = "both_p" if raw else "both_q"
        else:
            crit = (
                ("opposite_p" if raw else "opposite_q")
                if crit == "opposite"
                else "p"
                if raw
                else "q"
            )
    elif sens and not (same or opp):
        crit = last.criterion
    support = (
        "q" if sens and (bh or test("支持|稳健|复现|support|robust")) else "same" if sens else "all"
    )
    return State(base, crit, support, "up" if up else "down" if down else "all", i)


def resolve(q, h):
    if not isinstance(q, str) or len(q) > 240 or not isinstance(h, (tuple, list)):
        return
    h = h[-24:]
    texts = [t.get("question") for t in h if isinstance(t, dict)] + [q]
    if not any(
        isinstance(t, str) and len(t) <= 240 and ("GSE134809" in t.upper() or d.T["Ileum"](t))
        for t in texts
    ):
        return
    last = None
    for i, t in enumerate(h):
        if not isinstance(t, dict):
            last = None
            continue
        text = t.get("question")
        if t.get("reset"):
            last = None
        state = interpret(text, last, i)
        if not state and isinstance(text, str) and len(text) <= 240:
            seed = pair.step(text, None, i)
            if seed and seed.new and seed.task in ("compare", "scope"):
                state = State(active=False)
        last = state
    state = interpret(q, last, len(h))
    if state and state.active:
        return state
    if last and last.active:
        item = pair.step(q, pair.State("", "scope", 0, True), len(h))
        if item and (item.gene or pair.SCOPE(q) or pair.LIB(q)):
            return item
