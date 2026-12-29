"""Only unambiguous symbol and human skin scopes survive a conversation turn."""

import re
from space336 import route as base

SPECIES = base.rx(
    r"小鼠|大鼠|鼠源|鼠类|鼠模型|鼠皮肤|斑马鱼|猕猴|猴子|动物|非人|家兔|兔子|犬类|猪皮|"
    r"\b(?:mouse|mice|murine|rat|rats|rattus|rodents?|mus musculus|zebrafish|fruit flies?|"
    r"monkeys?|macaques?|non[- ]?human|xenografts?|canine|pig|pigs|porcine|rabbit|animals?)\b"
)
OTHER = base.rx(
    r"湿疹|白癜风|脓疱|痤疮|红斑狼疮|荨麻疹|关节炎滑膜|肿瘤|癌|批次效应|成纤维|内皮|"
    r"\b(?:vitiligo|eczema|acne|lupus|cancer|tumou?rs?|fibroblasts?|batch effects?|lesion area)\b"
)
WORD = re.compile(r"(?<![A-Za-z0-9_.-])[A-Za-z0-9][A-Za-z0-9_.-]*(?![A-Za-z0-9_.-])")
EXPLICIT = re.compile(
    r"(?:基因|标志物|换成|换为|改看|改成|符号|查看|\bgene|\bmarker|\bsymbol|\bswitch to|\bchange to)\s*[:：]?\s*$",
    re.I,
)
STOP = frozenset("CAT CTRL KIT SET SHE WAS MET REST BAD MAX CAN TNF-ALPHA".split())
UNNAMED = re.compile(r"^(?:[A-Z][A-Z0-9.-]{1,48}[0-9][A-Z0-9.-]*|[A-Z]{3,24})$")
REPLACE = base.rx(
    r"换成|换为|改成|改为|改看|switch(?: the (?:gene|marker))? to|change(?: the (?:gene|marker))? to"
)
ALIAS = re.compile(r"(?i)(?<![a-z0-9])S100A8\s*(?:/|和|与|、|and)\s*A9(?![a-z0-9])")
PLURAL = base.rx(
    r"两个研究|两个队列|跨研究|其他队列|另一个队列|两个数据集|跨队列|both (?:studies|cohorts)"
)


def tokens(q, catalog):
    """Match the full stored symbol, including dots and hyphens."""
    genes = {}
    unknown = []

    def match(m):
        raw = m[0].rstrip(".")
        upper = raw.upper()
        explicit = EXPLICIT.search(q[: m.start()])
        # SRA1, GSE1, SRP9 and PIGS are also valid genes. In ambiguous
        # contexts require the user to explicitly label them as genes.
        if not explicit and (base.DATA.fullmatch(raw) or SPECIES(raw)):
            return m[0]
        if (upper in catalog.symbols or upper in base.GENES) and (
            upper not in STOP or raw == upper or explicit
        ):
            genes[upper] = None
            return " "
        if (
            upper not in base.SAFE
            and not base.DATA.fullmatch(raw)
            and (
                (UNNAMED.fullmatch(raw) and len(raw) <= 64)
                or (explicit and any(k.isdigit() for k in raw) and raw[0].isalpha())
            )
        ):
            unknown.append(upper)
        return m[0]

    remaining = WORD.sub(match, q)
    return tuple(genes), remaining, unknown


def choose(q, prior, catalog):
    if not isinstance(q, str) or not 1 <= len(q) <= 256 or base.RESET(q):
        return
    if not prior and not (base.CONTEXT(q) or base.DATA.search(q)):
        return
    from research68 import blocked

    if blocked(q):
        return
    q = ALIAS.sub("S100A8 S100A9", q)
    genes, remaining, unknown = tokens(q, catalog)
    if (
        SPECIES(remaining)
        or base.BLOCK(remaining)
        or base.OTHER(remaining)
        or OTHER(remaining)
        or catalog.other_disease(remaining)
    ):
        return
    ids = tuple(dict.fromkeys(k.upper() for k in base.DATA.findall(remaining)))
    if any(k not in base.PROJECTS for k in ids):
        return
    if not prior and not ids and not base.CONTEXT(q):
        return
    invalid = next((name for name in catalog.invalid if name in q.upper()), None)
    # This is one stored feature, never two independent genes.
    if invalid:
        if (
            ids or prior or (base.CONTEXT(q) and any(base.rx(x[2])(q) for x in base.DX.values()))
        ) and not base.BLOCK(q):
            return base.Request((), "", (), (), "default", needs="format")
        return
    dxs = [dx for dx, (_, _, pat) in base.DX.items() if base.rx(pat)(remaining)]
    if len(dxs) > 1 or (not prior and not ids and not dxs):
        return
    if unknown:
        if (
            len(unknown) == 1
            and not genes
            and (prior or ids or dxs)
            and (
                EXPLICIT.search(q[: q.upper().find(unknown[0])])
                or (base.CONTEXT(q) and (base.DETECTION(q) or base.MORAN(q)))
            )
        ):
            return base.Request((), "", (), (), "default", needs="unmatched")
        return
    if any(x.upper() not in base.SAFE for x in base.MARKER.findall(base.DATA.sub(" ", remaining))):
        return
    if not genes and REPLACE(q) and not (dxs or ids or base.DETECTION(q) or base.MORAN(q)):
        return
    if not genes or all(g in base.GENES for g in genes):
        return base.choose(q, prior)
    # Dynamic markers take the same study and metric rules as S336, without
    # mutating any global symbol table or performing a second free-text lookup.
    detect, moran, donor = (
        bool(base.DETECTION(remaining)),
        bool(base.MORAN(remaining)),
        bool(base.DONOR(remaining)),
    )
    if not prior and ids and not (base.CONTEXT(remaining) or dxs or donor or detect or moran):
        return
    dx = dxs[0] if dxs else prior.disease if prior else ""
    if len(genes) > 2:
        return base.Request(ids, dx, (), (), "default", needs="shorten")
    if not dx:
        pending = (
            ("detection", "moran")
            if detect and moran
            else ("detection",)
            if detect
            else ("moran",)
            if moran
            else ()
        )
        return base.Request(
            ids, "", genes, pending, "donors" if donor else "default", needs="disease"
        )
    if len(ids) > 1:
        active = ids
    elif base.CROSS(remaining) or PLURAL(remaining) or (ids and prior and base.COMBINE(remaining)):
        active = base.PROJECTS
    elif ids:
        active = ids
    elif prior and prior.projects and (not dxs or dx == prior.disease or not prior.disease):
        active = prior.projects
    else:
        active = base.COVER[dx]
    if any(p not in base.COVER[dx] for p in active):
        return base.Request(active, dx, genes, (), "default", needs="coverage")
    if base.BOTH(remaining) or (detect and moran):
        metrics = ("detection", "moran")
    elif detect or moran:
        metrics = ("detection",) if detect else ("moran",)
    elif prior and prior.metrics and not (ids and dxs):
        metrics = prior.metrics
    else:
        metrics = ("detection", "moran")
    level = (
        "sections"
        if base.SECTIONS(remaining)
        else "donors"
        if donor and not (detect or moran or base.BOTH(remaining))
        else "default"
    )
    return base.Request(active, dx, genes, metrics, level, bool(base.INFERENCE(remaining)))


def resolve(q, history, catalog):
    cur = None
    start = 0
    for i, turn in enumerate(history[-24:], max(0, len(history) - 24) + 1):
        if not isinstance(turn, dict):
            cur = None
            continue
        if turn.get("reset"):
            cur = None
        if cur is None:
            start = i
        cur = choose(turn.get("question", ""), cur, catalog)
        if cur and cur.needs in ("unmatched", "format"):
            cur = None
    return choose(q, cur, catalog), start if cur else 0
