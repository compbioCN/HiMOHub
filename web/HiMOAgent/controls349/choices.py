"""Only bounded responses to the two verified same-matrix ambiguities in S300."""

import re
from typing import NamedTuple
from research68 import blocked
from estimable344 import language
import subset307 as sub
import molecule292 as mol


class Arm(NamedTuple):
    project: str
    dx: str
    case: str
    ref: str
    zh: str
    en: str
    control: str


ARMS = {
    "external": Arm(
        "GSE75890",
        "AtD",
        "Extrinsic atopic dermatitis",
        "Healthy",
        "外源性特应性皮炎与健康对照",
        "Extrinsic AD vs healthy",
        "healthy",
    ),
    "internal": Arm(
        "GSE75890",
        "AtD",
        "Intrinsic atopic dermatitis",
        "Healthy",
        "内源性特应性皮炎与健康对照",
        "Intrinsic AD vs healthy",
        "healthy",
    ),
    "healthy": Arm(
        "GSE55235",
        "RA",
        "rheumatoid arthritis",
        "healthy control",
        "类风湿关节炎与健康对照",
        "RA vs healthy",
        "healthy",
    ),
    "oa": Arm(
        "GSE55235",
        "RA",
        "RA",
        "osteoarthritis",
        "类风湿关节炎与骨关节炎对照",
        "RA vs osteoarthritis",
        "OA",
    ),
}
SCOPE = {"GSE55235": ("RA", "Synovium"), "GSE75890": ("AtD", "Skin")}


def trim(q):
    return q.strip(" \t\n,，.。?!？！")


def prompt(arm, zh):
    return arm.project + " · " + (arm.zh if zh else arm.case + " vs " + arm.ref)


def pattern(en, cn):
    return re.compile(
        r"(?:(?:only|show|show only|use|switch to|change to|switch back to|go back to|keep) )?(?:"
        + en
        + r")(?: only| instead)?|(?:只看|改看|看|换到|换成|切换到|改为|改成|切换为|改回|换回|仅看|只要|选择|选)?(?:"
        + cn
        + r")(?:呢)?",
        re.I,
    )


AD = pattern(
    r"(?P<en>extrinsic|intrinsic)(?: (?:AD|atopic dermatitis))?(?: (?:vs\.?|versus) healthy(?: controls?)?)?",
    r"(?P<cn>内源|外源)性?(?:特应性皮炎|组)?(?:与健康对照)?",
)
ALL = pattern(
    r"both (?:AD subtypes|atopic dermatitis subtypes|intrinsic and extrinsic AD)",
    r"两种(?:特应性皮炎|皮炎亚型)|内源性和外源性(?:特应性皮炎)?(?:都看)?",
)
SELECT = pattern(
    r"(?:the )?(?:two|available) (?:arms|comparisons|contrasts)",
    r"(?:两个|两组|可选的)(?:比较|对照组)",
)
RA = pattern(
    r"(?:RA (?:vs\.?|versus) )?(?P<en>OA|osteoarthritis|healthy)(?: controls?)?",
    r"(?P<cn>健康|骨关节炎)(?:对照|组|对照组)?",
)
TRIGGER = re.compile(
    r"GSE(?:75890|55235)|(?:内|外)源|intrinsic|extrinsic|AD subtypes|atopic dermatitis subtypes|两种|两个|两组|可选的|\b(?:two|available)\b",
    re.I,
)


def select(q):
    if (
        not isinstance(q, str)
        or len(q) > 130
        or not TRIGGER.search(q)
        or blocked(q)
        or sub.RESET(q)
        or sub.BLOCK(q)
    ):
        return
    z = trim(q)
    for code, arm in ARMS.items():
        if z.casefold() in (prompt(arm, False).casefold(), prompt(arm, True).casefold()):
            return code
    if m := AD.fullmatch(z):
        return (
            "internal" if str(m["en"]).lower() == "intrinsic" or m["cn"] == "内源" else "external"
        )
    if ALL.fullmatch(z):
        return "all"
    if SELECT.fullmatch(z):
        return "list"


def control(q):
    m = RA.fullmatch(trim(q))
    if m:
        return "healthy" if str(m["en"]).lower() == "healthy" or m["cn"] == "健康" else "oa"


def trace(q, h):
    """A new topic, disease, accession or explicit 'both' clears the AD subtype."""
    current = select(q)
    if current:
        return current
    for item in [dict(question=q), *reversed(h[-24:])]:
        text = item["question"]
        if item.get("reset") or sub.RESET(text):
            break
        picked = select(text)
        if picked:
            if picked in ("internal", "external"):
                return picked
            if picked in ("healthy", "oa") and language.request(q):
                return picked
            return
        if sub.ACCESSION.search(text) or sub.STUDIES(text) or sub.t3.ALL(text):
            break
        if re.search(
            "银屑病|特应性皮炎|psoriasis|atopic dermatitis|(?<![A-Za-z])(?:AtD|PsO)(?![A-Za-z])",
            text,
            re.I,
        ):
            break
        if mol.RNA(text) and not sub.BULK(text):
            break


def evidence(q, h):
    if language.request(q):
        return True
    if not language.PROJECT.fullmatch(trim(q)):
        return False
    return bool(h and not h[-1].get("reset") and language.request(h[-1]["question"]))
