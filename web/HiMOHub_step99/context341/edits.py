"""Translate only bounded editing operations to the existing public RNA grammar."""

import re
from typing import NamedTuple

import subset307 as sub
from research68 import blocked


class Edit(NamedTuple):
    text: str
    skin: str = ""
    healthy: bool = False
    site: str = ""
    explain: bool = False


def rx(pattern):
    return re.compile(pattern, re.I | re.ASCII)


# S307 interprets strict inequalities. Keep its cut range and test family.
METRIC = rx(
    r"(?:how many(?: (?:studies|comparisons|results|tests|contrasts))?(?: (?:pass|meet|passed|met))?(?: (?:the|at|with))?|(?:再|改|只)?(?:看|按|用|改用|换成)|what about|switch to|use|check)\s*(?P<crit>(?:BH\s*q|q|(?:raw\s+|原始)?p|FDR)\s*(?:值)?\s*(?:<|＜|below|小于|低于)\s*0?\.\d{1,6})(?:[，, ]*(?:呢|有几项|有多少项|几项通过|还有多少项|还剩几项|时有几项))?"
)
CONTROL = rx(
    r"(?:(?:在)?(?:这|同一)(?:个|项)?(?:项目|研究)(?:中|里)?[,， ]*|(?:in |for )?(?:this|the same) (?:study|project)[, ]*)?(?:改回|换回|改用|只看|切换为|switch back to |back to |use |switch to )(?P<c>健康(?:人|组)?|骨关节炎|healthy|osteoarthritis|OA)\s*(?:作|为|作为)?(?:对照(?:组)?|controls?)(?: again| instead)?"
)
SYMBOL = rx(
    r"(?:换回|改回|重新看|切回|back to|switch back to|go back to)\s*([a-z][a-z0-9_-]{1,36})(?:呢)?"
)
MISSING = rx(
    r"(?:没有|无|缺少|缺失)(?:检验值|统计量|检验结果|结果|[Pq]值)(?:就|是否|是不是|是)?(?:表示|说明|意味着|代表)(?:这个基因)?(?:没表达|没有表达|表达量?(?:为|是)?(?:零|0))吗?|(?:does |is )?(?:no |missing |a missing |an unavailable )(?:test|p value|p-value|result|test result)(?: mean| imply| the same as)? (?:no expression|zero expression|zero|that expression is zero)"
)
DX = r"(?:psoriasis|atopic dermatitis|PsO|AtD|银屑病|特应性皮炎)"
GSE = r"GSE[0-9]{3,10}"
SKIN = rx(
    rf"(?:(?:switch|change) to |what about |换成|改成|换到|切换到)(?P<dx>{DX})[.。，,！!？? ]*(?:(?:keep|use|only|stay with|仍然只看|只看|继续看|仍看|保留)\s*(?P<id>{GSE}))?(?P<ref>\s*(?:and|with) (?:the )?(?:same )?healthy controls?|[，, ]*(?:仍然|继续|仍)?(?:用|和|与)?(?:相同的)?健康对照)?"
)
SKIN_PROJECT = rx(
    rf"(?:现在)?(?:只看|仅看|仅保留|只保留|show only|only|keep only)\s*(?P<id>{GSE})\s*(?:的|in |for )\s*(?P<dx>{DX})"
)
SITES = {
    "唾液腺": "Salivary gland",
    "涎腺": "Salivary gland",
    "salivary gland": "Salivary gland",
    "salivary glands": "Salivary gland",
    "气道上皮": "Airway epithelium",
    "airway epithelium": "Airway epithelium",
    "结肠": "Colon",
    "colon": "Colon",
    "皮肤": "Skin",
    "skin": "Skin",
    "滑膜": "Synovium",
    "synovium": "Synovium",
    "牙龈": "Gingiva",
    "gingiva": "Gingiva",
}
SITE = "|".join(SITES)
PROJECT = rx(
    rf"(?:在)?(?P<id>{GSE})\s*(?:里|中)?\s*(?:也有|有|能看|能查到|是否有|有没有)(?:这个|同样的|这一|相同的|这个基因的)?(?P<t>{SITE})(?:的)?(?:比较|结果|数据|证据|对比)吗?"
)
PROJECT_EN = rx(
    rf"does (?P<id>{GSE}) (?:also )?(?:have|include|show|support|contain) (?:the |this )?(?:same )?(?P<t>{SITE}) (?:comparison|result|evidence|data|contrast)"
)


def parse(q):
    if not isinstance(q, str) or len(q) > 144:
        return
    x = q.strip(" \t\n.,!。？！?，")
    if not x or sub.RESET(x) or sub.BLOCK(x) or blocked(q):
        return
    if m := METRIC.fullmatch(x):
        if sub.CRIT.fullmatch(m["crit"]):
            return Edit(m["crit"])
    if m := CONTROL.fullmatch(x):
        return Edit(
            "healthy controls only"
            if m["c"].lower().startswith(("健康", "healthy"))
            else "OA controls only"
        )
    if m := SYMBOL.fullmatch(x):
        return Edit("What about " + m[1] + "?")
    if MISSING.fullmatch(x):
        return Edit("Which group is higher?", explain=True)
    if m := SKIN.fullmatch(x) or SKIN_PROJECT.fullmatch(x):
        dx = "PsO" if m["dx"].lower() in ("pso", "psoriasis", "银屑病") else "AtD"
        return Edit(
            "Only " + m["id"].upper() if m["id"] else "Which group is higher?",
            skin=dx,
            healthy=bool(m.groupdict().get("ref")),
        )
    if m := PROJECT.fullmatch(x) or PROJECT_EN.fullmatch(x):
        return Edit("Only " + m["id"].upper(), site=SITES[m["t"].lower()])
