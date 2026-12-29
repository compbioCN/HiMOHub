"""Scope optional matrix actions to exact, existing public S300 comparisons."""

from functools import lru_cache
from typing import NamedTuple
import re
import controls349
import rnaeffects300 as db
from estimable344 import language


class Action(NamedTuple):
    project: str
    dx: str
    case: str
    ref: str
    control: str
    code: str

    @property
    def pair(self):
        # The button shows the exact arms. For a study with one eligible
        # comparison, a plain accession suffices in the submitted question.
        if not self.code:
            return self.project
        return self.project + " · " + self.case + " vs " + self.ref

    def prompt(self, gene, zh):
        return ("查看表达值 " if zh else "Show values for ") + gene + " · " + self.pair


@lru_cache(maxsize=1)
def catalog():
    out = {}
    for r in db.R._catalog()[2]:
        signature = r["project"], r["disease"], r["case"], r["ref"], r["control"]
        code = next(
            (
                k
                for k, a in controls349.choices.ARMS.items()
                if (a.project, a.dx, a.case, a.ref, a.control) == signature
            ),
            "",
        )
        item = Action(*signature, code)
        if item.pair in out:
            raise ValueError("Duplicate action in the matrix catalog.")
        out[item.pair] = item
    return out


ACTION = re.compile(
    r"(?:查看表达值|Show values for) ([A-Za-z0-9_.-]{1,60}) · (GSE[0-9]{3,10}(?: · .{1,94})?)"
)
MENU = re.compile(
    r"(?:选择|列出|查看|显示|可选|有哪些|可以选择)(?:一下|可选的|有哪些)?(?:矩阵|表达矩阵|可选矩阵|候选矩阵|矩阵列表|研究矩阵)(?:有哪些|呢)?|(?:which|show|list|choose|select)(?: the)?(?: available| study| expression)? (?:matrix|matrices|study matrices|expression matrices)(?: can I (?:choose|select)| are available)?",
    re.I,
)
SWITCH = re.compile(
    r"(?:换一(?:张|个)|换个|重新选择|重新选|换另一(?:张|个))(?:表达矩阵|矩阵|研究|项目)|(?:查看|显示|列出)(?:所有|全部)(?:表达)?矩阵|(?:show|list)(?: me)? all (?:study |expression )?matrices|(?:switch|change|choose another|select another|switch to another) (?:matrix|study|project)",
    re.I,
)


def candidate(q):
    if not isinstance(q, str) or len(q) > 180 or " · GSE" not in q:
        return
    m = ACTION.fullmatch(q)
    if m and (item := catalog().get(m[2])):
        return item, m[1]


def switch(q):
    return isinstance(q, str) and len(q) <= 84 and bool(SWITCH.fullmatch(q.strip(" .。？！!?")))


def menu(q):
    return (
        switch(q)
        or isinstance(q, str)
        and len(q) <= 84
        and bool(MENU.fullmatch(q.strip(" .。？！!?")))
    )


def requested(q):
    return menu(q) or language.request(q)


def action(row):
    key = row["project"] + " · " + row["case"] + " vs " + row["ref"]
    return catalog()[key] if key in catalog() else catalog()[row["project"]]


def available(s):
    gene, dx, site = s["genes"][0], s["diseases"][0], s["sites"][0]
    result = db.lookup(gene, dx, site, "any" if s["control"] == "both" else s["control"])
    return [
        r
        for r in result["rows"]
        if r["kind"] in ("array", "bulk")
        and r["status"] == "measured"
        and (not s["only"] or r["project"] in s["only"])
        and r["project"] not in s["exclude"]
        and (s["control"] != "both" or r["control"] in ("healthy", "OA"))
        and (not s["kind"] or r["kind"] == s["kind"])
        and (not s["donors"] or r["test_unit"] == "donors")
    ]


def button(r, zh):
    item = action(r)
    n, m = r["n1"], r["n2"]
    case, ref = r["case"], r["ref"]
    if item.code and zh:
        pair = controls349.choices.ARMS[item.code].zh
    else:
        pair = case + " vs " + ref
    text = item.project + " · " + pair + " · "
    if r["test_unit"] == "donors":
        a, b = (r["test_n1"], r["test_n2"]) if r["effect_status"] == "tested" else (None, None)
        if a and b:
            text += f"{a} vs {b} " + ("位供者，" if zh else "donors, ")
    text += f"{n} vs {m} " + ("份测量" if zh else "measurements")
    if r["effect_status"] != "tested":
        text += " · 无可用检验" if zh else " · No test"
    return dict(
        label=text,
        prompt=item.prompt(r["gene"], zh),
        population="matrix352-" + item.project + "-" + (item.code or "single"),
    )
