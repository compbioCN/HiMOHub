"""Require explicit shared-alias choices on Home, Gene and S387 arrays."""

from pathlib import Path
from functools import wraps
from urllib.parse import quote
import json
from aliases373 import DASH
from arrayalias387 import GROUPS, DISPLAY

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
SOURCE = (D / "choices.json").read_text().strip()
TABLE = json.loads(SOURCE)
CHOICES = TABLE["terms"]
LABELS = TABLE["labels"]


def choices(word):
    return [
        dict(
            label=g,
            meta=LABELS[g][0]
            + " · "
            + str(260 - TABLE["states"][g].count("0"))
            + "/260 projects measured",
            url="/gene?gene=" + quote(g, safe=""),
        )
        for g in CHOICES[word]
    ]


def install(release):
    before = release.search
    if getattr(before, "_choices390", False):
        return
    if CHOICES.keys() & {g.upper() for g in release.gene} or not LABELS.keys() <= release.gene:
        raise ValueError("Review the current native symbol and alias registry.")
    for word, symbols in CHOICES.items():
        if symbols != [DISPLAY.get(g, g) for g in GROUPS[word]]:
            raise ValueError("Refresh shared aliases with the array registry.")

    @wraps(before)
    def search(q):
        if isinstance(q, str) and len(q) <= 55:
            key = " ".join(q.translate(DASH).upper().split())
            if key in CHOICES:
                return choices(key)
        return before(q)

    search._choices390 = True
    release.search = search


def server_patch(src, once):
    marker = "class Handler30(v29.Handler29):"
    return once(src, marker, "import unialias390\nunialias390.install(release69)\n" + marker)


def one(s, a, b):
    if s.count(a) != 1:
        raise ValueError(("S390 browser anchor", a[:60], s.count(a)))
    return s.replace(a, b)


def catalog(s):
    start = s.index("function resolve373(value){")
    end = s.index("function options373(group,word){", start)
    s = s[:start] + (D / "choices.js").read_text().replace("/* LOOKUP390 */", SOURCE) + s[end:]
    tag = "function options373(group,word){"
    s = one(s, tag, tag + "\n if(group.conflict390)return conflictRows390(group)")
    tag = "function symbolList86(value){"
    s = one(s, tag, tag + "\n if(resolve373(value))return ''")
    tag = " function suggest(){"
    s = one(s, tag, (D / "home.js").read_text() + tag)
    tag = "   if(mode==='gene'&&group373(q))return display(options373(group373(q),q))"
    s = one(
        s,
        tag,
        "   const choice390=mode==='gene'&&home390(q)\n   if(choice390)return display390(choice390,q,false)",
    )
    tag = "   const duo377=mode==='gene'&&pair377(v)"
    s = one(
        s,
        tag,
        "   const choice390=mode==='gene'&&home390(v)\n   if(choice390){t.focus();return display390(choice390,v,true)}\n"
        + tag,
    )
    tag = "if(known||mode==='gene'&&(list170(q)||option377(pair377(q))))"
    s = one(
        s,
        tag,
        "if(known||mode==='gene'&&(Array.isArray(home390(q))||list170(q)||option377(pair377(q))))",
    )
    tag = "   const studies=identifiers79(v)"
    s = one(s, tag, "   if(resolve373(v)){t.focus();display([ask377(v)]);return}\n" + tag)
    return s


def gene(s):
    tag = " function show373(){"
    s = one(s, tag, (D / "picker.js").read_text() + tag)
    tag = "   const title=group.kind==='alias'?parts[j]:group.title"
    s = one(s, tag, "   if(group.conflict390)return pickShared390(request)\n" + tag)
    return s.replace(
        "picker373.querySelector('button')?.focus()",
        "picker373.querySelector('button:enabled')?.focus()",
    )


def chip(s):
    labels = json.dumps(
        dict(terms=CHOICES, labels=LABELS), ensure_ascii=False, separators=(",", ":")
    )
    tag = "const terms387="
    s = one(s, tag, "const sharedChip390=" + labels + "\n" + tag)
    tag = "  const available=candidates.filter(s=>measured.includes(s))"
    return one(s, tag, (D / "chip.js").read_text() + tag)


def build(out, *, assets=None):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    inputs = dict(assets or {})
    inputs.setdefault("catalog.js", ROOT / "HiMOHub_step378/public/catalog.js")
    inputs.setdefault("main.js", ROOT / "HiMOHub_step385/public/main.js")
    if "bk31.js" not in inputs:
        import arrayalias387

        inputs.update(
            arrayalias387.build(out, assets={"bk31.js": ROOT / "HiMOHub_step384/public/bk31.js"})
        )
    result = {}
    for name, patch in [("catalog.js", catalog), ("main.js", gene), ("bk31.js", chip)]:
        text = patch(Path(inputs[name]).read_text())
        result[name] = out / name
        result[name].write_text(text)
    return result
