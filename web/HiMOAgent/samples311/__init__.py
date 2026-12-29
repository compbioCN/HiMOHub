"""Attach row-level analysis denominators to public, currently displayed results."""

from functools import wraps
from array import array
from sys import getsizeof
import re

ASK = re.compile(r"""(?ix)(?:
  (?:这里|该基因|这个基因|这些探针|这个探针|它|这项|这行|这一行|每组|两组|这两组|实际|有效|各|分别|参与检验的|纳入的|的|按|有|是|\s){0,10}
  (?:多少(?:位|名|人|个)?(?:人|例|供者|样本|患者|病人|测量|受试者)?|几(?:名|位|个)?(?:人|例|供者|样本|患者|病人|受试者)|(?:样本量|例数|人数|供者数|样本数|n)(?:是多少|多少|呢)?)
 |(?:how\s+many\s+(?:unique\s+|actual\s+|independent\s+)?(?:people|patients|subjects|donors|participants|measurements|samples|pairs)(?:\s+(?:per\s+group|in\s+each\s+group|were\s+(?:tested|included|used)|contributed|for\s+this\s+(?:gene|probe)))?|(?:what(?:'s|\s+(?:are|is))\s+(?:the\s+)?)?(?:actual\s+|effective\s+)?(?:sample\s+sizes?|group\s+sizes?|n)(?:\s+(?:per\s+group|for\s+this\s+(?:gene|probe)))?)
 )[.。!?？ \t]*""")


def counts(rows):
    packed = array("I")
    try:
        for r in rows:
            a, b = r["na"], r["nb"]
            if type(a) is not int or type(b) is not int or min(a, b) < 0:
                return
            packed.append(a)
            packed.append(b)
    except (KeyError, TypeError, OverflowError):
        return
    return packed


def capture(reg):
    import evidence72

    meta, add = reg.matrix_meta, reg.add

    def matrix_meta(query, z):
        m = meta(query, z)
        if m["feature"] in ("gene", "probe") and (
            not m.get("tally", {}).get("token") or m.get("subset")
        ):
            m["_311"] = counts(z["rows"])
        return m

    def store(item):
        values = item.meta.pop("_311", None)
        if (
            values is not None
            and len(values) == 2 * len(item.data)
            and item.size + getsizeof(values) < evidence72.LIMIT
        ):
            item.n311 = values
            item.size += getsizeof(values)
        return add(item)

    reg.matrix_meta = matrix_meta
    reg.add = store


def rows_for(item, g):
    packed = getattr(item, "n311", None)
    if packed is None:
        return []
    names = item.names.split("\n")
    aliases = item.aliases.split("\n") if item.aliases else []
    return [
        (name, packed[2 * i], packed[2 * i + 1])
        for i, name in enumerate(names)
        if name.upper() == g.upper() or aliases and aliases[i].upper() == g.upper()
    ]


def append(d, item, rows, requested):
    rec = d["records"]
    if not rows or [r["title"] for r in rec] != [r[0] for r in rows]:
        return d
    meta = item.meta
    a, b = meta["n1"], meta["n2"]
    zh = d["scope"]["zh"]

    def t(c, e):
        return c if zh else e

    donor = meta["unit"] == "donors"
    units = {
        "donors": "位供者",
        "samples": "份样本",
        "measurements": "份测量",
        "arrays": "张芯片",
        "participants": "位参与者",
    }
    unit = t(units.get(meta["unit"], meta["unit"]), meta["unit"])
    one = t("实际受检", "Tested")

    def count(x, y):
        if meta.get("paired") and x == y:
            return (
                t(f"{x} 位配对供者", f"{x} paired donors")
                if donor
                else t(f"{x} 对观测", f"{x} pairs")
            )
        return t(f"{x} 与 {y} {unit}", f"{x} vs {y} {unit}")

    for r, (_, x, y) in zip(rec, rows):
        r["stats"].update(test_n1=x, test_n2=y, paired=bool(meta.get("paired")))
        r["finding"] += f" · {one} {count(x, y)}"
    for ev, r in zip(d["result"].get("evidence", []), rec):
        ev["text"] = r["finding"]
    g = d["chart"]["feature74"]
    pairs = {(x, y) for _, x, y in rows}
    if len(pairs) == 1:
        x, y = next(iter(pairs))
        label = count(x, y)
        if (x, y) != (a, b):
            label += t(f"（分组总数为 {a} 与 {b}）", f" (group totals {a} vs {b})")
    else:
        label = t("各探针分别为 ", "by probe · ") + ", ".join(
            f"{name} {x}/{y}" for name, x, y in rows[:4]
        )
        if len(rows) > 4:
            label += t(f" 等 {len(rows)} 个探针", f" … {len(rows)} probes")
    lead = t(f"{one} {label}。", f"{one} · {label}.")
    if requested:
        if not donor and meta["unit"] != "participants":
            lead += t(
                " 这些计数不能确定独立受试者人数。",
                " Counts do not establish the number of distinct people.",
            )

        def label(raw):
            return {
                "responder": t("应答者", "responders"),
                "non_responder": t("未应答者", "nonresponders"),
            }.get(raw, raw.replace("_", " "))

        fields = " · ".join(
            [rec[0]["stats"]["project"], g, label(meta["group1"]) + " / " + label(meta["group2"])]
        )
        d["result"]["answer"] = fields + " · " + lead
    elif not d.get("colon310"):
        d["result"]["answer"] += " " + lead
    return d


def install(a, reg):
    if getattr(a, "_samples311", False):
        return
    import focus303

    capture(reg)
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not (
            isinstance(chart, dict)
            and chart.get("kind") == "comparison"
            and chart.get("feature74")
            and isinstance(question, str)
        ):
            return old(question, online, emit, history, chart)
        g = chart["feature74"]
        if not isinstance(g, str) or not focus303.EXACT.fullmatch(g):
            return old(question, online, emit, history, chart)
        x = question.strip()
        if len(x) < 120:
            x = re.sub("^" + re.escape(g) + r"(?![A-Za-z0-9_-])(?:\s+|的)?", "", x, flags=re.I)
        direct = len(x) <= 80 and bool(ASK.fullmatch(x))
        d = None
        if direct and getattr(a, "_colon310", False):
            from colon310 import source

            if source(chart, reg):
                return old(question, online, emit, history, chart)
        if direct:
            prompt = "解释这个结果" if re.search("[一-龥]", question) else "Explain this view."
            d = focus303.answer(reg, prompt, chart, history)
        if not d:
            d = old(question, online, emit, history, chart)
        if not isinstance(d, dict) or not d.get("focus303") or not d.get("records"):
            return d
        item = reg.get(chart["token"])
        if not item:
            return d
        return append(d, item, rows_for(item, g), direct)

    a.run = run
    a._samples311 = True
