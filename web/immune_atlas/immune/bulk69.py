"""Choose a pair of bulk tests once, then render the conclusion and evidence together."""

from pathlib import Path
from urllib.parse import urlencode
import json
import re

from evidence65 import fmt
from questions68 import bulk_requested, differences
from research68 import ZH, short

# Fig2 source tables, AC | Factor catalogue joined to ABC | Program key by
# short name. The 77 tested IDs come directly from the active evidence release.
UNTESTED = {
    "PF013": "TSIX and LINC02791 expression",
    "PF015": "ALG13-AS1 and ZRANB2-AS1 expression",
    "PF018": "LINC01363 and TSIX expression",
    "PF041": "LINC00457 and LINC02823 expression",
    "PF058": "PTCSC3 and NAA11 expression",
    "PF062": "NPY neuropeptide expression",
    "PF064": "NTNG1 and MIR3659HG expression",
    "PF067": "CLEC2A and LINC02470 expression",
}
LABELS = {
    "上皮应激反应": "Epithelial stress response",
    "干扰素反应": "Interferon response",
    "有丝分裂": "Mitotic cell cycle",
    "热休克应答": "Heat shock response",
    "热休克反应": "Heat shock response",
    "补体和基质重塑": "Complement and matrix remodeling",
    "血管炎症反应": "Vascular inflammatory response",
    "血管炎症程序": "Vascular inflammatory response",
    "上皮应激程序": "Epithelial stress response",
    "细胞应激程序": "Cellular stress response",
    "细胞周期程序": "Mitotic cell cycle",
    "热休克程序": "Heat shock response",
    "ICAM1相关程序": "Vascular inflammatory response",
    "ICAM1-associated program": "Vascular inflammatory response",
    "ICAM1程序": "Vascular inflammatory response",
    "ICAM1 program": "Vascular inflammatory response",
}
CUE = re.compile(r"程序|模块|\b(?:programs?|modules?|signatures?)\b", re.I)
MEMBERS = re.compile(
    r"哪些基因|成员基因|基因集|基因列表|gene list|which genes|genes (?:in|make|are|define|represent)|member genes",
    re.I,
)
UNKNOWN = re.compile(
    r"(?<![a-zA-Z0-9])([A-Z]{2}[a-zA-Z0-9-]*)\s*(?:程序|模块|program\b|module\b|signature\b)"
)
SIDES = re.compile(r"和|与|及|、|,|，|对比|相比|\b(?:and|versus|vs\.?|with|to)\b", re.I)
LOWER = re.compile(
    r"共同下调|均下调|均降低|共同降低|都降低|都下调|lower|down.?regulated|decreased", re.I
)


class ProgramIndex:
    def __init__(self, agent, byprogram=None):
        if byprogram is None:
            data = json.loads(
                (Path(__file__).resolve().parents[1] / "service/programs.json").read_bytes()
            )
            byprogram = {v["name"]: k for k, v in data["programs"].items()}
        self.tested = dict(byprogram)
        self.ids = {**UNTESTED, **{key: name for name, key in self.tested.items()}}
        labels = {name: name for name in agent.programs}
        labels.update({ZH[name]: name for name in agent.programs if name in ZH})
        labels.update(LABELS)
        pieces = []
        for label in sorted(labels, key=len, reverse=True):
            text = re.escape(label).replace(r"\ ", r"\s*")
            if label[0].isascii():
                text = r"(?<![A-Za-z0-9])" + text
            if label[-1].isascii():
                text += r"(?![A-Za-z0-9])"
            pieces.append(text)
        self.labels = {re.sub(r"\s", "", k.lower()): v for k, v in labels.items()}
        self.pattern = re.compile(r"(?<![a-zA-Z0-9])PF\d+(?![a-zA-Z0-9])|" + "|".join(pieces), re.I)
        self.excluded = {k.upper() for k in agent.dx} | {
            "RNA",
            "DNA",
            "ATAC",
            "IBD",
            "IFN",
            "S100",
            "PBMC",
            "BULK",
            "GO",
            "ALL",
            "BH",
            "FDR",
        }

    def extract(self, q):
        """Mask program names before parsing. A name may contain genes or cell types."""
        named, unknown = [], []
        cue = CUE.search(q)

        def mask(m):
            key = re.sub(r"\s", "", m[0].lower())
            if re.fullmatch(r"pf\d+", key):
                name = self.ids.get(key.upper())
                if not name:
                    unknown.append(key.upper())
                    return " "
            else:
                name = self.labels[key]
                # "CST6 and PDLIM3 expression" alone can be a two-gene query.
                if not cue and name.endswith(" expression") and m[0].isascii():
                    return m[0]
            named.append(name)
            return " "

        text = self.pattern.sub(mask, q)
        return text, list(dict.fromkeys(named)), unknown

    def resolve(self, q, old_route):
        text, names, unknown = self.extract(q)
        p = old_route(
            text if not names else text + (" 程序" if re.search("[一-鿿]", q) else " program")
        )
        if names:
            p["programs"] = list(dict.fromkeys(names + p["programs"]))[:3]
        if not p["genes"] and not p["programs"] and p["diseases"]:
            unknown.extend(m[1] for m in UNKNOWN.finditer(q) if m[1].upper() not in self.excluded)
        if re.search(
            r"(?:未知|未命名|虚构|某某)(?:炎症)?程序|(?:unknown|nonsense|nonexistent) program",
            q,
            re.I,
        ):
            unknown.append("该程序" if p["zh"] else "That program")
        p.unknown_program69 = unknown
        p.sites69 = {}
        if len(p["diseases"]) == 2 and len(p.tissues) > 1 and bulk_requested(q, p):
            # Keep an explicit site attached to its disease. In particular,
            # PsO blood + UC colon must not silently select psoriatic skin or UC blood.
            for m in list(SIDES.finditer(text))[:8]:
                parts = [old_route(text[: m.start()]), old_route(text[m.end() :])]
                if all(x["diseases"] == [dx] and x.tissues for x, dx in zip(parts, p["diseases"])):
                    p.sites69 = {x["diseases"][0]: x.tissues for x in parts}
                    break
        return p

    def pair_url(self, rows):
        if len(rows) != 2:
            return None
        x, y = rows
        family = self.tested.get(x["name"])
        if not family or x["name"] != y["name"] or x["dx"] == y["dx"]:
            return None
        return "/program-compare?" + urlencode(
            dict(a=x["dx"], siteA=x["site"], b=y["dx"], siteB=y["site"], program=family)
        )

    def answer(self, agent, q, p, records):
        def t(c, e):
            return c if p["zh"] else e

        def local(n):
            return ZH.get(n, ZH.get(n.lower(), n)) if p["zh"] else n

        def join(seq):
            return t("、", ", ").join(dict.fromkeys(seq))

        def reply(msg, facts=(), suggestion="", more=()):
            facts = list(facts)
            return dict(
                mode="records" if facts else "no_match",
                answer=msg,
                ids=[x["id"] for x in facts],
                evidence=[] if short(q) else facts[:4],
                next="" if short(q) else suggestion,
                follow="",
                more=list(more),
            )

        if p.unknown_program69:
            return reply(
                join(p.unknown_program69)
                + t(
                    " 未匹配到程序。请输入完整程序名或编号。",
                    " did not match a program. Enter the full program name or ID.",
                )
            )
        if not bulk_requested(q, p):
            return
        selected = p["programs"]
        if len(selected) == 1 and MEMBERS.search(q):
            program = next(
                (r for r in records if r["kind"] == "Program" and r["title"] == selected[0]), None
            )
            if program:
                genes = program["genes"]
                title = local(selected[0])
                label = title + ("" if title.endswith("程序") else "程序")
                msg = t(
                    f"{label}包含 {len(genes)} 个基因，包括 {join(genes[:6])}。",
                    f"{title} contains {len(genes)} genes, including {join(genes[:6])}.",
                )
                return reply(
                    msg,
                    [dict(id=program["id"], label=title, text=join(genes[:6]), url=program["url"])],
                    more=genes,
                )
        if any(r["kind"] == "Blood and gut" for r in records) and (
            not selected or selected == ["Interferon response"]
        ):
            return
        contexts = [r for r in records if r["kind"] == "Bulk RNA contexts"]
        # Do not substitute a catalogue-wide or pan-lineage result for a missing disease test.
        missing = [key for key in p["diseases"] if not any(r["key"] == key for r in contexts)]
        missing_labels = join(agent.dx[k]["disease" if p["zh"] else "label"] for k in missing)

        def empty():
            target = join(local(n) for n in selected)
            return (
                (target + " · " if target else "")
                + missing_labels
                + t(
                    "在所选范围内没有对应的组织转录组检验。",
                    " had no matching bulk RNA test in this selection.",
                )
            )

        if not contexts:
            if not selected and len(p["diseases"]) < 2:
                return
            return reply(empty())
        if len(contexts) == 1 and not missing and len(selected) != 1:
            return
        titles = join(r["title"] for r in contexts)

        def fact(r, text, label=None):
            return dict(id=r["id"], label=label or r["title"], text=text, url=r["url"])

        def evidence(rows, opposite=False):
            link = self.pair_url(rows) if not missing else None
            facts = []
            for row, r in zip(rows, contexts, strict=True):
                if opposite:
                    text = " · ".join([local(row["name"]), change(row), f"q = {fmt(row['q'])}"])
                    label = t(r["title"] + " · " + site(row), row["setting"])
                else:
                    text = " · ".join([row["setting"], local(row["name"]), f"q = {fmt(row['q'])}"])
                    label = r["title"]
                f = fact(r, text, label)
                if link:
                    f["url"] = link
                    r["url"] = link
                elif row["name"] in self.tested:
                    f["url"] = "/replication?" + urlencode(dict(tab="catalog", program=row["name"]))
                facts.append(f)
            return facts

        def change(x):
            return t("升高", "higher") if x["direction"] == 1 else t("降低", "lower")

        def site(x):
            s = local(x["site"]).replace("_", " ")
            return s + t("组织", "") if x["site"] not in ("PBMC", "Blood", "Sputum") else s

        def passing(card, sign):
            return [x for x in card["rows"] if x["q"] < 0.05 and x["direction"] == sign]

        compare = len(contexts) == 2 and not missing and differences(q)
        if compare:
            # Retain the agent evidence ranking. Each q is relative to its own study controls.
            pairs = [
                (x, y)
                for sign in (1, -1)
                for x in passing(contexts[0], sign)
                for y in passing(contexts[1], -sign)
                if x["name"] == y["name"]
            ]
            if pairs:
                pairs.sort(
                    key=lambda pair: (
                        pair[0]["site"] != pair[1]["site"],
                        max(x["q"] for x in pair),
                        pair[0]["name"],
                    )
                )
                a, b = pairs[0]
                names = list(dict.fromkeys(x["name"] for x, y in pairs))
                title = local(a["name"])
                msg = t(
                    f"与各自对照相比，{title}在{contexts[0]['title']}{site(a)}中{change(a)}，在{contexts[1]['title']}{site(b)}中{change(b)}。",
                    f"Relative to the respective controls, {title} was {change(a)} in {a['setting']} and {change(b)} in {b['setting']}.",
                )
                if len(names) > 1:
                    same = all(x["site"] == a["site"] and y["site"] == b["site"] for x, y in pairs)
                    scope = (
                        t("在这两种样本中", "in these samples")
                        if same
                        else t("汇总各组织的结果后，", "across the tissues examined")
                    )
                    msg += t(
                        f"{scope}共有 {len(names)} 个程序变化方向相反（两组各自与对照比较，q 均 < 0.05）。",
                        f" In total, {len(names)} programs showed opposite changes {scope} (both q < 0.05).",
                    )
                return reply(
                    msg,
                    evidence((a, b), True),
                    t(
                        "在相同组织和细胞类型中复查，区分疾病差异与取材部位的影响。",
                        "Compare matched tissues and cell types to separate disease and sampling effects.",
                    ),
                    names if len(names) > 1 else (),
                )
        suggestion = t(
            "按同一取材部位复查，再用单细胞数据定位相关谱系。",
            "Match tissues across studies, then check which lineages contribute to the signal.",
        )
        if len(selected) == 1:
            name = selected[0]
            details = []
            for r in contexts:

                def tissue(x):
                    return local(x["site"]) if p["zh"] else x["site"].replace("_", " ")

                up = join(tissue(x) for x in passing(r, 1))
                down = join(tissue(x) for x in passing(r, -1))
                signs = join(
                    filter(
                        None,
                        [
                            t(up + "升高", "higher in " + up) if up else "",
                            t(down + "降低", "lower in " + down) if down else "",
                        ],
                    )
                )
                if signs:
                    details.append(t(r["title"] + "组在" + signs, signs + " (" + r["title"] + ")"))
                else:
                    details.append(
                        t(
                            r["title"] + "组在所检组织中均未通过校正",
                            "no tissue passed correction in " + r["title"],
                        )
                    )
            title = local(name)
            label = title + ("" if title.endswith("程序") else "程序")
            msg = t(
                label + "与各自对照相比，" + "，".join(details) + "。",
                name + " relative to study controls · " + ", and ".join(details) + ".",
            )
            if missing:
                msg += t("", " ") + empty()
            # Use the strongest actual test for this program in each disease, even for null results.
            samples = [
                min((x for x in r["rows"] if x["name"] == name), key=lambda x: x["q"])
                for r in contexts
            ]
            return reply(msg, evidence(samples), suggestion)

        sign = -1 if LOWER.search(q) else 1
        hits = [list(dict.fromkeys(x["name"] for x in passing(r, sign))) for r in contexts]
        names = [] if missing else [n for n in hits[0] if all(n in h for h in hits[1:])]
        if not names:
            if missing:
                msg = empty() + t("无法判断是否共同变化。", " A shared change cannot be assessed.")
            else:
                shared = set.intersection(*({x["name"] for x in r["rows"]} for r in contexts))
                if not shared:
                    msg = t(
                        f"{titles}在所选组织中没有共同检验的程序。",
                        f"No program was tested across all selected tissues in {titles}.",
                    )
                else:
                    trend = t("升高", "increase") if sign == 1 else t("降低", "decrease")
                    msg = t(
                        f"在{titles}的组织转录组比较中，未检出各病种均较对照{trend}的程序（q < 0.05）。",
                        f"No program met the threshold for a shared {trend} across {titles} (q < 0.05).",
                    )
            # Show tested counts only. Unrelated top hits would suggest a paired result.
            facts = []
            for card, h in zip(contexts, hits):
                n = len({x["name"] for x in card["rows"]})
                direction = t("升高", "higher") if sign == 1 else t("降低", "lower")
                facts.append(
                    fact(
                        card,
                        t(
                            f"检验 {n} 个程序，{len(h)} 个在至少一种组织中{direction}",
                            f"{n} programs tested, {len(h)} {direction} in at least one tissue",
                        )
                        + " · q < 0.05",
                    )
                )
        else:
            trend = t("升高", "elevated") if sign == 1 else t("降低", "reduced")
            title = join(local(n) for n in names[:3])
            msg = t(
                f"{titles}的组织转录组中，有 {len(names)} 个程序在各病种中均较各自对照{trend}（q < 0.05），包括{title}。",
                f"{len(names)} programs were {trend} relative to controls in each of {titles} (q < 0.05), including {title}.",
            )
            samples = [
                next(x for x in passing(card, sign) if x["name"] == names[0]) for card in contexts
            ]
            facts = evidence(samples)
        if compare and not missing:
            msg = (
                t(
                    "两病中未发现方向相反且均通过校正的程序。",
                    "No program passed correction in opposite directions in the two diseases. ",
                )
                + msg
            )
        return reply(msg, facts, suggestion, names if len(names) > 3 else ())
