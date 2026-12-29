"""Surface missing terms in coordinated, local comparisons. Preserve all studied models."""

import re
from guard89 import guard89
from functools import lru_cache

JOIN = re.compile(r"\band\b|\bor\b|[、和与及或,，/＋+&]", re.I)
# Limit candidates to literal symbols on either side of a conjunction. Do not
# treat QC terms, study IDs, cell labels or free prose as unknown gene names.
WORD = re.compile(r"(?<![A-Za-z0-9_-])[A-Za-z][A-Za-z0-9_-]{1,31}(?![A-Za-z0-9_-])")


def lists(q):
    group = []
    end = 0
    for m in WORD.finditer(q):
        if m.group().lower() in ("and", "or"):
            continue
        gap = q[end : m.start()].strip()
        if group and not (JOIN.fullmatch(gap) or gap.lower() in (", and", ", or")):
            if len(group) > 1:
                yield group
            group = []
        group.append(m.group())
        end = m.end()
    if len(group) > 1:
        yield group


SYMBOL = re.compile(r"[A-Z][A-Z0-9_-]{2,30}")
NON_GENE = re.compile(r"(?:(?:GSE|GSM|GPL|PRJ|SRR|E-MTAB|CD|TH|ILC|PC|UMAP|L)\d+.*|[0-9]+)")
# Explicit named clinical conditions only. Do not guess the boundary of an
# arbitrary phrase. The catalogue remains authoritative if a disease is added.
DX = re.compile(
    r"胰腺导管腺癌|(?:胰腺|结直肠|结肠|胃|肺|肝|乳腺|前列腺|宫颈|卵巢|甲状腺|膀胱|肾|口腔|食管|直肠)癌|白血病|淋巴瘤|黑色素瘤|胶质瘤|新冠(?:肺炎)?|肺结核|\b(?:[a-z]+(?:\s+(?:cell|ductal))?\s+(?:cancer|carcinoma|adenocarcinoma|sarcoma)|leuk[ae]+mia|lymphoma|melanoma|glioma|covid[- ]?19|tuberculosis|PDAC)\b",
    re.I,
)


def terms(agent, q, scope):
    @lru_cache(maxsize=32)
    def route(x):
        return agent.route(x)

    out = []
    if (
        scope.get("diseases")
        and DX.search(q)
        and route(q)["diseases"]
        and not re.search(
            r"排除|不包括|不考虑|\b(?:exclude|without|excluding|not including)\b", q, re.I
        )
    ):
        for m in DX.finditer(q):
            x = m.group()
            if x.lower().split()[0] in ("and", "or", "in", "of", "vs", "with"):
                continue
            if not route(x)["diseases"]:
                out.append(x)
    if scope.get("genes"):
        for group in lists(q):
            for x in group:
                if (
                    not SYMBOL.fullmatch(x)
                    or not any(i.isdigit() for i in x)
                    or x in guard89.SKIP
                    or NON_GENE.fullmatch(x)
                ):
                    continue
                if x in agent.gset or x in agent.b.sym or x in agent.index:
                    continue
                if not any(route(y)["genes"] for y in group if x != y):
                    continue
                p = route(x)
                if not any(
                    p.get(k)
                    for k in (
                        "genes",
                        "diseases",
                        "populations",
                        "accessions",
                        "programs",
                        "probes",
                    )
                ):
                    out.append(x)
    return list(dict.fromkeys(out))


def install(agent):
    if getattr(agent, "_partial91", False):
        return
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        d = old(question, online, emit, history, chart)
        if online or chart is not None or len(question) > 300 or not JOIN.search(question):
            return d
        if (
            not d.get("result", {}).get("answer")
            or not d.get("scope")
            or d.get("memory", {}).get("reset")
        ):
            return d
        if (
            d.get("memory", {}).get("intent") != "donor"
            and not d.get("view71")
            and not any(
                c.get("kind") in ("Donor model", "Matched controls") for c in d.get("records", [])
            )
        ):
            return d
        missing = terms(agent, question, d["scope"])
        if not missing:
            return d
        zh = bool(re.search("[一-鿿]", question))
        intro = (
            "未匹配到" + "、".join(missing) + "。以下结果仅涵盖已匹配项。"
            if zh
            else "No match for " + ", ".join(missing) + ". Results cover matched terms only. "
        )
        return dict(
            d, unmatched91=missing, result=dict(d["result"], answer=intro + d["result"]["answer"])
        )

    agent.run = run
    agent._partial91 = True
