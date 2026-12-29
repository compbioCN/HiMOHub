"""Canonicalize the three exact slash-delimited class labels in offline donor questions."""

import re

# Keep standalone monocytes, macrophages and explicit comparisons on their own route.
TERMS = (
    ("Monocytes / macrophages", r"单核细胞\s*[/／]\s*巨噬细胞", r"monocytes\s*[/／]\s*macrophages"),
    (
        "Plasma cells / plasmablasts",
        r"浆细胞\s*[/／]\s*浆母细胞",
        r"plasma\s+cells\s*[/／]\s*plasmablasts",
    ),
    (
        "Platelets / megakaryocytes",
        r"血小板\s*[/／]\s*巨核细胞",
        r"platelets\s*[/／]\s*megakaryocytes",
    ),
)
LABELS = tuple(
    (name, re.compile("(?:" + cn + r"|(?<![a-z0-9_])" + en + r"(?![a-z0-9_]))", re.I))
    for name, cn, en in TERMS
)
WANTED = re.compile(
    r"对照|参照|上调|升高|下调|降低|哪些疾病|哪种疾病|供者|\b(?:higher|lower|controls?|donors?|upregulated|downregulated|diseases)\b",
    re.I,
)
EXCLUDE = re.compile(
    r"比值|比例|占比|分别|各自|两种细胞|两类细胞|细胞间|两者之间|共表达|细胞通讯|空间|亚群|亚型|拟时序|治疗方案|文献|(?:^|\b)(?:ratios?|fractions?|proportions?|subtypes?|subclusters?|coexpression|spatial|separately|respectively|between|literature)\b",
    re.I,
)
PREFIX = re.compile(r"(?:[+＋−]|阳性|阴性|肺泡|组织驻留|非|CD\d+|resident|alveolar)\s*$", re.I)


def normalize(text):
    if not isinstance(text, str) or len(text) > 300 or not ("/" in text or "／" in text):
        return text
    # Existing choice labels carry the exact chart state from the previous turn.
    # Keep this command unchanged so the local choice resolver can verify it.
    if text.startswith("查看") and " · " in text:
        return text
    if not WANTED.search(text) or EXCLUDE.search(text):
        return text
    matches = [(label, m) for label, rx in LABELS for m in rx.finditer(text)]
    if len(matches) != 1:
        return text
    label, match = matches[0]
    prefix = text[: match.start()]
    suffix = text[match.end() :]
    if PREFIX.search(prefix) or re.search(r"[/／]\s*$", prefix) or re.match(r"\s*[/／]", suffix):
        return text
    # Preserve Chinese syntax. Prevent concatenation with adjacent ASCII gene names.
    prefix += " " if re.search(r"[A-Za-z0-9_\-]$", prefix) else ""
    suffix = (" " if re.match(r"[A-Za-z0-9_\-]", suffix) else "") + suffix
    return prefix + label + suffix


def install(agent):
    if getattr(agent, "_terms119", False):
        return agent
    previous = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            question = normalize(question)
            # Reconstruct only the public query, leaving the caller's conversation unchanged.
            edits = None
            for i, row in enumerate(history):
                if not isinstance(row, dict):
                    continue
                original = row.get("question")
                changed = normalize(original)
                if changed != original:
                    if edits is None:
                        edits = list(history)
                    edits[i] = dict(row, question=changed)
            if edits is not None:
                history = edits
        return previous(question, online, emit, history, chart)

    agent.run = run
    agent._terms119 = True
    return agent
