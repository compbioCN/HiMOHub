"""Recover only complete, single-class follow-ups in the common donor-screen switch."""

import re
import free86
import strata104
from terms119 import LABELS

# Unlike a full screen, the short form previously failed for "只看 T 细胞".
LABELS122 = (
    ("T cells", re.compile(r"T\s*(?:淋巴\s*)?细胞", re.I)),
    ("B cells", re.compile(r"B\s*(?:淋巴\s*)?细胞", re.I)),
    ("Natural killer cells", re.compile(r"NK\s*细胞", re.I)),
    *LABELS,
)


def install(agent):
    previous = strata104.switch
    if getattr(previous, "_follow122", False):
        return agent

    def switch(a, question):
        result = previous(a, question)
        # Preserve recognized commands and any mixed or qualified requests.
        if not result or "error" not in result:
            return result
        change = strata104.CHANGE.fullmatch(free86.normalize(question).strip(" ?？。!."))
        if change:
            label = re.sub(r"^(?:in |for |在)", "", change[1].strip(), flags=re.I).strip()
            for cell, pattern in LABELS122:
                if pattern.fullmatch(label):
                    return dict(cell=cell, level="class")
        return result

    switch._follow122 = True
    strata104.switch = switch
    return agent
