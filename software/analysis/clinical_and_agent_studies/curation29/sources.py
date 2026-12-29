import fitz, re, sys, json, csv, os, hashlib, itertools
from pathlib import Path
from collections import defaultdict, Counter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
A = ROOT / "cellular_landscape"
V = ROOT / "response_endotypes"
P = (
    A / "release/HiMOHub_supp27.pdf",
    V / "release/HiMOHub_focus28.pdf",
    V / "release/HiMOHub_extended28.pdf",
    V / "release/HiMOHub_main28.pdf",
)
docs = [fitz.open(f) for f in P]
allplates = {}
src = {}
for f, d in zip(P, docs):
    assert len(d.get_toc()) == len(d)
    for lvl, bookmark, no in d.get_toc():
        k = bookmark.split()[0]
        assert k not in allplates
        allplates[k] = d[no - 1]
        src[k] = (f, no)


def spans(p):
    return [
        s
        for b in p.get_text("dict", flags=fitz.TEXTFLAGS_DICT & ~fitz.TEXT_PRESERVE_IMAGES)[
            "blocks"
        ]
        for l in b.get("lines", [])
        for s in l["spans"]
        if s["text"].strip()
    ]


def metric(p):
    a = spans(p)
    fonts = set(s["font"] for s in a)
    sizes = [round(s["size"], 1) for s in a]
    colors = set(s["color"] for s in a)
    return (
        ",".join(sorted(fonts)),
        min(sizes),
        max(sizes),
        len(colors - {0}),
        " ".join(s["text"] for s in a if re.match(r"^[A-Z]$", s["text"]) and s["size"] > 12),
    )


if __name__ == "__main__":
    for k, p in allplates.items():
        if not sys.argv[1:] or k in sys.argv[1:]:
            print(k, *metric(p))
            if sys.argv[1:]:
                print(" ".join(p.get_text().split())[:920])
