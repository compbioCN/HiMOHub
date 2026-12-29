import csv, re
from pathlib import Path

book = {
    d["signature"]: d
    for d in csv.DictReader((Path(__file__).parent / "names.tsv").open(), delimiter="\t")
}


def expand(s):
    if not isinstance(s, str):
        return s
    for old, new in [
        ("IFI44L family", "Interferon response"),
        ("CXCL8 family", "Immediate early inflammatory response"),
        ("S100A12 family", "S100 inflammatory response"),
        ("COL1A2 family", "Complement and matrix remodeling"),
        ("PF048 program", "Lymphatic endothelial identity"),
        ("PF030 family", "RFLNB-associated epithelial identity"),
        ("PF004 family", "Interferon response"),
        ("PF001 family", "Immediate early inflammatory response"),
    ]:
        s = s.replace(old, new)
    return re.sub("PF[0-9]{3}", lambda m: book[m[0]]["name"] if m[0] in book else m[0], s)


abbr = {
    1: "Early",
    2: "Gut",
    3: "Ig",
    4: "IFN",
    6: "Cycle",
    7: "Stress",
    11: "S100",
    14: "ECM",
    16: "IL1R2",
    19: "CHI3L1",
    26: "L1TD1",
    30: "RFLNB",
    34: "IGF1",
    48: "LEC",
}


def short(s):
    for old, new in [
        ("PF048 program", "Lymphatic EC"),
        ("PF030 q < 0.05", "RFLNB q < 0.05"),
        ("CD PF007", "CD stress"),
        ("Gingival PF001", "Gingival response"),
        ("CXCL8 family", "Early response"),
        ("TOP2A family", "Cell cycle"),
        ("COL1A2 family", "C1q and ECM"),
        ("S100A12 family", "S100 response"),
        ("IL1R2 family", "IL1R2 response"),
        ("Residual CD3D family", "Residual cytotoxicity"),
        ("IFI44L score", "IFN score"),
    ]:
        s = s.replace(old, new)
    for old, new in [
        ("Paired SK1 trajectories", "Skin score trajectories"),
        ("SK1 response", "Skin response"),
        ("SK1 rank", "Skin rank"),
        ("Week 12 SK1", "Week 12 skin"),
        ("Week 52 SK1", "Week 52 skin"),
        ("Ileal Epi29", "Epithelial score"),
        ("Myeloid Epi29", "Myeloid cells"),
        ("Epithelial Epi29", "Epithelial cells"),
        ("CD Epi29", "CD epithelia"),
        ("UC Epi29", "UC epithelia"),
        ("Blood IFN", "Blood IFN (10)"),
        ("Ileal IFN", "Ileal IFN (10)"),
        ("SCGB1D2 family", "Gland secretion"),
        ("TOP2A in NL", "Cycle in NL"),
        ("S100A12 in NL", "S100 in NL"),
        ("GADD45B family", "Cell stress"),
        ("CD stress", "CD epi stress"),
    ]:
        s = s.replace(old, new)
    s = {"Epi29": "Epi score", "SK1": "Skin"}.get(s, s)
    return re.sub("PF([0-9]{3})", lambda m: abbr.get(int(m[1]), book[m[0]]["short"]), s)


def clean(fig):
    from matplotlib.text import Text
    from matplotlib.ticker import FixedLocator

    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            if isinstance(axis.get_major_locator(), FixedLocator):
                v = [l.get_text() for l in axis.get_ticklabels()]
                u = list(map(short, v))
                if v != u:
                    axis.set_ticklabels(u)
    for t in fig.findobj(Text):
        s = t.get_text()
        if short(s) != s:
            t.set_text(short(s))
