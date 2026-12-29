"""Generate the browser palette from the study marker labels."""

from pathlib import Path
import sys, json, os, zipfile, multiprocessing as mp, io, time, csv, traceback
from PIL import ImageColor as IC
from functools import lru_cache

root = Path(__file__).resolve().parent
W = root.parents[1] / "HiMOHub_step30"
C = root / "cache"
sys.dont_write_bytecode = True
sys.path[:0] = [
    str(p)
    for p in [
        W,
        W.parent / "HiMOHub_step27",
        W / "visual30",
        W / "spatial30",
        W / "spatial31",
        W / "extra31",
    ]
]
from perstudy import service as sc
import legends

PAL = [
    "#726BAE",
    "#C7AED5",
    "#F7DBF0",
    "#EA945A",
    "#60A897",
    "#F5BC6E",
    "#86A667",
    "#276D9F",
    "#6488B9",
    "#ACD48A",
    "#A5AA99",
    "#E5948E",
    "#E05F48",
    "#5D88BF",
    "#78C4D4",
    "#8AB6D6",
]
col = {
    "cell": "#60A897",
    "nucleus": "#726BAE",
    "case": "#E05F48",
    "control": "#8AB6D6",
    "context_only": "#F5BC6E",
    "Female": "#C7AED5",
    "Male": "#6488B9",
    "Not linked": "#A5AA99",
    "Not reported": "#A5AA99",
    "Not classified": "#A5AA99",
    "Not assigned": "#A5AA99",
}
lineage = sc._DISPLAY["classes"]
sub = legends.subtype_colors(sc)


def mappings():
    subs = {a["label"]: sub[a["key"]] for b in sc._DISPLAY["projects"] for a in b["subtypes"]}
    assert len(subs) == 258 and len(lineage) == 33
    m = dict(
        lineage=lineage,
        subtype=sub,
        subtype_label=subs,
        groups=col,
        categorical=PAL,
        expression=["#FFFFFF", "#276D9F"],
    )
    (root / "palette.json").write_text(json.dumps(m, indent=2, ensure_ascii=False))
    with (root / "palette.tsv").open("w") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["field", "key", "label", "color"])
        for l, c in lineage.items():
            w.writerow(["lineage", l, l, c])
        for l, c in subs.items():
            w.writerow(["subtype", l.split(" · ")[-1], l, c])


if __name__ == "__main__":
    mappings()
