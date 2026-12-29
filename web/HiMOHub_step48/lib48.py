from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
import sys, csv, json, os
import numpy as np

W = Path(__file__).resolve().parent
R = W.parent
F = R / "HiMOHub_step47"
E = F / "extra47/release"
D = R / "HiMOHub_step46"
A = W / "audit"


def read(f):
    return json.loads(Path(f).read_text())


def table(f):
    with Path(f).open() as g:
        return list(csv.DictReader(g, delimiter="\t"))


def save(f, rows):
    rows = list(rows)
    if not rows:
        return
    with open(f, "w") as g:
        w = csv.DictWriter(g, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(f, d):
    Path(f).write_text(json.dumps(d, ensure_ascii=False, indent=2, allow_nan=False))


def server():
    sys.path.insert(0, str(R / "HiMOHub_step30/portal31"))
    import server31

    return server31
