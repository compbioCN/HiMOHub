import os, sys, csv, gzip, sqlite3, hashlib, re, json, math, itertools, collections
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
from scipy.stats import false_discovery_control as bh, rankdata, t, hypergeom

M = Path(__file__).resolve().parent
os.chdir(M)
root = M.parent.parent
A = root / "study_atlas" / "multi"
B = root / "shared_controls" / "multi"
F = root / "study_harmonization"
D = root / "assay_comparisons"
S = root / "bulk_contrasts"
Q = root / "program_transfer"
db = sqlite3.connect((F / "HiMOHub_atlas.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
db.row_factory = sqlite3.Row


def rows(f):
    with (gzip.open if str(f).endswith(".gz") else open)(f, "rt", newline="") as x:
        yield from csv.DictReader(x, delimiter="\t")


def save(f, a, fields=None):
    it = iter(a)
    r = next(it, None)
    keys = fields or list(r)
    with (gzip.open if str(f).endswith(".gz") else open)(f, "wt", newline="") as x:
        w = csv.DictWriter(x, fieldnames=keys, delimiter="\t", lineterminator="\n")
        w.writeheader()
        if r is not None:
            w.writerow(r)
        w.writerows(it)


def group(seq, key):
    x = defaultdict(list)
    for z in seq:
        x[z[key]].append(z)
    return x


def adjust(seq, key="p", new="q"):
    a = []
    for r in seq:
        r[new] = ""
        if r[key] != "":
            a.append(r)
    if a:
        for z, v in zip(a, bh([float(r[key]) for r in a])):
            z[new] = v


def write(f, seq):
    save(dest / (f + ".tsv"), seq)


def read(f):
    return list(rows(dest / (f + ".tsv")))


def digest(f):
    with open(f, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


v7 = "--new" in sys.argv
dest = M / ("expanded" if v7 else "frozen")
dest.mkdir(exist_ok=True)
programs = {}
if v7:
    for z in rows(M.parent / "atlas/programs.tsv"):
        programs[z["program"]] = z["top30"].split("|")
else:
    for z in rows(Q / "atlas/programs.tsv"):
        programs[z["program"]] = z["top30"].split("|")
    for z in rows(Q / "skin/programs.tsv"):
        programs[z["program"]] = z["panel"].split(",")
assert programs and all(len(set(v)) == len(v) >= 10 for v in programs.values())
G = set(sum(programs.values(), []))
ref = list(rows(root / "discovery_cohort/design/gene_reference.tsv"))
ss = {r["Symbol"] for r in ref if r["Symbol"]}
ens = {r["EnsemblGeneID"]: r["Symbol"] for r in ref if r["EnsemblGeneID"] and r["Symbol"]}


def symbol(x):
    return x if x in ss else ens.get(x.split(".")[0], "")


phase = {
    r["id"]: dict(r)
    for r in db.execute(
        "SELECT * FROM comparison WHERE category='multi' AND modality IN ('spatial_RNA','SomaScan','Olink','MS_LFQ','MS_SRM','MS_proteome','flow','CyTOF')"
    )
}
d34 = {
    r["contrast"]: r
    for r in rows(D / "report/models.tsv")
    if r["batch"] in ("spatial", "protein", "protein2")
}


def test(Y, Dmat, paired=False):
    if Y.ndim == 1:
        Y = Y[:, None]
    P = np.linalg.pinv(Dmat)
    j = 0 if paired else 1
    b = P @ Y
    v = np.sum(Dmat * P.T, axis=1)
    df = len(Y) - len(P)
    assert np.linalg.matrix_rank(Dmat) == len(P) and max(v) < 0.99999 and df > 0
    E = (Y - Dmat @ b) * P[j, :, None] / (1 - v[:, None])
    se = np.linalg.norm(E, axis=0)
    if paired:
        se = Y.std(0, ddof=1) / np.sqrt(len(Y))
    v = t.ppf(0.975, df) * se
    p = 2 * t.sf(abs(b[j]) / np.maximum(se, 1e-10), df)
    return [
        dict(beta=a, lo=a - d, hi=a + d, p=w, loo_min=a - max(e), loo_max=a - min(e))
        for a, d, w, e in zip(b[j], v, p, E.T)
    ]


def loadmat(f, extra=0):
    with gzip.open(f, "rt") as x:
        names = next(x).rstrip("\r\n").split("\t")[1 + extra :]
        a = [u.rstrip("\r\n").split("\t") for u in x]
    genes = [symbol(v[extra]) or symbol(v[0]) for v in a]
    count = Counter(genes)
    keep = [i for i, z in enumerate(genes) if z and count[z] == 1]
    assert len(names) == len(set(names))
    return names, [genes[i] for i in keep], np.array([a[i][1 + extra :] for i in keep], float).T
