from pathlib import Path
import os, sys, csv, gzip, json, itertools, sqlite3, hashlib, math
from collections import defaultdict, Counter
import numpy as np
from scipy.stats import false_discovery_control, t, beta, binomtest

here = Path(__file__).resolve().parent
os.chdir(here)
prev = Path("../../bulk_contrasts/therapy")
program_transfer = Path("../../program_transfer")
work = Path(os.environ.get("TXWORK", "work"))
new = "--cohort_inventory" in sys.argv
out = Path(".")


def read(f):
    with (gzip.open if str(f).endswith(".gz") else open)(f, "rt", newline="") as h:
        yield from csv.DictReader(h, delimiter="\t")


def save(f, a):
    path = Path("mp_" + f) if new else Path(f)
    with (gzip.open if f.endswith(".gz") else open)(path, "wt", newline="") as h:
        g = iter(a)
        v = next(g)
        w = csv.DictWriter(h, v.keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(v)
        w.writerows(g)


def group(a, *keys):
    d = defaultdict(list)
    for x in a:
        d[tuple(x[k] for k in keys)].append(x)
    return d


def bh(a, p="p", q="q", n=0):
    u = [x for x in a if x.get(p, "") != ""]
    for x in a:
        x[q] = ""
    if u:
        v = [float(x[p]) for x in u] + [1.0] * max(0, n - len(u))
        for x, z in zip(u, false_discovery_control(v)):
            x[q] = float(z)


def test(a, b=None):
    a = np.array(a)
    n = len(a)
    assert n >= 3 and np.isfinite(a).all()
    if b is None:
        effect = a.mean()
        se = a.std(ddof=1) / np.sqrt(n)
        df = n - 1
        leave = (a.sum() - a) / (n - 1)
    else:
        b = np.array(b)
        m = len(b)
        assert m >= 3 and np.isfinite(b).all()
        effect = a.mean() - b.mean()
        z = a.var(ddof=1) / n
        v = b.var(ddof=1) / m
        se = np.sqrt(z + v)
        df = (z + v) ** 2 / (z * z / (n - 1) + v * v / (m - 1)) if se > 1e-10 else 1
        leave = np.r_[(a.sum() - a) / (n - 1) - b.mean(), a.mean() - (b.sum() - b) / (m - 1)]
    hw = se * t.ppf(0.975, df)
    return dict(
        effect=effect,
        se=se,
        lo=effect - hw,
        hi=effect + hw,
        p=2 * t.sf(abs(effect) / se, df) if se > 1.0e-10 else 1.0,
        loo_min=min(leave),
        loo_max=max(leave),
    )


if new:
    G = {a["program"]: a["top30"].split("|") for a in read(Path("../atlas/programs.tsv"))}
else:
    G = {a["program"]: a["top30"].split("|") for a in read(program_transfer / "atlas/programs.tsv")}
    G.update({a["program"]: a["panel"].split(",") for a in read(program_transfer / "skin/programs.tsv")})
    assert len(G) == 57
assert all(len(g) == len(set(g)) and len(g) >= 10 for g in G.values())
M = {r["model"]: r for r in read(prev / "models.tsv")}
m = group(read("members.tsv"), "model")
pl = dict(
    A16="A15",
    A258="A259",
    A834="A833",
    A852="A853",
    A1073="A1074",
    A1109="A1110",
    B32="B30",
    B33="B31",
    B101="B99",
    B103="B99",
    A489="A488",
)
derm = "137218 268958 201827 117239 69967 178228".split()
extras = ["D" + k for k in derm] + ["X" + k for k in "A833 A852 A823 A1001 B99".split()]
conn = sqlite3.connect(
    "file:../../source_registry/source_registry.sqlite?mode=ro&immutable=1", uri=True
)
conn.row_factory = sqlite3.Row


def meta(k):
    return {
        z["sample_id"]: dict(z)
        for z in conn.execute("select * from geo_samples where project=?", (M[k]["project"],))
    }


def readrank(k):
    f = work / (k + ".rank.tsv")
    A = work / (k + ".npy")
    B = work / (k + ".json")
    if not (A.exists() and B.exists() and B.stat().st_mtime >= f.stat().st_mtime):
        with f.open() as h:
            cols = next(h).strip().split("\t")[1:]
            genes = []
            data = []
            for z in h:
                g, _, s = z.partition("\t")
                genes.append(g)
                data.append(np.fromstring(s, dtype=float, sep="\t"))
        x = np.stack(data)
        assert (
            x.shape == (len(genes), len(cols))
            and np.isfinite(x).all()
            and abs(x.mean(0) - 50).max() < 1e-6
        ), k
        assert len(set(cols)) == len(cols) and len(set(genes)) == len(genes), k
        np.save(A, x)
        B.write_text(json.dumps([genes, cols]))
    genes, cols = json.loads(B.read_text())
    return genes, cols, np.load(A, mmap_mode="r")


def score(k):
    genes, cols, x = readrank(k)
    d = {g: i for i, g in enumerate(genes)}
    v = {}
    coverage = []
    for p, gg in G.items():
        present = [g for g in gg if g in d]
        valid = len(present) >= len(gg) * 0.8
        coverage.append(
            dict(
                model=k,
                program=p,
                universe=len(genes),
                defined=len(gg),
                mapped=len(present),
                usable=int(valid),
                missing="|".join(g for g in gg if g not in d),
            )
        )
        if valid:
            v[p] = x[[d[g] for g in present]].mean(0)
    return cols, v, coverage


if __name__ == "__main__":
    for k in [*M, *extras]:
        if not (work / (k + ".rank.tsv")).exists():
            print(k, "missing", flush=True)
            continue
        g, c, x = readrank(k)
        print(k, len(g), len(c), flush=True)
