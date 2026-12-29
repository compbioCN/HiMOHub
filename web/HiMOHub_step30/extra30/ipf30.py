"""Local precomputation of transplant-free survival in two independent GEO series."""

import os

os.umask(0o077)
from pathlib import Path
import numpy as np, pandas as pd, csv, gzip, json, re, zlib, sqlite3
from scipy.stats import norm
from statsmodels.duration.hazard_regression import PHReg
from survival_core import cox, km, logrank

H = Path(__file__).resolve().parent
D = H / "data5"
S = H / "sources"


def inputs(study):
    head = []
    info = []
    with gzip.open(S / (study + ".txt.gz"), "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                head = next(csv.reader([line], delimiter="\t"))[1:]
            if line.startswith("!Sample_characteristics_ch1"):
                info.append(next(csv.reader([line], delimiter="\t"))[1:])
            if line.startswith("!series_matrix_table_begin"):
                break
        x = pd.read_table(f, index_col=0, comment="!")
    assert len(head) == len(set(head)) == len(x.columns)
    records = []
    for sample in zip(*info, strict=True):
        row = dict(k.split(": ", 1) for k in sample if ": " in k)
        if not "outcome" in row:
            records.append((None, None))
            continue
        t = [
            row[k] for k in ["time to outcome", "time to outcomel", "years to outcome"] if k in row
        ]
        assert len(t) == 1 and row["outcome"] in ["0", "1"]
        records.append((int(row["outcome"]), float(t[0].split(" ")[0])))
    if study == "GSE27957":
        xx = pd.read_table(S / "GSE27957_normalized.txt.gz", index_col=0).iloc[:, 1:]
        assert set(t.split("_")[-1] for t in head) == set(xx.columns)
        xx = xx[[t.split("_")[-1] for t in head]]
        assert (xx > 0).all().all()
        with gzip.open(S / "GPL570.annot.gz", "rt", encoding="utf-8", errors="replace") as f:
            for l in f:
                if l.startswith("!platform_table_begin"):
                    break
            ann = pd.read_table(f, usecols=["ID", "Gene symbol"], comment="!", dtype=str).dropna()
        ann = ann[ann["Gene symbol"].str.match("^[A-Za-z0-9_.-]+$")].set_index("ID")["Gene symbol"]
        x = np.log2(xx).groupby(level=0).median()
    else:
        ann = pd.read_table(H.parents[1] / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
        ann = ann[ann.platform == "GPL6480"].set_index("feature").symbol
    assert ann.index.is_unique and x.index.is_unique
    y = x.groupby(ann.str.upper()).median().T
    keep = np.array([i for i, (e, t) in enumerate(records) if e is not None])
    z = y.iloc[keep]
    event, time = np.array([records[i] for i in keep]).T
    event = event.astype(bool)
    assert len(keep) == (45 if study == "GSE27957" else 75)
    assert event.sum() == (15 if study == "GSE27957" else 43)
    assert np.min(time) > 0 and np.isfinite(z.values).all()
    print(study, x.shape, z.shape, event.sum(), time.min(), time.max(), flush=True)
    return z, time, event


def precompute(study):
    matrix, time, event = inputs(study)
    X = matrix.to_numpy("d")
    genes = list(matrix.columns)
    med = np.median(X, axis=0)
    std = X.std(axis=0)
    Z = (X - X.mean(axis=0)) / np.where(std > 0, std, 1)
    Y = X > med[None, :]
    b, se, p, q, ok = cox(Z, time, event)
    lp, lq, lok = logrank(Y, time, event)
    for sym in ["S100A8", "CD28", "ITK", "LCK", "ICOS"]:
        if sym not in genes:
            continue
        j = genes.index(sym)
        fit = PHReg(time, Z[:, j, None], status=event.astype(int), ties="efron").fit(disp=0)
        assert np.allclose(
            [b[j], se[j], p[j]], [fit.params[0], fit.bse[0], fit.pvalues[0]], rtol=1.0e-6
        )
        print(study, sym, np.exp(b[j]), p[j], q[j], flush=True)
    r = dict(
        study=study,
        people=len(event),
        events=int(event.sum()),
        cox_tests=int(ok.sum()),
        km_tests=int(lok.sum()),
        genes=len(genes),
        followup=float(time.max()),
    )
    print(r)
    target = D / (study + ".tmp")
    with sqlite3.connect(target) as db:
        db.execute("DROP TABLE IF EXISTS summaries")
        db.execute("CREATE TABLE summaries(symbol TEXT PRIMARY KEY, payload BLOB) WITHOUT ROWID")

        def collect():
            for j, sym in enumerate(genes):
                v = dict(gene=sym, median=float(med[j]), cox=None, km=None)
                if ok[j]:
                    h, l, u = np.exp(
                        [b[j], b[j] - norm.ppf(0.975) * se[j], b[j] + norm.ppf(0.975) * se[j]]
                    )
                    v["cox"] = dict(hr=h, low=l, high=u, p=p[j], q=q[j])
                if lok[j]:
                    v["km"] = dict(
                        p=lp[j],
                        q=lq[j],
                        lower=km(~Y[:, j], time, event),
                        upper=km(Y[:, j], time, event),
                    )
                yield (
                    sym,
                    zlib.compress(
                        json.dumps(v, allow_nan=False, separators=(",", ":")).encode(), 1
                    ),
                )

        db.executemany("INSERT INTO summaries VALUES(?,?)", collect())
        assert db.execute("SELECT count(*) FROM summaries").fetchone()[0] == len(genes)
    db.close()
    os.replace(target, D / (study + ".sqlite"))
    (D / (study + ".json")).write_text(json.dumps(r))


if __name__ == "__main__":
    for study in ("GSE27957", "GSE28042"):
        precompute(study)
