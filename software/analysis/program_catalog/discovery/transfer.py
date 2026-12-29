"""Retransfer all named programs across all eligible tissue matrices."""

from pathlib import Path
import os, sys, itertools
import numpy as np, pandas as pd
import scipy.stats as st
from collections import Counter
from multiprocessing import get_context

root = Path(__file__).resolve().parents[1]
out = root / "discovery"
A = root.parent / "program_families/atlas"
B = root.parent / "program_discovery/evaluation/bulk"


def read(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def put(t, n):
    t.to_csv(out / n, sep="\t", index=False, float_format="%.12g")


def get(n):
    return pd.read_csv(
        out / n, sep="\t", dtype={"dx": str, "idx": str, "group": str, "dx1": str, "dx2": str}
    )


plans = read(B / "contexts.tsv")
meta = read(B / "model_units.tsv")
dictionary = read(root / "atlas13/names.tsv")
names = dict(zip(dictionary.signature, dictionary.name))
short = dict(zip(dictionary.signature, dictionary.short))
fam = read(A / "families.tsv")
sex = set(fam[fam.sex_flag == "True"].family)
gs = {x.family: x.genes.split("|") for x in fam.itertuples()}
assert len(gs) == 85 and (fam.family.values == dictionary.signature.values).all()
ct = Counter(g for l in gs.values() for g in l)
U = {k: [g for g in l if ct[g] == 1] for k, l in gs.items()}
genes = sorted(ct)
sets = {"Full": gs, "Unique": {k: v for k, v in U.items() if len(v) >= 4}}


def adj(v):
    v = np.asarray(v)
    a = np.isfinite(v)
    s = v.copy()
    if a.any():
        s[a] = st.false_discovery_control(v[a])
    return s


def fit(X, Z, paired=False, keys=None):
    if paired:
        tab = pd.DataFrame(Z, index=keys)
        W = tab.xs("case", level=0) - tab.xs("control", level=0)
        assert not W.isna().any().any()
        beta = W.mean().values
        se = W.sem().values
        df = len(W) - 1
    else:
        P = np.linalg.pinv(X)
        residuals = 1 - (P.T * X).sum(1)
        assert np.linalg.matrix_rank(X) == X.shape[1] and residuals.min() > 1e-6
        coef = P @ Z
        beta = coef[1]
        df = len(Z) - X.shape[1]
        se = np.sqrt((P[1] ** 2) @ np.square((Z - X @ coef) / residuals[:, None]))
    width = st.t.ppf(0.975, df) * se
    return beta, beta - width, beta + width, 2 * st.t.sf(abs(beta / np.maximum(se, 1e-12)), df)


def design(s):
    file = B / "expr" / s.idx
    ids = pd.Index(file.with_suffix(".samples").read_text().splitlines())
    symbols = pd.Index(file.with_suffix(".genes").read_text().splitlines())
    assert ids.is_unique and symbols.is_unique
    expr = np.memmap(
        file.with_suffix(".f32"), dtype="<f4", mode="r", shape=(len(ids), len(symbols))
    )
    candidates = sorted(set(genes) & set(symbols))
    m = meta[meta.idx == s.idx].copy()
    key = (
        "pair"
        if s.covariates == "pair"
        else "patient"
        if s.unit.endswith("aggregated")
        else "sample"
    )
    m["subject"] = m[key]
    K = ["arm", "subject"]
    u = m.drop_duplicates(K).set_index(K)
    rows = ids.get_indexer(m["sample"])
    assert min(rows) >= 0
    a = (
        pd.DataFrame(
            expr[np.ix_(rows, symbols.get_indexer(candidates))],
            index=pd.MultiIndex.from_frame(m[K]),
            columns=candidates,
            dtype=float,
        )
        .groupby(level=[0, 1])
        .mean()
        .reindex(u.index)
    )
    std = a.std()
    a = (a - a.mean()).divide(std)
    a = a.loc[:, std.gt(1e-6) & np.isfinite(std)]
    g = np.array(u.index.get_level_values(0) == "case", int)
    assert len(u) == int(s.n0) + int(s.n1) and g.sum() == int(s.n1)
    D = pd.DataFrame({"constant": np.ones(len(g)), "case": g})
    for term in s.covariates.split("+"):
        if term in ["none", "pair"]:
            continue
        raw = u[term].reset_index(drop=True)
        if term in ["age", "packyears"]:
            D[term] = raw.astype(float)
        else:
            D = D.join(pd.get_dummies(raw, drop_first=True, prefix=term))
    return D.to_numpy(dtype="f8"), a


def run(s):
    X, a = design(s)
    g = X[:, 1]
    fitlist = []
    for kind, sel in sets.items():
        chosen = {k: [m for m in gl if m in a.columns] for k, gl in sel.items()}
        chosen = {k: v for k, v in chosen.items() if len(v) >= 0.8 * len(sel[k])}
        if not chosen:
            continue
        W = np.array([a.columns.isin(v) for v in chosen.values()], float)
        Z = a.values @ W.T / W.sum(1)
        sd = Z.std(0, ddof=1)
        Z = Z / np.maximum(sd, 1e-8)
        beta, lo, hi, p = fit(X, Z, s.covariates == "pair", a.index)
        rows = pd.DataFrame(
            dict(
                family=list(chosen),
                kind=kind,
                project=s.project,
                idx=s.idx,
                assay=s.assay,
                block=s.block,
                dx=s.disease_id,
                diagnosis=s.disease,
                site=s.compartment,
                features=W.sum(1).astype(int),
                size=len(g),
                case=int(g.sum()),
                ref=len(g) - int(g.sum()),
                effect=beta,
                lo=lo,
                hi=hi,
                p=p,
            )
        )
        fitlist.append(rows[sd > 1e-8])
    return pd.concat(fitlist)


def anatomy(site):
    return {
        "PBMC": "Blood",
        "Leukocytes": "Blood",
        "Colon": "Gut",
        "Ileum": "Gut",
        "Rectum": "Gut",
        "Intestine_unspecified": "Gut",
        "Glomerulus": "Kidney",
        "Tubulointerstitium": "Kidney",
        "Bronchus": "Airway",
        "Airway_epithelium": "Airway",
        "Lung": "Airway",
        "Sputum": "Airway",
        "Nose": "Airway",
        "Oral_mucosa": "Oral",
        "Gingiva": "Oral",
        "Pulp": "Oral",
        "Cortex": "Brain",
        "White_matter": "Brain",
    }.get(site, site)


def recurrence(f, k, test="family"):
    a = f.sort_values(["size", "idx"], ascending=[False, True]).drop_duplicates(k + ["block"])
    groups = a.groupby(k, sort=False)
    records = []
    for vals, z in groups:
        n = len(z)
        if n < 2:
            continue
        sides = np.where(z.effect > 0, z.p / 2, 1 - z.p / 2)
        other = np.where(z.effect < 0, z.p / 2, 1 - z.p / 2)
        up = min(1, (n - 1) * np.sort(sides)[1])
        down = min(1, (n - 1) * np.sort(other)[1])
        sgn = 1 if up < down else -1
        records.append(
            (
                *vals,
                n,
                z["case"].sum(),
                z.ref.sum(),
                z.effect.mean(),
                z.effect.median(),
                up,
                down,
                min(1, 2 * min(up, down)),
                sgn,
            )
        )
    d = pd.DataFrame(
        records,
        columns=k + ["blocks", "case", "ref", "mean", "median", "up", "down", "p", "direction"],
    )
    d["q"] = d.groupby("kind").p.transform(adj)
    return d


def pc(t, k):
    n = len(t)
    return min(1, (n - k + 1) * np.sort(t)[k - 1]) if n >= k else 1.0


def multirep(z):
    outlist = []
    for (kind, f), h in z.groupby(["kind", "family"]):
        s = h.assign(anatomy=h.site.map(anatomy), system=h.dx.str[:2])
        row = dict(
            kind=kind,
            family=f,
            name=names[f],
            dx=s.dx.nunique(),
            systems=s.system.nunique(),
            tissues=s.anatomy.nunique(),
            settings=len(s),
        )
        for sign, d in [("up", 1), ("down", -1)]:
            tests = []
            for key, k in [("dx", 3), ("system", 3), ("anatomy", 2)]:
                h1 = s.groupby(key)[sign].agg(["min", "size"])
                v = np.minimum(1, h1["min"] * h1["size"])
                p = pc(v, k)
                row[key + "_" + sign] = p
                tests.append(p)
            row[sign] = max(tests)
            row[sign + "_contexts"] = int(((s.direction == d) & (s.q < 0.05)).sum())
        row["p"] = min(1, 2 * min(row["up"], row["down"]))
        row["direction"] = 1 if row["up"] < row["down"] else -1
        outlist.append(row)
    ans = pd.DataFrame(outlist)
    ans["q"] = ans.groupby("kind").p.transform(adj)
    return ans.sort_values("p")


if __name__ == "__main__":
    from types import SimpleNamespace

    with get_context("fork").Pool(5) as pool:
        allrows = pd.concat(
            pool.map(run, [SimpleNamespace(**k) for k in plans.to_dict("records")]),
            ignore_index=True,
        )
    allrows["family_name"] = allrows.family.map(names)
    allrows["q"] = allrows.groupby("kind").p.transform(adj)
    put(allrows, "transfers.tsv.gz")
    old = pd.read_table(root / "tissue/data/transfers.tsv.gz", dtype={"dx": str, "idx": str})
    check = old.merge(allrows[allrows.kind == "Full"], on=["family", "idx"], suffixes=["_old", ""])
    print(
        "coverage",
        len(allrows),
        allrows.kind.value_counts().to_dict(),
        len(old),
        len(check),
        (check.effect_old - check.effect).abs().max(),
        flush=True,
    )
    assert len(check) == len(old) and (check.effect_old - check.effect).abs().max() < 1e-5
    k = ["kind", "family", "dx", "diagnosis", "site"]
    z = recurrence(allrows, k)
    z["name"] = z.family.map(names)
    put(z, "replicated.tsv")
    y = multirep(z)
    put(y, "pan.tsv")
    put(
        pd.DataFrame(
            [[id, names[id], len(g), "|".join(g)] for id, g in U.items()],
            columns=["family", "name", "n", "genes"],
        ),
        "unique.tsv",
    )
    print(
        y[y.q < 0.05][
            ["kind", "family", "name", "up_contexts", "down_contexts", "p", "q"]
        ].to_string(index=False)
    )
