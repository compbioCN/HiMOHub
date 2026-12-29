"""Independent bulk discovery, with every eligible context processed and all discovery weights fixed before projection."""

import os, sys, pathlib, hashlib
from collections import defaultdict
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy.stats import t, false_discovery_control as bh
from concurrent.futures import ProcessPoolExecutor
from itertools import chain

D = pathlib.Path(__file__).resolve().parent / "bulk"
ROOT = D.parents[2]
os.chdir(D)


def read(f):
    return pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)


rows = read("contexts.tsv")
cols = read("model_units.tsv")
C = {r.idx: r for r in rows.itertuples(index=False)}
U = {k: v.to_dict("records") for k, v in cols.groupby("idx")}
frozen = read(ROOT / "bulk_contrasts/atlas/units.tsv.gz")
frozen = frozen[frozen.idx.isin(C)]
check = {i: set(zip(v.unit_id, v.arm)) for i, v in frozen.groupby("idx")}


def dig(x):
    return hashlib.sha256(x.encode()).hexdigest()[:20]


def load(idx):
    r = C[idx]
    src = "expr/" + idx
    genes = pd.Index(open(src + ".genes").read().splitlines())
    ids = open(src + ".samples").read().splitlines()
    arr = np.fromfile(src + ".f32", dtype="<f4").reshape((len(ids), len(genes)))
    lookup = {g: i for i, g in enumerate(ids)}
    assert genes.is_unique and len(lookup) == len(ids)
    bins = defaultdict(list)
    k = "pair" if r.covariates == "pair" else "patient" if idx in {"492", "299"} else "sample"
    for item in U[idx]:
        bins[item["arm"], item[k]].append(item)
    meta = []
    X = []
    for (arm, key), u in sorted(bins.items()):
        meta.append(dict(u[0], unit_id=dig(r.project + "|" + key)))
        X.append(np.mean(arr[[lookup[x["sample"]] for x in u]], axis=0, dtype=float))
    X = np.array(X)
    assert {(m["unit_id"], m["arm"]) for m in meta} == check[idx], idx
    assert len(meta) == int(r.n1) + int(r.n0)
    st = X.std(0, ddof=1)
    keep = np.isfinite(st) & (st > 1e-6)
    X = X[:, keep]
    genes = genes[keep]
    Z = (X - X.mean(0)) / st[keep]
    design = [np.ones(len(meta)), np.array([m["arm"] == "case" for m in meta]).astype(float)]
    for key in r.covariates.split("+"):
        if key == "none":
            continue
        v = np.array([m[key] for m in meta])
        if key in ("age", "packyears"):
            design.append(v.astype(float) - v.astype(float).mean())
        else:
            design.extend(v == c for c in sorted(set(v))[1:])
    design = np.stack(design, axis=1)
    assert np.linalg.matrix_rank(design) == len(design.T)
    Q, B = np.linalg.qr(design)
    nv = Z - Q @ (Q.T @ Z)
    residual = np.linalg.norm(nv, axis=0)
    nv /= np.maximum(residual, 1e-10)
    return genes, meta, Z, design, nv, residual * st[keep]


def pc(R):
    e, v = np.linalg.eigh(R.T @ R)
    w = v[:, -1]
    if w.sum() < 0:
        w = -w
    return w, e[-1] / len(w)


def community(y):
    adj = np.maximum(0, (1 + y.T @ y) / 2) ** 4
    dist = np.clip(1 - adj, 0, 1)
    ids = fcluster(
        linkage(squareform(dist, checks=False), method="average"), t=0.80, criterion="distance"
    )
    return [np.where(ids == j)[0] for j, n in zip(*np.unique(ids, return_counts=True)) if n >= 15]


def effect(z, D, pair):
    z = z / z.std(ddof=1)
    if pair:
        n = len(z) // 2
        d = z[:n] - z[n:]
        df = n - 1
        b = d.mean()
        se = d.std(ddof=1) / np.sqrt(n)
    else:
        Q, B = np.linalg.qr(D)
        A = np.linalg.solve(B, Q.T)
        beta = A @ z
        h = 1 - (Q * Q).sum(1)
        assert h.min() > 1e-6
        b = beta[1]
        se = np.linalg.norm((z - D @ beta) * A[1] / h)
        df = len(z) - D.shape[1]
    mult = t.ppf(0.975, df)
    return dict(
        effect=b, se=se, lo=b - se * mult, hi=b + se * mult, p=2 * t.sf(abs(b / se), df), df=df
    )


def context(g):
    id0, site, idxs = g
    train = idxs[0]
    cn = id0.replace(".", "") + "_" + site
    rng = np.random.default_rng(int(dig(cn)[:8], 16))
    base = dict(context=cn, disease_id=id0, tissue=site, train=train, k=len(idxs))
    w = []
    used = []
    hits = []
    stabs = []
    ind = []
    scores = []
    genes, meta, Z, D, Y, s = load(train)
    resdf = len(meta) - D.shape[1]
    if len(meta) < 20 or min(int(C[train].n1), int(C[train].n0)) < 5 or resdf < 15 or len(idxs) < 2:
        return (
            [dict(**base, status="insufficient replication or training depth", nmodules=0)],
            w,
            used,
            hits,
            stabs,
            ind,
            scores,
        )
    j = np.argsort(-s)[:1500]
    groups = community(Y[:, j])
    groups = sorted(groups, key=lambda a: (-len(a), a.min()))
    for m, geneids in enumerate(groups):
        gi = j[geneids]
        # Leading positive hub weights approximated from mean connectivity.
        plug = Y[:, gi]
        corr = plug.T @ plug.mean(1)
        core = gi[np.argsort(-corr)[:30]]
        loading, frac = pc(Y[:, core])
        if loading.min() <= 0 or frac < 0.30:
            continue
        module = cn + "_" + str(m + 1).zfill(2)
        names = genes[core]
        seed = dict(
            **base,
            module=module,
            total_genes=len(gi),
            n_core=len(core),
            variance=frac,
            top_gene=names[0],
        )
        for i, (ge, value) in enumerate(zip(names, loading)):
            w.append(dict(**seed, gene=ge, weight=value, rank=i + 1))
        a = Y[:, core]
        for iteration in range(50):
            jj = rng.choice(len(meta), size=max(12, int(0.8 * len(meta))), replace=False)
            R = a[jj] - a[jj].mean(0)
            R /= np.maximum(np.linalg.norm(R, axis=0), 1e-7)
            l, var = pc(R)
            stabs.append(dict(module=module, subsample=iteration, cosine=l @ loading, variance=var))
        ind.append((seed, names, loading))
    for idx in idxs:
        r = C[idx]
        genes, meta, Z, D, Y, s = load(idx)
        for seed, names, weights in ind:
            ix = genes.get_indexer(names)
            good = ix >= 0
            obs = good.sum()
            marker = dict(
                **seed,
                idx=idx,
                project=r.project,
                block=r.block,
                assay=r.assay,
                split="discovery"
                if idx == train
                else ("within" if (r.assay == "array") == (C[train].assay == "array") else "cross"),
                coverage=obs / len(names),
                n_measured=obs,
                n1=r.n1,
                n0=r.n0,
                unit=r.unit,
            )
            used.append(marker)
            if obs < 0.8 * len(names):
                continue
            ix = ix[good]
            wg = weights[good]
            wg = wg / np.linalg.norm(wg)
            z = Z[:, ix] @ wg
            fit = effect(z, D, r.covariates == "pair")
            trim = effect(Z[:, ix[1:]] @ wg[1:], D, r.covariates == "pair")
            signal = Y[:, ix]
            coh = (np.linalg.norm(signal @ wg) ** 2 - 1) / (wg.sum() ** 2 - 1)
            # Random-set reference, matched to residual expression variability by quintile.
            rank = np.argsort(np.argsort(s))
            bins = rank * 5 // len(rank)
            ids = np.column_stack(
                [rng.choice(np.flatnonzero(bins == bins[i]), size=100, replace=True) for i in ix]
            )
            # For small samples use the same member set in each permutation without duplicate genes.
            for it, row in enumerate(ids):
                for j1 in range(len(row)):
                    while row[j1] in row[:j1]:
                        row[j1] = rng.choice(np.flatnonzero(bins == bins[ix[j1]]))
            null = (np.sum(np.einsum("nij,j->ni", Y[:, ids], wg) ** 2, axis=0) - 1) / (
                wg.sum() ** 2 - 1
            )
            hits.append(
                dict(
                    **marker,
                    **fit,
                    top_removed=trim["effect"],
                    coherence=coh,
                    null_median=np.median(null),
                    null_95=np.quantile(null, 0.95),
                )
            )
            for person, value in zip(meta, z / z.std(ddof=1)):
                scores.append(
                    dict(
                        module=seed["module"],
                        idx=idx,
                        unit_id=person["unit_id"],
                        arm=person["arm"],
                        score=value,
                    )
                )
    print(cn, len(ind), len(hits), flush=True)
    return [dict(**base, status="trained", nmodules=len(ind))], w, used, hits, stabs, [], scores


def run():
    work = []
    keys = []
    for (d, s), v in rows.groupby(["disease_id", "compartment"]):

        def order(r):
            return (-min(int(r.n1), int(r.n0)), -int(r.n1) - int(r.n0), r.contrast)

        source = {}
        for r in sorted(v.itertuples(), key=order):
            source.setdefault(r.block, r.idx)
        idx = list(source.values())
        work.append((d, s, idx))
        for r in v.itertuples():
            keys.append(
                dict(
                    idx=r.idx,
                    block=r.block,
                    role="alternate" if r.idx not in idx else "seed" if r.idx == idx[0] else "test",
                )
            )
    pd.DataFrame(keys).to_csv("eligibility.tsv", sep="\t", index=False)
    with ProcessPoolExecutor(8) as ex:
        result = list(ex.map(context, work))
    pooled = [pd.DataFrame(chain.from_iterable(x)) for x in zip(*result)]
    for out, df in zip(
        ["training", "weights", "coverage", "effects", "stability", "", "scores"], pooled
    ):
        if out:
            df.to_csv(out + ".tsv", sep="\t", index=False)
    E = pooled[3]
    tests = []
    for m, seg in E.groupby("module"):
        b = seg.iloc[0]
        assert b["split"] == "discovery"
        val = seg.iloc[1:]
        sgn = np.sign(b.effect)
        aligned = val.effect * sgn
        one = np.where(aligned > 0, val.p / 2, 1 - val.p / 2)
        row = {
            k: b[k]
            for k in [
                "context",
                "tissue",
                "disease_id",
                "module",
                "top_gene",
                "k",
                "n_core",
                "train",
                "project",
                "assay",
                "variance",
            ]
        }
        row.update(
            train_effect=b.effect,
            train_p=b.p,
            n_test=len(val),
            n_agree=(aligned > 0).sum(),
            n_cross=(val.split == "cross").sum(),
            cross_agree=((val.split == "cross") & (aligned > 0)).sum(),
            preserved=(val.coherence > val.null_95).sum(),
            n_nominal=(one < 0.05).sum(),
        )
        row["p_one"] = min(1, len(val) * min(one)) if len(val) else 1
        row["p_two"] = min(1, (len(val) - 1) * np.sort(one)[1]) if len(val) >= 2 else 1
        tests.append(row)
    T = pd.DataFrame(tests)
    T["q_one"] = bh(T.p_one)
    T["q_two"] = bh(T.p_two)
    T.to_csv("tests.tsv", sep="\t", index=False)
    print(T[["n_test", "p_one", "q_one", "q_two"]].describe())
    print("Replicated", sum(T.q_one < 0.05), sum(T.q_two < 0.05))


if __name__ == "__main__":
    run()
