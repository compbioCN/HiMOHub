from model import *

m, U = npz("cell")
eligible = m[(m.dn >= 20) & (m.depth >= 10000) & (m.dx != "Ref")].copy()
names = {
    "218acb_blood": "SLE",
    "0e5c75_blood": "Crohn",
    "cdabcf_blood": "Sepsis",
    "a199ca_blood": "JDM",
    "d18736_blood": "RA",
}


def design(blocks):
    h = blocks[0]
    D = pd.concat(
        [
            pd.DataFrame(
                {
                    "const": 1.0,
                    "log_" + t.cluster.iloc[0]: np.log(t.depth),
                    "frac_" + t.cluster.iloc[0]: t.dn / t.n,
                }
            )
            for t in blocks
        ],
        axis=1,
    )
    D = D.loc[:, ~D.columns.duplicated()]
    if h.age_num.notna().all():
        D["age"] = h.age_num
    for k in ["sex", "batch"]:
        if h[k].notna().all():
            D = pd.concat([D, pd.get_dummies(h[k], prefix=k, drop_first=True, dtype=float)], axis=1)
    return D.astype(float)


def records(h, l):
    d = h[h.cluster.eq(l)].copy()
    d["idx"] = d.index
    return d.set_index("donor")


cohort = {}
scope = []
for proj, h in eligible[eligible.tissue.eq("blood")].groupby("p"):
    M, T = records(h, "MonoMac"), records(h, "T")
    idx = M.index.intersection(T.index)
    if len(idx) < 12:
        continue
    M = M.loc[idx]
    T = T.loc[idx]
    assert (T.sid == M.sid).all()
    D = design([M, T])
    name = names[proj]
    cov = np.linalg.matrix_rank(D)
    role = "Discovery" if name == "SLE" else "Projection"
    scope.append(
        dict(
            source=name,
            disease=M.disease.iloc[0],
            project=M.project.iloc[0],
            block=M.block.iloc[0],
            role=role,
            n=len(M),
            n_cells=M.dn.sum() + T.dn.sum(),
            rank=cov,
            formula=" + ".join(D.columns),
        )
    )
    scores = []
    for j in [0, 1, 2]:
        A = np.stack(
            [score(U.loc[(M if l == "MonoMac" else T).idx], f, j) for l, f in items], axis=1
        )
        assert np.isfinite(A).all()
        scores.append(zscore(residual(D.values, A)))
    cohort[name] = (M, T, D, scores)
scope = tab(scope, "cohorts")
assert len(scope) == 5 and scope.block.nunique() == len(scope)
X = cohort["SLE"][-1][0]
_, s, V = np.linalg.svd(X, full_matrices=False)
V *= np.sign(V[np.arange(len(s)), np.argmax(abs(V), 1)])[:, None]
V = V[:3].T
print(scope[["source", "n", "rank"]].to_string(index=False))
print("variance", s**2 / (s @ s))
loading = pd.DataFrame(V, columns=axes)
loading.insert(0, "feature", labels)
print(loading.round(3).to_string(index=False))
loading["genes"] = ["|".join(G[f]) for _, f in items]
tab(loading, "loadings")
tab([dict(axis="PC" + str(i + 1), variance=v) for i, v in enumerate(s**2 / (s @ s))], "variance")
scores = []
split = []
test = []
paired = []
tissues = []
for name, (M, T, D, Q) in cohort.items():
    A, B, C = [a @ V for a in Q]
    rank = np.linalg.matrix_rank(D)
    s = M[["sid", "inflammation", "p"]].reset_index()
    s["source"] = name
    scores.append(
        pd.concat([s, pd.DataFrame(Q[0], columns=labels), pd.DataFrame(A, columns=axes)], axis=1)
    )
    for j, axis in enumerate(axes):
        split.append(
            dict(source=name, n=len(M), axis=axis, **rtest(B[:, j], C[:, j], len(M) - rank - 1))
        )
        if name == "Crohn":
            y = M.inflammation.eq("inflamed").values.astype(float)
            test.append(
                dict(
                    source=name,
                    target="Ileal inflammation",
                    n=len(M),
                    axis=axis,
                    **rtest(A[:, j], residual(D.values, y), len(M) - rank - 1),
                )
            )
    for proj, l in [(M.p.iloc[0], "B")] + (
        [("0e5c75_ileum", "MonoMac"), ("0e5c75_ileum", "T"), ("0e5c75_ileum", "Epithelial")]
        if name == "Crohn"
        else []
    ):
        val = records(eligible[eligible.p == proj], l)
        who = M.index.intersection(val.index)
        val = val.loc[who]
        if len(who) < 12:
            continue
        Z = np.column_stack([D.loc[who], np.log(val.depth), val.dn / val.n])
        df = len(who) - np.linalg.matrix_rank(Z) - 1
        if df < 5:
            continue
        for f in ["PF004", "PF001", "PF006"]:
            target = ("B" if l == "B" else "Ileal " + l) + " · " + short[f]
            W = score(U.loc[val.idx], f, 0)
            if W is None:
                continue
            y = residual(Z, W)
            P = residual(Z, A[M.index.get_indexer(who)])
            for j, axis in enumerate(axes):
                test.append(
                    dict(source=name, target=target, n=len(who), axis=axis, **rtest(P[:, j], y, df))
                )
            for who0, row, v in zip(who, P, y):
                paired.append(
                    dict(source=name, donor=who0, target=target, value=v, **dict(zip(axes, row)))
                )
score_all = tab(pd.concat(scores), "donor_scores")
split = tab(adjust(split), "split_signal")
test = tab(adjust(test), "outcomes")
tab(paired, "paired_donors")
print(split.round(4).to_string(index=False))
print(test.nsmallest(14, "p").round(5).to_string(index=False))
# Test whether a source-transferrable discrete mixture is warranted.
rng = np.random.default_rng(13814)
from sklearn.metrics import adjusted_rand_score
from sklearn.exceptions import ConvergenceWarning
import warnings

warnings.simplefilter("ignore", ConvergenceWarning)
print("Fitting mixtures", flush=True)


def fitmix(Z, k, reps=20):
    return GaussianMixture(
        k, covariance_type="full", n_init=reps, reg_covar=0.005, random_state=7458
    ).fit(Z)


X3 = X @ V
mix = []
valid = []
pred = []
stability = []
saved = {}
for k in range(1, 5):
    gm = fitmix(X3, k)
    if k == 1:
        base = gm
    saved[k] = gm
    y = gm.predict(X3)
    sc = []
    for j in range(80):
        keep = rng.choice(len(X3), int(0.8 * len(X3)), replace=False)
        tmp = fitmix(X3[keep], k, 4)
        sc.append(adjusted_rand_score(y, tmp.predict(X3)))
        stability.append(dict(k=k, repeat=j + 1, ARI=sc[-1]))
    mix.append(
        dict(
            k=k,
            bic=gm.bic(X3),
            min_size=min(np.bincount(y)),
            ARI=np.median(sc),
            ari_l=np.quantile(sc, 0.1),
            ari_h=np.quantile(sc, 0.9),
        )
    )
    for name, z in score_all.groupby("source"):
        Z = z[axes].to_numpy()
        pp = gm.predict_proba(Z)
        groups = pp.argmax(1) + 1
        ll = gm.score_samples(Z) - base.score_samples(Z)
        valid.append(
            dict(
                k=k,
                source=name,
                gain=ll.mean(),
                lo=np.nan,
                hi=np.nan,
                n=len(z),
                counts="|".join(map(str, np.bincount(groups, minlength=k + 1)[1:])),
            )
        )
        for d, g, v, w in zip(z.donor, groups, ll, pp.max(1)):
            pred.append(dict(k=k, source=name, donor=d, group=g, confidence=w, gain=v))
    if k > 1:
        z = pd.DataFrame(pred)
        z = z[(z.k == k) & (z.source != "SLE")]
        draws = []
        for name, s0 in z.groupby("source"):
            A = s0.gain.to_numpy()
            boot = rng.choice(A, size=(10000, len(A))).mean(1)
            draws.append(boot)
            m0 = next(r for r in valid if r["source"] == name and r["k"] == k)
            m0.update(lo=np.quantile(boot, 0.025), hi=np.quantile(boot, 0.975))
        eq = np.mean(draws, axis=0)
        valid.append(
            dict(
                k=k,
                source="Equal source",
                gain=z.groupby("source").gain.mean().mean(),
                lo=np.quantile(eq, 0.025),
                hi=np.quantile(eq, 0.975),
                n=len(z),
            )
        )
tab(stability, "mixture_stability")
tab(pred, "mixture_scores")
print(tab(mix, "mixture_fit").round(2).to_string(index=False))
print(tab(valid, "mixture_validation").round(3).to_string(index=False))
