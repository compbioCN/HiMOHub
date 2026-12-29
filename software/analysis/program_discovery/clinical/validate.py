"""Nested, per-person cross validation and paired, conditional uncertainty."""

from base import *
from sklearn.model_selection import KFold, LeaveOneGroupOut
from scipy.linalg import solve
from itertools import product
from collections import defaultdict

rng = np.random.default_rng(442705)
alpha = np.array([0.1, 1.0, 10.0, 100.0, 1000.0])


def ridge_many(X, y, train, test):
    a, b = X[train], X[test]
    keep = np.isfinite(a).mean(0) >= 0.60
    a, b = a[:, keep], b[:, keep]
    med = np.nanmedian(a, axis=0)
    a = np.where(np.isfinite(a), a, med)
    b = np.where(np.isfinite(b), b, med)
    mu, sd = a.mean(0), a.std(0)
    good = sd > 1e-8
    a = (a - mu)[:, good] / sd[good]
    b = (b - mu)[:, good] / sd[good]
    u = y[train]
    c = u.mean()
    if not a.shape[1]:
        return np.full((len(test), len(alpha)), c)
    gram = a.T @ a
    rhs = a.T @ (u - c)
    return (
        b
        @ np.stack([solve(gram + x * np.eye(len(rhs)), rhs, assume_a="pos") for x in alpha], axis=1)
        + c
    )


def cross(dataset, d, endpoint, scheme, models):
    y = d[endpoint].values
    N = len(y)
    assert d.row.is_unique and np.isfinite(y).all()
    if scheme == "center":
        folds = list(LeaveOneGroupOut().split(d, groups=d.center))
        repetitions = 1
    else:
        repetitions = 10
    preds = []
    for rep in range(repetitions):
        if scheme != "center":
            folds = list(KFold(5, shuffle=True, random_state=32 + rep).split(d))
        for no, (train, test) in enumerate(folds):
            assert not len(set(train) & set(test))
            spl = [
                (train[i], train[j])
                for i, j in KFold(3, shuffle=True, random_state=1100 + no + 22 * rep).split(train)
            ]
            assert np.all(np.sort(np.concatenate([b for _, b in spl])) == np.sort(train))
            for k, features in models.items():
                assert not set(features) & {
                    endpoint,
                    "center",
                    "status",
                    "same",
                    "accession",
                    "row",
                    "sample_type",
                    "disease",
                    "dx",
                }
                X = d[features].to_numpy(float)
                diff = np.vstack([np.abs(ridge_many(X, y, i, j) - y[j, None]) for i, j in spl])
                sel = np.argmin(diff.mean(axis=0))
                yp = ridge_many(X, y, train, test)[:, sel]
                if endpoint == "pathology":
                    yp = np.maximum(yp, 0.0)
                for i, v in zip(test, yp):
                    preds.append(
                        [dataset, endpoint, scheme, k, rep, no, d.iloc[i].row, y[i], v, alpha[sel]]
                    )
    return pd.DataFrame(
        preds,
        columns=[
            "cohort",
            "endpoint",
            "split",
            "features",
            "rep",
            "fold",
            "row",
            "obs",
            "pred",
            "alpha",
        ],
    )


def evaluate(o, subject, dataset, endpoint, scheme):
    v = o.groupby(["row", "features"]).pred.mean().unstack()
    d = subject.set_index("row").loc[v.index]
    y = d[endpoint].values
    ref = "Blood depth" if dataset == "IBDverse" else "Covariates"
    groups = {"All": np.arange(len(d))}
    if dataset != "IBDverse":
        groups.update({s: np.flatnonzero(d.center.values == s) for s in d.center.unique()})
    score = []
    for subset, ix in groups.items():
        bs = rng.choice(ix, size=(3000, len(ix)))
        for k in v:
            p = v[k].values
            b = v[ref].values
            gain = np.abs(b - y) - np.abs(p - y)
            r2 = 1 - ((p[ix] - y[ix]) ** 2).sum() / ((y[ix] - y[ix].mean()) ** 2).sum()
            cal = np.polyfit(p[ix], y[ix], 1)[0] if p[ix].std() > 1e-8 else np.nan
            err = np.abs(p - y)
            mae = err[ix].mean()
            ci = np.percentile(err[bs].mean(1), [2.5, 97.5])
            gce = np.percentile(gain[bs].mean(1), [2.5, 97.5])
            score.append(
                [
                    dataset,
                    endpoint,
                    scheme,
                    subset,
                    k,
                    len(ix),
                    mae,
                    *ci,
                    gain[ix].mean(),
                    *gce,
                    r2,
                    cal,
                ]
            )
    return pd.DataFrame(
        score,
        columns=[
            "cohort",
            "endpoint",
            "split",
            "subset",
            "features",
            "n",
            "mae",
            "mae_low",
            "mae_high",
            "gain",
            "gain_low",
            "gain_high",
            "R2",
            "calibration",
        ],
    )


def cv():
    v = get("verse")
    v["ncells"] = np.log2(v["size_PBMC"])
    v["UMI"] = np.log2(v["sum_PBMC"])
    x = ["ncells", "UMI"]
    comp = ["T_frac", "MonoMac_frac"]
    cell = [m + "_" + l + "_blood" for m in ["IFN", "Cyt", "Epi29"] for l in ["MonoMac", "T"]]
    pooled = [m + "_PBMC" for m in ["IFN", "Cyt", "Epi29"]]
    mv = {
        "Blood depth": x,
        "Fractions": x + comp,
        "Pooled": x + pooled,
        "Cell scores": x + cell,
        "Joint": x + cell + comp,
    }
    i = get("ibdome")
    basic = ["age", "female", "ileal", "resected"]
    mp = {
        "Covariates": basic,
        "Serum trio": basic + ["serum_score"],
        "Serum panel": basic + list(get("olink").oid),
        "CXCL9": basic + ["CXCL9"],
        "Tissue RNA": basic + ["tissue_score"],
        "Matched RNA": basic + ["matched_RNA"],
        "Serum + tissue": basic + list(get("olink").oid) + ["tissue_score"],
    }
    jobs = [
        ("IBDverse", v, ep, "person", mv)
        for ep in [
            "Epi29_Epithelial_ileum",
            "IFN_Epithelial_ileum",
            "IFN_MonoMac_ileum",
            "IFN_T_ileum",
        ]
    ]
    jobs.extend(
        (
            dx,
            u,
            ep,
            sp,
            mp
            if ep == "pathology"
            else {k: mp[k] for k in ["Covariates", "Serum trio", "Serum panel"]},
        )
        for (dx, u), ep, sp in product(
            i.groupby("dx"), ["pathology", "tissue_score"], ["person", "center"]
        )
    )
    scores = []
    predictions = []
    for job in jobs:
        k, d, ep, scheme, _ = job
        p = cross(*job)
        s = evaluate(p, d, k, ep, scheme)
        print(s[s.subset == "All"].round(3).to_string(index=False), flush=True)
        predictions.append(p)
        scores.append(s)
    save(pd.concat(scores), "performance")
    pd.concat(predictions).to_csv(
        out / "predictions.tsv.gz", sep="\t", float_format="%.10g", index=False
    )


def pairs():
    v = get("verse")
    group = v.groupby(["accession", "status"]).indices
    z = np.zeros((5000, len(v)), int)
    for ix in group.values():
        z[:, ix] = ix[rng.random((len(z), len(ix))).argsort(axis=1)]
    perm = []
    sta = []
    for s, l, r in product(["Epi29", "IFN"], ["T", "MonoMac"], ["Epithelial", "T", "MonoMac"]):
        x = v[s + "_" + l + "_blood"].to_numpy()
        y = v[s + "_" + r + "_ileum"].to_numpy()
        a, b = ss.rankdata(x), ss.rankdata(y)
        a = (a - a.mean()) / a.std()
        b = (b - b.mean()) / b.std()
        null = (a[z] * b).mean(axis=1)
        obs = (a * b).mean()
        # Two-sided conditional permutation test centered on the within-stratum expectation.
        center = sum(a[ix].sum() * b[ix].mean() for ix in group.values()) / len(a)
        p = (1 + np.sum(np.abs(null - center) >= abs(obs - center) - 1e-12)) / (len(z) + 1)
        sta.append([s, l, r, obs, center, p])
        perm.append(pd.DataFrame(dict(panel=s, blood=l, ileum=r, shuffled=null)))
    t = pd.DataFrame(sta, columns=["panel", "blood", "ileum", "observed", "expected", "p"])
    t["q"] = ss.false_discovery_control(t.p)
    print(t.round(3))
    save(t, "pair_test")
    pd.concat(perm).to_csv(out / "null.tsv.gz", sep="\t", float_format="%.10g", index=False)


def summaries():
    d = get("ibdome")
    rows = []
    for dx, g in d.groupby("dx"):
        for subset in ["all", "biopsy", "typical", "endoscopy"]:
            h = {
                "all": g,
                "biopsy": g[g.sampling_procedure == "biopsy"],
                "typical": g[~g.nonpreferred],
                "endoscopy": g.dropna(subset=["endoscopy"]),
            }[subset]
            y = h["pathology" if subset != "endoscopy" else "endoscopy"].values
            ix = rng.integers(0, len(h), size=(3000, len(h)))
            for feat in ["tissue_score", "serum_score", "matched_RNA"]:
                x = h[feat].values

                def reg(a, b):
                    u, v = ss.rankdata(a, axis=1), ss.rankdata(b, axis=1)
                    return (ss.zscore(u, axis=1) * ss.zscore(v, axis=1)).mean(1)

                boot = reg(x[ix], y[ix])
                rows.append(
                    [
                        dx,
                        subset,
                        feat,
                        len(x),
                        ss.spearmanr(x, y).statistic,
                        *np.nanquantile(boot, [0.025, 0.975]),
                    ]
                )
    save(
        pd.DataFrame(rows, columns=["dx", "subset", "feat", "n", "rho", "lo", "hi"]), "sensitivity"
    )


if __name__ == "__main__":
    pairs()
    summaries()
    cv()
