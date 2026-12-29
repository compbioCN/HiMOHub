"""Cross-diagnosis transfer of discrete mixtures versus continuous single modes."""

from groups import *
from sklearn.mixture import GaussianMixture
from sklearn.decomposition import PCA
from scipy.optimize import minimize_scalar


def single_t(x, y):
    # Fit a unimodal elliptical Student density on training observations by EM.
    def fit(nu):
        mu = x.mean(0)
        sc = np.cov(x.T)
        for i in range(80):
            w = (nu + x.shape[1]) / (
                nu + np.einsum("ij,ij->i", (x - mu) @ np.linalg.inv(sc), x - mu)
            )
            m = (w @ x) / w.sum()
            C = ((x - m).T * w) @ (x - m) / len(x)
            conv = max(np.max(abs(sc - C)), np.max(abs(m - mu))) < 1e-6
            mu, sc = m, C
            if conv:
                break
        return st.multivariate_t(mu, sc, df=nu)

    nu = minimize_scalar(
        lambda df: -np.mean(fit(df).logpdf(x)),
        bounds=(2.05, 120),
        method="bounded",
        options={"xatol": 0.01},
    ).x
    return fit(nu).logpdf(y), nu


def trials(dataset, labels, scores, pc):
    rows = []
    ids = sorted(set(labels))
    for i, label in enumerate(ids):
        h = labels == label
        x, y = scores[~h], scores[h]
        if pc:
            proj = PCA(n_components=3, svd_solver="full").fit(x)
            x = proj.transform(x)
            y = proj.transform(y)
        ref = GaussianMixture(n_components=1, covariance_type="full", random_state=131).fit(x)
        score = ref.score_samples(y)
        heavy, nu = single_t(x, y)
        meta = {
            "setting": dataset,
            "held_out": label,
            "n": len(y),
            "n_train": len(x),
            "nu": nu,
            "k1": score.mean(),
            "continuous": heavy.mean(),
        }
        for mode in ["full", "tied"]:
            for k in range(2, 5):
                u = GaussianMixture(
                    n_components=k,
                    covariance_type=mode,
                    random_state=131 + i,
                    n_init=15,
                    max_iter=300,
                    reg_covar=1e-5,
                ).fit(x)
                l = u.score_samples(y)
                rows.append(
                    dict(
                        **meta,
                        k=k,
                        covariance=mode,
                        mix=l.mean(),
                        vs_normal=(l - score).mean(),
                        vs_t=(l - heavy).mean(),
                        min_frequency=u.weights_.min(),
                        mean_max_membership=u.predict_proba(y).max(1).mean(),
                        converged=u.converged_,
                    )
                )
    return rows


def run():
    d = pd.read_table(V / "donor_scores.tsv")
    assert len(d) == 309 and not d.duplicated(["source", "donor"]).any()
    rows = trials("Blood donors", d.source.values, d.iloc[:, 5:13].values, True)
    m = (
        pd.read_table("within.tsv", dtype={"dx": str, "idx": str})
        .query("axis=='Load' and program==@U and dx in @K")
        .set_index("idx")
    )
    scores = pd.read_table("patient_scores.tsv", dtype={"idx": str})
    a = scores[scores.idx.isin(m.index)].join(m[["dx", "arm"]], on="idx")
    assert len(a) == 5175
    for arm, x in a.groupby("arm"):
        rows += trials(arm + " series", x.dx.map(K).values, x[["IFN", "S100", U]].values, False)
    out = tab("heldout", pd.DataFrame(rows))
    report = []
    for (setting, k, mode), x in out.groupby(["setting", "k", "covariance"]):
        for key in ["vs_normal", "vs_t"]:
            h = x[key]
            ci = st.ttest_1samp(h, 0).confidence_interval()
            report.append(
                dict(
                    setting=setting,
                    k=k,
                    covariance=mode,
                    contrast=key,
                    n_holdouts=len(h),
                    n=x.n.sum(),
                    mean=h.mean(),
                    lo=ci.low,
                    hi=ci.high,
                    improved=(h > 0).sum(),
                    median=h.median(),
                )
            )
    ans = tab("phenotype_transfer", pd.DataFrame(report))
    print(ans.query('covariance=="full"').round(3).to_string(index=False))


if __name__ == "__main__":
    run()
