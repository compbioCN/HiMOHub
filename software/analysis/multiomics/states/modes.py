"""Count stationary density peaks for the two-component full Gaussian fits."""

from strata import *
from scipy.special import expit


def modes(data, labels, scores, pc):
    ref = (
        pd.read_table("heldout.tsv")
        .query("setting==@data and covariance=='full' and k==2")
        .set_index("held_out")
    )
    rows = []
    for i, dx in enumerate(sorted(set(labels))):
        h = labels == dx
        x, y = scores[~h], scores[h]
        if pc:
            proj = PCA(n_components=3, svd_solver="full").fit(x)
            x, y = proj.transform(x), proj.transform(y)
        u = GaussianMixture(
            n_components=2,
            covariance_type="full",
            random_state=131 + i,
            n_init=15,
            max_iter=300,
            reg_covar=1e-5,
        ).fit(x)
        assert abs(u.score(y) - ref.at[dx, "mix"]) < 1e-7
        # At any stationary point x, the posterior-weighted precision derivatives sum to zero.
        # Plot log posterior odds at x(t) minus logit(t) on the Gaussian ridgeline.
        v = np.linspace(-120, 120, 24001)
        t = expit(v)
        P, Q = u.precisions_
        a, b = u.means_
        Z = (1 - t[:, None, None]) * P + t[:, None, None] * Q
        V = (1 - t[:, None]) * (P @ a) + t[:, None] * (Q @ b)
        X = np.linalg.solve(Z, V[:, :, None])[:, :, 0]
        o = (
            np.log(u.weights_[1] / u.weights_[0])
            + st.multivariate_normal.logpdf(X, b, u.covariances_[1])
            - st.multivariate_normal.logpdf(X, a, u.covariances_[0])
            - v
        )
        assert o[0] > 0 and o[-1] < 0
        count = int(np.sum((o[:-1] > 0) & (o[1:] <= 0)))
        rows.append(
            dict(
                setting=data,
                held_out=dx,
                n=len(y),
                n_modes=count,
                improvement=ref.at[dx, "vs_t"],
                assignment=ref.at[dx, "mean_max_membership"],
            )
        )
    return rows


d = pd.read_table(V / "donor_scores.tsv")
rows = modes("Blood donors", d.source.values, d.iloc[:, 5:13].values, True)
m = (
    pd.read_table("within.tsv", dtype={"dx": str, "idx": str})
    .query("axis=='Load' and program==@U and dx in @K")
    .set_index("idx")
)
scores = pd.read_table("patient_scores.tsv", dtype={"idx": str})
a = scores[scores.idx.isin(m.index)].join(m[["dx", "arm"]], on="idx")
for arm, x in a.groupby("arm"):
    rows += modes(arm + " series", x.dx.map(K).values, x[["IFN", "S100", U]].values, False)
d = tab("density_modes", rows)
print(d.groupby("setting").agg({"n_modes": ["mean", "max"], "assignment": "mean"}))
