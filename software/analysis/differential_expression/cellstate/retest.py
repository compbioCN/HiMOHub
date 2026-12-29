from common import *
from tf import R
from donor import table, save, discovery_models
from scipy import sparse, stats
from scipy.special import gammaln
from meta import meta
import pandas as pd

S = discovery_models.parent
mapping = dict((s, d) for s, d, c in R["STAT1"] if s != "STAT1")
sig = set(json.loads((P / "signatures.json").read_text())["Interferon response"])
classes = ["T.14", "T.15"]
df = pd.read_table("meta_input.tsv.gz")
df = df[(df.cluster == "T") & (df.tf == "STAT1")]
strata = table(S / "units.tsv.gz")
strata = strata[strata.cluster.isin(classes)]


def design_score(G, y, X, raw_library, excluded=set(), fixed=None):
    case = X[:, 1]
    keep = ((y >= 2) & (y * 1e6 >= raw_library[:, None])).sum(0) >= max(
        3, int(min(case.sum(), (1 - case).sum()) * 0.5)
    )
    keep = keep & ~np.isin(G, list(excluded))
    z = np.log2(1 + y[:, keep] * 1.0e6 / raw_library[:, None])
    z -= z.mean(0)
    z /= np.sqrt(z.var(0, ddof=1) + 0.25)
    W = np.array([mapping.get(g, 0) if fixed is None or g in fixed else 0 for g in G[keep]])
    used = set(G[keep][W != 0])
    rho = np.corrcoef(W, z)[0, 1:]
    score = rho * np.sqrt((z.shape[1] - 2) / (1 - rho**2))
    M = np.linalg.pinv(X)
    b = M @ score
    df = len(X) - X.shape[1]
    var = np.sum((X @ b - score) ** 2) / df
    adj = np.exp(gammaln(df / 2) - 0.5 * np.log(df / 2) - gammaln((df - 1) / 2))
    g = b[1] / np.sqrt(var) * adj
    v = M[1] @ M[1] + g * g / (2 * df)
    return dict(
        n_case=int(case.sum()),
        n_ref=int((1 - case).sum()),
        g=g,
        var_g=v,
        targets=len(used),
        effect=b[1],
        se=np.sqrt(var * (M[1] @ M[1])),
    ), used


def load(s):
    a = discovery_models / s.key
    g = table(str(a) + ".gene").gene.values
    y = np.fromfile(str(a) + ".bin", dtype="<i4").reshape(-1, len(g))
    N = y.sum(1)
    X = table(str(a) + ".design").values.astype("d")
    return g, y, X, N


orig = {r.key: load(r) for r in df.itertuples()}
targets = set.intersection(*[design_score(*m)[1] for m in orig.values()])
print("Common", len(targets), "shared with IFN program", len(targets & sig))
(HERE / "common_targets.txt").write_text("\n".join(sorted(targets)) + "\n")
rows = []
for r in df.itertuples():
    g, y, X, N = orig[r.key]
    true = table(str(discovery_models / r.key) + ".donors")
    code = true.p.iloc[0]
    s = strata[strata.p.eq(code)]
    m = sparse.load_npz(S / "counts" / (code + ".npz")).tocsr()
    good = np.load(S / "counts" / (code + ".genes.npy"))
    arr = m
    g0 = table(HERE.parents[1] / "reference_atlas/core/genes.tsv").gene.values[good]
    assert np.array_equal(g0, g)
    assert np.array_equal(arr[true.id.values.astype(int)].toarray(), y)
    for typ in [
        "Raw",
        "No IFN genes",
        "Common",
        "Common no IFN",
        "No IFN cells",
        "No cycling cells",
        "Neither cell state",
    ]:
        removed = (
            ["T.14"]
            if typ == "No IFN cells"
            else ["T.15"]
            if typ == "No cycling cells"
            else classes
            if typ == "Neither cell state"
            else []
        )
        avoid = sig if typ in ["No IFN genes", "Common no IFN"] else set()
        fixed = targets if typ in ["Common", "Common no IFN"] else None
        yy = y.copy()
        nn = true.dn.values.astype(int)
        if removed:
            for cl in removed:
                q = s[s.cluster.eq(cl)].set_index("sid")
                yes = true.sid.isin(q.index)
                look = q.loc[true.sid[yes]]
                yy[yes] -= arr[look.id.values.astype(int)].toarray()
                nn[yes] -= look.dn.values.astype(int)
        assert np.all(yy >= 0)
        keep = (nn >= 20) & (yy.sum(1) >= 10000)
        sub = X[keep]
        reg = []
        for j in range(sub.shape[1]):
            if np.linalg.matrix_rank(sub[:, reg + [j]]) > len(reg):
                reg.append(j)
        case = sub[:, 1]
        if min(case.sum(), (1 - case).sum()) < 5 or len(case) - len(reg) < 5:
            continue
        z, u = design_score(g, yy[keep], sub[:, reg], yy[keep].sum(1), avoid, fixed)
        if typ == "Raw":
            assert np.isclose(z["g"], r.g), (z, r)
        if fixed is not None:
            assert len(u) == len(fixed - avoid)
        rows.append(
            dict(analysis=typ, id=r.id, case=r.case, cluster="T", label="T cells", tf="STAT1", **z)
        )
t = pd.DataFrame(rows)
save(t, "retest_results.tsv")
z = pd.DataFrame([dict(analysis=k, **meta(g)) for k, g in t.groupby("analysis", sort=False)])
save(z, "retest_summary.tsv")
print(
    z[["analysis", "sources", "cases", "refs", "higher", "g", "lo", "hi", "p"]].to_string(
        index=False
    )
)
