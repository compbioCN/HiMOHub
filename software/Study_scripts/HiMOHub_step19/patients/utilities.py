from query import *
import statsmodels.api as sm
from scipy import stats as st
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline

rng = np.random.default_rng(199)
base = ["age", "female", "ileal", "resected", "Berlin"]


def save(rows, name, group=None):
    d = pd.DataFrame(rows)
    if "p" in d:
        if group is None:
            d["q"] = st.false_discovery_control(d.p)
        else:
            d["q"] = d.groupby(group).p.transform(st.false_discovery_control)
    d.to_csv(O / (name + ".tsv"), index=False, sep="\t")
    return d


def fit(t, y, x, cov, scaley=False, scalex=False):
    d = t[[y, x, *cov]].dropna()
    if len(d) < 10 or d[x].std() < 1e-8 or d[y].std() < 1e-8:
        return
    keep = [x] + [v for v in cov if d[v].std() > 1e-8]
    X = d[keep].copy().astype(float)
    if scalex:
        X[x] = z(X[x])
    X = sm.add_constant(X)
    if np.linalg.matrix_rank(X) != X.shape[1] or len(d) - X.shape[1] < 6:
        return
    h = (np.linalg.qr(X.values, mode="reduced")[0] ** 2).sum(axis=1)
    if (h > 1 - 1e-10).any():
        if d[x].nunique() <= 2 and d[x].value_counts().min() < 2:
            return
        return fit(d.loc[h < 1 - 1e-10], y, x, cov, scaley, scalex)
    if h.max() > 0.999:
        return
    f = sm.OLS(z(d[y]) if scaley else d[y], X).fit(cov_type="HC3", use_t=True)
    lo, hi = f.conf_int().loc[x]
    return dict(n=len(d), beta=f.params[x], lo=lo, hi=hi, p=f.pvalues[x])


def strata(t):
    for dx in ["Both", "CD", "UC"]:
        d = t if dx == "Both" else t[t.dx == dx]
        yield dx, d, base + (["uc"] if dx == "Both" else [])
