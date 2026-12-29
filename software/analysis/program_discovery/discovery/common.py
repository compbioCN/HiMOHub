from assemble import *
from scipy import stats
import re
from scipy.stats import false_discovery_control as fdr

genes = read(src / "core/genes.tsv").gene.to_numpy()


def data():
    x = read("units.tsv.gz")
    for col in ["sid", "dn", "dm", "depth", "n", "age_num", "id"]:
        x[col] = pd.to_numeric(x[col], errors="coerce")
    return x


def mat(p):
    return read_csr(d / "counts" / (p + ".npz")), genes[np.load(d / "counts" / (p + ".genes.npy"))]


def normalize(A):
    return np.log2(1 + 1e6 * A / (A.sum(1, keepdims=True) + 1))


def write(x, f):
    pd.DataFrame(x).to_csv(f, sep="\t", index=False, float_format="%.9g")


def eligible(x, dep=20, umi=10000):
    return x[x.dn.ge(dep) & x.depth.ge(umi)]


def prep(x, dx):
    a = x[x.dx.isin(["Ref", dx])].copy().reset_index(drop=True)
    if a.dx.eq(dx).sum() < 5 or a.dx.eq("Ref").sum() < 5:
        return None
    batch = "constant"
    D = pd.DataFrame({"intercept": np.ones(len(a)), "case": a.dx.eq(dx).astype(float)})
    if a.batch.nunique() > 1:
        if a.batch.nunique() > 0.65 * len(a):
            batch = "donor_or_fine"
        elif a.source.iloc[0] == "cdabcf":
            batch = "group_field"
        elif a.groupby("batch").dx.nunique().max() == 1:
            return None
        else:
            batch = "adjusted"
            for k in sorted(a.batch.unique())[1:]:
                D["b" + str(len(D.columns))] = a.batch.eq(k).astype(float)
    for k, col in [("sex", a.sex.map({"male": 1.0, "female": 0.0})), ("age", a.age_num)]:
        if col.notna().mean() < 0.8 or col.nunique() < 2:
            continue
        D[k] = col.fillna(col.median())
        if np.linalg.matrix_rank(D.to_numpy()) < len(D.columns):
            D = D.drop(columns=k)
        elif col.isna().sum():
            D[k + "NA"] = col.isna().astype(float)
            if np.linalg.matrix_rank(D.to_numpy()) < len(D.columns):
                D = D.drop(columns=k + "NA")
    if len(D) - len(D.columns) < 5 or np.linalg.matrix_rank(D.values) < len(D.columns):
        return None
    return a, D, batch


def linear(D, Y):
    X = D.values if hasattr(D, "values") else np.asarray(D)
    L = np.linalg.pinv(X)
    B = L @ Y
    res = Y - X @ B
    h = (L.T * X).sum(1)
    df = len(X) - X.shape[1]
    adj = L[1] / np.maximum(1 - h, 1e-6)
    se = np.sqrt(adj**2 @ np.square(res))
    value = B[1]
    crit = stats.t.ppf(0.975, df)
    p = 2 * stats.t.sf(abs(value) / (se + 1e-12), df)
    return value, value - crit * se, value + crit * se, p


def gg(a):
    return sorted(set(a.dx) - {"Ref"})


if __name__ == "__main__":
    x = data()
    z = eligible(x)
    print(len(x), len(z), z.p.nunique())
    for p, a in z.groupby("p"):
        s = a.groupby("cluster").size()
        if s.max() >= 14:
            print(
                p,
                len(s[s >= 14]),
                s.get("T", 0),
                s.get("MonoMac", 0),
                s.get("Epithelial", 0),
                a.dx.unique(),
            )
