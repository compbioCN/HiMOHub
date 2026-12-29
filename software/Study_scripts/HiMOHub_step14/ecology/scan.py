"""Test associations between distinct, non-overlapping programs across lineages."""

from extract import *
import itertools, scipy.stats as st
from functools import lru_cache

x = read(wd / "source_rows.tsv")
x["age_num"] = pd.to_numeric(x.age_num, errors="coerce")
x["rid"] = np.arange(len(x))
zload = np.load(wd / "logcpm.npz")
Z = zload["Z"].astype(float)
assert list(zload["genes"]) == genes


@lru_cache(None)
def score(gs):
    V = Z[:, [genes.index(k) for k in gs]]
    measured = np.isfinite(V).sum(1)
    good = measured >= 0.8 * len(gs)
    return np.where(good, np.nansum(V, 1) / measured.clip(min=1), np.nan), (V > 0).sum(
        axis=1
    ) / measured.clip(min=1)


def design(frame, plus=False):
    a = frame[0]
    K = pd.DataFrame({"one": np.ones(len(a))})
    for k in ["reference_class", "diagnosis_code", "treatment", "inflammation", "batch"] + (
        ["sex"] if plus else []
    ):
        if a[k].nunique() > min(0.4 * len(a), 25) or a[k].nunique() <= 1:
            continue
        K = pd.concat(
            [
                K,
                pd.get_dummies(a[k].reset_index(drop=True), prefix=k, drop_first=True, dtype=float),
            ],
            axis=1,
        )
    if plus and a.age_num.notna().mean() >= 0.8 and a.age_num.nunique() > 1:
        K["age"] = a.age_num.fillna(a.age_num.median()).values
    for i, w in enumerate(frame):
        K[f"abundance{i}"] = np.log(w.n / w.profile_n).values
        K[f"depth{i}"] = np.log(w.mapped).values
        if plus:
            K[f"mito{i}"] = w.mt.values
            K[f"detect{i}"] = np.log(w.detect.clip(lower=1)).values
    return K.values


def frameiter(lin, mod="cell"):
    for (proj, tis), u in x[x.modality.eq(mod)].groupby(["project", "tissue"]):
        ix = u[u.lineage.isin(lin)].groupby("uid").size()
        ix = ix.index[ix == len(lin)]
        if len(ix) < 12:
            continue
        frames = [u[u.lineage == l].set_index("uid").loc[ix] for l in lin]
        assert all(not v.donor.duplicated().any() for v in frames)
        yield (
            dict(project=proj, tissue=tis, source=u.block.iloc[0], modality=mod, n=len(ix)),
            frames,
        )


def residual(K, Y):
    v = st.rankdata(Y, axis=0)
    w = v - K @ (np.linalg.pinv(K) @ v)
    return w / np.maximum(1e-10, np.linalg.norm(w, axis=0))


def meta(values, df):
    z = np.arctanh(np.clip(values, -0.9999, 0.9999))
    w = np.asarray(df) - 1
    v = np.average(z, weights=w)
    m = len(z)
    q = np.sum(w * (z - v) ** 2)
    tau = max(0, (q - m + 1) / (w.sum() - sum(w * w) / w.sum()))
    u = 1 / (1 / w + tau)
    e = np.average(z, weights=u)
    se = np.sqrt(max(1, sum(u * (z - e) ** 2) / (m - 1)) / u.sum())
    a, b = np.tanh(e + np.array([-1, 1]) * st.t.ppf(0.975, m - 1) * se)
    return np.tanh(e), a, b, 2 * st.t.sf(abs(e) / se, m - 1), np.sqrt(tau)


def bh(df, p="p", q="q"):
    df[q] = st.false_discovery_control(df[p].values)
    return df.sort_values(q)


C = [1, 4, 6, 21, 68]
sets = {
    "MonoMac": C + [11, 16, 19, 70, 71, 75, 77, 85],
    "Epithelial": C + [2, 7, 22, 24, 29, 30, 43, 82],
    "Fibroblast": C + [14, 19, 34, 45, 60, 74, 79],
    "Endothelial": C + [14, 39, 48, 84],
    "T": [1, 4, 6, 9, 17, 21, 50],
    "Mural": C + [14, 59, 60, 74],
    "B": [1, 4, 6, 3, 21],
}
sets = {k: ["PF%03d" % g for g in v] for k, v in sets.items()}


def unique(k, l):
    return tuple(g for g in G[k] if g not in G[l])


def screen(plus=False, mod="cell"):
    rows = []
    for l, r in itertools.combinations(sets.keys(), 2):
        pairs = [
            (i, j)
            for i in sets[l]
            for j in sets[r]
            if i != j and min(len(unique(i, j)), len(unique(j, i))) >= 4
        ]
        for key, (a, b) in frameiter([l, r], mod):
            K = design((a, b), plus)
            df = key["n"] - np.linalg.matrix_rank(K) - 1
            if df < 5:
                continue
            vals = []
            kept = []
            for i, j in pairs:
                va, ca = score(unique(i, j))
                vb, cb = score(unique(j, i))
                ia = a.rid.values
                ib = b.rid.values
                if not np.isfinite(va[ia]).all() or not np.isfinite(vb[ib]).all():
                    continue
                if min(ca[ia].mean(), cb[ib].mean()) < 0.2:
                    continue
                if min(np.count_nonzero(va[ia]), np.count_nonzero(vb[ib])) < 0.65 * len(a):
                    continue
                vals.extend([va[ia], vb[ib]])
                kept.append((i, j))
            if not kept:
                continue
            U = residual(K, np.column_stack(vals))
            R = (U[:, 0::2] * U[:, 1::2]).sum(axis=0)
            for (i, j), rho in zip(kept, R):
                rows.append(dict(**key, df=df, left=l, right=r, A=i, B=j, r=rho))
    d = pd.DataFrame(rows).sort_values(
        ["n", "df", "project", "tissue"], ascending=[False, False, True, True]
    )
    q = d.drop_duplicates(["left", "right", "A", "B", "source"])
    stem = ("plus" if plus else "cell") if mod == "cell" else "nuclei"
    save(q, stem + "_sources")
    rows = []
    for (l, r, i, j), u in q.groupby(["left", "right", "A", "B"]):
        if len(u) < 5:
            continue
        f = meta(u.r.values, u.df.values)
        rows.append(
            dict(
                left=l,
                right=r,
                A=i,
                B=j,
                program_left=cats.loc[i, "name"],
                program_right=cats.loc[j, "name"],
                sources=len(u),
                n=u.n.sum(),
                tissues=u.tissue.nunique(),
                r=f[0],
                lo=f[1],
                hi=f[2],
                p=f[3],
                tau=f[4],
            )
        )
    if not len(rows):
        return
    m = bh(pd.DataFrame(rows))
    save(m, stem + "_meta")
    print(stem, len(m), len(m.query("q<.05")))
    print(
        m[["left", "right", "A", "B", "sources", "n", "r", "p", "q"]]
        .head(28)
        .to_string(index=False)
    )


if __name__ == "__main__":
    screen()
    screen(True)
    screen(False, "nucleus")
