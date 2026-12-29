from prepare import *
import itertools
from scipy.stats import rankdata, t, false_discovery_control

x = read(wd / "source_rows.tsv")
x["age_num"] = pd.to_numeric(x.age_num, errors="coerce")
Z = np.load(wd / "logcpm.npz")["Z"].astype(float)


def rankcov(X, Y):
    return rankdata(Y, axis=0) - X @ (np.linalg.pinv(X) @ rankdata(Y, axis=0))


def model(frame):
    a = frame[0]
    K = pd.DataFrame({"one": np.ones(len(a))})
    for k in ["reference_class", "diagnosis_code", "treatment", "inflammation", "sex", "batch"]:
        if a[k].nunique() > min(0.4 * len(a), 25) or a[k].nunique() <= 1:
            continue
        K = pd.concat(
            [
                K,
                pd.get_dummies(a[k].reset_index(drop=True), prefix=k, drop_first=True, dtype=float),
            ],
            axis=1,
        )
    if a.age_num.notna().mean() >= 0.8 and a.age_num.nunique() > 1:
        K["age"] = a.age_num.fillna(a.age_num.median()).values
    for i, w in enumerate(frame):
        for name, v in [
            ("abundance", np.log(w.n / w.profile_n)),
            ("depth", np.log(w.mapped)),
            ("mito", w.mt),
            ("detect", np.log(w.detect.clip(lower=1))),
        ]:
            K[f"{name}{i}"] = v.values
    return K.values


def meta(values, df):
    # Fisher-z random effects with modified Hartung-Knapp uncertainty
    z = np.arctanh(np.clip(values, -0.9999, 0.9999))
    w = np.asarray(df) - 1
    v = np.average(z, weights=w)
    m = len(z)
    q = np.sum(w * (z - v) ** 2)
    tau = max(0, (q - m + 1) / (w.sum() - sum(w * w) / w.sum()))
    u = 1 / (1 / w + tau)
    e = np.average(z, weights=u)
    se = np.sqrt(max(1, sum(u * (z - e) ** 2) / (m - 1)) / u.sum())
    a, b = np.tanh(e + np.array([-1, 1]) * t.ppf(0.975, m - 1) * se)
    return np.tanh(e), a, b, 2 * t.sf(abs(e) / se, m - 1), np.sqrt(tau)


def bh(df, p="pval", q="q"):
    df[q] = false_discovery_control(df[p].values)
    return df


def tables(candidates, over):
    A = np.zeros((len(candidates) * 2, len(genes)))
    for j, li in enumerate(candidates):
        for h in [0, 1]:
            for g in li[h::2]:
                A[2 * j + h, genes.index(g)] = 1
    P = np.isfinite(Z) @ A.T
    good = P >= 0.8 * A.sum(axis=1)[None, :]
    S = np.nan_to_num(Z) @ A.T / np.maximum(1, P)
    S[~good] = np.nan
    cov = ((Z > 0) @ A.T) / np.maximum(1, P)
    return S, cov


def groups():
    for (proj, tis, mod), u in x.groupby(["project", "tissue", "modality"]):
        for l, r in itertools.combinations(sorted(u.lineage.unique()), 2):
            z = u[u.lineage == l].merge(u[u.lineage == r], on="uid")
            if len(z) < 20:
                continue
            a = u[u.lineage == l].set_index("uid", drop=False).loc[z.uid]
            b = u[u.lineage == r].set_index("uid", drop=False).loc[z.uid]
            K = model([a, b])
            df = len(a) - np.linalg.matrix_rank(K) - 1
            if df < 10:
                continue
            assert not a.donor.duplicated().any()
            yield (
                dict(
                    project=proj,
                    tissue=tis,
                    modality=mod,
                    left=l,
                    right=r,
                    source=a.block.iloc[0],
                    n=len(z),
                    df=df,
                ),
                a,
                b,
                K,
            )


def ids(u):
    return x.index[x.uid.isin(u.uid) & x.lineage.eq(u.lineage.iloc[0])].to_numpy()[
        np.argsort(x.loc[x.uid.isin(u.uid) & x.lineage.eq(u.lineage.iloc[0]), "uid"].to_numpy())
    ][np.argsort(np.argsort(u.uid.to_numpy()))]


def cross(U, V, df):
    # Align odd-even, then even-odd
    v = V.reshape(V.shape[0], -1, 2)[:, :, ::-1].reshape(V.shape)
    z = (U * v).sum(0) / np.maximum(1e-7, np.linalg.norm(U, axis=0) * np.linalg.norm(v, axis=0))
    z = np.clip(z, -0.999999, 0.999999).reshape(-1, 2)
    return z


def screen():
    out = []
    S, C = tables(list(G.values()), None)
    for key, a, b, K in groups():
        ia, ib = ids(a), ids(b)
        assert (x.uid.values[ia] == x.uid.values[ib]).all()
        iok = (
            (
                np.isfinite(S[ia]).all(0)
                & np.isfinite(S[ib]).all(0)
                & (C[ia].mean(0) >= 0.2)
                & (C[ib].mean(0) >= 0.2)
            )
            .reshape(-1, 2)
            .all(1)
        )
        if not iok.any():
            continue
        e = np.repeat(iok, 2)
        U, V = np.split(rankcov(K, np.c_[S[ia][:, e], S[ib][:, e]]), 2, axis=1)
        zz = cross(U, V, key["df"])
        for code, (r0, r1) in zip(np.array(list(G))[iok], zz):
            out.append(
                dict(
                    **key,
                    signature=code,
                    name=cats.loc[code, "name"],
                    r_oe=r0,
                    r_eo=r1,
                    mean_r=(r0 + r1) / 2,
                )
            )
    d = pd.DataFrame(out).sort_values(
        ["n", "df", "project", "tissue"], ascending=[False, False, True, True]
    )
    save(d, "source_estimates")
    q = d.drop_duplicates(["left", "right", "signature", "modality", "source"])
    save(q, "independent_sources")
    fits = []
    for (l, r, key, mo), u in q.groupby(["left", "right", "signature", "modality"]):
        if len(u) < 5:
            continue
        z = meta(u.r_oe.values, u.df.values)
        w = meta(u.r_eo.values, u.df.values)
        reg = meta(u.mean_r.values, u.df.values)
        fits.append(
            dict(
                left=l,
                right=r,
                signature=key,
                name=cats.loc[key, "name"],
                mode=mo,
                sources=len(u),
                n=u.n.sum(),
                sites=u.tissue.nunique(),
                mean=reg[0],
                lo=reg[1],
                hi=reg[2],
                p_mean=reg[3],
                r_oe=z[0],
                p_oe=z[3],
                r_eo=w[0],
                p_eo=w[3],
                pval=max(z[3], w[3]) if z[0] * w[0] > 0 else 1,
            )
        )
    f = bh(pd.DataFrame(fits)).sort_values("q")
    f["q_mean"] = false_discovery_control(f.p_mean.values)
    save(f, "meta")
    print(d.shape, q.shape, q.project.nunique(), q.source.nunique(), len(f))
    print(f.query("q<.05").groupby("name").size().sort_values(ascending=False))
    print(f[["left", "right", "name", "sources", "n", "mean", "q"]].head(35).to_string(index=False))


if __name__ == "__main__":
    screen()
