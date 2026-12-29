"""Join exactly the selected abundance donors with PF004 pseudobulk, then remove the two candidate subtypes."""

from helpers import *
import sys

sys.path.append(str(here10))
from open_counts import index, prev, d

sys.path.append(str(here9))
from assemble import read_csr
from scipy.stats import rankdata
import scipy.sparse as sp


def rd(f):
    return pd.read_csv(
        f, sep="\t", keep_default_na=False, dtype={"unit": str, "diagnosis_code": str}
    )


st0 = rd(d / "all_sample_strata.tsv.gz")
z = rd(d / "composition_cluster.tsv.gz").set_index("uid")
assert st0.n.sum() == 23031807 and (z.sum(1) == st0.set_index("uid").n).all()
st0 = st0[
    (st0.role == "donor_count")
    & st0.reference_class.isin(["control", "case"])
    & st0.donor.ne("")
    & (st0.n >= 250)
]
st0 = st0.sort_values(["n", "uid"], ascending=[False, True]).drop_duplicates(
    ["block", "project", "modality", "tissue", "donor"]
)
raw = rd(here.parent / "core/data/abundance_by_source.tsv").query(
    'left=="MonoMac.07" and right=="T.14"'
)
R, _, g, units, coverage = index("cluster")
G = read("families.tsv").set_index("family").at["PF004", "genes"].split("|")
assert not set(G[::2]) & set(G[1::2])


def tests(x, y, H):
    Y = np.column_stack([x, y])
    W = Y - H @ np.linalg.lstsq(H, Y, rcond=None)[0]
    df = len(x) - np.linalg.matrix_rank(H) - 1
    if df < 8:
        return df, np.nan, np.nan, np.nan, np.nan
    rho = np.corrcoef(W.T)[0, 1]
    lo, hi = np.tanh(np.arctanh(rho) + np.array([-1, 1]) * 1.96 / np.sqrt(df - 1))
    return df, rho, lo, hi, 2 * st.t.sf(abs(rho) * np.sqrt(df / (1 - rho * rho)), df)


def donor_data(w):
    out = []
    for unit, t in w.groupby("unit"):
        sub = R[R.uid.isin(t.uid) & R.cluster.str.startswith(("MonoMac.", "T."))].copy()
        assert (sub.unit == unit).all()
        m = units.index[units.unit == unit][0]
        mask = coverage.getrow(m).toarray().ravel().astype(bool)
        gi = np.isin(g, G) & mask
        X = read_csr(prev / "pseudobulk" / (unit + ".npz"))
        for k, (line, cluster) in enumerate([("MonoMac", "MonoMac.07"), ("T", "T.14")]):
            genes = np.isin(g[gi], G[k::2])
            assert genes.sum() >= 0.8 * len(G[k::2])
            A = sub[sub.cluster.str.startswith(line + ".")]
            for mode, rows in [("parent", A), ("excluded", A[A.cluster != cluster])]:
                got = X[rows.unit_row.to_numpy()][:, gi].toarray()[:, genes]
                v = pd.DataFrame(got)
                v["n"] = rows.n.values
                v["mapped"] = rows.mapped.values
                v["uid"] = rows.uid.values
                h = v.groupby("uid").sum().reindex(t.uid, fill_value=0)
                normalized = np.log2(
                    1
                    + 1e6
                    * h.drop(columns=["n", "mapped"]).to_numpy()
                    / np.maximum(h.mapped.to_numpy()[:, None], 1)
                )
                out.append(
                    pd.DataFrame(
                        dict(
                            uid=h.index,
                            line=line,
                            mode=mode,
                            score=normalized.mean(1),
                            n=h.n,
                            mapped=h.mapped,
                            measured=genes.sum(),
                        )
                    ).reset_index(drop=True)
                )
    return pd.concat(out)


def bootstrap(x, y, b, ratios, reps=2000):
    # Resample the same donors for both models. Use cohorts as strata.
    Y = np.c_[x, y]
    draw = rng.integers(0, len(x), (reps, len(x)))
    ams = []
    for m in [b, np.c_[b, ratios]]:
        A = m[draw]
        W = Y[draw]
        W -= A @ (np.linalg.pinv(A) @ W)
        X, Z = W[:, :, 0], W[:, :, 1]
        ams.append((X * Z).sum(1) / np.sqrt((X * X).sum(1) * (Z * Z).sum(1)))
    return ams[1] - ams[0]


rng = np.random.default_rng(99121)
deltas = []
records = []
obs = []
for r in raw.itertuples():
    w = st0[
        (st0.block == r.source)
        & (st0.project == r.project)
        & (st0.modality == r.modality)
        & (st0.tissue == r.site)
    ]
    Z = z.loc[w.uid]
    g0 = Z.T.groupby(Z.columns.str.split(".", regex=False).str[0]).sum().T
    C = pd.get_dummies(
        w[["reference_class", "diagnosis_code", "treatment"]], drop_first=True, dtype=float
    )
    C = np.column_stack([np.ones(len(w)), C.values, np.log(w.n)])
    sel = ((g0.MonoMac >= 30) & (g0["T"] >= 30)).values
    w = w[sel]
    g0 = g0[sel]
    Z = Z[sel]
    C = np.column_stack([C[sel], np.log(g0[["MonoMac", "T"]].values)])
    assert len(w) == r.n and w.donor.nunique() == len(w)
    ratios = np.column_stack(
        [np.log((Z[k] + 0.5) / (g0[k.split(".")[0]] - Z[k] + 0.5)) for k in [r.left, r.right]]
    )
    u = rankdata(ratios, axis=0)
    d0, rho, _, _, _ = tests(*u.T, C)
    assert abs(rho - r.r) < 1e-7 and d0 == r.df
    scores = donor_data(w)
    assert not scores.duplicated(["mode", "line", "uid"]).any()
    for mode in ["parent", "excluded"]:
        s = (
            scores[scores["mode"] == mode]
            .pivot(index="uid", columns="line", values=["score", "n", "mapped"])
            .loc[w.uid]
        )
        for k in [r.left, r.right]:
            par = k.split(".")[0]
            assert np.array_equal(s["n"][par], g0[par] - (Z[k] if mode == "excluded" else 0))
        ok = ((s["n"] >= 20) & (s["mapped"] >= 10000)).all(axis=1).values
        x = s["score"]["MonoMac"].values
        y = s["score"]["T"].values
        b = np.c_[C, np.log(np.maximum(s["mapped"].values, 1))]
        obs.append(
            pd.DataFrame(
                dict(
                    uid=w.uid,
                    source=r.source,
                    project=r.project,
                    mode=mode,
                    eligible=ok,
                    mm=x,
                    t=y,
                    mm_fraction=Z[r.left].values / g0.MonoMac.values,
                    t_fraction=Z[r.right].values / g0["T"].values,
                )
            )
        )
        for adjustment, V in [("baseline", b), ("adjusted", np.c_[b, ratios])]:
            df0, rr, lo, hi, pv = tests(x[ok], y[ok], V[ok])
            records.append(
                dict(
                    source=r.source,
                    project=r.project,
                    modality=r.modality,
                    site=r.site,
                    mode=mode,
                    model=adjustment,
                    n_original=r.n,
                    n=int(ok.sum()),
                    abundance_r=r.r,
                    abundance_p=r.p,
                    r=rr,
                    lo=lo,
                    hi=hi,
                    df=df0,
                    pval=pv,
                )
            )
        diff = records[-1]["r"] - records[-2]["r"]
        arr = bootstrap(x[ok], y[ok], b[ok], ratios[ok])
        lo, hi = np.nanquantile(arr, [0.025, 0.975])
        deltas.append(
            dict(
                source=r.source,
                project=r.project,
                site=r.site,
                mode=mode,
                n=ok.sum(),
                case=w.reference_class.eq("case").sum(),
                ref=w.reference_class.eq("control").sum(),
                r_base=records[-2]["r"],
                r_adjusted=records[-1]["r"],
                delta=diff,
                lo=lo,
                hi=hi,
                pval=2 * st.norm.sf(abs(diff) / np.nanstd(arr, ddof=1)),
            )
        )
deltas = pd.DataFrame(deltas)
deltas["q"] = bh(deltas.pval)
put(deltas, "abundance_deltas")
out = pd.DataFrame(records)
out["q"] = bh(out.pval)
put(out, "abundance_bridge")
put(pd.concat(obs), "abundance_matched")
print(
    out.query('model=="adjusted"')[["project", "site", "mode", "n", "r", "pval", "q"]].to_string(
        index=False
    )
)


def pool(out):
    summary = []
    for (mode, mod), x in out.groupby(["mode", "model"]):
        w = x.dropna(subset=["r", "pval"])
        pos = w.r > 0
        pp = min(
            1,
            2
            * (len(w) - 1)
            * min(
                np.sort(np.where(pos, w.pval / 2, 1 - w.pval / 2))[1],
                np.sort(np.where(~pos, w.pval / 2, 1 - w.pval / 2))[1],
            ),
        )
        summary.append(
            dict(
                mode=mode,
                model=mod,
                sources=len(w),
                n=w.n.sum(),
                median_r=w.r.median(),
                positive_significant=((w.r > 0) & (w.q < 0.05)).sum(),
                pval=pp,
            )
        )
    m = pd.DataFrame(summary)
    m["q"] = bh(m.pval)
    put(m, "abundance_summary")


pool(out)
