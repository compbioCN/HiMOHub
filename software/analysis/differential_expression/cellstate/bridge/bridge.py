from pathlib import Path
import csv, sys, json
import numpy as np, pandas as pd
from scipy import stats as st, sparse as sp
from scipy.optimize import brentq

H = Path(__file__).resolve().parent
C = H.parent
D = C.parent / "differential"
G = C.parents[1] / "program_discovery" / "discovery"


def load(p):
    return pd.read_table(p, keep_default_na=False, low_memory=False)


a = load(D / "balance_source.tsv").query('pair=="T.09/T.13"')
u = load(G / "units.tsv.gz")
assert len(a) == 19 and a.source.is_unique
from rebuild import independent

sys.path.insert(0, str(G))
from common import prep

for col in ["sid", "dn", "dm", "depth", "n", "age_num", "id"]:
    u[col] = pd.to_numeric(u[col], errors="coerce")
rows = []
checks = []
extra = []


def partial(x, y, X):
    Z = np.column_stack([x, y])
    V = Z - X @ np.linalg.lstsq(X, Z, rcond=None)[0]
    r = np.corrcoef(V.T)[0, 1]
    df = len(Z) - np.linalg.matrix_rank(X) - 1
    assert df > 0
    p = st.t.sf(abs(r) * np.sqrt(df / max(1 - r * r, 1e-8)), df) * 2
    return r, df, p


for r in a.itertuples():
    c = r.cid
    f = np.load(C / "models" / (c + "__T.npz"))
    tf = f["score"][:, list(f["tf"]).index("STAT1")]
    if r.is_discovery:
        ids = load(G / "models" / (c + "__T.donors"))
        x = u[u.p.eq(c.rsplit("__", 1)[0])]
        q = x.pivot(index="sid", columns="cluster", values="dn").fillna(0)
        assert np.array_equal(q.loc[ids.sid, "T"].values, ids.dn.to_numpy())
        case = ids.dx.ne("Ref").values.astype(int)
        assert np.array_equal(q.loc[ids.sid].filter(regex="^T[.]").sum(1), ids.dn)
    else:
        ids = load(D / "matrices" / c / "T.donors")
        x = pd.read_pickle(D / "specs" / (c + ".pkl"))
        q = x.groupby(["sid", "cluster"]).n.sum().unstack(fill_value=0)
        assert np.array_equal(ids.donor.values, x.groupby("sid").donor.first().loc[ids.sid].values)
        case = ids.group.to_numpy()
    assert np.array_equal(case, f["case"])
    assert ids.sid.is_unique and ids.donor.is_unique
    m = q.loc[ids.sid]
    n = m.filter(regex="^T[.]").sum(1).values.astype(int)
    good = n >= 100
    a1 = m["T.09"].values[good]
    a2 = m["T.13"].values[good]
    y = np.log2((a1 + 0.5) / (a2 + 0.5))
    scores = tf[good]
    X = f["X"][good]
    dx = X[:, 1]
    assert len(y) == r.n and dx.sum() == r.n_case and len(y) - dx.sum() == r.n_ref, (c, len(y), r.n)
    if r.is_discovery:
        c0, v0, _ = prep(x[(x.cluster == "T") & (x.dn >= 100)], c.rsplit("__", 1)[1])
        assert np.array_equal(c0.sid.values, ids.sid.values[good])
        X = v0.values.astype(float)
    ind = independent(c, ids, x, r.is_discovery, case, tf)[good]
    b = np.linalg.lstsq(X, y, rcond=None)[0][1]
    assert np.isclose(b, r.delta)
    checks.append(dict(cid=c, n=len(y), group_difference=b, original=r.delta, error=b - r.delta))
    for endpoint, y2 in [
        ("Balance", y),
        ("Treg", np.log2((a1 + 0.5) / (n[good] + 1))),
        ("MAIT-like", np.log2((a2 + 0.5) / (n[good] + 1))),
    ]:
        for mode, x2 in [("All T cells", scores), ("Other T cells", ind)]:
            vals = {}
            for g, flag in [("Cases", 1), ("References", 0)]:
                keep = dx == flag
                if keep.sum() < 5 or np.std(y2[keep]) < 1e-8:
                    continue
                rv, df2, pv = partial(x2[keep], y2[keep], np.ones((keep.sum(), 1)))
                vals[g] = (rv, keep.sum())
                lo, hi = np.tanh(
                    np.arctanh(rv) + np.array([-1, 1]) * 1.96 / np.sqrt(keep.sum() - 3)
                )
                extra.append(
                    dict(
                        id=r.id,
                        cid=c,
                        source=r.source,
                        disease=r.case,
                        endpoint=endpoint,
                        mode=mode,
                        scope=g,
                        n=keep.sum(),
                        estimate=rv,
                        lo=lo,
                        hi=hi,
                        p=pv,
                    )
                )
            if len(vals) == 2:
                d0, n0 = vals["Cases"]
                d1, n1 = vals["References"]
                dz = np.arctanh(d0) - np.arctanh(d1)
                sez = np.sqrt(1 / (n0 - 3) + 1 / (n1 - 3))
                extra.append(
                    dict(
                        id=r.id,
                        cid=c,
                        source=r.source,
                        disease=r.case,
                        endpoint=endpoint,
                        mode=mode,
                        scope="Fisher z difference",
                        n=n0 + n1,
                        estimate=dz,
                        lo=dz - sez * 1.96,
                        hi=dz + sez * 1.96,
                        p=2 * st.norm.sf(abs(dz / sez)),
                    )
                )
    for method in [
        "Disease",
        "Rank",
        "Adjusted",
        "T cell count",
        "Cases",
        "References",
        "Independent cells",
    ]:
        x1 = scores.copy()
        y1 = y.copy()
        Q = X[:, :2].copy()
        if method == "Independent cells":
            x1 = ind
        if method == "Adjusted":
            Q = X
        if method == "T cell count":
            Q = np.column_stack([X, np.log2(n[good])])
        if method == "Rank":
            x1 = st.rankdata(x1)
            y1 = st.rankdata(y1)
        if method in ("Cases", "References"):
            sel = dx == (1 if method == "Cases" else 0)
            if sel.sum() < 5 or np.std(y1[sel]) < 1e-8:
                continue
            x1 = x1[sel]
            y1 = y1[sel]
            Q = np.ones((len(x1), 1))
        rho, df, p = partial(x1, y1, Q)
        rows.append(
            dict(
                id=r.id,
                cid=c,
                source=r.source,
                tissue=r.tissue,
                disease=r.case,
                method=method,
                n=len(x1),
                minimum=r.minimum,
                n_case=r.n_case,
                n_ref=r.n_ref,
                r=rho,
                p=p,
                df=df,
            )
        )


def save(t, n):
    t.to_csv(H / (n + ".tsv"), sep="\t", index=False, float_format="%.10g")


out = pd.DataFrame(rows)
out["q"] = out.groupby("method").p.transform(lambda t: st.false_discovery_control(t))
save(out, "association")
check = pd.DataFrame(checks)
save(check, "checks")
print("max original beta discrepancy", abs(check.error).max())
print(out[out.method.eq("Disease")][["cid", "n", "r", "p", "q"]].round(4).to_string(index=False))
results = []
for k, g in out.groupby("method", sort=False):
    for label, v in [("Primary", g[g.minimum >= 5]), ("Extended", g)]:
        n = len(v)
        z = np.arctanh(v.r.values)
        x = z.mean()
        b = st.t.ppf(0.975, n - 1) * z.std(ddof=1) / np.sqrt(n)
        results.append(
            dict(
                method=k,
                scope=label,
                sources=n,
                pairs=v.n.sum(),
                positive=int((z > 0).sum()),
                r=np.tanh(x),
                lo=np.tanh(x - b),
                hi=np.tanh(x + b),
                p=st.ttest_1samp(z, 0).pvalue,
                p_sign=st.binomtest((z > 0).sum(), n).pvalue,
            )
        )
r = pd.DataFrame(results)
r["q"] = st.false_discovery_control(r.p.values)
save(r, "summary")
print(r.round(5).to_string(index=False))

u0 = pd.DataFrame(extra)
u0["q"] = u0.groupby(["endpoint", "mode", "scope"]).p.transform(
    lambda t: st.false_discovery_control(t)
)
u0["q_all"] = st.false_discovery_control(u0.p)
save(u0, "within_group")
print(
    u0[u0.id.isin([17, 54]) & u0["mode"].eq("Other T cells")][
        ["id", "endpoint", "scope", "n", "estimate", "lo", "hi", "p", "q", "q_all"]
    ].to_string(index=False)
)
