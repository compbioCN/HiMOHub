"""Effects after accounting for T-cell recovery, count offsets and lymphocyte selection."""

from design import *
import sys

sys.path.insert(0, str(G))
from common import prep, linear

x = read(G / "units.tsv.gz")
for col in ["sid", "dn", "dm", "depth", "n", "age_num", "id"]:
    x[col] = pd.to_numeric(x[col], errors="coerce")
out = []
for p in pd.read_table("F11_sources.tsv").itertuples():
    cid = p.cid
    if p.is_discovery:
        u, d = cid.rsplit("__", 1)
        a, C, _ = prep(x[(x.p == u) & (x.cluster == "T") & (x.dn >= 100)], d)
        mtx = (
            x[x.p == u].pivot(index="sid", columns="cluster", values="dn").reindex(a.sid).fillna(0)
        )
        total = mtx["T"].values
    else:
        t = pd.read_pickle(D / "specs" / (cid + ".pkl"))
        mtx = t.groupby(["sid", "cluster"]).n.sum().unstack(fill_value=0)
        mtx = mtx[mtx.filter(regex="^T[.]").sum(axis=1) >= 100]
        total = mtx.filter(regex="^T[.]").sum(axis=1).values
        C = pd.DataFrame(
            dict(
                intercept=np.ones(len(mtx)),
                case=t.groupby("sid").group.first().loc[mtx.index].to_numpy(),
            )
        )
    k, j = "T.09", "T.13"
    for alpha in [0.25, 0.5, 1.0]:
        ratio = np.log2((mtx[k] + alpha) / (mtx[j] + alpha)).values
        for adj in [True, False]:
            cov = C.copy()
            if adj:
                cov["depth"] = np.log2(total)
            assert np.linalg.matrix_rank(cov.values) == cov.shape[1]
            eff, lo, hi, pv = linear(cov, ratio)
            if not adj and alpha == 0.5:
                assert np.isclose(p.delta, eff)
            out.append(
                dict(
                    cid=cid,
                    id=p.id,
                    condition=p.case,
                    sorted_or_enriched=p.id in [54, 60, 45],
                    offset=alpha,
                    depth=adj,
                    delta=eff,
                    lo=lo,
                    hi=hi,
                    p=pv,
                    n=len(cov),
                    Treg_zero=int((mtx[k] == 0).sum()),
                    MAIT_zero=int((mtx[j] == 0).sum()),
                )
            )
data = pd.DataFrame(out)
write(data, D / "balance_review.tsv")
out = []
for key, z in data.groupby(["offset", "depth"]):
    for incl in [True, False]:
        t = z if incl else z[~z.sorted_or_enriched]
        c = stats.ttest_1samp(t.delta, 0)
        out.append(
            dict(
                offset=key[0],
                log_T=key[1],
                included_selected=incl,
                sources=len(t),
                positive=int((t.delta > 0).sum()),
                mean=t.delta.mean(),
                lo=c.confidence_interval().low,
                hi=c.confidence_interval().high,
                p=c.pvalue,
            )
        )
print(pd.DataFrame(out).round(4).to_string(index=False))
write(pd.DataFrame(out), D / "balance_offsets.tsv")
print(z[["n", "Treg_zero", "MAIT_zero"]].sum())
