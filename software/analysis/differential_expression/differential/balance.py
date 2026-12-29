"""All T-subtype log ratios, only case versus control cohorts. One contrast per source per ratio."""

from design import *
import sys, itertools

sys.path.insert(0, str(G))
from common import prep, linear
from scipy.optimize import brentq


def main():
    x = read(G / "units.tsv.gz")
    for col in ["sid", "dn", "dm", "depth", "n", "age_num", "id"]:
        x[col] = pd.to_numeric(x[col], errors="coerce")
    m = pd.read_table("matched_denominators.tsv")
    z = m[m.cluster.str.startswith("T.") & m["case"].ne("ACPA+ at risk")].copy()
    out = []
    for cid, b in z.groupby("cid"):
        if len(b) < 2:
            continue
        p = b.iloc[0]
        if p.is_discovery:
            u, d = cid.rsplit("__", 1)
            s = x[(x.p == u) & (x.cluster == "T") & (x.dn >= 100)]
            a, C, _ = prep(s, d)
            mtx = (
                x[x.p == u]
                .pivot(index="sid", columns="cluster", values="dn")
                .reindex(a.sid)
                .fillna(0)
            )
        else:
            t = pd.read_pickle(D / "specs" / (cid + ".pkl"))
            mtx = t.groupby(["sid", "cluster"]).n.sum().unstack(fill_value=0)
            mtx = mtx[mtx.filter(regex="^T[.]").sum(axis=1) >= 100]
            C = pd.DataFrame(
                dict(
                    intercept=np.ones(len(mtx)),
                    case=t.groupby("sid").group.first().loc[mtx.index].to_numpy(),
                )
            )
        assert np.all(b.n_case.eq(C.case.sum())) and np.all(b.n_ref.eq(len(C) - C.case.sum()))
        pairs = list(itertools.combinations(sorted(b.cluster), 2))
        for alpha in [0.5]:
            vals = np.column_stack([np.log2((mtx[k] + alpha) / (mtx[j] + alpha)) for k, j in pairs])
            effect, lo, hi, pval = linear(C, vals)
            for (k, j), v, l, h, pv in zip(pairs, effect, lo, hi, pval):
                out.append(
                    dict(
                        cid=cid,
                        id=p.id,
                        source=p.source,
                        tissue=p.tissue,
                        case=p["case"],
                        is_discovery=p.is_discovery,
                        n_case=p.n_case,
                        n_ref=p.n_ref,
                        minimum=p.minimum,
                        n=p.n,
                        pair=k + "/" + j,
                        k=label(k),
                        j=label(j),
                        delta=v,
                        lo=l,
                        hi=h,
                        p=pv,
                    )
                )
    T = (
        pd.DataFrame(out)
        .sort_values(["minimum", "n", "cid"], ascending=[False, False, True])
        .drop_duplicates(["source", "pair"])
    )
    write(T, D / "balance_source.tsv")
    result = []
    for scope, sub in [("at_least_5", T[T.minimum >= 5]), ("all", T)]:
        rows = []
        for key, t in sub.groupby("pair"):
            t = t[t.delta.abs() > 1e-12]
            if len(t) < 6:
                continue
            u = len(t)
            p = t.delta.gt(0).sum()
            se = (t.hi - t.lo).values / (2 * stats.t.ppf(0.975, t.n.values - 2))
            # Inference across source units uses equal-weight source estimates only.
            est = t.delta.mean()
            sd = t.delta.std(ddof=1) / np.sqrt(len(t))
            bound = stats.t.ppf(0.975, u - 1) * sd
            row = dict(
                pair=key,
                k=t.k.iloc[0],
                j=t.j.iloc[0],
                scope=scope,
                sources=u,
                n_case=t.n_case.sum(),
                n_ref=t.n_ref.sum(),
                positive=p,
                negative=u - p,
                median=t.delta.median(),
                avg=est,
                lo=est - bound,
                hi=est + bound,
                p_sign=stats.binomtest(p, u).pvalue,
                p_mean=stats.ttest_1samp(t.delta, 0).pvalue,
            )
            rows.append(row)
        y = pd.DataFrame(rows)
        for col in ["mean", "sign"]:
            y["q_" + col] = stats.false_discovery_control(y["p_" + col].values)
        result.append(y)
        print(
            scope,
            len(y),
            y.sort_values("p_mean")
            .head(8)[
                [
                    "pair",
                    "sources",
                    "positive",
                    "negative",
                    "avg",
                    "lo",
                    "hi",
                    "p_sign",
                    "q_sign",
                    "p_mean",
                    "q_mean",
                ]
            ]
            .round(6)
            .to_string(index=False),
        )
    write(pd.concat(result), D / "balance.tsv")


if __name__ == "__main__":
    main()
