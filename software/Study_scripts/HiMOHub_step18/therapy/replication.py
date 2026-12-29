from paired import *
from contrast import *
import gzip

A = R / "HiMOHub_step14/response"


def fetch():
    m = read(A / "plan.tsv").set_index("model")
    t = read(A / "members.tsv")
    anno = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
    required = np.unique(sum(sets.values(), []))
    yout = {}
    coverage = []
    for k in ["A1073", "B124"]:
        mp = (
            anno[(anno.platform == m.loc[k, "src"]) & anno.symbol.isin(required)]
            .set_index("feature")
            .symbol
        )
        assert mp.index.is_unique
        with gzip.open(m.loc[k, "fn"], "rt") as stream:
            for line in stream:
                if line.startswith("!series_matrix_table_begin"):
                    break
            x = pd.read_table(stream, index_col=0, comment="!", low_memory=False)
        x.index = x.index.astype(str)
        y = x.loc[x.index.isin(mp.index)]
        y = y.groupby(mp.reindex(y.index)).median().T
        use = ["A1073", "A1074"] if k == "A1073" else ["B124"]
        base = y.loc[t[t.model.isin(use) & t.arm.eq("control")].sid]
        assert base.index.is_unique

        def convert(u):
            g = align(u, base)
            return pd.DataFrame({a: g[[j for j in gs if j in g]].mean(1) for a, gs in sets.items()})

        ref = convert(base)
        for key in use:
            v = t[t.model == key].pivot(index="pair", columns="arm", values="sid")
            assert v.case.is_unique and v.control.is_unique and y.columns.is_unique
            z = y.loc[list(v.control) + list(v.case)].reset_index(drop=True)
            g = align(z, base)
            print(key, z.shape, "missing", set(required) - set(z))
            scores = pd.DataFrame(
                {a: g[[j for j in gs if j in g]].mean(1) for a, gs in sets.items()}
            )
            for a, gs in sets.items():
                coverage.append(dict(model=key, panel=a, genes="|".join([j for j in gs if j in g])))
            scores = align(scores, ref)
            assert np.isfinite(scores.values).all()
            yout[key] = (
                scores.iloc[: len(v)].reset_index(drop=True),
                scores.iloc[len(v) :].reset_index(drop=True),
            )
    save(coverage, "trial_genes")
    pd.to_pickle(yout, "trials.pkl")


def test():
    yout = pd.read_pickle("trials.pkl")
    v0 = pd.read_pickle("private.pkl")
    dct = {k: (u, v, []) for k, (u, v) in yout.items()}
    b0, l0, b, l = v0["PsO", 12]
    dct["PsO"] = (l0, l, [l0.Drug])
    out = []
    rows = []
    tst = []
    co = []
    for label, (u, s, c) in dct.items():
        y = s - u
        X = st.zscore(y.Innate)
        Y = st.zscore(y.CXCL)
        for feat in ["Early", "S100clean", "Effector"]:
            ctrl = c + [u.Innate, u.CXCL, u[feat]] + [y[q] for q in ["M", "T", "E", "F"]]
            f = sm.OLS(st.zscore(y[feat]), np.column_stack([X, Y, np.ones(len(X)), *ctrl])).fit(
                cov_type="HC3", use_t=True
            )
            for tag, ctr in [("Innate", [1, 0]), ("CXCL", [0, 1]), ("Difference", [1, -1])]:
                q = f.t_test(np.r_[ctr, np.zeros(len(f.params) - 2)])
                lo, hi = q.conf_int()[0]
                out.append(
                    dict(
                        source=label,
                        n=len(y),
                        target=feat,
                        key=tag,
                        beta=q.effect.item(),
                        lo=lo,
                        hi=hi,
                        p=q.pvalue.item(),
                    )
                )
        for a, j in [("Early", "S100"), ("Four", "S100clean"), ("Four", "Early")]:
            co.append(
                dict(
                    source=label,
                    panel=a,
                    partner=j,
                    **rfit(y[a], y[j], c + [u[a], u[j]] + [y[q] for q in ["M", "T", "E", "F"]]),
                )
            )
        for feat in ["Four", "S100", "Early", "Effector", "M", "S100clean", "Innate", "CXCL"]:
            rows.append(dict(source=label, key=feat, **one(y[feat])))
    for a in ["Four", "Early", "S100", "S100clean", "Effector", "Innate", "CXCL", "M"]:
        v, w = [yout[key] for key in ["A1073", "A1074"]]
        y, z = [v[1][a] - v[0][a], w[1][a] - w[0][a]]
        fx = st.ttest_ind(y, z, equal_var=False)
        lo, hi = fx.confidence_interval()
        tst.append(
            dict(
                key=a,
                n_drug=len(y),
                n_placebo=len(z),
                diff=y.mean() - z.mean(),
                lo=lo,
                hi=hi,
                p=fx.pvalue,
            )
        )
    print(save(tst, "placebo", True).round(4))
    print(save(out, "trial_split", True).query('key=="Difference"').round(4).to_string(index=False))
    print(save(co, "trial_links", True).round(4).to_string(index=False))
    save(rows, "trial_shifts", True)


if __name__ == "__main__":
    fetch()
    test()
