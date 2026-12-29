from paired import *


def compare():
    out = []
    ancillary = []
    ra = []
    for idx, (b0, l0, b, l) in pd.read_pickle("private.pkl").items():
        k, w = idx
        v = l - l0
        t = b - b0
        cov = [l0.Drug] if k == "PsO" else []
        for y in ["Early", "S100clean", "Effector"]:
            for mode in ["Base", "Markers"]:
                x = v.Innate
                c = v.CXCL
                adjust = [t.Innate, t.CXCL, l0.Innate, l0.CXCL, l0[y], *cov]
                if mode == "Markers":
                    adjust += [v[m] for m in ["M", "T", "E", "F"] if m in v] + [t[y]]
                X = np.column_stack([st.zscore(x), st.zscore(c), np.ones(len(v)), *adjust])
                Z = st.zscore(v[y])
                assert np.linalg.matrix_rank(X) == X.shape[1]
                obj = sm.OLS(Z, X).fit(cov_type="HC3", use_t=True)
                for tag, contr in zip(["Innate", "CXCL", "Difference"], [[1, 0], [0, 1], [1, -1]]):
                    f = obj.t_test(np.r_[contr, np.zeros(X.shape[1] - 2)])
                    lo, hi = f.conf_int()[0]
                    out.append(
                        dict(
                            cohort=k,
                            time=w,
                            target=y,
                            mode=mode,
                            effect=tag,
                            n=len(v),
                            beta=f.effect.item(),
                            lo=lo,
                            hi=hi,
                            p=f.pvalue.item(),
                        )
                    )
        if k == "PsO":
            for arm, code in [("Ada", 1), ("Ust", 0)]:
                sel = l0.Drug == code
                for name in ["Four", "Early", "S100", "Axis", "Ratio", "Effector"]:
                    ancillary.append(
                        dict(time=w, arm=arm, key=name, **one(v[name][sel] - t[name][sel]))
                    )
    z = pd.DataFrame(out)
    z["q"] = z.groupby(["mode", "cohort"]).p.transform(st.false_discovery_control)
    print(
        save(z, "contrast")
        .query("cohort=='PsO' and mode=='Markers'")
        .round(5)
        .to_string(index=False)
    )
    print(z.query("cohort!='PsO' and mode=='Markers' and q<.05").round(5).to_string(index=False))
    save(ancillary, "arm", True)


if __name__ == "__main__":
    compare()
