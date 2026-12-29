from anchors import *


def compare():
    A = pd.read_pickle("anchors.pkl")
    effect = []
    mid = []
    dynamic = []
    coupling = []
    for label, (V, U, arm) in A.items():
        wk = U.columns.max()
        for key in ["Axis", "Ratio", "IFN"]:
            y = V[key]
            if key != "IFN":
                for w in y:
                    t = y[w]
                    lo, hi = st.t.interval(0.95, len(t) - 1, loc=t.mean(), scale=st.sem(t))
                    mid.append(
                        dict(site=label, feature=key, week=w, n=len(t), mean=t.mean(), lo=lo, hi=hi)
                    )
            if label == "UC colon":
                x = pd.DataFrame(dict(start=y[0], active=arm.eq("golimumab").astype(int)))
                effect.append(
                    dict(
                        outcome=key,
                        active=int(x.active.sum()),
                        **coeff(y[wk] - y[0], sm.add_constant(x), "active"),
                    )
                )
            if label == "PsO skin":
                b = A["PsO blood"][0][key]
                s = y
                for w in [1, 12]:
                    x = s[w] - s[0]
                    z = b[w] - b[0]
                    coupling.append(dict(feature=key, week=w, **pair(x, z)))
                    for grp, j in arm.groupby(arm):
                        d = x[j.index] - z[j.index]
                        t = st.ttest_1samp(d, 0)
                        lo, hi = t.confidence_interval()
                        dynamic.append(
                            dict(
                                feature=key,
                                week=w,
                                drug=grp,
                                n=len(d),
                                gap=d.mean(),
                                lo=lo,
                                hi=hi,
                                p=t.pvalue,
                            )
                        )
        if label == "UC colon":
            x = pd.DataFrame(dict(start=U[0], active=arm.eq("golimumab").astype(int)))
            effect.append(
                dict(
                    outcome="Mayo",
                    active=int(x.active.sum()),
                    **coeff(U[wk] - U[0], sm.add_constant(x), "active"),
                )
            )
    print(save(effect, "uc_control", True))
    print(save(dynamic, "arm_gap", True))
    print(save(coupling, "psoriasis", True))
    print(save(mid, "visits38", False))
    for k in ["PsO skin", "PsO blood"]:
        print(k, A[k][0].agg(["min", "max"]).round(3).to_string())
    print(pd.read_pickle("histo.pkl").groupby("dx").agg(["min", "max"]))


if __name__ == "__main__":
    compare()
