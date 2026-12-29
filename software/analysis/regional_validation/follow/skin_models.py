from core import *

skin = pd.read_pickle(Q / "skin.pkl")
r = []
s = []
a = []
h = []
each = {}
clinic = []
fixed = []
location = []
ends = ["Local", "S100", "Early", "Tcell", "Keratin", "Joint"]
for k, d in skin.items():
    wk = 16 if k in ["130588", "140684"] else 12
    for w in [wk]:

        def g(ref, w):
            return d[(d.ref == ref) & (d.week == w)].set_index("donor_id")

        f = g(False, 0)
        b = g(True, 0)
        y = g(False, w)
        v = g(True, w)
        ids = f.index.intersection(b.index).intersection(y.index)
        t = f.loc[ids, ["treatment_raw"]].copy()
        assert all((f.loc[ids].treatment_raw == d.loc[ids].treatment_raw).all() for d in [b, y])
        if k == "193128":
            t["treatment_raw"] = f.loc[ids].characteristics_json.str.extract(
                r'dose \(mg\): ([^"]+)'
            )[0]
        elif k == "268958":
            t["treatment_raw"] = "Brodalumab"
        arms = pd.get_dummies(t.treatment_raw, drop_first=True, dtype=float)
        for j in ends:
            t["L" + j] = f[j]
            t["R" + j] = b[j]
            t["F" + j] = y[j]
            t["N" + j] = v[j]
        t["gap"] = t.LLocal - t.RLocal
        t["mu"] = (t.LLocal + t.RLocal) / 2
        t = t.join(arms)
        x = list(arms)
        print(k, len(t), t.treatment_raw.value_counts().to_dict())
        assert all(t.treatment_raw.value_counts() >= 2)
        lab = dict(study="GSE" + k, disease="AD" if wk == 16 else "PsO", week=w)
        h.append(
            dict(
                **lab,
                n=len(t),
                paired=len(t.dropna(subset=["NLocal"])),
                arms=" / ".join(f"{i} ({v})" for i, v in t.treatment_raw.value_counts().items()),
            )
        )
        for j in ends:
            for pred, co in [("gap", "mu"), ("mu", "gap")]:
                r.append(
                    dict(**lab, end=j, predictor=pred, **reg(t, pred, "F" + j, [co] + x, True))
                )
            if t.NLocal.notna().sum() >= 12:
                v0 = t.dropna(subset=["NLocal"]).copy()
                for when, score in [
                    ("Baseline", v0["L" + j] - v0["R" + j]),
                    ("Later", v0["F" + j] - v0["N" + j]),
                ]:
                    test = st.ttest_1samp(score, 0)
                    lo, hi = test.confidence_interval()
                    s.append(
                        dict(
                            **lab,
                            end=j,
                            time=when,
                            n=len(v0),
                            beta=score.mean(),
                            lo=lo,
                            hi=hi,
                            p=test.pvalue,
                        )
                    )
                v0["local_gap"] = v0["F" + j] - v0["N" + j]
                a.append(dict(**lab, end=j, **reg(v0, "gap", "local_gap", ["mu"] + x, True)))
        if "clinical" in y:
            t["clinical0"] = f.clinical
            t["clinical"] = y.clinical
            for pred, co in [("gap", "mu"), ("mu", "gap")]:
                clinic.append(
                    dict(
                        **lab,
                        **reg(
                            t.dropna(subset=["clinical", "clinical0"]),
                            pred,
                            "clinical",
                            [co, "clinical0"] + x,
                            True,
                        ),
                        predictor=pred,
                    )
                )
        each[k] = t
        # Frozen, assessment within the specified follow-up phase. Use study residual correlations as cohort-level effects.
        for j in ends:
            fc = t["F" + j]
            C = sm.add_constant(t[x])
            for predictor in ["LLocal", "RLocal", "gap", "mu"]:
                ix = t[predictor]
                if ix.std() == 0:
                    continue
                f1 = sm.OLS(ix, C).fit().resid
                f2 = sm.OLS(fc, C).fit().resid
                p = st.pearsonr(f1, f2).statistic
                a1 = np.arctanh(p)
                se = 1 / (len(t) - len(x) - 3) ** 0.5
                location.append(
                    dict(
                        **lab,
                        end=j,
                        predictor=predictor,
                        n=len(t),
                        r=p,
                        lo=np.tanh(a1 - 1.96 * se),
                        hi=np.tanh(a1 + 1.96 * se),
                        se=se,
                        p=st.norm.sf(abs(a1 / se)) * 2,
                    )
                )
pd.to_pickle(each, Q / "skin_scored.pkl")
df = save(r, "baseline_forecasts")
print(save(s, "regional_scores").query("time=='Later'").round(4).to_string(index=False))
print(save(a, "repeat_gaps").query("q<.10"))
print(save(clinic, "severity").round(4))
print(df.query("q<.10"))
loc = save(location, "marginal")


def pool(df, key):
    rows = []
    for (j, v), t in df.groupby(["end", "predictor"]):
        w = 1 / t.se**2
        x = t.beta if "beta" in t else np.arctanh(t.r)
        b = x @ w / w.sum()
        se = 1 / np.sqrt(w.sum())
        chi = (w * (x - b) ** 2).sum()
        fn = np.tanh if "r" in t else lambda x: x
        rows.append(
            dict(
                end=j,
                predictor=v,
                n=t.n.sum(),
                studies=len(t),
                beta=fn(b),
                se=se,
                lo=fn(b - 1.96 * se),
                hi=fn(b + 1.96 * se),
                I2=max(0, 1 - (len(t) - 1) / chi),
                p=2 * st.norm.sf(abs(b / se)),
            )
        )
    print(save(rows, key).round(4).to_string(index=False))


pool(df, "pooled_skin")
pool(loc, "marginal_pooled")
