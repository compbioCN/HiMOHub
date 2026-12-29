from trial import *
import io, subprocess


def data(label, outcome):
    code = (
        """m=readRDS('../../discovery_cohort/results/"""
        + label
        + """/normalized.rds')
 ix=m$symbol %in% c("""
        + ", ".join("'" + g + "'" for g in genes)
        + """)
 x=m$expression[ix,,drop=FALSE]
 rownames(x)=m$symbol[ix]
 stopifnot(ncol(x)==nrow(m$samples),identical(colnames(x),as.character(m$samples$sample_id)),!anyDuplicated(rownames(x)))
 write.table(data.frame(m$samples[,c('subject','time','arm','"""
        + outcome
        + """')],t(x),check.names=FALSE),file='',sep='\t',quote=FALSE,row.names=FALSE)"""
    )
    d = pd.read_table(
        io.StringIO(subprocess.check_output(["Rscript", "--vanilla", "-e", code], text=True)),
        dtype={"time": str},
    )
    d = d.rename(columns={"time": "visit", outcome: "outcome"})
    d.visit = d.visit.replace({"pre": "0", "post": "12"}).astype(int)
    print(label, len(d), d.outcome.isna().sum(), d.subject.nunique())
    assert (d.groupby("subject").arm.nunique() == 1).all() and not d.duplicated(
        ["subject", "visit"]
    ).any()
    return d


def project_scores(d, w):
    base = d[d.visit == 0].index

    def norm(a):
        b = a.loc[base]
        return (a - b.mean()) / np.maximum(b.std(), 1e-8)

    m = norm(d[[k for k in genes if k in d]])
    panel = score(m, {k: panels[k] for k in features})
    side = norm(pd.DataFrame(norm(panel).values @ w, index=m.index))
    return d[["visit", "subject", "outcome", "arm"]].join(
        pd.DataFrame(
            dict(
                Axis=norm(side.mean(1)),
                Ratio=norm(panel.Treg - panel["MAIT-like"]),
                IFN=norm(panel.IFN),
            )
        )
    )


def leave_ra():
    t = matrix()
    keys = [k for k in t if k not in hold and not k.startswith("RA")]
    M = np.mean([t[k][0].T @ t[k][1] / (len(t[k][0]) - 1) for k in keys], axis=0)
    U, _, V = decompose(M)
    return fit_rna(t, keys, U[0], V[0])


def projection():
    w = read(P / "weights.tsv").set_index("feature").loc[features, ["rna_T", "rna_M"]].values
    alt = leave_ra()
    out = []
    rna = []
    ps = {}
    coverage = []
    cache = {}
    for k, s, nm in [
        ("PSO_tx_skin", "pasi", "PsO skin"),
        ("PSO_tx_blood", "pasi", "PsO blood"),
        ("UC_tx", "mayo", "UC colon"),
        ("RA_tx", "das28", "RA joint"),
    ]:
        d = data(k, s)
        for a in features:
            coverage.append(
                dict(
                    tissue=nm,
                    feature=a,
                    available=len(set(panels[a]) & set(d)),
                    defined=len(panels[a]),
                )
            )
        z = project_scores(d, w if k != "RA_tx" else alt)
        u = z.pivot(index="subject", columns="visit", values="outcome")
        top = max(u.columns)
        arm = z.groupby("subject").arm.first()
        Y = z.pivot(index="subject", columns="visit", values=["Axis", "Ratio", "IFN"])
        if k.startswith("PSO"):
            ps[nm] = [Y, u, arm]
        cache[nm] = (Y.reset_index(drop=True), u.reset_index(drop=True), arm.reset_index(drop=True))
        for time in sorted(set(z.visit)):
            t = Y.xs(time, axis=1, level=1)
            b = Y.xs(0, axis=1, level=1)
            if time != 0:
                for j in t:
                    f = st.ttest_rel(t[j], b[j])
                    l, h = f.confidence_interval()
                    rna.append(
                        dict(
                            tissue=nm,
                            week=time,
                            feature=j,
                            n=len(t),
                            mean=(t[j] - b[j]).mean(),
                            lo=l,
                            hi=h,
                            p=f.pvalue,
                        )
                    )
            for test in ["Baseline", "Initial"] if time == 0 else ["Change"]:
                y = u[0] if test == "Baseline" else u[top] - u[0]
                X = pd.get_dummies(arm, drop_first=True, dtype=float)
                if test != "Baseline":
                    X["start_outcome"] = u[0]
                y = st.zscore(y, nan_policy="omit")
                if test == "Change":
                    X = X.join(b[["Axis", "Ratio"]].add_prefix("start_"))
                scores = scale(t - b if test == "Change" else t)
                X = sm.add_constant(X.join(scores[["Axis", "Ratio"]]))
                good = X.notna().all(1) & np.isfinite(y)
                for key in ["Axis", "Ratio"]:
                    out.append(
                        dict(
                            tissue=nm,
                            endpoint=s,
                            measure=test,
                            week=time,
                            feature=key,
                            **coeff(y[good], X[good], key),
                        )
                    )
    assert ps["PsO blood"][1].equals(ps["PsO skin"][1])
    assert ps["PsO blood"][2].equals(ps["PsO skin"][2])
    pd.to_pickle(cache, "anchors.pkl")
    print(save(rna, "rna_change", True).round(4).to_string(index=False))
    print(save(out, "activity", True).round(4).to_string(index=False))
    save(coverage, "coverage")
    rows = []
    for time in [1, 12]:
        for key in ["Axis", "Ratio", "IFN"]:
            skin, blood = [
                ps[nm][0][key][time] - ps[nm][0][key][0] for nm in ["PsO skin", "PsO blood"]
            ]
            t = st.ttest_rel(skin, blood)
            lo, hi = t.confidence_interval()
            rows.append(
                dict(
                    week=time,
                    feature=key,
                    n=len(skin),
                    r=skin.corr(blood),
                    gap=skin.mean() - blood.mean(),
                    lo=lo,
                    hi=hi,
                    p=t.pvalue,
                )
            )
    print(save(rows, "skin_gap", True).round(4))


if __name__ == "__main__":
    projection()
