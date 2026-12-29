from base import *
from treatment import src, pa
from scipy.optimize import minimize_scalar


def all_visits(y):
    """Profile likelihood for Y_it = b_t + u_i + e_it, compound symmetry."""
    d = y.copy()
    yy = d.gap.values
    X = np.column_stack([d.group.eq(k).values for k in ["Sec12", "Sec52"]]).astype(float)
    Z = pd.get_dummies(d.person).to_numpy(float)
    K = Z @ Z.T

    def fit(rho):
        V = np.eye(len(d)) * (1 - rho) + rho * K
        P = np.linalg.inv(V)
        cov = np.linalg.inv(X.T @ P @ X)
        coef = cov @ X.T @ P @ yy
        e = yy - X @ coef
        sig = e @ P @ e / len(e)
        return np.linalg.slogdet(V)[1] + len(e) * np.log(sig), coef, cov * sig

    res = minimize_scalar(lambda r: fit(r)[0], method="bounded", bounds=(0, 0.999))
    nll, coef, cov = fit(res.x)
    return coef, np.sqrt(np.diag(cov)), res.x


def tx():
    s = get("skin")
    a = s[s.group.str.startswith("Sec") & s.program.eq("SK1")]
    est, se, rho = all_visits(a)
    print("icc", rho, est, se)
    extra = get("missing")
    gap = extra[extra.feature == "gap"].copy()
    save(
        pd.concat(
            [
                gap,
                pd.DataFrame(
                    dict(
                        arm=["Sec12", "Sec52"],
                        subset="Mixed model",
                        feature="gap",
                        n=36,
                        estimate=est,
                        rho=rho,
                        se=se,
                    )
                ),
            ]
        ),
        "gap",
    )
    series = load(src / "series.tsv")
    models = load(src / "models.tsv")
    assert len(s) == s.groupby(["group", "program", "person"]).ngroups
    visits = []
    for k, g in s[s.program == "SK1"].groupby("group"):
        series0 = series[series.series == g.series.iloc[0]].iloc[0]
        assert len(g) == series0.n
        if k in ["Sec12", "Pla12"]:
            model = {"Sec12": "A1073", "Pla12": "A1074"}[k]
            n0 = len(load(src / "members.tsv").query("model==@model").pair.unique())
        elif k in ["Cyc3", "Dup3"]:
            n0 = (
                series[series.series == g.series.iloc[0].replace("four_biopsies", "lesion_pairs")]
                .iloc[0]
                .n
            )
        else:
            n0 = np.nan
        visits.append(
            [
                k,
                series0.project,
                series0.drug,
                series0.visit,
                n0,
                len(g),
                g.Nt.notna().sum(),
                series0.n_ref,
            ]
        )
    save(
        pd.DataFrame(
            visits,
            columns=[
                "group",
                "study",
                "drug",
                "time",
                "paired",
                "baseline_nonlesion",
                "all4",
                "healthy",
            ],
        ),
        "visits",
    )
    save(load(pa / "paired_tissue.tsv"), "psort_tissue")
    # Paired sampling and median plus 95% CI in the same named donor set
    v = get("verse")
    diag = load(pilot / "ibdverse_sensitivity.tsv")
    result = []
    rng = np.random.default_rng(2026)
    for cohort, z in [("all", v), ("same_accession", v[v.same])]:
        u = z.Epi29_MonoMac_ileum - z.Epi29_MonoMac_blood
        x = u[z.status.eq("inflamed")].values
        y = u[z.status.eq("uninflamed")].values

        def bst(x):
            return np.median(rng.choice(x, (3000, len(x))), axis=1)

        res = [
            cohort,
            len(z),
            len(x),
            len(y),
            "raw_median",
            np.median(x) - np.median(y),
            *np.quantile(bst(x) - bst(y), [0.025, 0.975]),
        ]
        result.append(res)
    save(pd.concat([diag, pd.DataFrame(result, columns=diag.columns)]), "adjust")
    for src0, to in [("ibdome_pilot", "partial"), ("ibdome_serum", "serum")]:
        save(load(pilot / (src0 + ".tsv")), to)
    save(load(rootdir / "HiMOHub_phase3_final/multi/protein_flow_sensitivity.tsv"), "flow_sens")
    save(load(pilot / "ibdverse_program.tsv"), "verse_program")
    d = get("ibdome")
    t = get("serum").query("endpoint=='pathology'").copy()
    for dx in ["CD", "UC"]:
        counts = d[d.dx == dx][list(t.OlinkID)].notna().sum().values
        assert np.array_equal(counts, t["n_" + dx].values)
    print(t.p_both.notna().sum())
    q = (
        load(out / "predictions.tsv.gz")
        .query("endpoint=='pathology' and split=='center'")
        .pivot(index="row", columns="features", values="pred")
        .reset_index()
    )
    assert q.shape[0] == len(d)
    save(
        d[["row", "center", "dx", "region", "sampling_procedure", "pathology"]].merge(
            q, on="row", validate="1:1"
        ),
        "center",
    )
    print(get("visits").to_string(index=False))


if __name__ == "__main__":
    tx()
