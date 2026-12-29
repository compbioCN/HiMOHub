from plan import *
from scipy import stats


def create(fig, extra):
    def put(k, a):
        assert not {"patient", "person", "donor", "id", "pid", "age", "gender", "sex"}.intersection(
            a.columns
        )
        assert len(a) > 0
        a.to_csv("aggregate/" + k + ".tsv", sep="\t", index=False)

    if fig == "X1":
        dist = pd.read_pickle(base / "response_endotypes" / "modules28/private/matched.pkl")
        v = {}
        for id, prog in [("PF004", "IFN"), ("PF001", "Early")]:
            a = np.stack([v for (s, k), v in dist.items() if k == id]).mean(0)
            assert len(a) == 999
            v[prog] = a
        put("Mdistributions", pd.DataFrame(v))
        r = pd.read_table(base / "response_endotypes" / "modules28/private/residuals.tsv")
        x = []
        for L, src, val in zip(
            "GHIJ",
            ["GSE298578", "GSE194078", "GSE296117", "2b81ecc4-6ee"],
            [0.58, 0.84, 0.85, 0.81],
        ):
            y = r[r.source.eq(src)]
            rho = np.dot(y.T_first, y.M_second)
            assert abs(rho - val) < 0.0051
            x.append([L, src, len(y), rho])
        put("Mexamples", pd.DataFrame(x, columns=["panel", "source", "donor_records", "r"]))
    if fig == "S18":
        t = pd.read_table(base / "program_catalog" / "program/donors.tsv", dtype={"dx": str})
        groups = []
        for L, src, line, score in zip(
            "DEFJK",
            ["0e5c75_ileum"] * 3 + ["218acb_blood", "cdabcf_blood"],
            ["T", "B", "MonoMac", "MonoMac.06", "MonoMac.06"],
            ["PF004"] * 3 + ["C1Q"] * 2,
        ):
            s = t[(t.p == src) & (t.cluster == line)]
            g = (
                read("Pannotation_tests")
                .query("panel==@candidate", local_dict={"candidate": "F2" + L})
                .iloc[0]
            )
            assert (
                abs(
                    stats.mannwhitneyu(
                        s.loc[s.dx == "Ref", score], s.loc[s.dx != "Ref", score]
                    ).pvalue
                    / g.pval
                    - 1
                )
                < 1e-6
            )
            for ref, q in s.groupby(s.dx == "Ref"):
                groups.append(
                    [
                        L,
                        src,
                        line,
                        score,
                        "Reference" if ref else "Case",
                        len(q),
                        *np.quantile(q[score], [0.25, 0.5, 0.75]),
                    ]
                )
        put(
            "Pgroups",
            pd.DataFrame(
                groups,
                columns=[
                    "panel",
                    "study_tissue",
                    "cluster",
                    "score",
                    "group",
                    "donors",
                    "Q1",
                    "median",
                    "Q3",
                ],
            ),
        )
    if fig == "X3":
        g = read("Kgenes").query(
            'panel=="Full" and subset=="All" and study in ["GSE171012","GSE304063"]'
        )
        reflist = []
        for k, n in zip(["Shared", "Epithelial", "Myeloid"], [2, 5, 5]):
            z = set.intersection(*[set(v.split("|")) for v in g[g.role == k].genes])
            order = next(iter(g[g.role == k].genes.str.split("|")))
            reflist += [v for v in order if v in z][:n]
        raw = pd.read_pickle(base / "response_endotypes" / "core28/private/pairs.pkl")
        delta = pd.read_pickle(base / "response_endotypes" / "core28/private/change.pkl")
        rows = []
        for code, org in [("171012", "Skin"), ("304063", "Synovium")]:
            b, t, _ = raw[code, org]
            v = delta[code, org, "All", "Full"].sort_values("Shared")
            assert len(v) == 12
            a = read("Kcoupling").query('panel=="Full" and subset=="All" and tissue==@org').iloc[0]
            assert (
                abs(stats.spearmanr(v.Shared, v.Epithelial).statistic - a.rho_epi) < 1e-8
                and abs(stats.spearmanr(v.Shared, v.Myeloid).statistic - a.rho_mye) < 1e-8
            )
            vals = ((t - b) / b.std(ddof=0)).loc[v.index, reflist]
            for label, sl in [
                ("All", slice(None)),
                ("Lower half", slice(0, 6)),
                ("Upper half", slice(6, None)),
            ]:
                y = vals.iloc[sl]
                for gene in reflist:
                    rows.append(
                        [
                            org,
                            label,
                            len(y),
                            gene,
                            float(y[gene].mean()),
                            float(y[gene].median()),
                            float(y[gene].std()),
                        ]
                    )
        put(
            "Kheat",
            pd.DataFrame(
                rows,
                columns=[
                    "tissue",
                    "S100_change_rank",
                    "pairs",
                    "gene",
                    "mean_delta_z",
                    "median_delta_z",
                    "sd_delta_z",
                ],
            ),
        )
    if fig in ("X4", "X9"):
        x, w = pd.read_pickle(base / "response_endotypes" / "clinical28/private/patients.pkl")[0]
        raw, _, z = pd.read_pickle(base / "response_endotypes" / "clinical28/private/models.pkl")["Full"]
        r = raw[raw.nancy.notna()].copy()
        if fig == "X9":
            val = x.loc[x.index[x.Blood.notna()]].copy()
            val["Tissue"] = z.loc[r.index, "S100"].groupby(r.pid).max()
            assert len(val) == 472
            h = val.assign(bucket=pd.cut(val.nancy, [-1, 1, 2, 4], labels=["0–1", "2", "3–4"]))
            rows = []
            for label, g in h.groupby("bucket", observed=True):
                for marker in ["Tissue", "Blood"]:
                    rows.append(
                        [label, marker, len(g), *np.quantile(g[marker], [0.25, 0.50, 0.75])]
                    )
            put(
                "Eboxes",
                pd.DataFrame(rows, columns=["Nancy", "assay", "people", "Q1", "median", "Q3"]),
            )
            seg = r.loc[r.pid.isin(w.query("remit==1").pid)]
            pairs = (
                z.loc[seg.index, "S100"].groupby([seg.pid, seg.nancy.ge(2)]).mean().unstack().values
            )
            assert len(pairs) == 32
            gap = np.diff(pairs, axis=1).ravel()
            put(
                "Ediscordance",
                pd.DataFrame(
                    [
                        [
                            len(pairs),
                            np.mean(pairs[:, 0]),
                            np.mean(pairs[:, 1]),
                            np.median(gap),
                            np.sum(gap > 0),
                            np.sum(gap < 0),
                        ]
                    ],
                    columns=[
                        "people",
                        "mean_inactive",
                        "mean_active",
                        "median_change",
                        "increased",
                        "decreased",
                    ],
                ),
            )
        else:
            g = r[r.groupby("pid").site.transform("nunique").gt(1)]
            y = z.loc[g.index, ["S100", "Epithelial stress", "S100 response"]].copy()
            y -= y.groupby(g.pid).transform("mean")
            assert len(y) == 1089 and g.pid.nunique() == 451
            rows = []
            for prog in ["S100 response", "Epithelial stress"]:
                for group, vals in y.groupby(pd.qcut(y[prog], q=10, labels=False), observed=True):
                    rows.append(
                        [
                            prog,
                            group + 1,
                            len(vals),
                            vals[prog].mean(),
                            vals.S100.mean(),
                            *np.quantile(vals.S100, [0.25, 0.5, 0.75]),
                        ]
                    )
            put(
                "Edeviations",
                pd.DataFrame(
                    rows,
                    columns=[
                        "program",
                        "decile",
                        "biopsies",
                        "program_mean",
                        "S100A8_A9_mean",
                        "Q1",
                        "median",
                        "Q3",
                    ],
                ),
            )
    if fig == "S94":
        rows = []
        for sid, m in pd.read_pickle(base / "clinical_and_agent_studies" / "clinical29/private/longitudinal.pkl").items():
            for prog in ("IFN", "S100", "A8/A9"):
                y = (
                    m.pivot(index="person", columns="visit", values=prog)[["W0", "W52"]]
                    .dropna()
                    .values
                )
                g = (
                    read("Ychange")
                    .query("study==@sid and panel==@prog and group=='All pairs'")
                    .iloc[0]
                )
                assert (
                    g.n == len(y) and abs(stats.ttest_rel(y[:, 1], y[:, 0]).pvalue / g.p - 1) < 1e-6
                )
                rows.append([sid, prog, len(y), *y.mean(axis=0), *y.std(axis=0, ddof=1)])
        put(
            "Ymeans",
            pd.DataFrame(
                rows,
                columns=[
                    "study",
                    "program",
                    "people",
                    "mean_baseline",
                    "mean_week52",
                    "sd_baseline",
                    "sd_week52",
                ],
            ),
        )


if __name__ == "__main__":
    for f in ["X1", "X3", "X4", "X9", "S94", "S18"]:
        create(f, [])
        print("OK", f)
