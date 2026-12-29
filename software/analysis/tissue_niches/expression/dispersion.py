"""Reference comparison of state location and dispersion across sources."""

from matrix import *
import scipy.stats as st
from scipy.special import digamma
from scipy.spatial.distance import pdist

df = pd.read_pickle(Q / "scores.pkl")
clin = pd.read_pickle(Q / "clinical.pkl")
g = pd.read_pickle(Q / "genes.pkl")
assert df.subject.equals(clin.subject)
obs = tk.set_index("block")


def unbiased(logratio, df1, df0):
    # Small sample correction for a log SD ratio under Gaussian sampling.
    def bias(r):
        return 0.5 * (digamma(r / 2) - np.log(r / 2))

    return logratio - bias(df1) + bias(df0)


def scale0(y, mask):
    # Common scale based on pooled within-arm SD.
    y = y - y.groupby(mask).transform("mean").mean()
    res = y - y.groupby(mask).transform("mean")
    return y / np.sqrt(res.pow(2).sum() / (len(y) - 2))


genes = {r.short: set(r.genes.split("|")) - set(excluded) for r in catalog.itertuples()}
pairs = {
    "S100 versus IFN": ("S100 response", "IFN response"),
    "S100 versus cytotoxicity": ("S100 response", "Cytotoxicity"),
}
rows = []
info = []
gene_lists = []
for k, d in df.groupby("source"):
    x = g.loc[d.index].dropna(axis=1)
    b = d.arm.eq("case")
    n1 = b.sum()
    n0 = len(d) - n1
    s = obs.loc[k]
    c = clin.loc[d.index]
    linked = c.loc[b, "linked"].all()
    info.append(
        [
            s.project,
            k,
            s.disease_id,
            s.compartment,
            s.assay,
            s.group1,
            s.group0,
            s.unit,
            n1,
            n0,
            int(c.loc[b, "linked"].sum()),
            int(c.loc[~b, "linked"].sum()),
            s.covariates,
        ]
    )
    for spec in ["pooled", "case"]:
        if spec == "pooled":
            a = scale0(x, b)
        else:
            a = x
        signals = {"Intensity": a[excluded].mean(1), "Balance": a[pair1].mean(1) - a[pair2].mean(1)}
        for name, (p1, p2) in pairs.items():
            y = []
            for f, g2 in [(p1, p2), (p2, p1)]:
                members = sorted(genes[f] - genes[g2])
                m = a.columns.intersection(members)
                assert len(m) >= max(4, len(members) * 2 / 3)
                if spec == "pooled":
                    gene_lists.append([s.project, name, f, len(members), len(m), "|".join(m)])
                v = a[m].mean(1)
                y.append(v)
            signals[name] = y[0] - y[1]
        for key, y in signals.items():
            assert np.isfinite(y).all()
            for adj in [False, True]:
                if adj and key == "Intensity":
                    continue
                stat = []
                for group in [b, ~b]:
                    u = y.loc[group].values
                    design = np.ones((len(u), 1))
                    if adj:
                        design = np.column_stack([design, signals["Intensity"].loc[group]])
                    coef = np.linalg.lstsq(design, u, rcond=None)[0]
                    res = u - design @ coef
                    r = len(u) - design.shape[1]
                    sd = np.linalg.norm(res) / np.sqrt(r)
                    gini = pdist(res[:, None]).mean() * np.sqrt((len(u) - 1) / r)
                    stat.append([u.mean(), r, sd, gini])
                (m1, r1, v1, g1), (m0, r0, v0, g0) = stat
                shift = (
                    (m1 - m0) / np.sqrt(((n1 - 1) * v1**2 + (n0 - 1) * v0**2) / (n0 + n1 - 2))
                    if not adj
                    else np.nan
                )
                ratio = unbiased(np.log(v1 / v0), r1, r0)
                rows.append(
                    [
                        s.project,
                        k,
                        s.disease_id,
                        s.compartment,
                        s.assay,
                        bool(linked),
                        n1,
                        n0,
                        spec,
                        key,
                        adj,
                        shift,
                        ratio,
                        np.log(g1 / g0),
                    ]
                )
info = pd.DataFrame(
    info,
    columns="project source disease site assay disease_arm reference unit cases controls case_linked reference_linked covariates".split(),
)
out(info, "Tissue_sources")
out(
    pd.DataFrame(gene_lists, columns="project contrast program eligible measured genes".split()),
    "Dispersion_genes",
)
res = pd.DataFrame(
    rows,
    columns="project source disease site assay case_ids cases controls scale axis adjusted shift log_sd log_gini".split(),
)
out(res, "State_dispersion")
L = []
for (spec, key, adj), d in res.groupby(["scale", "axis", "adjusted"]):
    for label, m, group in [
        ("All", d, "source"),
        ("Diseases", d, "disease"),
        ("Case ID", d[d.case_ids], "source"),
        ("Larger reference", d[d.controls >= 10], "source"),
    ]:
        for measure in ["shift", "log_sd", "log_gini"]:
            if measure == "shift" and adj:
                continue
            vals = m.groupby(group)[measure].mean()
            test = st.ttest_1samp(vals, 0)
            lo, hi = test.confidence_interval()
            x = np.array([vals.mean(), lo, hi])
            if measure != "shift":
                x = np.exp(x)
            L.append(
                [
                    spec,
                    key,
                    adj,
                    label,
                    measure,
                    len(m),
                    len(vals),
                    m.cases.sum(),
                    m.controls.sum(),
                    *x,
                    test.pvalue,
                ]
            )
summary = pd.DataFrame(
    L,
    columns="scale axis adjusted scope measure sources units cases controls estimate lo hi p".split(),
)
summary["q"] = summary.groupby(["scale", "scope", "measure"]).p.transform(
    st.false_discovery_control
)
out(summary, "Dispersion_summary")
print(summary.query("scale=='pooled' and scope=='All'").round(4).to_string(index=False))
