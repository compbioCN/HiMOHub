"""Source-level tests of distribution and case-control differences."""

from score import *
from scipy.stats import binomtest


def test(vals):
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    n = len(v)
    pos = sum(v > 0)
    nz = np.count_nonzero(v)
    m = v.mean() if n else np.nan
    se = v.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
    ci = t.ppf(0.975, n - 1) * se if n > 1 else np.nan
    return dict(
        sources=n,
        positive=pos,
        mean=m,
        lo=m - ci,
        hi=m + ci,
        p=2 * t.sf(abs(m / se), n - 1) if n >= 5 and se > 1e-12 else np.nan,
        p_sign=binomtest(pos, nz).pvalue if nz and n >= 5 else np.nan,
    )


def arms(df):
    yield "All", df
    yield "Earlier", df[df.added == 0]
    yield "Added", df[df.added == 1]
    yield "Added unused", df[(df.added == 1) & ~df.discov_prior]
    yield "Blood", df[df.compartment == "Blood"]
    yield "Tissue", df[df.compartment == "Tissue"]


def analyze():
    c, m, _ = metadata()
    c["origin_prior"] = c.source_id.isin(read(path(40, "origin/source_key.tsv")).source)
    c["discov_prior"] = (
        c.origin_prior | c.discovery | c.previous_multicell.ne("No") | c.legacy_DE_source
    )
    c["class_design"] = np.select(
        [
            c.control_design,
            c.paired.eq(1) & c.reference.str.lower().str.endswith(("base", "baseline", "t0")),
            c.paired.eq(1),
        ],
        ["Case vs study control", "Follow-up vs baseline", "Paired tissue state"],
        "Other comparison",
    )
    save(c, "contrasts.tsv")
    p0 = read(D / "signatures.tsv").merge(
        read(path(40, "origin/programs.tsv")), left_on="program", right_on="name"
    )
    assert len(p0) == 85 and all(
        set(r.symbols.split("|")) == set(r.genes.split("|")) for r in p0.itertuples()
    )
    x = pd.read_pickle(D / "private_scores.pkl")
    k = ["contrast", "donor", "group"]
    y = x[x.cluster == "MonoMac"].merge(
        x[x.cluster == "T"], on=k, suffixes=["_M", "_T"], validate="one_to_one"
    )
    for p in ["IFN", "S100"]:
        y[p] = y[p + "_M"] / (y[p + "_M"] + y[p + "_T"])
    y = y.dropna(subset=["IFN", "S100"]).copy()
    y["gap"] = y.S100 - y.IFN
    summarize = (
        y.groupby(["contrast", "group"])
        .agg(n=("gap", "size"), IFN=("IFN", "mean"), S100=("S100", "mean"), gap=("gap", "mean"))
        .reset_index()
        .merge(c)
    )
    save(summarize, "weight_arms.tsv")
    # Match the case and reference groups within contrasts, avoiding repeated controls across analyses.
    pair = summarize[summarize.group == 1].merge(
        summarize[summarize.group == 0][["contrast", "n", "IFN", "S100", "gap"]],
        on="contrast",
        suffixes=["_case", "_ref"],
        validate="one_to_one",
    )
    pair = pair[
        (pair.n_case >= 3) & (pair.n_ref >= 3) & pair.control_design & pair.eligible_source
    ].copy()
    pair["gap_interaction"] = pair.gap_case - pair.gap_ref
    pair["gap_overall"] = (pair.gap_case + pair.gap_ref) / 2
    for p in ["IFN", "S100"]:
        pair[p + "_overall"] = (pair[p + "_case"] + pair[p + "_ref"]) / 2
    metrics = [
        "IFN_overall",
        "S100_overall",
        "gap_overall",
        "gap_case",
        "gap_ref",
        "gap_interaction",
    ]
    # Equal contrast then project then source weights. Contrasts never treated as independent studies.
    out = []
    q = []
    for group, f in arms(pair):
        src = f.groupby(["source_id", "id"])[metrics].mean().groupby("source_id").mean()
        out.append(src.reset_index().assign(subset=group))
        for field in metrics[2:]:
            q.append(
                dict(
                    subset=group,
                    endpoint=field,
                    contrasts=len(f),
                    projects=f.id.nunique(),
                    IFN=src.IFN_overall.mean(),
                    S100=src.S100_overall.mean(),
                    **test(src[field]),
                )
            )
    save(pd.concat(out), "source_weights.tsv")
    z = pd.DataFrame(q)
    z["q"] = bh(z.p)
    z["q_sign"] = bh(z.p_sign)
    save(z, "weight_summary.tsv")
    print(z[z.endpoint == "gap_overall"].to_string(index=False))
    # Don't infer joint disease effects from technical or time comparisons. Survey case-control contrasts only.
    a = (
        pd.read_table(D / "programs.tsv.gz")
        .merge(m[["key", "contrast", "cluster", "level", "n_case", "n_ref"]])
        .merge(c)
    )
    print("n rows", len(a), "valid", a.p.notna().sum())
    screen = a[
        a.control_design & a.eligible_source & a.level.isin(["all", "class"]) & a.p.notna()
    ].copy()
    out = []
    candidates = []
    for subset, f in arms(screen):
        src = (
            f.groupby(["source_id", "id", "cluster", "program"])
            .delta.mean()
            .groupby(["source_id", "cluster", "program"])
            .mean()
            .reset_index()
        )
        candidates.append(src.assign(subset=subset))
        for (cluster, program), g in src.groupby(["cluster", "program"]):
            out.append(dict(subset=subset, cluster=cluster, program=program, **test(g.delta)))
    save(pd.concat(candidates), "source_contrasts.tsv.gz")
    z = pd.DataFrame(out)
    z["q"] = bh(z.p)
    z["q_by_subset_cell"] = z.groupby(["subset", "cluster"]).p.transform(bh)
    save(z, "summary.tsv")
    print(
        z[
            (z.subset.isin(["All", "Added", "Added unused"]))
            & (z.cluster.isin(["T", "MonoMac", "Total"]))
            & z.program.isin(p0.program[:2])
        ].to_string(index=False)
    )
    by = (
        c.groupby(["class_design", "added"])
        .agg(
            projects=("id", "nunique"),
            sources=("source_id", "nunique"),
            contrasts=("contrast", "size"),
            models=("models", "sum"),
            paired=("paired", "sum"),
        )
        .reset_index()
    )
    print(by.to_string(index=False))
    save(by, "designs.tsv")
    save(a[a.program.isin(p0.program[:2])], "focus.tsv.gz")


if __name__ == "__main__":
    analyze()
