from analyses import *


def comp(x, y=None):
    x = np.array(x)
    if y is not None:
        y = np.array(y)
    dif = x.mean() - (0 if y is None else y.mean())
    res = ss.ttest_1samp(x, 0) if y is None else ss.ttest_ind(x, y, equal_var=False)
    return [dif, *res.confidence_interval(), res.pvalue]


def skin():
    pp = read(top / "cohort_inventory/therapy/series_pairs.tsv")
    primary = ["GSE201827_Secukinumab_84", "GSE178228_Ixekizumab_28", "GSE268958_Brodalumab_84"]
    rows = []
    tests = []
    ctrl = []
    cov = []
    for k in ["201827", "178228", "268958"]:
        x = pd.read_csv(prev / "data" / f"{k}_rank.tsv.gz", sep="\t", index_col=0).T
        sigs = {
            j: [g for g in v if g in x]
            for j, v in gene_sets.items()
            if len(set(x) & set(v)) >= 0.8 * len(v)
        }
        for nm, genes in sigs.items():
            cov.append([k, nm, names[nm], len(genes), len(gene_sets[nm]), "|".join(genes)])
            rs = x[genes].mean(1)
            for h, g in pp[pp.series.str.startswith("GSE" + k)].groupby("series"):
                zz = pd.DataFrame({y: g[y].map(rs) for y in ["L0", "N0", "Lt", "Nt"]})
                zz = zz.assign(
                    dL=zz.Lt - zz.L0,
                    dN=zz.Nt - zz.N0,
                    gap=zz.Lt - zz.Nt,
                    vs_base=zz.Lt - zz.N0,
                    series=h,
                    program=nm,
                )
                rows.append(zz)
                for t in ["dL", "dN", "gap", "vs_base"]:
                    y = zz[t].dropna()
                    if len(y) < 3:
                        continue
                    tests.append([h, nm, names[nm], t, len(y), *comp(y)])
    save(pd.DataFrame(cov, columns="geo program lead mapped total genes".split()), "skin_mapping")
    x = pd.concat(rows)
    save(x, "skin_scores")
    w = pd.DataFrame(tests, columns="series program lead contrast n effect lo hi p".split())
    w["q"] = fdr(w.p)
    a = x[x.series.eq(primary[0])]
    b = x[x.series.eq("GSE201827_Placebo_84")]
    for k, grp in a.groupby("program"):
        g = b[b.program == k]
        for t in ["dL", "dN", "gap", "dL-dN"]:

            def fn(s):
                return s.dL - s.dN if t == "dL-dN" else s[t]

            ctrl.append([k, names[k], t, len(grp), len(g), *comp(fn(grp), fn(g))])
    c = pd.DataFrame(
        ctrl, columns="program lead contrast n_active n_placebo effect lo hi p".split()
    )
    c["q"] = fdr(c.p)
    save(c, "skin_control")
    save(w, "skin_all")
    pt = w[w.series.isin(primary) & (w.contrast == "dL")].pivot(
        index=["program", "lead"], columns="series", values=["effect", "p"]
    )
    pt.columns = [a + "_" + b.split("_")[1] for a, b in pt.columns]
    pt = pt.dropna()
    p = pt.filter(regex="^p_").max(1)
    d = pt.filter(regex="^effect_")
    pt["joint"] = np.where((np.sign(d).nunique(1) == 1), p, 1.0)
    pt["q"] = fdr(pt.joint)
    print("joint", pt.query("q<0.05").sort_values("q").round(3).to_string())
    save(pt.reset_index(), "skin_three")
    print("CTRL", c.query("contrast=='dN' and q<.05").round(3).to_string())


def therapy():
    t = rd("treatment")
    t = t[t.role.eq("active") & t.paired.eq(1)].copy()
    print(t.block.nunique(), t.disease_id.nunique(), t.model.nunique(), t.project.nunique())
    # representative per block, tissue, program. choose max paired n then latest available time point, deterministic label as tiebreaker
    rows = []
    t["time"] = t.visit.str.extract(r"([\d]+)")[0].astype("float").fillna(0)
    t = t[
        ~t.site.fillna("")
        .str.lower()
        .str.contains("pbmc|blood|t cell|monocyte|cd4|lymph|dendri|interferon", regex=True)
        & ~t.tissue.fillna("")
        .str.lower()
        .str.contains("pbmc|blood|t cell|monocyte|cd4|lymph|dendri", regex=True)
    ]
    d = t.sort_values(["n1", "time", "model"], ascending=[False, False, True]).drop_duplicates(
        ["block", "program"]
    )
    print(
        d[["block", "project", "tissue", "drug", "disease_id"]]
        .drop_duplicates()
        .to_string(index=False)
    )
    save(d, "tissue_models")
    for k, g in d.groupby("program"):
        if len(g) < 5:
            continue
        est = comp(g.effect)
        w = g.groupby("disease_id").effect.mean()
        rows.append(
            [
                k,
                g["first"].iloc[0],
                len(g),
                len(w),
                *est,
                *comp(w),
                g.effect.min(),
                g.effect.max(),
                g.effect.median(),
            ]
        )
    z = pd.DataFrame(
        rows,
        columns="program lead studies diagnoses mean lo hi p dx_mean dx_lo dx_hi dx_p min max med".split(),
    )
    z["q"] = fdr(z.p)
    z["dx_q"] = fdr(z.dx_p)
    print(z.sort_values("q").head(13).round(4).to_string())
    save(z, "tissue_treatment")


if __name__ == "__main__":
    skin()
    therapy()
