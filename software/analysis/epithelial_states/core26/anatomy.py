from segments import *
from sources import setup, cat


def run():
    z = pd.read_pickle(Q / "bowel.pkl").query('study=="GSE282122"').copy()
    z["donor"] = z.pid.str.replace("GSE282122_", "")
    x, d = pd.read_pickle(W / "core24/private/link.pkl")
    a = z.merge(
        d[["donor", "site", "Hist", "Endo", "R", "Both", "Nancy", "unit", "unit_end"]],
        on=["donor", "site"],
        validate="1:1",
    )
    assert len(a) == 88 and a.groupby("pid").Nancy.nunique().max() == 1
    for c in ["Hist", "Endo", "R", "Both", "Nancy"]:
        assert a.groupby("pid")[c].nunique().max() == 1
    markers = axes + epi + ["Gland", "Myeloid stress", "Injury", "Enterocyte"]
    ad = a.groupby("pid")[
        ["Hist", "Endo", "R", "Both", "Nancy"] + markers + ["change " + j for j in markers]
    ].mean()
    t = []
    for k in markers:
        for e in ["Hist", "Endo", "R", "Both", "Nancy"]:
            for mode, p in [("Change", "change "), ("Index", "")]:
                h = ad[[e, p + k]].dropna()
                b = h[e] if e != "Nancy" else -h[e]
                r = corr(h[p + k].rank(), b.rank())
                t.append(dict(readout=e, exposure=mode, measure=k, people=len(h), **r))
    print(save(t, "gut_patient", "exposure").nsmallest(5, "p").round(4).to_string(index=False))
    # Cross-assay mapping. Shares reported only for measured signal in each person.
    out = []
    fraction = []
    for c in ["278330", "228421", "282122"]:
        for info, x, _ in setup(c):
            lin = x.cluster.map(cat.lineage)
            assert not lin.isna().any()
            x["origin"] = lin.where(
                lin.isin(["Epithelial", "MonoMac", "Neutrophil", "Fibroblast", "Endothelial"]),
                "Other",
            )
            g = ["S100A7", "S100A8", "S100A9", "PI3", "LCN2", "SERPINB3", "SERPINB4"]
            x["Defense"] = x[g].sum(axis=1)
            x["Gland"] = x[panels["Gland"]].sum(axis=1)
            cols = g + ["Defense", "Gland"]
            for visit, t in x.groupby("visit"):
                ids = ["donor", "site"]
                den = t.groupby(ids)[cols].sum()
                for src in [
                    "Epithelial",
                    "MonoMac",
                    "Neutrophil",
                    "Fibroblast",
                    "Endothelial",
                    "Other",
                ]:
                    sub = (
                        t[t.origin == src].groupby(ids)[cols].sum().reindex(den.index, fill_value=0)
                    )
                    h = (100 * sub / den.replace(0, np.nan)).groupby("donor").mean()
                    for name, v in h.items():
                        if v.count() >= 4:
                            out.append(
                                dict(
                                    study=info[0],
                                    cohort=info[-1],
                                    visit="Baseline" if not visit else "Follow-up",
                                    lineage=src,
                                    measure=name,
                                    people=v.count(),
                                    share=v.mean(),
                                    median=v.median(),
                                )
                            )
    k = save(out, "cross_origins")
    sums = k.groupby(["cohort", "visit", "measure"]).share.sum()
    assert np.allclose(sums, 100)
    print(
        k.query("visit=='Follow-up' and measure=='Defense'")
        .pivot(index="cohort", columns="lineage", values="share")
        .round(1)
    )


if __name__ == "__main__":
    run()
