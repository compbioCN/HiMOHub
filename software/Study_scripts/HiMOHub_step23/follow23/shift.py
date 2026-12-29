"""Within-biopsy contribution shift for six genes, across visits."""

from model import *

uc, w, share = pd.read_pickle(Q / "sources_by_cell.pkl")
a = pd.read_pickle(W / "origin22/private/282122.pkl").drop_duplicates("unit").set_index("unit")
arm = a.loc[uc.Pre].inflammation.str[0].values + a.loc[uc.Post].inflammation.str[0].values
rows = []
keep = {}
for m in ["Six"] + panels["Fibroblast inflammation"]:
    q = share["n_" + m]
    for label in ["IN", "II", "NN"]:
        t = uc[arm == label]
        k = q.loc[t.Pre].set_axis(t.index)
        l = q.loc[t.Post].set_axis(t.index)
        ix = k.notna().all(1) & l.notna().all(1)
        k, l = [100 * x[ix].groupby("donor").mean()[["Fibroblast", "MonoMac"]] for x in [k, l]]
        for x in [k, l]:
            x["Difference"] = x.Fibroblast - x.MonoMac
        for y in k:
            d = l[y] - k[y]
            if len(d) < 6 or d.std() == 0:
                continue
            r = stats.ttest_1samp(d, 0)
            rows.append(
                [
                    m,
                    label,
                    y,
                    ix.sum(),
                    len(d),
                    k[y].mean(),
                    l[y].mean(),
                    d.mean(),
                    *r.confidence_interval(),
                    r.pvalue,
                ]
            )
            keep[m, label, y] = pd.concat([k[y], l[y]], axis=1, keys=["before", "after"])
z = export(
    pd.DataFrame(
        rows, columns="marker course cell_type sites people before after beta lo hi p".split()
    ),
    "shifts",
    ["cell_type"],
)
pd.to_pickle(keep, Q / "shares.pkl")
print(z.query("marker=='Six' or q<.05").round(4).to_string(index=False))
rows = []
for m in ["Six"] + panels["Fibroblast inflammation"]:
    q = share["n_" + m]
    for ref in ["II", "NN"]:
        t = uc[np.isin(arm, ["IN", ref])]
        k = q.loc[t.Pre].set_axis(t.index)
        l = q.loc[t.Post].set_axis(t.index)
        meta = a.loc[t.Pre, ["donor", "site", "diagnosis"]].set_axis(t.index)
        meta["resolved"] = (arm[np.isin(arm, ["IN", ref])] == "IN").astype(float)
        for s in k, l:
            s["Difference"] = s.Fibroblast - s.MonoMac
        for y in ["Fibroblast", "MonoMac", "Difference"]:
            z0 = (
                meta.assign(start=k[y] * 100, change=(l[y] - k[y]) * 100)
                .dropna()
                .reset_index(drop=True)
            )
            X = sm.add_constant(
                pd.get_dummies(
                    z0[["site", "diagnosis", "resolved", "start"]], drop_first=True, dtype=float
                )
            )
            assert np.linalg.matrix_rank(X) == X.shape[1]
            u = sm.WLS(z0.change, X, weights=1 / z0.groupby("donor").site.transform("size")).fit(
                cov_type="cluster", cov_kwds={"groups": z0.donor}, use_t=True
            )
            rows.append(
                [
                    m,
                    ref,
                    y,
                    len(z0),
                    z0.donor.nunique(),
                    u.params.resolved,
                    *u.conf_int().loc["resolved"],
                    u.pvalues.resolved,
                ]
            )
z = export(
    pd.DataFrame(rows, columns="marker reference cell_type sites people beta lo hi p".split()),
    "switch",
)
print(z.query("marker=='Six' or q<.05").round(4).to_string(index=False))
