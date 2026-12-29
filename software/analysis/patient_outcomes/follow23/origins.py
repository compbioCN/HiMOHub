"""Which broad lineages contribute RNA to the transferred six-gene candidate?"""

from model import *

a = pd.read_pickle(W / "origin22/private/282122.pkl")
assert (
    a.cells.sum() == 746981
    and len(np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")) == 23031807
)
u = a[a.arm.eq("case")].copy()
g = ["n_" + t for t in panels["Fibroblast inflammation"]]
unit = u[["donor", "unit", "site", "treatment", "inflammation"]].drop_duplicates()
unit["active"] = unit.inflammation.eq("Inflamed").astype(int)
assert unit.unit.is_unique and len(unit) == 204
uc = unit.pivot(index=["donor", "site"], columns="treatment", values="unit").dropna().astype(int)
index = unit.set_index("unit")
arm = index.loc[uc.Pre].active.astype(str).values + index.loc[uc.Post].active.astype(str).values
assert len(arm) == 88
lineage = ["Fibroblast", "MonoMac", "Epithelial", "Endothelial", "Mural", "Other"]
u["category"] = u.lineage.where(u.lineage.isin(lineage), "Other")
v = u.groupby(["unit", "category"])[g].sum().unstack().fillna(0)
v = v.div(u.groupby("unit").cells.sum(), axis=0)
share = pd.concat({k: v[k].div(v[k].sum(1).replace(0, np.nan), axis=0) for k in g}, axis=1)
w = v.T.groupby(level=1).sum().T[lineage]
share = pd.concat(
    [share, pd.concat({"n_Six": w.div(w.sum(1).replace(0, np.nan), axis=0)}, axis=1)], axis=1
)
shares = []
changes = []
for z, label in [
    ("10", "Became uninvolved"),
    ("11", "Remained involved"),
    ("00", "Always uninvolved"),
    ("all", "All pairs"),
]:
    ii = uc[arm == z] if z != "all" else uc
    for wk in ["Pre", "Post"]:
        q = share.loc[ii[wk]].set_axis(ii.index)
        r = q.groupby("donor").mean() * 100
        for k in g + ["n_Six"]:
            for col in lineage:
                h = r[k][col].dropna()
                if len(h) < 5:
                    continue
                shares.append([label, wk, k[2:], col, q[k][col].count(), len(h), h.mean(), h.sem()])
    if z == "all":
        continue
    q0 = w.loc[ii.Pre].set_axis(ii.index)
    q1 = w.loc[ii.Post].set_axis(ii.index)
    for col in lineage + ["Total"]:
        x = q0[col] if col != "Total" else q0.sum(1)
        y = q1[col] if col != "Total" else q1.sum(1)
        d = (y - x).groupby("donor").mean()
        test = stats.ttest_1samp(d, 0)
        changes.append(
            [
                label,
                col,
                len(ii),
                len(d),
                x.groupby("donor").mean().mean(),
                y.groupby("donor").mean().mean(),
                d.mean(),
                *test.confidence_interval(),
                test.pvalue,
            ]
        )
x = export(
    pd.DataFrame(shares, columns="history visit marker cell_type sites people mean se".split()),
    "attribution",
)
y = export(
    pd.DataFrame(
        changes, columns="history cell_type sites people before after beta lo hi p".split()
    ),
    "source_changes",
    ["history"],
)
print(
    x.query("history=='All pairs' and visit=='Post'")
    .pivot(index="marker", columns="cell_type", values="mean")
    .round(2)
)
print(y.head(7).round(4))
pd.to_pickle([uc, w, share], Q / "sources_by_cell.pkl")
