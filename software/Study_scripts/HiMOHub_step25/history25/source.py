"""Localize signals in GSE282122. Abundance and transcription are distinct estimands."""

from analysis import *

u = pd.read_pickle(Q / "units.pkl")
t = pd.read_pickle(W / "core22/private/measurements.pkl")[1]
m, f, w, a = pd.read_pickle(Q / "matched.pkl")
b = m[m.study.eq("GSE282122")][["who", "pid", "site", "dx", "ind", "prior", "study"]].copy()
s = t.rename_axis("unit").reset_index()
b = b.merge(s[s.week == 1][["who", "site", "unit"]], on=["site", "who"], validate="1:1")
b = b.merge(
    s[s.week == 0][["who", "site", "unit"]].rename(columns={"unit": "pre"}),
    on=["site", "who"],
    validate="1:1",
)
assert len(b) == 57
g = pd.read_table(O / "History25_membership.tsv").set_index("program").genes.str.split("|")
sets = ["Gland repair", "Epithelial injury", "Mucus", "Regenerative keratins"]
targets = sorted(set(g[sets].sum() + ["CLDN8", "S100P", "SPINK4", "S100A11", "S100A8", "MUC2"]))
locations = []
fits = []
decomposition = []
for visit, unit in [("Baseline", "pre"), ("Index", "unit")]:
    x = u[u.unit.isin(b[unit])].copy()
    x["origin"] = x.lineage.where(
        x.lineage.isin(["Epithelial", "Plasma", "T", "Fibroblast", "Endothelial"]), "Other"
    )
    x.loc[x.name.str.startswith("MUC2+"), "origin"] = "MUC2+ goblet"
    x.loc[x.name.str.startswith("TPH1+"), "origin"] = "TPH1+ epithelial"
    for group, y in [
        ("Overall", x),
        ("Prior", x[x.unit.isin(b.loc[b.prior == 1, unit])]),
        ("Quiet", x[x.unit.isin(b.loc[b.prior == 0, unit])]),
    ]:
        z = y.groupby("origin")[targets + ["cells", "depth"]].sum()
        for gene in targets:
            for origin, row in z.iterrows():
                total = z[gene].sum()
                if total > 0:
                    locations.append(
                        [
                            visit,
                            group,
                            gene,
                            origin,
                            int(row.cells),
                            int(row[gene]),
                            int(total),
                            row[gene] / total,
                            1e6 * row[gene] / row.depth,
                        ]
                    )
    print(visit, x.groupby("origin").cells.sum().to_dict())
    if visit == "Index":
        d = x.groupby("unit")[targets + ["cells", "depth"]].sum()
        for name, sub in [
            ("Epithelial", x[x.lineage == "Epithelial"]),
            ("MUC2+ goblet", x[x.origin == "MUC2+ goblet"]),
        ]:
            z = (
                sub.groupby("unit")[targets + ["cells", "depth"]]
                .sum()
                .reindex(d.index, fill_value=0)
            )
            v = b.set_index(unit)
            v[name + " fraction"] = 100 * z.cells / d.cells
            r = model(v, [name + " fraction"], "main")
            r["origin"] = name
            r["sites"] = len(v)
            r["people"] = v.pid.nunique()
            r["units"] = "pp"
            fits.append(r)
            ok = z.index[z.cells >= 10]
            v = v.loc[ok]
            print(name, len(v), v.pid.nunique(), v.prior.sum(), v.site.value_counts().to_dict())
            if len(v) < 20 or v.pid.nunique() < 10:
                continue
            raw = z.loc[ok, targets]
            norm = np.log2(1 + 1e6 * raw.div(z.loc[ok, "depth"], axis=0))
            for label in sets:
                norm[label] = norm[g[label]].mean(axis=1)
            v = v.join(norm)
            r = model(v, sets + [col for col in targets if (raw[col] > 0).sum() >= 10], "main")
            r["origin"] = name
            r["sites"] = len(v)
            r["people"] = v.pid.nunique()
            r["units"] = "log2CPM"
            fits.append(r)
z = pd.DataFrame(locations, columns="visit history gene origin cells umi total share cpm".split())
save(z, "source")
print(
    z[
        (z.visit == "Index")
        & (z.history == "Overall")
        & z.gene.isin(["SPINK4", "S100P", "TFF1", "TFF2", "MUC5AC", "DUOX2", "LCN2", "CLDN8"])
    ]
    .pivot(index="origin", columns="gene", values="share")
    .round(2)
)
r = pd.concat(fits)
r["q"] = multipletests(r.p, method="fdr_bh")[1]
save(r, "cell")
print(r.nsmallest(6, "p").round(4))
