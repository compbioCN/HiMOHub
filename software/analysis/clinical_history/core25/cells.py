"""Test endothelial RNA and independent cellular measurements in the same tissue biopsy."""

from paired import *
from scipy.special import logit
import sys

sys.path.insert(0, str(W / "states24"))
from states24.test import pseudobulk

cat = pd.read_table(W / "states24/public/State24_catalog.tsv").set_index("cluster")
assert len(cat) == 258 and cat.profiles.sum() == 23031807
ev = ["Junctions", "Adhesion", "Rolling", "Arrest", "CXCL9/10", "Endothelium"]
comparisons = [
    "Pan-immune",
    "Myeloid",
    "T cells",
    "Plasma",
    "B cells",
    "IL1B",
    "C1Q",
    "CXCL8",
    "IgG",
    "CCR6",
    "Treg",
    "GZMK",
]


def build(k):
    x, m, d = pseudobulk(k)
    n = x.pivot_table(index="visit", columns="cluster", values="cells", fill_value=0).reindex(
        columns=cat.index, fill_value=0
    )
    cells = n.sum(axis=1)
    l = n.T.groupby(cat.lineage).sum().T
    get = lambda labs: l.reindex(columns=labs, fill_value=0).sum(axis=1)
    imm = get(
        [
            "T",
            "B",
            "Plasma",
            "DC",
            "MonoMac",
            "Mast",
            "ILC",
            "NK",
            "Neutrophil",
            "Basophil",
            "Eosinophil",
        ]
    )
    assert imm.min() >= 0
    rna = pd.DataFrame(index=m.index)
    x["lineage"] = x.cluster.map(cat.lineage)
    labels = {
        "Pan-immune": (imm, cells),
        "Myeloid": (get(["MonoMac"]), cells),
        "T cells": (get(["T"]), cells),
        "B cells": (get(["B"]), cells),
        "Plasma": (get(["Plasma"]), cells),
    }
    for key, pattern, lin in [
        ("IL1B", "IL1B", "MonoMac"),
        ("C1Q", "C1QA", "MonoMac"),
        ("CXCL8", "CXCL8", "MonoMac"),
        ("IgG", "IGHG", "Plasma"),
        ("CCR6", "CCR6", "T"),
        ("Treg", "FOXP3", "T"),
        ("GZMK", "GZMK", "T"),
    ]:
        lab = cat.index[(cat.lineage == lin) & cat.name.str.startswith(pattern)]
        labels[key] = (n[lab].sum(axis=1), get([lin]))
    v = pd.DataFrame({j: 100 * a / b.where(b >= 20) for j, (a, b) in labels.items()})
    v["EC fraction"] = 100 * get(["Endothelial"]) / cells
    col = {e: [g for g in panels[e] if g in x] for e in ev}
    assert all(len(q) == len(panels[j]) for j, q in col.items()), col
    genes = list(set(sum(col.values(), [])))
    check = []
    group = {
        "All EC": x.lineage.eq("Endothelial"),
        "CA4": x.cluster.eq("Endothelial.02"),
        "SELP": x.cluster.eq("Endothelial.09"),
        "Venous": x.cluster.isin(["Endothelial.09", "Endothelial.04", "Endothelial.20"]),
    }
    for c, y in group.items():
        counts = x[y].groupby("visit")[["cells", "depth"] + genes].sum()
        counts = counts[counts.cells >= 20]
        z = np.log2(1 + counts[genes].div(counts.depth, axis=0) * 1e6)
        e = pd.DataFrame({j: z[gl].mean(axis=1) for j, gl in col.items()})
        e["Junctions vs adhesion"] = e.Junctions - e.Adhesion
        e["Adhesion vs EC"] = e.Adhesion - e.Endothelium
        rna = rna.join(e.add_prefix(c + " | "))
    if k == "282122":
        assert cells.sum() == cat.cells.sum()
        allx = x.groupby("visit")[genes].sum()
        for lab, condition in [
            ("Endothelial", group["All EC"]),
            ("Fibroblast", x.lineage.eq("Fibroblast")),
            ("MonoMac", x.lineage.eq("MonoMac")),
            ("T", x.lineage.eq("T")),
            ("Epithelial", x.lineage.eq("Epithelial")),
            ("Other", ~x.lineage.isin(["Endothelial", "Fibroblast", "MonoMac", "T", "Epithelial"])),
        ]:
            count = x[condition].groupby("visit")[genes].sum().reindex(allx.index, fill_value=0)
            share = count / allx.replace(0, np.nan) * 100
            for sub, block in [
                ("All", m),
                ("Initial", m[m.treatment.eq("Pre")]),
                ("Follow-up", m[m.treatment.eq("Post")]),
            ]:
                for gene, y in share.loc[block.index].groupby(block.donor).mean().items():
                    y = y.dropna()
                    check.append(
                        dict(
                            lineage=lab,
                            selection=sub,
                            gene=gene,
                            people=len(y),
                            mean=y.mean(),
                            median=y.median(),
                        )
                    )
        save(check, "sources")
    w = v.join(rna)
    w["EC count"] = get(["Endothelial"])
    w["Total"] = cells
    a = w.loc[d.visit].set_axis(d.index)
    b = w.loc[d.visit_end].set_axis(d.index)
    return d, a, b


def run():
    pairs = {}
    al = []
    cr = []
    eff = []
    cross = []
    for k in ["282122", "209635", "278330"]:
        d, a, b = build(k)
        pairs[k] = d, a, b
        ch = b - a
        d["study"] = "GSE" + k
        for label, group in [("All", d), *d.groupby("history")]:
            if group.donor.nunique() < 6 or (label == "SS"):
                continue
            y = ch.loc[group.index]
            for key in y:
                if key in ["Total", "EC count"]:
                    continue
                z = y[key].dropna()
                u = z.groupby(group.donor).mean()
                if len(u) < 6 or u.std() == 0:
                    continue
                a1 = a.loc[z.index, key].groupby(group.donor).mean()
                b1 = b.loc[z.index, key].groupby(group.donor).mean()
                eff.append(
                    dict(
                        study="GSE" + k,
                        history=label,
                        measure=key,
                        category="RNA" if " | " in key else "Fraction",
                        sites=len(z),
                        people=len(u),
                        start=a1.mean(),
                        end=b1.mean(),
                        **summary(u),
                    )
                )
            for name in [j for j in ch.columns if " | " in j]:
                cell, prog = name.split(" | ")
                for target in comparisons:
                    xy = y[[name, target]].dropna()
                    t = xy.groupby(group.donor).mean()
                    if len(t) < 10:
                        continue
                    r = corr(t[name], t[target])
                    if r is None:
                        continue
                    keys = dict(
                        study="GSE" + k,
                        history=label,
                        subset=cell,
                        program=prog,
                        measure=target,
                        people=len(t),
                        sites=len(xy),
                    )
                    cr.append(dict(**keys, **r))
                    if k == "282122" and label == "All":
                        g = d.loc[xy.index]
                        for mod in ["Site and diagnosis", "Local history"]:
                            f = ["site", "diagnosis"] + (
                                ["history"] if mod == "Local history" else []
                            )
                            base = pd.get_dummies(g[f], drop_first=True, dtype=float)
                            X = sm.add_constant(base.assign(x=xy[name]))
                            if len(xy) < X.shape[1] * 2 or np.linalg.matrix_rank(X) < X.shape[1]:
                                continue
                            fit = sm.WLS(
                                xy[target],
                                X,
                                weights=1 / g.groupby("donor").visit.transform("size"),
                            ).fit(cov_type="cluster", cov_kwds={"groups": g.donor}, use_t=True)
                            al.append(
                                dict(
                                    **keys,
                                    model=mod,
                                    beta=fit.params.x,
                                    lo=fit.conf_int().loc["x", 0],
                                    hi=fit.conf_int().loc["x", 1],
                                    p=fit.pvalues.x,
                                )
                            )
        if k == "282122":
            for j in ch:
                if j in ["Total", "EC count"]:
                    continue
                z = ch[j].dropna()
                g = d.loc[z.index]
                g = g[g.history.isin(["IN", "II"])]
                if g.groupby("history").donor.nunique().min() < 6:
                    continue
                base = pd.get_dummies(g[["site", "diagnosis"]], drop_first=True, dtype=float)
                X = sm.add_constant(base.assign(x=g.history.eq("IN") * 1.0))
                fit = sm.WLS(
                    z.loc[g.index], X, weights=1 / g.groupby("donor").visit.transform("size")
                ).fit(cov_type="cluster", cov_kwds={"groups": g.donor}, use_t=True)
                cross.append(
                    dict(
                        measure=j,
                        category="RNA" if " | " in j else "Fraction",
                        people=g.donor.nunique(),
                        sites=len(g),
                        beta=fit.params.x,
                        lo=fit.conf_int().loc["x", 0],
                        hi=fit.conf_int().loc["x", 1],
                        p=fit.pvalues.x,
                    )
                )
    pd.to_pickle(pairs, Q / "cells.pkl")
    t = save(eff, "cell_changes", ["study", "history", "category"])
    p = save(cr, "cell_pair", ["study", "history", "subset"])
    e = save(al, "cell_model", ["model", "subset"])
    z = save(cross, "local", "category")
    print(
        t.query(
            'history=="IN" and (category=="Fraction" or measure.str.startswith("All EC"))',
            engine="python",
        )
        .round(3)
        .to_string(index=False)
    )
    print(p.query('history=="All" and q<.05').round(3).to_string(index=False)[:1720])
    print(z[z.q < 0.05].round(3).to_string(index=False))


if __name__ == "__main__":
    run()
