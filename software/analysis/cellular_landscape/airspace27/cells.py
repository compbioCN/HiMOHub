from common import *


def collect():
    ref = np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    d = pd.read_pickle(W / "core26/private/282122.pkl")[0]
    g, a, b = pd.read_pickle(W / "core25/private/cells.pkl")["282122"]
    x, v = pd.read_pickle(W / "core24/private/link.pkl")
    m = g.merge(v[["donor", "site", "unit", "unit_end"]], on=["donor", "site"], validate="1:1")
    assert len(m) == 88 and g.index.equals(m.index) and (m.donor == g.donor).all()
    assert d.profiles.sum() == 746981
    classes = pd.read_table(W / "design/public/clusters.tsv").set_index("cluster").lineage
    d["lineage"] = d.cluster.map(classes)
    assert d.lineage.notna().all()
    counts = d.pivot_table(
        index="unit", columns="cluster", values="profiles", fill_value=0, aggfunc="sum"
    )
    f = counts.filter(like="Fibroblast.")
    p = f.sum(1).where(f.sum(1) >= 20)
    ids = {"IL6 Fib": "03", "WNT2B Fib": "05 11", "MHC-II Fib": "12", "ACTA2 Fib": "24"}
    fx = pd.DataFrame(
        {k: 100 * f[["Fibroblast." + n for n in u.split()]].sum(1) / p for k, u in ids.items()}
    )
    fx["Fibroblast"] = 100 * f.sum(1) / counts.sum(1)
    for lineage in ["Epithelial", "MonoMac"]:
        v = (
            d[d.lineage == lineage]
            .groupby("unit")[["profiles"] + E["Defense"].split() + E["Gland"].split()]
            .sum()
        )
        for k in ["Defense", "Gland", "LCN2"] if lineage == "Epithelial" else ["Defense"]:
            fx[lineage + " " + k] = np.log1p(
                v[E.get(k, k).split()].sum(1) / v.profiles.where(v.profiles >= 20)
            )
    partners = list(ids) + [
        "Fibroblast",
        "T cells",
        "Plasma",
        "Myeloid",
        "IL1B",
        "C1Q",
        "IgG",
        "CA4 | Adhesion",
        "Venous | Adhesion",
    ]
    for s, r in [(a, "unit"), (b, "unit_end")]:
        assert np.all(s.Total == counts.loc[m[r]].sum(1).values)
        for col in fx:
            s[col] = fx.loc[m[r], col].values
    out = []
    plots = []
    for h, ix in [
        ("Inactive", ["NN", "IN"]),
        ("Resolved", ["IN"]),
        ("Persistent", ["II"]),
        ("All", ["IN", "II", "NI", "NN"]),
    ]:
        for ep, time in [("Follow-up", b), ("Change", b - a)]:
            for name in [
                "Epithelial Defense",
                "Epithelial Gland",
                "Epithelial LCN2",
                "MonoMac Defense",
            ]:
                for k in partners:
                    y = time.loc[m.history.isin(ix), [name, k]].dropna().copy()
                    z = y.groupby(m.donor).mean()
                    if len(z) < 10 or z.min().eq(z.max()).any():
                        continue
                    beta, p = stats.spearmanr(z[name], z[k])
                    out.append(
                        dict(
                            study="GSE282122",
                            state=h,
                            visit=ep,
                            center=name,
                            partner=k,
                            people=len(z),
                            sites=len(y),
                            rho=beta,
                            p=p,
                        )
                    )
                    plots.append(((h, ep, name, k), z))
    z = write(out, "cells", ["state", "visit", "center"])
    pd.to_pickle((m, a, b, plots), Q / "cells.pkl")
    print(
        z.query('state=="Inactive" or state=="Resolved"')
        .sort_values("p")
        .head(19)
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    collect()
