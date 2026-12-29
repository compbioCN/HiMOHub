from cd import *


def synthesize():
    g = load("genes80")
    m = {
        "B": "B",
        "T": "T",
        "Plasma": "Plasma",
        "Myeloid": "MonoMac",
        "Mesenchymal": "Fibroblast",
        "Colonocyte": "Epithelial",
        "Enterocyte": "Epithelial",
        "Secretory": "Epithelial",
        "Stem": "Epithelial",
    }
    h = g[
        (g.trait == "CD")
        & (g.model == "main")
        & (g.strict_support == 1)
        & (g.h4 >= 0.8)
        & g.cell_class.isin(m)
    ].copy()
    h = h[h.gene.notna()].copy()
    h["cluster"] = h.cell_class.map(m)
    c = h.cell_label.fillna("")
    h = h[
        ~(
            (h.cluster.eq("MonoMac") & ~c.str.contains(r"monocyte|macrophage", case=False))
            | (h.cluster.eq("T") & c.str.contains("NK|ILCs"))
            | (h.cluster.eq("Fibroblast") & ~c.str.contains("fibroblast", case=False))
        )
    ].copy()
    labels = (
        h[
            [
                "gene",
                "cluster",
                "context",
                "h4",
                "cell_class",
                "cell_label",
                "gwas_lead",
                "qtl_lead",
                "gwas_p",
            ]
        ]
        .sort_values("h4", ascending=False)
        .drop_duplicates(["gene", "cluster"])
    )
    out = []
    res = []
    for w in labels.itertuples(index=False):
        z = pd.DataFrame(v.effects(w.gene)["rows"])
        d = (
            z[
                (z.cluster == w.cluster)
                & (z.case == "Crohn disease")
                & z.tissue.str.startswith("ile")
            ].copy()
            if len(z)
            else pd.DataFrame()
        )
        old = {}
        if len(d):
            for r in d.itertuples(index=False):
                k = r.key[:6]
                old[k] = r
                out.append(
                    dict(
                        **w._asdict(),
                        panel=k,
                        source=r.source,
                        case=r.n_case,
                        ref=r.n_ref,
                        effect=r.effect,
                        lo=r.lo,
                        hi=r.hi,
                        p=r.p,
                        q_DE=r.q,
                    )
                )
        item = w._asdict()
        for a, b, key in [
            ("0e5c75", "5e9d99", "within"),
            ("0e5c75", "8e47ed", "child"),
            (
                "0e5c75",
                {"Epithelial": "fe4b89", "Fibroblast": "0f4865"}.get(w.cluster, "a37f85"),
                "external",
            ),
        ]:
            item[key] = (
                max(old[a].p, old[b].p)
                if a in old and b in old and np.sign(old[a].effect) == np.sign(old[b].effect)
                else 1.0
            )
        item["n"] = len(old)
        item["p"] = min(1.0, 2 * min(item["child"], item["external"]))
        res.append(item)
    f = adj(res)
    f["within_q"] = st.false_discovery_control(f.within)
    save(out, "strict_effect")
    save(f, "strict_replication")
    print("sources", len(out), len(f), "genes", h.gene.nunique())
    print(
        f.sort_values("p")[["gene", "cluster", "cell_class", "h4", "p", "q", "within_q"]]
        .head(15)
        .round(6)
        .to_string(index=False)
    )
    print(
        f.sort_values("within_q")[["gene", "cluster", "cell_class", "h4", "p", "q", "within_q"]]
        .head(15)
        .round(6)
        .to_string(index=False)
    )


if __name__ == "__main__":
    synthesize()
