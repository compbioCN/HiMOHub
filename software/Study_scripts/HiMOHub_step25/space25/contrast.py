"""Differences in spatial enrichment and replication across spatial capture series."""

from sources import *
from itertools import combinations
from seg import primary, combos


def cases():
    d = pd.read_pickle(Q / "estimates.pkl")
    r = d.query(
        "organ=='Kidney' and model in ['Field','Parent','Composition','Regional'] and band in ['Gap','Inner']"
    )
    cols = ["model", "panel", "partner", "marker", "band"]
    rows = []
    for k, v in r.groupby(cols):
        x = v[v.group.eq("Disease")].beta.values
        y = v[v.group.eq("Reference")].beta.values
        if min(len(x), len(y)) < 5:
            continue
        h = stats.ttest_ind(x, y, equal_var=False)
        rows.append(
            [
                *k,
                len(x),
                len(y),
                x.mean(),
                y.mean(),
                x.mean() - y.mean(),
                *h.confidence_interval(),
                h.pvalue,
            ]
        )
    df = pd.DataFrame(
        rows, columns=cols + "ln_n reference_n ln_beta reference_beta beta lo hi p".split()
    )
    u = save(df, "renal", ["model", "panel", "band"])
    print(
        u.query("band=='Gap' and model=='Field'")
        .sort_values("p")
        .head(6)
        .round(4)
        .to_string(index=False)
    )


def replication():
    d = read("regions").query("analysis=='Disease'")
    rows = []
    for k, t in d.groupby(["anchor", "partner", "band"]):
        if len(t) < 2:
            continue
        p = 1
        for direction in (-1, 1):
            a = np.where(np.sign(t.beta) == direction, t.p / 2, 1.0 - t.p / 2)
            pc = (len(a) - 1) * np.sort(a)[1] * 2
            if pc < p:
                p = pc
        rows.append([*k, len(t), (t.beta > 0).sum(), t.units.sum(), t.beta.mean(), p])
    x = save(
        pd.DataFrame(rows, columns="anchor partner band studies higher units mean_beta p".split()),
        "replication",
        ["band"],
    )
    print(x.sort_values("p").head(6).round(4).to_string(index=False))


def catalog():
    by = {
        "Colon": set(pd.read_pickle(next(Q.glob("cos_*.pkl")))),
        "Kidney": set(pd.read_pickle(Q / "xen.pkl")),
        "Visium": set(genes) - {"ANGPT2", "HLA-DRA", "IGHG2", "IGHG4", "ITGAE", "KRT18"},
    }
    rows = []
    for source, assay in by.items():
        ks = {
            "Visium": [
                "Endothelium",
                "Adhesion",
                "Chemokine",
                "CCL2",
                "CXCL12",
                "T cells",
                "Myeloid",
                "Plasma",
                "B cells",
                "Fibroblasts",
                "C1Q",
                "Effector",
                "Residency",
                "S100",
                "IgG",
                "IgA",
                "Integrin",
                "Epithelial",
            ],
            "Colon": combos + ["CD74", "HLA-DRA", "ACKR1"],
            "Kidney": combos + ["CD74", "SELE", "SELP"],
        }[source]
        if source != "Visium":
            ks = ks + ["C1Q", "Residency", "Effector", "CXCR3", "IgG", "S100", "Integrin", "CCR2"]
        for k in ks:
            av = set(G.get(k, [k])) & assay
            if av:
                rows.append([source, k, ", ".join(sorted(av)), len(av)])
    save(pd.DataFrame(rows, columns=["platform", "feature", "genes", "count"]), "genes")


if __name__ == "__main__":
    cases()
    replication()
    catalog()
