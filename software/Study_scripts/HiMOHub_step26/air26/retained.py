"""Joint evidence of RNA deviations at both visits compared to the same healthy control series."""

from analysis import *


def joint():
    a = read("genes")
    b = read("external").set_index("gene")
    x = a[a.contrast.eq("Active baseline")].set_index("gene")
    y = a[a.contrast.eq("Active week 1")].set_index("gene").loc[x.index]
    ok = x.beta * y.beta > 0
    u = pd.DataFrame(
        dict(
            gene=x.index,
            feature=x.feature.values,
            start=x.beta.values,
            week1=y.beta.values,
            start_p=x.p.values,
            week1_p=y.p.values,
            match_external=np.where(
                x.index.isin(b.index),
                np.where(x.beta.values * b.z.reindex(x.index).values > 0, "Yes", "No"),
                "Outside selection",
            ),
            p=np.where(ok, np.maximum(x.p, y.p), 1.0),
        )
    )
    h = save(u.sort_values("p"), "retained", [])
    print(h.query("q<.05").round(5).to_string(index=False))


def complete():
    m, z = data()
    # The basal keratin set can include KRT14 on the full trial array even though
    # no common probe was available in the secondary airway study.
    a, z = pd.read_pickle(Q / "GSE4302.pkl")
    a = a.loc[m.index.intersection(a.index)]
    m = m.loc[a.index]
    z = z.loc[a.index]
    panels = {
        "Basal 4": ["KRT5", "KRT14", "KRT15", "KRT19"],
        "Basal 2": ["KRT5", "KRT15"],
        "Type 2 trio": ["POSTN", "CLCA1", "SERPINB2"],
    }
    rows = []
    for key, genes in panels.items():
        base = m.index[m.state.isin(["Baseline", "Healthy"])]
        raw = z[genes]
        b = ((raw - raw.loc[base].mean()) / raw.loc[base].std()).mean(1)
        b = (b - b.loc[m.index[m.state.eq("Healthy")]].mean()) / b.loc[base].std()

        def delta(c):
            x = m[m.arm.eq(c)]
            u = x.assign(value=b.loc[x.index]).pivot(index="key", columns="state", values="value")
            return u[c] - u["Baseline"]

        rows.append([key, ", ".join(genes), *test(delta("Fluticasone"), delta("Placebo"))])
    print(
        save(
            pd.DataFrame(rows, columns="feature genes n1 n2 beta lo hi p".split()), "keratins", []
        ).round(5)
    )


if __name__ == "__main__":
    joint()
    complete()
