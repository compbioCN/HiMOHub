"""Follow-up of candidate genes in all assayed airway contrasts."""

from analysis import *


def main():
    m, z = data()
    genes = read("genes").gene.unique()
    rows = []
    for (k, u, state), s in m[(m.study != "GSE4302") & (m.state != "Healthy")].groupby(
        ["study", "site", "state"]
    ):
        c = m[(m.study == k) & (m.site == u) & (m.state == "Healthy")]
        for v in genes:
            rows.append([k, u, state, v, *test(z.loc[s.index, v], z.loc[c.index, v])])
    y = save(
        pd.DataFrame(rows, columns="study site group gene n1 n2 beta lo hi p".split()),
        "transfer",
        [],
    )
    print(y.query("gene=='KRT23' or gene=='MUC5B'").round(4).to_string(index=False))


if __name__ == "__main__":
    main()
