"""Exploratory contrasts of pairs of panels and lineages. No pseudocount."""

from compute import *
from itertools import combinations


def adjust(t, keys):
    t["q"] = t[t.p.notna()].groupby(keys).p.transform(lambda a: st.false_discovery_control(a))
    return t


def describe(u, v, pair):
    a = st.ttest_rel(v, u) if pair else st.ttest_ind(v, u, equal_var=False)
    return [
        len(u),
        len(v),
        u.mean(),
        v.mean(),
        v.mean() - u.mean(),
        *a.confidence_interval(),
        a.pvalue,
    ]


def assembly():
    pairs = []
    unitsum = []
    files = {}
    arms = {}
    for code in codes:
        for k, x, labels in setup(code):
            x = x.join(cat[["lineage"]], on="cluster").set_index(["visit", "donor", "site"])
            valid = {a: b.split() for a, b in panels.items() if x[b.split()].notna().all().all()}
            for a, b in valid.items():
                x[a] = x[b].sum(axis=1)
            idx = x.index.names
            denominator = x.profiles.groupby(level=idx).sum()
            observed = x[list(valid)].groupby(level=idx).sum()
            allsites = observed.divide(denominator, axis=0)
            contrib = {}
            for l, b in x.groupby("lineage"):
                sums = b[list(valid)].groupby(level=idx).sum().reindex(allsites.index, fill_value=0)
                contrib[l] = sums.div(denominator, axis=0)
                for name, u in [
                    ("Share", 100 * sums.div(observed.where(observed > 0))),
                    ("Contribution", contrib[l]),
                ]:
                    tab = u.groupby(level=["visit", "donor"]).mean()
                    for visit, w in tab.groupby(level="visit"):
                        for g in valid:
                            r = w[g].dropna()
                            if len(r) >= 4:
                                unitsum.append([*k, visit, l, g, name, len(r), r.mean(), r.std()])
            np.testing.assert_allclose(sum(contrib.values()), allsites, atol=1e-10)
            if k[2] != "Paired":
                continue
            if code == "209635":
                v = pd.concat(
                    {
                        "All": allsites,
                        "Endothelial": contrib["Endothelial"],
                        "Fibroblast": contrib["Fibroblast"],
                        "MonoMac": contrib["MonoMac"],
                    },
                    axis=1,
                )
                arms[k[3]] = v.loc[1] - v.loc[0]
            files[k[3]] = allsites
            for a, b in combinations(valid, 2):
                u = allsites[[a, b]].copy()
                u["fraction"] = u[b] / (u[a] + u[b]) * 100
                # Site pairs must have a defined fraction at both visits.
                y = u.loc[0]
                z = u.loc[1]
                keep = y.fraction.notna() & z.fraction.notna()
                y = y[keep].groupby("donor").mean()
                z = z[keep].groupby("donor").mean()
                if len(y) < 4:
                    continue
                plus = ((z[b] > y[b]) & (z[a] < y[a])).sum()
                minus = ((z[b] < y[b]) & (z[a] > y[a])).sum()
                pairs.append([*k, a, b, plus, minus, *describe(y.fraction, z.fraction, True)])
    cols = "accession organ design contrast".split()
    test = "n0 n1 start end beta lo hi p".split()
    pairs = pd.DataFrame(pairs, columns=cols + "A B A_down_B_up A_up_B_down".split() + test)
    write("balance", adjust(pairs, ["contrast"]))
    x = pd.DataFrame(unitsum, columns=cols + "visit source program term people mean sd".split())
    write("profiles", x)
    a, b = arms["SSc placebo"], arms["SSc TOFA"]
    v = pd.DataFrame(
        [["GSE209635", *k, *describe(a[k], b[k], False)] for k in a],
        columns=["accession", "source", "program", *test],
    ).rename(columns={"start": "placebo_change", "end": "active_change"})
    write("interaction", adjust(v, ["accession"]))
    pd.to_pickle(files, Q / "joint.pkl")
    pd.to_pickle(arms, Q / "arms.pkl")


if __name__ == "__main__":
    assembly()
