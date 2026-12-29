"""Build pre-annotation, full archive strata. Use analysis_grids.py for publication grids."""

from records import *
from fit import L

out = Path("report")
C = pd.read_csv("clusters/levels.tsv", sep="\t")


def group(q):
    u = q["unit"]
    path = Path("atlas", u + ".npz")
    d = pd.read_pickle(fixed / (u + ".pkl"))
    n = len(d)
    a = np.load(path)
    assert len(a["cluster"]) == n == int(q["final"])
    z = a["major"]
    cluster = a["cluster"]
    assert (L[z] == C.lineage.to_numpy()[cluster]).all()
    df = pd.DataFrame(
        dict(
            cluster=cluster,
            mode=d["mode"],
            arm=d.reference_class,
            donor=d.donor,
            reference=a["train"],
            support=a["vote"],
            source_label=(a["method"] == 0),
        )
    )
    tb = (
        df.groupby(["cluster", "mode", "arm", "donor"], observed=True)
        .agg(
            n=("reference", "size"),
            training=("reference", "sum"),
            source_labels=("source_label", "sum"),
            support=("support", "sum"),
        )
        .reset_index()
    )
    tb["unit"] = u
    tb["project"] = q["project"]
    tb["block"] = q["block"]
    return tb


def main():
    Q = catalog()
    with mp.get_context("fork").Pool(16) as t:
        res = t.map(group, Q, chunksize=4)
    tab = pd.concat(res, ignore_index=True)
    tab["lineage"] = C.lineage.to_numpy()[tab.cluster.values]
    tab["cluster"] = C.cluster.to_numpy()[tab.cluster.values]
    print("compiled", time.ctime(), tab.n.sum(), tab.training.sum())
    tab.to_csv(
        "clusters/strata.tsv.gz",
        index=False,
        sep="\t",
        compression={"method": "gzip", "compresslevel": 2},
    )
    for key in ["cluster", "lineage"]:
        e = tab.groupby(key)
        b = e.agg(
            n=("n", "sum"),
            training=("training", "sum"),
            source_labels=("source_labels", "sum"),
            support=("support", "sum"),
            projects=("project", "nunique"),
            blocks=("block", "nunique"),
        )
        b.support /= b.n
        b["donor_codes"] = tab[tab.donor != ""].groupby(key).donor.nunique()
        for v in ["cell", "nucleus", "case", "control"]:
            b[v] = (
                tab[(tab["mode"] if v in ["cell", "nucleus"] else tab["arm"]) == v]
                .groupby(key)
                .n.sum()
            )
        for v in ["cell", "nucleus", "case", "control", "donor_codes"]:
            b[v] = b[v].fillna(0).astype("i8")
        b.sort_values("n", ascending=False).to_csv("clusters/" + key + "_summary.tsv", sep="\t")
    # Before annotation the full strata are needed to fit labels. Final grids are
    # deliberately a separate stage that reads the post-annotation release.


if __name__ == "__main__":
    if "--archive-strata" in sys.argv:
        main()
    else:
        from analysis_grids import main as render_grids

        render_grids()
