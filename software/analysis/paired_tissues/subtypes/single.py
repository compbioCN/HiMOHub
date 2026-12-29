from project import *

sources = {
    4: "JDM",
    5: "Sepsis",
    10: "CD",
    11: "RA I",
    17: "SLE",
    36: "RA II",
    54: "Child SLE",
    56: "PD",
    59: "SjD",
    66: "SSc",
    70: "IPF",
    259: "MASLD",
}
hold = ["SLE", "Child SLE", "CD"]


def extract():
    U = read(G / "units.tsv.gz")
    c = read(D / "contrasts.tsv")
    c = c[
        (c.id.isin(sources) & c.tissue.str.contains("blood|PBMC"))
        & (c.key.str.contains("__|^x010|^x054|^x059|^x066|subgroups"))
    ]
    print(c[["id", "key", "source"]].to_string(index=False))
    assert len(c) == len(sources) and c.source.is_unique
    out = []
    coverage = []
    for r in c.itertuples():
        key = r.key
        name = sources[r.id]
        isold = "__" in key
        if isold:
            sub = U[U.p == key.split("__")[0]]
            count = sub.pivot(index="sid", columns="cluster", values="dn").fillna(0)
        else:
            sub = pd.read_pickle(D / "specs" / (key + ".pkl"))
            count = sub.groupby(["sid", "cluster"]).n.sum().unstack(fill_value=0)
        keep = None
        for lin in ["T", "MonoMac", "Total"]:
            if isold:
                p = str(G / "models" / (key + "__" + lin)) + "."
                gs = read(p + "gene").gene
                idx = read(p + "donors").set_index("sid")
                idx["group"] = (idx.dx != "Ref").astype(int)
            else:
                p = str(D / "matrices" / key / lin) + "."
                gs = read(D / "matrices" / key / "genes.tsv").gene
                idx = read(p + "donors").set_index("sid")
            v = np.fromfile(p + "bin", dtype="<i4").reshape(-1, len(gs))
            assert (
                len(v) == len(idx) and idx.donor.is_unique and idx.index.is_unique and gs.is_unique
            )
            if lin == "T":
                full = count.filter(regex="^T[.]").sum(1)
                w = pd.DataFrame(
                    {
                        k: count.reindex(columns=[f"T.{j:02d}" for j in js], fill_value=0).sum(1)
                        for k, js in tc.items()
                    }
                )
                if isold:
                    assert np.array_equal(full.loc[idx.index], idx.dn)
                d = idx[["group", "donor"]].join(w).join(full.rename("T"))
                d = d[d["T"] >= 100]
                if name not in ["CD", "IPF", "PD"]:
                    d = d[d.group == 1]
            else:
                d = d.loc[d.index.intersection(idx.index)]
                assert np.array_equal(d.donor, idx.loc[d.index, "donor"])
                if lin == "MonoMac":
                    mm = count.filter(regex="^MonoMac[.]").sum(1)
                    d["M"] = mm.reindex(d.index)
                    if isold:
                        assert np.array_equal(mm.loc[idx.index], idx.dn)
                    d = d[d.M >= 40]
                mat = v[idx.index.get_indexer(d.index)]
                lib = mat.sum(1)
                d[lin + "Depth"] = lib
                includes = list(np.intersect1d(genes, gs))
                y = np.log2(1 + mat[:, pd.Index(gs).get_indexer(includes)] * 1.0e6 / lib[:, None])
                d = d.join(
                    pd.DataFrame(y, index=d.index, columns=[lin + "_" + k for k in includes])
                )
                if lin == "Total":
                    d["cells"] = count.filter(regex=r"\.").sum(1).reindex(d.index)
                    coverage.append(
                        dict(
                            project=r.id,
                            cohort=name,
                            title=r.case,
                            ref=r.ref,
                            source=r.source,
                            position="test" if name in hold else "discovery",
                            persons=len(d),
                            T=d["T"].sum(),
                            myeloid=d.M.sum(),
                            cells=d.cells.sum(),
                            genes=len(includes),
                        )
                    )
        d["project"] = name
        out.append(d.drop(columns="donor"))
    save(coverage, "scope")
    allx = pd.concat(out, ignore_index=True)
    allx.to_pickle("single.pkl")
    print(allx.groupby("project")[["T", "M", "group"]].agg(["min", "max", "size", "sum"]))


if __name__ == "__main__":
    extract()
