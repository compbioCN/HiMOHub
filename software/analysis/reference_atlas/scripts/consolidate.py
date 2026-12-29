from stagefit import *

Q = active()
U = {q["unit"]: i for i, q in enumerate(Q)}
blocks = np.array([q["block"] for q in Q])
pr = np.array([q["project"] for q in Q])


def rev():
    z = []
    for p in sorted(Path("technical").glob("confirmed*rows.tsv.gz")):
        a = pd.read_csv(p, sep="\t", dtype={"unit": str, "retained_unit": str})
        z.append(
            pd.DataFrame(
                dict(
                    i=a.unit.map(U),
                    j=a.retained_unit.map(U),
                    row=a.row,
                    target=a.retained_row,
                    rule="sample_barcode",
                )
            ).dropna()
        )
    for k, rule in [
        ("pair_hits", "common_feature_counts"),
        ("shared", "stable_12184"),
        ("shared2", "stable_2000"),
    ]:
        d = pd.read_pickle("meta/" + k + ".pkl")[["i", "j", "row", "target"]].copy()
        d["rule"] = rule
        # processing matches are used between sources only for replicated groups of at least 20
        ix = pd.Series(pr[d.i] + "@" + pr[d.j])
        keep = ix.map(ix.value_counts()).to_numpy() >= 20
        keep &= pr[d.i] != "GEO/GSE136831"
        z.append(d[keep])
    a = pd.concat(z, ignore_index=True).drop_duplicates(["i", "row"]).reset_index(drop=True)
    for w in ["i", "j", "row", "target"]:
        a[w] = a[w].astype("i4")
    a["src"] = pr[a.i]
    a["dst"] = pr[a.j]
    a["u"] = np.array(list(U))[a.i]
    a["v"] = np.array(list(U))[a.j]
    a[["u", "row", "v", "target", "rule"]].to_csv(
        "core/replicate_links.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "compresslevel": 1},
    )
    a.groupby(["src", "dst", "rule"]).size().reset_index(name="n").to_csv(
        "meta/matches.tsv", sep="\t", index=False
    )
    dlist = {}
    for i in set(a.i) | set(a.j):
        dlist[i] = pd.read_pickle(cache(Q[i]["unit"]) / "obs.pkl").donor.astype(object).values
    for col, num, pos in [("old", "i", "row"), ("new", "j", "target")]:
        a[col] = ""
        for i, t in a.groupby(num).indices.items():
            a.loc[t, col] = dlist[i][a[pos].to_numpy()[t]]
    b = (
        a[(a.old != "") & (a.new != "") & (a.old != a.new)]
        .groupby(["old", "new"])
        .size()
        .reset_index(name="n")
    )
    b["link"] = (
        (b.n >= 30)
        & (b.n >= 0.95 * b.groupby("old").n.transform("sum"))
        & (b.n >= 0.95 * b.groupby("new").n.transform("sum"))
    )
    b.to_csv("meta/extra_donors.tsv", sep="\t", index=False)
    # retain annotated canonical versions for reprocessed cohorts
    w = a.groupby("i").row.apply(list).to_dict()
    resolved = {v["file_id"]: v["mode"] for v in read("technical/resolved_mode.tsv")}
    for i, c in enumerate(Q):
        r = cache(c["unit"])
        j = np.load(r / "keep.npy")
        jj = np.setdiff1d(j, np.array(w.get(i, []), dtype="i4"), assume_unique=True)
        p = pr[i]
        c["mode_fix"] = resolved.get(c["file_id"], "")
        c["removed_matches"] = len(j) - len(jj)
        c["reason"] = ""
        if p.startswith(("HCA/5a54c61", "GEO/GSE206147")):
            c["reason"] = "out of scope: COVID-19 tissue or rash"
        if p.startswith(
            (
                "GEO/GSE137029",
                "GEO/GSE204762",
                "HCA/8c4e43f",
                "专题资源/Gut Cell Atlas pediatric",
                "HCA/f7b464",
                "GEO/GSE162183",
            )
        ):
            c["reason"] = (
                "overlapping publication or reprocessing: retain annotated primary version"
            )
        if c["reason"]:
            jj = jj[:0]
        c["removed_context"] = len(j) - len(jj) - c["removed_matches"]
        c["final"] = len(jj)
        np.save(r / "final", jj)
    save("core/final.tsv", Q)
    print(
        "final",
        sum(c["final"] for c in Q),
        len({c["project"] for c in Q if c["final"]}),
        time.ctime(),
    )


if __name__ == "__main__":
    rev()
