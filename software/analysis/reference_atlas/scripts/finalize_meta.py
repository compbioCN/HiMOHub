from records import *

links = Counter(
    (x["donor"], x["linked"])
    for x in read("meta/extra_links.tsv.gz")
    if x["donor"] != x["linked"] and x["donor"] and x["linked"]
)
new = [dict(old=a, new=b, n=n, link=True) for (a, b), n in links.items() if n >= 30]
assert len(new) == 9
old = list(read("meta/extra_donors.tsv"))
known = {r["old"] for r in old}
save("meta/extra_donors.tsv", old + [r for r in new if r["old"] not in known])
Q = list(read("core/atlas.tsv"))
for c in Q:
    if c["file_id"].startswith("6d5e9e50"):
        c["mode_fix"] = "nucleus"
        assert int(c["final"]) == 15714
save("core/atlas.tsv", Q)
M = {a: b for a, b in links}
for c in Q:
    if not c["project"].startswith(("CELLxGENE/dc30c3", "GEO/GSE118257")):
        continue
    f = fixed / (c["unit"] + ".pkl")
    df = pd.read_pickle(f)
    df["mode"] = pd.Categorical.from_codes(np.zeros(len(df), "i1"), ["nucleus"])
    df["donor"] = df.donor.astype(object).replace(M).astype("category")
    df.to_pickle(f)
for t in ["clinical", "donor_strata"]:
    f = "core/" + t + ".tsv.gz"
    tab = pd.read_csv(f, sep="\t", keep_default_na=False, dtype=str)
    tab.loc[tab.project.str.startswith("CELLxGENE/dc30c3"), "mode"] = "nucleus"
    tab.donor = tab.donor.replace(M)
    tab.to_csv(f, sep="\t", index=False, compression={"method": "gzip", "compresslevel": 1})
    tab.n = tab.n.astype(int)
    print(
        tab.groupby("mode").n.sum(),
        tab[tab.donor != ""].donor.nunique(),
        tab.project.nunique(),
        tab.block.nunique(),
    )
for t in ["core/linked_donors.tsv"]:
    save(t, [dict(donor=x["donor"], linked=M.get(x["linked"], x["linked"])) for x in list(read(t))])
f = "clusters/original.tsv.gz"
d = pd.read_csv(f, sep="\t", keep_default_na=False)
d.loc[d.project.str.startswith("CELLxGENE/dc30c3"), "mode"] = "nucleus"
assert d.cells.sum() == tab.n.sum(), d.cells.sum()
d.to_csv(f, sep="\t", index=False, compression={"method": "gzip", "compresslevel": 1})
