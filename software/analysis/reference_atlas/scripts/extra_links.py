from records import *

base = list(read("core/atlas.tsv"))
df = pd.read_csv("meta/extra_duplicate_rows.tsv", sep="\t")
ex = {}
for u, x in df.groupby("unit"):
    r = cache(u)
    h = np.load(r / "simple2.npz")["h"][x.pos.values]
    idx = pd.read_pickle(r / "obs.pkl").iloc[x.pos.values]
    ex[u] = pd.DataFrame(
        dict(
            unit=u,
            pos=x.pos.values,
            donor=idx.donor.astype(object).values,
            arm=idx.arm.astype(object).values,
        ),
        index=h,
    )
all0 = pd.concat(list(ex.values()))
n = np.array(list(all0.index), dtype="u8")
n.sort()
pairs = []
for c in base:
    if not int(c["final"]):
        continue
    r = cache(c["unit"])
    p = r / "simple2.npz"
    if not p.exists():
        continue
    j = np.load(r / "final.npy")
    h = np.load(p)["h"][j]
    s = n[np.minimum(np.searchsorted(n, h), len(n) - 1)] == h
    if s.any():
        y = pd.read_pickle(r / "obs.pkl").iloc[j[s]]
        pairs.append(
            pd.DataFrame(
                dict(
                    target=c["project"],
                    winner=c["unit"],
                    j=j[s],
                    linked=y.donor.astype(object).values,
                    group=y.arm.astype(object).values,
                ),
                index=h[s],
            )
        )
w = all0.join(pd.concat(pairs))
print(w.groupby(["unit", "target", "arm", "group"]).size().to_string()[:825])
w.to_csv("meta/extra_links.tsv.gz", sep="\t", index=False)
