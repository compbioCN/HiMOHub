from fit import *

p = Path("core/final.tsv")
old = Path("meta/before_flags.tsv")
if not old.exists():
    shutil.copyfile(p, old)
Q = list(read(old))
ids = (
    pd.read_csv("technical/within_rows.tsv.gz", sep="\t").groupby("unit").row.apply(list).to_dict()
)


def update(c):
    r = cache(c["unit"])
    c["multiplet"] = 0
    c["same_sample"] = 0
    if not int(c["final"]):
        return c
    j0 = r / "before_flags.npy"
    if not j0.exists():
        shutil.copyfile(r / "final.npy", j0)
    j = np.load(j0)
    if c["unit"] in ids:
        j1 = np.setdiff1d(j, ids[c["unit"]])
        c["same_sample"] = len(j) - len(j1)
        j = j1
    if int(c["labels"]) > 0:
        x = pd.read_pickle(r / "obs.pkl").label
        k = x.str.match(
            r"^(?:multiplet|doublet|doublets|multiplets)(?:_|\b)", case=False, na=False
        ).to_numpy()[j]
        c["multiplet"] = int(k.sum())
        j = j[~k]
    if len(j) != int(c["final"]):
        np.save(r / "final.npy", j)
    c["final"] = len(j)
    return c


with mp.get_context("fork").Pool(16) as t:
    Q = t.map(update, Q)
save("core/atlas.tsv", Q)
print({s: sum(int(c[s]) for c in Q) for s in ["multiplet", "same_sample", "final"]})
