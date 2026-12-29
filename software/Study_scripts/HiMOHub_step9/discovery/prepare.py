from assemble import *
import types
import re

vocab = {k: np.array(v) for k, v in json.loads((frozen / "categories.json").read_text()).items()}
ix = arr("archive_row")
clu = arr("cluster")
sc = arr("source_index")


def age(k):
    ns = re.findall(r"[\d.]+", k)
    if "decade stage" in k:
        a = "first second third fourth fifth sixth seventh eighth ninth tenth".split()
        return 5 + 10 * a.index(k.split()[0]) if k.split()[0] in a else np.nan
    return np.mean(list(map(float, ns[:2]))) if ns else np.nan


def select():
    x = read("sources.tsv")
    x["within"] = x.within.astype(int)
    x["n"] = x.n.astype(int)
    x["age_num"] = x.age.map(age)
    x["day_num"] = pd.to_numeric(x.day, errors="coerce").fillna(
        pd.to_numeric(x.visit.str.extract("^V([0-9]+)")[0], errors="coerce")
    )
    x["source"] = x.project.str.split("/").str[-1].str[:6]
    x.loc[x.project.str.contains("267033"), "source"] = "267033"
    x["dx"] = x.diagnosis_code.where(x.reference_class == "case", "Ref")
    x["region"] = x.tissue.replace(
        {
            "white blood cells": "blood",
            "dorsolateral prefrontal cortex": "cortex",
            "skin of body": "skin",
        }
    )
    base = ["project", "donor", "tissue", "modality"]
    keys = base + ["dx", "inflammation", "visit", "day", "sample", "site"]
    y = (
        x[(x.dx.str.fullmatch(r"\d\d\.\d\d|Ref")) & x.donor.ne("")]
        .groupby(keys, as_index=False)
        .agg(
            n=("n", "sum"),
            batch=("batch", lambda u: "|".join(sorted(set(u)))),
            sex=("sex", "first"),
            age_num=("age_num", "median"),
            day_num=("day_num", "first"),
            source=("source", "first"),
            region=("region", "first"),
            block=("block", "first"),
            disease=("disease", "first"),
        )
    )
    y = (
        y[y.groupby(base)["dx"].transform("nunique").eq(1)]
        .sort_values(["day_num", "n", "sample"], ascending=[True, False, True])
        .drop_duplicates(base)
    )
    y = y.sort_values(["source", "region", "dx", "donor"]).reset_index(drop=True)
    y["sid"] = np.arange(len(y))
    y.to_csv("specimens.tsv", sep="\t", index=False)
    x = x.merge(y[keys + ["sid"]], how="left", on=keys, validate="m:1")
    sid = np.full(len(ix), -1, dtype="int32")
    for f, xx in x.groupby("file_id"):
        a = np.load("meta/" + f + ".npz")
        sid[a["pos"]] = xx.sort_values("within").sid.fillna(-1).astype(int).values[a["idx"]]
    assert np.array_equal(np.bincount(sid[sid >= 0]), y.n)
    np.save("sid.npy", sid)
    print(len(y), y.n.sum(), y.donor.nunique(), flush=True)
    return sid


folder = d / "selected"
folder.mkdir(exist_ok=True)


def chunk(u):
    s, t = ix.searchsorted([u.start, u.stop])
    ids = sid[s:t]
    b = ids >= 0
    if not b.any():
        return
    g = folder / (u.unit + ".npz")
    h = folder / (u.unit + ".tsv")
    if g.exists() and h.exists():
        return
    key = ids[b] * 1000 + clu[s:t][b]
    k, inv, n = np.unique(key, return_inverse=True, return_counts=True)
    j = sc[s:t][b]
    mapping = np.load(src / "core/units" / u.unit / "genes.npy")
    pos = np.where(mapping >= 0)[0]
    mat = read_csr(src / u.matrix)
    assert u.scale == "counts"
    op = sp.csr_matrix((np.ones(len(j), dtype="float64"), (inv, j)), shape=(len(k), mat.shape[0]))
    matrix = sp.csr_matrix((np.ones(len(pos)), (pos, mapping[pos])), shape=(len(mapping), 25870))
    Z = op @ mat @ matrix
    assert Z.max() < 2**31
    Z = Z.astype("int32")
    Z.sort_indices()
    sp.save_npz(g, Z, compressed=False)
    pd.DataFrame(dict(key=k, n=n, unit=u.unit, measurement_id=u.Index, mapped=Z.sum(1).A1)).to_csv(
        h, sep="\t", index=False
    )


if __name__ == "__main__":
    sid = select()
    u = (
        pd.read_csv(rel / "units.tsv", sep="\t", keep_default_na=False)
        .reset_index(names="Index")
        .sort_values("n", ascending=False)
    )
    with get_context("fork").Pool(22) as pool:
        for j, _ in enumerate(
            pool.imap_unordered(chunk, [types.SimpleNamespace(**r) for r in u.to_dict("records")])
        ):
            if j % 500 == 0:
                print(j, flush=True)
    a = pd.concat(
        [pd.read_csv(j, sep="\t") for j in sorted(folder.glob("*.tsv"))], ignore_index=True
    )
    assert a.n.sum() == (sid >= 0).sum()
    a["sid"] = a.key // 1000
    a["cluster"] = vocab["cluster"][a.key.values % 1000]
    a["lineage"] = a.cluster.str.split(".").str[0]
    a.to_csv("selected.tsv", sep="\t", index=False)
    print(len(a), a.n.sum())
