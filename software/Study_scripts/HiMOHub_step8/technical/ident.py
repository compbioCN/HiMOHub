"""Link library rows by registered sample ID and exact barcode within sample. Rows index the prepared obs.pkl files."""

from barcodes import *


def obs(pref, partner):
    groups = [x for x in u.values() if x["file_id"].startswith(pref) and not x["exclude"]]
    with h5py.File(srcpath(groups[0]["file_id"]), "r", locking=False) as z:
        o = z["obs"]
        raw = o["_index"].asstr()[:]
        a = o[partner]
        codes = a["categories"].asstr()[:][a["codes"][:]]
        dd = []
        for t in groups:
            df = pd.read_pickle(here.parent / "core/units" / t["unit"] / "obs.pkl")
            j = np.flatnonzero(df.qc.to_numpy())
            k = df.row.values[j]
            dd.append(
                pd.DataFrame(
                    dict(retained_unit=t["unit"], retained_row=j, source=codes[k], barcode=raw[k])
                )
            )
    return pd.concat(dd, ignore_index=True)


def trim(v):
    m = re.search(r"[ACGT]{16}", v)
    return m[0] if m else ""


def tech(x):
    bx = get(x)
    ii = np.flatnonzero(
        pd.read_pickle(here.parent / "core/units" / x["unit"] / "obs.pkl").qc.values
    )
    return pd.DataFrame(dict(unit=x["unit"], row=ii, barcode=[trim(v) for v in bx[ii]]))


def test(pref, partner, proj):
    D = obs(pref, partner)
    D["barcode"] = D.barcode.map(trim)
    assert D.barcode.ne("").all()
    n = len(D)
    A = []
    Y = []
    for x in u.values():
        if x["project"] not in proj or x["exclude"]:
            continue
        f = x["file_id"]
        name = rows[f]["name"]
        sg = name.split("_")[0] if pref == "ba168" else name.split("_")[1]
        T = tech(x)
        H = D[D.source.str.endswith(sg)]
        assert not T.barcode.duplicated().any() and T.barcode.ne("").all()
        H = H.drop_duplicates("barcode", keep=False)
        G = T.merge(H, on="barcode", validate="1:1")
        G["reason"] = "matched " + x["project"] + " " + sg + " and barcode"
        Y.append(G[["unit", "row", "retained_unit", "retained_row", "reason"]])
        A.append(
            dict(
                project=x["project"],
                file_id=f,
                unit=x["unit"],
                sample=sg,
                library_n=len(T),
                atlas_sample_n=len(H),
                matched=len(G),
                atlas_file=next(a["file_id"] for a in u.values() if a["file_id"].startswith(pref)),
            )
        )
    s = pd.DataFrame(A)
    print(
        pref, n, s.groupby("project")[["library_n", "atlas_sample_n", "matched"]].sum(), flush=True
    )
    print(s[["sample", "library_n", "atlas_sample_n", "matched"]].head(5), flush=True)
    return s, pd.concat(Y, ignore_index=True)


if __name__ == "__main__":
    a, x = test("ba168", "donor_id", {"GEO/GSE152042", "GEO/GSE164241"})
    b, y = test("2603c", "sample_id", {"GEO/GSE173896"})
    s = pd.concat([a, b], ignore_index=True)
    h = pd.concat([x, y], ignore_index=True)
    assert (
        not h.duplicated(["unit", "row"]).any()
        and not h.duplicated(["retained_unit", "retained_row"]).any()
    )
    s.to_csv("confirmed_oral_lung_pairs.tsv", sep="\t", index=False)
    h.to_csv(
        "confirmed_oral_lung_rows.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "compresslevel": 1},
    )
