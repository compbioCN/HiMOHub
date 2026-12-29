from rescue import *
import hashlib
import sys


def audit(p):
    try:
        r = json.loads(p.read_text())
        k = p.stem
        assert k == str(r["idx"]) + "_" + r["file_id"][:16] == r["key"]
        with np.load(D / (k + ".npz"), allow_pickle=False) as f:
            z = {q: f[q] for q in f.files}
        assert set(z) == {"feature", "n", "mean", "minimum", "maximum", "sd_population"} and all(
            len(q) == r["features"] for q in z.values()
        )
        assert (
            np.all(z["n"] > 0)
            and z["n"].sum() == r["observed"]
            and z["n"].max() <= r["columns"]
            and z["feature"].dtype.kind == "U"
        )
        assert all(np.isfinite(z[q]).all() for q in z if q != "feature")
        assert (
            (z["minimum"] <= z["mean"] + 1e-9).all()
            and (z["mean"] <= z["maximum"] + 1e-9).all()
            and (z["sd_population"] >= 0).all()
        )
        fingerprint = hashlib.sha256(z["feature"].tobytes() + z["mean"].tobytes()).hexdigest()
        return {**r, "fingerprint": fingerprint}
    except Exception as e:
        print(p.name, str(e), flush=True)
        raise


if __name__ == "__main__":
    files = sorted(D.glob("[0-9]*.json"))
    with Pool(5) as pool:
        rows = pool.map(audit, files)
    df = pd.DataFrame(rows)
    assert df.key.is_unique and not df.source.str.contains("/").any()
    orig = pd.read_table(W / "release/Study_directory_16.tsv")
    assert len(df.merge(orig[["idx", "project", "assay"]], validate="m:1")) == len(df)
    assert not df.assay.isin(["sc/snRNA", "CITE / AbSeq"]).any()
    df.to_csv(D / "validated.tsv", sep="\t", index=False)
    print(
        df.groupby("assay")
        .agg(
            reg=("idx", "nunique"),
            files=("key", "size"),
            features=("features", "sum"),
            spots=("spots", "sum"),
        )
        .to_string()
    )
    x = df.drop_duplicates("fingerprint")
    print(
        "All",
        df.idx.nunique(),
        len(df),
        df.features.sum(),
        int(df.spots.sum()),
        "Unique",
        len(x),
        int(x.spots.sum()),
    )
    print(
        "duplicates",
        df.loc[df.fingerprint.duplicated(False), ["idx", "source", "spots"]]
        .sort_values(["spots", "idx"])
        .to_string(index=False),
    )
    print("Reg", ",".join(map(str, sorted(df.idx.unique()))))
