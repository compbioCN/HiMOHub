from base31 import *


def rectify():
    u = next(x for x in files(3125) if "maf" in x.name)
    d = pd.read_table(u.path, keep_default_na=False)
    assert not d.iloc[:, 18:].to_numpy().any()
    save(
        3125,
        "m24fdf5843",
        d[["chemical_shift"]].apply(pd.to_numeric, errors="coerce"),
        d.metabolite_identification + " · " + d.database_identifier,
        "NMR reference peaks",
        "Chemical shift",
        "statistics",
        u.name,
        ["Chemical shift"],
        "Only NMR annotations are available. All 58 abundance columns are empty.",
        True,
    )
    for k in ["1916_afa2e72a", "2163_a55f37ad"]:
        directory = OUT / k
        t = json.load(open(directory / "info.json"))
        z = np.load(directory / "matrix.npy")
        keep = np.isfinite(z).any(axis=0)
        if keep.all():
            continue
        assert keep[: keep.sum()].all()
        save(
            t["idx"],
            k.split("_", 1)[1],
            z[:, keep],
            (directory / "names.txt").read_text().splitlines(),
            t["title"],
            t["scale"],
            t["unit"],
            t["origin"],
            np.array(t["labels"])[keep],
            t["notes"] + " Trailing empty fields excluded.",
            True,
        )


if __name__ == "__main__":
    import recover31

    recover31.recover(1804)
    rectify()
