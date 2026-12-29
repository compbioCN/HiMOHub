"""Flag source symbols mapping from more than one assayed feature in a contributing unit."""

from build import *


def mapping():
    count = np.zeros(cover.shape, dtype="uint16")
    per_project = np.zeros((len(studies), G), dtype="uint16")
    with open(H / "units.tsv") as inp:
        for k, u in enumerate(csv.DictReader(inp, delimiter="\t")):
            if int(u["keep"]) == 0:
                continue
            i = int(u["id"])
            cols = np.load(D.parent / "core/units" / u["unit"] / "genes.npy")
            n = np.bincount(cols[cols >= 0], minlength=G)
            assert np.array_equal(n > 0, cover[k]) and n.max() < 65536
            count[k] = n
            per_project[i] = np.maximum(per_project[i], count[k])
    np.save(W / "features_per_unit.npy", count)
    np.save(W / "max_features.npy", per_project)
    with (W / "collapsed_features.tsv").open("w") as out:
        out.write("id\tproject\tgene\tmax_features\tunits_with_multiple_features\n")
        for i in range(len(studies)):
            multi = (count[[k for k, *_ in units[i]]] > 1).sum(0)
            for j in np.flatnonzero(multi):
                out.write(
                    f"{i}\t{studies[i]['project']}\t{genes[j]}\t{per_project[i, j]}\t{multi[j]}\n"
                )
    print(
        "symbols with multiple source features in any unit", np.any(per_project > 1, axis=0).sum()
    )
    return per_project


def mask(per_project):
    for i in range(len(studies)):
        for group in grouping:
            x = O / f"{i}_{group}.npy"
            stat = np.load(x, mmap_mode="r+")
            stat[:, 1, per_project[i] > 1] = np.nan
            stat.flush()
            del stat


if __name__ == "__main__":
    mask(mapping())
