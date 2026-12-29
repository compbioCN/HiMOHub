"""Pooled 200 bp autosomal bins containing ATAC summits in PsA and control blood T cells."""

from build_omics import SOURCE, HERE, pd, np
from multiprocessing import get_context


def summits(arg):
    key, sample = arg
    (path,) = (SOURCE / "extended/work" / key).glob(sample + "*.narrowPeak.gz")
    data = pd.read_table(
        path, header=None, usecols=[0, 1, 2, 9], names=["chr", "start", "end", "summit"]
    )
    data = data[data.chr.isin(["chr" + str(n) for n in range(1, 23)]) & (data.summit >= 0)]
    assert (data.start + data.summit < data.end).all()
    return np.unique(data.chr.str[3:].astype(int) * 10000000 + (data.start + data.summit) // 200)


if __name__ == "__main__":
    obs = pd.read_table(SOURCE / "extended/tables/peak_libraries.tsv")
    obs = obs[(obs.project == "GEO/GSE282992") & obs.subset.isin(["CD4", "CD8"])]
    assert len(obs) == 116 and not obs.duplicated(["donor", "subset"]).any()
    with get_context("fork").Pool(4) as pool:
        mask = pool.map(summits, zip(obs.file_id, obs["sample"]))
    keys, n = np.unique(np.concatenate(mask), return_counts=True)
    keys = keys[(n >= 0.1 * len(obs)) & (n <= 0.9 * len(obs))]
    centers = pd.DataFrame(
        dict(
            chrom="chr" + pd.Series(keys // 10000000).astype(str),
            start=keys % 10000000 * 200,
            end=keys % 10000000 * 200 + 200,
        )
    )
    matrix = np.array([np.isin(keys, k) for k in mask], bool)
    np.testing.assert_array_equal(
        matrix.sum(axis=0), n[(n >= 0.1 * len(obs)) & (n <= 0.9 * len(obs))]
    )
    centers.to_csv(HERE / "cache/blood.bed", header=False, index=False, sep="\t")
    np.savez_compressed(
        HERE / "cache/blood.npz", matrix=matrix, samples=obs["sample"].values.astype(str)
    )
    print(matrix.shape)
