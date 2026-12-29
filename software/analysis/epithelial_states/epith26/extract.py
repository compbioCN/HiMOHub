"""Full public skin transcriptomes. Cross-check against frozen V25 inputs."""

from pathlib import Path
import pandas as pd, numpy as np, gzip

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
Q = D / "private"
O = D / "public"


def main():
    base = W / "follow/private"
    skin = pd.read_pickle(base / "skin.pkl")
    old, meta = pd.read_pickle(W / "core25/private/serial.pkl")
    src = pd.read_table(R / "source_registry/tables/file_index.tsv")
    anno = pd.read_table(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
    ref = (
        pd.read_table(R / "reference_atlas/core/ensembl.tsv")
        .drop_duplicates("id", keep=False)
        .set_index("id")
        .gene
    )
    x = {}
    for k, t in skin.items():
        f = src[src.projects == "GEO/GSE" + k].original_path.to_list()
        if k == "268958":
            y = pd.read_csv(f[1], sep=r"\s+", index_col=0)
            y = y.groupby(ref.reindex(y.index)).sum()
            y = np.log2(1 + y.div(y.sum()) * 1e6).T
            y = y.loc[t.title.str.split(",").str[0]].set_axis(t.index)
        else:
            with gzip.open(base / "GSE130588.gz" if k == "130588" else f[0], "rt") as f0:
                for l in f0:
                    if l.startswith("!series_matrix_table_begin"):
                        break
                y = pd.read_table(f0, comment="!", index_col=0, low_memory=False)
            y.index = y.index.astype(str)
            mp = anno[anno.platform.eq(t.platform.iloc[0])].set_index("feature").symbol
            assert mp.index.is_unique
            y = y.groupby(mp).median().T.loc[t.index]
        pd.testing.assert_frame_equal(old[k], y[old[k].columns])
        assert t.index.equals(meta[k].index)
        x[k] = y
        print(k, y.shape, y.min().min(), y.max().max(), flush=True)
    pd.to_pickle((x, meta), Q / "skin.pkl")


if __name__ == "__main__":
    main()
