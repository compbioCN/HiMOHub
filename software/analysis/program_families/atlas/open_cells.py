"""Index by filtered analysis row. Archive row is returned for traceability."""

from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, h5py, json

base = Path(__file__).resolve().parent / "cells"
frozen = base.parents[2] / "program_discovery/discovery/population"


def read(name):
    return pd.read_csv(base / name, sep="\t", keep_default_na=False)


def fetch(
    start,
    stop,
    columns=("modality", "lineage", "cluster", "unit", "tissue", "diagnosis_code", "donor"),
):
    assert 0 <= start < stop <= 23031807
    xs = []
    scores = []
    obs = []
    genes = read("genes.tsv").gene.to_numpy()
    for u in read("index.tsv").itertuples():
        if not u.profiles or u.start >= stop or u.stop <= start:
            continue
        sl = slice(max(0, start - u.start), min(stop, u.stop) - u.start)
        with h5py.File(base / u.path) as h:
            z = h["indptr"][sl.start : sl.stop + 1]
            i = slice(z[0], z[-1])
            xs.append(
                sp.csr_matrix(
                    (h["data"][i], h["indices"][i], z - z[0]), shape=(len(z) - 1, len(genes))
                )
            )
            F = np.load(base / f"{u.shard:03d}.family.npy", mmap_mode="r")
            scores.append(np.column_stack([h["scores"][sl], F[sl]]))
            obs.append(pd.DataFrame({k: h[k][sl] for k in ["archive_row", "measurement_id"]}))
    O = pd.concat(obs, ignore_index=True)
    cats = json.loads((frozen / "categories.json").read_text())
    for k in columns:
        O[k] = np.asarray(cats[k])[np.load(frozen / (k + ".npy"), mmap_mode="r")[start:stop]]
    S = pd.DataFrame(
        np.vstack(scores),
        columns=list(read("programs.tsv").program) + list(read("families.tsv").family),
    )
    return sp.vstack(xs), genes, S, O


if __name__ == "__main__":
    t = read("index.tsv")
    assert (t.start.iloc[1:].values == t.stop.iloc[:-1].values).all()
    for row in t.itertuples():
        if not row.profiles:
            continue
        with h5py.File(base / row.path) as h:
            assert h["indptr"][-1] == row.nnz and h["scores"].shape == (row.profiles, 82)
            assert np.load(base / f"{row.shard:03d}.family.npy", mmap_mode="r").shape == (
                row.profiles,
                85,
            )
    for j in [0, t.stop.iloc[0] - 2, 23031803]:
        X, G, S, O = fetch(j, j + 4)
        assert X.shape == (4, len(G)) and S.shape == (4, 167)
    print("Checked", len(t), t.profiles.sum(), X.shape, S.shape)
