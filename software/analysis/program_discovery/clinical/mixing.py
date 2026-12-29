"""Re-evaluate global integration on the final named reference intersection."""

from base import *
import h5py
from sklearn.preprocessing import normalize
from time import time
from scipy.spatial.distance import cdist

s8 = rootdir / "reference_atlas"
rel = s8 / "release"


def readref():
    d = pd.read_pickle(s8 / "models/assigned.pkl")
    sel = np.load(rel / "analysis_rows.npy", mmap_mode="r")
    assert len(sel) == 23031807
    with h5py.File(rel / "HiMOHub.h5ad", "r") as h:
        o = h["obs"]
        j = sel[o["reference_cell"][:][sel]]
        fields = {}
        for k in ["unit", "project", "block", "lineage", "modality", "tissue"]:
            idx = o[k + "/codes"][:][j]
            assert min(idx) >= 0
            fields[k] = o[k + "/categories"].asstr()[:][idx]
        fields["pos"] = o["source_index"][:][j]
        fields["absolute"] = j
        a = pd.DataFrame(fields)
        assert a.duplicated(["unit", "pos"]).sum() == 0
        p = h["obsm/X_pca_corrected"]
        assert p.chunks is None
        array = np.memmap(
            rel / "HiMOHub.h5ad", mode="r", offset=p.id.get_offset(), shape=p.shape, dtype=p.dtype
        )
        after = normalize(array[j])
    d["model_row"] = np.arange(len(d))
    v = a.merge(
        d[["unit", "pos", "project", "block", "model_row"]],
        on=["unit", "pos", "project", "block"],
        validate="1:1",
        how="left",
    )
    assert v.absolute.is_monotonic_increasing and v.model_row.notna().all()
    model = np.load(s8 / "models/Global/model.npz")
    assert np.array_equal(model["j"], np.arange(len(d)))
    before = normalize(np.load(s8 / "models/pc0.npy")[v.model_row])
    trained = model["Z"][v.model_row]
    print(
        "matched",
        len(v),
        "release vs fitted cosine",
        np.percentile((after * trained).sum(1), [0, 1, 5, 50, 95, 100]),
    )
    return v, before, after


def metrics(v, before, after, minimum=100, seed=87341):
    rng = np.random.default_rng(seed)
    results = []
    samples = []
    for (tissue, tech), g in v.groupby(["tissue", "modality"]):
        if not tissue.strip() or tissue in ["Other", "unknown"] or tech not in ["cell", "nucleus"]:
            continue
        groups = [q.index.to_numpy() for b, q in g.groupby("block") if len(q) >= minimum]
        m = len(groups)
        if m < 2:
            continue
        # Equal numbers per block within each tissue and technology stratum.
        keep = min(min(map(len, groups)), 300, 12000 // m)
        a = np.concatenate([rng.choice(idx, keep, replace=False) for idx in groups])
        labs = v.lineage.values[a]
        source = v.block.values[a]
        if len(np.unique(labs)) < 2:
            continue
        sample = v.iloc[a][["absolute", "tissue", "modality", "block", "lineage"]].copy()
        names, counts = np.unique(labs, return_counts=True)
        row = dict(
            tissue=tissue,
            modality=tech,
            sources=m,
            n=len(a),
            per_source=keep,
            lineages=len(names),
            null_source=(keep - 1) / (len(a) - 1),
            null_lineage=counts @ (counts - 1) / (len(a) * (len(a) - 1)),
        )
        for nm, coords in [("before", before), ("after", after)]:
            z = coords[a]
            assert (np.abs(np.linalg.norm(z, axis=1) - 1) < 1e-5).all()
            nn = []
            for start in range(0, len(z), 500):
                q = np.arange(start, min(start + 500, len(z)))
                sim = z[q] @ z.T
                sim[np.arange(len(q)), q] = -np.inf
                nn.append(np.argpartition(-sim, 14, axis=1)[:, :15])
            nn = np.vstack(nn)
            source_match = source[nn] == source[:, None]
            lineage_match = labs[nn] == labs[:, None]
            for k, x in [
                ("source", source_match),
                ("lineage", lineage_match),
                ("other_source_same_lineage", ~source_match & lineage_match),
            ]:
                row[k + "_" + nm] = x.mean()
                sample[k + "_" + nm] = x.sum(1)
        results.append(row)
        samples.append(sample)
    return pd.DataFrame(results).sort_values(
        ["modality", "n", "tissue"], ascending=[True, False, True]
    ), pd.concat(samples)


if __name__ == "__main__":
    v, b, a = readref()
    d, f = metrics(v, b, a)
    print(
        d[
            [
                "tissue",
                "modality",
                "n",
                "sources",
                "source_before",
                "source_after",
                "lineage_before",
                "lineage_after",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print("total", len(d), d.n.sum(), f.block.nunique())
    save(d, "mixing")
    f.to_csv(out / "mixing_profiles.tsv.gz", sep="\t", index=False)
