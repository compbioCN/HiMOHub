"""Same-cell links for selected CITE and immune-repertoire data. No donor-level exports."""

from pathlib import Path
import os
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, load_npz

out = Path(__file__).resolve().parent
home = out.parent
base = home / "reference_atlas"
rel = base / "release"
objects = Path(os.environ.get("HIMO_OBJECTS", home / "HiMOHub_downstream/objects"))
sel = np.load(rel / "analysis_rows.npy", mmap_mode="r")
assert len(sel) == 23031807
units = pd.read_csv(rel / "units.tsv", sep="\t")


def source(fid):
    (path,) = list((objects / fid[:2] / fid).glob("*.h5*"))
    return h5py.File(path, "r", locking=False)


def cat(o, k):
    v = o[k]
    if isinstance(v, h5py.Group):
        return np.append(v["categories"][:], b"NA")[v["codes"][:]]
    return v[:]


def obs(fid, atlas):
    data = []
    for g in units[units.file_id == fid].itertuples():
        a, b = sel.searchsorted([g.start, g.stop])
        s = slice(g.start, g.stop)
        pos = sel[a:b] - g.start
        ii = atlas["source_index"][s][pos]
        rows = atlas["row"][s][pos]
        meta = pd.read_csv((base / g.matrix).parent / "obs.tsv.gz", sep="\t", usecols=["row"])
        assert np.array_equal(meta.row.values[ii], rows)
        codes = atlas["lineage/codes"][s][pos]
        assert min(codes) >= 0
        data.append(
            pd.DataFrame(
                dict(
                    row=rows,
                    major=atlas["lineage/categories"].asstr()[:][codes],
                    idx=ii,
                    matrix=g.matrix,
                    total=atlas["total"][s][pos],
                )
            )
        )
    frame = pd.concat(data, ignore_index=True)
    assert frame.row.is_unique and frame.row.min() >= 0
    return frame


def check_rna(frame, rna):
    # Check every count in every named RNA row against its original cell.
    for name, group in frame.groupby("matrix"):
        ref = load_npz(base / name)[group.idx.values]
        assert (ref != rna[group.row.values]).nnz == 0
        assert np.array_equal(np.asarray(ref.sum(1)).ravel(), group.total.values)


def cite(atlas):
    z = pd.read_csv(home / "study_harmonization/multi/cite_qc.tsv", sep="\t")
    assert set(z.file_id) == set(units.loc[units.project == "GEO/GSE345981", "file_id"])
    stats = []
    for r in z.itertuples():
        t = obs(r.file_id, atlas)
        with source(r.file_id) as h:
            m = h["matrix"]
            assert len(np.unique(m["barcodes"][:])) == r.input_cells == m["shape"][1]
            typ = m["features/feature_type"][:]
            a = typ == b"Antibody Capture"
            assert a.sum() == 42 and (typ[~a] == b"Gene Expression").all()
            x = csr_matrix(
                (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:][::-1]
            )
            x.sum_duplicates()
            x.eliminate_zeros()
            y = x[:, ~a]
            check_rna(t, y)
            n = y.sum(1).A1
            ng = np.diff(y.indptr)
            mt = y[:, np.char.startswith(m["features/name"][:][~a].astype(str), "MT-")].sum(1).A1
            joint = (
                (ng >= 200)
                & (ng <= 6000)
                & (n >= 500)
                & (n <= 40000)
                & (mt <= 0.2 * n)
                & (x[:, a].sum(1).A1 >= 100)
            )
            assert joint.sum() == r.retained
            stats.append(
                dict(
                    project="GSE345981",
                    diagnosis=r.diagnosis,
                    batch=r.batch,
                    libraries=1,
                    named=len(t),
                    paired=int(joint[t.row.values].sum()),
                    antibodies=42,
                )
            )
    return (
        pd.DataFrame(stats)
        .groupby(["project", "diagnosis", "batch", "antibodies"], as_index=False)
        .sum()
    )


def receptor(atlas):
    z = pd.read_csv(home / "assay_comparisons/extended/tables/SLE_clone_profiles.tsv", sep="\t")
    stats = []
    for (project, fid, mod), tab in z.groupby(["project", "file_id", "modality"]):
        t = obs(fid, atlas)
        with source(fid) as h:
            o = h["obs"]
            ids = o["_index"][:]
            assert len(np.unique(ids)) == len(ids)
            other = "BCR" if mod == "TCR" else "TCR"
            cl = cat(o, "raw_clonotype_id")
            ok = (
                cat(o, "is_primary_data")
                & cat(o, mod + ".contig")
                & ~cat(o, other + ".contig")
                & (cl != b"NA")
            )
            assert not np.isin(cl[ok], [b"", b"None", b"nan"]).any()
            sm = cat(o, "sample").astype(str)
            assert (
                pd.Series(sm[ok]).value_counts().reindex(tab["sample"], fill_value=0).values
                == tab.depth.values
            ).all()
            meta = tab.set_index("sample")
            for key, field in [("donor_id", "donor"), ("timepoint", "visit")]:
                assert (cat(o, key).astype(str) == meta[field].reindex(sm).values).all()
            # These are obs annotations in the source H5AD, linked by original row.
            idx = t.row.values
            assert h["raw/X"].attrs["shape"][0] == len(ids) and idx.max() < len(ids)
            lineage = ["T"] if mod == "TCR" else ["B", "Plasma"]
            keep = ok[idx] & t.major.isin(lineage).values
            n = pd.Series(sm[idx[keep]]).value_counts().reindex(tab["sample"], fill_value=0)
            assert tab[["donor", "visit"]].duplicated().sum() == 0
            eligible = tab.loc[n.values >= 100]
            base_d = set(eligible.loc[eligible.visit == "Base", "donor"])
            for visit in ["Base", "D28", "M3"]:
                selected = eligible[eligible.visit == visit]
                m = np.isin(sm[idx], tab.loc[tab.visit == visit, "sample"])
                stats.append(
                    dict(
                        project=project,
                        assay=mod,
                        visit=visit,
                        named=m.sum(),
                        receptor=(ok[idx] & m).sum(),
                        same_lineage=(keep & m).sum(),
                        donors_ge100=selected.donor.nunique(),
                        with_base_ge100=len(base_d & set(selected.donor)),
                    )
                )
    return pd.DataFrame(stats)


if __name__ == "__main__":
    with h5py.File(rel / "HiMOHub.h5ad", "r") as f:
        for label, func in [("cite", cite), ("receptor", receptor)]:
            df = func(f["obs"])
            print(df.to_string(index=False), flush=True)
            df.to_csv(out / (label + "_pairs.tsv"), sep="\t", index=False)
