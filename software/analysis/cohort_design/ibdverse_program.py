"""IBDverse exploratory reuse of one discovery source. Export group summaries only.

Run python3 -B ibdverse_program.py.
Each cell population is evaluated in the same pool of CD donors with blood
and ileum. All labels refer to local ileal inflammation. The 29-gene score
is the mean of the gene-wise log2(1+CPM) after summing counts per donor.
"""

from pathlib import Path
import sys
import struct
import zipfile
from concurrent.futures import ThreadPoolExecutor
import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats

here = Path(__file__).resolve().parent
root = here.parent / "reference_atlas"
release = root / "release"
sys.path.insert(0, str(release))
from figure_selection import figure_mask

program = "MP_Epithelial_01"
block = "sc_1fd70461a2174d4bbc87"
old = pd.read_csv(here.parent / "cohort_inventory/atlas/programs.tsv", sep="\t").set_index("program")
panel = old.loc[program, "top30"].split("|")
panel.remove("CXCL11")
assert len(panel) == len(set(panel)) == 29
genes = pd.read_csv(root / "core/genes.tsv", sep="\t", na_filter=False).set_index("gene").index
ids = genes.get_indexer(panel)
assert min(ids) >= 0
units = pd.read_csv(release / "units.tsv", sep="\t")
units = units.loc[units.block.eq(block)]
assert units.project.nunique() == 2 and set(units.scale) == {"counts"}
measured = sparse.load_npz(release / "measured_genes.npz")[units.index][:, ids]
assert measured.toarray().all()
names = ["donor", "tissue", "reference_class", "disease", "inflammation", "lineage"]
pieces = []
with h5py.File(release / "HiMOHub.h5ad", "r") as f:
    obs = f["obs"]
    assert np.array_equal(f["var"][f["var"].attrs["_index"]].asstr()[:], genes.to_numpy())
    for u in units.itertuples():
        keep = figure_mask("named", u.start, u.stop)
        sl = slice(u.start, u.stop)
        d = {}
        for k in names:
            codes = obs[k + "/codes"][sl][keep]
            d[k] = np.where(codes >= 0, obs[k + "/categories"].asstr()[:][codes], "")
        x = pd.DataFrame(d)
        ix = (
            x.reference_class.eq("case")
            & x.disease.eq("Crohn disease")
            & x.donor.ne("")
            & x.tissue.isin(["blood", "ileum"])
        )
        x = x.loc[ix].copy()
        x["project"], x["unit"] = u.project, u.unit
        x["src"] = obs["source_index"][sl][keep][ix]
        x["total"] = obs["total"][sl][keep][ix].astype("int64")
        pieces.append(x)
x = pd.concat(pieces, ignore_index=True)
projects = x.groupby(["donor", "tissue"]).project
assert projects.nunique().eq(1).all()
pairs = projects.first().unstack().dropna()
x = x[x.donor.isin(pairs.index)]
assert (
    len(x) == 661433 and len(pairs) == 88 and x.groupby("donor").inflammation.nunique().eq(1).all()
)
labels = x[x.tissue.eq("ileum")].groupby("donor").inflammation.first()
assert labels.value_counts().to_dict() == {"inflamed": 46, "uninflamed": 42}
x = x[x.lineage.isin(["T", "MonoMac"]) | (x.tissue.eq("ileum") & x.lineage.eq("Epithelial"))]
cols = ["tissue", "lineage", "donor"]
groups = x.groupby(cols, sort=True)
pb = groups.total.agg(["size", "sum"])
x = x.assign(group=groups.ngroup())
chunks = dict(tuple(x.groupby("unit")))


def read_csr(path):
    """Memory-map uncompressed CSR members to avoid expanding all source shards."""
    with zipfile.ZipFile(path) as archive, open(path, "rb") as f:
        if any(m.compress_type != zipfile.ZIP_STORED for m in archive.infolist()):
            return sparse.load_npz(path).tocsr()

        def array(name):
            m = archive.getinfo(name + ".npy")
            f.seek(m.header_offset + 26)
            name_size, extra_size = struct.unpack("<HH", f.read(4))
            f.seek(name_size + extra_size, 1)
            version = np.lib.format.read_magic(f)
            assert version == (1, 0)
            shape, order, dtype = np.lib.format.read_array_header_1_0(f)
            assert not dtype.hasobject and not order
            return np.memmap(path, dtype, mode="r", shape=shape, offset=f.tell())

        assert array("format").item() == b"csr"
        return sparse.csr_matrix(
            (array("data"), array("indices"), array("indptr")),
            shape=tuple(array("shape")),
            copy=False,
        )


def aggregate(u):
    part = chunks[u.unit]
    src = part.src.to_numpy()
    mapping = np.load(root / "core/units" / u.unit / "genes.npy")
    take = np.where(np.isin(mapping, ids))[0]
    assert len(take) == len(ids) and set(mapping[take]) == set(ids)
    take = take[pd.Index(mapping[take]).get_indexer(ids)]
    mat = read_csr(root / u.matrix)
    assert mat.shape[1] == len(mapping) and src.min() >= 0 and src.max() < mat.shape[0]
    assert len(np.unique(src)) == len(src)
    assert (mat.indptr[src + 1] > mat.indptr[src]).all()
    totals = np.add.reduceat(mat.data, mat.indptr[:-1].clip(max=mat.nnz - 1), dtype=np.float64)[src]
    assert np.array_equal(totals, part.total)
    subset = mat[:, take][src]
    assert (subset.data >= 0).all() and np.array_equal(subset.data, np.rint(subset.data))
    membership = sparse.csr_matrix(
        (np.ones(len(src), dtype="int64"), (part.group.to_numpy(), np.arange(len(src)))),
        shape=(len(pb), len(src)),
    )
    return (membership @ subset.astype("int64")).toarray()


with ThreadPoolExecutor(max_workers=8) as pool:
    y = sum(pool.map(aggregate, (u for u in units.itertuples() if u.unit in chunks)))
pb["score"] = np.log2(1 + y * 1e6 / pb["sum"].to_numpy()[:, None]).mean(axis=1)
pb["detected"] = (y > 0).sum(axis=1)
ok = pb[(pb["size"] >= 20) & (pb["sum"] >= 10000)].reset_index()
ok["status"] = ok.donor.map(labels)
common = ok.groupby("donor").size()
common = common[common == 5].index
rows = []
for frame, use in [
    ("eligible_by_population", ok),
    ("same_donors_all_five", ok[ok.donor.isin(common)]),
]:
    for (tissue, lineage), g in use.groupby(cols[:2]):
        a = g[g.status.eq("inflamed")].score
        b = g[g.status.eq("uninflamed")].score
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        rows.append(
            dict(
                cohort=frame,
                tissue=tissue,
                lineage=lineage,
                n_inflamed=len(a),
                n_uninflamed=len(b),
                median_inflamed=a.median(),
                median_uninflamed=b.median(),
                median_difference=a.median() - b.median(),
                p_MWU_two_sided=p,
                profiles=g["size"].sum(),
                panel=program,
                excluded_gene="CXCL11",
                genes_measured=len(panel),
                median_genes_detected=g.detected.median(),
                min_cells=20,
                min_counts=10000,
                source_in_discovery=True,
            )
        )
out = pd.DataFrame(rows)
out["q_BH_all_tests"] = stats.false_discovery_control(out.p_MWU_two_sided)
out.to_csv(here / "ibdverse_program.tsv", sep="\t", index=False)
print(out.to_string(index=False))

# Direct same-donor site contrasts. The two lineage tests form a separate family.
rows = []
full = ok[ok.donor.isin(common)].pivot(index="donor", columns=["lineage", "tissue"], values="score")
assert len(full) == 84 and not full.isna().any().any()
for lin in ["MonoMac", "T"]:
    diff = full[lin, "ileum"] - full[lin, "blood"]
    a = diff[labels.loc[diff.index].eq("inflamed")]
    b = diff[labels.loc[diff.index].eq("uninflamed")]
    rows.append(
        dict(
            contrast="ileum_minus_blood",
            lineage=lin,
            n_inflamed=len(a),
            n_uninflamed=len(b),
            median_inflamed=a.median(),
            median_uninflamed=b.median(),
            median_difference=a.median() - b.median(),
            p_MWU_two_sided=stats.mannwhitneyu(a, b, alternative="two-sided").pvalue,
            panel=program,
            excluded_gene="CXCL11",
            genes_measured=len(panel),
            source_in_discovery=True,
        )
    )
out = pd.DataFrame(rows)
out["q_BH_two_lineages"] = stats.false_discovery_control(out.p_MWU_two_sided)
out.to_csv(here / "ibdverse_contrast.tsv", sep="\t", index=False)
print(out.to_string(index=False))
