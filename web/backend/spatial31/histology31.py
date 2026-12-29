"""Histology registry entries with associated localized molecular data."""

from matprep import *
import scipy.sparse as sp

H = Path(__file__).resolve().parent
assert R[1774]["project"] == "GEO/GSE249729"
assert R[1775]["project"] == "专题资源/Zenodo 10117707"
cols = {}
for k in ["GSM7962127", "GSM7962128", "GSM7962129"]:
    p = H / "sections" / k
    info = json.loads((p / "meta.json").read_text())
    assert info["project"] == R[1774]["project"]
    x = sp.csc_matrix(
        tuple(np.load(p / (n + ".npy")) for n in ["data", "ind", "ptr"]),
        shape=(info["n"], info["genes"]),
    )
    cols[k] = pd.Series(x.sum(axis=0).A1, index=np.load(p / "genes.npy"))
d = pd.DataFrame(cols)
save(
    1774,
    "sp31hist",
    d.values,
    d.index,
    "Skin expression by Visium section",
    "Sum of spot counts after spatial QC",
    "tissue sections",
    "GSE249729 Visium section matrices",
    labs=d.columns.tolist(),
    notes="Same three sections as the spatial RNA resource. Totals span 3,766, 4,437 and 1,808 retained positions and use the spatial feature index. No independent replication.",
)
raw = []
for t in sorted(files(1775), key=lambda t: t.name):
    a = pd.read_table(t.path, header=None, keep_default_na=False)
    assert a.shape[1] == 5 and (a[4] == "").all() and a[3].str.len().min() > 0
    print(t.name, a.shape)
    raw.append(a[3].value_counts(sort=False))
d = pd.concat(raw, axis=1).sort_index()
assert d.notna().sum(axis=0).min() >= 97
print(d.shape, d.sum().sum(), d.notna().sum().sum(), d.dropna().shape)
save(
    1775,
    "sp31hist",
    d.values,
    d.index,
    "Gene detections by tissue region",
    "Gene-labelled event counts",
    "assay regions",
    "Zenodo 10117707, four results files",
    notes="Columns follow the four published files in alphabetical order. Each row in a file contributes one detection for its named gene in field four. Genes absent from a file remain missing. Region size and depth vary. Four regions from three participants are not four independent individuals.",
)
