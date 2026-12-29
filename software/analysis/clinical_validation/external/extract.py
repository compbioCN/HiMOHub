"""Recover CD labels and site-level counts from series matrices and named reference atlas rows."""

from pathlib import Path
import gzip, csv
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy import sparse

D = Path(__file__).resolve().parent
R = D.parents[1]
A = R / "reference_atlas"
O = D / "data"
manifest = pd.read_table(R / "source_registry/tables/manifest.tsv", usecols=["name", "path"])
records = []
for path in manifest[manifest.name.str.contains("GSE(?:266616|282122).*series_matrix")].path:
    d = {}
    with gzip.open(path, "rt", errors="ignore") as h:
        for line in h:
            if not line.startswith("!Sample_"):
                continue
            a = next(csv.reader([line], delimiter="\t"))
            k = a[0][8:]
            if k == "characteristics_ch1":
                k = a[1].split(": ", 1)[0]
                a = [a[0]] + [s.split(": ", 1)[-1] for s in a[1:]]
            if k in [
                "title",
                "geo_accession",
                "patient",
                "site",
                "disease",
                "condition",
                "tissue",
                "age",
                "Sex",
                "treatment",
                "treatment (biological)",
                "sample region",
                "inflammation",
            ]:
                d[k] = a[1:]
    records.append(pd.DataFrame(d))
md = pd.concat(records).fillna("")
byid = md.set_index("geo_accession", drop=False)
bytitle = md[md.disease != ""].set_index(md[md.disease != ""].title.str.removesuffix("-reup"))
u = pd.read_table(R / "multiomics/perstudy/units.tsv")
r = pd.read_table(A / "rescue/units.tsv").set_index("unit_id")
genes = pd.Index(pd.read_table(A / "core/genes.tsv").gene)
wanted = [
    "CXCL9",
    "CXCL10",
    "S100A12",
    "CXCL8",
    "JAK2",
    "KSR1",
    "C1QA",
    "S100A8",
    "S100A9",
    "VCAN",
    "FCN1",
]
metadata = {}
for i in [51, 68]:
    indices = np.load(R / "paired_tissues/study/index" / str(i) / "index.npz")
    info = (
        __import__("json").loads(
            (R / "multiomics/perstudy/data" / str(i) / "info.json").read_text()
        )
        if (R / "multiomics/perstudy/data" / str(i) / "info.json").exists()
        else None
    )
    metadata[i] = indices["unit"], indices["lineage"]
from perstudy import service as svc

main = np.load(A / "release/analysis_rows.npy", mmap_mode="r")
jobs = []
alls = []
rowsets = {}
for i in (51, 68):
    names = [q["label"] for q in svc.info(i)["fields"]["lineage"]]
    print(names, flush=True)
    for unit, offset, n in svc._UNITS[i]:
        t = u.loc[unit]
        d = r.loc[Path(t.matrix).parent.name]
        assert t.scale == "counts"
        q = byid.loc[d.source_name.split("_")[0]] if i == 51 else bytitle.loc[Path(d.member).name]
        if i == 51:
            if q.condition != "CD":
                continue
            site = q.tissue
        else:
            if q.disease != "CD" or q.treatment != "Pre":
                continue
            site = q.site.lower()
        if site not in ["terminal_ileum", "ascending_colon", "descending_colon", "sigmoid"]:
            continue
        donor = np.unique(metadata[i][0][offset : offset + n])
        assert len(donor) == 1
        if donor[0] < 0:
            continue
        detail = dict(
            project=t.project[4:],
            block=t.block,
            patient=q.patient,
            code=donor[0],
            age=q.age,
            female=int(q.Sex == "F") if q.Sex else None,
            site=site,
            region="Ileum" if site == "terminal_ileum" else "Colon",
            gsm=q.geo_accession,
            unit=t.unit,
            activity=q.inflammation or q["sample region"],
            treatment=q.treatment or q["treatment (biological)"],
        )
        alls.append(detail)
        jobs.append((t, metadata[i][1][offset : offset + n], names, detail))
df = pd.DataFrame(alls)
print(df.groupby("project").agg(dict(gsm="nunique", patient="nunique", code="nunique")), flush=True)
print(df.groupby(["project", "region"]).patient.nunique(), flush=True)
print(df.groupby("project").age.unique().to_dict(), flush=True)
assert (
    df.gsm.is_unique
    and df.groupby(["project", "patient"]).code.nunique().max()
    == df.groupby(["project", "code"]).patient.nunique().max()
    == 1
)
df.to_pickle(O / "design.pkl")


def fetch(task):
    t, labels, names, detail = task
    p = A / "core/units" / t.unit
    rows = np.load(p / "final.npy")[main[t.a : t.b] - t.start]
    assert len(rows) == len(labels)
    cols = np.load(p / "genes.npy")
    h = sparse.load_npz(A / t.matrix).tocsr()[rows]
    assert h.shape[1] == len(cols)
    v = genes.get_indexer(wanted)
    assert min(v) >= 0 and set(v) <= set(cols)
    ix = np.isin(cols, v)
    assert np.all(h.data >= 0)
    g = h[:, ix].toarray() @ np.equal.outer(cols[ix], v).astype(float)
    dep = h[:, cols >= 0].sum(1).A1.astype(float)
    result = []
    for name, key in [
        ("Total", None),
        ("MonoMac", "Monocytes / macrophages"),
        ("Epithelial", "Epithelial cells"),
    ]:
        z = np.full(len(rows), True) if key is None else labels == names.index(key)
        rec = dict(
            **detail, lineage=name, dn=z.sum(), depth=dep[z].sum(), **dict(zip(wanted, g[z].sum(0)))
        )
        result.append(rec)
    return result


if __name__ == "__main__":
    with Pool(5) as pool:
        result = pool.map(fetch, jobs)
    pd.DataFrame(sum(result, [])).to_pickle(O / "raw.pkl")
