from assemble import *
import re

f = read(src.parent / "HiMOHub_phase1/tables/manifest.tsv").set_index("file_id")
u = read(rel / "units.tsv")
scr = pd.concat(
    [read(src.parent / f"HiMOHub_step9_design/screen_{k}.tsv") for k in ["lineage", "cluster"]]
)
projects = set(scr.loc[scr.min_arm.astype(int) >= 5].project)
u = u[u.project.isin(projects)].copy()
ix = arr("archive_row")
names = {k: np.array(v) for k, v in json.loads((frozen / "categories.json").read_text()).items()}
codes = {k: arr(k) for k in fields + ["row", "total"]}


def get(o, k, rows):
    obj = o[k]
    if isinstance(obj, h5py.Group):
        if "categories" in obj:
            a = obj["categories"][:].astype(str)
            b = obj["codes"][:][rows]
            return np.where(b >= 0, a[b], "")
        a = obj["values"][:][rows].astype(str)
        a[obj["mask"][:][rows]] = ""
        return a
    return obj[:][rows].astype(str)


def meta(task):
    key, pieces = task
    pid = pieces.project.iloc[0]
    pos = np.concatenate(
        [np.arange(*ix.searchsorted([int(x.start), int(x.stop)])) for x in pieces.itertuples()]
    )
    chosen = np.ones(len(pos), bool)
    for k, v in [
        ("donor", [""]),
        ("tissue", [""]),
        ("treatment", ["Post"]),
        ("scale", ["lognorm"]),
    ]:
        chosen &= ~np.isin(names[k], v)[codes[k][pos]]
    chosen &= np.isin(names["reference_class"], ["case", "control"])[codes["reference_class"][pos]]
    pos = pos[chosen]
    if not len(pos):
        return None
    rows = codes["row"][pos]
    a = pd.DataFrame({k: codes[k][pos] for k in fields[:13]})
    rev = []
    cols = []
    loc = f.loc[key].path
    if loc.endswith("h5ad"):
        with h5py.File(loc, "r") as h:
            o = h["obs"]
            for k, opts in [
                (
                    "sample",
                    [
                        "sample.sampleKitGuid",
                        "sample_uuid",
                        "sample_id",
                        "Sample ID",
                        "scRNASeq_sample_ID",
                        "sample",
                        "Sample",
                        "biosample_id",
                        "orig.ident",
                    ],
                ),
                ("visit", ["sample.visitName", "visit"]),
                ("sex", ["sex"]),
                (
                    "age",
                    [
                        "sample.subjectAgeAtDraw",
                        "age_or_mean_of_age_range",
                        "Age",
                        "age",
                        "author_age_binned_10",
                        "author_age",
                        "development_stage",
                    ],
                ),
                (
                    "batch",
                    [
                        "Processing_Cohort",
                        "batch_id",
                        "batch",
                        "batch_condition",
                        "study",
                        "Study",
                        "Source",
                        "library_preparation_batch",
                        "author_batch_notes",
                    ],
                ),
                ("day", ["sample.daysSinceFirstVisit"]),
            ]:
                kk = next((v for v in opts if v in o), None)
                if not kk:
                    continue
                c, v = pd.factorize(get(o, kk, rows))
                a[k] = c
                cols.append(k)
                rev.append(v)
    gr = a.groupby(a.columns.tolist(), sort=False, dropna=False)
    i = gr.ngroup().to_numpy()
    b = a.loc[~a.duplicated()].reset_index(drop=True)
    for k in fields[:13]:
        b[k] = names[k][b[k].values]
    for k, v in zip(cols, rev):
        b[k] = v[b[k].values]
    b["n"] = np.bincount(i)
    b["total"] = np.bincount(i, weights=codes["total"][pos])
    b["file_id"] = key
    if "sample" in b:
        b["sample"] = b["sample"].map(
            lambda s: hashlib.sha256((key + s).encode()).hexdigest()[:16] if s else ""
        )
    np.savez(d / "meta" / (key + ".npz"), pos=pos, idx=i)
    b["within"] = np.arange(len(b))
    return b


if __name__ == "__main__":
    (d / "meta").mkdir(exist_ok=True)
    with get_context("fork").Pool(7) as pool:
        xx = [v for v in pool.imap(meta, u.groupby("file_id", sort=True)) if v is not None]
    sm = pd.concat(xx, ignore_index=True).fillna("")
    sm.to_csv("sources.tsv", sep="\t", index=False)
    for key, x in sm.groupby("project"):
        print(
            key[:17],
            x.donor.nunique(),
            x["sample"].nunique(),
            x["batch"].nunique(),
            x.age.unique()[:2],
            x.visit.value_counts().head().to_dict(),
        )
