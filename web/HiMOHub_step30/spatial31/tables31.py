from matprep import *
import multiprocessing as mp, traceback

specs = {
    1714: [
        ("Analyzed", "Processed target expression", "Deposited analysis values"),
        ("Collapsed", "Collapsed target expression", "Collapsed counts"),
    ],
    1715: [("Normalized_Data", "Normalized target expression", "Normalized data")],
    1721: [
        ("raw_counts", "Sample-level gene counts", "Raw counts"),
        ("normalized_counts", "Normalized sample expression", "Normalized counts"),
        ("rlog", "Regularized sample expression", "Regularized log counts"),
    ],
    1725: [("TargetCountMatrix", "Segment expression", "Q3 normalized")],
    1726: [("matrix_Log2", "Segment expression", "Log2 Q3 normalized")],
    1729: [("GeoMx_analysis", "Segment expression", "Logged Q3 values")],
    1731: [("Count_matrix", "Segment expression", "Q3 normalized")],
    1734: [("Sheet 1", "ROI expression", "Normalized counts")],
    1735: [("merged_counts", "Sample-level RNA counts", "Deposited gene counts")],
    1753: [("raw_count", "Glomerular region expression", "Raw counts")],
    1756: [("Rawdata", "Myocardial region expression", "Deposited target values")],
    1759: [
        ("TPMs", "Sample-level gene abundance", "TPM"),
        ("gene_counts", "Sample-level gene counts", "Kallisto estimated counts"),
    ],
    1761: [("NormalizedCountMatrix", "Airway region expression", "Normalized counts")],
}


def extract(i, j, rule):
    keyword, title, scale = rule
    if i in [1725, 1734, 1756, 1761]:
        x = next(x for x in files(i) if x.name.endswith("xlsx"))
        tab = pd.read_excel(x.path, sheet_name=keyword, index_col=0, keep_default_na=False)
    else:
        x = next(x for x in files(i) if keyword in x.name)
        sep = "," if ".csv." in x.name else "\t"
        tab = pd.read_csv(
            x.path,
            sep=sep,
            index_col=0,
            skiprows=6 if i == 1726 else None,
            keep_default_na=False,
            low_memory=False,
        )
    if i == 1735:
        keep = [x for x in tab if re.fullmatch(r"(CON|EM)\d+", x)]
        assert len(keep) == 18
        tab = tab[keep]
    ids = tab.index.astype(str)
    mask = ids.str.strip() != ""
    t = (
        tab.loc[mask]
        .apply(pd.to_numeric, errors="coerce")
        .dropna(how="all")
        .dropna(how="all", axis=1)
    )
    if t.shape[0] == 0 or t.shape[1] == 0:
        raise ValueError("empty")
    genes = t.index.astype(str).tolist()
    X = t.values.astype("d")
    print(
        "coverage",
        i,
        X.shape,
        np.isfinite(X).mean(),
        "duplicate_features",
        len(genes) - len(set(genes)),
        flush=True,
    )
    assert np.isfinite(X).mean() > 0.7
    sample = i in (1721, 1735, 1759)
    labs = None
    if i in (1726, 1729, 1731):
        annotation = {
            x.name.split("_", 1)[-1].split(".dcc.")[0]: x.name.split("_")[0]
            for x in files(i)
            if ".dcc." in x.name
        }
        ml = [annotation.get(v.removesuffix(".dcc")) for v in t.columns]
        if all(ml) and len(ml) == len(set(ml)):
            labs = ml
    note = (
        "RNA profiles are study samples with no verified spatial coordinates."
        if sample
        else "Columns are deposited assay regions. No physical coordinates or donor links were inferred."
    )
    note += " Column counts and feature names follow the deposited table."
    if i == 1735:
        note += " Retained the 18 individual assay columns. Group averages and annotation fields were excluded."
    if i == 1759:
        note += " There are 61 table columns and 60 GEO sample entries. No one-to-one match was assumed."
    if i == 1756:
        note += " Values are fractional in the Rawdata worksheet."
    save(
        i,
        "sp31tbl" + str(j + 1),
        X,
        genes,
        title,
        scale,
        units="sample columns" if sample else "assay regions",
        origin=x.name,
        labs=labs,
        notes=note,
    )


def work(i):
    for j, rule in enumerate(specs[i]):
        try:
            extract(i, j, rule)
        except Exception:
            print("FAILED", i, j, flush=True)
            traceback.print_exc()


if __name__ == "__main__":
    with mp.get_context("fork").Pool(6) as pool:
        pool.map(work, list(specs), chunksize=1)
