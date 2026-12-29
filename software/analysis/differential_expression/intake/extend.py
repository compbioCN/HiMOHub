from ingest import *
import tarfile, zipfile, openpyxl, h5py


def profile(r):
    i = r.idx
    f = r.path
    kind = "Per-feature means"
    method = "Mean of finite values in submitted units"
    magn = False
    if i == 530:
        a = pd.read_table(f, comment="#")
        ident = a.Geneid
        v = num(a.iloc[:, 6:])
        note = "featureCounts, fields after Length."
    elif i == 634:
        a = pd.read_csv(f)
        ident = a.gene_id
        v = num(a.iloc[:, 2:])
        note = "Salmon gene counts, columns 3 onward."
    elif i == 575:
        a = pd.read_table(f)
        ident = a.ENSEMBL
        v = a["logFC.NeutrovsEosino"]
        kind = "Reported log fold changes"
        method = "Deposited log fold change ranked by absolute value."
        magn = True
        note = "NeutrovsEosino reported contrast only."
    elif i == 501:
        a = pd.read_table(f, skiprows=1, header=None, dtype={0: str})
        ident = a.iloc[:, 0]
        v = num(a.iloc[:, 1:])
        note = "Original two-column gene count table, skipped single-field header."
    elif i == 755:
        a = pd.read_table(f, encoding_errors="replace", decimal=",")
        ident = a["Target Name"]
        v = num(a.iloc[:, 6:7])
        kind = "Relative qPCR abundance"
        note = "First block, seventh column. Source 2^(-delta delta Ct) versus control."
    elif i == 1520:
        a = pd.read_table(f, decimal=",")
        ident = a.miRNA
        v = num(a.iloc[:, 1:])
        note = "Read counts. Deposited values use decimal commas."
    elif i == 1607:
        a = pd.read_table(f)
        ident = a.miR_name
        v = num(a.filter(regex="_count$"))
        note = "miR_name and sample count columns."
    elif i == 1655:
        a = pd.read_table(f, skiprows=2, header=None, usecols=range(13))
        a = a.loc[a[0].str.startswith("ENSG", na=False)]
        ident = a[0]
        v = num(a.iloc[:, 1:])
        kind = "Exon count means"
        note = "First 12 sample columns, excluded two descriptive lines. Repeated matrices are not pooled."
    elif i == 1666:
        a = pd.read_table(f)
        ident = a.iloc[:, 0]
        v = num(a.iloc[:, 1:])
        note = "Original counts. Exclude annotations."
    elif i == 1699:
        with h5py.File(f) as h:
            data = h["geneExp/bin1"]
            g = data["gene"][:]
            ct = data["expression"][:]["count"].astype("int64")
            ident = np.char.decode(g["gene"])
            assert np.all(np.diff(g["offset"]) == g["count"][:-1]) and g["offset"][-1] + g["count"][
                -1
            ] == len(ct)
            v = np.add.reduceat(ct, g["offset"])
        method = "Sum of deposited counts across spatial coordinates."
        note = "GEF geneExp/bin1 offsets verified with expression row counts."
        kind = "Spatial RNA target totals"
    elif i == 1735:
        a = pd.read_csv(f)
        keep = a.filter(regex=r"^(?:CON|EM)\d+$")
        ident = a["gene_id"]
        v = num(keep)
        note = "Count matrix. Selected CON and EM sample columns with numeric suffix only."
        kind = "RNA matrix means"
    elif i == 1738:
        a = pd.read_csv(f)
        a = a[a["cell_ID"] > 0].iloc[:, 2:]
        a = a.loc[
            :,
            ~a.columns.str.contains("negprb|control|falsecode|negative|systemcontrol", case=False),
        ]
        ident = a.columns
        v = num(a).T
        note = "Spatial count matrix across deposited segments with positive cell_ID, no segment labels assigned."
        kind = "Spatial target means"
    elif i == 1772:
        with tarfile.open(f) as tar:
            s = tar.extractfile("Olink_396.10_data.xlsx").read()
        w = openpyxl.load_workbook(io.BytesIO(s), read_only=True, data_only=True)
        ws = w["quant"]
        a = pd.DataFrame.from_records(ws.values)
        w.close()
        ident = a.iloc[1:, 0]
        v = num(a.iloc[1:, 1:])
        note = "Olink_396.10_data.xlsx, quant, all measurement columns. Protein panel within a spatial study."
        kind = "Olink protein means"
    elif i == 1775:
        a = pd.read_table(f, header=None, usecols=[3])[3].value_counts()
        ident = a.index
        v = a.values
        note = "Deposited coordinate table, occurrence count of fourth column by target."
        method = "Target event totals per image file."
        kind = "Image target events"
    elif i == 1800:
        a = pd.read_csv(f, skiprows=2)
        ident = a.Accession
        v = num(a.iloc[:, 9:])
        note = "Normalized abundance matrix, columns 10 onward. Pooled technical measurements over conditions."
        kind = "Protein abundance means"
    elif i == 689:
        a = pd.read_table(f, usecols=["v_call", "duplicate_count"])
        a = a[a.v_call.notna()]
        g = a.groupby("v_call").duplicate_count.sum()
        ident = g.index
        v = g.values
        kind = "Receptor V-call support"
        method = "Sum of duplicate_count per deposited V call, excluding missing calls. No clone assignments."
        note = "Receptor repertoire table under the bulk registry. No sequence content or cell-level calls published."
    elif i in (1836, 1563):
        w = openpyxl.load_workbook(f, read_only=True, data_only=True)
        ws = w.worksheets[0]
        ws.reset_dimensions()
        a = pd.DataFrame.from_records(ws.values)
        w.close()
        if i == 1836:
            ident = a.iloc[1:, 1]
            v = num(a.iloc[1:, 3:])
            note = (
                "Bulk RNA FPKM columns 4 onward within a repertoire study. No clonal assignments."
            )
            kind = "RNA FPKM means"
        else:
            ident = a.iloc[12:, 0]
            v = num(a.iloc[12:, 13:19])
            note = "tRF CPM values, columns 14 through 19, row 12 header."
            kind = "CPM means"
    else:
        raise ValueError("no recipe")
    return accept(r, ident, v, kind, method, note, magn)


def work(r):
    if r.idx == 1735:
        try:
            profile(r)
        except Exception as x:
            print("ERROR", r.idx, x)
    else:
        job(r, profile)


if __name__ == "__main__":
    d = (
        files()
        .query(
            "category=='result' and not excluded and idx in [501,530,575,634,689,755,1520,1563,1607,1655,1666,1699,1735,1738,1772,1775,1800,1836]"
        )
        .copy()
    )
    d = d[
        ~(
            ((d.idx == 1738) & ~d.name.str.contains("exprMat"))
            | ((d.idx == 1666) & ~d.name.str.contains("mRNA"))
        )
    ]
    d["prio"] = d.idx.isin([501, 689]).astype(int)
    with ThreadPoolExecutor(3) as p:
        list(p.map(work, d.sort_values(["prio", "expected_bytes"]).itertuples()))
