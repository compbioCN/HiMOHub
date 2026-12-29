from ingest import *
import openpyxl


def more(r):
    i = r.idx
    f = r.path
    magn = False
    method = "Finite row means over selected columns, original units."
    kind = "Per-feature means"
    if i == 1576:
        a = pd.read_csv(f)
        assert a.iloc[:, 0].astype(str).str.startswith("hsa-").mean() > 0.7
        id = a.iloc[:, 0]
        v = num(a.iloc[:, 1:])
        kind = "Human miRNA means"
        note = "Human colon or ileum only. Mouse Paneth file excluded."
    elif i == 1811:
        d = pd.read_table(f, skiprows=47, encoding_errors="replace", on_bad_lines="skip")
        d = d.loc[d["Protein accession numbers"].str.contains(r"sp\||tr\|", na=False)]
        d = d.loc[
            ~d["Protein accession numbers"].str.contains("ZZ_|CON__|REV__|contam|decoy", case=False)
        ]
        d["count"] = pd.to_numeric(d["Total spectrum count"], errors="coerce")
        a = d.pivot_table(
            index="Protein accession numbers",
            columns="MS/MS sample name",
            values="count",
            aggfunc="sum",
        )
        id = a.index
        v = num(a)
        kind = "Protein spectral counts"
        note = "Protein report, Total spectrum count by protein accession group and MS/MS sample, flagged contaminants and decoys excluded, missing entries omitted."
    elif i == 1830:
        a = pd.read_csv(f)
        a["Ct"] = pd.to_numeric(a.Ct, errors="coerce")
        a = a.loc[a.Ct > 0].pivot_table(
            index="Gene", columns=["Donor_ID", "Condition"], values="Ct", aggfunc="mean"
        )
        id = a.index
        v = num(a)
        kind = "Mean qPCR Ct"
        note = "Pooled submitted qPCR targets including viral targets. Replicates averaged within donor and condition. Only positive Ct values."
    elif i == 1666:
        a = pd.read_table(f)
        id = a.iloc[:, 0]
        v = num(a.filter(regex=r"^[ABC]\d+$"))
        note = "Selected A, B and C sample columns with a numeric suffix."
    elif i == 1509:
        with open(here / "out" / ("r" + str(i) + "_" + r.file_id[:8] + ".tsv")) as h:
            a = pd.DataFrame.from_records(list(csv.reader(h, delimiter="\t", escapechar="\\"))[33:])
            assert a.iloc[0, 0] == "ProbeName"
        id = a.iloc[1:, 0]
        v = num(a.iloc[1:, 7:13])
        kind = "Array probe means"
        note = "First worksheet, formatted signal columns 8 through 13. Normalized expression only."
    else:
        w = openpyxl.load_workbook(f, read_only=True, data_only=True)

        def frame(j=0):
            sheet = w.worksheets[j]
            sheet.reset_dimensions()
            return pd.DataFrame.from_records(sheet.values)

        if i == 657:
            a = frame(3)
            assert a.iloc[15, 0] == "FASTDB ID"
            id = a.iloc[16:, 0]
            v = num(a.iloc[16:, 7:])
            kind = "RNA FPKM means"
            note = "FPKM sheet, FASTDB IDs and sample fields from column 8."
        elif i == 673:
            a = frame()
            assert a.iloc[0, 0] == "gene_id"
            id = a.iloc[1:, 0]
            v = num(a.iloc[1:, 3:])
            kind = "CPM means"
            note = "expression (cpm), sample columns 4 onward. Human Ensembl gene IDs."
        elif i == 1540 and "miRNA_counts" in r.name:
            a = frame()
            assert a.iloc[14, 0] == "Mature miRNA Name"
            id = a.iloc[15:, 0]
            v = num(a.iloc[15:, 14:34])
            kind = "miRNA means"
            note = "Mature miRNA, measurement columns 15 through 34."
        elif i == 1540:
            if "every_alignment" not in r.name:
                raise ValueError("different layout")
            a = frame()
            assert a.iloc[10, 0] == "Ensembl Transcript ID"
            id = a.iloc[11:, 0]
            v = num(a.iloc[11:, 8:28])
            kind = "Transcript count means"
            note = "Raw Transcript Count, sample columns 9 through 28. Summary column excluded."
        elif i == 1549:
            z = []
            for j in range(2):
                a = frame(j)
                pos = a.loc[a[0] == "tRF_ID"].index[0]
                assert a.iloc[pos, 7] == "log2FC"
                z.append(a.iloc[pos + 1 :, [0, 7]])
            a = pd.concat(z)
            id = a.iloc[:, 0]
            v = num(a.iloc[:, 1:])
            kind = "Reported log fold changes"
            note = "First B vs A contrast. Both up_B_vs_A and down_B_vs_A tabs, deposited log2FC."
            magn = True
            method = "Submitted log2 fold changes ranked by absolute value."
        elif i == 1566:
            a = frame()
            assert a.iloc[14, 1] == "Name"
            id = a.iloc[15:, 1]
            v = num(a.iloc[15:, [5, 7, 9, 11, 13, 15, 19, 21, 23, 25, 27, 29, 31, 33]])
            kind = "miRNA array Hy3 intensity"
            note = "Expression Matrix, raw individual Hy3 intensities only, excluding group means."
        elif i == 1602:
            a = frame()
            assert a.iloc[21, 0] == "Mature_ID"
            id = a.iloc[22:, 0]
            v = num(a.iloc[22:, 18:28])
            kind = "miRNA read counts"
            note = "miRNA_exp tab, read count columns 19 through 28."
        elif i == 1756:
            a = frame(1)
            assert a.iloc[0, 0] == "TargetName"
            id = a.iloc[1:, 0]
            v = num(a.iloc[1:, 1:14])
            kind = "Spatial feature means"
            note = "Rawdata target-by-region matrix, columns 2 onward."
        elif i == 1793:
            a = frame()
            assert a.iloc[16, 0] == "Database ID" and "Mean Diff" in str(a.iloc[16, 13])
            id = a.iloc[17:, 0]
            v = num(a.iloc[17:, [13]])
            kind = "Antigen probe mean differences"
            note = "Matrix Mixed MS vs. CON, Mean Diff. column. Database ID labels."
            method = "Reported mean difference, ranked by absolute magnitude."
            magn = True
        elif i == 1806:
            ids = []
            vals = []
            for j, inu in enumerate(["Tears", "Saliva"], 1):
                a = frame(j)
                columns = [
                    k for k, q in enumerate(a.iloc[2]) if re.fullmatch(r"Intensity \d+", str(q))
                ]
                names = a.iloc[3:, 0].fillna("").astype(str)
                good = ~names.str.contains("CON__|REV__") & (names != "")
                ids.extend((inu + " " + names[good]).values)
                vals.append(a.iloc[3:, columns].loc[good].rename(columns=dict(enumerate(columns))))
            id = ids
            v = num(pd.concat([q.set_axis(range(q.shape[1]), axis=1) for q in vals]))
            v[v <= 0] = np.nan
            kind = "Protein group intensities"
            note = "Tears and saliva, labeled separately. Positive numbered total intensity fields. Excluded CON__ and REV__ prefixes."
        else:
            raise ValueError("not selected")
        w.close()
    return accept(r, id, v, kind, method, note, magn)


def work(r):
    if r.idx in [1666, 1756, 1811]:
        more(r)
    else:
        job(r, more)


if __name__ == "__main__":
    d = files().query(
        "category=='result' and not excluded and idx in [657,673,1509,1540,1549,1566,1576,1602,1666,1756,1793,1806,1811,1830]"
    )
    d = d[(d.idx != 1830) | (d.name == "qpcr_master.csv")]
    with ThreadPoolExecutor(3) as p:
        list(p.map(work, d.sort_values("expected_bytes").itertuples()))
