from core import *
import gzip, csv, re

m = pd.read_pickle(Q / "meta.pkl")
x = pd.read_table(S / "file_index.tsv")
anno = pd.read_table(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
ref = (
    pd.read_table(R / "reference_atlas/core/ensembl.tsv")
    .drop_duplicates("id", keep=False)
    .set_index("id")
    .gene
)
cases = {}
covers = []
for k in ["117239", "201827", "130588", "140684", "268958", "69967", "193128"]:
    try:
        project = "GEO/GSE" + k
        t = m[m.project == project].copy().set_index("sample_id")
        source = x[x.projects == project].original_path.tolist()
        if k == "130588":
            fn = Q / "GSE130588.gz"
            chars = {}
            with gzip.open(fn, "rt") as f:
                for row in csv.reader(f, delimiter="\t"):
                    if not row:
                        continue
                    if row[0] == "!Sample_geo_accession":
                        ids = row[1:]
                    if row[0] == "!Sample_title":
                        titles = row[1:]
                    if row[0] == "!Sample_characteristics_ch1":
                        chars[row[1].split(": ")[0]] = [i.split(": ")[1] for i in row[1:]]
                    if row[0] == "!series_matrix_table_begin":
                        break
            t = pd.DataFrame(chars, index=ids)
            t["title"] = titles
            t["donor_id"] = t["subject id"]
            t["treatment_raw"] = t.treatment
            t["tissue_raw"] = t.tissue
            t["time_raw"] = t.time
            t["platform"] = "GPL570"
            t = t[t.treatment_raw != "NA"].copy()
            print(pd.crosstab(t.title.str.split(",").str[-1], t.tissue))
        else:
            fn = source[0]
        if k == "193128":
            t["time_raw"] = t.title.str.extract("week (.*)$")[0]
        if k == "41663":
            t["donor_id"] = t.title.str.extract(r"PsOEt-(\d+)")[0]
        if k == "53552":
            t["donor_id"] = t.title.str.split("_").str[0]
        if k == "150797":
            t["donor_id"] = t.title.str.extract("Sample (\\d+)-")[0]
            t["time_raw"] = t.title.str.extract("Sample \\d+-(\\d+)_")[0]
        t["week"] = t.time_raw.str.extract("([0-9]+)")[0].fillna(0).astype(int)
        if k == "69967":
            t = t[~t.time_raw.isin(["Day 1", "Day 3"])]
        t["ref"] = t.title.str.contains("non[-_ ]?lesional|[ \\.,_-]NL|NL$", case=False)
        if k in ["117239", "201827", "130588"]:
            t["ref"] = t.tissue_raw.isin(["Non-lesional", "NL"])
        if k == "199046":
            t = t[t.title.str.contains("_AD_")]
            t.week = t.week - 1
        if k == "150797":
            t.week = t.week.map({1: 0, 2: 0, 3: 1, 4: 2, 5: 3})
        if k == "117239":
            t["clinical"] = t.characteristics_json.str.extract(r'pasi: ([^"]+)')[0].apply(
                pd.to_numeric, errors="coerce"
            )
        if k == "130588":
            t["clinical"] = pd.to_numeric(t.easi, errors="coerce")
        if k == "199046":
            t["clinical"] = t.characteristics_json.str.extract(r'easi_score: ([^"]+)')[0].apply(
                pd.to_numeric, errors="coerce"
            )
        if k in ["201827", "268958"]:
            t = t[t.time_raw.ne("Control")].copy()
        assert t.donor_id.notna().all() and t.donor_id.ne("").all()
        if k in ["268958", "199046"]:
            y = pd.read_csv(source[1], sep=r"\s+" if k == "268958" else ",", index_col=0)
            if k == "268958":
                y = y.groupby(ref.reindex(y.index)).sum()
                names = t.title.str.split(",").str[0]
            else:
                names = t.title
            print("Raw", k, y.shape, names.isin(y.columns).sum(), len(t))
            y = np.log2(1 + y.div(y.sum()) * 1e6).T
            y = y.loc[names].set_axis(t.index)
        else:
            with gzip.open(fn, "rt") as f:
                for s in f:
                    if s.startswith("!series_matrix_table_begin"):
                        break
                y = pd.read_table(f, comment="!", index_col=0, low_memory=False)
            y.index = y.index.astype(str)
            mp = (
                anno[
                    anno.platform.eq(t.platform.iloc[0])
                    & anno.symbol.isin(sum(panels.values(), []))
                ]
                .set_index("feature")
                .symbol
            )
            y = y.loc[y.index.isin(mp.index)]
            y = y.groupby(mp.reindex(y.index)).median().T
            y = y.loc[t.index]
        print(
            "Data",
            k,
            t.shape,
            y.shape,
            t.ref.sum(),
            t.groupby("week").size().to_dict(),
            t.duplicated(["donor_id", "ref", "week"]).sum(),
            np.nanquantile(y, [0.002, 0.998]),
        )
        assert not t.duplicated(["donor_id", "ref", "week"]).any()
        b = t[(t.week == 0)].index
        vals = scores(y, b)
        cases[k] = t.join(vals)
        covers.extend(
            dict(
                study="GSE" + k,
                program=h,
                genes=", ".join(i for i in gg if i in y and y.loc[b, i].std() > 0),
            )
            for h, gg in panels.items()
        )
        pd.to_pickle(cases, Q / "skin.pkl")
    except Exception as e:
        print("hold", k, str(e)[:130], type(e))
        import traceback

        traceback.print_exc(limit=1)
save(covers, "gene_sets")
