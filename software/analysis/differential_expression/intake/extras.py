from ingest import *
import zipfile


def extra(r):
    f = r.path
    i = r.idx
    kind = "Per-feature means"
    note = "Submitted measurement columns"
    mode = "Mean of finite observations on source scale"
    if i in [3134, 3137, 3139]:
        t = (
            Path(f)
            .read_text(errors="replace")
            .split("MS_METABOLITE_DATA_START", 1)[-1]
            .split("MS_METABOLITE_DATA_END")[0]
            .strip("\r\n")
        )
        h = pd.read_table(io.StringIO(t), skiprows=[1])
        ident = h.iloc[:, 0]
        v = num(h.iloc[:, 1:])
        kind = "Metabolite signal means"
        note = "mwTab MS metabolite data block. Factors excluded."
    elif i == 1796:
        with zipfile.ZipFile(f) as z:
            h = pd.read_csv(z.open("SOMASCAN_RAW_RFU_5k.csv"), index_col=0)
        ident = h.columns
        v = num(h).T
        kind = "SomaScan RFU means"
        note = "All matrix columns except the sample identifier. One feature per aptamer."
    elif i == 1807:
        with zipfile.ZipFile(f) as z:
            df = pd.read_table(
                z.open("txt/proteinGroups.txt"),
                usecols=lambda s: s
                in [
                    "Majority protein IDs",
                    "Reverse",
                    "Potential contaminant",
                    "Only identified by site",
                ]
                or s.startswith("LFQ intensity "),
            )
        for col in ["Reverse", "Potential contaminant", "Only identified by site"]:
            if col in df:
                df = df.loc[df[col] != "+"]
        ident = df["Majority protein IDs"]
        v = num(df.filter(regex="^LFQ intensity "))
        v[v <= 0] = np.nan
        kind = "MaxQuant LFQ intensities"
        note = "Protein groups. Reverse, contaminant and site-only flags removed. Positive LFQ measurements only."
    elif i == 1813:
        with zipfile.ZipFile(f) as z:
            items = []
            for j, w in enumerate(
                [w for w in z.namelist() if w.endswith("/protein.tsv") and "__MACOSX" not in w]
            ):
                h = pd.read_table(z.open(w), usecols=["Protein ID", "Total Spectral Count"])
                items.append(h.groupby("Protein ID")["Total Spectral Count"].sum().rename(j))
            d = pd.concat(items, axis=1)
        ident = d.index
        v = num(d)
        kind = "Protein spectral counts"
        note = "Mean reported total spectral count per accession over archive protein.tsv reports. Missing reports excluded."
    elif i == 1799:
        with gzip.open(f, "rt", errors="replace") as h:
            z = [s.split("\t") for s in h if s.startswith("PRT\t")]
        ident = [s[1] for s in z]
        v = pd.to_numeric(pd.Series([s[10] for s in z]), errors="coerce").values
        kind = "Protein spectrum matches"
        note = "mzTab PRT, num_psms_ms_run[1]. Identification support only."
    elif i == 386:
        with open(f, "rt") as h:
            fields = h.readline().strip().split(",")
            offset = int(fields[0] == "")
            ident = fields[offset:]
            v = np.loadtxt((s.split(",", 1)[1] if offset else s for s in h), delimiter=",").T
        note = "Transposed Ensembl matrix, features in columns"
    elif i in (1046, 1688, 1696, 1782, 1783, 1786, 1790):
        if i == 1046:
            raise ValueError("methylation mislabeled")
        with gzip.open(f, "rt", errors="replace") as h:
            mat = pd.read_csv(h, comment="!", sep="\t", index_col=0, low_memory=False)
        ident = mat.index
        v = num(mat)
        note = "GEO series matrix. ID_REF and all GSM columns."
    elif i in (1738, 1755) and "tx_file" in r.name:
        s = pd.Series(dtype="float")
        for g in pd.read_csv(f, chunksize=100000, usecols=["target"]):
            s = s.add(g.target.value_counts(), fill_value=0)
        s = s[~s.index.str.contains("negprb|control|falsecode|negative|systemcontrol", case=False)]
        ident = s.index
        v = s.values
        kind = "Spatial RNA target totals"
        note = "Pooled transcript events by target in a submitted spatial coordinate table. No per-cell annotations."
    elif i in (1720, 1768):
        with gzip.open(f, "rt", errors="replace") as h:
            names = []
            m = []
            n = []
            low = []
            hi = []
            sd = []
            cols = next(h).strip().split("\t" if r.ext == "txt" or r.ext == "tsv" else ",")
            if not re.match(r'^"?[AGCT]{13,}', cols[0]):
                raise ValueError("orientation not spot matrix")
            width = len(cols)
            for s in h:
                ident, s = s.rstrip().split("\t", 1)
                z = np.fromstring(s, sep="\t")
                if len(z) != width or not np.isfinite(z).all():
                    raise ValueError("invalid width")
                m.append(z.mean())
                low.append(z.min())
                hi.append(z.max())
                sd.append(z.std())
                names.append(ident.strip('"'))
                n.append(width)
            if not names:
                raise ValueError("empty spatial matrix")
            key = f"{i}_{r.file_id[:16]}"
            top = ", ".join(
                names[j] + " (" + format(m[j], ".4g") + ")" for j in np.argsort(-np.asarray(m))[:3]
            )
            np.savez_compressed(
                here / "detail" / (key + ".npz"),
                feature=names,
                n=n,
                mean=m,
                sd_population=sd,
                minimum=low,
                maximum=hi,
            )
            obj = dict(
                idx=int(i),
                project=r.project,
                assay=r.assay,
                source=r.name,
                kind="Spatial feature means",
                features=len(names),
                columns=width,
                top=top,
                method="Gene means over spatial barcodes on deposited scale including zeros.",
                selection="Rows are features. Columns are spatial barcodes.",
                observed=sum(n),
                file_id=r.file_id,
                key=key,
            )
            savejs(here / "record" / (key + ".json"), obj)
            return obj
    elif i == 1668:
        mat = pd.read_table(f, encoding_errors="replace", comment="#", skiprows=4, header=None)
        ident = mat.iloc[:, 0]
        v = num(mat.iloc[:, [6]])
        kind = "Target delta Ct"
        note = "Deposited target delta Ct at column 7."
    elif i == 1544 and "circRNA" in r.name:
        mat = pd.read_table(f, sep=";")
        ident = mat.iloc[:, 0]
        v = num(mat.iloc[:, 6:])
        note = "circRNA coordinates and independent measurement columns"
    elif i == 455 or i == 768:
        if i == 455:
            plain.add(i)
        else:
            start[i] = 2
        return textprofile(r)
    elif i in (1618, 1620):
        mat = pd.read_table(f)
        ident = mat.iloc[:, 0]
        keep = mat.filter(regex="^(?:HC|SA|SWA)[0-9]+$" if i == 1618 else "_CPM$")
        if not len(keep.columns):
            raise ValueError("no matched columns")
        v = num(keep)
        note = (
            "Selected HC, SA and SWA sample columns." if i == 1618 else "Selected CPM columns only."
        )
    else:
        raise ValueError("not selected")
    return accept(r, ident, v, kind, mode, note)


if __name__ == "__main__":
    d = files().query(
        "category=='result' and not excluded and idx in [386,455,768,1544,1618,1620,1668,1688,1696,1720,1738,1755,1782,1783,1786,1790,1796,1799,1807,1813,3134,3137,3139]"
    )
    d = d[~((d.idx == 1768) & (d.ext != "txt"))]

    def work(r):
        if r.idx in [1618, 1620]:
            try:
                extra(r)
            except Exception as e:
                print("REPLACEMENT_FAILED", r.idx, str(e), flush=True)
        else:
            job(r, extra)

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(work, d.sort_values("expected_bytes").itertuples()))
