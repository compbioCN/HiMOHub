from profiles14 import *
from profiles_candidates14 import g, groups


def reject(k):
    raise ValueError(k)


def infer(r):
    assert os.stat(r.path).st_size == r.expected_bytes
    with (gzip.open if r.path.endswith(".gz") else open)(r.path, "rt", errors="replace") as fh:
        head = next(fh, "")
        while head and (head.startswith("#") or not head.strip()):
            head = next(fh, "")
        if r.name.endswith(".gct"):
            head = next(fh, "")
        sep = "\t" if head.count("\t") >= head.count(",") else ","
        rows = csv.reader([head, next(fh, "")], delimiter=sep)
        cols = next(rows)
        first = next(rows)
        if len(first) == len(cols) + 1:
            cols = ["feature"] + cols
        if len(cols) != len(first) or len(cols) < 3 or len(cols) > 3000:
            reject("shape")
        cn = [re.sub("[^A-Za-z0-9]", "", s).lower() for s in cols]
        if set(cn) & {
            "logfc",
            "pval",
            "fdr",
            "pvalue",
            "fc",
            "adjpvalue",
            "foldchange",
            "padj",
            "log2foldchange",
            "log2fc",
            "stat",
            "basemean",
            "lfcse",
            "mean",
            "meanexpression",
            "logcpm",
            "qvalue",
            "average",
            "qval",
            "aveexpr",
            "variance",
            "avglog2fc",
            "stdev",
            "deviation",
            "median",
            "sd",
            "se",
        }:
            reject("contrast_or_stats")
        known = [
            "geneid",
            "ensemblgeneid",
            "ensemblid",
            "ensembl",
            "gene",
            "genename",
            "hgncsymbol",
            "symbol",
            "genesymbol",
            "probesetid",
            "probeid",
            "probe",
            "probename",
            "geneids",
            "idref",
            "mirna",
            "mirnaid",
            "mirnaname",
            "mirbaseid",
            "mrna",
            "microrna",
            "transcriptid",
            "geneidentifier",
            "geneaccession",
            "geneidentifier",
            "geneidversion",
            "name",
            "feature",
            "id",
            "entrez",
            "entrezgeneid",
            "targetid",
            "maturemirna",
            "hybridizationname",
            "geneensembl",
            "accession",
            "genecode",
            "mirid",
            "gencodeid",
            "entrezid",
            "associatedgenename",
            "stgeneid",
            "circid",
            "circrnaid",
            "trfid",
        ]
        extra = {
            "",
            "x",
            "row",
            "index",
            "number",
            "length",
            "chr",
            "chromosome",
            "chromosomename",
            "chrom",
            "gene_length",
            "genelength",
            "size",
            "start",
            "end",
            "geneend",
            "genestart",
            "strand",
            "genetype",
            "type",
            "biotype",
            "class",
            "genebiotype",
            "description",
            "genedescription",
            "sequence",
            "target",
            "refseq",
            "annotation",
            "symbolgene",
            "status",
            "transcript",
            "location",
            "accessionnumber",
            "startposition",
            "endposition",
            "mirbaseaccession",
            "genestartbp",
            "geneendbp",
            "genechr",
            "genestrand",
            "goid",
            "pathwaydescription",
            "geneontology",
            "tissue",
            "species",
            "ensemblgene",
            "geneversion",
            "trackingid",
        }
        fids = [i for i, vv in enumerate(cn) if vv in known]
        if 0 not in fids:
            fids.append(0)
        sample_idx = [i for i, lab in enumerate(cn) if i > 0 and lab not in set(known) | extra]
        if len(sample_idx) < 2:
            reject("sample_columns")
        labs = [cols[i].strip() for i in sample_idx]
        if len(set(labs)) != len(labs):
            reject("duplicate_samples")
        if any(
            re.match(
                r"(?i)^(pct|percent|foldchange|coef|controlmean|countmean|pval|lfc|logfc|qval|log2fc|diff|significant|gene_length|avg|log2fold)",
                v,
            )
            for v in labs
        ):
            reject("contrast_headers")
        index = lookup.get(r.project, set())
        N = groups.get(r.project, 0)
        if r.assay == "Small RNA" and re.search("(?i)lncrna|mrna|messengerrna", r.name):
            reject("assay_discordance")
        if re.search("(?i)_DEG_", r.name):
            reject("selected_features")
        if r.source == "GEO":
            if r.project in mixed:
                reject("mixed_species")
            if all(v in index for v in labs):
                evidence = "sample accession or title columns"
            elif len(labs) == N and N > 1:
                evidence = "column count matches GEO sample count"
            elif r.idx == "626" and len(labs) == 536:
                evidence = "536 voom expression profiles"
            else:
                reject("sample_count")
        elif r.source == "ENA":
            if not all(re.fullmatch("[SED]RR[0-9]+", v) for v in labs):
                reject("run_ids")
            evidence = "recount gene sums by run"
        elif r.source == "ArrayExpress" and len(labs) >= 3:
            evidence = "numeric matrix of deposited expression values"
        else:
            reject("platform")
        if (
            r.source != "ENA"
            and not re.search(
                r"(?i)expr|signal|counts?|profile|fpkm|rpkm|tpm|cpm|normaliz|norm_|norm\.|\.norm|rnaseq|rna-seq|matrix|microarray|miRNA|\.gct|voom|processed_data|processed-data|abundance|readcount",
                r.name,
            )
            and not all(v in index for v in labs)
        ):
            reject("expression_type")
    ix = fids + sample_idx
    x = pd.read_csv(
        r.path,
        sep=sep,
        skiprows=(3 if r.source == "ENA" or r.name.endswith(".gct") else 1),
        header=None,
        names=list(range(len(cols))),
        usecols=ix,
        dtype={i: str for i in fids},
        low_memory=False,
        encoding_errors="replace",
        na_values=["na", "NULL", "null", "NA", "N/A", "NaN", "nan", "-", "n/a"],
    )
    if len(x) < 5 or not isinstance(x.index, pd.RangeIndex):
        reject("short_or_ambiguous")
    val = x[sample_idx].to_numpy(dtype=float)
    if np.isfinite(val).mean() < 0.65 or np.any(np.isfinite(val).sum(0) < len(x) * 0.25):
        reject("sparse_table")
    if any((np.isin(y, np.array([0, 1]))).all() for y in val.T) and not np.all(
        val == np.floor(val)
    ):
        reject("indicator")
    best = None
    for i in fids:
        z = x[i].fillna("").str.strip()
        ensg = z.str.match(r"^ENSG\d{8,13}(?:\.\d+)?$")
        mif = z.str.match(
            r"(?i)^(?:hsa[-_])?(?:mi[Rr]|let[-_]|miRNA|mirna|piR-|tRF-|tiRNA|snoRNA|miMAt|novel[-_])"
        )
        syms = z.isin(maps["Symbol"])
        id_entrez = cn[i] in {"entrez", "entrezgeneid", "geneid"} and z.str.isnumeric().mean() > 0.9
        if ensg.mean() > 0.45:
            typ = "Ensembl"
            ann = z.str.split(".", regex=False).str[0].map(maps["EnsemblGeneID"]).fillna("")
        elif syms.mean() > 0.5:
            typ = "Gene symbols"
            ann = z.where(syms, "")
        elif id_entrez and z.isin(maps["GeneID"]).mean() > 0.6:
            typ = "Entrez"
            ann = z.map(maps["GeneID"]).fillna("")
        elif mif.mean() > 0.4 and r.assay in ("Small RNA", "Other ncRNA"):
            typ = "Small RNA"
            ann = pd.Series("", index=z.index)
        elif r.assay == "Microarray" and cn[i] in {
            "probeid",
            "probe",
            "probesetid",
            "idref",
            "hybridizationname",
        }:
            typ = "Probe IDs"
            ann = pd.Series("", index=z.index)
        else:
            continue
        good = (
            z.ne("")
            & ~z.duplicated(keep=False)
            & z.str.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_*.|:;/()' +–-]{0,124}")
        )
        if good.mean() < 0.9:
            continue
        if best is None or good.sum() > best[0]:
            best = (good.sum(), good, z, ann, typ)
    if best is None:
        reject("identifiers")
    _, mask, z, ann, typ = best
    out = summarize(val[mask], z[mask].values, ann[mask].values)
    if r.source == "ENA":
        scale = "recount G026 gene coverage sums"
    else:
        unit = "deposited expression"
        for kw, label in [
            ("fpkm", "FPKM"),
            ("rpkm", "RPKM"),
            ("tpm", "TPM"),
            ("cpm", "CPM"),
            ("voom", "voom expression"),
            ("rpm", "RPM"),
            ("norm", "normalized expression"),
            ("count", "counts"),
        ]:
            if kw in r.name.lower():
                unit = label
                break
        scale = unit + " · deposited scale"
    return publish(
        r,
        out,
        typ,
        len(labs),
        scale,
        typ + " · " + scale.split(" ·")[0],
        r.source + " supplemental table, " + evidence,
    )


def worker(row):
    r = type("Input", (), row)
    try:
        return (r.idx, r.file_id, infer(r), "ok")
    except Exception as e:
        h = str(e)
        return (
            r.idx,
            r.file_id,
            None,
            h
            if re.fullmatch("[a-z_]{2,32}", h)
            else type(e).__name__ + "_" + str(e.__traceback__.tb_next.tb_lineno),
        )


if __name__ == "__main__":
    maps = dictionary14()
    a = pd.read_table(
        d / "geo_samples.tsv.gz",
        usecols=["project", "sample_id", "title", "organism"],
        dtype=str,
        keep_default_na=False,
    )
    mixed = set(a[~a.organism.str.lower().eq("homo sapiens")].project)
    lookup = {k: set(u.sample_id) | set(u.title) for k, u in a.groupby("project")}
    batch(g, worker, "supp")
    finish()
