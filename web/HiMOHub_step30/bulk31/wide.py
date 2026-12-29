from rescue import *
import subprocess, tempfile

# Each entry fixes the index column, first assay column, and one-past-the-end or last remainder.
spec = {
    382: (0, 1, None),
    386: (0, 1, None),
    388: (0, 8, None),
    391: (0, 1, None),
    390: (0, 1, None),
    412: (0, 1, None),
    436: (0, 1, None),
    444: (0, 1, None),
    453: (0, 6, None),
    455: (0, 1, None),
    470: (0, 1, None),
    473: (0, 1, None),
    476: (0, 1, 17),
    478: (1, 9, 15),
    481: (0, 1, None),
    493: (0, 7, None),
    498: (0, 1, None),
    503: (0, 2, 8),
    508: (0, 1, 7),
    533: (0, 1, None),
    535: (0, 1, None),
    541: (0, 2, None),
    547: (0, 1, None),
    550: (0, 6, None),
    553: (0, 2, None),
    559: (1, 4, None),
    563: (0, 1, None),
    566: (4, 7, None),
    568: (1, 5, None),
    576: (0, 1, None),
    578: (0, 1, 7),
    592: (0, 6, None),
    596: (0, 1, None),
    608: (0, 1, 16),
    613: (0, 1, None),
    617: (0, 4, None),
    621: (0, 1, None),
    626: (0, 1, None),
    633: (0, 2, None),
    634: (0, 2, None),
    636: (0, 2, None),
    637: (0, 2, None),
    638: (0, 1, None),
    640: (0, 3, None),
    641: (0, 1, None),
    642: (0, 1, None),
    646: (0, 8, None),
    652: (0, 1, None),
    654: (1, 3, 9),
    656: (0, 1, None),
    657: (0, 1, None),
    661: (0, 15, None),
    667: (4, 5, None),
    669: (0, 1, None),
    670: (0, 1, None),
    672: (0, 1, 10),
    673: (0, 1, None),
    681: (0, 1, None),
    682: (0, 1, None),
    684: (0, 1, 43),
    685: (0, 1, None),
    686: (0, 1, None),
    687: (0, 1, None),
    691: (0, 8, None),
    692: (0, 1, None),
    693: (0, 1, 7),
    698: (0, 1, None),
    706: (0, 1, None),
    707: (0, 3, None),
    719: (0, 1, None),
    721: (0, 1, None),
    728: (0, 1, None),
    737: (0, 1, None),
    740: (0, 1, None),
    756: (0, 1, None),
    757: (0, 4, None),
    759: (0, 1, None),
    760: (0, 1, None),
    761: (0, 1, None),
    766: (0, 2, None),
    767: (0, 1, None),
    768: (0, 2, None),
    818: (0, 1, None),
    917: (0, 1, None),
    1124: (0, 1, None),
    1351: (0, 1, None),
    1471: (0, 1, None),
    1472: (0, 1, None),
    1473: (0, 1, None),
    1509: (0, 1, None),
}
# Omit assays explicitly restricted to differentially expressed genes.
del spec[672]


def wide(r):
    i = r.idx
    a, start, end = spec[i]
    nm = r.name.lower()
    if any(x in nm for x in ("chp.gz", "deg_", "differential", "_minn", "_mouse")):
        return
    if i == 626:
        if "full_n536" in nm:
            r.idx = str(i)
            return sup.infer(r)
        return
    if i == 470 and "rawcount" not in nm:
        return
    if i == 568 and "genecount" not in nm:
        return
    if i == 1351 and "series_matrix" not in nm:
        return
    if i == 707 and "human" not in nm:
        return
    if i == 493 and "linear" not in nm:
        return
    if i == 608 and "fpkm" not in nm:
        return
    if i == 721 and "count_tracking" not in nm:
        return
    if i == 728 and "counts" not in nm:
        return
    if i == 654 and "xlsx" not in nm:
        return
    if i == 917 and "non-normalized" in nm:
        return
    if i == 640 and not nm.endswith((".gz", ".txt")):
        return
    if nm.endswith(("xls", ".xlsx", "xls.gz")):
        with tempfile.TemporaryDirectory(dir=W) as tmp:
            path = r.path
            if nm.endswith("xls.gz"):
                with gzip.open(path, "rb") as f:
                    open(tmp + "/a.xls", "wb").write(f.read())
                path = tmp + "/a.xls"
            script = 'x=readxl::read_excel(commandArgs(T)[1],col_types="text",.name_repair="minimal");data.table::fwrite(x,commandArgs(T)[2],sep="\\t",quote=TRUE,nThread=1)'
            subprocess.run(
                ["Rscript", "--vanilla", "-e", script, path, tmp + "/a.tsv"],
                check=True,
                capture_output=True,
            )
            d = pd.read_table(tmp + "/a.tsv", dtype=str)
    else:
        if i == 1351:
            with raw(r) as fp:
                for line in fp:
                    if line.startswith("!series_matrix_table_begin"):
                        break
                d = pd.read_table(fp, dtype=str, comment="!")
        else:
            with raw(r) as fp:
                skip = 0
                head = fp.readline()
                while (head.startswith("#") and i != 382) or not head.strip():
                    if not head:
                        return
                    skip += 1
                    head = fp.readline()
                second = fp.readline()
            sep = ";" if i == 493 else "\t" if "\t" in head else "," if "," in head else r"\s+"
            skiprows = list(range(skip)) + ([skip + 1] if i in (436, 759) else [])
            hd = None if i == 737 else 0
            if i == 768:
                return
            d = pd.read_csv(
                r.path,
                sep=sep,
                header=hd,
                skiprows=skiprows,
                dtype=str,
                low_memory=False,
                encoding_errors="replace",
            )
            if not isinstance(d.index, pd.RangeIndex):
                d = d.reset_index()
            if i == 386:
                d = d.set_index(d.columns[0]).T.reset_index()
    ids = np.arange(d.shape[1])[start:end]
    if i in (566, 568):
        ids = [k for k in ids if "count" in str(d.columns[k]).lower()]
    if i == 721:
        ids = [k for k in ids if re.fullmatch(r"q\d+_count", str(d.columns[k]))]
    if i in (917, 757):
        ids = [
            k
            for k in ids
            if not re.search("(?i)detection|pval|accession|synonym", str(d.columns[k]))
        ]
    if i == 388:
        ids = [k for k in ids if re.search("(?i)wu|[0-9]{2}", str(d.columns[k]))]
    if i == 498:
        for k in ids:
            d.iloc[:, k] = d.iloc[:, k].str.replace(",", ".", regex=False)
    if i in (596, 640, 646, 657, 670, 673, 1124, 1509, 642):
        print("X", i, len(d), d.shape[1], list(d.columns)[:20], flush=True)
        if i in (1124, 1509, 642, 657):
            return
    if i == 436:
        print("head436", d.iloc[:7, 0].to_list(), flush=True)
    cols = [str(d.columns[k]).strip() for k in ids]
    assert not any(
        re.search(
            r"(?i)logfold|log2fc|pval|fdr|^mean$|average|logFC|padj|length|^chr|^unnamed.*[0-9]$", k
        )
        for k in cols
    )
    z = d.iloc[:, ids].apply(pd.to_numeric, errors="coerce")
    z.index = d.iloc[:, a].astype(str)
    if i == 391:
        z.index = z.index.str.split("__", regex=False).str[0]
    if i == 390:
        z.index = z.index.str.replace(r"^Prot\d+[A-Za-z]*_", "", regex=True)
    if i == 412:
        z = z[z.index != "GeneID"]
    if i in (641, 547, 576, 455, 682, 737, 740):
        print("space", i, d.shape, d.iloc[0, 0], len(cols), flush=True)
    assert len(cols) > 1 and (z.notna().mean(axis=0) > 0.80).all()
    if i == 737:
        cols = ["unit" + str(v) for v in cols]
    if reg[i]["project"].startswith("GEO/") and i in sup.mixed and i != 707:
        raise ValueError("mixed species")
    if i in (481, 613, 641, 412, 470, 684, 693, 707, 740, 592):
        scale = "Counts"
    elif (
        i in (533, 535, 547, 596, 636, 638, 737, 654, 640, 646, 669, 670, 673, 917, 1351)
        or "norm" in nm
    ):
        scale = "Deposited expression"
    elif "count" in nm or i in (685, 682, 3860):
        scale = "Counts"
    elif "fpkm" in nm and "log" not in nm:
        scale = "FPKM"
    else:
        scale = "Deposited expression"
    return write(i, z, cols, r.file_id, scale)


def task(r):
    try:
        return r.idx, r.name[:35], wide(r)
    except Exception as e:
        import traceback

        return r.idx, r.name[:35], traceback.format_exc()[-126:].replace("\n", " ")


if __name__ == "__main__":
    setup()
    jobs = [SimpleNamespace(**v) for v in f[f.idx.isin(spec)].to_dict("records")]
    jobs.sort(key=lambda r: -r.expected_bytes)
    with mp.get_context("fork").Pool(7, maxtasksperchild=16) as pool:
        for o in pool.imap_unordered(task, jobs):
            print(*o, flush=True)
