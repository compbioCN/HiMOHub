from base31 import *
import ctypes, pyBigWig

L = ctypes.CDLL(str(P / "interval.so"))
L.windows.restype = ctypes.c_long
B = P / "bins"
B.mkdir(exist_ok=True)


def chrname(i):
    return "chr" + (["X", "Y"][i - 23] if i > 22 else str(i))


def gettrack(t):
    i, fn, path, id = t
    p = B / (id + ".npy")
    if p.exists():
        return
    v = np.zeros(2600 * 24, dtype="d")
    try:
        if fn.lower().endswith("w") or fn.lower().endswith("bigwig"):
            v[:] = np.nan
            with pyBigWig.open(path) as b:
                for c in range(1, 25):
                    name = chrname(c)
                    if name not in b.chroms():
                        name = name[3:]
                    if name not in b.chroms():
                        continue
                    n = b.chroms(name) // 100000
                    v[(c - 1) * 2600 : (c - 1) * 2600 + n] = b.stats(
                        name, 0, n * 100000, nBins=n, type="mean", numpy=True
                    )
            ok = int(np.isfinite(v).sum())
        else:
            col = 3 if i in [1869, 1904] else 10 if i == 1930 else 0
            counts = np.zeros(len(v), dtype="i")
            ok = L.windows(
                path.encode(),
                col,
                ctypes.c_void_p(v.ctypes.data),
                ctypes.c_void_p(counts.ctypes.data),
            )
            if col:
                v[counts == 0] = np.nan
                v /= np.maximum(counts, 1)
        if ok < 1:
            raise ValueError("empty or invalid")
        np.save(p, v)
        print("OK", i, fn, ok, flush=True)
    except Exception as e:
        print("FAIL", i, fn, e, flush=True)


def chrom(i):
    a = files(i)
    g = []
    for x in a:
        t = x.name.lower()
        if t.endswith((".bed.gz", ".narrowpeak.gz", ".broadpeak.gz")):
            g.append(("bed", x))
    if not g or i == 2158:
        for x in a:
            if x.name.lower().endswith((".bw", ".bigwig")):
                g.append(("bw", x))
    return g


def make(i):
    for typ in ["bed", "bw"]:
        a = [x for v, x in chrom(i) if v == typ and (B / (x.file_id + ".npy")).exists()]
        if not a:
            continue
        mode = (
            "Mean methylation (%)"
            if i in [1869, 1904, 1930]
            else "BigWig mean signal"
            if typ == "bw"
            else "Peaks per window"
        )
        v = np.stack([np.load(B / (x.file_id + ".npy")) for x in a], 1)
        jj = np.flatnonzero(
            np.isfinite(v).any(1) if typ == "bw" or i in [1869, 1904, 1930] else (v > 0).any(1)
        )
        names = [
            "%s:%s-%s" % (chrname(1 + j // 2600), j % 2600 * 100000, (j % 2600 + 1) * 100000)
            for j in jj
        ]
        genome = (
            "GRCh38"
            if all("GRCh38" in x.name for x in a)
            else "hg19"
            if all("hg19" in x.name for x in a)
            else "Deposited coordinates"
        )
        nt = "Autosomes and sex chromosomes. "
        nt += (
            "Full 100 kb bins from BigWig summaries, which can use approximate zoom levels. Missing signal stays missing."
            if typ == "bw"
            else "Mean of reported site percentages, unweighted by depth."
            if i in [1869, 1904, 1930]
            else "Peaks assigned by midpoint. Only bins containing a peak in at least one track are shown. Zero counts indicate no listed peaks."
        )
        save(
            i,
            typ,
            v[jj],
            names,
            "100 kb windows · " + genome,
            mode,
            "tracks",
            origin=typ.upper(),
            labs=[x.name.replace(".gz", "") for x in a],
            notes=nt
            + " Track identity and experimental condition may differ. Coordinates are zero-based and end-exclusive.",
        )
        if genome != "Deposited coordinates" and typ == "bed":
            r = read(T / ("reference38.tsv" if genome == "GRCh38" else "reference19.tsv"))
            a0 = []
            for x in a:
                tb = pd.read_table(
                    x.path,
                    comment="#",
                    header=None,
                    usecols=[0, 1, 2],
                    names=["chr", "start", "end"],
                    dtype={"chr": str},
                )
                cnt = np.zeros(len(r))
                for ch, h in tb.groupby("chr"):
                    j = r.index[r.chr == ch]
                    z = r.tss.values[j]
                    cnt[j] = np.searchsorted(np.sort(h.start), z + 1001) - np.searchsorted(
                        np.sort(h.end), z - 1000, "right"
                    )
                assert np.all(cnt >= 0) and cnt.sum() > 0
                a0.append(cnt)
            save(
                i,
                "prom",
                np.stack(a0, 1),
                r.symbol,
                "Promoter overlaps · " + genome,
                "Peaks overlapping TSS ± 1 kb",
                "tracks",
                "Peak calls and TSS reference",
                labs=[x.name for x in a],
                notes="Promoter overlaps indicate genomic proximity. A peak can overlap several promoters.",
            )


if __name__ == "__main__":
    ids = sorted(
        src.loc[src.assay.isin(["ATAC", "ChIP", "DNA methylation"]), "idx"].unique().tolist()
        + [1647]
    )
    with get_context("fork").Pool(9) as p:
        work = [(i, x.name, x.path, x.file_id) for i in ids for v, x in chrom(i)]
        p.map(
            gettrack,
            sorted(
                work,
                key=lambda t: (t[0] in [1869, 1904, 1930], t[1].lower().endswith(("bw", "bigwig"))),
            ),
            chunksize=1,
        )
    with get_context("fork").Pool(10) as p:
        p.map(make, ids, chunksize=1)
    for i in [2160, 2163]:
        for x in files(i):
            if "series_matrix" in x.name:
                continue
            t = pd.read_table(x.path)
            if i == 2160:
                save(
                    i,
                    x.file_id[:8],
                    t.iloc[:, 1:],
                    t.iloc[:, 0],
                    x.name.split("_")[1] + " peaks",
                    "Author-normalized counts",
                    "libraries",
                    x.name,
                    t.columns[1:],
                )
            else:
                save(
                    i,
                    x.file_id[:8],
                    t.iloc[:, 3:],
                    t.chr.astype(str) + ":" + t.start.astype(str) + "-" + t.stop.astype(str),
                    "MEDIPS · " + x.name.split(".")[1],
                    "Published regional statistics",
                    "statistics",
                    x.name,
                    t.columns[3:],
                    notes="Columns are summary statistics, not specimens. Interpret each column on its own scale.",
                )
