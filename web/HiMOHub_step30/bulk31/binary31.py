from rescue import *
import struct, traceback, subprocess, tempfile, h5py


def chp(r, loc):
    with gzip.open(r.path, "rb") as fp:

        def u32():
            return struct.unpack(">I", fp.read(4))[0]

        def string():
            return fp.read(u32() * 2).decode("utf-16be")

        assert fp.read(2) == b";\1"
        g = u32()
        group = u32()
        fp.seek(group)
        nxt = u32()
        off = u32()
        c = u32()
        group = string()
        fp.seek(off)
        data = u32()
        n = u32()
        title = string()
        attrs = u32()
        for _ in range(attrs):
            string()
            fp.read(u32())
            string()
        cols = [(string(), ord(fp.read(1)), u32()) for _ in range(u32())]
        total = u32()
        assert (
            g == c == 1
            and title in ("QuantificationDetection", "Quantification")
            and cols[0][0] == "ProbeSetName"
            and cols[1] == ("Quantification", 6, 4)
        )
        fp.seek(data)
        dt = np.dtype(
            [("len", ">u4"), ("name", "S%d" % (cols[0][2] - 4)), ("value", ">f4")]
            + ([("detect", ">f4")] if len(cols) == 3 else [])
        )
        t = np.frombuffer(fp.read(dt.itemsize * total), dtype=dt, count=total)
        if loc is None:
            loc = np.flatnonzero((t["name"] >= b"TC") & (t["name"] < b"TD"))
            if not len(loc):
                loc = np.arange(total)
        return t["name"][loc], t["value"][loc].astype("f4"), loc


def task(i):
    z = f[f.idx == i]
    rs = list(z.itertuples())
    r = rs[0]
    if i in (975, 991, 1089, 1095, 1101, 1111, 1164):
        labels = []
        files = []
        items = []
        loc = None
        for r in rs:
            if not r.name.endswith(".chp.gz"):
                continue
            names, arr, loc = chp(r, loc)
            if not items:
                ids = names
            assert np.array_equal(ids, names)
            items.append(arr)
            labels.append(r.name.split("_")[0])
            files.append(r.file_id)
        print("chips", i, len(ids), len(files), ids[:3], flush=True)
        df = pd.DataFrame(np.array(items).T, index=ids.astype(str))
        k = write(
            i,
            df,
            labels,
            hashlib.sha256("|".join(files).encode()).hexdigest(),
            "CHP transcript clusters" if ids[0].startswith(b"TC") else "CHP probes",
        )
        (S / (k + ".files")).write_text("\n".join(files))
        return k
    if i in (537, 704, 750, 751, 752, 753, 769, 770):
        out = []
        for r in rs:
            with tempfile.TemporaryDirectory(dir=W) as temp:
                path = r.path
                if path.endswith(".gz"):
                    path = temp + "/input"
                    with gzip.open(r.path, "rb") as fin, open(path, "wb") as dest:
                        dest.write(fin.read())
                script = """suppressPackageStartupMessages(library(Biobase))
args=commandArgs(TRUE)
e=new.env(parent=emptyenv())
objects=load(args[1],envir=e)
for (k in objects) {
 if(bindingIsActive(k,e))next
 x=e[[k]]
 if(is(x,'ExpressionSet'))x=exprs(x)
 if(is.list(x) && !is.data.frame(x) && 'counts'%in%names(x))x=x[['counts']]
 if(is.data.frame(x)) x=as.matrix(x)
 if(!is.matrix(x)|| !is.numeric(x)||is.null(rownames(x)))next
 stopifnot(min(dim(x))>1L)
 data.table::fwrite(data.frame(feature=rownames(x),x,check.names=FALSE),args[2],sep='\\t',nThread=1)
 break
}
"""
                u = subprocess.run(
                    ["Rscript", "--vanilla", "-e", script, path, temp + "/out.tsv"],
                    timeout=110,
                    capture_output=True,
                )
                print(i, r.name, u.returncode, u.stderr[:220], flush=True)
                if not Path(temp + "/out.tsv").exists():
                    continue
                d = pd.read_table(temp + "/out.tsv", index_col=0)
                print("R", i, r.name, d.shape, list(d.index)[:4], flush=True)
                out.append(
                    write(
                        i,
                        d,
                        ["unit" + str(j) for j in range(len(d.columns))],
                        r.file_id,
                        "Counts" if i in (537, 704) else "ExpressionSet",
                    )
                )
        return out
    if i == 688:
        with h5py.File(r.path) as b:
            t = b["var"][b["var"].attrs["_index"]]
            g = (
                t[()].astype(str)
                if isinstance(t, h5py.Dataset)
                else t["categories"][()].astype(str)[t["codes"][()]]
            )
            d = pd.DataFrame(b["layers/counts"][()].T, index=g)
            return write(
                i, d, ["unit" + str(j) for j in range(len(d.columns))], r.file_id, "Counts"
            )
    if i == 461:
        d = pd.read_excel(r.path, index_col=0).iloc[:, 6:14]
        return write(i, d, list(d.columns), r.file_id, "Deposited RSEM measure")
    if i == 514:
        r = rs[-1]
        d = pd.read_table(r.path, index_col=0)
        return write(i, d, [x.strip() for x in d.columns], r.file_id, "Counts")
    if i == 539:
        split[i] = (0, 1, 1)
        return single((i, [t for t in rs if "counts.tsv" in t.name]))
    if i == 569:
        arr = []
        labs = []
        for t in rs:
            d = pd.read_table(t.path, skiprows=2, header=None, usecols=[1, 11]).set_index(1)[11]
            arr.append(d[~d.index.duplicated(keep=False)])
            labs.append(t.name.split("_")[0])
        d = pd.concat(arr, axis=1).dropna(how="all")
        return write(
            i,
            d.loc[d.notna().mean(axis=1) >= 0.60],
            labs,
            hashlib.sha256("|".join(t.file_id for t in rs).encode()).hexdigest(),
            "Processed signal (≥60% observed)",
        )
    if i == 637:
        d = pd.read_csv(r.path, index_col=0, low_memory=False).iloc[:, 1:].dropna(how="all")
        return write(i, d, list(d.columns), r.file_id, "Counts")
    if i == 672:
        d = pd.read_table(r.path, index_col=0).iloc[:, :9]
        return write(i, d, list(d.columns), r.file_id, "Reported DE table subset")
    if i == 755:
        z = []
        files = []
        for r in rs:
            d = pd.read_table(r.path, encoding_errors="ignore", decimal=",", index_col=1)
            z.append(pd.to_numeric(d.iloc[:, 1], errors="coerce"))
            files.append(r.file_id)
        return write(
            i,
            pd.concat(z, axis=1),
            ["unit" + str(j) for j in range(len(z))],
            hashlib.sha256("|".join(files).encode()).hexdigest(),
            "Targeted Ct",
        )


def runner(i):
    try:
        return i, task(i)
    except:
        return i, traceback.format_exc()[-460:]


if __name__ == "__main__":
    setup()
    with mp.get_context("fork").Pool(14) as pool:
        for o in pool.imap_unordered(
            runner,
            [
                1089,
                1111,
                1095,
                975,
                991,
                1101,
                1164,
                537,
                704,
                750,
                751,
                752,
                753,
                769,
                770,
                688,
                461,
                514,
                539,
                569,
                637,
                672,
                755,
            ],
        ):
            print(*o, flush=True)
