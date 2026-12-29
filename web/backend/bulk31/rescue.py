from collect import *
from types import SimpleNamespace
import gzip, hashlib


def raw(r):
    return (
        gzip.open(r.path, "rt", errors="replace", encoding="utf-8-sig")
        if r.path.endswith(".gz")
        else open(r.path, errors="replace", encoding="utf-8-sig")
    )


def write(i, df, labels, fid, scale="Deposited expression", serial=""):
    assert len(labels) == df.shape[1] and len(labels) > 1
    df.index = pd.Index([str(v).strip().strip('"') for v in df.index])
    ok = (
        ~df.index.duplicated(keep=False)
        & df.index.str.fullmatch("[a-zA-Z0-9_][a-zA-Z0-9_*.|:;/()' +–-]{0,124}")
        & (~df.index.str.startswith(("ENSMUSG", "nan", "__")))
    )
    df = df.loc[ok]
    assert len(df) > 15
    x = df.to_numpy(dtype="f4")
    assert np.isfinite(x).mean() > 0.6 and (np.isfinite(x).sum(0) > 10).all()
    g = np.asarray(df.index.to_list())
    nm = std.maps
    platform = reg[i]["platform"]
    if len(platform) == 1 and platform[0] in nm:
        ann = nm[platform[0]]
    elif np.mean(pd.Series(g).str.isdigit()) > 0.7:
        ann = nm["GeneID"]
    else:
        ann = nm["Symbol"]
    if np.mean(pd.Series(g).str.contains("ENSG[0-9]{8,}")) > 0.45:
        s = [
            nm["EnsemblGeneID"].get(m.group(), "") if (m := re.search("ENSG[0-9]{8,}", v)) else ""
            for v in g
        ]
    else:
        s = [ann.get(v, "") for v in g]
    r = SimpleNamespace(idx=i, project=reg[i]["project"], assay=reg[i]["assay"], file_id=fid)
    return dump(
        r,
        (x, g, np.asarray(s), labels),
        platform[0] if len(platform) == 1 else "Deposited identifiers",
        len(labels),
        scale,
        scale + " " + serial,
        "Source expression matrix",
    )


# mapping (feature index, expression index, skip lines), independently per file
split = {
    383: (0, 1, 1),
    389: (0, 1, 1),
    414: (0, 1, 0),
    437: (0, 6, 1),
    442: (0, 1, 0),
    452: (0, 1, 0),
    462: (0, 1, 1),
    501: (0, 1, 1),
    530: (0, 6, 2),
    538: (0, 6, 2),
    560: (0, 1, 0),
    569: (0, 11, 2),
    580: (0, 1, 1),
    598: (0, 1, 1),
    614: (0, 1, 1),
    620: (0, 1, 0),
    631: (0, 2, 1),
    632: (0, 1, 0),
    635: (0, 1, 1),
    644: (0, 1, 1),
    645: (0, 6, 1),
    647: (0, 3, 1),
    653: (0, 1, 0),
    655: (0, 1, 1),
    666: (0, 4, 1),
    696: (0, 1, 1),
    716: (0, 1, 0),
    747: (0, 1, 0),
    748: (0, 1, 0),
    758: (0, 1, 1),
    763: (0, 1, 1),
    765: (0, 1, 1),
    1147: (1, 3, 0),
}


def single(job):
    i, rows = job
    a, b, h = split[i]
    records = []
    labs = []
    fids = []
    for r in rows:
        m = re.match(r"(GSM\d+)_", r.name)
        if reg[i]["project"].startswith("GEO/") and not m:
            continue
        try:
            if r.name.endswith("xlsx"):
                d = pd.read_excel(r.path, header=None, skiprows=h)
            elif i == 1147:
                with raw(r) as fp:
                    text = (
                        fp.read()
                        .split("<Code_Summary>")[1]
                        .split("</Code_Summary>")[0]
                        .strip()
                        .splitlines()[1:]
                    )
                d = pd.DataFrame(
                    [v for v in csv.reader(text) if len(v) > 3 and v[0] == "Endogenous"]
                )
            else:
                sep = r"\s+" if i == 580 else "," if i == 598 else "\t"
                d = pd.read_csv(
                    r.path,
                    sep=sep,
                    header=None,
                    skiprows=h,
                    usecols=[a, b],
                    dtype={a: str},
                    encoding_errors="replace",
                    index_col=False,
                )
                d.columns = [a, b]
            z = pd.Series(
                pd.to_numeric(d[b], errors="coerce").to_numpy("f4"), index=d[a].astype(str)
            )
            z = z[~z.index.duplicated(keep=False)]
            if len(z) < 15 or not np.isfinite(z.to_numpy()).any():
                continue
            records.append(z)
            labs.append(m.group(1) if m else "unit" + str(len(labs)))
            fids.append(r.file_id)
        except Exception as err:
            print("skip", i, type(err).__name__, flush=True)
    assert len(set(labs)) > 1
    if len(labs) != len(set(labs)):
        labs = ["unit" + str(j) for j in range(len(labs))]
    df = pd.concat(records, axis=1, join="outer", sort=False)
    scale = (
        "FPKM"
        if i in (389, 644, 655, 696)
        else "TPM"
        if i == 647
        else "Counts"
        if i
        in (
            383,
            414,
            437,
            442,
            452,
            501,
            530,
            538,
            560,
            580,
            614,
            620,
            632,
            635,
            645,
            653,
            666,
            716,
            747,
            748,
        )
        else "Deposited expression"
    )
    fid = hashlib.sha256("|".join(fids).encode()).hexdigest()
    k = write(i, df, labs, fid, scale)
    (S / (k + ".files")).write_text("\n".join(fids))
    return [k]


def job0(j):
    try:
        return j[0], single(j)
    except Exception as e:
        import traceback

        return j[0], traceback.format_exc()[-240:]


if __name__ == "__main__":
    setup()
    jobs = [(i, [SimpleNamespace(**v) for v in f[f.idx == i].to_dict("records")]) for i in split]
    jobs.sort(key=lambda t: -len(t[1]))
    with mp.get_context("fork").Pool(9) as pool:
        for o in pool.imap_unordered(job0, jobs):
            print(*o, flush=True)
