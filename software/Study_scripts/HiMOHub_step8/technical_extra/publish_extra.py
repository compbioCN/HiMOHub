from extract import *
import pandas as pd, re, traceback, concurrent.futures, multiprocessing
from functools import lru_cache


def donor(p, d):
    return hashlib.sha256((p + "|" + str(d)).encode()).hexdigest()[:20] if d else ""


def outdir(f):
    return ROOT / "units" / f


def prepare(
    f,
    x,
    g,
    tissue,
    mode="cell",
    don="",
    arm="",
    label="",
    disease="",
    dx="",
    phase="",
    drug="",
    method="",
    valid=None,
    source_filtered=True,
    jj=None,
):
    p = fs[f]["project"].split("|")[0]
    dest = outdir(f)
    assert not (dest / "READY").exists()
    dest.mkdir(exist_ok=True, parents=True)
    x.sum_duplicates()
    x.eliminate_zeros()
    assert x.data.min() > 0 and x.data.dtype.kind in "iu" and x.shape[1] == len(g)
    n = x.shape[0]
    U = x.sum(1).A1
    K = np.diff(x.indptr)
    M = np.array([v.upper().startswith("MT-") for v in g])
    mt = x[:, M].sum(axis=1).A1 if M.any() else np.zeros(n)
    ok = (U >= 500) & (K >= 200) & (mt <= U * (0.05 if mode == "nucleus" else 0.20))
    if valid is not None:
        ok &= valid
    assert ok.any()
    if jj is None:
        jj = np.arange(n)
    d = pd.DataFrame(
        dict(
            row=jj,
            donor=don,
            arm=arm,
            label=label,
            tissue=tissue,
            mode=mode,
            diagnosis=dx,
            disease=disease,
            phase=phase,
            drug=drug,
        )
    )
    d = d.loc[ok].copy()
    d["donor"] = d.donor.map({v: donor(p, v) for v in d.donor.unique()})
    assert (
        set(d.arm) <= set(["case", "control", ""]) and not d.isna().any().any() and d.row.is_unique
    )
    d.to_csv(
        dest / "obs.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "compresslevel": 1},
    )
    assert all(v and "\t" not in v and "\n" not in v for v in g)
    (dest / "genes.tsv").write_text("gene\n" + "\n".join(g) + "\n")
    sp.save_npz(dest / "X.npz", x[ok].astype("i4"), compressed=False)
    meta = dict(
        file_id=f,
        project=p,
        mode=mode,
        tissue=tissue,
        scale="counts",
        source_is_filtered=source_filtered,
        source_name=fs[f]["name"],
        block=pk[p]["block"],
        n_obs=int(ok.sum()),
        input_barcodes=n,
        mt=int(M.sum()),
        assignment=method,
        donors=d.donor[d.donor != ""].nunique(),
        labels=int((d.label != "").sum()),
        old_jobs=pk[p]["jobs"],
    )
    (dest / "meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    (dest / "READY").touch()
    print(p, f[:8], n, len(d), meta["donors"], time.asctime(), flush=True)


def matrix(f):
    if (outdir(f) / "READY").exists():
        return
    p = fs[f]["project"].split("|")[0]
    x, g, bar = dense(f)
    if p == ms[18]:
        with gzip.open(C / tag("0f2097"), "rt") as h:
            z = csv.reader(h, delimiter="\t")
            next(z)
            ix = {q[0]: q for q in z}
        assert len(ix) == len(bar)
        m = pd.DataFrame([ix[b] for b in bar])
        assert np.corrcoef(m[1].astype(int), np.diff(x.indptr))[0, 1] > 0.999
        return prepare(
            f,
            x,
            g,
            "brain white matter",
            "nucleus",
            m[2].str.split("_").str[0],
            m[3].map({"Ctrl": "control", "MS": "case"}),
            m[6],
            m[3].map({"Ctrl": "control", "MS": "multiple sclerosis"}),
            "04.01",
            method="Exact author barcode, group white matter sites by sample prefix; no MT features",
        )
    if p == ms[22]:
        with gzip.open(C / tag("216c75"), "rt") as h:
            z = csv.reader(h, delimiter=" ")
            hdr = next(z)
            ix = {q[0]: q[1:] for q in z}
        assert len(ix) == len(bar)
        m = pd.DataFrame([ix[b] for b in bar], columns=hdr)
        assert np.array_equal(x.sum(1).A1, m.n_counts.astype(float)) and np.array_equal(
            np.diff(x.indptr), m.n_genes.astype(float)
        )
        return prepare(
            f,
            x,
            g,
            "white blood cells",
            don=m.sampleID,
            arm=m.Control_MAFLD.map({"Control": "control", "MAFLD/MASH": "case"}),
            label=m["cell.type"],
            disease=m.Control_MAFLD,
            dx="02.06",
            method="Exact author metadata barcode and 15 subject codes, includes full NAS spectrum",
        )
    name = fs[f]["name"]
    t = name.split("_")[1].split(".")[0]
    if p == ms[19]:
        assert re.fullmatch(r"(PD|HC|PDT)\d+", t)
        return prepare(
            f,
            x,
            g,
            "periodontal tissue",
            don="" if "PDT" in t else t,
            arm="control" if t.startswith("HC") else "case",
            disease="healthy" if t.startswith("HC") else "periodontitis",
            dx="08.01",
            phase="post" if "PDT" in t else "baseline",
            method="Single sample table; AllSample excluded. PDT post-treatment mapped to disease, no confirmed paired donor.",
        )
    if p == ms[20]:
        assert re.fullmatch(r"(Ctrl|Pre|Post)\d+", t)
        return prepare(
            f,
            x,
            g,
            "PBMC",
            don="" if t.startswith("Post") else t,
            arm="control" if t.startswith("Ctrl") else "case",
            disease="healthy" if t.startswith("Ctrl") else "periodontitis",
            dx="08.01",
            phase="post" if t.startswith("Post") else "baseline",
            method="GSM label, post labels nominally paired by suffix only so no post donor assigned; GSE244515 related.",
        )


def safe(f):
    try:
        matrix(f)
    except Exception:
        print("ERROR", f, traceback.format_exc(), flush=True)


if __name__ == "__main__":
    with concurrent.futures.ProcessPoolExecutor(
        5, mp_context=multiprocessing.get_context("fork")
    ) as pool:
        list(pool.map(safe, [f for i in (18, 22, 19, 20) for f in data(i)]))
