from publish_extra import *
import io, tarfile
from scipy.io import mmread
import scipy.io._fast_matrix_market as fmm
from scipy.special import betainc, betaincinv

fmm.PARALLELISM = 1


def archive(f):
    b = {}
    with gzip.open(C / f, "rb") as h, tarfile.open(fileobj=h, mode="r|*") as tf:
        for t in tf:
            if not t.isfile() or "/raw/" in t.name.lower():
                continue
            k = t.name.split("/")[-1].split(".")[0]
            if k not in ("matrix", "features", "genes", "barcodes"):
                continue
            assert k not in b and t.size < 2**31
            v = tf.extractfile(t).read()
            b[k] = gzip.decompress(v) if v.startswith(b"\x1f\x8b") else v
    feat = b.get("features", b.get("genes")).decode().splitlines()
    bar = b["barcodes"].decode().splitlines()
    assert len(set(bar)) == len(bar)
    return mmread(io.BytesIO(b["matrix"]), spmatrix=True).T.tocsr(), feat, len(bar)


def mtxread(f):
    m = mtx[f]
    with gzip.open(C / f, "rb") as h:
        x = mmread(h, spmatrix=True).T.tocsr()
    with gzip.open(C / m["feature_file"], "rt") as h:
        feat = h.read().splitlines()
    return x, feat, int(m["matrix_cols"])


def ambient(x):
    U = x.sum(axis=1).A1
    E = (U >= 10) & (U <= 100)
    vac = x[E].sum(axis=0).A1.astype("i8")
    assert E.sum() >= 200 and vac.sum() >= 10000
    jj = np.flatnonzero((U >= 500) & (np.diff(x.indptr) >= 200))
    y = x[jj]
    depth = U[jj]
    p = betaincinv(vac + 1, vac.sum() - vac + 1, 0.99)
    a = np.where(y.data >= 4)[0]
    b = np.searchsorted(y.indptr, a, side="right") - 1
    r = y.data[a].astype("i8")
    w = betainc(r, depth[b] - r + 1, p[y.indices[a]])
    n = np.bincount(b[w <= 0.01 / len(p)], minlength=y.shape[0])
    return y, jj, n >= 2, int(E.sum()), int(vac.sum())


def do(f):
    if (outdir(f) / "READY").exists():
        return
    p = fs[f]["project"]
    title = GSM[fs[f]["gsm"]]["title"]
    archived = fs[f]["format"] == "archive"
    x, features, nb = (archive if archived else mtxread)(f)
    assert x.shape == (nb, len(features)) and x.data.min() >= 0 and x.data.max() < 2**31
    if x.dtype.kind == "f":
        assert np.all(np.floor(x.data) == x.data)
    x = x.astype("i4", copy=False)
    x.sum_duplicates()
    x.eliminate_zeros()
    feat = [s.replace('"', "").split("\t") for s in features]
    use = np.array([len(q) < 3 or q[2] in ("Gene Expression", "") for q in feat])
    if not use.all():
        x = x[:, use]
    g = [q[min(len(q) - 1, 1)].removeprefix("GRCh38_") for q, z in zip(feat, use) if z]
    assert len(g) > 15000
    if not archived or nb > 120000:
        x, jj, valid, e, u = ambient(x)
        kw = dict(
            valid=valid,
            source_filtered=False,
            jj=jj,
            method=f"GSM. Ambient screen on {nb} droplets, reference {e} droplets at 10-100 UMI ({u} molecules). At least 2 enriched genes, one-sided binomial, 99% upper background fractions, Bonferroni 0.01.",
        )
    else:
        kw = dict(method="GSM plus 10x matrix archive, non-raw bundle", source_filtered=True)
    if p == ms[1]:
        case = title.startswith("Sepsis")
        prepare(
            f,
            x,
            g,
            "blood",
            don=title,
            arm="case" if case else "control",
            disease="sepsis" if case else "healthy",
            dx="09.01",
            **kw,
        )
    elif p == ms[2]:
        d1 = title.split("-")[0]
        assert re.fullmatch("P[0-9]+", d1)
        prepare(
            f,
            x,
            g,
            "skin",
            don=d1,
            arm="case",
            disease="psoriasis",
            dx="06.01",
            phase=GSM[fs[f]["gsm"]]["disease_raw"],
            drug="risankizumab",
            **kw,
        )
    elif p == ms[3]:
        assert title.startswith("RA_patient")
        prepare(
            f,
            x,
            g,
            "cartilage",
            don=title,
            arm="case",
            disease="rheumatoid arthritis",
            dx="01.01",
            **kw,
        )
    elif p == ms[4]:
        case = title.startswith("PI,")
        prepare(
            f,
            x,
            g,
            "gingiva",
            don="",
            arm="case" if case else "",
            disease="peri-implantitis" if case else "natural tooth comparison after resolution",
            dx="08.03",
            **kw,
        )
    elif p == ms[5]:
        case = GSM[fs[f]["gsm"]]["disease_raw"] == "SSc"
        prepare(
            f,
            x,
            g,
            "skin",
            don=title,
            arm="case" if case else "control",
            disease="systemic sclerosis" if case else "healthy",
            dx="01.05",
            **kw,
        )


def handle(f):
    try:
        do(f)
    except Exception:
        print("ERROR", f, traceback.format_exc(), flush=True)


if __name__ == "__main__":
    inputs = [
        f
        for i in (3, 4, 1, 2, 5)
        for f in selected
        if fs[f]["project"] == ms[i] and fs[f]["format"] in ("archive", "mtx")
    ]
    s = {fs[f]["gsm"] for f in inputs}
    GSM = {v["sample_id"]: v for v in read(p1 / "geo_samples.tsv.gz") if v["sample_id"] in s}
    with concurrent.futures.ProcessPoolExecutor(
        6, mp_context=multiprocessing.get_context("fork")
    ) as pool:
        list(pool.map(handle, inputs))
