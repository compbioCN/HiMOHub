from pathlib import Path
import io, gzip, os, json, csv, re, sys, hashlib, warnings, traceback, zipfile, tarfile
import numpy as np, pandas as pd
from multiprocessing import get_context

P = Path(__file__).resolve().parent
W = P.parent
A = W.parent
D = A / "assay_comparisons"
T = D / "extended/tables"
M = D / "metabolite"
OUT = P / "mat"
OUT.mkdir(exist_ok=True)
sys.path.append(str(P / "deps"))
R = json.loads((W / "index/catalog.json").read_text())["rows"]
src = pd.read_table(P / "src.tsv", keep_default_na=False)


def read(p):
    return pd.read_table(p, keep_default_na=False, low_memory=False)


def files(i):
    return list(src[src.idx == i].itertuples(index=False))


def clean(a):
    return re.sub(r"\s+", " ", str(a)).strip().strip('"')[:220]


def finite(z):
    return [round(float(x), 8) if np.isfinite(x) else None for x in z]


def quart(a):
    if np.isfinite(a).all():
        return np.percentile(a, [25, 50, 75], axis=1)
    n = np.isfinite(a).sum(1)
    ar = np.sort(a, axis=1)
    t = np.maximum(n - 1, 0) * np.array([[0.25], [0.5], [0.75]])
    lo = t.astype(int)
    d = t - lo
    ix = np.arange(len(n))
    y = ar[ix, lo] * (1 - d) + ar[ix, np.ceil(t).astype(int)] * d
    return y


def save(
    i,
    tag,
    a,
    features,
    title,
    scale,
    units="assay columns",
    origin="",
    labs=None,
    notes="",
    overwrite=False,
):
    k = str(i) + "_" + tag
    assert re.fullmatch(r"[0-9a-zA-Z_]{1,65}", k)
    d = OUT / k
    d.mkdir(exist_ok=True)
    if (d / "info.json").exists() and not overwrite:
        return
    a = np.asarray(a, dtype="d", order="C")
    m, n = a.shape
    assert len(features) == m and m and n
    if labs is None:
        labs = ["S%04d" % (j + 1) for j in range(n)]
    assert len(labs) == len(set(labs)) == n
    a[~np.isfinite(a)] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        count = np.isfinite(a).sum(1)
        mean = np.nanmean(a, axis=1)
        sd = np.nanstd(a, axis=1, ddof=1)
        qc = np.stack(
            [
                np.isfinite(a).sum(0),
                (np.abs(a) > 0).sum(0),
                np.nanmedian(a, axis=0),
                np.nanmean(a, axis=0),
            ],
            1,
        )
        pct = np.concatenate([quart(a[j : j + 8000]) for j in range(0, m, 8000)], 1)
        nz = (a != 0) & np.isfinite(a)
        summary = np.stack([count, nz.sum(1), mean, pct[1], sd, pct[0], pct[2]], 1)
    valid = (count >= np.maximum(3, np.ceil(n * 0.8))) & (sd > 1e-12)
    pcs = []
    var = []
    ns = 0
    if units not in ["statistics", "group summaries", "ratios"] and n >= 3 and valid.sum() >= 2:
        jj = np.flatnonzero(valid)
        jj = jj[np.argsort(-sd[jj], kind="stable")[:2000]]
        ns = len(jj)
        z = (a[jj] - mean[jj, None]) / sd[jj, None]
        z = np.nan_to_num(z)
        z = z[:, qc[:, 0] > 0]
        if z.shape[1] > 2:
            u, s, vt = np.linalg.svd(z, full_matrices=False)
            h = min(5, len(s) - 1)
            var = finite(s[:h] ** 2 / np.sum(s * s))
            pc = np.full((n, h), np.nan)
            pc[qc[:, 0] > 0] = vt[:h].T * s[:h]
            pcs = list(map(finite, pc))
            np.save(d / "loading.npy", np.column_stack((jj, u[:, :h])))
    info = dict(
        idx=int(i),
        key=k,
        project=R[i]["project"],
        assay=R[i]["assay"],
        title=title,
        scale=scale,
        unit=units,
        origin=origin,
        notes=notes,
        m=m,
        n=n,
        pc_features=ns,
        variance=var,
        pc=pcs,
        labels=list(map(clean, labs)),
        qc=list(map(finite, qc)),
        values=int(count.sum()),
    )
    np.save(d / "matrix.npy", a)
    np.save(d / "stats.npy", summary)
    with (d / "names.txt").open("w") as f:
        for j, t in enumerate(features):
            f.write((clean(t) or "Feature " + str(j + 1)) + "\n")
    (d / "info.tmp").write_text(json.dumps(info, ensure_ascii=False, allow_nan=False))
    (d / "info.tmp").rename(d / "info.json")
    print("OK", k, a.shape, flush=True)


def series(r):
    with gzip.open(r.path, "rb") as f:
        org = []
        for line in f:
            if line.startswith(b"!Sample_organism_ch1"):
                org = line.decode().strip().replace('"', "").split("\t")[1:]
            if line.startswith(b"!series_matrix_table_begin"):
                break
        else:
            raise ValueError("no matrix")
        header = next(f).decode().strip().replace('"', "").split("\t")
        assert (
            len(header) > 1
            and header[0] == "ID_REF"
            and all(re.fullmatch(r"GSM[0-9]+", h) for h in header[1:])
        )
        use = [0] + [j + 1 for j, s in enumerate(org) if s.lower() == "homo sapiens"]
        assert len(use) > 1 and len(org) == len(header) - 1
        tab = pd.read_csv(
            f,
            sep="\t",
            header=None,
            comment="!",
            na_values=["null", "NULL", "N/A", "na", "-", "NA", "Inf."],
            dtype={0: str},
            usecols=use,
            low_memory=False,
        )
        assert max(use) < len(header) and len(tab) > 0
        return (
            tab.iloc[:, 0].fillna("").astype(str).values,
            tab.iloc[:, 1:].to_numpy(float),
            [header[j] for j in use[1:]],
        )


def geo(r):
    try:
        tag = "s" + r.file_id[:9]
        if (OUT / (str(r.idx) + "_" + tag) / "info.json").exists():
            return
        names, x, h = series(r)
        if not np.isfinite(x).any():
            return
        if (
            r.assay == "DNA methylation"
            and np.mean([s.startswith(("cg", "ch.", "rs")) for s in names[:500]]) < 0.4
        ):
            raise ValueError("not a CpG matrix")
        save(
            r.idx,
            tag,
            x,
            names,
            r.name.replace("_series_matrix.txt.gz", "").replace("_", " "),
            "Deposited GEO values",
            "GSM columns",
            r.name,
            h,
        )
    except Exception as e:
        print("FAIL", r.idx, r.name, type(e).__name__, str(e)[:70], flush=True)


if __name__ == "__main__":
    f = src[
        src.assay.isin(
            [
                "Small RNA",
                "Targeted RNA",
                "Other ncRNA",
                "DNA methylation",
                "Protein panel",
                "ATAC",
                "ChIP",
                "HOMIM",
            ]
        )
        & src.name.str.contains("series_matrix.txt.gz")
    ].sort_values("expected_bytes", ascending=False)
    from types import SimpleNamespace

    with get_context("fork").Pool(10, maxtasksperchild=12) as pool:
        pool.map(geo, [SimpleNamespace(**r) for r in f.to_dict("records")], chunksize=1)
