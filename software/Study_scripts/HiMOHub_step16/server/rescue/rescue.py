"""Quantitative on-tissue spot counts from indexed Visium archives and matched MTX files."""

from pathlib import Path
import numpy as np, pandas as pd, json, os, gzip, io, re, tempfile, subprocess, h5py, zipfile, tarfile
from functools import partial
from multiprocessing import Pool
from types import SimpleNamespace

D = Path(__file__).resolve().parent
W = D.parents[1]
df = pd.read_table(W / "intake/files.tsv", keep_default_na=False)


def publish(r, features, arr, kind, measurement, method, **kw):
    key = str(r.idx) + "_" + r.file_id[:16]
    m = np.asarray(arr, dtype="f8")
    f = np.asarray(features, dtype="U")
    if m.ndim == 1:
        m = m[:, None]
    assert len(f) == len(m) > 0 and all(a.strip() for a in f) and np.isfinite(m).any(axis=1).all()
    n = np.isfinite(m).sum(axis=1).astype("u4")
    obj = dict(
        feature=f,
        n=n,
        mean=np.nanmean(m, axis=1),
        minimum=np.nanmin(m, axis=1),
        maximum=np.nanmax(m, axis=1),
        sd_population=np.nanstd(m, axis=1),
    )
    info = dict(
        idx=int(r.idx),
        assay=r.assay,
        project=r.project,
        source=r.name,
        features=len(f),
        key=key,
        file_id=r.file_id,
        kind=kind,
        measurement=measurement,
        method=method,
        columns=m.shape[1],
        observed=int(n.sum()),
        **kw,
    )
    if r.idx in [1697, 1770]:
        info["method"] += (
            " The four endometrial sections are also deposited under registration "
            + ("1770" if r.idx == 1697 else "1697")
            + ". Count once across repositories."
        )
    np.savez_compressed(D / (key + ".npz"), **obj)
    (D / (key + ".json")).write_text(json.dumps(info, allow_nan=False))
    print("OK", r.idx, key, r.name, len(f), kw, flush=True)


def text(path):
    return (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf8").read()


def check(f):
    assert f[0].str.match("^ENSG[0-9]+").mean() > 0.96, "not human Ensembl"
    assert f[2].eq("Gene Expression").all() and f[1].ne("").all(), "non-expression row"
    return f[1].to_numpy().astype("U")


def use(bc, positions):
    pos = pd.read_csv(io.StringIO(positions), header=None, dtype=str, keep_default_na=False)
    if pos.iat[0, 0] == "barcode":
        pos = pos.iloc[1:]
    assert len(pos) > 0 and pos[0].is_unique and pos[1].isin(["0", "1"]).all()
    assert len(bc) == len(set(bc)) and set(bc) <= set(pos[0]), "barcodes not spatial"
    mask = pos.set_index(0)[1].loc[bc].to_numpy() == "1"
    assert mask.sum() >= 10, "too few tissue spots"
    return mask


def mtx(r, feat, barcode, positions, matrix):
    f = pd.read_csv(io.StringIO(feat), header=None, sep="\t", dtype=str, keep_default_na=False)
    labels = check(f)
    bc = barcode.strip().splitlines()
    mask = use(bc, positions)
    p = subprocess.check_output(
        [str(D / "reduce"), str(matrix), str(len(f)), "".join(np.where(mask, "1", "0"))]
    )
    a, b = np.frombuffer(p, dtype="u8").reshape(2, len(f))
    assert (a <= b).all() and a.sum() > 0
    publish(
        r,
        labels,
        a,
        "Spatial gene totals",
        "Gene counts summed over in-tissue spots",
        "Feature and barcode lengths matched the MTX dimensions. Spot IDs joined to tissue positions. One count total per gene over in-tissue spots, without library normalization.",
        spots=int(mask.sum()),
        barcodes=len(bc),
        counts=int(a.sum()),
    )


def h5(r, h, positions):
    with h5py.File(io.BytesIO(h), "r") as fp:
        p = fp["matrix"]
        bc = p["barcodes"].asstr()[:].tolist()
        mask = use(bc, positions)
        f = pd.DataFrame(
            {i: p["features/" + k].asstr()[:] for i, k in enumerate(["id", "name", "feature_type"])}
        )
        labels = check(f)
        assert tuple(p["shape"][:]) == (len(f), len(bc))
        a = p["data"][:]
        b = p["indices"][:]
        j = p["indptr"][:]
        assert (
            a.dtype.kind in "ui"
            and len(a) == len(b) == j[-1]
            and j[0] == 0
            and (np.diff(j) >= 0).all()
            and len(j) == len(bc) + 1
            and b.min() >= 0
            and b.max() < len(f)
        )
        keep = np.repeat(mask, np.diff(j).astype("i8"))
        val = np.bincount(b[keep], a[keep], minlength=len(f))
        assert val.sum() > 0
    publish(
        r,
        labels,
        val,
        "Spatial gene totals",
        "Gene counts summed over in-tissue spots",
        "Filtered 10x HDF5 count matrix. Barcode join to tissue positions. One count total per gene, without library normalization.",
        spots=int(mask.sum()),
        barcodes=len(bc),
        counts=int(val.sum()),
    )


def single(d):
    r = SimpleNamespace(**d)
    try:
        if r.ext in ["zip", "tar"]:
            with tempfile.TemporaryDirectory(dir=D) as tmp:
                path = Path(tmp) / "matrix.mtx.gz"
                files = {}

                def add(k, raw):
                    basename = k.split("/")[-1]
                    if basename in ["tissue_positions_list.csv", "tissue_positions.csv"]:
                        files["pos"] = raw.decode()
                    if basename == "matrix.mtx.gz":
                        path.write_bytes(raw)
                    if basename in ["features.tsv.gz", "barcodes.tsv.gz"]:
                        files[basename.split(".")[0]] = gzip.decompress(raw).decode()
                    if basename == "filtered_feature_bc_matrix.h5":
                        files["h5"] = raw

                if r.ext == "zip":
                    with zipfile.ZipFile(r.path) as z:
                        for k in z.namelist():
                            if (
                                k.endswith(
                                    (
                                        "tissue_positions_list.csv",
                                        "tissue_positions.csv",
                                        "filtered_feature_bc_matrix.h5",
                                    )
                                )
                                or "raw_feature_bc_matrix/" in k
                                and k.endswith(".gz")
                            ):
                                add(k, z.read(k))
                else:
                    with tarfile.open(r.path, "r|gz") as tar:
                        for entry in tar:
                            if entry.isfile() and entry.name.endswith(
                                (
                                    "tissue_positions_list.csv",
                                    "tissue_positions.csv",
                                    "filtered_feature_bc_matrix.h5",
                                )
                            ):
                                add(entry.name, tar.extractfile(entry).read())
                if "h5" in files:
                    return h5(r, files["h5"], files["pos"])
                return mtx(r, files["features"], files["barcodes"], files["pos"], path)
        q = df[df.idx == r.idx].set_index("name").path.to_dict()
        if r.ext == "h5":
            pre = r.name.split("filtered_feature_bc_matrix.h5")[0]
            pos = text(q[pre + "spatial_tissue_positions.csv"])
            return h5(r, gzip.open(r.path, "rb").read(), pos)
        pre = r.name[: -len("matrix.mtx.gz")]
        site = pre.removeprefix("ST_") if r.idx == 1769 else pre
        pos = next(
            (
                k
                for k in q
                if k
                in [
                    site + "tissue_positions_list.csv.gz",
                    site + "tissue_positions_list.csv",
                    site + "tissue_positions.csv.gz",
                ]
            ),
            None,
        )
        if pos is None:
            return
        return mtx(
            r,
            text(q[pre + "features.tsv.gz"]),
            text(q[pre + "barcodes.tsv.gz"]),
            text(q[pos]),
            r.path,
        )
    except Exception as e:
        print("SKIP", r.idx, r.name, type(e).__name__, str(e)[:120], flush=True)


if __name__ == "__main__":
    items = df[
        (
            df.idx.isin([1718, 1764, 1769, 1774])
            & ((df.idx != 1769) | df.name.str.startswith("ST_"))
            & df.ext.eq("mtx")
        )
        | (df.idx.isin([1697, 1700, 1741]) & df.ext.isin(["zip", "tar"]))
        | (df.idx.eq(1770) & df.ext.eq("h5"))
    ]
    assert not items.assay.isin(["sc/snRNA", "CITE / AbSeq"]).any()
    with Pool(6) as pool:
        pool.map(
            single,
            items.sort_values("expected_bytes", ascending=False).to_dict("records"),
            chunksize=1,
        )
