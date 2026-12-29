"""Descriptive profiles for preprocessed human expression matrices lacking eligible contrasts.
Run with the multi-omics Python dependencies. Never export sample, donor, arm or specimen identifiers.
"""

from profiles_base14 import *
from independent import index, save
import csv, gzip, warnings, os, io, re, time, sys, tempfile
from multiprocessing import get_context

warnings.filterwarnings("ignore", category=RuntimeWarning)
meta = {int(x["idx"]): x for x in reg["rows"]}


def dictionary14():
    ref = read(A / "discovery_cohort/design/gene_reference.tsv")
    q = ref[(ref.Symbol != "") & ~ref.Symbol.duplicated(keep=False)]
    g = lambda k: dict(zip(q[k], q.Symbol)) | {"": ""}
    names = {}
    for key in ["GeneID", "EnsemblGeneID"]:
        sub = ref.loc[
            ~ref[key].duplicated(keep=False) & ref[key].ne("") & ref.Symbol.isin(q.Symbol)
        ]
        names[key] = dict(zip(sub[key], sub.Symbol))
    names["Symbol"] = {s: s for s in q.Symbol}
    x = read(A / "study_harmonization/bulk/array_map.tsv.gz")
    y = read(A / "discovery_cohort/annotation/array_map.tsv.gz")
    z = pd.concat(
        [x, y[y.status == "unique"].rename(columns={"probe_id": "feature"}).drop(columns="status")],
        ignore_index=True,
    )
    z = z[(z.symbol != "") & (z.feature != "")].drop_duplicates()
    z = z[~z.duplicated(["platform", "feature"], keep=False)]
    names.update({k: dict(zip(v.feature, v.symbol)) for k, v in z.groupby("platform")})
    return names


def summarize(mat, feature, annot):
    assert mat.ndim == 2 and len(mat) == len(feature)
    keep = np.isfinite(mat)
    assert np.all(np.isfinite(mat) | np.isnan(mat))
    n = keep.sum(1)
    if keep.all():
        std = mat.std(axis=1, ddof=1)
        avg = mat.mean(1)
        q = np.percentile(mat, [25, 50, 75], axis=1)
    else:
        std = np.nanstd(mat, axis=1, ddof=1)
        avg = np.nanmean(mat, axis=1)
        q = np.empty((3, len(n)))
        for k in np.unique(n):
            mask = n == k
            if not k:
                q[:, mask] = np.nan
                continue
            a = mat[mask]
            a = a[keep[mask]].reshape((-1, int(k)))
            q[:, mask] = np.percentile(a, [25, 50, 75], axis=1)
    x = pd.DataFrame(
        dict(feature=feature, gene=annot, samples=n, mean=avg, median=q[1], sd=std, iqr=q[2] - q[0])
    )
    return x[x.samples > 0]


def publish(r, x, platform, count, scale, label, source):
    x = x.sort_values("mean", ascending=False, kind="stable")
    if x.empty or count < 2:
        raise ValueError("no_data")
    assert x.feature.is_unique
    assert all(
        re.match(r"^[^\s=@+][^\t\r\n@]{0,150}$", s)
        and not re.match("(?i)^(GSM[0-9]+|[ESD]RR[0-9]+|donor[ _-]?[0-9]+|patient[ _-]?[0-9]+)$", s)
        for s in x.feature
    )
    x["p"] = np.nan
    n = int(r.idx)
    item = dict(
        project=r.project,
        assay=r.assay,
        site="All samples",
        disease="|".join(meta[n]["codes"]),
        name=label + " · " + str(count) + " samples",
        unit="sample",
        samples=count,
        descriptive=True,
        display="mean",
        scale=scale,
        platform=platform,
        source_file_id=r.file_id,
        mapped=int(x.gene.ne("").sum()),
        method=source
        + ". Summary across sample columns on the deposited scale. SD uses n − 1. Missing values are omitted. Repeated samples may share a donor. No group comparison.",
    )
    k = "pr" + str(n) + "_" + r.file_id[:12]
    return save(k, x, item)


def std_file(r):
    series = "series_matrix" in r.name
    assert os.stat(r.path).st_size == r.expected_bytes
    with gzip.open(r.path, "rb") as fh:
        if series:
            lines = {}
            for ln in fh:
                if ln.startswith(b"!series_matrix_table_begin"):
                    break
                if ln.startswith(
                    (
                        b"!Sample_geo_accession\t",
                        b"!Sample_organism_ch1\t",
                        b"!Sample_platform_id\t",
                    )
                ):
                    row = ln.decode().strip().replace('"', "").split("\t")
                    lines[row[0]] = row[1:]
            else:
                raise ValueError("no_table")
            org = lines["!Sample_organism_ch1"]
            ids = lines["!Sample_geo_accession"]
            tech = set(lines["!Sample_platform_id"])
            if "GPL13534" in tech:
                raise ValueError("methylation_not_expression")
            if len(tech) != 1:
                raise ValueError("mixed_platform")
            plat = next(iter(tech))
            assert re.fullmatch("GPL[0-9]+", plat)
            human = [sid for sid, o in zip(ids, org) if o.lower() == "homo sapiens"]
            assert len(org) == len(ids)
        else:
            plat = "NCBI"
        header = next(fh).decode().strip().replace('"', "").split("\t")
        hs = header[1:]
        assert len(hs) == len(set(hs)) and all(re.fullmatch(r"GSM[0-9]+", v) for v in hs)
        if series:
            assert header[0] == "ID_REF" and set(ids) == set(hs)
            take = ["ID_REF"] + human
        else:
            assert header[0] == "GeneID"
            take = header
        if len(take) < 3:
            raise ValueError("few_samples")
        t = pd.read_csv(
            fh,
            sep="\t",
            header=None,
            names=header,
            comment="!",
            usecols=take,
            dtype={header[0]: str},
            na_values=["null", "NULL", "NaN", "nan", "NA", "N/A", "-", "na", "n/a", "Inf."],
            low_memory=False,
        )
        if t.empty:
            raise ValueError("no_table")
        assert isinstance(t.index, pd.RangeIndex)
        idcol = t.iloc[:, 0].fillna("").str.strip()
        x = t.iloc[:, 1:].to_numpy(dtype=float)
        assert len(x) == len(idcol) and x.shape[1] == len(take) - 1
        ok = len(idcol)
        mask = (idcol != "") & ~idcol.duplicated(keep=False)
        if mask.mean() < 0.95:
            raise ValueError("duplicate_features")
        z = idcol[mask].values
        ann = maps.get(plat if series else "GeneID", {})
        y = summarize(x[mask], z, [ann.get(i, "") for i in z])
        if not series:
            assert np.all(x >= 0) and np.all(x == np.floor(x))
            return publish(
                r,
                y,
                "NCBI",
                len(hs),
                "NCBI raw gene counts",
                "NCBI gene counts",
                "Human GRCh38 RNA-seq gene count matrix",
            )
        info = "GEO ID_REF probes on " + plat
        if ann:
            info += ". Platform-specific unambiguous gene assignments"
        return publish(
            r,
            y,
            plat,
            len(human),
            "GEO series matrix values, original units",
            plat + " expression",
            info,
        )


def handle(row):
    r = type("Input", (), row)
    try:
        return (r.idx, r.file_id, std_file(r), "ok")
    except Exception as e:
        extra = (
            str(e)
            if str(e)
            in [
                "few_samples",
                "duplicate_features",
                "no_table",
                "methylation_not_expression",
                "mixed_platform",
                "no_data",
            ]
            else str(e.__traceback__.tb_next.tb_lineno)
        )
        return (r.idx, r.file_id, None, type(e).__name__ + "_" + extra)


def batch(df, worker, k):
    L = []
    T = []
    with get_context("fork").Pool(14, maxtasksperchild=40) as pool:
        for i, (idx, fid, item, status) in enumerate(
            pool.imap_unordered(
                worker, df.sort_values("expected_bytes", ascending=False).to_dict("records")
            )
        ):
            T.append([idx, fid, status])
            L.append(item)
            if i % 30 == 0:
                print(i, len(df), time.strftime("%X"), sum(v is not None for v in L), flush=True)
    pd.DataFrame(T, columns=["idx", "file_id", "result"]).sort_values(["idx", "file_id"]).to_csv(
        P / ("profiles_" + k + "_status.tsv"), sep="\t", index=False
    )
    items = sorted([u for u in L if u], key=lambda x: x["key"])
    (P / ("profiles_" + k + ".json")).write_text(
        json.dumps(items, ensure_ascii=False, allow_nan=False)
    )
    return items


def finish():
    L = [v for n in sorted(P.glob("profiles_*.json")) for v in json.loads(n.read_text())]
    assert len(set(x["key"] for x in L)) == len(L)
    index("profiles", L)


if __name__ == "__main__":
    maps = dictionary14()
    g = f[
        (f.category == "result")
        & f.name.str.contains("series_matrix|raw_counts_GRCh38.*NCBI.tsv.gz", case=False)
    ]
    g = g[~((g.project == "GEO/GSE89081") & (g.assay == "Targeted RNA"))]
    batch(g, handle, "standard")
    finish()
