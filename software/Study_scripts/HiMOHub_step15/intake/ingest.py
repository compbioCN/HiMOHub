from inventory import *
import gzip, io, csv, json, warnings, traceback, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

for d in ["out", "record", "detail"]:
    (here / d).mkdir(exist_ok=True)


def savejs(path, obj):
    t = path.with_suffix(".tmp")
    t.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False))
    t.replace(path)


def accept(
    r,
    features,
    x,
    kind="Feature means",
    method="Submitted matrix with original units",
    note="",
    score_scalar=False,
):
    x = np.asarray(x, dtype="float64")
    if x.ndim == 1:
        x = x[:, None]
    assert len(features) == x.shape[0] and x.shape[1] > 0
    features = pd.Series(np.asarray(features), dtype="string").fillna("").str.strip().str.strip('"')
    if features.str.startswith("ENSMUSG").mean() > 0.25:
        raise ValueError("nonhuman Ensembl features")
    valid = (
        (features != "")
        & ~features.str.contains(
            r"^(?:null|nan|na|id_ref|feature|gene|ID|gene_name|gene_id|row|target|N_unmapped|N_multimapping|N_noFeature|N_ambiguous|alignment_not_unique|unmapped|no_feature|ambiguous|too_low_aQual)$|^__|^!",
            case=False,
        )
        & (features.str.len() <= 220)
    )
    x[~np.isfinite(x)] = np.nan
    valid &= np.any(np.isfinite(x), axis=1)
    if valid.sum() < 3:
        raise ValueError("fewer than 3 measured features")
    genes = features[valid].to_numpy(dtype=str)
    y = x[valid.to_numpy()]
    if np.nanmax(y) == np.nanmin(y):
        raise ValueError("constant values")
    s = np.nanmean(y, axis=1)
    lo = np.nanmin(y, axis=1)
    hi = np.nanmax(y, axis=1)
    n = np.isfinite(y).sum(1)
    var = np.nanstd(y, axis=1)
    if (
        np.percentile(n, 90) < 0.05 * x.shape[1]
        and x.shape[1] > 15
        and r.assay not in ("Proteomics", "Metabolomics")
    ):
        raise ValueError("sparse ambiguous columns")
    order = np.argsort(-(np.abs(s) if score_scalar else s))[:8]
    top = ", ".join(genes[i] + " (" + format(s[i], ".4g") + ")" for i in order[:3])
    key = f"{r.idx}_{r.file_id[:16]}"
    np.savez_compressed(
        here / "detail" / (key + ".npz"),
        feature=genes,
        n=n.astype("int32"),
        mean=s,
        minimum=lo,
        maximum=hi,
        sd_population=var,
    )
    obj = dict(
        idx=int(r.idx),
        assay=r.assay,
        project=r.project,
        source=r.name,
        kind=kind,
        features=int(y.shape[0]),
        columns=int(y.shape[1]),
        top=top[:510],
        method=method,
        selection=note,
        observed=int(n.sum()),
        file_id=r.file_id,
        key=key,
    )
    savejs(here / "record" / (key + ".json"), obj)
    return obj


def num(d):
    return d.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float, na_value=np.nan)


plain = {
    382,
    383,
    389,
    390,
    391,
    414,
    442,
    452,
    462,
    498,
    501,
    514,
    533,
    535,
    539,
    547,
    560,
    576,
    580,
    598,
    608,
    621,
    626,
    632,
    635,
    636,
    637,
    638,
    644,
    652,
    653,
    655,
    656,
    669,
    681,
    682,
    685,
    686,
    687,
    692,
    696,
    698,
    706,
    716,
    719,
    728,
    734,
    737,
    747,
    748,
    756,
    758,
    759,
    760,
    761,
    767,
    818,
    1046,
    1471,
    1472,
    1473,
    1512,
    1515,
    1520,
    1537,
    1542,
    1558,
    1560,
    1562,
    1584,
    1590,
    1608,
    1610,
    1618,
    1642,
    1684,
    1685,
    1688,
    1696,
    1714,
    1715,
    1721,
    1729,
    1759,
    1782,
    1783,
    1786,
    1790,
}
start = {
    388: 8,
    436: 1,
    453: 6,
    493: 7,
    541: 2,
    550: 6,
    553: 2,
    559: 4,
    569: 11,
    640: 3,
    651: 16,
    661: 15,
    691: 4,
    766: 2,
    1147: 3,
    1530: 2,
    1567: 6,
    1599: 7,
    1604: 4,
    1605: 6,
    1609: 6,
    1620: 7,
    1644: 2,
    1666: 7,
    1735: 4,
    1777: 2,
    1779: 5,
    1784: 3,
    3125: 18,
}
ranges = {
    478: (3, 9),
    503: (2, 8),
    508: (1, 7),
    578: (1, 7),
    645: (6, 7),
    647: (3, 4),
    666: (5, 6),
    754: (1, 2),
    763: (1, 2),
    765: (1, 2),
    975: (1, 2),
    1510: (5, 6),
    1513: (0, 1),
    1541: (6, 7),
    1546: (4, 5),
    1565: (9, 17),
    1569: (2, 3),
    1582: (3, 4),
    1586: (3, 4),
}
by_header = {
    476: r"count$",
    563: r"_count$",
    566: r"_count$",
    721: r"_count$",
    757: r"AVG_Signal$",
    917: r"^Sample[^.]*$",
    1521: r"^ZYFR",
    1525: r"RPM",
    1551: r"^exp_",
    1585: r"^fpkm_",
    1801: r"^/data",
    1810: r"^Intensity ",
    1815: r"PG.Quantity$",
}
effects = {660: 1, 727: 6, 1449: 3, 1564: 6}
idcol = {569: 1, 1510: 3, 1513: 1, 1582: 2, 1586: 2, 1644: 1, 1784: 2, 1815: 1, 3125: 4}
skipheader = {382, 414, 442, 452, 560, 632, 653, 716, 737, 747, 748, 1560}


def recipe(r, cols):
    i = r.idx
    f = idcol.get(i, 0)
    kind = "Per-feature means"
    if i in plain:
        keep = list(range(1, len(cols)))
    elif i in ranges:
        keep = list(range(*ranges[i]))
    elif i in start:
        keep = list(range(start[i], len(cols)))
    elif i in by_header:
        keep = [j for j, k in enumerate(cols) if re.search(by_header[i], k, re.I)]
    elif i in effects:
        keep = [effects[i]]
        kind = "Reported log fold changes"
    else:
        raise ValueError("no curated profile")
    if i == 1801 and "Peptide" in " ".join(cols):
        raise ValueError("peptide-level matrix")
    if i == 566:
        f = 4
    if i == 725:
        f = 0
    if i == 476 and not keep:
        raise ValueError("mixed expression units")
    if i == 917 and not keep:
        keep = list(range(1, len(cols), 2))
    if i == 691:
        keep = [j for j, c in enumerate(cols) if "FPKM" in c]
    if i == 1449:
        f = 1
    if i == 1541:
        kind = "miRNA TPM values"
    if i in [647, 666, 1546]:
        kind = "TPM values"
    if i in [1684, 1685]:
        kind = "Mean submitted delta Ct"
    if i in [1721, 1729, 1735, 1714, 1715, 1759]:
        kind = "Spatial feature means"
    if i == 1815:
        kind = "Protein quantity means"
    if not keep:
        raise ValueError("no matching measurement columns")
    if i not in by_header and i not in effects:
        keep = [
            j
            for j in keep
            if not re.search(
                r"(^$|^unnamed:|p[._ -]?(val|adj)|_?fdr|gene[_ ]?(symbol|name|length|id)|^symbol$|\bchr|^strand|description|chromosome|taxonomy|logfc|location|detection|^alias$|^mean$|seq.name|^\d+\.\d+_quality)",
                cols[j],
                re.I,
            )
        ]
    if len(keep) == 0:
        raise ValueError("empty measurements")
    return f, keep, kind


def textprofile(r):
    f = r.path
    i = r.idx
    if i in [1046, 1768]:
        raise ValueError("Excluded assay or species conflict")
    if i in [443, 1576]:
        raise ValueError("mouse Ensembl accession")
    with (gzip.open if f.lower().endswith(".gz") else open)(f, "rb") as h:
        head = h.read(31500)
    enc = "utf-16" if head[:2] in [b"\xff\xfe", b"\xfe\xff"] else "utf-8-sig"
    lines = head.decode(enc, errors="ignore").splitlines()
    header = next(j for j, s in enumerate(lines) if s.strip() and not s.startswith(("!", "#")))
    if i in (569, 1565):
        header += 1
    h = lines[header]
    sep = "\t" if "\t" in h else ";" if h.count(";") > h.count(",") else "," if "," in h else r"\s+"
    skip = header + int(i not in skipheader)
    if i in (436, 759):
        skip += 1
    if sep == r"\s+":
        cols = h.split()
    else:
        cols = next(csv.reader([h], delimiter=sep))
    if i in skipheader:
        cols = [str(n) for n in range(len(cols))]
    if i in (455, 547, 576, 682, 1721):
        cols = ["id"] + cols
    if i in (1046, 1688, 1696, 1782, 1783, 1786, 1790) and not "ID_REF" in h:
        raise ValueError("missing series matrix header")
    fcol, keep, kind = recipe(r, cols)
    selected = sorted([fcol] + keep)
    fields = []
    arrays = []
    for frame in pd.read_csv(
        f,
        sep=sep,
        encoding=enc,
        encoding_errors="replace",
        header=None,
        skiprows=skip,
        usecols=selected,
        decimal="," if i == 498 else ".",
        dtype={fcol: "str"},
        chunksize=max(650, 1500000 // len(keep)),
        comment="!" if i in (1046, 1688, 1696, 1782, 1783, 1786, 1790) else None,
    ):
        fields.extend(frame[fcol].values.tolist())
        v = frame.loc[:, keep]
        x = (
            v.to_numpy(dtype=float, na_value=np.nan)
            if all(q.kind in "fui" for q in v.dtypes)
            else num(v)
        )
        arrays.append(x)
    x = np.vstack(arrays)
    note = (
        "Feature column "
        + str(fcol + 1)
        + ". Measurements "
        + (
            ",".join(str(j + 1) for j in keep)
            if len(keep) < 25
            else f"{len(keep)} selected columns, starting at {keep[0] + 1} and ending at {keep[-1] + 1}"
        )
        + "."
    )
    return accept(
        r,
        fields,
        x,
        kind,
        "Mean of finite values in selected measurement columns on the deposited scale. Column numbers are one-based. No group labels inferred."
        if i not in effects
        else "Deposited log fold changes, ranked by absolute magnitude.",
        note,
        i in effects,
    )


def job(r, func=textprofile):
    key = f"{r.idx}_{r.file_id[:16]}"
    if (here / "record" / (key + ".json")).exists():
        return
    try:
        out = func(r)
        print("OK", key, out["features"], out["columns"], out["top"][:75], flush=True)
    except Exception as e:
        print("SKIP", key, str(type(e)), str(e)[:110].replace("\n", " "), flush=True)


def merge():
    from publish import publish

    publish()


if __name__ == "__main__":
    if "merge" in sys.argv:
        merge()
        exit()
    d = files().query('category=="result" and not excluded')
    d = d[
        d.idx.isin(plain | set(ranges) | set(start) | set(by_header) | set(effects))
        & d.ext.isin("txt tsv tabular csv results sf processed_matrix tab".split())
    ]
    d = d.sort_values("expected_bytes", ascending=False)
    with ThreadPoolExecutor(5) as p:
        list(p.map(job, d[d.expected_bytes < 150000000].itertuples()))
    for r in d[d.expected_bytes >= 150000000].itertuples():
        job(r)
    merge()
