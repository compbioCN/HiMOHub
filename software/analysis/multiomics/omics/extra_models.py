"""Project-specific assay models and descriptive profiles. Run from the multiomics setup with python3 -B omics/extra_models.py."""

from independent import A, P, save, index, bh
from pathlib import Path
import numpy as np, pandas as pd, json, sqlite3, gzip, os, sys
from scipy import stats

d = A / "assay_comparisons"
sp = d / "spatial"
e = d / "extended/tables"
v = A / "program_discovery"
reg = json.loads((P.parent / "portal/explorer/registry.json").read_text())
ids = {(r["project"], r["assay"]): r for r in reg["rows"]}
results = []


def record(project, assay, label, site, method, unit, features, display="", **extra):
    ref = ids.get((project, assay))
    if not ref:
        return
    x = features.copy()
    if display:
        assert display in x
        x = x.sort_values(display, ascending=False, kind="stable")
        x["p"] = np.nan
    else:
        assert {"effect", "p", "q"} <= set(x)
    m = dict(
        project=project,
        assay=assay,
        name=label,
        site=site,
        disease="|".join(ref["codes"]),
        method=method,
        unit=unit,
        descriptive=bool(display),
        display=display,
        **extra,
    )
    key = (
        "extra"
        + str(ref["idx"])
        + "_"
        + str(1 + sum(r["project"] == project and r["assay"] == assay for r in results))
    )
    entry = save(key, x, m)
    if entry:
        results.append(entry)


def cite():
    pc = "GEO/GSE345981"
    ass = "CITE / AbSeq"
    raw = pd.read_table(v / "clinical/derived/CITE_counts.tsv.gz")
    assert len(raw) == 60213
    raw = raw.reset_index(drop=True)
    ch = list(raw.columns[raw.columns.get_loc("CD45RA") :])
    assert len(ch) == 42
    value = np.log1p(raw[ch].to_numpy())
    value -= value.mean(1, keepdims=True)
    a = pd.DataFrame(value, columns=ch).drop(columns="mIgG1")
    a[["major", "cluster", "library"]] = raw[["major", "cluster", "library"]]
    y = pd.read_table(v / "clinical/derived/cite_summary.tsv")
    symbols = y.set_index("antibody").gene.to_dict()
    used = [u for u in ch if u != "mIgG1"]
    T = "T"
    comps = [
        ("CD8 vs CD4", ["T.05", "T.07", "T.10"], ["T.01", "T.04", "T.09", "T.16"]),
        ("T.07 vs T.05", ["T.07"], ["T.05"]),
        ("T.09 vs T.04", ["T.09"], ["T.04"]),
        ("T.04 vs T.03", ["T.04"], ["T.03"]),
    ]
    for text, pos, neg in comps:
        out = []
        for tags in [pos, neg]:
            sub = a[a.cluster.isin(tags)]
            z = sub.groupby("library")[used].mean()
            out.append(z.loc[sub.groupby("library").size() >= 10])
        t1, t2 = out
        keep = t1.index.intersection(t2.index)
        x = t1.loc[keep] - t2.loc[keep]
        assert len(x) >= 3
        test = stats.ttest_1samp(x, 0)
        lo, hi = test.confidence_interval()
        df = pd.DataFrame(
            dict(
                feature=used,
                gene=[symbols.get(k, "") for k in used],
                effect=x.mean().values,
                lo=lo,
                hi=hi,
                p=test.pvalue,
                q=bh(test.pvalue),
                libraries=len(x),
            )
        )
        record(
            pc,
            ass,
            "Surface proteins · " + text,
            "T cells",
            "Paired t test on library means of cell-centered log1p antibody counts. RNA-defined groups with ≥10 cells each. Within-panel BH.",
            "library pair",
            df,
            case=len(x),
            ref=len(x),
            scale="difference in centered log1p",
        )
    out = (
        y.groupby(["lineage", "antibody", "gene"])
        .agg(
            libraries=("library", "size"),
            cells=("cells", "sum"),
            mean_clr=("mean_clr", "mean"),
            RNA_positive=("RNA_positive", "mean"),
            gt_isotype=("gt_isotype", "mean"),
        )
        .reset_index()
    )
    out.insert(0, "feature", out.lineage + " · " + out.antibody)
    record(
        pc,
        ass,
        "Paired protein and RNA by lineage",
        "Immune cells",
        "Equal-weight library averages within each lineage with ≥20 cells. RNA positivity and antibody signal above isotype are fractions.",
        "lineage",
        out,
        "mean_clr",
    )


def chip():
    df = pd.read_table(v / "spatial_reg/data/chip_tests.tsv.gz").rename(
        columns={"interval": "feature", "symbol": "gene"}
    )
    for mark, z in df.groupby("mark"):
        z = z[["feature", "gene", "chr", "mid", "distance", "effect", "lo", "hi", "p", "q"]]
        record(
            "GEO/GSE294235",
            "ChIP",
            mark + " · rheumatoid arthritis vs control",
            "Circulating CD14+ monocytes",
            "K1 stratum. Welch test of distinct intervals and within-mark BH. Gene labels use the nearest transcription start site.",
            "sample",
            z,
            case=int(df[df.mark == mark].n1.iloc[0]),
            ref=int(df[df.mark == mark].n0.iloc[0]),
            scale="asinh intensity / ln(2)",
        )


def rep():
    df = pd.read_table(e / "repertoire_libraries.tsv")
    for p, z in df.groupby("project"):
        z = z.copy()
        z.insert(0, "feature", z.file.str.split("_").str[0] + " · " + z.chain)
        record(
            p,
            "TCR / BCR",
            "Repertoire diversity by library",
            "Receptor libraries",
            "Observed clonotype richness and Shannon entropy. Depth and rarefied richness are library descriptors.",
            "library",
            z[
                [
                    "feature",
                    "chain",
                    "unit",
                    "depth",
                    "richness",
                    "shannon",
                    "rich30",
                    "rich100",
                    "rich1000",
                ]
            ],
            "richness",
        )


def microbes():
    for src, p, j in [
        ("ERP009546", "ENA/PRJEB8463", "Gut"),
        ("SRP073159", "ENA/PRJNA316126", "Respiratory"),
    ]:
        for path in sorted(e.glob(src + "_taxonomy_abundances_SSU*.npz")):
            u = np.load(path, allow_pickle=False)
            x = u["counts"]
            x = x[x.sum(1) > 0]
            y = x / x.sum(1)[:, None] * 100
            z = pd.DataFrame(
                dict(
                    feature=u["taxa"],
                    mean_percent=y.mean(0),
                    median_percent=np.median(y, axis=0),
                    samples_present=(x > 0).sum(0),
                    samples=len(y),
                )
            )
            record(
                p,
                "16S",
                "SSU profile · " + str(len(y)) + " runs",
                j,
                "Each run contributes equally. Values use assigned SSU counts divided by the run total, including unclassified entries.",
                "run",
                z,
                "mean_percent",
            )


def regions():
    for p, z in pd.read_table(sp / "moran.tsv").groupby("project"):
        k = z[["signature", "gsm", "genes", "spots", "edges", "moran_I"]].copy()
        k.insert(0, "feature", k.signature + " · " + k.gsm)
        record(
            p,
            "Spatial RNA",
            "Spatial autocorrelation by section",
            "Tissue sections",
            "Moran I for log-normalized marker sums on the first-neighbor lattice using mapped tissue spots.",
            "section",
            k,
            "moran_I",
        )
    for p, z in pd.read_table(sp / "xenium_neighbors.tsv").groupby("project"):
        k = z[
            [
                "region",
                "center",
                "target",
                "n_center",
                "n_target",
                "median_native_distance",
                "within25",
                "within50",
            ]
        ].copy()
        k.insert(0, "feature", k.center + " → " + k.target + " · " + k.region)
        record(
            p,
            "Spatial RNA",
            "Nearest neighbors by region",
            "Xenium regions",
            "Mutually exclusive marker sets. T and B lymphocytes, M myeloid, F fibroblast and E epithelial. Distances in source coordinates. Within25 and within50 give fractions.",
            "region",
            k,
            "within25",
        )


def section(r):
    import h5py, csv, io
    from scipy.io import mmread
    import scipy.io._fast_matrix_market as fm
    from scipy.sparse import csc_matrix

    fm.PARALLELISM = 1
    a = paths[r.file_id]
    file = a["name"]
    item = by[r.project]

    def raw(path):
        return gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")

    def source(key):
        matches = [i["original_path"] for i in item if r.gsm in i["name"] and key in i["name"]]
        assert len(matches) == 1, (r.gsm, key, matches)
        return matches[0]

    if file.endswith(".h5"):
        with h5py.File(a["original_path"]) as f:
            m = f["matrix"]
            sym = m["features/name"].asstr()[:]
            ids = m["barcodes"].asstr()[:]
            y = csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
    else:
        with raw(source("barcodes")) as f:
            ids = [x.decode().strip() for x in f]
        with raw(source("features.tsv")) as f:
            sym = [x.decode().strip().split(chr(9))[1] for x in f]
        with raw(a["original_path"]) as f:
            y = mmread(f, spmatrix=True).tocsc()
    assert y.shape == (len(sym), len(ids))
    n = y.sum(0).A1
    mask = (n >= 500) & (np.diff(y.indptr) >= 200)
    if r.project.endswith(("313006", "306881", "264334", "306374", "291389")):
        mask = n >= 10
    pos = [
        i["original_path"]
        for i in item
        if r.gsm in i["name"] and "tissue_positions" in i["name"] and ".csv" in i["name"]
    ]
    if pos:
        with raw(pos[0]) as f:
            t = {u[0]: u[1] == "1" for u in csv.reader(io.TextIOWrapper(f))}
        mask &= np.array([t[key] for key in ids])
    assert (
        int(mask.sum()) == r.retained and int(n[mask].sum()) == r.counts and len(sym) == r.genes
    ), (r.gsm, "QC")
    z = y[:, mask].sum(1).A1.astype("float64")
    return pd.Series(z, index=sym).groupby(level=0).sum() * 1e6 / r.counts


def spatial_profile():
    from multiprocessing import get_context
    from types import SimpleNamespace

    t = pd.read_table(sp / "spots_qc.tsv")
    global paths, by
    conn = sqlite3.connect(
        "file:" + str(A / "source_registry/source_registry.sqlite") + "?mode=ro&immutable=1", uri=True
    )
    conn.row_factory = sqlite3.Row
    by = {p: [] for p in t.project.unique()}
    for y in conn.execute(
        "select distinct project,file_id,name,original_path from v_project_files where modality like '%空间%' or modality like '%病理%'"
    ):
        if y["project"] in by:
            by[y["project"]].append(dict(y))
    conn.close()
    paths = {r["file_id"]: r for v in by.values() for r in v}
    with get_context("fork").Pool(4) as pool:
        for p, g in t.groupby("project"):
            if p.endswith(("252545", "318039")):
                continue
            try:
                data = pool.map(section, [SimpleNamespace(**r) for r in g.to_dict("records")])
                a = pd.concat(data, axis=1)
                a.columns = g.gsm.to_list()
                z = pd.DataFrame(
                    dict(gene=a.index, mean_cpm=a.mean(1), sections=a.notna().sum(1), **dict(a))
                )
                z = z.loc[z.mean_cpm > 0]
                print(p, len(data), len(z), flush=True)
                record(
                    p,
                    "Spatial RNA",
                    "Expression by section",
                    "Spatial profiles",
                    "Sum over positions meeting study QC, CPM within each section and unweighted mean across sections. Only features with positive counts shown.",
                    "section",
                    z,
                    "mean_cpm",
                )
            except Exception as exc:
                print("Not linked", p, type(exc), str(exc)[:160], flush=True)


def csp_block(inp):
    from scipy.io import mmread
    import scipy.io._fast_matrix_market as fm

    fm.PARALLELISM = 1
    key, ff, w, lanes = inp

    def read(s):
        with gzip.open(ff[s], "rt") as f:
            return [r.strip().split("\t")[0] for r in f]

    gex = pd.Index([i.removesuffix("-1") for i in read("GEX_barcodes.tsv.gz")])
    csp = pd.Index(read("CSP_barcodes.tsv.gz"))
    assert gex.is_unique and csp.is_unique
    take = csp.get_indexer(gex[w])
    ok = take >= 0
    assert ok.sum() >= 0.65 * len(take), (key, ok.sum(), len(take))
    features = read("CSP_features.tsv.gz")
    with gzip.open(ff["CSP_matrix.mtx.gz"]) as f:
        x = mmread(f, spmatrix=True).tocsc()
    assert x.shape == (len(features), len(csp))
    good = np.array([not t.lower().startswith(("hto", "unmapped")) for t in features])
    features = np.array(features)[good]
    v = x[:, take[ok]].T.toarray()[:, good]
    hit = v.sum(1) >= 100
    z = np.log1p(v[hit])
    z -= z.mean(1, keepdims=True)
    t = pd.DataFrame(z, columns=features)
    t["lineage"] = lanes[ok][hit]
    n = t.groupby("lineage").size()
    m = t.groupby("lineage").mean().loc[n >= 20]
    return m.assign(n=n)


def csp():
    import h5py, re
    from multiprocessing import get_context

    project = "GEO/GSE354519"
    c = sqlite3.connect(
        "file:" + str(A / "source_registry/source_registry.sqlite") + "?mode=ro&immutable=1", uri=True
    )
    ff = {}
    g = {}
    for fid, name, path in c.execute(
        "select distinct file_id,name,original_path from v_project_files where project='GEO/GSE354519'"
    ):
        match = re.fullmatch("GSM[0-9]+_(.+?)_((?:CSP|GEX)_.+)", name)
        if not match:
            continue
        k, tag = match.groups()
        if tag == "GEX_matrix.mtx.gz":
            g[fid] = k
        assert tag not in ff.setdefault(k, {})
        ff[k][tag] = path
    c.close()
    root = A / "reference_atlas"
    rows = np.load(root / "release/analysis_rows.npy", mmap_mode="r")
    units = pd.read_table(root / "release/units.tsv")
    inputs = []
    with h5py.File(root / "release/HiMOHub.h5ad") as h:
        ct = h["obs/lineage"]
        L = ct["categories"].asstr()[:]
        for u in units[units.project == project].itertuples():
            k = g[u.file_id]
            if "CSP_matrix.mtx.gz" not in ff[k]:
                continue
            lo, hi = rows.searchsorted([u.start, u.stop])
            sel = rows[lo:hi] - u.start
            if not len(sel):
                continue
            lab = ct["codes"][u.start : u.stop][sel]
            assert lab.min() >= 0
            r = pd.read_table((root / u.matrix).parent / "obs.tsv.gz")
            assert len(r) == u.stop - u.start
            inputs.append((k, ff[k], r.row.values[sel], L[lab]))
    with get_context("fork").Pool(3) as pool:
        sets = pool.map(csp_block, inputs)
    frames = pd.concat(sets)
    data = []
    c14 = sorted(m for m in frames.columns if m.startswith("CD14-"))
    for lab, vv in frames.groupby(level=0):
        n = vv.pop("n").values
        for mark, t in vv.items():
            which = t.notna().values
            label = (
                mark.rsplit("-", 1)[0]
                if mark not in c14
                else "CD14, channel " + str(c14.index(mark) + 1)
            )
            if which.any():
                data.append(
                    [
                        str(lab) + " · " + label,
                        lab,
                        label,
                        int(which.sum()),
                        int(n[which].sum()),
                        t.mean(),
                        t.median(),
                    ]
                )
    z = pd.DataFrame(
        data,
        columns=["feature", "lineage", "marker", "libraries", "cells", "mean_clr", "median_clr"],
    )
    print(len(inputs), "CSP libraries", len(z), "rows", flush=True)
    record(
        project,
        "CITE / AbSeq",
        "Surface protein abundance by lineage",
        "CSP libraries",
        "Match RNA and CSP by specimen and unique barcodes among named atlas cells. At least 100 antibody counts per cell and 20 cells per lineage per library. Each library contributes equally.",
        "lineage",
        z,
        "mean_clr",
    )


def main():
    cite()
    chip()
    rep()
    microbes()
    regions()
    spatial_profile()
    csp()
    index("extra", results)


if __name__ == "__main__":
    main()
