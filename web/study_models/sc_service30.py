"""Read-only HiMOHub per-project expression, cell metadata and marker tables.
Only named reference atlas cells/nuclei in project-local order are exposed. No raw cell identifiers.
"""

import csv, json, io, re, zipfile, math, sys
from pathlib import Path
from functools import lru_cache
import numpy as np

R46 = Path(__file__).resolve().parent / "release"
W = R46.parents[1] / "backend/sc30"


def donor46(i, previous):
    path = R46 / f"donor_{i}.npy"
    return np.load(path, allow_pickle=False) if path.is_file() else previous


H = W.parents[1] / "cellular_landscape"
if "perstudy.service" not in sys.modules:
    sys.path.insert(0, str(H))
from perstudy import service as base

GENES = base._GENES
MAX_FEATURES = np.load(W / "max_features.npy", mmap_mode="r")
GROUPS = ("lineage", "subtype", "local")
OUT = W / "stats"
AD = W / "h5ad"
with open(W / "coverage.tsv") as f:
    AUDIT = [
        {k: (v if k == "project" else float(v) if k == "seconds" else int(v)) for k, v in x.items()}
        for x in csv.DictReader(f, delimiter="\t")
    ]
with open(R46 / "qc_coverage.final.tsv") as f:
    for i, d in enumerate(csv.DictReader(f, delimiter="\t")):
        assert d["project"] == AUDIT[i]["project"]
        AUDIT[i].update(
            {
                k: float(d[k]) if d[k] else None
                for k in ("median_detected_genes", "median_mt_percent", "median_source_total")
            }
        )
        AUDIT[i].update(linked=int(d["linked"]), donor_codes=int(d["donor_codes"]))
with open(R46 / "clinical_final.tsv") as f:
    for i, d in enumerate(csv.DictReader(f, delimiter="\t")):
        assert d["project"] == AUDIT[i]["project"]
        AUDIT[i].update(
            {k: int(d[k]) for k in ("sample_profiles", "samples", "sex_profiles", "mt_missing")}
        )
        AUDIT[i]["median_mt_percent"] = (
            float(d["median_mt_percent"]) if d["median_mt_percent"] else None
        )
assert len(AUDIT) == 260 and sum(x["profiles"] for x in AUDIT) == 23_031_807
assert all(
    j == x["id"]
    and base._STUDIES[j]["n"] == x["profiles"]
    and base._STUDIES[j]["project"] == x["project"]
    for j, x in enumerate(AUDIT)
)


def _int(a, key, lo, hi, default=-1):
    try:
        i = int(a.get(key, default))
    except (TypeError, ValueError):
        raise ValueError("Invalid " + key) from None
    if not lo <= i <= hi:
        raise ValueError("Invalid " + key)
    return i


def _id(a):
    return _int(a, "id", 0, len(AUDIT) - 1)


def _ad_size(i):
    file = AD / f"{i}.h5ad"
    stamp = AD / f"{i}.ready"
    if (
        not stamp.is_file()
        or not file.is_file()
        or stamp.stat().st_mtime_ns < file.stat().st_mtime_ns
    ):
        return 0
    n = file.stat().st_size
    return n if str(n) == stamp.read_text() else 0


def h5ad_path(a):
    i = _id(a)
    if not _ad_size(i):
        raise ValueError("This H5AD has not passed the release checks yet.")
    return AD / f"{i}.h5ad"


def _row(i):
    size = _ad_size(i)
    return dict(
        AUDIT[i],
        markers_ready=(OUT / f"{i}.json").is_file(),
        h5ad_ready=bool(size),
        h5ad_bytes=size,
    )


def _status():
    rows = [_row(i) for i in range(len(AUDIT))]
    mark = [r["id"] for r in rows if r["markers_ready"]]
    ad = [r["id"] for r in rows if r["h5ad_ready"]]
    return dict(
        total=len(rows),
        profiles=sum(r["profiles"] for r in rows),
        markers=len(mark),
        h5ad=len(ad),
        marker_ids=mark,
        h5ad_ids=ad,
        rows=rows,
    )


@lru_cache(maxsize=40)
def _global(i):
    with np.load(base.path(i) / "genes.npz") as g:
        return g["measured"], g["detect"], g["sum"], g["variance"]


@lru_cache(maxsize=10)
def _arrays(i, group):
    with np.load(base.path(i) / (group + "_agg.npz")) as x:
        return x["n"], x["p"], x["s"]


def _marker(a):
    i = _id(a)
    group = a.get("group", "lineage")
    if group not in GROUPS:
        raise ValueError("Choose lineage, subtype or local.")
    labs = base.info(i)["fields"][group]
    index = _int(a, "index", 0, len(labs) - 1, 0)
    meta = dict(
        id=i,
        group=group,
        index=index,
        label=labs[index]["label"],
        project=AUDIT[i]["project"],
        group_size=labs[index]["n"],
    )
    if not (OUT / f"{i}.json").is_file():
        return dict(meta, ready=False, total=0, rows=[]), None, None
    z, lfc, lp, lq = np.load(OUT / f"{i}_{group}.npy", mmap_mode="r")[index].astype("d")
    count, positive, tot, var = _global(i)
    nmat, pmat, smat = _arrays(i, group)
    n = nmat[:, index]
    nr = count - n
    inside = pmat[:, index]
    outside = positive - inside
    mean = smat[:, index].astype("d") / np.maximum(1, n)
    # Directly summing the rest avoids subtracting two nearly equal float32 quantities.
    other = (smat.sum(axis=1, dtype="d") - smat[:, index]) / np.maximum(1, nr)
    pct = inside.astype("d") / np.maximum(1, n)
    pct2 = outside / np.maximum(1, nr)
    delta = mean - other
    score = delta * np.sqrt(np.where(delta >= 0, pct, pct2)) / np.sqrt(var + 0.02)
    multi = MAX_FEATURES[i] > 1
    lfc[multi] = np.nan
    arrays = dict(
        n=n,
        n_rest=nr,
        mean=mean,
        other=other,
        pct=pct * 100,
        pct_rest=pct2 * 100,
        delta=delta,
        log2fc=lfc,
        z=z,
        p=10.0 ** (-lp),
        q=10.0 ** (-lq),
        log10p=lp,
        log10q=lq,
        score=score,
        multi_feature=multi,
    )
    good = np.isfinite(z)
    meta.update(
        ready=True,
        tested=int(good.sum()),
        measured=int(np.sum(n > 0)),
        small_group=min(labs[index]["n"], AUDIT[i]["profiles"] - labs[index]["n"]) < 5,
    )
    direction = a.get("direction", "up")
    sort = a.get("sort", "score")
    if sort not in ("score", "q", "p", "delta", "log2fc", "pct", "z"):
        raise ValueError("Invalid sort field.")
    if direction == "up":
        good &= delta > 0
    elif direction == "down":
        good &= delta < 0
    elif direction != "all":
        raise ValueError("Invalid direction.")
    qmax = a.get("q", "")
    if qmax:
        qmax = float(qmax)
        if not 0 < qmax <= 1:
            raise ValueError("q must be between 0 and 1.")
        good &= lq >= -math.log10(qmax)
    raw = a.get("gene", "").strip()
    if len(raw) > 2000:
        raise ValueError("Gene filter is too long.")
    labels = [v.upper() for v in re.split("[,;\\s]+", raw) if v]
    if labels:
        if len(labels) == 1 and labels[0] not in base._GENEMAP:
            good &= np.fromiter((g.upper().startswith(labels[0]) for g in GENES), dtype=bool)
        else:
            selected = np.zeros(len(GENES), bool)
            selected[[base._GENEMAP[k] for k in labels if k in base._GENEMAP]] = True
            good &= selected
    selection = np.flatnonzero(good)
    if sort in ("q", "p"):
        metric = lp if sort == "p" else lq
    elif sort == "pct":
        metric = arrays["pct_rest" if direction == "down" else "pct"]
    elif direction == "all":
        metric = np.abs(arrays[sort])
    else:
        metric = arrays[sort] * (-1 if direction == "down" else 1)
    order = np.lexsort((-np.abs(score[selection]), -metric[selection]))
    chosen = selection[order]
    return dict(meta, total=len(chosen)), arrays, chosen


def _object(label, j, arrays):
    row = dict(gene=GENES[j], label=label)
    for key, x in arrays.items():
        if key in ("n", "n_rest"):
            row[key] = int(x[j])
        elif key == "multi_feature":
            row[key] = bool(x[j])
        elif not math.isfinite(x[j]):
            row[key] = None
        else:
            row[key] = float("%.8g" % x[j])
    return row


def query(params):
    if params.get("view") in ("donorinfo", "donormap"):
        return _donormap(params)
    if params.get("view") in ("bulk", "bulk_index", "bulk_genes"):
        import bulk_service30

        return bulk_service30.query(params)
    a = params
    view = a.get("view", "status")
    if view == "status":
        return _status()
    i = _id(a)
    if view == "info":
        return _row(i)
    if view == "genes":
        count, positive, *_ = _global(i)
        q = a.get("q", "").strip().upper()
        rows = [g for g, n in zip(GENES, count) if n > 0 and g.upper().startswith(q)]
        return dict(id=i, project=AUDIT[i]["project"], genes=rows, total=len(rows))
    if view == "markers":
        offset = _int(a, "offset", 0, 1000000000, 0)
        limit = _int(a, "limit", 1, 1000, 50)
        meta, arrays, jj = _marker(a)
        if not meta["ready"]:
            return meta
        return dict(
            meta,
            rows=[_object(meta["label"], j, arrays) for j in jj[offset : offset + limit]],
            offset=offset,
            limit=limit,
        )
    raise ValueError("Choose status, info, genes or markers.")


def _safe(v):
    if v is None:
        return ""
    s = str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")
    return "'" + s if s.startswith(("=", "+", "-", "@")) and isinstance(v, str) else s


def _line(seq):
    return "\t".join(_safe(x) for x in seq) + "\n"


def _mark_stream(meta, arrays, jj):
    yield _line(["gene", "label", *arrays]).encode()
    for start in range(0, len(jj), 512):
        lines = []
        for j in jj[start : start + 512]:
            row = _object(meta["label"], j, arrays)
            for key in ["p", "q"]:
                if row[key] == 0:
                    lg = row["log10" + key]
                    row[key] = f"{10.0 ** (math.ceil(lg) - lg):.6g}e-{math.ceil(lg)}"
            lines.append(_line(row.values()))
        yield "".join(lines).encode()


def _cell_stream(i, idx):
    fields = base.info(i)["fields"]
    keys = [
        "lineage",
        "subtype",
        "local",
        "tissue",
        "disease",
        "arm",
        "modality",
        "treatment",
        "inflammation",
    ]
    with np.load(base.path(i) / "layout.npz") as data:
        x = data["x"]
        y = data["y"]
        codes = [data[k] for k in keys]
    names = [[_safe(v["label"]) for v in fields[key]] for key in keys]
    units = base._UNITS[i]
    n = AUDIT[i]["profiles"]
    uu = np.repeat(np.arange(len(units), dtype="i4"), [k for _, _, k in units])
    unitlab = [f"U{k + 1:04d}" for k in range(len(units))]
    anchors = np.zeros(n, "u1")
    anchors[np.load(base.path(i) / "anchors.npy")] = 1
    with np.load(W / "qc" / f"{i}.npz") as qc:
        donor = donor46(i, qc["donor"])
        ref = qc["reference"]
        mt = qc["mt"]
        ng = qc["ng"]
        total = qc["total"]
    with np.load(W / "clinical_final" / f"{i}.npz") as clinical:
        sample = clinical["sample"]
        sex = clinical["sex"]
        mt = clinical["mt"]
    names_s = ["NA"] + [f"HIM{i:03d}-S{j + 1:05d}" for j in range(int(sample.max()))]
    names_x = ["NA", "Female", "Male"]
    names_d = ["NA"] + [f"HIM{i:03d}-D{j + 1:05d}" for j in range(AUDIT[i]["donor_codes"])]
    refs = [
        v if v and v != "unassigned" else "NA"
        for v in json.loads((W / "qc/labels.json").read_text())
    ]
    expr = base.values(i, idx) if idx else None
    yield _line(
        [
            "cell",
            "unit",
            "umap_1",
            "umap_2",
            "umap_landmark",
            *keys,
            "donor_group",
            "sample_group",
            "sex",
            "reference_class",
            "source_depth",
            "source_detected",
            "mt_percent",
            *[GENES[g] for g in idx],
        ]
    ).encode()
    for start in range(0, n, 4096):
        labels = [
            np.asarray(name, dtype=object)[z[start : start + 4096]] for name, z in zip(names, codes)
        ]
        lines = []
        for q, fields0 in enumerate(zip(*labels)):
            j = start + q
            val = (
                ""
                if expr is None
                else "".join(("\t%.9g" % v) if math.isfinite(v) else "\tNA" for v in expr[j])
            )
            mtval = "%.7g" % (float(mt[j]) * 100) if np.isfinite(mt[j]) else "NA"
            val = (
                f"\t{names_d[donor[j]]}\t{names_s[sample[j]]}\t{names_x[sex[j]]}\t{refs[ref[j]]}\t{total[j]:.9g}\t{ng[j]}\t{mtval}"
                + val
            )
            lines.append(
                f"HIM{i:03d}-C{j + 1:07d}\t{unitlab[uu[j]]}\t{x[j]:.9g}\t{y[j]:.9g}\t{anchors[j]}\t"
                + "\t".join(fields0)
                + val
                + "\n"
            )
        yield "".join(lines).encode()


def _read(f):
    with f.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            yield block


class _Pipe:
    def __init__(self):
        self.buffer = []

    def write(self, b):
        self.buffer.append(bytes(b))
        return len(b)

    def flush(self):
        pass

    def dump(self):
        data = b"".join(self.buffer)
        self.buffer.clear()
        return data


def _matrix(i):
    sink = _Pipe()
    name = "HiMOHub_" + str(i)
    with zipfile.ZipFile(sink, mode="w", compression=zipfile.ZIP_STORED, allowZip64=True) as z:
        z.writestr(
            name + "/README.txt",
            (W / "matrix.txt").read_text() + "\nProject " + AUDIT[i]["project"] + "\n",
        )
        z.writestr(name + "/genes.tsv", "gene\n" + "\n".join(GENES) + "\n")
        z.writestr(name + "/read_matrix.py", (W / "read_matrix.py").read_bytes())
        z.writestr(name + "/read_matrix.R", (W / "read_matrix.R").read_bytes())
        yield sink.dump()
        with z.open(name + "/cells.tsv", "w", force_zip64=True) as stream:
            for data in _cell_stream(i, []):
                stream.write(data)
                yield sink.dump()
        with z.open(name + "/n_source_features.tsv", "w", force_zip64=True) as stream:
            stream.write(("unit\t" + "\t".join(GENES) + "\n").encode())
            nfeatures = np.load(W / "features_per_unit.npy", mmap_mode="r")
            for j, (u, _, _) in enumerate(base._UNITS[i]):
                stream.write(
                    (f"U{j + 1:04d}\t" + "\t".join(map(str, nfeatures[u])) + "\n").encode()
                )
                yield sink.dump()
        for j, (u, _, _) in enumerate(base._UNITS[i]):
            for key in ["row.npy", "ptr.npy", "value.npy"]:
                with z.open(name + f"/U{j + 1:04d}/" + key, "w", force_zip64=True) as dest:
                    for block in _read(base.path(i) / str(u) / key):
                        dest.write(block)
                        yield sink.dump()
    yield sink.dump()


def download(params):
    if params.get("view") in ("bulk", "bulk_matrix"):
        import bulk_service30

        return bulk_service30.download(params)
    a = params
    view = a.get("view", "cells")
    mime = "text/tab-separated-values; charset=utf-8"
    if view == "clinical":
        return "HiMOHub_clinical_coverage.tsv", mime, _read(R46 / "clinical_final.tsv")
    if view == "qc":
        return "HiMOHub_qc_coverage.tsv", mime, _read(R46 / "qc_coverage.final.tsv")
    if view in ("coverage", "features"):
        f = W / ("coverage.tsv" if view == "coverage" else "collapsed_features.tsv")
        return "HiMOHub_" + f.name, mime, _read(f)
    i = _id(a)
    tag = "HiMOHub_" + str(i)
    if view == "h5ad":
        return tag + ".h5ad", "application/octet-stream", _read(h5ad_path(a))
    if view == "summary":
        return tag + "_expression.zip", "application/zip", _summary(i)
    if view == "matrix":
        return tag + "_sparse.zip", "application/zip", _matrix(i)
    if view == "markers":
        meta, arr, jj = _marker(a)
        if not meta["ready"]:
            raise ValueError("Analysis unavailable.")
        return (
            f"{tag}_{meta['group']}_{meta['index']}_markers.tsv",
            mime,
            _mark_stream(meta, arr, jj),
        )
    if view == "cells":
        idx = base.parse(a)
        count = _global(i)[0]
        if any(count[j] == 0 for j in idx):
            raise ValueError("A requested gene was not measured in this dataset.")
        suffix = (
            re.sub("[^A-Za-z0-9_-]", "_", ("_" + "_".join(GENES[j] for j in idx))[:140])
            if idx
            else ""
        )
        return tag + "_cells" + suffix + ".tsv", mime, _cell_stream(i, idx)
    raise ValueError("Choose cells, markers, h5ad, matrix, coverage or features.")


def _summary(i):
    """Full gene-by-group summaries with explicit measured denominators (NA when absent)."""
    sink = _Pipe()
    name = "HiMOHub_" + str(i)
    with zipfile.ZipFile(
        sink, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=2, allowZip64=True
    ) as z:
        z.writestr(
            name + "/README.txt",
            (
                "Gene-by-group summaries for all named profiles in " + AUDIT[i]["project"] + ".\n"
                "Means use the study's harmonized log1p expression per 10000. The percent positive and mean exclude unmeasured units. "
                "Matrices ending in n_measured give these denominators. NA means no measured profiles. "
                "Genes measured anywhere in this project are included. Multiple source features for a symbol were added on the log scale. "
                "See max_source_features.tsv for the maximum number of features mapped to each gene within a unit.\n"
            ),
        )
        ix = np.flatnonzero(_global(i)[0] > 0)
        z.writestr(
            name + "/max_source_features.tsv",
            "gene\tmax_source_features\n"
            + "".join(f"{GENES[j]}\t{MAX_FEATURES[i, j]}\n" for j in ix),
        )
        yield sink.dump()
        for group in GROUPS:
            labs = [v["label"] for v in base.info(i)["fields"][group]]
            n, pos, S = _arrays(i, group)
            for key in ("mean", "percent_positive", "n_measured"):
                with z.open(name + "/" + group + "_" + key + ".tsv", "w", force_zip64=True) as f:
                    f.write(_line(["gene", *labs]).encode())
                    for start in range(0, len(ix), 1024):
                        take = ix[start : start + 1024]
                        m = n[take]
                        if key == "n_measured":
                            data = m
                            fmt = "%d"
                        else:
                            data = np.divide(
                                S[take] if key == "mean" else pos[take] * 100.0,
                                m,
                                out=np.full(m.shape, np.nan),
                                where=m > 0,
                            )
                            fmt = "%.7g"
                        buffer = io.StringIO()
                        np.savetxt(buffer, data, fmt=fmt, delimiter="\t")
                        rows = buffer.getvalue().replace("nan", "NA").splitlines()
                        f.write(
                            "".join(
                                f"{GENES[j]}\t{line}\n" for j, line in zip(take, rows, strict=True)
                            ).encode()
                        )
                        yield sink.dump()
                yield sink.dump()
    yield sink.dump()


@lru_cache(maxsize=20)
def _patient(i):
    """The same named profile order and deterministic preview indices as every other map."""
    ix = base.preview(i, "lineage")[0]
    with np.load(W / "qc" / f"{i}.npz") as f:
        donor = donor46(i, f["donor"])
        r = f["reference"]
    n = donor.size
    with np.load(W / "clinical_final" / f"{i}.npz") as f:
        sample = f["sample"]
        sex = f["sex"]
    units = base._UNITS[i]
    codes = {}
    fields = {}

    def add(name, vec, lab, omit_unknown=True):
        counts = np.bincount(vec, minlength=len(lab))
        if omit_unknown and counts[1:].sum() == 0:
            return
        used = np.flatnonzero(counts > 0)
        if omit_unknown and used[0] == 0:
            used = np.roll(used, -1)
        recode = np.zeros(len(lab), "i4")
        recode[used] = np.arange(len(used))
        codes[name] = recode[vec[ix]]
        fields[name] = [dict(label=lab[j], n=int(counts[j])) for j in used]

    add(
        "donor",
        donor,
        ["Not linked"] + [f"HIM{i:03d}-D{j + 1:05d}" for j in range(int(donor.max()))],
    )
    add(
        "sample",
        sample,
        ["Not linked"] + [f"HIM{i:03d}-S{j + 1:05d}" for j in range(int(sample.max()))],
    )
    add("sex", sex, ["Not reported", "Female", "Male"])
    refs = json.loads((W / "qc/labels.json").read_text())
    allowed = ["Not classified"] + [
        x.replace("_", " ").capitalize() for x in refs if x and x != "unassigned"
    ]
    mappings = np.asarray(
        [
            allowed.index(x.replace("_", " ").capitalize()) if x and x != "unassigned" else 0
            for x in refs
        ],
        dtype="i4",
    )
    add("reference", mappings[r], allowed)
    add(
        "unit",
        np.repeat(np.arange(len(units), dtype="i4"), [k for _, _, k in units]),
        [f"U{k + 1:04d}" for k in range(len(units))],
        False,
    )
    return fields, codes


def _donormap(a):
    i = _id(a)
    fields, codes = _patient(i)
    if a["view"] == "donorinfo":
        return dict(id=i, fields=fields)
    group = a.get("group", "donor")
    if group not in fields:
        raise ValueError("No verified groups for this annotation in this study.")
    d = base.query(dict(a, view="map", group="lineage"))
    d["group"] = codes[group].tolist()
    d["labels"] = [r["label"] for r in fields[group]]
    d["counts"] = [r["n"] for r in fields[group]]
    return d
