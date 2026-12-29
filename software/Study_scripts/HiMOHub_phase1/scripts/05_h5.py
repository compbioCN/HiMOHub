"""Read H5AD, 10x, Kallisto and Loom metadata. No expression matrix is materialized.
Run from any directory with h5py 3.16 and NumPy 2.x. Reads tables/manifest.tsv.
"""

import csv, re, os, collections, gzip, tempfile, contextlib, sys, argparse, itertools
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("HDF5_PLUGIN_PRELOAD", "::")
import numpy as np
import h5py as h

base = Path(__file__).resolve().parents[1]
tables = base / "tables"


def norm(s):
    return re.sub("[^a-z0-9]", "", str(s).casefold())


def txt(x):
    if isinstance(x, (bytes, np.bytes_)):
        x = x.decode(errors="replace")
    return re.sub(r"[\x00-\x1f]+", " ", str(x)).strip()


def scalar(x):
    if isinstance(x, np.ndarray) and x.size == 1:
        x = x.reshape(-1)[0]
    return txt(x)


def species(s):
    s = s.casefold()
    a = bool(re.search(r"homo sapiens|9606\b|human|grch\d|hg1[89]|hg38|ensg0|enst0", s))
    b = bool(re.search(r"mus musculus|10090\b|mouse|grcm\d|mm(?:9|10|39)|ensmus[gt]0", s))
    if a and b:
        return "mixed"
    if b:
        return "mouse"
    if a:
        return "human"
    if re.search(r"macaca|rhesus|rattus|rn6|suis|danio", s):
        return "other"
    return ""


def flag(out, word):
    if word not in out["flags"]:
        out["flags"].append(word)


def spec(out, ref):
    ref = txt(ref)
    out["species_evidence"] = ref[:500]
    value = species(ref)
    out["species_hint"] = value
    if value in ("mouse", "mixed", "other"):
        flag(out, "species_review")


def generef(ds):
    if ds is None or not isinstance(ds, h.Dataset) or ds.ndim != 1:
        return ""
    vals = [txt(x) for x in ds[:100]]
    return "|".join(
        sorted(
            set(p for p in ("ENSG0", "ENSMUSG0", "ENST0", "ENSMUST0") if any(p in v for v in vals))
        )
    )


def feature_values(ds):
    if ds is None or not isinstance(ds, h.Dataset) or ds.ndim != 1:
        return ""
    cnt = collections.Counter()
    for i in range(0, len(ds), 32768):
        values = ds[i : i + 32768]
        cnt.update(values)
    return "|".join(sorted(txt(k) for k in cnt if txt(k))[:25])[:500]


def csc(g, nobs, nvar, out):
    if len(g["indptr"]) != nobs + 1 or len(g["data"]) != len(g["indices"]):
        raise ValueError("sparse dimension mismatch")
    if int(g["indptr"][0]) != 0 or int(g["indptr"][-1]) != len(g["data"]):
        raise ValueError("sparse pointer endpoints mismatch")
    out["stored_entries"] = len(g["data"])


def tenx(f, out):
    genome = (
        "matrix"
        if "matrix" in f
        else next(
            (k for k in f if isinstance(f[k], h.Group) and "shape" in f[k] and "barcodes" in f[k]),
            "",
        )
    )
    if not genome:
        raise ValueError("unknown HDF5 layout")
    g = f[genome]
    nvar, nobs = map(int, g["shape"][()])
    out.update(format="10x_h5", n_vars=nvar, n_obs=nobs)
    csc(g, nobs, nvar, out)
    if (g["barcodes"].shape or (0,))[0] != nobs:
        raise ValueError("barcode mismatch")
    if "features" in g:
        feat = g["features"]
        if len(feat["id"]) != nvar:
            raise ValueError("feature mismatch")
        types = feature_values(feat.get("feature_type"))
        out["feature_types"] = types
        ref = feature_values(feat.get("genome"))
        if not species(ref):
            ref += " " + generef(feat.get("id"))
        spec(out, ref)
        if "Peaks" in types:
            flag(out, "peak_features")
        if "Antibody Capture" in types or "Protein Expression" in types:
            flag(out, "protein_features")
    else:
        if "genes" in g and len(g["genes"]) != nvar:
            raise ValueError("legacy feature mismatch")
        spec(out, genome + " " + generef(g.get("genes")))
    flag(out, "barcodes_not_cells")
    return []


def kallisto(f, out):
    ds = f["est_counts"]
    if ds.ndim != 1:
        raise ValueError("unexpected est_counts dimension")
    out.update(format="kallisto", n_vars=len(ds), n_obs=1, feature_types="transcript")
    if "aux/ids" in f:
        if len(f["aux/ids"]) != len(ds):
            raise ValueError("kallisto mismatch")
        spec(out, generef(f["aux/ids"]))
    return []


@contextlib.contextmanager
def h5file(r):
    p = Path(r["path"])
    if not p.exists():
        raise FileNotFoundError("no final file")
    if p.stat().st_size != int(r["expected_bytes"]):
        raise ValueError("file size differs from manifest")
    with contextlib.ExitStack() as stack:
        if r["name"].lower().endswith(".gz"):
            tmpdir = stack.enter_context(tempfile.TemporaryDirectory(prefix="himo-h5-"))
            target = Path(tmpdir) / "data.h5"
            with gzip.open(p, "rb") as src, target.open("wb") as dst:
                while a := src.read(4 * 1024**2):
                    dst.write(a)
                    if dst.tell() > 40 * 10**9:
                        raise ValueError("decompression size limit")
            p = target
        yield stack.enter_context(h.File(p, "r", locking=False))


def run(r):
    fmt = (
        "h5ad" if ".h5ad" in r["name"].lower() else "loom" if ".loom" in r["name"].lower() else "h5"
    )
    out = dict(file_id=r["file_id"], format=fmt, flags=[], status="ok")
    groups = []
    try:
        with h5file(r) as f:
            if "obs" in f and "var" in f:
                groups = annotated(f, out, "h5ad")
            elif "col_attrs" in f:
                groups = annotated(f, out, "loom")
            elif "est_counts" in f:
                groups = kallisto(f, out)
            else:
                groups = tenx(f, out)
            if not out["n_obs"] or not out["n_vars"]:
                flag(out, "empty_dimension")
                out.update(status="review", error="empty observation or feature axis")
    except FileNotFoundError:
        out["status"] = "pending" if (Path(r["path"]).parent / ".partial").is_file() else "missing"
    except Exception as e:
        out.update(status="review", error=txt(type(e).__name__ + " " + str(e))[:300])
    if re.search("raw[^a-z]*((feature|gene)|[0-9])|unfiltered", r["name"], re.I):
        flag(out, "raw_filename")
    out["flags"] = "|".join(sorted(set(out["flags"])))
    return out, groups


# The order is deliberately conservative. Neither library ID nor sample ID is treated as donor ID.
FIELDS = {
    "donor": "donor_id donorID_unified hca_data_portal_donor_uuid patient_id subject_id individual_id subject.subjectID subject.subjectGuid patient_number donor patient subject individual participant_id ind_id",
    "sample": "sample_id biosample_id sample_name sample_uuid specimen.specimenGuid specimen_id biopsy_id sample ind_sample patient_sample_id",
    "tissue": "tissue organ organ__ontology_label tissue_free_text organ_unified sample_collection_site tissue_type",
    "tissue_term": "tissue_ontology_term_id organ__ontology_id",
    "disease_term": "disease_ontology_term_id disease__ontology_id",
    "disease": "disease disease__ontology_label diagnosis donor_disease author_disease disease_status disease_group disease_state health_state subject.diseaseGroup control_vs_disease",
    "visit": "timepoint visit sample.visitName sample_collection_relative_time_point blood_draw_time",
    "treatment": "treatment treatment_group drug medication",
    "cell_type": "cell_type author_cell_type cell_type__ontology_label cell_type_l1 cell_type_lvl1 cell_type_level1 cell_type_major cell_type_category author_cell_types cell_types celltype_pred annotation annotation_V2 cell_population",
    "primary": "is_primary_data",
    "org": "organism species species__ontology_label organism_ontology_term_id",
}
MISSING = {
    "unknown",
    "na",
    "n/a",
    "not available",
    "nan",
    "none",
    "null",
    "unspecified",
    "not applicable",
    "not provided",
    "not reported",
    "unassigned",
    "missing",
    "-",
    "not recorded",
    "mixed",
    "pooled",
    "not collected",
    "-1",
    "",
}


def decode(f, grp, field, n):
    cats = None
    if isinstance(grp, h.Group):
        o = grp[field]
        if isinstance(o, h.Group):
            if "categories" in o:
                v = o["codes"][()]
                cats = o["categories"][()]
            elif "values" in o and "mask" in o:
                v = o["values"][()].astype(object)
                v[o["mask"][()]] = ""
            else:
                raise ValueError("unhandled column " + field)
        else:
            v = o[()]
            if "__categories" in grp and field in grp["__categories"]:
                cats = grp["__categories"][field][()]
    else:
        v = grp.fields(field)[:]
        if "uns/" + field + "_categories" in f:
            cats = f["uns/" + field + "_categories"][()]
    if v.shape != (n,):
        raise ValueError("annotation shape mismatch")
    if cats is None:
        labels, code = np.unique(v, return_inverse=True)
        code = code.ravel()
    else:
        labels = cats
        code = v.astype("int64", copy=True)
        if np.any(code < -1) or np.any(code >= len(labels)):
            raise ValueError("invalid categorical codes")
    names = [txt(x) for x in labels] + [""]
    names = ["" if s.casefold() in MISSING else s for s in names]
    code = code.astype("int32")
    code[code < 0] = len(names) - 1
    unique, remap = np.unique(names, return_inverse=True)
    code = remap[code].astype("int32")
    present = np.bincount(code, minlength=len(unique))
    nvalid = sum(1 for x, m in zip(unique, present) if x and m)
    if nvalid > 20000 or (n >= 500 and nvalid > n * 0.9):
        raise ValueError("per-cell-like identifier")
    return list(unique), code, nvalid


def fdim(g):
    if isinstance(g, h.Dataset):
        return g.shape[0]
    x = txt(g.attrs.get("_index", "_index"))
    if x in g:
        return len(g[x])
    return None


def summarize(f, grp, n, out):
    keys = list(grp.keys()) if isinstance(grp, h.Group) else list(grp.dtype.names or ())
    fields = {norm(k): k for k in keys}
    out["obs_columns"] = "|".join(txt(k) for k in keys)
    labs = {}
    codes = {}
    for kind, candidates in FIELDS.items():
        for poss in candidates.split():
            if norm(poss) not in fields:
                continue
            field = fields[norm(poss)]
            try:
                names, vals, nn = decode(f, grp, field, n)
            except Exception as e:
                flag(out, "meta_review_" + kind)
                out["metadata_note"] = (
                    out.get("metadata_note", "") + " " + field + " " + str(e)[:80]
                )
                continue
            if not nn:
                continue
            out[kind + "_column"] = field
            if kind in ("donor", "sample", "cell_type", "tissue", "disease"):
                out[kind + "_count"] = nn
            if kind == "org":
                spec(out, "|".join(str(names[v]) for v in np.unique(vals)))
                break
            if kind == "primary":
                truth = [
                    idx
                    for idx, label in enumerate(names)
                    if str(label).casefold() in {"1", "true", "yes"}
                ]
                out["n_primary"] = int(np.isin(vals, truth).sum())
                if out["n_primary"] < n:
                    flag(out, "contains_nonprimary")
                if out["n_primary"] == 0:
                    flag(out, "all_nonprimary")
            labs[kind] = names
            codes[kind] = vals
            break
    if "donor" not in codes:
        flag(out, "donor_unresolved")
    if "sample" not in codes:
        flag(out, "sample_unresolved")
    if "cell_type" in codes:
        out["cell_type_labels"] = "|".join(
            str(labs["cell_type"][int(i)])
            for i in np.unique(codes["cell_type"])
            if labs["cell_type"][int(i)]
        )
    # Rows are aggregated across the observed metadata keys; cell type labels are reported separately.
    fields = [k for k in codes if k != "cell_type"]
    if not fields:
        return []
    if np.prod([len(labs[k]) for k in fields], dtype=object) < 2**62:
        values = np.zeros(n, dtype="int64")
        for key in fields:
            values *= len(labs[key])
            values += codes[key]
        unique, nn = np.unique(values, return_counts=True)
        unique = np.column_stack(np.unravel_index(unique, [len(labs[k]) for k in fields]))
    else:
        unique, nn = np.unique(
            np.column_stack([codes[k] for k in fields]), axis=0, return_counts=True
        )
    if len(unique) > 50000 or (n >= 2000 and len(unique) > n * 0.8):
        flag(out, "too_many_groups")
        return []
    groups = []
    for keyset, cnt in zip(unique, nn):
        row = {k: labs[k][int(c)] for k, c in zip(fields, keyset)}
        review = []
        condition = row.get("disease", "").casefold()
        if re.search(
            "cancer|carcinoma|tumou?r|melanoma|neoplasm|leukemia|lymphoma|sarcoma", condition
        ):
            review.append("oncology")
            flag(out, "oncology_labels")
        if "||" in condition:
            review.append("multiple_conditions")
        if row.get("primary", "").casefold() in ("false", "0", "no"):
            review.append("nonprimary")
        if not row.get("donor"):
            review.append("no_donor")
        row.update(file_id=out["file_id"], observations=int(cnt), group_flags="|".join(review))
        groups.append(row)
    assert sum(g["observations"] for g in groups) == n
    out["obs_groups"] = len(groups)
    return groups


def annotated(f, out, fmt):
    out["format"] = fmt
    if fmt == "loom":
        x = f["matrix"]
        nv, n = x.shape
        obs = f["col_attrs"]
        out.update(n_vars=nv, n_obs=n)
        if "CellID" in obs and len(obs["CellID"]) != n:
            raise ValueError("loom col mismatch")
        if "Gene" in f["row_attrs"] and len(f["row_attrs/Gene"]) != nv:
            raise ValueError("loom row mismatch")
        spec(out, generef(f.get("row_attrs/ensembl_ids")))
        if "emptydrops_IsCell" in obs:
            flag(out, "emptydrops_available")
            col = obs["emptydrops_IsCell"]
            if col.dtype.kind in "ibuf":
                out["n_called"] = int(np.count_nonzero(col[:] == 1))
        flag(out, "barcodes_not_cells")
    else:
        obs = f["obs"]
        var = f["var"]
        if "X" not in f:
            raise ValueError("X missing")
        x = f["X"]
        if isinstance(x, h.Dataset):
            n, nv = x.shape
        else:
            n, nv = map(int, x.attrs.get("shape", x.attrs.get("h5sparse_shape")))
            fmt1 = txt(x.attrs.get("encoding-type", x.attrs.get("h5sparse_format", "")))
            if fmt1.startswith("csr"):
                csc(x, n, nv, out)
            elif fmt1.startswith("csc"):
                csc(x, nv, n, out)
            else:
                flag(out, "check_sparse_encoding")
        out.update(n_vars=nv, n_obs=n)
        if fdim(obs) not in (None, n) or fdim(var) not in (None, nv):
            raise ValueError("axis dimension mismatch")
        if fdim(obs) is None or fdim(var) is None:
            flag(out, "axis_index_unresolved")
        out["layers"] = "|".join(f["layers"].keys()) if "layers" in f else ""
        out["raw_present"] = int("raw" in f and "X" in f["raw"])
        out["spatial_coordinates"] = int(
            "obsm/spatial" in f or all(k in obs for k in ["x", "y"])
            if isinstance(obs, h.Group)
            else "obsm/spatial" in f
        )
        if "uns/organism" in f and isinstance(f["uns/organism"], h.Dataset):
            spec(out, scalar(f["uns/organism"][()]))
        elif "uns/organism_ontology_term_id" in f and isinstance(
            f["uns/organism_ontology_term_id"], h.Dataset
        ):
            spec(out, scalar(f["uns/organism_ontology_term_id"][()]))
        elif isinstance(var, h.Group):
            ref = generef(var.get(txt(var.attrs.get("_index", "_index"))))
            for alt in ("gene_ids", "gene_id", "Accession"):
                if not ref and alt in var:
                    ref = generef(var[alt])
            if not ref and "genome" in var:
                try:
                    labels, values, _ = decode(f, var, "genome", nv)
                    ref = "|".join(labels[c] for c in np.unique(values))
                except Exception:
                    pass
            spec(out, ref)
        elif isinstance(var, h.Dataset) and "gene_ids" in (var.dtype.names or ()):
            ids = var.fields("gene_ids")[:100]
            spec(out, "|".join(p for p in ("ENSG0", "ENSMUSG0") if any(p in txt(v) for v in ids)))
    return summarize(f, obs, n, out)


H_COLUMNS = (
    "file_id format status n_obs n_vars species_hint species_evidence flags feature_types stored_entries raw_present layers spatial_coordinates n_called n_primary donor_count sample_count disease_count tissue_count cell_type_count obs_groups".split()
    + [k + "_column" for k in FIELDS]
    + ["cell_type_labels", "obs_columns", "metadata_note", "error"]
)
O_COLUMNS = "file_id donor sample tissue disease visit treatment primary observations disease_term tissue_term group_flags".split()


def write(fn, fields, data):
    with (tables / fn).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in data:
            w.writerow({k: txt(v) for k, v in row.items()})


def panels(result):
    """Report explicit non-RNA features for audit, without reading matrix values."""

    def textvec(ds):
        return [txt(i) for i in ds[()]]

    with (tables / "manifest.tsv").open() as src:
        rows = {r["file_id"]: r for r in csv.DictReader(src, delimiter="\t")}
    records = []
    for k, (o, _) in sorted(result.items()):
        if "protein_features" not in o["flags"]:
            continue
        with h5file(rows[k]) as f:
            g = f["matrix/features"]
            types = textvec(g["feature_type"])
            names = textvec(g["name"])
            ids = textvec(g["id"])
            tot = collections.Counter(types)
            for i, v in enumerate(types):
                if v not in ("Antibody Capture", "Protein Expression"):
                    continue
                hint = (
                    "tag_review"
                    if re.search(
                        r"(hashtag|hash.?tag|hto|multiplex|multi.?seq|sample.?tag)", names[i], re.I
                    )
                    else ""
                )
                records.append(
                    dict(
                        file_id=k,
                        feature_idx=i,
                        feature_id=ids[i],
                        feature_name=names[i],
                        feature_type=v,
                        feature_count=tot[v],
                        rna_count=tot["Gene Expression"],
                        note=hint,
                    )
                )
    write(
        "h5_feature_panels.tsv",
        "file_id feature_idx feature_id feature_name feature_type feature_count rna_count note".split(),
        records,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    with (tables / "manifest.tsv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if re.search(r"\.(h5ad|loom|h5)(\.gz)?$", r["name"], re.I)
        ]
    rows.sort(key=lambda r: (not ".h5ad" in r["name"], -int(r["expected_bytes"])))
    result = {}
    with ProcessPoolExecutor(args.workers) as executor:
        for i, (o, g) in enumerate(executor.map(run, rows), 1):
            result[o["file_id"]] = (o, g)
            if i % 100 == 0:
                print("Inspected", i, "/", len(rows), flush=True)
    save(result)
    panels(result)


def save(result):
    write("h5_inventory.tsv", H_COLUMNS, (result[k][0] for k in sorted(result)))
    write("h5_observations.tsv", O_COLUMNS, (r for k in sorted(result) for r in result[k][1]))
    print(
        "By format and status",
        collections.Counter((o["format"], o["status"]) for o, g in result.values()),
    )


if __name__ == "__main__":
    main()
