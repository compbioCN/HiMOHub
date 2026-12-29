"""Read original sparse integer counts, preserve donor-linked pseudobulk and cell audits."""

import h5py, os, sys, hashlib, re, csv, collections, gzip
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from sources import ROOT, cache, source

os.chdir(ROOT)


def read(d, left, right):
    return (
        np.concatenate(
            [d[i : min(i + 240000, right)] for i in range(int(left), int(right), 240000)]
        )
        if left < right
        else np.empty(0, dtype=d.dtype)
    )


def get(ds):
    if isinstance(ds, h5py.Group):
        a = ds["categories"].asstr()[:].tolist() + ["MISSING"]
        return np.asarray(a, dtype=object)[read(ds["codes"], 0, len(ds["codes"]))]
    return ds.asstr()[:] if ds.dtype.kind in "SO" else read(ds, 0, len(ds))


def tab(p, rows):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def lineage(x):
    a = x.lower()
    for regex, v in [
        ("plasma cell|plasmablast|antibody secreting", "Plasma"),
        ("natural killer", "NK"),
        ("\\bb cell", "B"),
        ("\\bt cell|t-helper|thymocyte|pro-t|t follicular", "T"),
        ("langerhans|dendritic", "DC"),
        ("monocyte|macrophage|myeloid cell", "MonoMac"),
        ("mast cell", "Mast"),
        ("neutrophil", "Neutrophil"),
        ("endothelial", "Endothelial"),
        ("fibroblast", "Fibroblast"),
        ("smooth muscle|pericyte", "Mural"),
        ("microglial", "Microglia"),
        ("astrocyte", "Astrocyte"),
        ("oligodendrocyte precursor", "OPC"),
        ("oligodendrocyte", "Oligodendrocyte"),
        ("neuron", "Neuron"),
        ("glial|schwann", "Glia"),
        ("melanocyte", "Melanocyte"),
        ("innate lymphoid", "ILC"),
        ("stromal|chondrocyte|leptomeningeal", "Other_stroma"),
        (
            "epitheli|keratinocyte|acinar|enterocyte|entero|ionocyte|goblet|tuft|intestinal crypt|amplifying|m cell of gut|basal cell|epidermis|merkel|spinous|club cell|alveolar|sweat secreting|serous cell|gland|neuroendocrine|deuterosom|ciliated",
            "Epithelial",
        ),
        ("unknown|erythrocyte|leukocyte|lymphocyte|progenitor", "Other"),
    ]:
        if re.search(regex, a):
            return v
    raise ValueError(x)


def run(config):
    job = config["job"]
    tag = config["tag"]
    src = source(tag)
    dest = ROOT / "analysis" / job
    dest.mkdir(exist_ok=True)
    with h5py.File(cache / (tag + ".h5ad"), "r", rdcc_nbytes=1048576, locking=False) as f:
        o = f["obs"]
        raw = f["raw"] if "raw/X" in f else f
        mat = raw["X"]
        var = raw["var"]
        assert mat.attrs["encoding-type"] == "csr_matrix"
        N, M = map(int, mat.attrs["shape"])
        ptr = read(mat["indptr"], 0, N + 1).astype(np.int64)
        assert (
            len(ptr) == N + 1
            and ptr[-1] == len(mat["data"]) == len(mat["indices"])
            and np.all(np.diff(ptr) >= 0)
        )
        ens = get(var[var.attrs["_index"]])
        symbols = get(var["feature_name"])
        assert len(set(ens)) == M and sum(x.startswith("ENSG") for x in ens) > 0.90 * M
        mito = np.asarray([str(x).startswith("MT-") for x in symbols])
        v = lambda k: get(o[k])
        primary = v("is_primary_data").astype(bool)
        disease = v("disease")
        ix = (
            primary
            & (v("tissue") == config["tissue"])
            & np.isin(disease, ["normal", config["case_label"]])
        )
        rule = config["selection"]
        if rule == "lesional":
            ix &= np.isin(v("disease_lesional"), ["Healthy", "Lesional"])
        if rule == "untreated":
            ix &= np.isin(v("treatment"), ["healthy", "untreated"])
        if rule == "cohort2":
            ix &= v("Processing_Cohort").astype(float) == 2.0
        if rule == "V1":
            ix &= v("visit") == "V1"
        if rule == "pbmc_v3":
            ix &= (v("design") == "PBMC") & (v("assay") == "10x 5' v3")
        if rule == "bronchus_v3":
            ix &= v("assay") == "10x 3' v3"
        if rule == "singlets":
            ix &= v("demux_doublet_call") == "SNG"
        if rule == "cortex":
            ix &= (
                (v("suspension_type") == "nucleus")
                & (v("Age") >= 24)
                & (v("Age") <= 73)
                & (v("sex") == "male")
            )
        sample_ix = ix.copy()
        for col in ("scrub_doublets", "predicted_doublets"):
            if col in o:
                ix &= ~np.isin(v(col).astype(str), ["True", "1", "true"])
        assert ix.sum() > 0
        (suspension,) = set(v("suspension_type")[ix])
        nucleus = suspension == "nucleus"
        assert suspension in ("cell", "nucleus")
        donors = v("donor_id")
        dlist = sorted(set(donors[sample_ix]))
        assert all(
            str(d).lower() not in ("na", "missing", "none", "unknown", "nan", "") for d in dlist
        )
        attrs = {
            k: v(q)
            for k, q in [
                ("sex", "sex"),
                ("chemistry", "assay"),
                ("study", "Study"),
                ("batch", "batch"),
                ("age", "Age"),
                ("site", "Source"),
            ]
            if q in o and (k != "batch" or job == "RA_blood")
        }
        meta = []
        dmap = {d: i for i, d in enumerate(dlist)}
        for d in dlist:
            where = sample_ix & (donors == d)
            (label,) = set(disease[where])
            z = dict(
                donor=hashlib.sha256((src["project"] + "|" + d).encode()).hexdigest()[:20],
                arm="case" if label != "normal" else "control",
            )
            for key, x in attrs.items():
                z[key] = "+".join(sorted(set(map(str, x[where]))))
            meta.append(z)
        print(job, N, ix.sum(), collections.Counter(m["arm"] for m in meta), flush=True)
        types = v("cell_type")
        types0 = sorted(set(types[sample_ix]))
        pairs = {k: lineage(k) for k in types0}
        groups = sorted(set(pairs.values()))
        G = len(groups)
        D = len(dlist)
        L = len(types0)
        select = np.flatnonzero(ix)
        pos = np.fromiter((dmap[x] for x in donors[select]), dtype="i4")
        tp = np.fromiter((types0.index(x) for x in types[select]), dtype="i4")
        lin = np.array([groups.index(pairs[k]) for k in types0])[tp]
        stats = np.zeros((D * G, M), dtype=np.int64)
        nc = np.zeros(len(select), dtype="i8")
        ng = nc.copy()
        mt = nc.copy()
        # Limit peak memory. Each sparse read covers at most 4096 rows.
        ok = np.zeros(len(select), bool)
        for st in range(0, N, 4096):
            en = min(st + 4096, N)
            i, j = np.searchsorted(select, [st, en])
            if j == i:
                continue
            sl = slice(ptr[st], ptr[en])
            x = read(mat["data"], sl.start, sl.stop)
            assert np.isfinite(x).all() and (x >= 0).all() and (x == np.floor(x)).all()
            A = sp.csr_matrix(
                (
                    x.astype(np.int64),
                    read(mat["indices"], sl.start, sl.stop),
                    ptr[st : en + 1] - ptr[st],
                ),
                shape=(en - st, M),
            )[select[i:j] - st, :]
            A.sum_duplicates()
            A.eliminate_zeros()
            nc[i:j] = A.sum(axis=1).A1
            ng[i:j] = np.diff(A.indptr)
            if mito.any():
                mt[i:j] = A[:, mito].sum(axis=1).A1
            use = (
                (nc[i:j] >= 500)
                & (ng[i:j] >= 200)
                & (mt[i:j] <= nc[i:j] * (0.05 if nucleus else 0.20))
            )
            ok[i:j] = use
            keys = pos[i:j][use] * G + lin[i:j][use]
            u, inv = np.unique(keys, return_inverse=True)
            S = sp.csr_matrix(
                (np.ones(len(keys), dtype="i8"), (inv, np.flatnonzero(use))), shape=(len(u), j - i)
            )
            b = (S @ A).tocoo()
            stats[u[b.row], b.col] += b.data
        assert stats.sum() == nc[ok].sum()
        celln = np.bincount((pos * G + lin)[ok], minlength=D * G)
        fine = np.bincount((pos * L + tp)[ok], minlength=D * L)
        assert celln.sum() == fine.sum() == ok.sum()
        masks = pos[ok] * G + lin[ok]
        kept = np.flatnonzero(celln >= 1)
        sel = stats[kept]
        assert sel.max() < 2**31
        sp.save_npz(dest / "counts.npz", sp.csr_matrix(sel.astype(np.int32)))
        sel.astype("<i4").tofile(cache / (job + ".bin"))
        tab(dest / "features.tsv.gz", [{"ensembl": a, "symbol": b} for a, b in zip(ens, symbols)])
        tab(
            dest / "pseudobulk.tsv",
            [
                dict(**meta[k // G], lineage=groups[k % G], cells=celln[k], umi=stats[k].sum())
                for k in kept
            ],
        )
        fcount = np.bincount((pos * L + tp), minlength=D * L)
        tab(
            dest / "cell_types.tsv",
            [
                dict(
                    donor=meta[i]["donor"],
                    arm=meta[i]["arm"],
                    cell_type=t,
                    lineage=pairs[t],
                    before=fcount[i * L + j],
                    kept=fine[i * L + j],
                )
                for i in range(D)
                for j, t in enumerate(types0)
                if fcount[i * L + j]
            ],
        )
        qc = []
        for i, d in enumerate(dlist):
            r = pos == i
            filt = r & ok
            k = int(filt.sum())
            mv = lambda x: round(float(np.median(x[r])), 3) if r.any() else ""
            qc.append(
                dict(
                    **meta[i],
                    eligible=int((sample_ix & (donors == d)).sum()),
                    after_doublet=int(r.sum()),
                    low_umi=int((r & (nc < 500)).sum()),
                    low_genes=int((r & (ng < 200)).sum()),
                    high_mito=int((r & (mt > nc * (0.05 if nucleus else 0.2))).sum())
                    if mito.any()
                    else "",
                    median_umi=mv(nc),
                    median_genes=mv(ng),
                    median_mito_pct=mv(100 * mt / np.maximum(nc, 1)) if mito.any() else "",
                    kept=k,
                )
            )
        tab(dest / "qc.tsv", qc)
        tab(
            dest / "summary.tsv",
            [
                dict(
                    **config,
                    source=src["project"],
                    file_id=src["file_id"],
                    filename=src["name"],
                    sha256=(cache / (tag + ".sha")).read_text(),
                    suspension=suspension,
                    layer="raw/X" if raw != f else "X",
                    source_rows=N,
                    primary=int(primary.sum()),
                    eligible=sample_ix.sum(),
                    after_doublet=ix.sum(),
                    kept=ok.sum(),
                    donors=D,
                    genes=M,
                    mt_genes=mito.sum(),
                    cell_labels=L,
                    lineages=G,
                    total_umi=stats.sum(),
                )
            ],
        )
        print("DONE", job, ok.sum(), M, flush=True)


if __name__ == "__main__":
    assert __debug__
    for config in csv.DictReader(open("scripts/cohorts.tsv"), delimiter="\t"):
        if config["job"] in sys.argv[1:]:
            run(config)
