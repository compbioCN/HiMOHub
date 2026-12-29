from hlib import *
import h5py, numpy as np
from scipy.sparse import csc_matrix
from scipy.stats import spearmanr


def cite():
    # Restrict to unambiguous same-name or explicitly mapped targets.
    match = {
        "CD19": "CD19",
        "CD14": "CD14",
        "CD4": "CD4",
        "CD22": "CD22",
        "CD44": "CD44",
        "CD48": "CD48",
        "CD69": "CD69",
        "CD226": "CD226",
        "CXCR5": "CXCR5",
        "CCR6": "CCR6",
        "TIGIT": "TIGIT",
        "KLRG1": "KLRG1",
        "CD20": "MS4A1",
        "CD127": "IL7R",
        "CD25": "IL2RA",
        "CD62L": "SELL",
    }
    src = {k[:-4]: (gsm, z) for gsm, k, z in geo("GSE345981") if k.endswith("_ADT")}
    gex = {k[:-4]: (gsm, z) for gsm, k, z in geo("GSE345981") if k.endswith("_GEX")}
    assert set(src) == set(gex) and len(src) == 16
    qa = []
    pairs = []
    out = []
    for prefix, (gsm, d) in src.items():
        gex_id, z = gex[prefix]
        assert z == d
        path = "GSE345981_" + prefix + "_filtered_feature_bc_matrix.h5"
        with h5py.File(local(path)) as h:
            m = h["matrix"]
            f = m["features"]
            a = f["feature_type"].asstr()[:]
            n = f["name"].asstr()[:]
            r = a == "Gene Expression"
            p = a == "Antibody Capture"
            assert np.all(r | p) and sum(p) == 42
            x = csc_matrix(
                (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]
            ).astype(float)
            x.sum_duplicates()
            x.eliminate_zeros()
            assert x.min() >= 0
            rn = x[r]
            ad = x[p].toarray()
            rna = rn.sum(0).A1
            ng = np.diff(rn.indptr)
            mt = rn[np.char.startswith(n[r].astype(str), "MT-")].sum(0).A1
            an = ad.sum(0)
            ok = (
                (ng >= 200)
                & (ng <= 6000)
                & (rna >= 500)
                & (rna <= 40000)
                & (an >= 100)
                & (mt <= 0.2 * rna)
            )
            assert ok.sum() >= 100
            qa.append(
                [
                    source[path]["file_id"],
                    gsm,
                    gex_id,
                    d["disease"],
                    d["batch"],
                    x.shape[1],
                    int(ok.sum()),
                    np.median(ng[ok]),
                    np.median(an[ok]),
                ]
            )
            norm = np.log1p(ad[:, ok])
            norm -= norm.mean(0, keepdims=True)
            for name, orig, nm in zip(n[p], ad[:, ok], norm):
                out.append([gsm, name, len(nm), np.median(nm), nm.mean(), np.mean(orig > 0)])
            for pub, gene in match.items():
                (i,) = np.flatnonzero(n[r] == gene)
                (j,) = np.flatnonzero(np.array([s.split(" ")[0] for s in n[p]]) == pub)
                y = rn[i].toarray().ravel()[ok] * 10000 / rna[ok]
                if np.count_nonzero(y) >= 20:
                    pairs.append(
                        [
                            gsm,
                            pub,
                            gene,
                            len(y),
                            np.count_nonzero(y),
                            spearmanr(y, norm[j]).statistic,
                        ]
                    )
    write(
        "cite_qc.tsv",
        "file_id gsm_adt gsm_rna diagnosis batch input_cells retained med_genes med_adt_counts",
        qa,
    )
    write("cite_adt.tsv", "gsm_adt marker n median_clr mean_clr fraction_positive", out)
    write(
        "cite_concordance.tsv",
        "gsm_adt marker gene n n_gene_detected within_sample_spearman",
        pairs,
    )
    print("CITE", len(qa), len(out), len(pairs), sum(a[5] for a in qa), sum(a[6] for a in qa))


def uc():
    # Preserve first two coordinates in file-native units. The third field has no decoded unit.
    details = []
    cnt = collections.Counter()
    tiles = collections.Counter()
    for fn, z in source.items():
        if not fn.endswith("_results.txt"):
            continue
        fid = z["file_id"]
        lo = [1e20] * 3
        hi = [-1e20] * 3
        labels = set()
        with local(fn).open() as f:
            for k, row in enumerate(csv.reader(f, delimiter="\t"), 1):
                i, j, u = map(int, row[:3])
                name = row[3]
                assert name
                lo = list(map(min, lo, (i, j, u)))
                hi = list(map(max, hi, (i, j, u)))
                cnt[fid, name] += 1
                labels.add(name)
                tiles[fid, i // 128, j // 128, name] += 1
        details.append([fid, fn, k, len(labels), *lo, *hi])
    write(
        "uc_pathology.tsv",
        "file_id filename events labels min_x min_y min_z max_x max_y max_z",
        details,
    )
    write("uc_markers.tsv", "file_id marker events", ([*key, v] for key, v in sorted(cnt.items())))
    write(
        "uc_grid.tsv.gz",
        "file_id x_bin y_bin marker events",
        ([*key, v] for key, v in sorted(tiles.items())),
    )
    print("UC", len(details), sum(cnt.values()), len(tiles))


cite()
uc()
