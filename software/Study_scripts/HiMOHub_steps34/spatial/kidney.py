from common import *
from scipy.sparse import csr_matrix
import h5py

p = "GEO/GSE294965"
(v,) = sourceids(p, "processed_data.h5ad")
with h5py.File(toid(v)) as f:
    h = f["layers/counts"]
    o = f["obs"]
    ptr = h["indptr"][:]
    N = len(ptr) - 1
    gn = f["var/_index"].asstr()[:]

    def cat(k):
        a = o[k]
        codes = a["codes"][:].astype(np.int32)
        assert codes.min() >= 0
        return a["categories"].asstr()[:], codes

    dd, unit = cat("Patient_Sample_ID")
    dxid, disease = cat("Disease")
    b, batch = cat("batch")
    bioid, biopsy = cat("Biopsy_ID")
    labels, tt = cat("celltype_l1")
    prob = o["celltype_l1_prob"][:]
    assert len(dd) == 63 and len(bioid) == 151 and N == 3218210
    reg = np.zeros(N, np.int32)
    gl = o["is_in_glom"][:]
    peri = o["is_in_periglom"][:]
    assert not np.any(gl & peri)
    reg[gl] = 1
    reg[peri] = 2
    regions = ["Other", "Glomerular", "Periglomerular"]
    assert h.attrs["encoding-type"] == "csr_matrix"
    decl = o["n_transcripts"][:]
    ng = o["n_genes"][:]
    cnt = np.empty(N, np.int64)
    for a in range(0, N, 65536):
        j = min(N, a + 65536)
        cnt[a:j] = np.add.reduceat(h["data"][ptr[a] : ptr[j]], ptr[a:j] - ptr[a])
    print(
        "file cts,sum cts,equal,higher-than-file,corr",
        decl.sum(),
        cnt.sum(),
        sum(cnt == decl),
        sum(cnt > decl),
        np.corrcoef(cnt, decl)[0, 1],
    )
    b0 = np.arange(N)
    ok = (cnt >= 10) & (ng >= 5)
    accepted = ok & (prob >= 0.5)
    print("QC", N, ok.sum(), accepted.sum(), flush=True)
    names = regions + ["All"] + ["CT_" + k.replace("/", "_").replace(" ", "_") for k in labels]
    toN = len(names) * len(dd)
    Y = np.zeros((toN, len(gn)), np.int64)
    nc = np.zeros(toN, np.int64)
    for i in range(0, N, 65536):
        j = min(N, i + 65536)
        sli = slice(ptr[i], ptr[j])
        vv = h["data"][sli]
        assert vv.min() >= 0 and np.all(vv == np.rint(vv))
        x = csr_matrix(
            (vv.astype(np.int64), h["indices"][sli], ptr[i : j + 1] - ptr[i]),
            shape=(j - i, len(gn)),
        )
        x.sum_duplicates()
        x.eliminate_zeros()
        assert np.array_equal(x.sum(1).A1, cnt[i:j]) and np.array_equal(np.diff(x.indptr), ng[i:j])
        for group, take in [
            (reg[i:j], ok[i:j]),
            (np.full(j - i, 3), ok[i:j]),
            (tt[i:j] + 4, accepted[i:j]),
        ]:
            key = (unit[i:j] * len(names) + group)[take]
            ix = np.flatnonzero(take)
            op = csr_matrix((np.ones(len(ix), np.int64), (key, ix)), shape=(toN, j - i))
            Y += (op @ x).toarray()
            nc += np.bincount(key, minlength=toN)
    md = []
    mx = []
    details = []
    fractions = []
    assert np.max(unit) < len(dd)
    for u, z in enumerate(dd):
        rows0 = unit == u
        (a,) = np.unique(disease[rows0])
        d = dxid[a]
        assert z.endswith("_" + d)
        (a,) = np.unique(batch[rows0])
        w = b[a]
        key = hashunit(p, z)
        details.append(
            [
                key,
                d,
                w,
                len(set(biopsy[rows0])),
                rows0.sum(),
                ok[rows0].sum(),
                accepted[rows0].sum(),
                gl[rows0].sum(),
                peri[rows0].sum(),
            ]
        )
        for ix, name in enumerate(names):
            jj = u * len(names) + ix
            if nc[jj] > 0:
                md.append(
                    ["K" + str(jj + 1), p, v["file_id"], key, d, name, nc[jj], Y[jj].sum(), w]
                )
                mx.append(Y[jj])
        for r, zone in enumerate(regions + ["All"]):
            use = rows0 & accepted & ((reg == r) if r < 3 else True)
            counts = np.bincount(tt[use], minlength=len(labels))
            fractions.append([key, d, w, zone, sum(counts), *counts])
    profiles("kidney", gn, md, mx)
    write(
        "renal_units.tsv",
        "unit group batch biopsies cells qc ct_qc original_glom original_periglom",
        details,
    )
    write(
        "renal_composition.tsv",
        "unit group batch region denominator " + " ".join(names[4:]),
        fractions,
    )
    print(collections.Counter((m[1], m[2]) for m in details), len(md))
