from hlib import *
import numpy as np, h5py, scipy.io as io, scipy.sparse as sp
import scipy.io._fast_matrix_market as fmm

fmm.PARALLELISM = 2
panel = [q["symbol"] for q in read(p2 / "design/frozen_panel.tsv")]
samples = []
skin = []
allprof = {}
moran = []
panelrows = []
for code in ["GSE202011", "GSE206621", "GSE347797"]:
    for sid, title, d in geo(code):
        if code == "GSE202011":
            (fp,) = work.glob(sid + "*.h5")
            with h5py.File(fp, "r", locking=False) as f:
                h = f["matrix"]
                bc = list(h["barcodes"].asstr()[:])
                feat = list(h["features/name"].asstr()[:])
                ens = list(h["features/id"].asstr()[:])
                X = sp.csc_matrix(
                    (h["data"][:].astype(np.int64), h["indices"][:], h["indptr"][:]),
                    shape=tuple(h["shape"][:]),
                )
                assert np.array_equal(X.data, h["data"][:])
            ins = np.ones(len(bc), bool)
            coords = None
            group = {"Psoriasis (PsO)": "PsO", "Psoriatic Arthritis (PsA)": "PsA", "control": "HC"}[
                d["disease state"]
            ]
            patient = group + "_" + d["individual"].split()[-1]
            arm = d["disease status"]
            tech = "filtered_visium"
        else:
            (fp,) = work.glob(sid + "*matrix.mtx.gz")
            with gzip.open(fp) as f:
                X = io.mmread(f, spmatrix=True).tocsc()
            with gzip.open(next(work.glob(sid + "*features.tsv.gz")), "rt") as f:
                a = [s.split("\t") for s in f]
                feat = [z[1] for z in a]
                ens = [z[0] for z in a]
            with gzip.open(next(work.glob(sid + "*barcodes.tsv.gz")), "rt") as f:
                bc = [x.strip() for x in f]
            with gzip.open(next(work.glob(sid + "*positions_list.csv.gz")), "rt") as f:
                poss = {z[0]: list(map(int, z[1:4])) for z in csv.reader(f) if z[0] != "barcode"}
            ins = np.array([poss[b][0] == 1 for b in bc])
            coords = np.array([poss[b][1:3] for b in bc])
            patient = ""
            if code == "GSE206621":
                group = "oral"
                arm = d["subject status"]
                tech = "FFPE" if "FFPE" in title else "cryo"
            else:
                group = "synovium"
                arm = d["condition"]
                tech = "Visium"
        assert (
            X.shape == (len(feat), len(bc))
            and len(set(bc)) == len(bc)
            and np.issubdtype(X.dtype, np.integer)
            and X.min() >= 0
        )
        X.sum_duplicates()
        X.eliminate_zeros()
        det = np.diff(X.indptr)
        ums = X.sum(axis=0).A1
        ix = np.flatnonzero(ins & (ums >= 500) & (det >= (500 if code == "GSE347797" else 200)))
        assert len(ix) > 0
        entry = [
            code,
            sid,
            fp.name,
            group,
            arm,
            tech,
            len(bc),
            sum(ins),
            len(ix),
            int(ums[ix].sum()),
            np.median(det[ix]),
        ]
        if code == "GSE202011":
            if len(skin) == 0:
                names = feat
                ids = ens
            assert names == feat and ids == ens
            skin.append((sid, group, patient, arm, d["sequencing run / batch"], len(ix)))
            allprof[sid] = X[:, ix].sum(axis=1).A1
        if coords is not None:
            freq = collections.Counter(feat)
            take = [feat.index(g) if freq[g] == 1 else -1 for g in panel]
            gg = np.array(take)
            val = X[gg, :][:, ix].toarray().T
            val[:, gg < 0] = 0
            V = np.log1p(10000 * val / ums[ix, None])
            K = V - V.mean(0)
            dic = {tuple(coords[k]): i for i, k in enumerate(ix)}
            assert len(dic) == len(ix)
            edges = [
                (a, dic[r + u, c + v])
                for (r, c), a in dic.items()
                for u, v in [(0, 2), (1, 1), (1, -1)]
                if (r + u, c + v) in dic
            ]
            if edges:
                i, j = map(np.asarray, zip(*edges))
                den = (K * K).sum(0)
                I = np.divide(
                    (K[i] * K[j]).sum(0) * len(dic) / len(i),
                    den,
                    out=np.zeros_like(den),
                    where=den > 0,
                )
                for g, q, w, t, avg in zip(panel, gg, I, (val > 0).sum(0), V.mean(0)):
                    if q >= 0:
                        moran.append(
                            [code, sid, arm, tech, g, len(ix), len(i), t, avg, w if t >= 10 else ""]
                        )
            for i, k in enumerate(ix):
                panelrows.append(
                    [
                        code,
                        sid,
                        *coords[k],
                        int(ums[k]),
                        *[int(z) if gi >= 0 else "" for z, gi in zip(val[i], gg)],
                    ]
                )
        samples.append(entry)
        print(sid, group, arm, tech, len(ix), flush=True)
assert len(skin) == 30 and len(samples) == 50
pairs = {}
for row in skin:
    sid, group, pt, arm, batch, n = row
    if group != "HC" and n >= 30:
        bucket = pairs.setdefault((pt, batch), {})
        assert arm not in bucket
        bucket[arm] = row
keep = [x for k, b in sorted(pairs.items()) if len(b) == 2 for x in b.values()]
assert len(set(s[2] for s in keep)) * 2 == len(keep)
print("matched pairs", len(keep) // 2)
write("skin_pairs.tsv", "gsm disease_group pair_id arm batch n_spots", keep)
write(
    "spatial_qc.tsv",
    "project gsm filename source_group condition technology columns in_tissue retained retained_umi median_detected",
    samples,
)
write(
    "spatial_moran.tsv",
    "project gsm condition technology gene n_spots n_edges n_detected mean_log1p_cp10k moran_i",
    moran,
)
write(
    "spatial_panel_spots.tsv.gz",
    "project gsm array_row array_col total_umi " + " ".join(panel),
    panelrows,
)
freq = collections.Counter(names)
ensfreq = collections.Counter(ids)
write(
    "skin_counts.tsv.gz",
    "feature symbol " + " ".join(q[0] for q in keep),
    (
        [e, s if freq[s] == 1 else "", *values]
        for e, s, values in zip(ids, names, zip(*[allprof[q[0]] for q in keep]))
        if ensfreq[e] == 1
    ),
)
print(
    "visium",
    len(samples),
    "skin rows",
    sum(q[5] for q in keep),
    "moran",
    len(moran),
    "coords",
    len(panelrows),
)
