"""Project donor-balanced, withheld-target cell-class markers onto oral Visium spots."""

from bc import *
from scipy.sparse import load_npz
from scipy.io import mmread
import scipy.io._fast_matrix_market as fmm

fmm.PARALLELISM = 2


def reference():
    p = A / "analysis" / "PD_gum"
    pb = list(rows(p / "pseudobulk.tsv"))
    qc = {r["donor"] for r in rows(p / "qc.tsv") if int(r["kept"]) >= 100}
    sym = [r["symbol"] for r in rows(p / "features.tsv.gz")]
    freq = Counter(sym)
    col = [
        i
        for i, g in enumerate(sym)
        if g
        and freq[g] == 1
        and not g.startswith(("MT-", "RPL", "RPS", "HLA-"))
        and g not in targets
    ]
    labels = sorted(
        {
            r["lineage"]
            for r in rows(C / "registry.tsv")
            if r["contrast"] == "PD_gum" and r["main"] == "1"
        }
    )
    d = load_npz(p / "counts.npz")[:, col].toarray().astype(float)
    y = np.log1p(1e4 * d / np.array([int(v["umi"]) for v in pb])[:, None])
    cent = []
    det = []
    for k in labels:
        ix = [
            i
            for i, v in enumerate(pb)
            if v["lineage"] == k
            and v["donor"] in qc
            and int(v["cells"]) >= 20
            and int(v["umi"]) >= 10000
        ]
        # Balance cases and controls. Reward markers that are informative in both arms.
        j = [[i for i in ix if pb[i]["arm"] == a] for a in ["control", "case"]]
        cent.append([y[m].mean(0) for m in j])
        det.append([(y[m] > 0).mean(0) for m in j])
    cent = np.array(cent)
    det = np.array(det)
    out = []
    dic = {}
    for i, k in enumerate(labels):
        strength = np.min(cent[i] - np.max(np.delete(cent, i, axis=0), axis=0), axis=0)
        valid = (strength > 0.05) & (np.min(det[i], axis=0) >= 0.50)
        take = [j for j in np.argsort(-strength) if valid[j]][:12]
        dic[k] = [sym[col[j]] for j in take]
        for j in take:
            out.append(
                dict(
                    lineage=k,
                    rank=len([v for v in out if v["lineage"] == k]) + 1,
                    gene=sym[col[j]],
                    margin=strength[j],
                    control_score=cent[i, 0, j],
                    case_score=cent[i, 1, j],
                    donor_detection_min=min(det[i, :, j]),
                )
            )
    assert len(set(v["gene"] for v in out)) == len(out) and not (
        set(v["gene"] for v in out) & targets
    )
    write("reference.tsv", out)
    return dic


def extract():
    ref = reference()
    allgenes = sorted(targets | set(itertools.chain.from_iterable(ref.values())))
    files = {r["filename"]: r for r in rows(B / "multi/sources.tsv") if "GSE206621" in r["project"]}
    write("oral_sources.tsv", [v for v in files.values() if v["filename"].startswith("GSM")])
    spot = []
    for r in rows(B / "multi/spatial_qc.tsv"):
        if r["project"] != "GSE206621":
            continue
        sid = r["gsm"]

        def get(key):
            (v,) = [v for k, v in files.items() if k.startswith(sid) and k.endswith(key)]
            return getpath(v)

        with gzip.open(get("matrix.mtx.gz")) as f:
            x = mmread(f, spmatrix=True).tocsc()
        with gzip.open(get("features.tsv.gz"), "rt") as f:
            feat = [z.split("\t")[1] for z in f]
        with gzip.open(get("barcodes.tsv.gz"), "rt") as f:
            bar = [z.strip() for z in f]
        with gzip.open(get("positions_list.csv.gz"), "rt") as f:
            loc = {z[0]: tuple(map(int, z[1:4])) for z in csv.reader(f) if z[0] != "barcode"}
        assert x.shape == (len(feat), len(bar)) and x.min() >= 0
        x.sum_duplicates()
        x.eliminate_zeros()
        ums = x.sum(0).A1
        count = Counter(feat)
        mapped = {g: i for i, g in enumerate(feat) if count[g] == 1}
        mask = np.array([loc[t][0] == 1 for t in bar]) & (ums >= 500) & (np.diff(x.indptr) >= 200)
        ix = np.flatnonzero(mask)
        assert len(ix) == int(r["retained"]) and ums[ix].sum() == int(r["retained_umi"])
        sel = x[[mapped.get(g, 0) for g in allgenes]][:, ix].toarray().T
        for j, h in enumerate(ix):
            spot.append(
                dict(
                    gsm=sid,
                    technology=r["technology"],
                    status=r["condition"],
                    r=loc[bar[h]][1],
                    c=loc[bar[h]][2],
                    umi=ums[h],
                    **{g: sel[j, t] if g in mapped else "" for t, g in enumerate(allgenes)},
                )
            )
        print(sid, len(ix), len(mapped), flush=True)
    write("oral_counts.tsv.gz", spot)


if __name__ == "__main__":
    extract()
