from overlap_hlca import *
from scipy import sparse as sp
from concurrent.futures import ProcessPoolExecutor
import multiprocessing

size = len(list(read("../core/genes.tsv")))


def project(task):
    key, ix = task
    path = here.parent / u[key]["path"]
    cols = np.load(here.parent / "core/units" / key / "genes.npy")
    uniq = np.bincount(cols[cols >= 0], minlength=size) == 1
    vec = np.flatnonzero((cols >= 0) & uniq[cols])
    A = sp.csr_matrix((np.ones(len(vec), "i4"), (vec, cols[vec])), shape=(len(cols), size))
    x = sp.load_npz(path / "X.npz")[ix].astype("i4")
    return key, (x @ A).tocsr(), uniq


def cos(a, b):
    denom = np.sqrt(a.multiply(a).sum(axis=1).A1 * b.multiply(b).sum(axis=1).A1)
    return a.multiply(b).sum(axis=1).A1 / np.maximum(denom, 1e-9)


def main():
    d = pd.read_pickle(".tmp/lung_candidates.pkl")
    d = d.rename(columns={"unit_h": "retained_unit", "local": "retained_row"})
    d["reason"] = (
        "paired HLCA " + d.study.astype(str) + " / " + d["sample"].astype(str) + " barcode overlap"
    )
    paths = ["unit", "row", "retained_unit", "retained_row", "reason"]
    d = d[paths]
    print("n", len(d))
    a = pd.read_csv("confirmed_rows.tsv.gz", sep="\t", dtype={"unit": str, "retained_unit": str})
    b = pd.read_csv(
        "confirmed_oral_lung_rows.tsv.gz", sep="\t", dtype={"unit": str, "retained_unit": str}
    )
    allq = pd.concat([a, b, d], ignore_index=True)
    samp = allq.groupby("reason").sample(n=72, random_state=547).copy().reset_index(drop=True)
    ids = defaultdict(list)
    for col, j in [("unit", "row"), ("retained_unit", "retained_row")]:
        for k, h in samp.groupby(col):
            ix = h[j].to_numpy()
            samp.loc[h.index, j] = np.arange(len(ix)) + len(ids[k])
            ids[k].extend(list(ix))
    with ProcessPoolExecutor(5, mp_context=multiprocessing.get_context("fork")) as p:
        z = {k: (x, v) for k, x, v in p.map(project, ids.items())}
    report = []
    for reason, h in samp.groupby("reason"):
        s = [
            sp.vstack([z[k][0][i] for k, i in zip(h[a], h[b])]).astype("f")
            for a, b in [("unit", "row"), ("retained_unit", "retained_row")]
        ]
        valid = np.stack([z[k][1] for k in set(h.unit) | set(h.retained_unit)]).all(axis=0)
        x, y = [xx[:, valid] for xx in s]
        for v in (x, y):
            v.data = np.log1p(v.data)
        paired = cos(x, y)
        shuffle = cos(x, y[np.roll(np.arange(len(h)), 1)])
        report.append(
            dict(
                reason=reason,
                n=len(h),
                genes=valid.sum(),
                median_cosine=np.median(paired),
                p10_cosine=np.quantile(paired, 0.1),
                shuffled=np.median(shuffle),
                min_cosine=paired.min(),
                pct_gt_0_8=(paired > 0.80).mean(),
            )
        )
    r = pd.DataFrame(report)
    r.to_csv("overlap_validation.tsv", sep="\t", index=False)
    print(r.sort_values("median_cosine").head(7).to_string(), flush=True)
    accepted = r[r.median_cosine > 0.8].reason
    d = d[d.reason.isin(accepted)]
    assert (
        not d.duplicated(["unit", "row"]).any()
        and not d.duplicated(["retained_unit", "retained_row"]).any()
    )
    d.to_csv(
        "confirmed_hlca_extra_rows.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "compresslevel": 1},
    )
    print("accepted", len(d))


if __name__ == "__main__":
    main()
