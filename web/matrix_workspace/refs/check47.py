"""Source-removal sensitivity and independent scipy implementation for JavaScript parity tests."""

from build47 import *
from scipy.stats import rankdata
from collections import Counter

ref = json.loads((HERE / "reference47.json").read_text())
agg = np.load(HERE / "verify_aggregate.npz")
S0, N0, ix = agg["S"], agg["N"], agg["ix"]
assert [symbols[i] for i in ix] == ref["genes"]
assert centers(S0, N0, np.arange(len(ix))) == ref["clusters"]
A = data[ix].transpose(1, 2, 0)[:, :2, :].astype("d")
A = A[cols]
assert np.allclose(
    S0,
    csr_matrix((np.ones(len(ind)), (ind, np.arange(len(ind)))), shape=(len(rows), len(ind)))
    @ A[:, 0],
)
assert np.allclose(
    N0,
    csr_matrix((np.ones(len(ind)), (ind, np.arange(len(ind)))), shape=(len(rows), len(ind)))
    @ A[:, 1],
)
lineages = np.array(types)
subtypes = np.array([r[1] for r in rows])
group_id = np.array([sources[atlas._STUDIES[i]["project"]] for i in projects])


def z(v):
    r = rankdata(v, axis=1, method="average")
    r -= r.mean(axis=1, keepdims=True)
    return r / np.linalg.norm(r, axis=1, keepdims=True)


res = []
for gid in sorted(set(group_id)):
    test = group_id == gid
    take = np.where(test & (counts >= 100))[0]
    if not len(take):
        continue
    S, N = S0.copy(), N0.copy()
    for j in np.where(test)[0]:
        S[ind[j]] -= A[j, 0]
        N[ind[j]] -= A[j, 1]
    usable = np.where(np.any(N > 0, axis=1))[0]
    shared = np.all(N[usable] > 0, axis=0)
    for pid in np.unique(projects[take]):
        cols_test = take[projects[take] == pid]
        mask = shared & np.all(A[cols_test, 1] > 0, axis=0)
        if mask.sum() < 150:
            print("insufficient overlap", pid, mask.sum())
            continue
        candidate = z(S[usable][:, mask] / N[usable][:, mask])
        query = z(A[cols_test, 0][:, mask] / A[cols_test, 1][:, mask])
        cor = query @ candidate.T
        for q, j in enumerate(cols_test):
            order = usable[np.argsort(-cor[q])]
            top = order[0]
            r = np.sort(cor[q])[::-1]
            if not np.isfinite(r[0]):
                continue
            trivial = top == ind[j]
            correct = lineages[top] == lineages[ind[j]]
            named = correct and subtypes[top] == subtypes[ind[j]]
            gap = r[0] - r[np.where(lineages[order] != lineages[top])[0][0]]
            diff = np.where(
                (lineages[order] == lineages[top]) & (subtypes[order] != subtypes[top])
            )[0]
            gap2 = r[0] - r[diff[0]] if len(diff) else 99
            clear = bool((r[0] >= 0.35) & (gap >= 0.03) & (gap2 >= 0.03))
            res.append(
                dict(
                    source=gid,
                    project=int(pid),
                    cluster=rows[ind[j]][0],
                    reference=rows[top][0],
                    shared=int(mask.sum()),
                    n=int(counts[j]),
                    target_left=bool(ind[j] in usable),
                    correct_type=bool(correct),
                    same_name=bool(named),
                    same_cluster=bool(trivial),
                    rho=float(r[0]),
                    clear=clear,
                )
            )
with (HERE / "holdout47.tsv").open("w") as fo:
    w = csv.DictWriter(fo, list(res[0]), delimiter="\t")
    w.writeheader()
    w.writerows(res)


def tally(d):
    return dict(
        n=len(d),
        types=sum(k["correct_type"] for k in d),
        names=sum(k["same_name"] for k in d),
        codes=sum(k["same_cluster"] for k in d),
        projects=len(set(k["project"] for k in d)),
        sources=len(set(k["source"] for k in d)),
    )


report = {
    "selection": "Project-cluster means with at least 100 named profiles. All projects in each query source removed before recalculating expression centroids. Fixed markers and original labels still derive from the full atlas. Internal sensitivity only.",
    "n_available": int((counts >= 100).sum()),
    "overall": tally(res),
    "nearest": tally([r for r in res if r["clear"]]),
    "no_same_cluster": tally([r for r in res if not r["target_left"]]),
}
print(report)
write("holdout47.json", report)
