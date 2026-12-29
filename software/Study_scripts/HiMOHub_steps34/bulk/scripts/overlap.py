"""Same-platform chip screen, no sample identity or phenotype inferred from correlations."""

from common import *
from concurrent.futures import ThreadPoolExecutor
import itertools

job = read("design.tsv")
old = {
    x["project"]: x
    for path in [p3, p3b, pf]
    for x in read(path / "bulk/contrasts.tsv")
    if x["assay"] == "array"
}
for x in q(
    'select distinct project,technology,filename,file_id from v_scores where technology like "GPL%"'
):
    x["platform"] = x["technology"]
    old[x["project"]] = x
new = {
    x["project"]: x
    for x in job
    if x["assay"] == "array" and (work / (x["contrast"] + ".info.tsv")).exists()
}
byplatform = defaultdict(list)
for p, r in {**old, **new}.items():
    byplatform[r["platform"]].append(p)
ids = defaultdict(set)
for x in read(p2 / "design/samples.tsv"):
    ids[x["project"]].add(x["sample_id"])
for folder in (p3, p3b, pf):
    m = {x["contrast"]: x["project"] for x in read(folder / "bulk/contrasts.tsv")}
    for x in read(folder / "bulk/membership.tsv"):
        ids[m[x["contrast"]]].add(x["sample_id"])
m = {x["contrast"]: x["project"] for x in job if (work / (x["contrast"] + ".info.tsv")).exists()}
for x in read(work / "samples.tsv"):
    if x["contrast"] in m:
        ids[m[x["contrast"]]].add(x["sample_id"])


def load(p):
    path = work / (p[7:] + ".gz") if p in new else path_for(old[p]["file_id"])
    cache = work / (p[7:] + ".npz")
    if not cache.exists():
        with gzip.open(path, "rt", errors="replace") as f:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
            h = [s.strip('"') for s in next(f).rstrip().split("\t")[1:]]
            features = []
            data = []
            for line in f:
                if line.startswith("!"):
                    break
                row = line.rstrip("\n\r").split("\t")
                if len(row) != len(h) + 1:
                    continue
                v = []
                for s in row[1:]:
                    try:
                        v.append(float(s))
                    except ValueError:
                        v.append(np.nan)
                data.append(v)
                features.append(row[0].strip('"'))
                if len(data) >= 2500:
                    break
        np.savez(cache, features=np.array(features), x=np.array(data), h=np.array(h))
    with np.load(cache) as obj:
        h, I, X = obj["h"].tolist(), obj["features"], obj["x"]
        used = sorted(set(h) & ids[p])
        if len(used) < len(ids[p]):
            print("not in header", p, len(used), len(ids[p]), flush=True)
        if not used:
            return np.array([]), np.zeros((0, 0))
        A = X[:, [h.index(k) for k in used]]
        keep = np.isfinite(A).all(axis=1)
        I = I[keep]
        A = A[keep]
        if len(A) and np.quantile(A, 0.99) > 60:
            A = np.log2(1 + np.maximum(0, A))
        return I, A


def norm(m):
    m = m - m.mean(axis=1, keepdims=True)
    m -= m.mean(axis=0, keepdims=True)
    return m / np.maximum(np.linalg.norm(m, axis=0, keepdims=True), 1e-14)


out = []
for pl, ps in sorted(byplatform.items()):
    if not any(p in new for p in ps) or len(ps) < 2:
        continue
    with ThreadPoolExecutor(3) as ex:
        data = dict(zip(ps, ex.map(load, ps)))
    for a, b in itertools.combinations(ps, 2):
        if a not in new and b not in new:
            continue
        ka, A = data[a]
        kb, B = data[b]
        shared, ia, ib = np.intersect1d(ka, kb, return_indices=True)
        row = dict(
            platform=pl,
            a=a,
            b=b,
            n_probe=len(ia),
            best_r="",
            near_identity="",
            high_r_reciprocal="",
        )
        if len(ia) >= 500:
            X, Y = A[ia], B[ib]
            r = norm(X).T @ norm(Y)
            w = np.nonzero((r.argmax(0)[r.argmax(1)] == np.arange(r.shape[0])) & (r.max(1) > 0.85))[
                0
            ]
            row.update(
                best_r=round(r.max(), 6),
                near_identity=int((r.max(1) > 0.999).sum()),
                high_r_reciprocal=len(w),
            )
            if len(w):
                print(row, flush=True)
        out.append(row)
    print(pl, len(ps), len(out), flush=True)
write("array_overlap_review.tsv", out)
