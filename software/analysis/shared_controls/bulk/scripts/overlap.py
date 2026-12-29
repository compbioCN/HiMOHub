"""Cross-batch array screen by same-platform probe values, no expression-based re-labeling."""

from common import *
from sel import *
import json

work = Path(os.getenv("HIMO_WORK", "work"))
new = {x["project"]: x for x in read("design.tsv") if x["assay"] == "array"}
new["GEO/GSE87466"] = dict(platform="GPL13158")
old = {x["project"]: x for x in read(p3 / "bulk/contrasts.tsv") if x["assay"] == "array"}
for x in q(
    'select distinct project,technology,filename,file_id from v_scores where technology like "GPL%"'
):
    x["platform"] = x["technology"]
    old[x["project"]] = x
byplatform = collections.defaultdict(list)
for pr, r in {**old, **new}.items():
    byplatform[r["platform"]].append(pr)
risks = []
raw = []


def data(pr):
    g = int(pr[7:])
    if pr in new:
        p = work / f"{g}.src"
    else:
        (r,) = [x for x in files(g) if x["file_id"] == old[pr]["file_id"]]
        p = Path(r["review_path"])
        p = p if p.is_absolute() else p1 / p
    # a common 2,048 probe *preview* for matching high correlations; conservative flag, not identification
    with gzip.open(p, "rt", errors="replace") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):
                break
        h = next(f).rstrip().split("\t")[1:]
        features = []
        rows = []
        for l in f:
            if l.startswith("!"):
                break
            x = l.rstrip("\n\r").split("\t")
            try:
                r = [float(v) for v in x[1:]]
            except ValueError:
                continue
            if len(r) != len(h) or not all(np.isfinite(r)):
                continue
            features.append(x[0].strip('"'))
            rows.append(r)
            if len(rows) >= 2048:
                break
    x = np.array(rows, dtype=float)
    if np.quantile(x, 0.99) > 60:
        x = np.log2(1 + np.maximum(0, x))
    return np.array(features), x


def norm(m):
    m = m - m.mean(axis=1, keepdims=True)
    m -= m.mean(axis=0, keepdims=True)
    return m / np.linalg.norm(m, axis=0, keepdims=True)


for pl, ps in sorted(byplatform.items()):
    if not any(p in new for p in ps):
        continue
    data_set = {p: data(p) for p in ps}
    for i, a in enumerate(ps):
        for b in ps[:i]:
            if a not in new:
                continue
            ka, A = data_set[a]
            kb, B = data_set[b]
            shared, ia, ib = np.intersect1d(ka, kb, return_indices=True)
            if len(ia) < 500:
                raw.append(
                    dict(
                        platform=pl,
                        a=a,
                        b=b,
                        n_probe=len(ia),
                        best_r="",
                        near_identity="",
                        high_r_reciprocal="",
                    )
                )
                continue
            X, Y = A[ia], B[ib]
            r = norm(X).T @ norm(Y)
            w = np.nonzero((r.argmax(0)[r.argmax(1)] == np.arange(r.shape[0])) & (r.max(1) > 0.85))[
                0
            ]
            near = int((r.max(1) > 0.999).sum())
            row = dict(
                platform=pl,
                a=a,
                b=b,
                n_probe=len(ia),
                best_r=round(r.max(), 6),
                near_identity=near,
                high_r_reciprocal=len(w),
            )
            raw.append(row)
            if len(w) > 0 or near:
                risks.append(row)
    print(pl, len(ps), len(raw), len(risks), flush=True)
write("array_overlap_review.tsv", raw)
print(risks)
