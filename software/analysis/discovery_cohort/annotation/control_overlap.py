"""Compare GEO reference expression matrices; report only cohort-level metrics."""

from pathlib import Path
import os, itertools, gzip, csv, sqlite3, hashlib

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

root = Path(__file__).resolve().parent
reg = Path(
    os.environ.get("HIMO_REGISTRY", root.parents[1] / "source_registry" / "source_registry.sqlite")
).resolve()
db = sqlite3.connect(reg.as_uri() + "?mode=ro&immutable=1", uri=True)


def read(g, n):
    p = "GEO/" + g
    [(path, file_id)] = db.execute(
        "SELECT DISTINCT review_path,file_id FROM v_project_files WHERE project=? AND name LIKE '%series_matrix%'",
        (p,),
    ).fetchall()
    ids = {
        s
        for (s,) in db.execute(
            "SELECT sample_id FROM geo_samples WHERE project=? AND group_label='healthy_label' AND platform='GPL13158'",
            (p,),
        )
    }
    assert len(ids) == n
    with gzip.open(path, "rb") as f:
        for l in f:
            if l.startswith(b"!Sample_data_processing"):
                proc = set(s.strip('"') for s in l.decode().strip().split("\t")[1:])
                assert len(proc) == 1 and "RMA" in next(iter(proc))
            if l.startswith(b"!series_matrix_table_begin"):
                break
        columns = [s.strip('"') for s in next(f).decode().strip().split("\t")[1:]]
        pos = [i for i, s in enumerate(columns) if s in ids]
        assert len(pos) == n and len(columns) == len(set(columns))
        coded = dict(
            db.execute(
                "SELECT sample_id,donor_id FROM geo_samples WHERE project=? AND group_label='healthy_label' AND platform='GPL13158'",
                (p,),
            )
        )
        headers[g] = [coded[columns[ix]] for ix in pos]
        probes = []
        v = []
        avg = []
        for l in f:
            if l.startswith(b"!series_matrix_table_end"):
                break
            probe, _, data = l.partition(b"\t")
            probes.append(probe.strip(b'"').decode())
            row = np.fromstring(data.strip(), sep="\t")
            assert len(row) == len(columns) and np.isfinite(row).all()
            v.append(row[pos])
            avg.append(row.mean())
        assert len(probes) == len(set(probes)) == 54715
        print(g, n, len(probes), len(columns), flush=True)
        v = np.asarray(v)
        avg = np.asarray(avg)
        return probes, v, avg, file_id, next(iter(proc)), len(columns)


def vectors(x, mode):
    p, v, m, *_ = x
    y = v.copy()
    if mode == "control_mean":
        y -= v.mean(1, keepdims=True)
    if mode == "all_mean":
        y -= m[:, None]
    y -= y.mean(0)
    y /= np.linalg.norm(y, axis=0)
    return y


headers = {}
sets = {"GSE92415": 21, "GSE206285": 18, "GSE207022": 23, "GSE79149": 10}
x = {g: read(g, n) for g, n in sets.items()}
ref = x["GSE92415"][0]
assert all(set(ref) == set(p[0]) for p in x.values())
with (root / "control_sources.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow("project platform file_id n_controls n_all n_probes processing".split())
    for g, (p, y, m, k, z, c) in x.items():
        ix = {v: i for i, v in enumerate(p)}
        idx = [ix[v] for v in ref]
        x[g] = (ref, y[idx], m[idx])
        w.writerow([g, "GPL13158", k, sets[g], c, len(ref), z])
u = {
    p
    for g, p, s, st in list(csv.reader(gzip.open(root / "array_map.tsv.gz", "rt"), delimiter="\t"))[
        1:
    ]
    if g == "GPL13158" and st == "unique"
}
masks = {"all": np.ones(len(ref), dtype=bool), "unique": np.array([p in u for p in ref])}
out = []
for g, h in itertools.combinations(x, 2):
    for scope, mask in masks.items():
        a = x[g][1][mask]
        b = x[h][1][mask]
        ah = {hashlib.sha256(r.tobytes()).hexdigest() for r in a.T}
        bh = {hashlib.sha256(r.tobytes()).hexdigest() for r in b.T}
        for mode in ["control_mean", "all_mean", "raw"]:

            def mat(project):
                _, v, m = x[project]
                return vectors((None, v[mask], m[mask]), mode)

            corr = mat(g).T @ mat(h)
            peak = corr.max(axis=1)
            peakb = corr.max(axis=0)
            i = np.arange(len(peak))
            j = corr.argmax(axis=1)
            mu = peak[corr.argmax(axis=0)[j] == i]
            row = [
                g,
                h,
                sets[g],
                sets[h],
                scope,
                mask.sum(),
                mode,
                len(ah & bh),
                len(mu),
                *(sum(mu > q) for q in [0.8, 0.9, 0.95, 0.99]),
                *(
                    round(float(f), 6)
                    for f in [peak.max(), np.median(peak), np.median(peakb), np.median(corr)]
                ),
            ]
            print(*row, flush=True)
            out.append(row)
with (root / "control_overlap.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        "study_a study_b n_controls_a n_controls_b scope n_probes centering exact_vectors n_mutual n_mutual_gt_080 n_mutual_gt_090 n_mutual_gt_095 n_mutual_gt_099 highest_r median_best_a median_best_b median_all_r".split()
    )
    w.writerows(out)
# Robustness across disjoint genes. No sample mappings leave memory.
symbols = {
    p: s
    for g, p, s, st in list(csv.reader(gzip.open(root / "array_map.tsv.gz", "rt"), delimiter="\t"))[
        1:
    ]
    if g == "GPL13158" and st == "unique"
}
splits = np.array(
    [hashlib.sha256(symbols[p].encode()).digest()[0] % 2 if p in symbols else -1 for p in ref]
)


def pairset(g, h, mask):
    def z(q):
        _, v, m = x[q]
        return vectors((None, v[mask], m[mask]), "control_mean")

    r = z(g).T @ z(h)
    a = r.argmax(axis=1)
    b = r.argmax(axis=0)
    key = {(i, j) for i, j in enumerate(a) if b[j] == i}
    return key, r


positions = []
codechecks = []
for g, h in itertools.combinations(x, 2):
    p0, r0 = pairset(g, h, splits == 0)
    p1, r1 = pairset(g, h, splits == 1)
    pf, rf = pairset(g, h, splits >= 0)
    keep = pf & p0 & p1
    gh = {c for c in headers[g] if c}
    hh = {c for c in headers[h] if c}
    nmatch = sum(bool(headers[g][i]) and headers[g][i] == headers[h][j] for i, j in keep)
    codechecks.append([g, h, len(gh), len(hh), len(gh & hh), len(keep), nmatch])
    v = [rf[i, j] for i, j in sorted(keep)]
    s = [rf[i, j] - np.max(np.delete(rf[i], j)) for i, j in sorted(keep)]
    q = lambda x: round(float(x), 5)
    row = [
        g,
        h,
        sum(splits == 0),
        sum(splits == 1),
        len(pf),
        len(p0),
        len(p1),
        len(keep),
        *(map(q, (min(v), np.median(v), max(v), np.median(s))) if keep else [""] * 4),
    ]
    print("split", row, flush=True)
    positions.append(row)
with (root / "control_stability.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        "study_a study_b n_probes_set1 n_probes_set2 mutual_all mutual_set1 mutual_set2 concordant_all_three min_r median_r max_r median_r_gap_to_second_best_a".split()
    )
    w.writerows(positions)
with (root / "control_codes.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        "study_a study_b n_codes_a n_codes_b n_shared_codes n_stable_mutual n_stable_matching_published_codes".split()
    )
    w.writerows(codechecks)
