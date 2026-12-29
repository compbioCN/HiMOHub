"""Aggregate sample-reuse checks only. Output no pair assignments or donor labels."""

from scan import *
import numpy as np

os.umask(0o077)
d = connect()
group = ["GEO/GSE206285", "GEO/GSE207022", "GEO/GSE92415"]


def read_reference(p):
    samples = {
        sid
        for (sid,) in d.execute(
            "select sample_id from geo_samples where project=? and group_label='healthy_label'",
            (p,),
        )
    }
    (path,) = d.execute(
        "select review_path from v_project_files where project=? and name like '%series_matrix%' and disposition='screened'",
        (p,),
    ).fetchone()
    with gzip.open(path, "rt") as z:
        for s in z:
            if s.startswith("!series_matrix_table_begin"):
                break
        cols = next(z).rstrip().replace('"', "").split("\t")
        target = [i for i, v in enumerate(cols) if v in samples]
        assert len(target) == len(samples)
        names = []
        vals = []
        for s in z:
            if s.startswith("!series_matrix_table_end"):
                break
            v = s.rstrip("\n\r").split("\t")
            assert len(v) == len(cols)
            names.append(v[0].strip('"'))
            vals.append([v[i] for i in target])
        assert len(names) == len(set(names))
        print(p, len(names), len(target), flush=True)
        del target
    return {n: i for i, n in enumerate(names)}, np.array(vals, dtype="f8")


out = []
collect = {p: read_reference(p) for p in group}
for i, p in enumerate(group):
    for q in group[i + 1 :]:
        ids, x = collect[p]
        ids2, y = collect[q]
        rows = sorted(set(ids) & set(ids2))
        a = x[[ids[k] for k in rows]]
        b = y[[ids2[k] for k in rows]]
        keep = np.all(np.isfinite(a), axis=1) & np.all(np.isfinite(b), axis=1)
        a = a[keep]
        b = b[keep]
        identical = len(set(t.tobytes() for t in a.T) & set(t.tobytes() for t in b.T))
        norm = lambda v: (v - v.mean(axis=1)[:, None])
        A = norm(a)
        B = norm(b)
        cor = np.corrcoef(A.T, B.T)[: A.shape[1], A.shape[1] :]
        assert np.isfinite(cor).all()
        mutual = [cor[i, j] for i, j in enumerate(cor.argmax(1)) if cor[:, j].argmax() == i]
        out.append(
            [
                p,
                q,
                a.shape[1],
                b.shape[1],
                a.shape[0],
                identical,
                len(mutual),
                int(sum(x > 0.95 for x in mutual)),
                float(cor.max()),
                float(np.median(cor.max(axis=1))),
            ]
        )
        print(out[-1], flush=True)
with (R / "reference_overlap.tsv").open("w") as ip:
    w = csv.writer(ip, delimiter="\t", lineterminator="\n")
    w.writerow(
        "project_a project_b healthy_gsm_a healthy_gsm_b n_common_features n_exact_vectors n_mutual n_mutual_over_095 max_centered_r median_best_centered_r_a_to_b".split()
    )
    w.writerows(out)
