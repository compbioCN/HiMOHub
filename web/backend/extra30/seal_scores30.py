"""Reconcile all stored score rows with reference atlas project sizes and complete, measured feature sets."""

from pathlib import Path
import json, numpy as np, sys, csv, time
from extra_service30 import D, P, H, study, book

sys.path.insert(0, str(P))
from perstudy import service as sc


def verify():
    rows = []
    terms = book()["terms"][:50]
    for i in range(260):
        path = D / str(i)
        good = sc._COVER[[u for u, off, n in sc._UNITS[i]]].all(axis=0)
        predicted = [k for k, (term, link, g) in enumerate(terms) if good[g].mean() >= 0.8]
        if "--wait" in sys.argv:
            for _ in range(900):
                if (path / "hall.json").exists():
                    break
                time.sleep(1)
        ids = json.loads((path / "hall.json").read_text())
        v = np.load(path / "hall.npy", mmap_mode="r")
        assert ids == predicted
        n = study(i)["n"]
        assert v.shape == (len(ids), n)
        assert np.isfinite(v).all() and np.min(v) >= 0
        k = ids[-1]
        gene = [g for g in terms[k][2] if good[g]]
        with np.load(sc.path(i) / "genes.npz") as z:
            assert all(z["measured"][gene] == n)
            expected = z["sum"][gene].sum() / len(gene)
        observed = v[-1].sum(dtype="d")
        assert np.isclose(expected, observed, rtol=1.0e-5, atol=1.0e-6)
        rows.append(
            dict(
                id=i,
                project=study(i)["project"],
                profiles=n,
                hallmark_sets=len(ids),
                scores=n * len(ids),
                last_signature=terms[k][0],
                all_cell_sum=observed,
                expected_sum=expected,
            )
        )
    assert sum(r["profiles"] for r in rows) == 23031807
    assert sum(r["hallmark_sets"] for r in rows) == 12706
    with (H / "score_coverage.tsv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    stats = dict(
        projects=len(rows),
        profiles=sum(r["profiles"] for r in rows),
        sets=sum(r["hallmark_sets"] for r in rows),
        scores=sum(r["scores"] for r in rows),
        complete=sum(r["hallmark_sets"] == 50 for r in rows),
    )
    print(stats)
    m = json.loads((D / "summary.json").read_text())
    m["hallmark"] = stats
    (D / "summary.new").write_text(json.dumps(m))
    (D / "summary.new").replace(D / "summary.json")


if __name__ == "__main__":
    verify()
