"""Audit the frozen reference, independent demo calculations and sparse edge cases."""

import csv
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
from scipy.spatial.distance import cdist
from scipy.special import softmax

from engine51 import REF, analyze

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent / "audit"
REL = HERE.parents[1] / "reference_atlas/release"
sys.path.insert(0, str(REL))
from open_atlas import fetch, summary


def assert_close(x, y, tol=1e-6):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol, equal_nan=True)


def reference_checks(ref, arrays):
    with summary() as db:
        counts = dict(db.execute("SELECT cluster,n FROM analysis_clusters"))
    assert counts == {r["cluster"]: r["n"] for r in ref["atlas"]}
    assert len(counts) == 258 and sum(counts.values()) == 23031807
    assert len({r["type"] for r in ref["atlas"]}) == 33
    assert set(arrays["cluster"]) == set(range(258))
    assert len(arrays["cluster"]) == len(arrays["xy"]) == len(arrays["study"]) == 8993
    assert len(json.loads((REF / "background51.json").read_text())["points"]) == 30862
    q = analyze(sp.csr_matrix(arrays["means"]), ref["genes"], list(counts), "lognorm")
    assert all(r["cluster"] == r["id"] and r["similarity"] == 1 for r in q["cells"])
    assert all(r["donors"] >= 3 and r["profiles"] >= r["donors"] * 10 for r in ref["diseases"])
    # Rebuild one case reference independently from measured reference atlas values.
    u = list(csv.DictReader((REL / "units.tsv").open(), delimiter="\t"))
    j = next(i for i, v in enumerate(u) if int(v["start"]) == 10855197)
    a = fetch(int(u[j]["start"]), int(u[j]["stop"]))
    assert a.n_obs == 11090
    obs = a.obs
    keep = (
        (obs.lineage == "Plasma")
        & (obs.reference_class == "case")
        & (obs.diagnosis_code == "03.04")
    )
    groups = [np.where(keep & (obs.donor == s))[0] for s in set(obs.donor[keep])]
    groups = [idx for idx in groups if len(idx) >= 10]
    assert len(groups) == 4 and sum(map(len, groups)) == 50
    measurable = sp.load_npz(REL / "measured_genes.npz").getrow(j).indices
    gene = {a.var_names[g].upper(): g for g in measurable}
    xs = np.mean([np.asarray(a.X[idx].astype("f8").mean(axis=0)).ravel() for idx in groups], axis=0)
    raw = []
    for p in ref["programs"]:
        v = [xs[gene[g.upper()]] for g in p["genes"] if g.upper() in gene]
        raw.append(np.mean(v) if len(v) >= 0.8 * len(p["genes"]) else np.nan)
    record = next(
        z
        for z in ref["diseases"]
        if z["type"] == "Plasma cells / plasmablasts" and z["code"] == "03.04"
    )
    direct = np.array(record["values"], float)
    assert_close(raw, direct, 1e-4)
    return dict(
        selfMatches=258,
        directCaseProfiles=50,
        directCaseDonors=4,
        directCasePrograms=int(np.isfinite(direct).sum()),
        directCaseMaxError=float(np.nanmax(np.abs(raw - direct))),
    )


def demo_checks(ref, arrays):
    x = ad.read_h5ad(HERE / "examples51/demo.h5ad")
    before = x.X.copy()
    report = analyze(x.X, x.var_names, x.obs_names)
    assert (x.X != before).nnz == 0
    (AUDIT / "engine51_demo.json").write_text(
        json.dumps(report, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    )
    rows = report["cells"]
    truth = list(csv.DictReader((AUDIT / "demo51_labels.tsv").open(), delimiter="\t"))
    assert [d["id"] for d in rows] == [d["cell_id"] for d in truth]
    # Deliberately dense for this small independent test only.
    v = before.toarray().astype(float)
    y = np.log1p(10000.0 * v / v.sum(axis=1, keepdims=True))
    genes = {s.upper(): i for i, s in enumerate(x.var_names)}
    expected = []
    for p, r in zip(ref["programs"], report["programs"], strict=True):
        j = [genes[s.upper()] for s in p["genes"] if s.upper() in genes]
        assert len(j) == r["matched"] and len(p["genes"]) == r["total"] and r["available"]
        expected.append(y[:, j].mean(axis=1))
    expected = np.stack(expected, axis=1)
    assert_close(expected, report["scores"], 5.1e-8)
    assert_close(expected.mean(axis=0), [p["mean"] for p in report["programs"]], 5.1e-8)
    normalized = analyze(sp.csc_matrix(y), x.var_names, x.obs_names, "lognorm")
    assert normalized["cells"] == rows and normalized["scores"] == report["scores"]
    # Verify winning clusters and coordinates with SciPy weighted cosine and softmax.
    mu = arrays["means"].astype(float)
    colweight = (mu.mean(axis=0) + 0.03) ** (-0.25)

    def center(a):
        return (a - a.mean(axis=1, keepdims=True)) * colweight

    obs = center(y[:, [genes[g.upper()] for g in ref["genes"]]])
    sim = 1 - cdist(obs, center(mu), metric="cosine")
    assert_close(sim.max(axis=1), [d["similarity"] for d in rows])
    for j, k in enumerate(sim.argmax(axis=1)):
        assert rows[j]["cluster"] == ref["atlas"][k]["cluster"]
        loc = np.where(arrays["cluster"] == k)[0]
        s = 1 - cdist(obs[j : j + 1], center(arrays["local"][loc]), metric="cosine")[0]
        rank = np.argsort(-s, kind="stable")[:5]
        xy = softmax(s[rank] / 0.03) @ arrays["xy"][loc[rank]]
        assert_close(xy, [rows[j]["x"], rows[j]["y"]], 5.01e-6)
    comparisons = 0
    matches = 0
    for cls in report["types"]:
        t = cls["type"]
        ix = [
            i
            for i, row in enumerate(rows)
            if row["type"] == t and row["status"] != "Ambiguous class"
        ]
        if not ix:
            continue
        refs = [r for r in ref["diseases"] if r["type"] == t]
        raw = np.asarray([r["values"] for r in refs], float)
        mask = np.isfinite(raw).all(axis=0)
        q = expected[ix][:, mask]
        sim = 1 - cdist(
            np.sqrt(np.vstack((q, q.mean(axis=0)))), np.sqrt(raw[:, mask]), metric="cosine"
        )
        for j, i in enumerate(ix):
            assert rows[i]["disease"] == refs[sim[j].argmax()]["disease"]
            assert_close(sim[j].max(), rows[i]["diseaseScore"])
            matches += 1
        results = [p for p in report["diseases"] if p["type"] == t]
        for r, j in zip(results, np.argsort(-sim[-1]), strict=True):
            assert (
                r["disease"] == refs[j]["disease"]
                and r["programs"] == mask.sum()
                and r["n"] == len(ix)
            )
            assert_close(sim[-1, j], r["similarity"])
            comparisons += 1
    out = dict(
        n=x.n_obs,
        matched=report["meta"]["confident"],
        scores=int(expected.size),
        memberships=sum(r["matched"] for r in report["programs"]),
        maxScoreError=float(np.abs(expected - report["scores"]).max()),
        projections=len(rows),
        cellDiseaseScores=matches,
        classDiseaseScores=comparisons,
        broad=sum(r["cluster"].split(".")[0] == v["lineage"] for r, v in zip(rows, truth)),
        subtype=sum(r["subtype"] == v["subtype"] for r, v in zip(rows, truth)),
        cluster=sum(r["cluster"] == v["cluster"] for r, v in zip(rows, truth)),
    )
    assert (out["broad"], out["subtype"], out["cluster"]) == (118, 96, 94)
    return out


def edge_checks(ref, arrays):
    symbols = ref["genes"]
    centroid = arrays["means"][0]
    # Tiny overlap, empty and constant cells, fewer than 20 nonzero markers.
    partial = analyze(sp.csr_matrix(centroid[:149].reshape(1, -1)), symbols[:149], ["a"], "lognorm")
    assert partial["cells"][0]["status"] == "Insufficient markers"
    data = np.vstack([np.zeros(len(symbols)), np.ones(len(symbols)), np.arange(len(symbols)) < 19])
    result = analyze(sp.csr_matrix(data), symbols, ["a", "b", "c"])
    assert [r["status"] for r in result["cells"]] == [
        "Insufficient markers",
        "Low similarity",
        "Insufficient markers",
    ]
    assert all(v is None for row in result["scores"][:2] for v in row)
    assert all(c["type"] == c["x"] == c["y"] == c["disease"] == None for c in result["cells"])
    # Exactly 80% of the first 30-member program, then a case-insensitive duplicate.
    genes = ref["programs"][0]["genes"][:24] + ["extra" + str(i) for i in range(80)]
    for duplicate in (False, True):
        if duplicate:
            genes.append(" " + genes[0].lower() + " ")
        row = sp.csr_matrix(np.arange(len(genes)).reshape(1, -1))
        result = analyze(row, genes, ["cell"])
        assert result["programs"][0]["matched"] == 24 - int(duplicate)
        assert (result["scores"][0][0] is None) == duplicate
    # Verify aliases, arbitrary row and gene order, chunk transitions, and sparse zeros.
    idx = np.arange(525) % 258
    x = arrays["means"][idx, ::-1]
    result = analyze(
        sp.csr_matrix(x), [s.lower() for s in symbols[::-1]], list(range(len(x))), "lognorm"
    )
    assert all(r["cluster"] == ref["atlas"][k]["cluster"] for r, k in zip(result["cells"], idx))
    for value in (-1.0, np.nan, np.inf, 0.1):
        try:
            analyze(sp.csr_matrix([[value]]), ["g"], ["a"])
        except ValueError:
            continue
        raise AssertionError("Accepted an invalid value")
    json.dumps(result, allow_nan=False)
    return dict(chunkedRows=len(idx), invalidValues=4, coverageBoundary=True, abstentions=True)


if __name__ == "__main__":
    ref = json.loads((REF / "reference51.json").read_text())
    with np.load(REF / "centers51.npz") as f:
        arrays = {k: f[k] for k in f}
    out = dict(
        reference=reference_checks(ref, arrays),
        demo=demo_checks(ref, arrays),
        edges=edge_checks(ref, arrays),
    )
    print(out)
    (AUDIT / "engine51_checks.json").write_text(json.dumps(out, indent=2) + "\n")
