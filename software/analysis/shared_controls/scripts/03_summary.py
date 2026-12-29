from atlasio import *
import numpy as np
from scipy.sparse import load_npz
from collections import Counter, defaultdict

root = Path("analysis")
diag = {r["disease_id"]: r["disease"] for r in rows(P1 / "tables/diseases.tsv")}
panel = {r["symbol"] for r in rows("scripts/frozen_panel.tsv")} | {"FGF13", "PRKAA2"}
jobs = studies()
assert len(set(jobs)) == len(jobs)
qcdict = {}
matched = {}
summ = []
comparisons = []
tests = []
markers = []
compo = []
sourcefiles = set()
notes = []
old = {
    x["donor"]: int(x["kept"]) for x in rows(P3 / "analysis/AD_skin/qc.tsv") if x["arm"] == "case"
}
counts = Counter()
byLabel = Counter()
for j in jobs:
    p = root / j
    (a,) = rows(p / "summary.tsv")
    assert a["job"] == j
    v = list(rows(p / "qc.tsv"))
    w = list(rows(p / "pseudobulk.tsv"))
    A = load_npz(p / "counts.npz")
    assert A.shape == (len(w), int(a["genes"])) and A.sum() == int(a["total_umi"])
    assert np.array_equal(A.sum(axis=1).A1, [int(x["umi"]) for x in w])
    assert sum(int(x["cells"]) for x in w) == int(a["kept"]) == sum(int(x["kept"]) for x in v)
    dose = {x["donor"]: x for x in v}
    assert len(dose) == len(v)
    if a["adjust"] == "paired":
        both = set(x["pair"] for x in v if x["arm"] == "case" and int(x["kept"]) >= 100) & set(
            x["pair"] for x in v if x["arm"] == "control" and int(x["kept"]) >= 100
        )
    good = set(
        x["donor"] for x in v if int(x["kept"]) >= 100 and ("pair" not in x or x["pair"] in both)
    )
    for arm in ("case", "control"):
        xx = [x for x in v if x["arm"] == arm]
        aa = [x for x in xx if x["donor"] in good]
        a[arm + "_input"] = len(xx)
        a[arm + "_pass"] = len(aa)
        a[arm + "_cells"] = sum(int(x["kept"]) for x in aa)
    n = 0
    for x in v:
        d = x["donor"]
        u = (a["source"], x.get("pair", d))
        unit = a["suspension"]
        if j in ("CD_LP", "CD_EP", "CD_stroma"):
            u = ("Kong_TI", d)
        if j in ("Emp_immune", "Emp_nonimmune"):
            u = ("Emphysema", d)
        key = (a["source"], d)
        val = (u, unit, int(x["eligible"]), int(x["kept"]), d in good)
        if key in qcdict:
            assert val == qcdict[key], (j, key, val, qcdict[key])
        else:
            qcdict[key] = val
            n += int(x["kept"]) if d in good else 0
        if j == "AD_paired" and x["arm"] == "case":
            assert old[x["pair"]] == int(x["kept"])
            matched[x["pair"]] = old[x["pair"]]
    for x in rows(p / "cell_types.tsv"):
        k = (a["source"], x["donor"], x["lineage"], x["cell_type"])
        if k in counts:
            assert counts[k] == int(x["kept"])
        else:
            counts[k] = int(x["kept"])
            byLabel[(a["source"], x["lineage"], x["cell_type"])] += int(x["kept"])
    ts = list(rows(p / "main_tests.tsv"))
    cc = list(rows(p / "main_composition.tsv"))
    tests += ts
    compo += cc
    found = Counter()
    if (p / "main_evidence.tsv.gz").exists():
        for x in rows(p / "main_evidence.tsv.gz"):
            found[x["lineage"]] += 1
            if x["symbol"] in panel:
                markers.append(x)
    assert all(found[t["lineage"]] == int(t["n_test"]) for t in ts)
    summ.append(a)
    comparisons.append(
        dict(
            job=j,
            source=a["source"],
            disease_id=a["disease_id"],
            disease=diag[a["disease_id"]],
            tissue=a["tissue"],
            role=role(j),
            group=a["selection"],
            adjust=a["adjust"],
            unit=unit,
            n1=a["case_pass"],
            n0=a["control_pass"],
            cells1=a["case_cells"],
            cells0=a["control_cells"],
            dedup_contribution=n,
            tests=len(found),
            gene_rows=sum(found.values()),
            broad_proportions=sum(t["scope"] == "broad" and t["status"] == "ok" for t in cc),
        )
    )
assert sum(counts.values()) == sum(v[3] for v in qcdict.values())
save(root / "summary.tsv", summ)
save(root / "tests.tsv", tests)
save(root / "markers.tsv", markers)
save(root / "composition.tsv", compo)
save(root / "design.tsv", comparisons)
save(
    root / "annotation_map.tsv",
    [dict(source=k[0], lineage=k[1], cell_type=k[2], cells=v) for k, v in sorted(byLabel.items())],
)


def stats(vals):
    return dict(
        input=sum(x[2] for x in vals),
        qc=sum(x[3] for x in vals),
        used=sum(x[3] for x in vals if x[4]),
        donor_ids=len(set(x[0] for x in vals)),
        donors_pass=len(set(x[0] for x in vals if x[4])),
    )


base = stats(list(qcdict.values()))
for mode in ("cell", "nucleus"):
    base[mode] = stats([x for x in qcdict.values() if x[1] == mode])
z = [c for c in comparisons if c["tests"]]


def dims(cs):
    return dict(
        jobs=len(cs),
        projects=len({x["source"] for x in cs}),
        diseases=len({x["disease_id"] for x in cs}),
        tissues=len({x["tissue"] for x in cs}),
    )


base.update(
    screened=dims(comparisons),
    modeled=dims(z),
    DE=sum(x["gene_rows"] for x in z),
    models=sum(x["tests"] for x in z),
    skipped=sum(x["status"] != "ok" for x in tests),
    roles=dict(Counter(x["role"] for x in comparisons)),
    overlap_AD_skin_cells=sum(matched.values()),
    overlap_AD_skin_donors=len(matched),
    broad_proportions=sum(x["broad_proportions"] for x in z),
    other_batches_unresolved=True,
)
assert sum(a["dedup_contribution"] for a in comparisons) == base["used"]
js("logs/sc_summary.json", base)
