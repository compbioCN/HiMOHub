import csv, gzip, collections, os, json, hashlib
from pathlib import Path
from scipy import sparse as sp
import numpy as np
from sources import ROOT

os.chdir(ROOT)
base = Path("analysis")


def read(p):
    with (gzip.open if p.suffix == ".gz" else open)(p, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def save(n, data):
    with (base / (n + ".tsv")).open("w") as f:
        w = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


jobs = list(read(Path("scripts/cohorts.tsv")))
panel = {r["symbol"] for r in read(Path("scripts/frozen_panel.tsv"))} | {"FGF13", "PRKAA2"}
co = []
tests = []
summ = []
markers = []
codes = {}
mapset = collections.Counter()
qcset = {}
unique = collections.Counter()
for cfg in jobs:
    j = cfg["job"]
    p = base / j
    qc = list(read(p / "qc.tsv"))
    (s,) = read(p / "summary.tsv")
    q = list(read(p / "pseudobulk.tsv"))
    A = sp.load_npz(p / "counts.npz")
    assert A.shape == (len(q), int(s["genes"])) and A.sum() == int(s["total_umi"])
    assert np.array_equal(A.sum(axis=1).A1, [int(r["umi"]) for r in q])
    assert int(s["kept"]) == sum(int(r["kept"]) for r in qc) == sum(int(r["cells"]) for r in q)
    for r in read(p / "cell_types.tsv"):
        key = (s["tag"], r["donor"], r["cell_type"])
        if key not in qcset:
            mapset[(r["lineage"], r["cell_type"])] += int(r["kept"])
        qcset[key] = 1
    for arm in ["case", "control"]:
        group = [r for r in qc if r["arm"] == arm]
        s[arm + "_input"] = len(group)
        s[arm + "_pass"] = sum(int(r["kept"]) >= 100 for r in group)
        s[arm + "_cells"] = sum(int(r["kept"]) for r in group if int(r["kept"]) >= 100)
        for r in group:
            key = s["tag"], r["donor"]
            value = arm, int(r["eligible"]), int(r["kept"]), s["suspension"]
            if key in codes:
                assert codes[key] == value and j == "UC_sigmoid"
            codes[key] = value
    summ.append(s)
    for x in sorted(p.glob("*_tests.tsv")):
        role = x.name.split("_")[0]
        rows = list(read(x))
        tests.extend(rows)
        co.extend(read(p / (role + "_composition.tsv")))
        found = collections.Counter()
        for m in read(p / (role + "_evidence.tsv.gz")):
            found[m["lineage"]] += 1
            if m["symbol"] in panel:
                markers.append(m)
        assert all(int(t["n_test"]) == found[t["lineage"]] for t in rows)
save("summary", summ)
save("tests", tests)
save("composition", co)
save("markers", markers)
save(
    "annotation_map",
    [dict(lineage=k[0], cell_type=k[1], cells=v) for k, v in sorted(mapset.items())],
)


def metrics(vals):
    return dict(
        donor_keys=len(vals),
        donors_pass=sum(v[2] >= 100 for v in vals),
        eligible=sum(v[1] for v in vals),
        qc_cells=sum(v[2] for v in vals),
        cells_after_donor_filter=sum(v[2] for v in vals if v[2] >= 100),
    )


z = dict(
    file_count=len(set(s["file_id"] for s in summ)),
    jobs=len(summ),
    diseases=len(set(s["disease_id"] for s in summ)),
    tissues=len(set(s["tissue"] for s in summ)),
    lineages=len(set(k[0] for k in mapset)),
    author_labels=len(mapset),
    **metrics(codes.values()),
)
for mode in ("cell", "nucleus"):
    z[mode] = metrics([v for v in codes.values() if v[3] == mode])
for group in ("main", "sensitivity"):
    v = [
        t
        for t in tests
        if (t["job"] in ("PD_gum_v3", "RA_blood_depth")) == (group == "sensitivity")
    ]
    z[group] = dict(
        tested=sum(r["status"] == "ok" for r in v),
        de=sum(int(r["n_test"]) for r in v),
        skipped=sum(r["status"] != "ok" for r in v),
    )
assert sum(mapset.values()) == z["qc_cells"]
Path("logs/sc_summary.json").write_text(json.dumps(z, indent=2) + "\n")
print(z)
