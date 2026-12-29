from common import *
import scipy


def load(name):
    return list(read(name + ".tsv"))


def keys(rows, fields):
    assert len(grp(rows, *fields.split())) == len(rows)


def valid(r):
    e, p, q, se = [float(r[k]) for k in ["effect", "p", "q", "se"]]
    assert float(r["lo"]) < e < float(r["hi"]) and se > 0 and 0 <= p <= q + 1e-10 <= 1 + 1e-10


fields = [
    "sc_effects",
    "sc_sensitivity",
    "pediatric",
    "clinical",
    "clinical_ileal",
    "serum",
    "reference",
]
for name in fields:
    for row in load(name):
        valid(row)
assert len(load("sc_effects")) == 24 and len(load("clinical_ileal")) == 9
assert len(load("pediatric_ranks")) == 2
assert len(load("overlap")) == 3
assert len({r["dataset"] for r in load("sc_effects")}) == 2
for r in load("pediatric_ranks"):
    assert 0 < float(r["p_exact"]) <= 1
for r in load("clinical_ileal"):
    assert r["probe"] in ["226709_PM_at", "226766_PM_at", "probe_mean"]
for rr in load("sc_effects"):
    if rr["subtype"] == "all":
        for label in ["0", "1"]:
            (row,) = [
                q
                for q in load("sc_qc")
                if q["dataset"] == rr["dataset"]
                and q["state"] == rr["group" + label]
                and q["subtype"] == "all"
            ]
            assert row["donors"] == rr["n" + label]
for rr in load("overlap"):
    if rr["second_subset"] == "primary":
        assert rr["shared_donors"] == rr["shared_samples"] == "0"
keys(load("sc_effects"), "dataset group1 group0 subtype")
keys(load("clinical"), "dataset probe test")
keys(load("serum"), "dataset test group1 group0")
keys(load("external_screen"), "contrast")
assert len(load("clinical")) == 40 and len(load("serum")) == 24
assert len([r for r in load("serum") if r["source_contrast"]]) == 5
for name in ["decomposition", "cell_mix"]:
    for r in load(name):
        assert (
            abs(float(r["total"]) - sum(float(r[k]) for k in ["mix", "rate", "unresolved"])) < 1e-7
        )
        assert abs(float(r["total"]) - float(r["CPM_1"]) + float(r["CPM_0"])) < 1e-7
sets = {
    name: [r for r in load("sc_qc") if r["dataset"] == name and r["subtype"] == "all"]
    for name in "AB"
}
assert all(r["donors"] == r["detected_donors"] for g in sets.values() for r in g)
hits = [r for r in read(S / "bridge/hits.tsv") if r["gene"] == "ROBO2"]
assert len(hits) == 1 and float(hits[0]["q_all"]) < 0.05
if "--record" not in sys.argv:
    snapshot = json.load(open("verification.json"))["outputs"]
    assert set(snapshot) == {p.name for p in W.glob("*.tsv")}
    for key, obj in snapshot.items():
        assert hashfile(key) == obj["sha256"], key
    print("Verified all checks and", len(snapshot), "TSV file hashes.")
    sys.exit(0)
import h5py

with open("verification.json", "w") as f:
    json.dump(
        dict(
            status="passed",
            python=sys.version.split()[0],
            h5py=h5py.__version__,
            numpy=np.__version__,
            scipy=scipy.__version__,
            starting_screen=hits[0],
            IBDverse_unique_ileum_donors=sum(int(r["donors"]) for g in sets.values() for r in g),
            n_controlled_contrasts={k: len(load(k)) for k in fields},
            outputs={
                p.name: dict(rows=len(list(read(p))), sha256=hashfile(p))
                for p in sorted(W.glob("*.tsv"))
            },
        ),
        f,
        indent=2,
    )
print("Verified.")
