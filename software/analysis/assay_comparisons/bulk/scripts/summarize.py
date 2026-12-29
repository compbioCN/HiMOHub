from common import *
import json, sys, io
from scipy.stats import false_discovery_control
from collections import Counter, defaultdict

work = Path(os.getenv("HIMO_WORK", "work"))
from audit import audit, flagblocks

jobs = [j for j in read("design.tsv") if (work / (j["contrast"] + ".info.tsv")).exists()]
assert len(jobs) == len({x["contrast"] for x in jobs})
panel = set(cols("select symbol from panel"))
hits = set(cols("select symbol from discovery where iut_bh<0.05"))
assert len(panel) == 101 and len(hits) == 5
staged = {x["project"]: x for x in read("staged.tsv")}
for j in jobs:
    (r,) = read(work / (j["contrast"] + ".info.tsv"))
    assert all(r[k] == j[k] for k in j)
    j.update(r)
    j["n1"] = int(j["n1"])
    j["n0"] = int(j["n0"])
    j["n_test"] = int(j["n_test"])
    j["q"] = ""
    j["disease"] = cols("select disease from main.diseases where disease_id=?", j["disease_id"])[0]
    j["filename"] = staged[j["project"]]["filename"]
    j["sha256"] = staged[j["project"]]["sha256"]
group = sorted(set(x["project"] for x in jobs))
assert set(group).isdisjoint(cols("select project from analyses"))
available = [x for x in jobs if x["score"]]
for j, fdr in zip(available, false_discovery_control(np.array([r["p"] for r in available], float))):
    j["q"] = fdr
for j in jobs:
    j["q"] = j.pop("q")
flagblocks(jobs)
write("contrasts.tsv", jobs)
write("summary.tsv", jobs)
by = defaultdict(list)
for x in jobs:
    by[x["project"]].append(x)
registry = []
initial = [r for r in prev if "modeled" in r["status"]]
assert set(group).isdisjoint({r["project"] for r in initial})
registry = audit(by, jobs, staged)
used = {x["contrast"] for x in jobs}
members = [x for x in read(work / "samples.tsv") if x["contrast"] in used]
shared_controls_ids = {r["sample_id"] for r in read(p3b / "bulk/membership.tsv")}
assert not legacy_samples & {x["sample_id"] for x in members}
qc = []
gsm = defaultdict(set)
for j in jobs:
    tag = j["contrast"]
    ss = [x for x in members if x["contrast"] == tag]
    a = read(work / (tag + ".qc.tsv"))
    assert [r["sample_id"] for r in a] == [r["sample_id"] for r in ss]
    assert (
        len(ss)
        == len(set(r["sample_id"] for r in ss))
        == len(set(r["col"] for r in ss))
        == j["n1"] + j["n0"]
    )
    scores = {x["id"]: x["score"] for x in read(work / (tag + ".score.tsv"))} if j["score"] else {}
    for r, x in zip(ss, a):
        sid = x["sample_id"]
        gsm[sid].add(j["project"])
        qc.append(
            dict(
                contrast=tag,
                sample_id=sid,
                arm=r["arm"],
                pair=r["pair"],
                batch=r["batch"],
                score=scores.get(sid, ""),
                median_r=x["med_cor"],
                flag=x["outlier"],
            )
        )
assert all(len(x) == 1 for x in gsm.values())
write("sample_qc.tsv", qc)
print("QA metadata PASS", len(jobs), "contrasts", len(gsm), "GSM", flush=True)
write(
    "membership.tsv", [{k: x[k] for k in ["contrast", "sample_id", "arm", "col"]} for x in members]
)
evidence = []
total = 0
with (
    open("evidence.tsv.gz", "wb") as raw,
    gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=3, mtime=0) as out,
):
    for j in jobs:
        with gzip.open(work / (j["contrast"] + ".de.tsv.gz"), "rb") as f:
            head = next(f)
            if not total:
                out.write(head)
                first = head
            assert head == first
            b = f.read()
            out.write(b)
            x = b.decode().splitlines()
            assert len(x) == j["n_test"]
            total += len(x)
            rows = [r.split("\t") for r in x]
            names = [r[2] for r in rows if r[2]]
            assert len(names) == len(set(names)) == int(j["n_mapped"])
            assert len(set(r[1] for r in rows)) == len(rows)
            assert {r[0] for r in rows} == {j["contrast"]}
            arr = np.asarray([r[3:] for r in rows], float)
            assert (
                np.isfinite(arr).all()
                and (arr[:, 2] <= arr[:, 0]).all()
                and (arr[:, 0] <= arr[:, 3]).all()
            )
            assert np.max(abs(false_discovery_control(arr[:, 4]) - arr[:, 5])) < 1e-10
            assert len(set(names) & panel) == int(j["n_panel"])
            assert np.sum((arr[:, 5] < 0.05) & (arr[:, 0] > 0)) == int(j["n_up"]) and np.sum(
                (arr[:, 5] < 0.05) & (arr[:, 0] < 0)
            ) == int(j["n_down"])
            for row in rows:
                if row[2] in hits | panel:
                    evidence.append(dict(zip(head.decode().strip().split("\t"), row)))
write("markers.tsv", evidence)
discovery_cohort_samples = {r["sample_id"] for r in read(p2 / "design/samples.tsv")}
assert not discovery_cohort_samples & {r["sample_id"] for r in members}
study_atlas_samples = {r["sample_id"] for r in read(p3 / "bulk/membership.tsv")}
assert not study_atlas_samples & {r["sample_id"] for r in members}
stats = dict(
    same_GSM_as_study_atlas=0,
    same_GSM_as_shared_controls=0,
    paired=sum(x["role"] == "paired" for x in jobs),
    pairs=sum(x["n1"] for x in jobs if x["role"] == "paired"),
    projects=len(group),
    array_projects=len(set(j["project"] for j in jobs if j["assay"] == "array")),
    diseases=len(set(j["disease_id"] for j in jobs)),
    n_tests=total,
    contrasts=len(jobs),
    score_available=len(available),
    distinct_GSM=len(set(x["sample_id"] for x in members)),
    column_uses=len(members),
    same_GSM_as_discovery_cohort=0,
    projects_with_any_modeled=len(group) + len(initial),
    registry_counts=Counter(x["status"] for x in registry),
    tested_features_sha256=digest("evidence.tsv.gz"),
)
print(stats)
Path("logs/checks.json").write_text(json.dumps(stats, indent=2) + "\n")
