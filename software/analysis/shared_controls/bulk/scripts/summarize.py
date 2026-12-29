from common import *
import json, sys, io
from scipy.stats import false_discovery_control
from collections import Counter, defaultdict

work = Path(os.getenv("HIMO_WORK", "work"))
jobs = read("design.tsv")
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
    j["disease"] = cols("select disease from main.diseases where disease_id=?", j["disease_id"])[0]
    j["filename"] = staged[j["project"]]["filename"]
    j["sha256"] = staged[j["project"]]["sha256"]
group = sorted(set(x["project"] for x in jobs))
assert set(group).isdisjoint(cols("select project from analyses"))
available = [x for x in jobs if x["score"]]
for j, fdr in zip(available, false_discovery_control(np.array([r["p"] for r in available], float))):
    j["q"] = fdr
write("contrasts.tsv", jobs)
by = defaultdict(list)
for x in jobs:
    by[x["project"]].append(x)
registry = []
initial = [r for r in prev if "modeled" in r["status"]]
assert set(group).isdisjoint({r["project"] for r in initial})
for orig in prev:
    x = orig.copy()
    pr = x["project"]
    if pr in by:
        x.update(
            status="shared_controls_modeled",
            reason="第三阶段第二批已建模，比较和复用限制见 contrasts.tsv",
            block_id=by[pr][0]["block_id"],
            n_contrasts=len(by[pr]),
        )
    if pr == "GEO/GSE87466":
        x.update(
            status="shared_source",
            reason="87 个受试者编号及 108 个芯片高相关匹配指向 GSE92415",
            block_id=next(v["block_id"] for v in prev if v["project"] == "GEO/GSE92415"),
        )
    if pr == "GEO/GSE224044":
        x.update(status="shared_source", reason="两对近乎一致的计数列，去除疑似重复后每组只有两份")
    registry.append(x)
assert len(registry) == 1131
write("registry.tsv", registry)
members = read(work / "samples.tsv")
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
