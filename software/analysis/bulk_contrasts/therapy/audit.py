from design import *
from scipy import stats
from collections import defaultdict, Counter
import numpy as np
from math import isclose

ms = tsv("models.tsv")
r = tsv("programs.tsv")
g = tsv("candidates.tsv")
c = tsv("controlled.tsv")
rep = tsv("replication.tsv")
resp = tsv("response_results.tsv")
ss = defaultdict(list)
for v in tsv("members.tsv"):
    ss[v["model"]].append(v)
x = defaultdict(list)
for v in tsv("patient_changes.tsv"):
    assert abs(float(v["after"]) - float(v["before"]) - float(v["delta"])) < 1e-8
    x[v["model"], v["program"]].append(float(v["delta"]))
c0 = db("source_registry/source_registry.sqlite")
titles = dict(c0.execute("select sample_id,title from geo_samples where project='GEO/GSE80060'"))
for code in ["A852", "A853"]:
    for v in ss[code]:
        assert titles[v["sid"]].startswith(("SJIA_1_", "SJIA_2_"))
trial2 = defaultdict(list)
for v in tsv("patient_changes.tsv"):
    if v["model"] in ["A852", "A853"] and titles[v["before_sample"]].startswith("SJIA_2_"):
        assert titles[v["after_sample"]].startswith("SJIA_2_")
        trial2[v["model"], v["program"]].append(float(v["delta"]))
err = 0
for v in r:
    if v["role"] == "reference":
        continue
    k = v["model"]
    u = x[k, v["program"]]
    assert len(u) == int(v["n"])
    beta = float(np.mean(u))
    e = abs(beta - float(v["effect"]))
    err = max(err, e)
    if v["p"]:
        assert isclose(stats.ttest_1samp(u, 0).pvalue, float(v["p"]), rel_tol=1e-8, abs_tol=1e-10)
    assert int(v["loo"]) == all(beta * (sum(u) - t) > 0 for t in u)
for v in c:
    if v["type"] != "program":
        continue
    if v["model"] == "A852":
        assert int(v["n"]) == 22 and int(v["n_placebo"]) == 9
        u = trial2[v["model"], v["feature"]]
        t = trial2[v["control_model"], v["feature"]]
        assert len(u) == 22 and len(t) == 9
    else:
        u = x[v["model"], v["feature"]]
        t = x[v["control_model"], v["feature"]]
    assert abs(float(v["effect"]) - (np.mean(u) - np.mean(t))) < 1e-9
    assert isclose(
        stats.ttest_ind(u, t, equal_var=False).pvalue, float(v["p"]), rel_tol=1e-8, abs_tol=1e-10
    )
for k in bulk + sc:
    members = ss[k]
    assert len(members) == 2 * data[k]["n1"] == len(set(s["sid"] for s in members))
    assert Counter(v["pair"] for v in members if v["arm"] == "control") == Counter(
        v["pair"] for v in members if v["arm"] == "case"
    )
    assert len(set(v["pair"] for v in members)) == data[k]["n1"]
    assert len([s for s in g if s["model"] == k]) == 104
for v in rep:
    sources = (v["reference"] + "|" + v["active"]).split("|")
    assert len(sources) == len(set(blocks[k] for k in sources)) and not any(
        blocks[k] in disco for k in v["active"].split("|")
    )


def positive(u):
    return u != "" and float(u) < 0.05


def count(x):
    return dict(Counter(x))


report = dict(
    db_models=len(data),
    n_active=len(bulk + sc) - len(set(placebo.values())),
    n_placebo=len(set(placebo.values())),
    n_reference=len(ref),
    n_projects=len(set(data[k]["project"] for k in bulk + sc)),
    diseases=sorted(set(data[k]["disease_id"] for k in bulk + sc)),
    paired_uses=sum(data[k]["n1"] for k in bulk + sc),
    active_programs=sum(v["role"] == "active" for v in r),
    active_hit=sum(v["role"] == "active" and positive(v["q"]) for v in r),
    opposite_hits=sum(v["role"] == "active" and v["opposite_hit"] == "1" for v in r),
    n_candidate_measured=sum(v["p"] != "" for v in g),
    controlled_both=count(
        v["model"]
        for v in c
        if v["type"] == "program" and positive(v["q"]) and positive(v["perm_q"])
    ),
    response=count(v["measure"] + v["type"] for v in resp if positive(v["q"])),
    cross_source=count(v["site"] + v["type"] for v in rep if positive(v["q"])),
    cross_source_loo=count(v["site"] + v["type"] for v in rep if positive(v["worst_loo_q"])),
    max_diff=err,
)
assert err < 1e-9
Path("audit.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report))
