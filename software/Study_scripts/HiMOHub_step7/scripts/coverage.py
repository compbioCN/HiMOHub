from common import *

src = list(read("inventory/projects.tsv"))
proj = {x["project"]: x for x in src if x["scope"] == "RNA"}
res = {
    x: dict(
        project=x,
        scope=t["level"],
        block=t["block"],
        registered=t["registered"],
        model=t["modeled"],
        description=t["descriptive"],
        study_profiles=0,
        study_allocated=0,
        cell_files=0,
        library_files=0,
        has_cell=0,
        has_state=0,
        reason=t["reason"],
    )
    for x, t in proj.items()
}
files = {}
flow = []
summary = []
for t in read("inventory/jobs.tsv"):
    if t["project"] in res:
        res[t["project"]]["study_profiles"] += int(t["observations"])
        res[t["project"]]["study_allocated"] += int(t["allocated"])
for t in read("cells/shards.tsv"):
    r = res[t["project"]]
    r["cell_files"] += 1
    r["has_cell"] = 1
    r["has_state"] |= int(t["unique_state_rows"]) > 0
    files[t["file_id"]] = t["project"]
for src, clf in [("expanded_cells", "classify"), ("additional_cells", "additional_labels")]:
    rows = list(read(src + "/index.tsv"))
    cnt = Counter()
    types = Counter()
    stocks = Counter()
    for t in read(clf + "/labels.tsv"):
        cnt[t["file_id"]] += int(t["cells"])
        if t["lineage"] != "Unassigned":
            types[t["file_id"]] += int(t["cells"])
    nd = Counter()
    for t in read(clf + "/projection.tsv.gz"):
        nd[t["file_id"]] += int(t["cells"])
        if t["state"] != "Unassigned":
            stocks[t["file_id"]] += int(t["cells"])
    assert nd == cnt
    for r in rows:
        key = r["file_id"]
        assert key not in files
        files[key] = r["project"]
        assert int(r["retained"]) == cnt[key] and 0 <= stocks[key] <= types[key] <= cnt[key]
        for p in r["project"].split("|"):
            z = res[p]
            z["library_files"] += 1
            z["has_cell"] |= int(cnt[key] > 0)
            z["has_state"] |= int(stocks[key] > 0)
            flow.append(
                dict(
                    project=p,
                    file_id=key,
                    source=src,
                    n_accessions=len(r["project"].split("|")),
                    cells=cnt[key],
                    lineage_assigned=types[key],
                    state_assigned=stocks[key],
                    path=src + "/" + r["path"],
                    label_path=clf + "/" + key[:2] + "/" + key + ".npz",
                    state_path=clf + "/states/" + key[:2] + "/" + key + ".npz",
                )
            )
    summary.append(
        dict(
            folder=src,
            files=len(rows),
            projects=len(set(p for a in rows for p in a["project"].split("|"))),
            cells=sum(cnt.values()),
            lineage_assigned=sum(types.values()),
            state_assigned=sum(stocks.values()),
        )
    )
assert len(res) == 379
save("atlas/coverage.tsv", res.values())
save("atlas/technical_files.tsv", flow)
save("atlas/transfer.tsv", summary)
print(summary)
print(
    len(files),
    Counter(t["scope"] for t in res.values() if t["has_cell"]),
    sum(t["has_state"] for t in res.values()),
)
print(Counter(t["scope"] for t in res.values() if t["study_profiles"] > 0))
for k in ["cells", "matrix"]:
    print(
        k,
        len(
            set(t["project"] for t in read(k + ("/shards.tsv" if k == "cells" else "/sources.tsv")))
        ),
    )
for f in [
    "states/rates.tsv",
    "states/proportions.tsv",
    "states/subeffects.tsv",
    "atlas/effects.tsv",
]:
    a = list(read(f))
    print(f, len(a), sum(float(x.get("q") or x.get("q_all")) < 0.05 for x in a))
