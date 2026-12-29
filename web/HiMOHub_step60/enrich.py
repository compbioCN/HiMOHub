"""Attach the mixed-cluster checks and any independently linked original annotations."""

from env60 import *
from collections import defaultdict, Counter


def collect(f, extra=False):
    src = read(HERE / f)
    for folder in ("extras", "secondary"):
        add = HERE / "source" / folder / Path(f).name
        if extra and add.exists():
            fresh = read(add)
            fresh_ids = {r["id"] for r in fresh}
            assert (
                not {r["id"] for r in src if r.get("linked", r.get("usable")) not in ("0", "")}
                & fresh_ids
            )
            src = [r for r in src if r["id"] not in fresh_ids] + fresh
    return src


def group(items, key):
    out = defaultdict(list)
    for t in items:
        out[key(t)].append(t)
    return out


def key(t):
    return int(t["id"]), t["code"]


def tables(kind, src):
    folder = HERE / "tables" / kind
    folder.mkdir(parents=True, exist_ok=True)
    for i, rows in group(src, lambda t: int(t["id"])).items():
        write(folder / f"{i}.tsv", rows)


sources = collect("source/label_counts.tsv", True)
sources.sort(key=lambda t: (int(t["id"]), int(t["code"][1:]), -int(t["n"])))
write(HERE / "tables" / "source.tsv", sources)
sources = [v for v in sources if int(v["usable"])]
names = group(sources, key)
tables("source", sources)
tables("markers", read(HERE / "markers/support.tsv"))
splits = read(HERE / "markers/breakdown.tsv")
tables("breakdown", splits)
split = group(splits, key)
co = {key(t): t for t in read(HERE / "markers/codetection.tsv")}
src = {key(t): t for t in collect("source/clusters.tsv", True)}
assert len(src) == 5210 and len(co) == 671
data = read(HERE / "annotations.tsv")
projects = read(HERE / "project_summary.tsv")
for entry in data:
    s = src[key(entry)]
    entry.update(
        source_label=s["top_label"],
        source_n=s["top_n"],
        source_linked=s["linked"],
        source_lineage=s["lineage"],
        source_lineage_n=s["lineage_n"],
        source_mapped=s["mapped"],
        source_used=s["used"],
        source_lineage_tie=s["lineage_tie"],
        source_method=s["source"],
    )
    t = co.get(key(entry))
    entry.update(
        {
            k: t[k] if t else ""
            for k in ["all_measured", "all_only_a", "all_only_b", "all_both", "all_neither"]
        }
    )
    conflict = (
        int(s["mapped"]) >= max(20, 0.5 * int(entry["n"]))
        and int(s["lineage_n"]) >= 0.8 * int(s["mapped"])
        and s["lineage"] != entry["atlas"]
    )
    entry["source_discordant"] = int(conflict)
    if conflict and "Source disagreement" not in entry["reason"]:
        print("Hold-out discordance", key(entry), entry["status"], s["lineage"], entry["atlas"])
    if t:
        assert (t["lineage_a"], t["lineage_b"]) == (entry["atlas"], entry["second"])
for i, rows in group(data, lambda t: int(t["id"])).items():
    write(HERE / "tables" / f"{i}.tsv", rows)
    file = HERE / "by_study" / f"{i}.json"
    doc = json.loads(file.read_text())
    projects[i].update(
        source_clusters=sum(int(r["source_linked"]) > 0 for r in rows),
        source_profiles=sum(int(r["source_linked"]) for r in rows),
    )
    doc["counts"].update(
        source_clusters=projects[i]["source_clusters"],
        source_profiles=projects[i]["source_profiles"],
    )
    for r, v in zip(doc["clusters"], rows, strict=True):
        k = key(r)
        assert k == key(v) and v["label"] == r["label"]
        for name, t in v.items():
            if name.startswith("source_"):
                r[name] = (
                    t if name in ("source_label", "source_lineage", "source_method") else int(t)
                )
        r["labels"] = [[t["label"], int(t["n"])] for t in names[k][:6]]
        if r["status"] == "Mixed":
            t = co[k]
            r["co"] = {
                f: int(t["all_" + f]) for f in ("measured", "only_a", "only_b", "both", "neither")
            }
            r["anchors"] = [t["anchors_a"], t["anchors_b"]]
            r["split"] = [
                [l["gene"], *[round(float(l[j]), 2) if l[j] else None for j in ("pct_a", "pct_b")]]
                for l in split.get(k, [])
            ]
    save(file, doc)
write(HERE / "annotations.tsv", data)
write(HERE / "mixed.tsv", [r for r in data if r["status"] == "Mixed"])
write(HERE / "review.tsv", [r for r in data if r["status"] in ("Review", "Mixed")])
write(HERE / "project_summary.tsv", projects)
totals = json.loads((HERE / "summary.json").read_text())
totals.update(
    projects_source=sum(p["source_clusters"] > 0 for p in projects),
    source_clusters=sum(p["source_clusters"] for p in projects),
    source_profiles=sum(p["source_profiles"] for p in projects),
    mixed_profiles=sum(int(t["n"]) for t in co.values()),
    codetection_evaluable=sum(int(t["all_measured"]) > 0 for t in co.values()),
    marker_breakdowns=len(split),
)
save(HERE / "summary.json", totals)
print(totals)
