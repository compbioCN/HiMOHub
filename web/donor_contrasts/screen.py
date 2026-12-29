from lib48 import *

v = server()
idx = v.cached46.svc.INDEX
dump(A / "idx47.json", idx)
cat = table(E / "coverage.tsv")
fixed = read(F / "audit/fixed.json")
by = defaultdict(list)
for r in idx.values():
    by[r["idx"]].append(r)
d = table(E / "design46.tsv")
missing = []
other = []
selected = table(E / "matrices.tsv")
for t in cat:
    i = int(t["idx"])
    p = t["project"]
    g = by[i]
    if t["assay"] == "sc/snRNA":
        continue
    if int(t["linked_result_sets"] or 0) and g:
        count = int(t["eligible_matrix_pairs"])
        fields = sorted(set(f for r in g for f in r["fields"]))
        r = dict(
            idx=i,
            project=p,
            assay=t["assay"],
            eligible=count,
            keys="|".join(fields),
            results=t["linked_result_sets"],
        )
        if not count:
            missing.append(r)
        elif all(f in ["Sex", "Tissue", "Cell type"] for f in fields):
            other.append(r)
save(A / "missing.tsv", missing)
save(A / "technical.tsv", other)
print("no preset despite results", len(missing), "without disease", len(other))
first = []
for k, r in idx.items():
    if not r["fields"]:
        continue
    key = next(iter(r["fields"]))
    arms = r["fields"][key]
    if key in ["Sex", "Cell type", "Tissue"] and any(
        f not in ["Sex", "Cell type", "Tissue"] for f in r["fields"]
    ):
        first.append(r["idx"])
print("weak defaults", len(first), len(set(first)))
print(
    "matrices with partial donor links",
    sum(1 for r in idx.values() if r["fields"] and r["donors"] and not all(r["donors"])),
)
print("no groups", Counter(r["assay"] for r in d if int(r["eligible_pairs"]) == 0))
print(
    "pair fields",
    Counter(k for r in idx.values() for k in r["fields"].get("Sample group", {})).most_common(16),
)
print("keys", [(k, vv) for k, vv in v.public[0].items() if k in ("project", "idx", "tables")])
