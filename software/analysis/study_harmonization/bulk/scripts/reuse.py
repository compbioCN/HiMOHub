from common import *
from itertools import combinations

reg = read("registry.tsv")
modeled = {r["project"]: r for r in reg if "modeled" in r["status"]}
blocks = defaultdict(list)
new = set()
for p, r in modeled.items():
    blocks[r["block_id"]].append(p)
    if r["status"] == "study_harmonization_modeled":
        new.add(p)
x = [r for r in read("overlap_flags.tsv") if r["high_r_reciprocal"]]
keys = {frozenset([r["a"], r["b"]]) for r in x}
for block, ps in blocks.items():
    for a, b in combinations(sorted(ps), 2):
        if frozenset((a, b)) in keys:
            continue
        x.append(
            dict(
                platform="",
                a=a,
                b=b,
                n_probe="",
                best_r="",
                near_identity="",
                high_r_reciprocal="",
                action="shared_block_by_source_or_transitive",
                block_id=block,
            )
        )
write("overlap_flags.tsv", x)
write(
    "reuse_blocks.tsv",
    [
        dict(
            project=p,
            block_id=r["block_id"],
            n_modeled=len(blocks[r["block_id"]]),
            linked_projects="|".join(sorted(set(blocks[r["block_id"]]) - {p})),
            origin=r["status"],
        )
        for p, r in modeled.items()
    ],
)
ids = defaultdict(set)
for r in read(p2 / "design/samples.tsv"):
    ids[r["project"]].add(r["sample_id"])
for d in (p3 / "bulk", p3b / "bulk", Path(".")):
    m = {x["contrast"]: x["project"] for x in read(d / "contrasts.tsv")}
    for x in read(d / "membership.tsv"):
        ids[m[x["contrast"]]].add(x["sample_id"])
assert set(modeled) == set(ids)
meta = defaultdict(set)
groups = defaultdict(set)
for p, v in ids.items():
    if not p.startswith("GEO/GSE"):
        continue
    for s in samples(gn(p)):
        if s["sample_id"] in v:
            for attr in ("sample_id", "biosample", "sra_experiment"):
                val = s[attr]
                if val:
                    meta[(attr, val)].add(p)
            t = s["donor_id"]
            if t and len(t) >= 6 and re.search("[0-9]", t) and re.search("[A-Za-z]", t):
                groups[t].add(p)


def bypair(b):
    c = Counter()
    for ps in b.values():
        for a, z in combinations(sorted(ps), 2):
            if a in new or z in new:
                c[a, z] += 1
    return c


matches = bypair(meta)
donor = bypair(groups)
print(
    "shared GSM/BioSample/SRA",
    matches,
    "study-local donor labels",
    donor.most_common(15),
    "multi-project blocks",
    sum(len(v) > 1 for v in blocks.values()),
    "all blocks",
    len(blocks),
)
assert not matches
print("prior and new GSM", len(set.union(*ids.values())))
