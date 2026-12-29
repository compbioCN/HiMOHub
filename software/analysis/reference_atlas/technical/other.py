from info import *

atlas = list(read("../core/atlas.tsv"))
active = {x["project"] for x in atlas if int(x["final"]) > 0}
blocks = defaultdict(list)
for p in active:
    blocks[pk[p]["block"]].append(p)
missing = {
    p: r
    for p, r in pk.items()
    if p not in active
    and r["scope"] == "RNA"
    and r["level"] in ("model", "description", "obs_only", "library_qc")
}
lqc = list(read("../meta/library_qc.tsv"))
studies = key(p1 / "studies.tsv", "project")


def short(p):
    return p if len(p) <= 20 else p[:16]


ms = sorted(missing, key=lambda p: (missing[p]["level"], p))
if __name__ == "__main__":
    print(len(active), len(missing), Counter(x["level"] for x in missing.values()))
    for i, p in enumerate(ms):
        r = pk[p]
        why = sorted(
            {x["exclude"] or x.get("reason", "") for x in lqc + atlas if x["project"] == p} - {""}
        )
        print(
            i,
            short(p),
            r["level"][:3],
            r["n_models"],
            r["n_h5ad"],
            r["n_libraries"],
            r["jobs"][:23],
            ",".join(map(short, blocks[r["block"]])) or "-",
            ";".join(why)[:55] or r["reason"][:65],
            sep="\t",
        )
