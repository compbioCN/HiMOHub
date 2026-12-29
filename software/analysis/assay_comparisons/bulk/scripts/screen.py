from common import *

print(bps["GEO/GSE271586"])
for p, r in remain.items():
    if not p.startswith("GEO/"):
        continue
    g = gn(p)
    v = bps[p]
    if gap.intersection(r["disease_ids"].split("|")):
        print(
            g,
            r["status"],
            r["platforms"],
            str(v["best_file"])[:8],
            [(x["name"], x["actual_bytes"]) for x in files(g)][:6],
        )
        S = samples(g)
        for k in ["disease_raw", "source_name", "title", "tissue_raw"]:
            print(k, Counter(x.get(k) for x in S).most_common(5))
print(Counter((r["modality"], r["status"]) for r in remain.values()))
print(
    Counter(r["platforms"] for r in remain.values() if r["modality"] == "表达芯片").most_common(40)
)
ss = []
n = 0
for p, r in remain.items():
    if not p.startswith("GEO/"):
        continue
    g = gn(p)
    v = bps[p]
    if not v["best_file"] or v["n_reference_ids"] < 6:
        continue
    z = indexed[v["best_file"]]["actual_bytes"]
    if z > 320 * 1024**2:
        print("oversize", g, z)
        continue
    n += z
    ss.append(g)
print(len(ss), n)
Path("scripts/all.txt").write_text(" ".join(map(str, ss)) + "\n")
