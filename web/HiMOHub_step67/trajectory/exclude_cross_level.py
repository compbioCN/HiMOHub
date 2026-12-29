"""Remove old fallback panels which split an atlas lineage by unrelated local labels.
Used to bring a previous prototype's files in line with the subtype-only builder.
"""

import csv, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
P = HERE / "paths"
Q = HERE / "audit_removed"
Q.mkdir(exist_ok=True)
for i in range(260):
    f = P / f"{i}.json"
    rows = json.loads(f.read_bytes())
    if all(t["level"] == "subtype" for t in rows):
        continue
    keep = [t for t in rows if t["level"] == "subtype"]
    assert rows[: len(keep)] == keep and all(t["level"] == "local" for t in rows[len(keep) :])
    (Q / f.name).write_bytes(f.read_bytes())
    temp = P / f"{i}.json.new"
    temp.write_text(json.dumps(keep, ensure_ascii=False))
    temp.replace(f)
    for j in range(len(keep), len(rows)):
        stale = P / f"{i}-{j}.npz"
        stale.replace(Q / stale.name)
f = P / "inventory.tsv"
rows = list(csv.DictReader(f.open(), delimiter="\t"))
keep = [t for t in rows if t["label"] == "subtype"]
if len(rows) > len(keep):
    (Q / f.name).write_bytes(f.read_bytes())
    with f.open("w") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(keep)
ids = {int(r["study"]) for r in keep}
print("studies", len(ids), "axes", len(keep), "missing", sorted(set(range(260)) - ids))
print({k: sum(int(r[k]) for r in keep) for k in ("starts", "eligible", "graph_profiles")})
