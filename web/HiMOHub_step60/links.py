"""Expose only available precomputed groups as links in cluster review."""

from env60 import *
import numpy as np

for i in range(260):
    f = HERE / "by_study" / f"{i}.json"
    doc = json.loads(f.read_bytes())
    data = ROOT / f"HiMOHub_step30/extra30/data5/{i}"
    level = json.loads((data / "info.json").read_bytes())["levels"]["local"]
    with np.load(data / "local/cci.npz") as z:
        senders = set(z["kept"].tolist())
    for j, r in enumerate(doc["clusters"]):
        assert r["previous"] == level["labels"][j]
        r["has_rank"] = j in level["groups"]
        r["has_cci"] = j in senders
    save(f, doc)
# Regenerate the project marker catalogue with its existing column schema.
groups = read(ROOT / "HiMOHub_step30/release/HiMOHub30_groups.tsv")
by_id = {(t["id"], t["code"]): t for t in read(HERE / "annotations.tsv")}
for r in groups:
    if r["level"] != "local":
        continue
    a = by_id.pop((r["id"], "L" + str(int(r["group_index"]) + 1)))
    assert a["n"] == r["profiles"] and a["previous"] == r["population"]
    r["population"] = a["label"]
assert not by_id
write(HERE / "tables/HiMOHub30_groups.tsv", groups)
