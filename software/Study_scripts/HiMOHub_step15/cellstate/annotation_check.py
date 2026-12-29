from pathlib import Path
import gzip, hashlib, sys
from common import *
import service

old = HERE / "annotation_stable.sha256"
lines = []
for path in sorted(HERE.glob("annotation*tsv*")):
    if path.name == "annotation_check.tsv":
        continue
    source = gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")
    with source:
        lines.append(hashlib.sha256(source.read()).hexdigest() + "  " + path.stem)
fp = "\n".join(lines) + "\n"
if old.exists():
    assert fp == old.read_text()
old.write_text(fp)
records = []
for i in range(260):
    p, m = project(i)
    with np.load(p / "layout.npz") as x:
        for gr in ("lineage", "subtype", "local"):
            q = service.query(dict(id=i, view="annotation", group=gr))
            assert q["total"] == len(m["fields"][gr])
            n = np.bincount(x[gr])
            for j, row in enumerate(q["rows"]):
                assert n[j] == row["n"]
                if gr == "local":
                    for typ in ("lineage", "subtype"):
                        bins = np.bincount(x[typ][x[gr] == j])
                        assert np.isclose(bins.max() / n[j], row[typ + "_purity"], atol=1e-7)
                for b in row["support"]:
                    assert (
                        b["n"] >= 5
                        and b["other"] >= 5
                        and b["pct"] >= 10
                        and b["pct"] >= b["background_pct"]
                        and np.isfinite(b["delta"])
                    )
            records.append((i, gr, q["total"], sum(bool(j["support"]) for j in q["rows"])))
import pandas as pd

t = pd.DataFrame(records, columns=["id", "group", "count", "supported"])
t.to_csv(HERE / "annotation_check.tsv", sep="\t", index=False)
print(t.groupby("group")[["count", "supported"]].sum())
