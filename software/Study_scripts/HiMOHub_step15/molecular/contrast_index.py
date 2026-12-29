"""Inverted index of complete estimates across 1,804 published donor models."""

import pandas as pd, numpy as np, json, os
from differential import service as s
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

h = Path(__file__).resolve().parent / "contrasts"
h.mkdir(exist_ok=True)
r = json.loads((h.parents[1] / "portal/explorer/registry.json").read_text())["rows"]
idx = {q["project"]: int(q["idx"]) for q in r if q["status"] == "Named atlas"}
lst = []
paths = []
for p in s.getdata()["projects"].values():
    for c in p["contrasts"]:
        for m in c["models"]:
            lst.append(
                dict(
                    project=p["project"],
                    idx=idx[p["project"]],
                    title=c["title"],
                    case=c["case"],
                    ref=c["ref"],
                    tissue=c["tissue"],
                    mode=c["mode"],
                    source=c["source"],
                    tier="Primary" if c["tier"] == "Step 9" else c["tier"],
                    paired=c["paired"],
                    **m,
                )
            )
            paths.append(s.getmodel({"model": m["key"]}, p)[2])
cols = ["logFC", "CI.L", "CI.R", "P.Value", "adj.P.Val"]


def read(t):
    i, path = t
    d = pd.read_csv(
        path,
        sep="\t",
        usecols=["gene"] + cols,
        keep_default_na=False,
        quoting=3,
        float_precision="round_trip",
    )
    assert len(d) == lst[i]["genes"]
    d["gene"] = d.gene.str.upper().astype("category")
    d["m"] = np.uint16(i)
    return d


with ThreadPoolExecutor(6) as e:
    out = pd.concat(e.map(read, enumerate(paths)), ignore_index=True)
assert len(out) == 12384292
ii, u = pd.factorize(out["gene"], sort=True)
o = ii.argsort(kind="stable")
print(len(u), len(out), len(lst), flush=True)
assert np.isfinite(out[cols].to_numpy()).all()


def store(k, data):
    p = h / (k + "_new.npy")
    np.save(p, data)
    os.replace(p, h / (k + ".npy"))


store("offset", np.r_[0, np.bincount(ii).cumsum()])
store("index", out.m.to_numpy()[o])
store("values", out[cols].to_numpy()[o])
(h / "model.json").write_text(json.dumps(lst))
(h / "genes.json").write_text(json.dumps({x: i for i, x in enumerate(u)}))
