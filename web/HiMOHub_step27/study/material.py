"""Resolve missing GSE133028 tissue labels directly from sample file names."""

from pathlib import Path
import json
import pandas as pd
import numpy as np
from perstudy import service as s

W = Path(__file__).resolve().parent
R = W.parents[1]
i = 69
d = W / "index" / str(i)
u = pd.read_table(R / "HiMOHub_step14/perstudy/units.tsv")
files = pd.read_table(
    R / "HiMOHub_phase3/inventory/files.tsv", usecols=["file_id", "name"]
).set_index("file_id")
h = json.loads((d / "info.json").read_text())
assert h["project"] == "GEO/GSE133028"
x = np.load(d / "index.npz")["group"]
v = {}
for unit, o, n in s._UNITS[i]:
    name = files.loc[u.loc[unit, "file_id"], "name"]
    assert ("_PB" in name) != ("_CSF_" in name)
    site = "Peripheral blood" if "_PB" in name else "CSF"
    for k in np.unique(x[o : o + n]):
        v.setdefault(int(k), set()).add(site)
for group in h["groups"]:
    assert len(v[group["group"]]) == 1
    actual = v[group["group"]].pop()
    assert group["tissue"] == actual or (
        group["tissue"] == "Not reported" and actual == "Peripheral blood"
    )
    group["tissue"] = actual
(d / "verified.tmp").write_text(json.dumps(h))
(d / "verified.tmp").replace(d / "info.json")
items = pd.read_table(W / "groups.tsv", keep_default_na=False)
items.loc[(items.id == 69) & (items.tissue == "Not reported"), "tissue"] = "Peripheral blood"
items.to_csv(W / "groups.tsv", sep="\t", index=False)
print("Reconciled", len(h["groups"]), "groups across", len(s._UNITS[i]), "source files")
