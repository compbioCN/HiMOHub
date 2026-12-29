"""Preflight on obs only; report capacity, never differential expression."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
import h5py

dest = Path(__file__).resolve().parent
release = dest.parent / "reference_atlas" / "release"
sys.path.insert(0, str(release))
from figure_selection import figure_mask

diseases = (
    pd.read_csv(dest.parent / "source_registry/tables/diseases.tsv", sep="\t", dtype=str)
    .set_index("disease_id")
    .disease
)
fields = [
    "block",
    "project",
    "tissue",
    "modality",
    "reference_class",
    "diagnosis_code",
    "donor",
    "site",
    "inflammation",
    "treatment",
    "lineage",
    "cluster",
    "scale",
]
base = figure_mask()
assert np.array_equal(np.flatnonzero(base), np.load(release / "analysis_rows.npy"))
with h5py.File(release / "HiMOHub.h5ad", "r") as f:
    o = f["obs"]
    names = {k: o[k + "/categories"].asstr()[:] for k in fields}
    codes = {k: o[k + "/codes"][:] for k in fields}

    def valid(k, opts):
        return (codes[k] >= 0) & np.isin(names[k], opts)[codes[k]]

    stats = []

    def row(label, m):
        stats.append(
            dict(
                stage=label,
                profiles=int(m.sum()),
                donor_codes=len(set(names["donor"][np.unique(codes["donor"][m])]) - {""}),
            )
        )

    row("named", base)
    base &= ~valid("donor", [""])
    row("donor", base)
    base &= valid("scale", ["counts"])
    row("donor_counts", base)
    base &= valid("reference_class", ["case", "control"])
    row("case_control", base)
    base &= (
        ~valid("tissue", [""])
        & ~valid("treatment", ["Post"])
        & (valid("reference_class", ["control"]) | valid("diagnosis_code", diseases.index))
    )
    row("screen", base)
    print(pd.DataFrame(stats).to_string(index=False), flush=True)
    # Preserve the original site and inflammation information when screening depth.
    partial = []
    group_fields = fields[:-1]
    for start in range(0, len(base), 600000):
        end = start + 600000
        take = base[start:end]
        if not take.any():
            continue
        df = pd.DataFrame({k: codes[k][start:end][take] for k in group_fields})
        df["counts"] = o["total"][start:end][take].astype("int64")
        partial.append(
            df.groupby(group_fields, sort=False).counts.agg(n="size", counts="sum").reset_index()
        )
    x = (
        pd.concat(partial, ignore_index=True)
        .groupby(group_fields, sort=False)[["n", "counts"]]
        .sum()
        .reset_index()
    )
    for k in group_fields:
        x[k] = names[k][x[k].values]
assert x.n.sum() == stats[-1]["profiles"]
cols = group_fields[:-2]
study = ["block", "project", "tissue", "modality"]
duals = x.groupby(study + ["donor"]).reference_class.transform("nunique").gt(1)
x = x[~duals]
broad = x.groupby(cols + ["lineage"], sort=False)[["n", "counts"]].sum().reset_index()


def adequate(d):
    return d[(d.n >= 20) & (d.counts >= 10000)].copy()


def capacity(d, feature):
    d = d.copy()
    d["population"] = d[feature]
    by = study + ["population"]
    cases = (
        d[d.reference_class.eq("case")]
        .groupby(by + ["diagnosis_code"])
        .donor.nunique()
        .rename("case_donors")
        .reset_index()
    )
    ctrl = (
        d[d.reference_class.eq("control")]
        .groupby(by)
        .donor.nunique()
        .rename("control_donors")
        .reset_index()
    )
    both = cases.merge(ctrl, on=by, validate="m:1")
    both["disease"] = both.diagnosis_code.map(diseases)
    both["min_arm"] = both[["case_donors", "control_donors"]].min(axis=1)
    return both.sort_values(["min_arm", "case_donors"], ascending=False).reset_index(drop=True)


b = adequate(broad)
shared = b[b.lineage.isin(["T", "MonoMac"])].copy()
shared = shared[shared.groupby(cols).lineage.transform("nunique") == 2].assign(
    lineage="T + MonoMac"
)
co = capacity(shared, "lineage")
items = {
    "lineage": capacity(b, "lineage"),
    "cluster": capacity(adequate(x), "cluster"),
    "shared": co,
}
for k, t in items.items():
    t.to_csv(dest / ("screen_" + k + ".tsv"), sep="\t", index=False)
    for n in [5, 10, 15, 20]:
        a = t[t.min_arm >= n]
        print(
            k,
            n,
            len(a),
            a.project.nunique(),
            a.block.nunique(),
            a.diagnosis_code.nunique(),
            a.population.nunique(),
            a.tissue.nunique(),
        )
    if k == "lineage":
        print(
            t[t.min_arm >= 5]
            .groupby("population")
            .agg(
                projects=("project", "nunique"),
                blocks=("block", "nunique"),
                diseases=("disease", "nunique"),
            )
            .sort_values("blocks", ascending=False)
            .head(12)
        )
print(
    co[["project", "disease", "tissue", "case_donors", "control_donors"]]
    .head(18)
    .to_string(index=False)
)
pd.DataFrame(stats).to_csv(dest / "screen_funnel.tsv", sep="\t", index=False)
