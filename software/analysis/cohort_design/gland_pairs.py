"""Check paired Sjögren labial gland coverage. Only aggregate counts are exported.

Run with python3 -B gland_pairs.py or another
environment providing h5py, numpy and pandas. Requires the project source H5ADs.
This checks matching donors. Specimen identity and visit timing are unverified.
"""

from pathlib import Path
import hashlib
import sys

import h5py
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
release = here.parent / "reference_atlas" / "release"
tables = here.parent / "source_registry" / "tables"
multi = here.parent / "study_harmonization" / "multi"
sys.path.insert(0, str(release))
from figure_selection import figure_mask

sc_project = "CELLxGENE/df1edb87-e512-43ae-b5f4-cb179cfc2bb4"
collection = "https://cellxgene.cziscience.com/collections/21bbfaec-6958-46bc-b1cd-1535752f6304"
paper = "https://doi.org/10.21203/rs.3.rs-3601404/v2"
traits = ["disease", "tissue", "sex", "development_stage"]


def read_obs(obs, fields, sl=slice(None)):
    result = {}
    for k in fields:
        x = obs[k]
        if isinstance(x, h5py.Group):
            codes = x["codes"][sl]
            result[k] = np.where(codes < 0, "", x["categories"].asstr()[:][codes])
        else:
            result[k] = x[sl]
    return pd.DataFrame(result)


def source_obs(file_id, project, spatial=False):
    row = manifest.loc[file_id]
    assert row.projects == project and Path(row.path).stat().st_size == row.expected_bytes
    with h5py.File(row.path, "r") as f:
        assert f["uns/citation"].asstr()[()].split()[1] == paper
        cols = ["donor_id", "Sample", "is_primary_data", "assay"] + traits
        obs = read_obs(f["obs"], cols + (["in_tissue"] if spatial else []))
    if spatial:
        obs = obs[obs.in_tissue.eq(1)].copy()
    assert obs.assay.str.contains("Visium").eq(spatial).all()
    assert obs.is_primary_data.all() and obs.tissue.eq("labial gland").all()
    assert not obs.donor_id.isin(["", "unknown"]).any()
    # Reproduce the local Visium donor key used in study_harmonization/multi/glands.py.
    keys = {
        d: hashlib.sha256(("gland|" + d).encode()).hexdigest()[:16] for d in obs.donor_id.unique()
    }
    obs["key"] = obs.donor_id.map(keys)
    return obs


units = pd.read_csv(release / "units.tsv", sep="\t")
units = units[units.project.eq(sc_project)]
assert units.file_id.nunique() == 1 and set(units.scale) == {"counts"}
registry = pd.read_csv(multi / "gland_donors.tsv", sep="\t").set_index(
    "donor", verify_integrity=True
)
profiles = pd.read_csv(multi / "gland_profiles.tsv", sep="\t")
groups = pd.read_csv(tables / "overlap_groups.tsv", sep="\t")
projects = set(groups.loc[groups.value.eq(collection), "project"])
assert projects == set(registry.project) | {sc_project}
manifest = pd.read_csv(
    tables / "manifest.tsv", sep="\t", usecols=["file_id", "path", "projects", "expected_bytes"]
).set_index("file_id")
sp = pd.concat(
    [
        source_obs(fid, project, spatial=True)
        for fid, project in registry[["file_id", "project"]].drop_duplicates().values
    ]
)
assert sp.groupby("key").size().eq(registry.tissue_spots).all()
eligible = registry[registry.status.eq("case")]
assert set(profiles.donor) == set(eligible.index)
assert set(profiles.area) == {"high", "low"} and not profiles.duplicated(["donor", "area"]).any()
assert profiles.groupby("donor").size().eq(2).all()
assert profiles.spots.eq(profiles.donor.map(eligible.per_quartile)).all()

# Only use reference atlas named profiles and cross-check the H5AD row in each import unit.
source = source_obs(units.file_id.iloc[0], sc_project)
selected = np.load(release / "analysis_rows.npy", mmap_mode="r")
parts = []
with h5py.File(release / "HiMOHub.h5ad", "r") as f:
    for u in units.itertuples():
        keep = figure_mask("named", u.start, u.stop)
        a, b = np.searchsorted(selected, [u.start, u.stop])
        assert np.array_equal(selected[a:b], u.start + np.flatnonzero(keep))
        cols = ["row", "source_index", "unit", "donor", "reference_class", "lineage", "total"]
        x = read_obs(f["obs"], cols, slice(u.start, u.stop)).loc[keep].reset_index(drop=True)
        assert x.unit.eq(u.unit).all()
        imported = (
            pd.read_csv(
                (release.parent / u.matrix).with_name("obs.tsv.gz"),
                sep="\t",
                usecols=["row", "donor"],
            )
            .iloc[x.source_index]
            .reset_index(drop=True)
        )
        assert imported.row.eq(x.row).all() and imported.donor.eq(x.donor).all()
        parts.append(x.join(source.iloc[x.row].reset_index(drop=True)))
sc = pd.concat(parts, ignore_index=True)
assert sc.row.is_unique and sc.donor.ne("").all()
assert (
    sc.groupby("donor").key.nunique().eq(1).all() and sc.groupby("key").donor.nunique().eq(1).all()
)
assert sc.reference_class.eq("case").equals(sc.disease.eq("Sjogren syndrome"))
paired = sc[sc.key.isin(eligible.index)].copy()
sp_pair = sp[sp.key.isin(paired.key)]
assert paired.reference_class.eq("case").all()
for field in ["donor_id"] + traits:
    assert not paired[field].isin(["", "unknown"]).any()
    assert set(zip(paired.key, paired[field])) == set(zip(sp_pair.key, sp_pair[field]))
    assert paired.groupby("key")[field].nunique().eq(1).all()
same_sample = set(zip(paired.key, paired.Sample)) & set(zip(sp_pair.key, sp_pair.Sample))

rows = []


def report(stage, metric, value):
    rows.append(dict(stage=stage, metric=metric, count=int(value)))


report("ReferenceAtlas_named", "donors_all", sc.key.nunique())
report("ReferenceAtlas_named", "donors_Sjogren", sc.loc[sc.reference_class.eq("case"), "key"].nunique())
report("Visium", "blocks", registry.file_id.nunique())
report("Visium", "donors_all", len(registry))
report("Visium", "donors_Sjogren_eligible_high_and_low", len(eligible))
report("paired", "donor_id_and_traits_match", paired.key.nunique())
report(
    "paired", "donors_with_matching_nonempty_Sample_label", len({k for k, s in same_sample if s})
)
report("paired", "ReferenceAtlas_named_profiles", len(paired))
report("paired", "Visium_QC_spots", eligible.loc[paired.key.unique(), "qc"].sum())
report(
    "paired", "Visium_spots_each_quartile", eligible.loc[paired.key.unique(), "per_quartile"].sum()
)
by = paired.groupby(["donor", "lineage"]).total.agg(["size", "sum"])
ok = ((by["size"] >= 20) & (by["sum"] >= 10_000)).unstack(fill_value=False)
for lineage, n in ok.sum().items():
    report("paired_donors_ge20_cells_ge10000_counts", lineage, n)
report("paired_donors_ge20_cells_ge10000_counts", "Epithelial + T", (ok.Epithelial & ok["T"]).sum())
out = pd.DataFrame(rows)
out.to_csv(here / "gland_pairs.tsv", sep="\t", index=False)
print(out.to_string(index=False))
