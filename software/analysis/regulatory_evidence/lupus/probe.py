import os
import glob, h5py, numpy as np, pandas as pd
from pathlib import Path

root = Path(__file__).resolve().parents[2]
reference_atlas = root / "reference_atlas"
source = glob.glob(os.environ["HIMOHUB_DATA_ROOT"].rstrip("/") + "/objects/e9/e9313*/*")[0]


def obs(k, h):
    group = h["obs"][k]
    return pd.Categorical.from_codes(group["codes"][:], group["categories"].asstr()[:])


def raw():
    with h5py.File(source) as h:
        keys = [
            "donor_id",
            "disease",
            "disease_state",
            "sample_uuid",
            "Processing_Cohort",
            "self_reported_ethnicity",
            "sex",
            "ct_cov",
        ]
        return pd.DataFrame({k: obs(k, h) for k in keys})


if __name__ == "__main__":
    d = raw()
    print(
        d.groupby("disease_state", observed=True).agg(
            {"donor_id": "nunique", "sample_uuid": "nunique", "disease_state": "size"}
        )
    )
    print(d.groupby("donor_id", observed=True).disease_state.nunique().value_counts())
    print(pd.crosstab(d.Processing_Cohort, d.disease_state))
    print(
        d.groupby(["disease_state", "donor_id"], observed=True)
        .size()
        .reset_index()
        .groupby("disease_state", observed=True)
        .size()
    )
    print(d.groupby("donor_id", observed=True).disease_state.unique().astype(str).value_counts())
