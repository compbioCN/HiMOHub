"""Project standardized changes or site gaps onto the published HiMOHub axes."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "public"
COLUMNS = [
    "Adhesion",
    "Junctions",
    "Myeloid",
    "Plasma",
    "Interferon",
    "CXCL9/10",
    "Collagen",
    "Fibroblast activation",
]
AXES = ["Inflammatory decline", "Matrix shift"]


def project_changes(df, exclude):
    weights = pd.read_table(DATA / "Axis26_loadings.tsv")
    fit = weights.loc[weights.excluded == exclude]
    if len(fit) != 16:
        raise ValueError(
            "Unknown fit. Select Full, Gut, Skin, Joint or a study in Axis26_loadings."
        )
    L = fit.pivot(index="score", columns="axis", values="weight").loc[COLUMNS, AXES]
    if df.empty or not df.columns.is_unique or not set(COLUMNS) <= set(df.columns):
        raise ValueError("Supply one row per record with all eight program changes.")
    scores = df[COLUMNS].astype(float)
    if not np.isfinite(scores.to_numpy()).all():
        raise ValueError("Missing or infinite program change")
    return scores @ L


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "input", type=Path, help="TSV with record and eight follow-up minus baseline scores"
    )
    p.add_argument("output", type=Path, help="path to a new TSV")
    p.add_argument("--exclude", required=True, help="Gut, Joint, Skin, Full or one study accession")
    args = p.parse_args()
    raw = pd.read_table(args.input, dtype={"record": str}, keep_default_na=False)
    if len(raw.columns) != 9 or "record" not in raw or (raw.record.str.strip() == "").any():
        raise ValueError("Expect a nonempty record field plus exactly eight program columns")
    out = project_changes(raw.set_index("record", verify_integrity=True), args.exclude)
    out.to_csv(args.output, sep="\t", mode="x", float_format="%.10g")


if __name__ == "__main__":
    main()
