"""Single reference atlas analysis cohort. All views select the same archive rows."""

import os
import csv
from pathlib import Path
import re

ROOT = (
    Path(os.environ.get("HIMOHUB_REFERENCE_ATLAS_RELEASE") or Path(__file__).resolve().parent)
    .expanduser()
    .resolve()
)
LEVELS = ("named", "global", "assigned")  # Backward-compatible argument names.
EXPECTED_N = 23_031_807
PLACEHOLDER = re.compile(r"\b(?:unresolved|unknown|unassigned|unclassified|undetermined)\b", re.I)


def allowed_clusters(level="named"):
    """Return the same high/moderate named clusters for every analysis level."""
    if level not in LEVELS:
        raise ValueError(f"Use one of {LEVELS}")
    rows = {}
    with (ROOT / "clusters.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["kind"] != "named_cluster" or r["confidence"] not in {"high", "moderate"}:
                continue
            lineage, cluster = r["lineage"].strip(), r["cluster"].strip()
            if (
                not lineage
                or lineage.lower() == "other"
                or PLACEHOLDER.search(lineage)
                or not re.fullmatch(re.escape(lineage) + r"\.\d+", cluster)
                or cluster.endswith(".00")
                or not r["name"].strip()
                or PLACEHOLDER.search(r["name"])
                or cluster in rows
            ):
                raise ValueError(f"Invalid named cluster {cluster}")
            rows[cluster] = r
    if len(rows) != 258 or sum(int(r["n"]) for r in rows.values()) != EXPECTED_N:
        raise ValueError("Cluster table does not match the frozen reference atlas analysis cohort")
    return rows


def figure_mask(level="named", start=0, stop=None):
    """Return a Boolean mask for archive rows [start, stop), in original H5AD order."""
    import h5py
    import numpy as np

    keep = allowed_clusters(level)
    with h5py.File(ROOT / "HiMOHub.h5ad", "r") as f:
        obs = f["obs"]
        n = len(obs["_index"])
        if stop is None:
            stop = n
        if not 0 <= start <= stop <= n:
            raise IndexError((start, stop))
        names = obs["cluster/categories"].asstr()[:]
        codes = obs["cluster/codes"][start:stop]
        mask = (codes >= 0) & np.isin(names, list(keep))[codes]
        # Require each selected cell's assignment to match its own cluster, not
        # merely some other allowed name or lineage.
        for field, key in (
            ("lineage", "lineage"),
            ("subtype", "name"),
            ("confidence", "confidence"),
        ):
            ids = {v: i for i, v in enumerate(obs[field + "/categories"].asstr()[:])}
            expected = np.array([ids[keep[k][key]] if k in keep else -2 for k in names], dtype="i4")
            mask &= obs[field + "/codes"][start:stop] == expected[codes]
        if start == 0 and stop == n and mask.sum() != EXPECTED_N:
            raise ValueError("Unexpected analysis row count in the current H5AD")
        return mask


if __name__ == "__main__":
    print("reference atlas analysis profiles", int(figure_mask().sum()))
