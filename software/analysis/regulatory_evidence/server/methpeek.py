"""Locate registered methylation result files for the probe summary builder."""

import gzip
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[1]


def sources():
    files = pd.read_table(root.parent / "source_registry/tables/manifest.tsv", low_memory=False)
    studies = pd.read_table(root / "release/Study_directory_15.tsv")
    registered = studies[
        studies.access.eq("registration") & studies.assay.eq("DNA methylation")
    ]
    matched = files.merge(registered, left_on="projects", right_on="project")
    results = matched[(matched.category == "result") & (matched.expected_bytes > 40000)]
    return results.drop_duplicates(["idx", "file_id"])


def stream(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    return opener(path, "rt", errors="replace")
