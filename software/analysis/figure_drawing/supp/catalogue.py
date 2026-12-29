from pathlib import Path
import pandas as pd, numpy as np
import json, re

base = Path("../..")
registry = {}


def add(prefix, path, sub="", files=None):
    source = base / path
    for p in source.glob(sub + "*.tsv*"):
        stem = p.name.split(".tsv")[0].replace(sub, "")
        if files and stem not in files.split():
            continue
        registry[prefix + stem] = p


add(
    "P",
    "program_catalog/program",
    files="density annotation_tests gene_pc marker_source identity same_tissue specificity pc_disease recurrent singles goblet goblet_genes pc_fixed",
)
add("T", "program_catalog/core/data", files="tissue_platform controls")
add("T", "program_catalog/tissue/data", files="transfers")
for pre, path, sub in [
    ("B", "paired_tissues/subtypes", ""),
    ("F", "paired_tissues/csf", ""),
    ("H", "holdout_studies/holdout", ""),
    ("N", "regional_validation/neighborhood", ""),
    ("R", "tissue_niches/resolution", "Course_"),
    ("Q", "cell_origin/multi22", "Quiet_"),
    ("D", "cell_origin/multi22", "Rectal_"),
    ("C", "tissue_context/context24", "Context24_"),
    ("J", "tissue_context/core24", "Course24_"),
    ("A", "cellular_landscape/core27", "Source27_"),
    ("V", "cellular_landscape/airspace27", "Space27_"),
    ("M", "response_endotypes/modules28", "Module28_"),
    ("K", "response_endotypes/core28", "Transfer28_"),
    ("G", "response_endotypes/endotypes28", "Gradient28_"),
    ("E", "response_endotypes/clinical28", "Clinical28_"),
    ("Y", "clinical_and_agent_studies/clinical29", "Clinical29_"),
]:
    add(pre, path + "/public", sub)


def read(k, **kw):
    return pd.read_table(registry[k], low_memory=False, **kw)


if __name__ == "__main__":
    for k, f in sorted(registry.items()):
        try:
            a = read(k, nrows=1)
            print(k, " ".join(a.columns))
        except Exception as ex:
            print(k, ex)
