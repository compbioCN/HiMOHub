from pathlib import Path
import pandas as pd, numpy as np
import json, re

base = Path("../..")
D = lambda i: base / f"HiMOHub_step{i}"
registry = {}


def add(prefix, path, sub="", files=None):
    source = D(path.split("/")[0]) / path.split("/", 1)[1]
    for p in source.glob(sub + "*.tsv*"):
        stem = p.name.split(".tsv")[0].replace(sub, "")
        if files and stem not in files.split():
            continue
        registry[prefix + stem] = p


add(
    "P",
    "13/program",
    files="density annotation_tests gene_pc marker_source identity same_tissue specificity pc_disease recurrent singles goblet goblet_genes pc_fixed",
)
add("T", "13/core/data", files="tissue_platform controls")
add("T", "13/tissue/data", files="transfers")
for pre, path, sub in [
    ("B", "17/subtypes", ""),
    ("F", "17/csf", ""),
    ("H", "19/holdout", ""),
    ("N", "20/neighborhood", ""),
    ("R", "21/resolution", "Course_"),
    ("Q", "22/multi22", "Quiet_"),
    ("D", "22/multi22", "Rectal_"),
    ("C", "24/context24", "Context24_"),
    ("J", "24/core24", "Course24_"),
    ("A", "27/core27", "Source27_"),
    ("V", "27/airspace27", "Space27_"),
    ("M", "28/modules28", "Module28_"),
    ("K", "28/core28", "Transfer28_"),
    ("G", "28/endotypes28", "Gradient28_"),
    ("E", "28/clinical28", "Clinical28_"),
    ("Y", "29/clinical29", "Clinical29_"),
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
