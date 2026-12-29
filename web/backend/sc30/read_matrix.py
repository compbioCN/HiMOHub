"""Iterate over the units of a HiMOHub sparse study ZIP after extraction."""

from pathlib import Path
from collections import Counter
import csv
import numpy as np
from scipy.sparse import csc_matrix


def matrices(folder=Path(__file__).resolve().parent):
    """Yield matrix ID, CSC profiles x genes, gene names and per-gene source feature count."""
    root = Path(folder)
    with (root / "cells.tsv").open(encoding="utf-8") as f:
        size = Counter(x["unit"] for x in csv.DictReader(f, delimiter="\t"))
    genes = (root / "genes.tsv").read_text().splitlines()[1:]
    with (root / "n_source_features.tsv").open() as fh:
        rows = csv.reader(fh, delimiter="\t")
        assert next(rows)[1:] == genes
        for unit, *features in rows:
            values, indices, ptr = [
                np.load(root / unit / (key + ".npy"), mmap_mode="r")
                for key in ("value", "row", "ptr")
            ]
            m = csc_matrix((values, indices, ptr), shape=(size[unit], len(genes)), copy=False)
            yield unit, m, genes, np.asarray(features, dtype="i4")


if __name__ == "__main__":
    for name, matrix, symbols, features in matrices():
        print(name, matrix.shape, "Measured genes", int((features > 0).sum()))
