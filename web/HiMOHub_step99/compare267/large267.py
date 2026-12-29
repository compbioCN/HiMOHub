"""Bounded raw-label view for the one 1.4M-row study table, pinned to S264 inputs.

The ordinary service first expands all identifiers into Python strings and full Unicode
arrays. Keep packed ASCII in memory, and convert just the requested rows.
"""

import gzip, hashlib
import numpy as np
from pathlib import Path

ID = "m1345_b3883c8cb76dc0"
FILES = (
    "168358bf339c905b14b7fe0dd82241f8531136877160218b2582f9c19ae86b52",
    "e55b7878bfb9e278635d7556db9a791a6252a3ec82a507952536e0decc0ddb3c",
)


class Labels:
    def __init__(self, path, i, positions):
        with path.open("rb") as raw:
            if hashlib.file_digest(raw, "sha256").hexdigest() != FILES[i]:
                raise ValueError("Recheck the matrix annotation version.")
        with (gzip.open if i else open)(path, "rb") as f:
            lines = (
                (line.rstrip(b"\n") for line in f) if i else (line.split(b"\t", 1)[0] for line in f)
            )
            self.column = np.fromiter(lines, dtype="S25" if i else "S7", count=1432143)
            if f.read(1):
                raise ValueError("Recheck the source annotation row count.")
        self.positions = positions

    def __getitem__(self, j):
        return self.column[self.positions[j]].decode("ascii")


def fast(bulk, pair):
    k = pair["matrix"]
    x = np.load(bulk.D / (ID + ".de.npy"), mmap_mode="r", allow_pickle=False)
    ids = x[:, 0].astype(np.int32)
    if (
        k + "c0" != ID
        or len(x) != 1411396
        or ids.min() < 0
        or ids.max() >= 1432143
        or not np.array_equal(x[:, 0], ids)
    ):
        raise ValueError("The archived feature order has changed.")
    probes = Labels(bulk.S / (k + ".txt"), 0, ids)
    genes = Labels(
        Path(__file__).resolve().parents[2] / "HiMOHub_step59/data" / (k + ".symbols.gz"), 1, ids
    )
    return (
        ["Gene", "Feature", "Difference", "CI low", "CI high", "P", "FDR"],
        genes,
        probes,
        x[:, 1:],
        x[:, 4],
        pair,
    )
