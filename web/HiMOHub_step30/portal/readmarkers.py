"""Extract archive first. Example: read('lineage', 0).to_csv('first.tsv', sep='\t', index=False)."""

from pathlib import Path
import pandas as pd
import numpy as np

P = Path(__file__).resolve().parent


def read(level="lineage", index=0):
    if level not in ("lineage", "local", "subtype"):
        raise ValueError("Unknown annotation")
    x = pd.read_csv(P / "genes.tsv", sep="\t", keep_default_na=False)
    x["label"] = pd.read_csv(P / (level + ".tsv"), sep="\t").iloc[index].label
    z, fc, p, q = np.load(P / (level + ".npy"), mmap_mode="r")[index].astype(float)
    x["z"] = z
    x["log2fc"] = fc
    x["neg_log10_p"] = p
    x["neg_log10_q"] = q
    x["p"] = 10.0 ** (-p)
    x["q"] = 10.0 ** (-q)
    with np.load(P / (level + "_agg.npz")) as a:
        n, s, k = a["n"], a["s"].astype(float), a["p"]
        inside = n[:, index]
        outside = n.sum(1) - inside
        x["n"] = inside
        x["n_rest"] = outside
        x["mean"] = s[:, index] / np.maximum(inside, 1)
        x["other"] = (s.sum(1) - s[:, index]) / np.maximum(1, outside)
        x["pct"] = 100.0 * k[:, index] / np.maximum(inside, 1)
        x["pct_rest"] = 100.0 * (k.sum(1) - k[:, index]) / np.maximum(1, outside)
    return x[np.isfinite(z)].sort_values("neg_log10_q", ascending=False)
