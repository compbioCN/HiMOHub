"""Optional marker-panel sanity check on the atlas' reference subsample.

Groups summarize original annotations, never biological replicates. The subtype
scorer can be run without reading label hints via --blind. Results stay in check/.
"""

from pathlib import Path
from collections import defaultdict, Counter
import csv, gzip, json
import numpy as np
import pandas as pd
import scipy.sparse as sp
from ontology import HERE, MAJOR, major


def aggregate():
    base = HERE.parent / "core"
    out = HERE / "check"
    out.mkdir(exist_ok=True)
    panels = list(csv.DictReader((HERE / "panels.tsv").open(), delimiter="\t"))
    use = {k for a in panels for k in a["genes"].split("|")} | {
        k for v in MAJOR.values() for k in v
    }
    features = [r["gene"] for r in csv.DictReader((base / "genes.tsv").open(), delimiter="\t")]
    cols = [j for j, s in enumerate(features) if s in use]
    genes = np.array(features)[cols]
    means = defaultdict(lambda: np.zeros(len(cols)))
    detection = defaultdict(lambda: np.zeros(len(cols)))
    totals = Counter()
    tissues = defaultdict(Counter)
    for q in sorted((base / "units").glob("*/qc.json")):
        try:
            meta = json.loads(q.read_text())
        except json.JSONDecodeError:
            continue
        if not meta["labels"]:
            continue
        obs = pd.read_pickle(q.parent / "obs.pkl").iloc[np.load(q.parent / "sample.npy")]
        keep = (obs.origin != "Other").to_numpy()
        if not keep.any():
            continue
        obs = (
            obs.loc[keep, ["label", "origin", "mode", "tissue"]].astype(str).reset_index(drop=True)
        )
        x = sp.load_npz(q.parent / "sample.npz")[keep, :][:, cols]
        x.sum_duplicates()
        x.eliminate_zeros()
        for (label, lineage, mode), ix in obs.groupby(["label", "origin", "mode"]).indices.items():
            if lineage not in MAJOR or lineage != major(label):
                continue
            key = (lineage, label, mode)
            a = x[ix, :]
            means[key] += a.sum(axis=0).A1
            detection[key] += np.asarray((a > 0).sum(axis=0)).ravel()
            totals[key] += len(ix)
            tissues[key].update(obs.loc[ix, "tissue"])
    keys = sorted(k for k in totals if totals[k] >= 30)
    ids = [f"check{i:04d}" for i in range(len(keys))]
    with gzip.open(out / "original.tsv.gz", "wt") as f:
        t = csv.writer(f, delimiter="\t", lineterminator="\n")
        t.writerow(["cluster", "lineage", "label", "tissue", "mode", "cells"])
        for i, k in zip(ids, keys):
            for tissue, n in tissues[k].most_common():
                t.writerow([i, k[0], k[1], tissue, k[2], n])
    np.savez_compressed(
        out / "expression.npz",
        cluster=np.array(ids),
        lineage=np.array([k[0] for k in keys]),
        symbols=genes,
        mean=np.array([means[k] / totals[k] for k in keys], dtype="f"),
        detected=np.array([detection[k] / totals[k] for k in keys], dtype="f"),
    )
    print(len(keys), "source label/mode groups across", len({k[0] for k in keys}), "lineages")


if __name__ == "__main__":
    aggregate()
