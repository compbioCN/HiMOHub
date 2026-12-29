"""Check competing broad marker signatures in the reference subsample.

Groups summarize original annotations, never biological replicates. This is a
screening table. The independently checked labels are listed in conflicts.tsv.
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
            key = (meta["project"], lineage, label, mode)
            a = x[ix, :]
            means[key] += a.sum(axis=0).A1
            detection[key] += np.asarray((a > 0).sum(axis=0)).ravel()
            totals[key] += len(ix)
            tissues[key].update(obs.loc[ix, "tissue"])

    index = {g: j for j, g in enumerate(genes)}
    avoid = set(
        "S100A8 S100A9 S100A12 CD74 IL7R CD2 FCER1G CTSB CD37 LYZ VCAN CTSS CD38 HBB HBA1 HBA2 LPL HLA-DOB IGHM IGHD GATA2 HSP90B1 XBP1 CD40 KLRB1".split()
    )
    ids = {t: [index[g] for g in v if g in index and g not in avoid] for t, v in MAJOR.items()}
    from context import compatible

    rows = []
    for k, n in totals.items():
        if n < 20:
            continue
        p, lin, label, mode = k
        site = tissues[k].most_common(1)[0][0]
        m = means[k] / n
        d = detection[k] / n
        val = np.sqrt(np.minimum(1, m) * d)
        top = {t: sorted(js, key=lambda j: -val[j])[:5] for t, js in ids.items()}
        score = {t: np.mean(val[js]) for t, js in top.items()}
        lead = max((t for t in ids if compatible(t, site)), key=score.get)
        gap = score[lead] - score[lin]
        ratio = (score[lead] + 0.02) / (score[lin] + 0.02)
        flag = int(
            (gap > 0.12 and ratio > 1.7) or (score[lin] < 0.025 and gap > 0.065 and ratio > 3)
        )
        fmt = lambda t: "|".join(f"{genes[j]}={d[j]:.2f}" for j in top[t])
        rows.append(
            dict(
                project=p,
                label=label,
                mode=mode,
                top_tissue=site,
                sample_n=n,
                lineage=lin,
                signature=lead,
                assigned_score=round(score[lin], 3),
                leading_score=round(score[lead], 3),
                assigned_detected=fmt(lin),
                leading_detected=fmt(lead),
                review=flag,
            )
        )
    rows.sort(key=lambda r: (-r["review"], -r["sample_n"], r["project"], r["label"]))
    with (HERE / "source_review.tsv").open("w") as f:
        t = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=list(rows[0]))
        t.writeheader()
        t.writerows(rows)
    print(len(rows), "reviewed", sum(r["review"] for r in rows), "with competing signatures")


if __name__ == "__main__":
    aggregate()
