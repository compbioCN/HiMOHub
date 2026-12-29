"""Confirm large cross-lineage conflicts using marker co-detection per reference cell."""

import csv, json
from collections import defaultdict, Counter
import pandas as pd
import numpy as np
import scipy.sparse as sp
from ontology import HERE

MARKERS = {
    ("CELLxGENE/19053a", "gastrointestinal tract (lamina propria) macrophage"): (
        "Fibroblast",
        "COL3A1 COL1A1 COL1A2 DCN LUM DPT",
        "C1QA C1QC CD68 LST1 CD14 TYROBP",
    ),
    ("CELLxGENE/0e5c75", "platelet"): (
        "Basophil",
        "CLC HDC FCER1A IL3RA CCR3 MS4A2",
        "PF4 PPBP GP9 GP1BA GP1BB GP6",
    ),
    ("CELLxGENE/d18736", "myeloid dendritic cell"): (
        "T",
        "CD3D CD3E CD3G TRAC TRBC1 TRBC2",
        "CD1C CD1E CLEC10A FCER1A CLEC9A XCR1",
    ),
    ("CELLxGENE/5e9d99", "subepithelial intestinal fibroblast"): (
        "MonoMac",
        "LST1 TYROBP CD14 CD68 FCN1 C1QA",
        "COL3A1 COL1A1 COL1A2 DCN LUM DPT",
    ),
    ("CELLxGENE/fe7aae", "cardiac neuron"): (
        "Glia",
        "MPZ CDH19 S100B SOX10 ERBB3 PMP22",
        "SNAP25 SYT1 STMN2 TUBB3 NEFL MAP2",
    ),
    ("GEO/GSE324954", "Neuron"): (
        "Glia",
        "MPZ CDH19 S100B SOX10 PLP1 PMP22",
        "SNAP25 SYT1 STMN2 TUBB3 NEFL MAP2",
    ),
    ("GEO/GSE212837", "NKTcell"): (
        "Other",
        "CPS1 ALB FGB APOB SERPINA1 CYP2E1",
        "CD3D CD3E CD3G TRAC TRBC1 TRBC2",
    ),
}


def check():
    base = HERE.parent / "core"
    index = {
        r["gene"]: j
        for j, r in enumerate(csv.DictReader((base / "genes.tsv").open(), delimiter="\t"))
    }
    stats = defaultdict(Counter)
    for q in sorted((base / "units").glob("*/qc.json")):
        meta = json.loads(q.read_text())
        for (prefix, label), (target, new, old) in MARKERS.items():
            p = meta["project"]
            if not p.startswith(prefix):
                continue
            obs = pd.read_pickle(q.parent / "obs.pkl").iloc[np.load(q.parent / "sample.npy")]
            keep = (obs.label == label).to_numpy()
            if not keep.any():
                continue
            x = sp.load_npz(q.parent / "sample.npz")[keep]
            hit = lambda panel: np.ravel((x[:, [index[g] for g in panel.split()]] > 0).sum(axis=1))
            a, b = hit(new), hit(old)
            stats[p, label, target, new, old].update(
                n=len(a),
                alt=(a >= 2).sum(),
                orig=(b >= 2).sum(),
                alt_one=(a >= 1).sum(),
                orig_one=(b >= 1).sum(),
            )
    rows = []
    for (p, label, target, new, old), c in sorted(stats.items()):
        print(p, label, c)
        n = c["n"]
        replacement = (
            target if n >= 20 and c["alt"] / n >= 0.65 and c["orig"] / n < 0.1 else "Other"
        )
        basis = (
            f"Reference subsample of {n} profiles. Two or more of {new.replace(' ', ', ')} detected in {c['alt'] / n:.1%}. "
            f"Two or more of {old.replace(' ', ', ')} detected in {c['orig'] / n:.1%}."
        )
        rows.append(dict(project=p, label=label, proposed=replacement, basis=basis))
    with (HERE / "conflicts.tsv").open("w") as f:
        t = csv.DictWriter(
            f,
            delimiter="\t",
            lineterminator="\n",
            fieldnames=["project", "label", "proposed", "basis"],
        )
        t.writeheader()
        t.writerows(rows)


if __name__ == "__main__":
    check()
