"""Directional enrichment per molecular assay using its measured gene universe."""

import json, os, sys, numpy as np, pandas as pd
from pathlib import Path
from collections import Counter
from multiprocessing import Pool
from scipy.stats import hypergeom, false_discovery_control
from omics import service as om
from perstudy import service as sc

base = Path(__file__).resolve().parent
folder = base / "ora"
folder.mkdir(exist_ok=True)
allowed = {
    "array",
    "bulk_RNA",
    "Bulk RNA",
    "Microarray",
    "spatial_RNA",
    "Olink",
    "MS_proteome",
    "SomaScan",
    "CITE / AbSeq",
    "MS_LFQ",
    "MS_SRM",
    "cytokine_array",
}


def run(k):
    r = om.keys[k]
    if (
        r["assay"] not in allowed
        or not {"gene", "effect", "q"} <= set(r["fields"])
        or r.get("descriptive")
    ):
        return
    with np.load(om.file(k)) as a:
        q = a["q_recomputed"] if "q_recomputed" in a.files else a["q"]
        fc = a["effect"]
        genes = np.char.upper(a["gene"].astype("U"))
        good = np.isfinite(fc) & np.isfinite(q) & (q >= 0) & (q <= 1)
        seen = Counter(genes.tolist())
        valid = {
            g: j
            for j, g in enumerate(genes.tolist())
            if good[j] and seen[g] == 1 and g in sc._GENEMAP
        }
        up = {g for g, j in valid.items() if q[j] < 0.05 and fc[j] > 0}
        down = {g for g, j in valid.items() if q[j] < 0.05 and fc[j] < 0}
    if len(valid) < 20:
        return
    rows = []
    for program, gs in sc._SIGNATURES.items():
        assayed = set(g.upper() for g in gs) & valid.keys()
        if len(assayed) < 5 or len(assayed) >= len(valid):
            continue
        for pos, hits in [("Up", up), ("Down", down)]:
            x = hits & assayed
            rows.append(
                dict(
                    program=program,
                    direction=pos,
                    tested=len(valid),
                    measured=len(assayed),
                    hits=len(hits),
                    overlap=len(x),
                    expected=len(hits) * len(assayed) / len(valid),
                    genes=", ".join(sorted(x)),
                )
            )
    if not rows:
        return
    d = pd.DataFrame(rows)
    d["p"] = hypergeom.sf(d.overlap - 1, d.tested, d.measured, d.hits)
    d["q"] = false_discovery_control(d.p)
    d.sort_values(["p", "overlap"], ascending=[True, False], inplace=True)
    (folder / (k + ".json")).write_text(json.dumps(d.to_dict("records"), allow_nan=False))
    return {
        f: r.get(f, "")
        for f in ["key", "project", "assay", "source", "name", "site", "case", "ref"]
    } | dict(
        background=len(valid),
        up=len(up),
        down=len(down),
        tests=len(rows),
        hits=int((d.q < 0.05).sum()),
    )


if __name__ == "__main__":
    with Pool(6) as pool:
        rows = [r for r in pool.map(run, list(om.keys)) if r]
    t = pd.DataFrame(rows)
    t.to_csv(base / "molecular.tsv", index=False, sep="\t")
    print(
        t.groupby("assay")[["tests", "hits"]].sum(),
        len(t),
        t.project.nunique(),
        t.tests.sum(),
        t.hits.sum(),
    )
