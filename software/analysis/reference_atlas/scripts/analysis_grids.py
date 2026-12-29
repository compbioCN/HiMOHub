"""Rebuild both plot grids from identical H5AD rows, without changing archive strata."""

from pathlib import Path
import sys
import h5py
import json
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RELEASE = ROOT / "release"
sys.path.insert(0, str(RELEASE))
from figure_selection import ROOT as READER_ROOT, allowed_clusters, figure_mask, EXPECTED_N

if READER_ROOT != RELEASE:
    raise RuntimeError("Unset HIMOHUB_REFERENCE_ATLAS_RELEASE when rebuilding in a local working copy")


def bin_xy(x, model, size):
    if model in ("Stellate", "Odontoblast"):
        model = "rare/" + model
    ref = pd.read_csv(ROOT / "models" / model / "umap.tsv", sep="\t").to_numpy()
    if not np.isfinite(x).all():
        raise ValueError(f"Missing {model} coordinates")
    q = np.rint((x - ref.min(0)) * (size - 1) / np.ptp(ref, axis=0).max())
    v = np.clip(q, 0, size - 1).astype("i8")
    return v[:, 0] * size + v[:, 1]


def write_grid(file, encoded, size, labels, by_cluster):
    bins, n = np.unique(encoded, return_counts=True)
    group = bins % 6
    feature = labels[bins // 6 % len(labels)]
    pixel = bins // 6 // len(labels)
    assert sum(map(int, n)) == EXPECTED_N
    meta = allowed_clusters()
    lineages = np.array([meta[k]["lineage"] for k in labels]) if by_cluster else labels
    df = pd.DataFrame(
        dict(
            x=pixel // size,
            y=pixel % size,
            lineage=lineages[bins // 6 % len(labels)],
            mode=np.array(["cell", "nucleus"])[group % 2],
            arm=np.array(["case", "control", "other"])[group // 2],
            n=n,
        )
    )
    if by_cluster:
        df["cluster"] = feature
    dest = ROOT / "report" / file
    tmp = dest.with_suffix(".tmp")
    df.to_csv(
        tmp, sep="\t", index=False, compression={"method": "gzip", "compresslevel": 2, "mtime": 0}
    )
    tmp.replace(dest)
    print(file, len(df), int(n.sum()), flush=True)


def main():
    keep = figure_mask()
    meta = allowed_clusters()
    with h5py.File(RELEASE / "HiMOHub.h5ad", "r") as f:
        obs = f["obs"]

        def cat(key):
            g = obs[key]
            names = g["categories"].asstr()[:]
            codes = g["codes"][:][keep]
            assert codes.min() >= 0
            return names, codes

        def counts(key):
            names, codes = cat(key)
            return {s: int(v) for s, v in zip(names, np.bincount(codes, minlength=len(names))) if v}

        clusters = np.array(sorted(meta))
        lineage_names, il = cat("lineage")
        cluster_names, cluster_codes = cat("cluster")
        index = {k: i for i, k in enumerate(clusters)}
        ic = np.array([index.get(k, -1) for k in cluster_names], dtype="i4")[cluster_codes]
        assert ic.min() >= 0 and all(
            meta[k]["n"] == str(v) for k, v in zip(clusters, np.bincount(ic))
        )
        modes, cm = cat("modality")
        arms, ca = cat("reference_class")
        code = (modes == "nucleus").astype("i4")[cm] + 2 * np.array(
            [{"case": 0, "control": 1}.get(k, 2) for k in arms], "i4"
        )[ca]
        donors = counts("donor")
        stats = dict(
            profiles=int(keep.sum()),
            archive_rows=len(keep),
            excluded=int((~keep).sum()),
            lineages=len(counts("lineage")),
            clusters=len(clusters),
            display_names=len(counts("subtype")),
            projects=len(counts("project")),
            blocks=len(counts("block")),
            donor_codes=len(set(donors) - {""}),
            without_donor=donors.get("", 0),
            modality=counts("modality"),
            confidence=counts("confidence"),
            scale=counts("scale"),
            reference_class=counts("reference_class"),
        )
        print(stats, flush=True)
        selected = np.flatnonzero(keep).astype("i4")
        assert np.all(np.diff(selected) > 0)
        np.save(RELEASE / "analysis_rows.npy", selected)
        (RELEASE / "analysis_counts.json").write_text(json.dumps(stats, indent=2) + "\n")
        x = f["obsm/X_umap"][:][keep]
        pixel = bin_xy(x, "Global", 900)
        write_grid(
            "global.tsv.gz", (pixel * len(lineage_names) + il) * 6 + code, 900, lineage_names, False
        )
        del x, pixel
        y = f["obsm/X_umap_within"][:][keep]
        coord = np.empty(len(y), dtype="i8")
        for idx in np.unique(il):
            rows = np.flatnonzero(il == idx)
            coord[rows] = bin_xy(y[rows], lineage_names[idx], 400)
        write_grid("within.tsv.gz", (coord * len(clusters) + ic) * 6 + code, 400, clusters, True)


if __name__ == "__main__":
    main()
