"""Read the named reference atlas analysis cohort. The full archive remains read-only.

Keep the expression directory beside HiMOHub.h5ad. For QC only, pass
archive=True to open_atlas() or fetch() to include every archived profile.
"""

import csv
from pathlib import Path
import sqlite3

if __package__:
    from .figure_selection import figure_mask
else:
    from figure_selection import figure_mask

root = Path(__file__).resolve().parent


def check_files():
    with (root / "expression_blocks.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for row in rows:
        path = root / row["file"]
        if not path.is_file() or path.stat().st_size != int(row["bytes"]):
            raise IOError(f"Missing or incomplete expression block {path}")
    return len(rows)


def open_atlas(*, archive=False):
    """Return a backed analysis view or the full backed object for archive QC.

    This reads all annotations and coordinates into memory. Use fetch() for
    work in small blocks. Close the backing file with atlas.file.close().
    """
    import anndata as ad

    check_files()
    x = ad.read_h5ad(root / "HiMOHub.h5ad", backed="r")
    if archive:
        return x
    try:
        return x[figure_mask("named"), :]
    except Exception:
        x.file.close()
        raise


def summary():
    """Open read-only SQLite with connection-local analysis_* views.

    analysis_clusters, analysis_strata, analysis_lineages and analysis_projects
    all use high/moderate named clusters. Original tables retain archive counts.
    """
    db = sqlite3.connect((root / "HiMOHub_atlas.sqlite").as_uri() + "?mode=ro", uri=True)
    db.executescript("""
        CREATE TEMP VIEW analysis_clusters AS
          SELECT * FROM main.cluster
          WHERE kind='named_cluster' AND confidence IN ('high','moderate');
        CREATE TEMP VIEW analysis_strata AS
          SELECT p.* FROM main.profile_stratum AS p JOIN analysis_clusters USING (cluster);
        CREATE TEMP VIEW analysis_lineages AS
          SELECT lineage, COUNT(*) AS clusters, SUM(n) AS n, SUM(cell) AS cell,
                 SUM(nucleus) AS nucleus, SUM("case") AS "case", SUM(control) AS control
          FROM analysis_clusters GROUP BY lineage;
        CREATE TEMP VIEW analysis_projects AS
          SELECT project, SUM(n) AS profiles,
                 SUM(CASE WHEN mode='cell' THEN n ELSE 0 END) AS cell,
                 SUM(CASE WHEN mode='nucleus' THEN n ELSE 0 END) AS nucleus,
                 COUNT(DISTINCT NULLIF(donor,'')) AS donor_codes
          FROM analysis_strata GROUP BY project;
    """)
    return db


def fetch(start=0, stop=1000, *, archive=False):
    """Read [start, stop) in absolute archive order, then filter by default.

    The result may have zero rows. Advance the next block by the requested
    stop, even for an empty block. Original obs_names identify retained rows.
    """
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    check_files()
    with h5py.File(root / "HiMOHub.h5ad", "r") as f:
        g = f["X"]
        n, m = g.attrs["shape"]
        if not 0 <= start < stop <= n:
            raise ValueError((start, stop, n))
        ptr = g["indptr"][start : stop + 1]
        a, b = ptr[[0, -1]]
        mat = sp.csr_matrix(
            (g["data"][a:b], g["indices"][a:b], ptr - ptr[0]), shape=(stop - start, m)
        )
        if not np.all(np.isfinite(mat.data)) or np.any(mat.indices < 0):
            raise IOError("Check expression block paths")
        obs = f["obs"]
        rows = slice(start, stop)
        data = {}
        for name in obs.attrs["column-order"]:
            col = obs[name]
            if isinstance(col, h5py.Group):
                data[name] = pd.Categorical.from_codes(
                    col["codes"][rows], col["categories"].asstr()[:]
                )
            else:
                data[name] = col[rows]
        frame = pd.DataFrame(data, index=obs["_index"].asstr()[rows])
        coords = {k: v[rows] for k, v in f["obsm"].items()}
        if not archive:
            keep = figure_mask("named", start, stop)
            mat = mat[keep]
            frame = frame.loc[keep].copy()
            for name in frame.select_dtypes(include="category"):
                frame[name] = frame[name].cat.remove_unused_categories()
            coords = {k: v[keep] for k, v in coords.items()}
        return ad.AnnData(X=mat, obs=frame, var=ad.io.read_elem(f["var"]), obsm=coords)


if __name__ == "__main__":
    print(check_files(), "expression blocks")
    with summary() as db:
        print(
            "Analysis clusters and profiles",
            db.execute("SELECT COUNT(*), SUM(n) FROM analysis_clusters").fetchone(),
        )
    print("Named subset of first 100 archived profiles", fetch(0, 100).shape)
