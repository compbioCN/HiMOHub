"""Cross-check the default AnnData view, row index, SQLite and slice reader."""

import sys
import numpy as np
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "release"))
from open_atlas import open_atlas, fetch, summary
from figure_selection import ROOT, figure_mask

z = np.load(ROOT / "analysis_rows.npy", mmap_mode="r")
assert np.array_equal(z, np.flatnonzero(figure_mask()))
for level in ["global", "assigned", "named"]:
    assert np.array_equal(figure_mask(level, 0, 5000), figure_mask(start=0, stop=5000))
with summary() as db:
    for table in ["analysis_strata", "analysis_lineages", "analysis_clusters", "analysis_projects"]:
        key = "profiles" if table == "analysis_projects" else "n"
        counts = db.execute(f"select count(*),sum({key}) from {table}").fetchone()
        print(table, counts)
        assert counts[1] == len(z)
print("Opening full selection")
a = open_atlas()
try:
    print("backed", a.isbacked, "view", a.is_view, a.shape)
    assert a.isbacked and a.shape == (23031807, 25870)
    assert a.obs["cluster"].nunique() == 258 and a.obs["lineage"].nunique() == 33
    assert set(a.obs["confidence"].cat.categories) == {"high", "moderate"}
    print(a.obs["modality"].value_counts().to_string())
    for j in (0, len(z) // 2, len(z) - 1):
        ix = int(z[j])
        one = fetch(ix, ix + 1)
        assert one.shape[0] == 1 and one.obs_names[0] == a.obs_names[j]
        assert np.array_equal(one.obsm["X_umap"][0], a.obsm["X_umap"][j])
        print("match", j, ix, a.obs_names[j])
finally:
    a.file.close()
